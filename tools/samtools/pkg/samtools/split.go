package samtools

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// SplitOptions selects the partition key, naming scheme and alignment formats.
type SplitOptions struct {
	Input                              AlignmentInput
	Output                             AlignmentOutput
	Pattern, Unidentified, Header, Tag string
	MaxSplit, Pad, Threads             int
	NoPG, Verbose, WriteIndex          bool
}

type splitOut struct {
	d    alignmentDestination
	w    sam.Writer
	path string
}

func (s *splitOut) finish(index bool) error {
	if s.w == nil {
		return nil
	}
	err := errors.Join(s.w.Close(), s.d.close())
	s.w = nil
	if err == nil && index && s.path != "-" {
		err = IndexFile(s.path, "", IndexOptions{SelectCSI: true})
	}
	return err
}

func splitName(pattern, base, ext, id string, n, pad int) (string, error) {
	var b strings.Builder
	for i := 0; i < len(pattern); i++ {
		if pattern[i] != '%' {
			b.WriteByte(pattern[i])
			continue
		}
		i++
		if i == len(pattern) {
			return "", errors.New("trailing % in filename format string")
		}
		switch pattern[i] {
		case '%':
			b.WriteByte('%')
		case '*':
			b.WriteString(base)
		case '.':
			b.WriteString(ext)
		case '#':
			fmt.Fprintf(&b, "%0*d", pad, n)
		case '!':
			// Never allow a tag in an input file to select an arbitrary directory.
			if strings.ContainsAny(id, "/\\\x00") || id == ".." || id == "." {
				return "", fmt.Errorf("unsafe filename value %q", id)
			}
			b.WriteString(id)
		default:
			return "", fmt.Errorf("unknown filename specifier %%%c", pattern[i])
		}
	}
	return b.String(), nil
}

func splitKey(rec *sam.Record, tag string, pad int) (string, bool) {
	a, ok := rec.GetAux(tag)
	if !ok {
		return "", false
	}
	if v, ok := a.Int(); ok {
		if v < 0 {
			pad++
		}
		return fmt.Sprintf("%0*d", pad, v), true
	}
	return a.String()
}

func splitHeader(src *sam.Header) *sam.Header {
	h := *src
	h.Lines = slices.Clone(h.Lines)
	h.ReadGroups = slices.Clone(h.ReadGroups)
	h.Programs = slices.Clone(h.Programs)
	return &h
}

// SplitFile routes alignments to header-defined groups or observed tag values.
func SplitFile(inPath string, opts SplitOptions) (err error) {
	if opts.Pad < 0 || opts.Pad > 20 {
		return fmt.Errorf("invalid -p argument: %d", opts.Pad)
	}
	tag := opts.Tag
	if tag == "" {
		tag = "RG"
	}
	if len(tag) != 2 {
		return fmt.Errorf("expected two-character tag, got %q", tag)
	}
	if opts.Pattern == "" {
		opts.Pattern = "%*_%#.%."
		if opts.Tag != "" {
			opts.Pattern = "%*_%!.%."
		}
	}
	if opts.MaxSplit == 0 {
		opts.MaxSplit = 100
	}
	dest := opts.Output
	if opts.NoPG {
		dest.Command = ""
	}
	br, err := opts.Input.open(inPath, dest.Reference, opts.Threads)
	if err != nil {
		return err
	}
	defer br.Close()
	src := br.Header()
	sorted := false
	for _, field := range src.HDFields {
		if field.Tag == "SS" && strings.HasPrefix(field.Value, "unsorted:"+tag+":") {
			sorted = true
		}
	}
	base, _ := splitInputName(inPath)
	ext, _, _ := strings.Cut(dest.Format, ",")
	if ext == "" {
		ext = "bam"
	}
	ext = strings.TrimSuffix(strings.ToLower(ext), ".gz")
	var all []*splitOut
	defer func() {
		for _, out := range all {
			err = errors.Join(err, out.finish(opts.WriteIndex && err == nil))
		}
	}()
	paths := map[string]bool{}
	for _, p := range []string{inPath, opts.Header} {
		if p != "" && p != "-" {
			abs, e := filepath.Abs(p)
			if e != nil {
				return e
			}
			paths[abs] = true
		}
	}
	var indexErr error
	open := func(path string, h *sam.Header) (*splitOut, error) {
		abs, e := filepath.Abs(path)
		if e != nil {
			return nil, e
		}
		if paths[abs] {
			return nil, fmt.Errorf("duplicate or input filename %q", path)
		}
		paths[abs] = true
		out := &splitOut{path: path}
		o := dest
		o.Path = path
		// Avoid allocating a worker pool for every distinct tag.
		o.Threads = 1
		if e = o.openDestination(&out.d); e != nil {
			return nil, e
		}
		out.w, e = out.d.writer(h)
		if e != nil {
			return nil, errors.Join(e, out.d.close())
		}
		all = append(all, out)
		if opts.WriteIndex && out.d.format == "sam" && !out.d.compressedSAM && path != "-" {
			indexErr = fmt.Errorf("cannot index uncompressed SAM output %q", path)
		}
		return out, nil
	}
	var other *splitOut
	rename := map[string]string{}
	if opts.Unidentified != "" {
		h := splitHeader(src)
		if opts.Header != "" {
			r, e := (AlignmentInput{}).open(opts.Header, dest.Reference, 0)
			if e != nil {
				return e
			}
			h = splitHeader(r.Header())
			r.Close()
			if len(src.Refs) != len(h.Refs) {
				return errors.New("unaccounted header contains wrong number of references")
			}
			for i, ref := range src.Refs {
				if ref.Length != h.Refs[i].Length {
					return fmt.Errorf("reference length mismatch at %d", i+1)
				}
				if ref.Name != h.Refs[i].Name {
					rename[ref.Name] = h.Refs[i].Name
				}
			}
		} else {
			dest.addProgram(h)
		}
		other, err = open(opts.Unidentified, h)
		if err != nil {
			return err
		}
	}
	outs := map[string]*splitOut{}
	// Sorted streams recycle the open writer slot, not the filename index.
	nextIndex := 0
	create := func(id string, dynamic bool) error {
		path, e := splitName(opts.Pattern, base, ext, id, nextIndex, opts.Pad)
		if e != nil {
			return e
		}
		h := splitHeader(src)
		if tag == "RG" {
			keepOnlyRG(h, id)
		}
		dest.addProgram(h)
		if tag == "RG" && dynamic {
			keepOnlyRG(h, "")
			h.ReadGroups = []sam.ReadGroup{{ID: id}}
			h.Lines = append(h.Lines, sam.HeaderLine{Tag: "RG", Fields: []sam.HeaderField{{Tag: "ID", Value: id}}})
		}
		out, e := open(path, h)
		if e != nil {
			return e
		}
		outs[id] = out
		nextIndex++
		return nil
	}
	if tag == "RG" && !sorted {
		if opts.Verbose {
			fmt.Fprintf(os.Stderr, "@RG's found %d\n", len(src.ReadGroups))
		}
		for _, rg := range src.ReadGroups {
			if err = create(rg.ID, false); err != nil {
				return err
			}
		}
	}
	if indexErr != nil {
		return indexErr
	}
	var prev *splitOut
	for {
		rec, e := br.Read()
		if e == io.EOF {
			return nil
		}
		if e != nil {
			return e
		}
		id, ok := splitKey(rec, tag, opts.Pad)
		var out *splitOut
		if ok {
			out = outs[id]
			canCreate := opts.Tag != "" || sorted && out == nil && findRG(src, id) >= 0
			if out == nil && canCreate && (sorted || opts.MaxSplit < 0 || len(outs) < opts.MaxSplit) {
				if sorted && prev != nil {
					if e = prev.finish(opts.WriteIndex); e != nil {
						return e
					}
					clear(outs)
					all = all[:len(all)-1]
				}
				if e = create(id, true); e != nil {
					return e
				}
				if indexErr != nil {
					return indexErr
				}
				out = outs[id]
				prev = out
			}
		}
		if out == nil {
			if other == nil {
				if !ok {
					return fmt.Errorf("read %q has no %s tag", rec.QName, tag)
				}
				return fmt.Errorf("read %q with unaccounted for tag %q", rec.QName, id)
			}
			out = other
			if v, found := rename[rec.RName]; found {
				rec.RName = v
			}
			if v, found := rename[rec.RNext]; found {
				rec.RNext = v
			}
		}
		if e = out.w.Write(rec); e != nil {
			return e
		}
	}
}

// splitInputName returns (basename without extension, extension with
// leading dot or empty).
func splitInputName(p string) (string, string) {
	name := filepath.Base(p)
	dot := strings.LastIndex(name, ".")
	if dot < 0 {
		return name, ""
	}
	return name[:dot], name[dot:]
}
