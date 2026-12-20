package samtools

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"slices"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// ReheaderOptions selects a replacement header and its provenance.
type ReheaderOptions struct {
	// HeaderPath supplies the header from a SAM, BAM or CRAM file.
	HeaderPath string
	// HeaderText supplies SAM text in memory instead of HeaderPath.
	HeaderText string
	// Command filters the original SAM header through sh -c.
	Command string
	// InPlace requests a bounded CRAM header edit in ReheaderFile.
	InPlace bool
	// NoPG suppresses the new program record.
	NoPG bool
	// CommandLine and Version identify the invoking CLI in the program record.
	CommandLine, Version string
}

// Reheader replaces a BAM or CRAM header without decoding the alignments.
// Reference IDs in the body continue to refer to the same dictionary slots.
func Reheader(in io.Reader, out io.Writer, opts ReheaderOptions) error {
	format, src, err := iohelper.DetectFormat(in)
	if err != nil {
		return err
	}
	switch format {
	case iohelper.FormatCRAM:
		return cram.Reheader(src, out, opts.replace)
	case iohelper.FormatBAM:
		br, err := sam.NewBAMReader(src)
		if err != nil {
			return err
		}
		defer br.Close()
		hdr, err := opts.replace(br.Header())
		if err != nil {
			return err
		}
		return catFast([]*sam.BAMReader{br}, hdr, out)
	default:
		return errors.New("input file must be BAM or CRAM")
	}
}

func (o ReheaderOptions) replace(orig *sam.Header) (*sam.Header, error) {
	var h *sam.Header
	var err error
	switch {
	case o.Command != "":
		c := exec.Command("sh", "-c", o.Command)
		c.Stdin = strings.NewReader(orig.Text())
		c.Stderr = os.Stderr
		data, e := c.Output()
		if e != nil {
			return nil, fmt.Errorf("header command failed: %w", e)
		}
		h, err = readReplacement(bytes.NewReader(data))
	case o.HeaderText != "":
		h, err = sam.ParseHeaderText(o.HeaderText)
	case o.HeaderPath != "":
		r, e := alnio.OpenReader(o.HeaderPath, "")
		if e != nil {
			return nil, e
		}
		defer r.Close()
		h = r.Header()
	default:
		return nil, errors.New("missing header source")
	}
	if err != nil {
		return nil, err
	}
	if h == nil || len(h.Lines) == 0 {
		return nil, errors.New("empty or invalid replacement header")
	}
	for _, line := range h.Lines {
		switch line.Tag {
		case "HD", "SQ", "CO":
		case "PG", "RG":
			if id, ok := line.Get("ID"); !ok || id == "" {
				return nil, fmt.Errorf("missing ID in @%s", line.Tag)
			}
		default:
			return nil, fmt.Errorf("invalid header record @%s", line.Tag)
		}
	}
	seen := make(map[string]bool, len(h.Refs))
	for _, ref := range h.Refs {
		if ref.Name == "" || ref.Length <= 0 || seen[ref.Name] {
			return nil, fmt.Errorf("invalid or duplicate @SQ entry %q", ref.Name)
		}
		seen[ref.Name] = true
	}
	if len(h.Refs) < len(orig.Refs) {
		return nil, fmt.Errorf("new @SQ count %d < original %d (record refIDs could become invalid)", len(h.Refs), len(orig.Refs))
	}
	if !o.NoPG {
		o.addProgram(h)
	}
	return h, nil
}

func readReplacement(src io.Reader) (*sam.Header, error) {
	r, err := alnio.NewReader(src)
	if err != nil {
		return nil, err
	}
	if c, ok := r.(io.Closer); ok {
		defer c.Close()
	}
	return r.Header(), nil
}

// Extend each linked @PG chain. If all programs are standalone, htslib
// attaches the new record to the last one. Preserve intervening comments.
func (o ReheaderOptions) addProgram(h *sam.Header) {
	parents := map[string]bool{}
	ids := map[string]bool{}
	var programs []sam.HeaderLine
	at := len(h.Lines)
	for i, line := range h.Lines {
		if line.Tag != "PG" {
			continue
		}
		at = i + 1
		id, _ := line.Get("ID")
		ids[id] = true
		if pp, ok := line.Get("PP"); ok {
			parents[pp] = true
		}
		programs = append(programs, line)
	}
	var ends []string
	for _, p := range programs {
		id, _ := p.Get("ID")
		if pp, ok := p.Get("PP"); ok && ids[pp] && !parents[id] {
			ends = append(ends, id)
		}
	}
	if len(ends) == 0 {
		last := ""
		if len(programs) > 0 {
			last, _ = programs[len(programs)-1].Get("ID")
		}
		ends = []string{last}
	}
	suffix := 1
	for _, pp := range ends {
		id := "samtools"
		for ids[id] {
			id = "samtools." + strconv.Itoa(suffix)
			suffix++
		}
		ids[id] = true
		fields := []sam.HeaderField{{Tag: "ID", Value: id}, {Tag: "PN", Value: "samtools"}}
		if pp != "" {
			fields = append(fields, sam.HeaderField{Tag: "PP", Value: pp})
		}
		if o.Version != "" {
			fields = append(fields, sam.HeaderField{Tag: "VN", Value: o.Version})
		}
		if o.CommandLine != "" {
			fields = append(fields, sam.HeaderField{Tag: "CL", Value: strings.NewReplacer("\n", " ", "\t", " ", "\r", " ").Replace(o.CommandLine)})
		}
		h.Lines = slices.Insert(h.Lines, at, sam.HeaderLine{Tag: "PG", Fields: fields})
		h.Programs = append(h.Programs, sam.Program{ID: id, Extra: fields[1:]})
		at++
	}
}

// ReheaderFile opens the input and destination, or edits a CRAM file in place.
// A dash denotes standard input or output.
func ReheaderFile(inPath, outPath string, opts ReheaderOptions) error {
	if opts.InPlace {
		if inPath == "-" {
			return errors.New("cannot edit standard input in place")
		}
		f, err := os.OpenFile(inPath, os.O_RDWR, 0)
		if err != nil {
			return err
		}
		err = cram.ReheaderInPlace(f, opts.replace)
		return errors.Join(err, f.Close())
	}
	in := os.Stdin
	if inPath != "-" {
		f, err := os.Open(inPath)
		if err != nil {
			return err
		}
		defer f.Close()
		in = f
	}
	if outPath == "-" || outPath == "" {
		return Reheader(in, os.Stdout, opts)
	}
	if info, err := os.Stat(outPath); err == nil {
		orig, err := in.Stat()
		if err != nil {
			return err
		}
		if os.SameFile(orig, info) {
			return errors.New("input and output are the same file")
		}
	}
	out, err := os.Create(outPath)
	if err != nil {
		return err
	}
	err = Reheader(in, out, opts)
	return errors.Join(err, out.Close())
}
