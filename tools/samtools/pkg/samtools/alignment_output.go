package samtools

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// AlignmentOutput describes a SAM, BAM or CRAM destination.
type AlignmentOutput struct {
	Path, Format, Reference, Command, Version string
	Threads                                   int
	FormatOptions                             []string
	// BAMLevel sets the BAM compression default. Unlike an explicit HTS
	// level option, a BAM-specific switch must not compress SAM text.
	BAMLevel *int
}

func (o AlignmentOutput) addProgram(h *sam.Header) {
	if o.Command == "" {
		return
	}
	addAlignmentProgram(h, o.Command, o.Version)
}

// Extend each linked @PG chain. If all programs are standalone, htslib
// attaches the new record to the last one. Preserve intervening comments.
func addAlignmentProgram(h *sam.Header, command, version string) {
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
		if version != "" {
			fields = append(fields, sam.HeaderField{Tag: "VN", Value: version})
		}
		if command != "" {
			fields = append(fields, sam.HeaderField{Tag: "CL", Value: strings.NewReplacer("\n", " ", "\t", " ", "\r", " ").Replace(command)})
		}
		h.Lines = slices.Insert(h.Lines, at, sam.HeaderLine{Tag: "PG", Fields: fields})
		h.Programs = append(h.Programs, sam.Program{ID: id, Extra: fields[1:]})
		at++
	}
}

func (o AlignmentOutput) write(h *sam.Header, emit func(sam.Writer) error) error {
	return o.withDestination(func(dst alignmentDestination) error { return dst.write(h, emit) })
}

// Opening the output separately lets commands with multiple destinations
// validate and open all of them before emitting a header.
type alignmentDestination struct {
	closers           []io.Closer
	compressedSAM     bool
	noRef             bool
	dst               io.Writer
	format, reference string
	level, threads    int
}

func (o AlignmentOutput) withDestination(use func(alignmentDestination) error) (err error) {
	var d alignmentDestination
	if err := o.openDestination(&d); err != nil {
		return err
	}
	defer func() { err = errors.Join(err, d.close()) }()
	return use(d)
}

func (d *alignmentDestination) close() (err error) {
	for i := len(d.closers) - 1; i >= 0; i-- {
		err = errors.Join(err, d.closers[i].Close())
	}
	d.closers = nil
	return err
}

// openDestination also supports commands such as split that keep several
// outputs open while dispatching records from a single input stream.
func (o AlignmentOutput) openDestination(d *alignmentDestination) (err error) {
	options := strings.Split(o.Format, ",")
	format := strings.ToLower(options[0])
	if format == "" {
		switch strings.ToLower(filepath.Ext(o.Path)) {
		case ".bam":
			format = "bam"
		case ".cram":
			format = "cram"
		default:
			format = "sam"
		}
	}
	compressSAM := format == "sam.gz" || strings.HasSuffix(strings.ToLower(o.Path), ".sam.gz")
	if format == "sam.gz" {
		format = "sam"
	}
	if format != "sam" && format != "bam" && format != "cram" {
		return fmt.Errorf("unknown alignment format %q", format)
	}
	level := -1
	noRef := false
	if format == "bam" && o.BAMLevel != nil {
		level = *o.BAMLevel
	}
	for _, s := range append(options[1:], o.FormatOptions...) {
		k, v, _ := strings.Cut(s, "=")
		switch k {
		case "level":
			level, err = strconv.Atoi(v)
			if err != nil || level < -1 || level > 2147483647 {
				return fmt.Errorf("invalid compression level %q", v)
			}
			// htslib only enables BGZF for a level on explicitly selected SAM.
			if options[0] != "" {
				compressSAM = true
			}
			// The Go DEFLATE backend stops at level 9.
			level = min(level, 9)
		case "nthreads":
			n, e := strconv.Atoi(v)
			if e != nil || n < 0 {
				return fmt.Errorf("invalid thread count %q", v)
			}
			if o.Threads == 0 {
				o.Threads = n
			}
		case "reference":
			o.Reference = v
		case "no_ref":
			noRef = v != "0"
		default:
			return fmt.Errorf("unsupported output option %q", s)
		}
	}
	var dst io.Writer = os.Stdout
	if o.Path != "" && o.Path != "-" {
		f, e := os.Create(o.Path)
		if e != nil {
			return e
		}
		d.closers = append(d.closers, f)
		dst = f
	}
	if format == "sam" && compressSAM {
		var z io.WriteCloser
		if o.Threads > 1 {
			z, err = bgzf.NewMultiWriter(dst, level, o.Threads)
		} else {
			z, err = bgzf.NewWriterLevel(dst, level)
		}
		if err != nil {
			return errors.Join(err, d.close())
		}
		d.closers = append(d.closers, z)
		dst = z
	}
	if noRef {
		o.Reference = ""
	}
	d.noRef, d.compressedSAM, d.dst = noRef, compressSAM && format == "sam", dst
	d.format, d.level, d.threads, d.reference = format, level, o.Threads, o.Reference
	return nil
}

func (d alignmentDestination) write(h *sam.Header, emit func(sam.Writer) error) error {
	w, err := d.writer(h)
	if err != nil {
		return err
	}
	return errors.Join(emit(w), w.Close())
}

func (d alignmentDestination) writer(h *sam.Header) (sam.Writer, error) {
	var err error
	var w sam.Writer
	if d.format == "bam" {
		// Do not put a typed nil in w: cleanup would call Close on it.
		bw, openErr := sam.NewBAMWriterOptions(d.dst, sam.BAMWriterOptions{Level: d.level, Uncompressed: d.level == 0, Threads: d.threads})
		if openErr != nil {
			return nil, openErr
		}
		w = bw
		err = w.WriteHeader(h)
	} else {
		w, err = openViewWriter(d.dst, h, ViewOptions{WithHeader: true, OutputCRAM: d.format == "cram", CRAMNoRef: d.noRef, Threads: d.threads, Reference: d.reference})
	}
	if err != nil {
		if w != nil {
			w.Close()
		}
		return nil, err
	}
	return w, nil
}
