package samtools

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// AlignmentOutput describes a SAM, BAM or CRAM destination.
type AlignmentOutput struct {
	Path, Format, Reference, Command, Version string
	Threads                                   int
	FormatOptions                             []string
}

func (o AlignmentOutput) addProgram(h *sam.Header) {
	if o.Command == "" {
		return
	}
	used := map[string]bool{}
	parents := map[string]bool{}
	var ids []string
	for _, l := range h.Lines {
		if l.Tag != "PG" {
			continue
		}
		id, _ := l.Get("ID")
		used[id] = true
		ids = append(ids, id)
		if pp, ok := l.Get("PP"); ok {
			parents[pp] = true
		}
	}
	if len(ids) == 0 {
		ids = []string{""}
	}
	index := 0
	for _, parent := range ids {
		if parents[parent] {
			continue
		}
		id := "samtools"
		for used[id] {
			index++
			id = "samtools." + strconv.Itoa(index)
		}
		used[id] = true
		fields := []sam.HeaderField{{Tag: "ID", Value: id}, {Tag: "PN", Value: "samtools"}}
		if parent != "" {
			fields = append(fields, sam.HeaderField{Tag: "PP", Value: parent})
		}
		fields = append(fields, sam.HeaderField{Tag: "VN", Value: o.Version}, sam.HeaderField{Tag: "CL", Value: o.Command})
		h.Lines = append(h.Lines, sam.HeaderLine{Tag: "PG", Fields: fields})
	}
}

func (o AlignmentOutput) write(h *sam.Header, emit func(sam.Writer) error) error {
	return o.withDestination(func(dst alignmentDestination) error { return dst.write(h, emit) })
}

// Opening the output separately lets commands with multiple destinations
// validate and open all of them before emitting a header.
type alignmentDestination struct {
	dst               io.Writer
	format, reference string
	level, threads    int
}

func (o AlignmentOutput) withDestination(use func(alignmentDestination) error) (err error) {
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
	if format != "sam" && format != "bam" && format != "cram" {
		return fmt.Errorf("unknown alignment format %q", format)
	}
	level := -1
	for _, s := range append(options[1:], o.FormatOptions...) {
		k, v, _ := strings.Cut(s, "=")
		switch k {
		case "level":
			level, err = strconv.Atoi(v)
			if err != nil || level < 0 || level > 9 {
				return fmt.Errorf("invalid compression level %q", v)
			}
		case "reference":
			o.Reference = v
		case "no_ref":
			if v != "0" {
				o.Reference = ""
			}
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
		defer func() { err = errors.Join(err, f.Close()) }()
		dst = f
	}
	return use(alignmentDestination{dst: dst, format: format, level: level, threads: o.Threads, reference: o.Reference})
}

func (d alignmentDestination) write(h *sam.Header, emit func(sam.Writer) error) error {
	var err error
	var w sam.Writer
	if d.format == "bam" {
		w, err = sam.NewBAMWriterOptions(d.dst, sam.BAMWriterOptions{Level: d.level, Uncompressed: d.level == 0, Threads: d.threads})
		if err == nil {
			err = w.WriteHeader(h)
		}
	} else {
		w, err = openViewWriter(d.dst, h, ViewOptions{WithHeader: true, OutputCRAM: d.format == "cram", Threads: d.threads, Reference: d.reference})
	}
	if err != nil {
		if w != nil {
			w.Close()
		}
		return err
	}
	return errors.Join(emit(w), w.Close())
}
