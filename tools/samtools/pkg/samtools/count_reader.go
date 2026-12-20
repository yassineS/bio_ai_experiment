package samtools

import (
	"bufio"
	"fmt"
	"io"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// CountOptions controls input decoding and diagnostics for alignment counts.
type CountOptions struct {
	Reference          string
	Filter             *string // nil means no filter, unlike an explicitly empty expression
	Threads, Verbosity int
	Diagnostics        io.Writer
}

type countMode int

const (
	byReference countMode = iota
	byFlag
)

func newCountReader(f io.Reader, o CountOptions, mode countMode) (sam.Reader, func(), error) {
	format, src, err := iohelper.DetectFormat(f)
	if err != nil {
		return nil, nil, err
	}
	// BGZF may wrap either text SAM or binary BAM. Identify the format
	// from the decoded prefix before deciding whether an index is usable.
	closeReader := func() {}
	var rd sam.Reader
	raw := bufio.NewReader(src)
	head, _ := raw.Peek(2)
	if format == iohelper.FormatCRAM {
		// Neither report uses sequence bases. Avoid resolving REF_PATH or REF_CACHE for bases that will never be read.
		rr, e := cram.NewRecordReader(raw)
		if e != nil {
			return nil, nil, e
		}
		if o.Reference != "" {
			if err := rr.SetReferenceFASTA(o.Reference); err != nil {
				rr.Close()
				return nil, nil, err
			}
		}
		if mode == byReference {
			rr.SetMappingOnly(true)
		} else {
			rr.SetFlagstatOnly(true)
		}
		rr.SetThreads(o.Threads)
		rd = rr
	} else if format == iohelper.FormatBAM && len(head) == 2 && head[0] == 0x1f {
		z, e := bgzf.NewMultiReader(raw, o.Threads)
		if e != nil {
			return nil, nil, e
		}
		closeReader = func() { z.Close() }
		rd, err = sam.NewReader(countBGZF{z, o})
	} else {
		rd, err = alnio.NewReaderThreaded(raw, o.Reference, o.Threads)
	}
	if err != nil {
		closeReader()
		return nil, nil, err
	}
	if c, ok := rd.(io.Closer); ok {
		closeSource := closeReader
		closeReader = func() { c.Close(); closeSource() }
	}
	return rd, closeReader, nil
}

// Report a missing BGZF terminator at the stream boundary. The SAM/BAM
// parser still sees a short read as an error inside a record.
type countBGZF struct {
	io.Reader
	opts CountOptions
}

func (r countBGZF) Read(p []byte) (int, error) {
	n, err := r.Reader.Read(p)
	if err == bgzf.ErrTruncated {
		if r.opts.Diagnostics != nil && r.opts.Verbosity >= 3 {
			fmt.Fprintln(r.opts.Diagnostics, "[W::bam_hdr_read] EOF marker is absent. The input is probably truncated")
		}
		err = io.EOF
	}
	return n, err
}

// scanCounts reads only the fixed BAM fields unless a filter may require
// tags, bases or qualities. The callback must not retain the record.
func scanCounts(rd sam.Reader, o CountOptions, names map[string]int, mode countMode, add func(*sam.Record) error) error {
	h := rd.Header()
	var filter func(*sam.Record) (bool, error)
	if o.Filter != nil {
		var err error
		filter, err = compileRecordFilter(*o.Filter, h)
		if err != nil {
			return fmt.Errorf("Couldn't process filter expression: %w", err)
		}
	}
	_, isCRAM := rd.(*cram.RecordReader)
	bamReader, _ := rd.(*sam.BAMReader)
	var scratch sam.Record

	for {
		var rec *sam.Record
		var err error
		if bamReader != nil && filter == nil {
			rec = &scratch
			err = bamReader.ReadShallowInto(rec)
		} else {
			rec, err = rd.Read()
		}
		if err == io.EOF {
			break
		}
		if err != nil {
			return err
		}

		if names != nil {
			if err := normalizeCountSAM(rec, h, names, o); err != nil {
				return err
			}
		}
		if filter != nil {
			if isCRAM && mode == byReference {
				// slow_idxstats asks htslib for only SAM_RNAME | SAM_FLAG.
				rec.QName = "?"
				if !rec.IsUnmapped() {
					rec.MapQ = 40
				}
			}
			keep, err := filter(rec)
			if err != nil {
				return fmt.Errorf("Couldn't process filter expression: %w", err)
			}
			if !keep {
				continue
			}
		}

		if err := add(rec); err != nil {
			return err
		}
	}
	return nil
}

// normalizeCountSAM resolves aliases and mirrors the SAM-to-BAM conversion
// performed before htslib applies input filters.
func normalizeCountSAM(rec *sam.Record, h *sam.Header, names map[string]int, o CountOptions) error {
	warn := func(format string, args ...any) {
		if o.Diagnostics != nil && o.Verbosity >= 3 {
			fmt.Fprintf(o.Diagnostics, "[W::sam_parse1] "+format+"; treated as unmapped\n", args...)
		}
	}
	id, mapped, err := samMapping(rec, names)
	if err != nil {
		return err
	}
	if rec.RName != "" {
		if _, known := names[rec.RName]; !known {
			warn("unrecognized reference name %q", rec.RName)
		} else if rec.Pos == 0 {
			warn("mapped query cannot have zero coordinate")
		} else if !rec.IsUnmapped() && len(rec.Cigar) == 0 {
			warn("mapped query must have a CIGAR")
		}
	}
	if !mapped {
		rec.Flag |= sam.FlagUnmapped
	}
	if id < 0 {
		rec.RName = ""
	} else {
		rec.RName = h.Refs[id].Name
	}
	if rec.RNext == "=" {
		rec.RNext = rec.RName
	} else if rec.RNext != "" {
		if mate, known := names[rec.RNext]; known {
			rec.RNext = h.Refs[mate].Name
		} else {
			warn("unrecognized mate reference name %q", rec.RNext)
			rec.RNext = ""
		}
	}
	if rec.PNext < 0 || rec.PNext >= 1<<62 {
		return fmt.Errorf("invalid PNEXT %d for read %q", rec.PNext, rec.QName)
	}
	if rec.RNext != "" && rec.PNext == 0 {
		warn("mapped mate cannot have zero coordinate")
		rec.RNext = ""
	}
	return nil
}
