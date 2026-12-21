package samtools

import (
	"io"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// HeadOptions controls independent limits on header and alignment lines.
type HeadOptions struct {
	Headers, Records uint64
	SkipMDNM         bool
	Reference        string
	Threads          int
	Filter           *string
	RequiredFields   *int
	IgnoreMD5        bool
}

// Head prints a prefix of the original header and the first requested records.
func Head(path string, out io.Writer, opts HeadOptions) error {
	r, err := alnio.OpenReaderThreaded(path, opts.Reference, opts.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	if cr, ok := r.(interface {
		SetRequiredFields(int) error
		SetIgnoreMD5(bool)
	}); ok {
		cr.SetIgnoreMD5(opts.IgnoreMD5)
		if opts.RequiredFields != nil {
			if err := cr.SetRequiredFields(*opts.RequiredFields); err != nil {
				return err
			}
		}
	}
	if opts.SkipMDNM {
		if cr, ok := r.(interface{ DisableMDNM() }); ok {
			cr.DisableMDNM()
		}
	}
	hdr := *r.Header()
	if opts.Reference == "" && opts.Records != 0 {
		if err := attachLocalReference(r); err != nil {
			return err
		}
	}
	if opts.Headers < uint64(len(hdr.Lines)) {
		hdr.Lines = hdr.Lines[:opts.Headers]
	}
	w := sam.NewSAMWriter(out)
	if err := w.WriteHeader(&hdr); err != nil {
		return err
	}
	var keep func(*sam.Record) (bool, error)
	for n := uint64(0); n < opts.Records; {
		rec, err := r.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			if flush := w.Close(); flush != nil {
				return flush
			}
			return err
		}
		if opts.Filter != nil {
			if keep == nil {
				keep, err = compileRecordFilter(*opts.Filter, r.Header())
				if err != nil {
					w.Close()
					return err
				}
			}
			pass, err := keep(rec)
			if err != nil {
				w.Close()
				return err
			}
			if !pass {
				continue
			}
		}
		if err := w.Write(rec); err != nil {
			return err
		}
		n++
	}
	return w.Close()
}

// Use only a shared local reference. A header URI must never
// trigger network access or block the reader on a named pipe.
func localHeaderReference(h *sam.Header) string {
	var path string
	for _, ref := range h.Refs {
		for _, tag := range ref.Extra {
			if tag.Tag != "UR" {
				continue
			}
			name := strings.TrimPrefix(tag.Value, "file://")
			if name == "" || strings.Contains(name, "://") || (path != "" && path != name) {
				return ""
			}
			path = name
		}
	}
	if path == "" {
		return ""
	}
	if st, err := os.Stat(path); err != nil || !st.Mode().IsRegular() {
		return ""
	}
	// OpenRandomAccess can build a missing .fai in memory. Never ask it
	// to read an existing non-regular index supplied by a header URI.
	if st, err := os.Stat(path + ".fai"); err == nil && !st.Mode().IsRegular() || err != nil && !os.IsNotExist(err) {
		return ""
	}
	return path
}

func attachLocalReference(r alnio.Reader) error {
	if cr, ok := r.(interface{ SetReferenceFASTA(string) error }); ok {
		if ref := localHeaderReference(r.Header()); ref != "" {
			return cr.SetReferenceFASTA(ref)
		}
	}
	return nil
}
