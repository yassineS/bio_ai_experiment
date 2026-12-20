package samtools

import (
	"io"
	"slices"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// ResetOptions controls header, duplicate flag and auxiliary field retention.
type ResetOptions struct {
	AlignmentOutput
	RejectPG            string
	NoRG, KeepDuplicate bool
	Keep, Remove        []string
}

// Reset removes alignment metadata and restores primary reads to sequencing orientation.
func Reset(path string, o ResetOptions) error {
	r, err := alnio.OpenReaderThreaded(path, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	if o.Reference == "" {
		if cr, ok := r.(interface{ SetReferenceFASTA(string) error }); ok {
			if ref := localHeaderReference(r.Header()); ref != "" {
				if err := cr.SetReferenceFASTA(ref); err != nil {
					return err
				}
			}
		}
	}
	hdr := &sam.Header{Lines: []sam.HeaderLine{{Tag: "HD", Fields: []sam.HeaderField{{Tag: "VN", Value: "1.6"}}}}}
	if !o.NoRG {
		hdr.ReadGroups = r.Header().ReadGroups
		for _, l := range r.Header().Lines {
			if l.Tag == "RG" {
				hdr.Lines = append(hdr.Lines, l)
			}
		}
	}
	for _, l := range r.Header().Lines {
		if l.Tag != "PG" {
			continue
		}
		if id, _ := l.Get("ID"); o.RejectPG != "" && id == o.RejectPG {
			break
		}
		hdr.Lines = append(hdr.Lines, l)
	}
	o.addProgram(hdr)
	remove := append(strings.Fields("AS CC CG CP H1 H2 HI H0 IH MC MD MQ NM SA TS"), o.Remove...)
	drop := func(a sam.Aux) bool {
		if o.NoRG && a.Tag == "RG" {
			return true
		}
		if len(o.Keep) > 0 {
			return !slices.Contains(o.Keep, a.Tag)
		}
		return slices.Contains(remove, a.Tag)
	}
	return o.write(hdr, func(w sam.Writer) error {
		for {
			rec, e := r.Read()
			if e == io.EOF {
				return nil
			}
			if e != nil {
				return e
			}
			if rec.Flag&(sam.FlagSecondary|sam.FlagSupplementary) != 0 {
				continue
			}
			flags := rec.Flag&^(sam.FlagProperPair|sam.FlagReverse|sam.FlagMateReverse) | sam.FlagUnmapped
			if rec.IsPaired() {
				flags |= sam.FlagMateUnmapped
			}
			if !o.KeepDuplicate {
				flags &^= sam.FlagDuplicate
			}
			seq, qual := orientReadForFastq(rec, FastqOptions{})
			out := sam.Record{QName: rec.QName, Flag: flags, RName: "*", RNext: "*", Seq: seq, Qual: qual, Aux: slices.DeleteFunc(rec.Aux, drop)}
			if err := w.Write(&out); err != nil {
				return err
			}
		}
	})
}
