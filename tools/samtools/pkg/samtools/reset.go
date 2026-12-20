package samtools

import (
	"io"
	"slices"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// ResetOptions controls header, duplicate flag and auxiliary field retention.
type ResetOptions struct {
	AlignmentOutput
	AlignmentInput
	RejectPG            string
	NoRG, KeepDuplicate bool
	Keep, Remove        []string
}

// Reset removes alignment metadata and restores primary reads to sequencing orientation.
func Reset(path string, o ResetOptions) error {
	r, err := o.AlignmentInput.open(path, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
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
		if o.Keep != nil {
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
			seq := resetSequence(rec.Seq, rec.Flag&sam.FlagReverse != 0)
			qual := rec.Qual
			if rec.Flag&sam.FlagReverse != 0 {
				slices.Reverse(qual)
			}
			out := sam.Record{QName: rec.QName, Flag: flags, RName: "*", RNext: "*", Seq: seq, Qual: qual, Aux: slices.DeleteFunc(rec.Aux, drop)}
			if err := w.Write(&out); err != nil {
				return err
			}
		}
	})
}

// SAM text enters htslib through the BAM nucleotide alphabet, including
// numeric bases and uracil. Decode and orient it in a single pass.
var resetNibbles = func() [256]byte {
	table := seqNibble
	table['U'], table['u'] = 8, 8
	table['0'], table['1'], table['2'], table['3'] = 1, 2, 4, 8
	return table
}()

func resetSequence(seq string, reverse bool) string {
	const forward = "=ACMGRSVTWYHKDBN"
	const complement = "=TGKCYSBAWRDMHVN"
	if seq == "*" {
		return seq
	}
	var b strings.Builder
	if reverse {
		b.Grow(len(seq))
		for i := len(seq) - 1; i >= 0; i-- {
			b.WriteByte(complement[resetNibbles[seq[i]]])
		}
		return b.String()
	}
	for i := 0; i < len(seq); i++ {
		if seq[i] != forward[resetNibbles[seq[i]]] {
			b.Grow(len(seq))
			b.WriteString(seq[:i])
			for ; i < len(seq); i++ {
				b.WriteByte(forward[resetNibbles[seq[i]]])
			}
			return b.String()
		}
	}
	return seq
}
