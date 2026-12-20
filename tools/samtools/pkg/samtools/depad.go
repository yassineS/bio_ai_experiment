package samtools

import (
	"bytes"
	"fmt"
	"io"
	"os"
	"sort"
	"strconv"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// DepadOptions selects the padded reference and unpadded output.
type DepadOptions struct {
	AlignmentOutput
	WriteIndex bool
}

// Keep gap positions rather than an integer map for every reference base.
type paddedContig struct {
	name  string
	bases []byte
	gaps  []int
}

func (c *paddedContig) set(name string, b []byte) {
	c.name = name
	c.bases = b
	c.gaps = c.gaps[:0]
	for i, v := range b {
		if v == '-' || v == '*' {
			b[i] = '-'
			c.gaps = append(c.gaps, i)
		}
	}
}
func (c *paddedContig) position(pos int64) (int64, error) {
	if pos < 1 || pos > int64(len(c.bases)) {
		return 0, fmt.Errorf("%s:%d outside reference", c.name, pos)
	}
	return pos - int64(sort.SearchInts(c.gaps, int(pos)-1)), nil
}

func loadPadded(ra *fasta.RandomAccess, name string, length int32) ([]byte, error) {
	if ra == nil {
		return nil, fmt.Errorf("missing padded reference %s", name)
	}
	if ra.Length(name) != int64(length) {
		return nil, fmt.Errorf("padded reference %s does not match the header length", name)
	}
	b, err := ra.Fetch(name, 0, int64(length))
	if err != nil {
		return nil, err
	}
	for i, x := range b {
		if x == '*' {
			b[i] = '-'
		} else if x == '=' {
			return nil, fmt.Errorf("invalid reference base at %s:%d", name, i+1)
		}
	}
	return b, nil
}

func depadHeader(h *sam.Header, ra *fasta.RandomAccess) (*sam.Header, error) {
	out, err := sam.ParseHeaderText(h.Text())
	if err != nil || ra == nil {
		return out, err
	}
	for _, line := range out.Lines {
		if line.Tag != "SQ" {
			continue
		}
		name, _ := line.Get("SN")
		id := out.RefIndex(name)
		if id < 0 {
			return nil, fmt.Errorf("invalid reference %q", name)
		}
		seq, err := loadPadded(ra, name, out.Refs[id].Length)
		if err != nil {
			return nil, err
		}
		n := len(seq) - bytes.Count(seq, []byte{'-'})
		out.Refs[id].Length = int32(n)
		for i, f := range line.Fields {
			if f.Tag == "LN" {
				line.Fields[i].Value = strconv.Itoa(n)
			}
		}
	}
	return out, nil
}

// Depad translates padded CIGARs and coordinates to the ungapped reference.
func Depad(path string, o DepadOptions, diag io.Writer) error {
	r, err := alnio.OpenReaderThreaded(path, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	var ra *fasta.RandomAccess
	if o.Reference != "" {
		if _, e := os.Stat(o.Reference + ".fai"); os.IsNotExist(e) {
			if e = FaidxBuild(o.Reference, FaidxOptions{}); e != nil {
				return e
			}
		}
		ra, err = fasta.OpenRandomAccess(o.Reference)
		if err != nil {
			return err
		}
		defer ra.Close()
	} else {
		fmt.Fprintln(diag, "[depad] Warning - reference lengths will not be corrected without FASTA reference")
	}
	h := r.Header()
	dst, err := depadHeader(h, ra)
	if err != nil {
		return err
	}
	o.addProgram(dst)
	// CRAM output cannot use the original padded reference.
	o.Reference = ""
	var current, mate paddedContig
	load := func(c *paddedContig, name string) error {
		if c.name == name {
			return nil
		}
		id := h.RefIndex(name)
		if id < 0 {
			return fmt.Errorf("unknown reference %q", name)
		}
		bases, e := loadPadded(ra, name, h.Refs[id].Length)
		if e != nil {
			return e
		}
		c.set(name, bases)
		return nil
	}
	convert := func(rec *sam.Record) error {
		if rec.Flag&sam.FlagUnmapped != 0 {
			return nil
		}
		for _, op := range rec.Cigar {
			if op.Op() == sam.CigarSkipped {
				fmt.Fprintf(diag, "[depad] WARNING: CIGAR op N treated as op D in read %s\n", rec.QName)
				break
			}
		}
		if rec.Pos == 1 && rec.QName == rec.RName {
			b, e := paddedSequence(rec)
			if e != nil {
				return e
			}
			id := h.RefIndex(rec.RName)
			if id < 0 || len(b) != int(h.Refs[id].Length) {
				return fmt.Errorf("invalid embedded reference length for %s", rec.RName)
			}
			if ra != nil {
				if e = load(&current, rec.RName); e != nil {
					return e
				}
				if !bytes.Equal(b, current.bases) {
					return fmt.Errorf("embedded and external references disagree on %s", rec.RName)
				}
			} else {
				current.set(rec.RName, b)
			}
			rec.Cigar = sam.Cigar{sam.CigarOp(len(rec.Seq) << 4)}
		} else {
			if e := load(&current, rec.RName); e != nil {
				return e
			}
			var e error
			rec.Cigar, e = depadCigar(rec, current.bases)
			if e != nil {
				return e
			}
		}
		pos, e := current.position(rec.Pos)
		if e != nil {
			return e
		}
		rec.Pos = pos
		if rec.PNext <= 0 || rec.RNext == "" || rec.RNext == "*" {
			rec.PNext = 0
			rec.RNext = "*"
			return nil
		}
		target := &current
		if rec.RNext != "=" && rec.RNext != rec.RName {
			if e = load(&mate, rec.RNext); e != nil {
				return e
			}
			target = &mate
		}
		rec.PNext, e = target.position(rec.PNext)
		return e
	}
	err = o.write(dst, func(w sam.Writer) error {
		for {
			rec, e := r.Read()
			if e == io.EOF {
				return nil
			}
			if e != nil {
				return e
			}
			if e = convert(rec); e != nil {
				return e
			}
			if e = w.Write(rec); e != nil {
				return e
			}
		}
	})
	if err == nil && o.WriteIndex && o.Path != "" && o.Path != "-" {
		return IndexFile(o.Path, "", IndexOptions{SelectCSI: true})
	}
	return err
}
