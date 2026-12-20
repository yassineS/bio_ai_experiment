package samtools

import (
	"bufio"
	"bytes"
	"fmt"
	"io"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// ReferenceOptions selects the reconstruction source and optional interval.
type ReferenceOptions struct {
	Region          string
	Embedded, Quiet bool
	Threads         int
}

// reconstructMD walks the alignment and MD string together. Insertions and
// clips consume query only. Reference skips leave uncovered positions intact.
func reconstructMD(rec *sam.Record, bases []byte, offset int) error {
	md := fastaTag(rec, "MD")
	if md == "" || len(rec.Seq) == 0 {
		return nil
	}
	q, pos := 0, int(rec.Pos)-1-offset
	matches := 0
	deleting := false
	invalid := func() error { return fmt.Errorf("%s: MD and CIGAR are incompatible", rec.QName) }
	for _, op := range rec.Cigar {
		n := int(op.Length())
		switch op.Op() {
		case sam.CigarInsertion, sam.CigarSoftClip:
			q += n
			continue
		case sam.CigarSkipped:
			pos += n
			continue
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch, sam.CigarDeletion:
		default:
			continue
		}
		for j := 0; j < n; j++ {
			if matches == 0 {
				if len(md) == 0 {
					return nil
				}
				if md[0] >= '0' && md[0] <= '9' {
					i := 0
					for i < len(md) && md[i] >= '0' && md[i] <= '9' {
						i++
					}
					var err error
					matches, err = strconv.Atoi(md[:i])
					if err != nil {
						return invalid()
					}
					md = md[i:]
					deleting = false
				}
				if matches == 0 && strings.HasPrefix(md, "^") {
					md = md[1:]
					deleting = true
				}
			}
			var b byte
			if matches > 0 {
				if q >= len(rec.Seq) || op.Op() != sam.CigarMatch && op.Op() != sam.CigarEqual {
					return invalid()
				}
				b = rec.Seq[q]
				q++
				matches--
			} else {
				if len(md) == 0 || deleting != (op.Op() == sam.CigarDeletion) || op.Op() == sam.CigarEqual {
					return invalid()
				}
				b = md[0]
				md = md[1:]
				if !deleting {
					q++
				}
			}
			if pos >= 0 && pos < len(bases) {
				bases[pos] = b
			}
			pos++
		}
	}
	if matches != 0 {
		return invalid()
	}
	return nil
}

// Reference writes FASTA reconstructed from MD tags or embedded CRAM slices.
func Reference(path string, out, diag io.Writer, o ReferenceOptions) error {
	w := bufio.NewWriter(out)
	emit := func(tid int, name string, bases []byte) error {
		if _, err := fmt.Fprintln(w, ">"+name); err != nil {
			return err
		}
		for i := 0; i < len(bases); i += 60 {
			if _, err := w.Write(bases[i:min(i+60, len(bases))]); err != nil {
				return err
			}
			if err := w.WriteByte('\n'); err != nil {
				return err
			}
		}
		if !o.Quiet {
			coverage := 100 - 100*float64(bytes.Count(bases, []byte{'N'}))/float64(len(bases))
			fmt.Fprintf(diag, "Dump ref %d len %d, coverage %.2f%%\n", tid, len(bases), coverage)
		}

		return w.Flush()
	}
	if o.Embedded {
		return embeddedReference(path, o.Region, emit)
	}
	r, err := alnio.OpenReaderThreaded(path, "", o.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	h := r.Header()
	_, isCRAM := r.(interface{ SetReferenceFASTA(string) error })
	if err := attachLocalReference(r); err != nil {
		return err
	}
	var name string
	var bases []byte
	var start, end int
	current := -1
	if o.Region != "" {
		if !sampleIndexed(path, "", isCRAM) {
			return fmt.Errorf("failed to load the index")
		}
		reg, err := region.ParseRegion(o.Region)
		if err != nil {
			return err
		}
		current = h.RefIndex(reg.Chrom)
		if current < 0 {
			return fmt.Errorf("unknown reference %q", reg.Chrom)
		}
		name = reg.Chrom
		start = max(0, reg.Beg-1)
		end = int(h.Refs[current].Length)
		if reg.End != 0 {
			end = min(end, reg.End)
		}
		if start > end {
			return fmt.Errorf("interval outside reference")
		}
		if start > 0 || end < int(h.Refs[current].Length) {
			name = fmt.Sprintf("%s:%d-%d", name, start+1, max(reg.End, end))
		}
		bases = bytes.Repeat([]byte{'N'}, end-start)
	}
	flush := func() error {
		if current < 0 {
			return nil
		}
		return emit(current, name, bases)
	}
	for {
		rec, err := r.Read()
		if err == io.EOF {
			return flush()
		}
		if err != nil {
			return err
		}
		id := h.RefIndex(rec.RName)
		if o.Region != "" {
			if id != current || int(rec.Pos) > end || int(rec.Pos)-1+max(1, rec.Cigar.ReferenceLength()) <= start {
				continue
			}
		} else if id != current {
			if err := flush(); err != nil {
				return err
			}
			current = id
			if id >= 0 {
				name = rec.RName
				bases = bytes.Repeat([]byte{'N'}, int(h.Refs[id].Length))
			}
		}
		if id >= 0 {
			if err := reconstructMD(rec, bases, start); err != nil {
				return err
			}
		}
	}
}
