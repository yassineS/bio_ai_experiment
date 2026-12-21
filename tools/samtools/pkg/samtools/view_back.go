package samtools

import (
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"strings"
)

// collapseBack folds overlapping query segments and their quality scores.
// Invalid rewinds mark the read unmapped without partially editing it.
func collapseBack(r *sam.Record) {
	if r.Flag&4 != 0 {
		return
	}
	found := false
	for _, op := range r.Cigar {
		if op.Op() == sam.CigarBack {
			found = true
			break
		}
	}
	if !found {
		return
	}
	cigar := make(sam.Cigar, 0, len(r.Cigar))
	seq := []byte(r.Seq)
	q := append([]byte(nil), r.Qual...)
	src, dst, end := 0, 0, 0
	for i, op := range r.Cigar {
		n := int(op.Length())
		if op.Op() == sam.CigarBack {
			if i == 0 {
				r.Flag |= 4
				return
			}
			if i == len(r.Cigar)-1 {
				break
			}
			if n > dst {
				r.Flag |= 4
				return
			}
			end, dst = dst, dst-n
			for n > 0 {
				last := len(cigar) - 1
				prev := cigar[last]
				if strings.IndexByte("MIS=X", prev.Char()) >= 0 {
					if int(prev.Length()) > n {
						cigar[last] -= sam.CigarOp(n << 4)
						break
					}
					n -= int(prev.Length())
				}
				cigar = cigar[:last]
			}
			continue
		}
		if len(cigar) > 0 && cigar[len(cigar)-1].Op() == op.Op() {
			cigar[len(cigar)-1] += op &^ 15
		} else {
			cigar = append(cigar, op)
		}
		if strings.IndexByte("MIS=X", op.Char()) < 0 {
			continue
		}
		if src+n > len(seq) || len(q) != 0 && src+n > len(q) {
			r.Flag |= 4
			return
		}
		for ; n > 0; n-- {
			if dst >= end {
				seq[dst] = seq[src]
				if len(q) > 0 {
					q[dst] = q[src]
				}
			} else if len(q) > 0 {
				if seq[dst] == seq[src] {
					q[dst] = max(q[dst], q[src])
				} else if q[dst] < q[src] {
					seq[dst] = seq[src]
					q[dst] = q[src] - q[dst]
				} else {
					q[dst] -= q[src]
				}
			}
			dst++
			src++
		}
	}
	r.Seq, r.Cigar = string(seq[:dst]), cigar
	if len(q) > 0 {
		r.Qual = q[:dst]
	}
}
