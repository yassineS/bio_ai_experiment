package samtools

import (
	"cmp"
	"math"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

type mergeEnd struct {
	ref     int
	pos     int64
	reverse bool
}
type mergeTemplate struct {
	left, right                   mergeEnd
	library, cell, molecule, name string
	upper                         bool
}

// Template coordinates include soft clips but not hard clips.
func mergeEndpoint(pos int64, cigar sam.Cigar, reverse bool) int64 {
	if reverse {
		pos += int64(max(1, cigar.ReferenceLength())) - 1
	}
	for i := range cigar {
		j := i
		if reverse {
			j = len(cigar) - 1 - i
		}
		op := cigar[j]
		switch op.Char() {
		case 'H':
			continue
		case 'S':
			if reverse {
				pos += int64(op.Length())
			} else {
				pos -= int64(op.Length())
			}
		default:
			return pos
		}
	}
	return pos
}

func mergeTemplateLess(h *sam.Header, refs map[string]int) func(*sam.Record, *sam.Record) bool {
	libraries := map[string]string{}
	for _, rg := range h.ReadGroups {
		for _, field := range rg.Extra {
			if field.Tag == "LB" {
				libraries[rg.ID] = field.Value
			}
		}
	}
	key := func(r *sam.Record) mergeTemplate {
		str := func(tag string) string { v, _ := r.GetAux(tag); s, _ := v.String(); return s }
		a := mergeEnd{math.MaxInt32, math.MaxInt64, false}
		b := a
		if !r.IsUnmapped() {
			a.ref = refID(r.RName, refs)
			a.reverse = r.Flag&sam.FlagReverse != 0
			a.pos = mergeEndpoint(r.Pos, r.Cigar, a.reverse)
		}
		if r.IsPaired() && !r.IsMateUnmapped() {
			mate := r.RNext
			if mate == "=" {
				mate = r.RName
			}
			b.ref = refID(mate, refs)
			b.reverse = r.Flag&sam.FlagMateReverse != 0
			cigar, _ := sam.ParseCigar(str("MC"))
			b.pos = mergeEndpoint(r.PNext, cigar, b.reverse)
		}
		upper := a.ref > b.ref || a.ref == b.ref && (a.pos > b.pos || a.pos == b.pos && a.reverse)
		if upper {
			a, b = b, a
		}
		mi := str("MI")
		if n := len(mi); n >= 2 && mi[n-2] == '/' {
			mi = mi[:n-2]
		}
		return mergeTemplate{a, b, libraries[str("RG")], str("CB"), mi, r.QName, upper}
	}
	return func(a, b *sam.Record) bool {
		x, y := key(a), key(b)
		if c := cmp.Or(cmp.Compare(x.left.ref, y.left.ref), cmp.Compare(x.right.ref, y.right.ref), cmp.Compare(x.left.pos, y.left.pos), cmp.Compare(x.right.pos, y.right.pos)); c != 0 {
			return c < 0
		}
		if x.left.reverse != y.left.reverse {
			return x.left.reverse
		}
		if x.right.reverse != y.right.reverse {
			return x.right.reverse
		}
		if c := cmp.Or(cmp.Compare(x.library, y.library), cmp.Compare(x.cell, y.cell), cmp.Compare(x.molecule, y.molecule), cmp.Compare(x.name, y.name)); c != 0 {
			return c < 0
		}
		return !x.upper && y.upper
	}
}
