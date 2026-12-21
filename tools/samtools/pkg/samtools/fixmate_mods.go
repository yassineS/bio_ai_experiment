package samtools

import (
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// fixModTags validates modification offsets against the original read.
// Supplementary alignments may still carry the primary's unclipped offsets.
func fixModTags(primary, r *sam.Record) {
	mm, ml, mn := -1, -1, -1
	for i, a := range r.Aux {
		switch a.Tag {
		case "MM", "Mm":
			r.Aux[i].Tag = "MM"
			mm = i
		case "ML", "Ml":
			r.Aux[i].Tag = "ML"
			ml = i
		case "MN":
			mn = i
		}
	}
	if mm < 0 && ml < 0 && mn < 0 {
		return
	}
	defer r.InvalidateAuxIndex()
	drop := func() { r.Aux = stripAuxTags(r.Aux, "MM", "Mm", "ML", "Ml", "MN") }
	if mm < 0 || r.Aux[mm].Type != 'Z' {
		drop()
		return
	}
	size := r.SeqLength()
	original := int64(-1)
	if mn >= 0 {
		if n, ok := r.Aux[mn].Int(); ok {
			original = n
		}
	}
	left, right := 0, 0
	if c := r.Cigar; len(c) > 0 {
		if c[0].Char() == 'H' {
			left = int(c[0].Length())
		}
		if len(c) > 1 && c[len(c)-1].Char() == 'H' {
			right = int(c[len(c)-1].Length())
		}
		if r.Flag&sam.FlagReverse != 0 {
			left, right = right, left
		}
	}
	source := r
	if original == int64(size) {
		left, right = 0, 0
	} else if primary != nil {
		if primary.SeqLength() != size+left+right {
			drop()
			return
		}
		source = primary
	} else if left+right != 0 || original > 0 {
		drop()
		return
	}
	var probs []any
	if ml >= 0 {
		a := r.Aux[ml]
		if a.Type != 'B' || a.ArrayType != 'C' {
			drop()
			return
		}
		probs = a.ArrayValues
	}
	raw, _ := r.Aux[mm].String()
	trimmed, scores, ok := trimModOffsets(source, raw, probs, ml >= 0, left, right)
	if !ok {
		drop()
		return
	}
	if left+right > 0 {
		r.Aux[mm].Value = trimmed
		if ml >= 0 {
			r.Aux[ml].ArrayValues = scores
		}
	}
	if size > 0 && original != int64(size) {
		setAuxInt(r, "MN", int64(size))
	}
}

// The deltas count occurrences of the canonical base, not sequence positions.
// Multi-code groups interleave one ML probability per code at each site.
func trimModOffsets(src *sam.Record, mm string, ml []any, hasML bool, left, right int) (string, []any, bool) {
	var out strings.Builder
	var scores []any
	var counts, lo, hi [256]int
	n := src.SeqLength()
	for i := 0; i < n; i++ {
		b := src.SeqBaseAt(i)
		if src.Flag&sam.FlagReverse != 0 {
			b = src.SeqBaseAt(n - 1 - i)
			switch b {
			case 'A':
				b = 'T'
			case 'T':
				b = 'A'
			case 'C':
				b = 'G'
			case 'G':
				b = 'C'
			}
		}
		counts[b]++
		if i < left {
			lo[b]++
		}
		if i < n-right {
			hi[b]++
		}
	}
	counts['N'], lo['N'], hi['N'] = n, left, n-right
	counts['U'], lo['U'], hi['U'] = counts['T'], lo['T'], hi['T']
	offset := 0
	for mm != "" {
		group, tail, ok := strings.Cut(mm, ";")
		if !ok || len(group) < 3 || !strings.ContainsRune("ACGTUN", rune(group[0])) || (group[1] != '+' && group[1] != '-') {
			return "", nil, false
		}
		mm = tail
		head, deltas, has := strings.Cut(group, ",")
		codes := strings.TrimSuffix(strings.TrimSuffix(head[2:], "?"), ".")
		width := len(codes)
		if width == 0 {
			return "", nil, false
		}
		if _, err := strconv.ParseUint(codes, 10, 31); err == nil {
			width = 1
		} else {
			for _, c := range codes {
				if !(c >= 'A' && c <= 'Z' || c >= 'a' && c <= 'z') {
					return "", nil, false
				}
			}
		}
		out.WriteString(head)
		base := head[0]
		pos, last := -1, lo[base]-1
		for has {
			var token string
			token, deltas, has = strings.Cut(deltas, ",")
			delta, err := strconv.ParseUint(token, 10, 31)
			if err != nil {
				return "", nil, false
			}
			pos += 1 + int(delta)
			if pos >= counts[base] || hasML && offset+width > len(ml) {
				return "", nil, false
			}
			if pos >= lo[base] && pos < hi[base] {
				out.WriteByte(',')
				out.WriteString(strconv.Itoa(pos - last - 1))
				last = pos
				if hasML {
					scores = append(scores, ml[offset:offset+width]...)
				}
			}
			offset += width
		}
		out.WriteByte(';')
	}
	return out.String(), scores, !hasML || offset == len(ml)
}
