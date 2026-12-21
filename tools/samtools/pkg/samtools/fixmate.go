package samtools

import (
	"errors"
	"fmt"
	"io"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// FixmateOptions selects mate repairs and optional template tags.
type FixmateOptions struct {
	AddMateScore, AddMateCigar, RemoveUnmapped bool
	DisableFR, BaseMods, NoPG                  bool
	Sanitize                                   string
	Threads                                    int
}

// FixmateFile repairs consecutive name groups with format-aware input and output.
func FixmateFile(path string, input AlignmentInput, dest AlignmentOutput, o FixmateOptions) error {
	// Reject invalid options before opening or truncating an output file.
	if _, err := parseChecksumSanitize(o.Sanitize); err != nil {
		return err
	}
	r, err := input.open(path, dest.Reference, dest.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	h := r.Header()
	for _, line := range h.Lines {
		if line.Tag == "HD" {
			if order, _ := line.Get("SO"); order == "coordinate" {
				return fmt.Errorf("coordinate sorted input is not supported; collate or sort by name first")
			}
		}
	}
	if !o.NoPG {
		dest.addProgram(h)
	}
	return dest.write(h, func(w sam.Writer) error { return fixTemplates(r, w, o) })
}

// Fixmate reads name-grouped SAM or BAM and writes repaired BAM.
func Fixmate(in io.Reader, out io.Writer, o FixmateOptions) error {
	r, err := sam.NewReader(in)
	if err != nil {
		return err
	}
	w, err := sam.NewBAMWriterOptions(out, sam.BAMWriterOptions{Threads: o.Threads})
	if err != nil {
		return err
	}
	if err = w.WriteHeader(r.Header()); err == nil {
		err = fixTemplates(r, w, o)
	}
	return errors.Join(err, w.Close())
}

func fixTemplates(r sam.Reader, w sam.Writer, o FixmateOptions) error {
	if o.Sanitize == "" {
		o.Sanitize = "all"
	}
	clean, err := checksumSanitizer(o.Sanitize, r.Header())
	if err != nil {
		return err
	}
	var group []*sam.Record
	for {
		rec, err := r.Read()
		if err == io.EOF {
			return fixTemplate(group, w, o)
		}
		if err != nil {
			return err
		}
		if len(group) != 0 && group[0].QName != rec.QName {
			if err := fixTemplate(group, w, o); err != nil {
				return err
			}
			clear(group)
			group = group[:0]
		}
		if clean != nil {
			if err := clean(rec); err != nil {
				return err
			}
		}
		group = append(group, rec)
	}
}

// Keep the original order, even if a supplementary alignment occurs
// before or between its two primaries.
func fixTemplate(group []*sam.Record, w sam.Writer, o FixmateOptions) error {
	const extra = sam.FlagSecondary | sam.FlagSupplementary
	var primary [2]*sam.Record
	var first *sam.Record
	paired := false
	for _, r := range group {
		if r.Flag&extra != 0 {
			continue
		}
		primary[(r.Flag>>7)&1] = r
		if o.BaseMods {
			fixModTags(nil, r)
		}
		if first == nil {
			first = r
			continue
		}
		paired = true
		fixPair(first, r, o)
	}
	if first != nil && !paired {
		fixSingleton(first)
	}
	for _, r := range group {
		if r.Flag&extra != 0 {
			idx := (r.Flag >> 7) & 1
			if mate := primary[1-idx]; mate != nil && r.IsPaired() && r.Flag&sam.FlagSupplementary != 0 {
				syncMateFlags(r, mate)
				r.RNext, r.PNext = mateRName(r.RName, mate.RName), mate.Pos
				syncMQMC(mate, r)
			}
			if o.BaseMods {
				fixModTags(primary[idx], r)
			}
		}
		if o.RemoveUnmapped && (r.IsUnmapped() || r.Flag&sam.FlagSecondary != 0) {
			continue
		}
		if err := w.Write(r); err != nil {
			return err
		}
	}
	return nil
}

func fixSingleton(r *sam.Record) {
	r.Flag &^= sam.FlagMateReverse | sam.FlagProperPair
	r.RNext, r.PNext, r.TLen = "*", 0, 0
}

func templateCigar(a, b *sam.Record) {
	if a.IsUnmapped() || b.IsUnmapped() || a.RName != b.RName || a.Pos < 1 || b.Pos < 1 {
		return
	}
	if a.Pos > b.Pos {
		a, b = b, a
	}
	segment := func(r *sam.Record) string {
		part, strand := "2", "F"
		if r.IsRead1() {
			part = "1"
		}
		if r.Flag&sam.FlagReverse != 0 {
			strand = "R"
		}
		return part + strand + strings.TrimSuffix(r.Cigar.String(), "*")
	}
	a.Aux = stripAuxTags(a.Aux, "ct")
	b.Aux = stripAuxTags(b.Aux, "ct")
	setAuxString(a, "ct", fmt.Sprintf("%s%dT%s", segment(a), b.Pos-1-bamEndposExcl0(a), segment(b)))
}

// fixPair patches the two records of a name-pair to make their
// mate-related fields consistent. Both records' QName already match.
func fixPair(a, b *sam.Record, opts FixmateOptions) {
	a.Flag |= sam.FlagPaired
	b.Flag |= sam.FlagPaired
	if a.IsUnmapped() && b.IsMapped() {
		a.RName, a.Pos = b.RName, b.Pos
	}
	if b.IsUnmapped() && a.IsMapped() {
		b.RName, b.Pos = a.RName, a.Pos
	}
	// Mate-related flag fixups.
	syncMateFlags(a, b)
	syncMateFlags(b, a)

	// RNext / PNext / TLen.
	a.RNext = mateRName(a.RName, b.RName)
	a.PNext = b.Pos
	b.RNext = mateRName(b.RName, a.RName)
	b.PNext = a.Pos
	// TLEN/ISIZE, computed exactly as bam_mate.c does with a = the FIRST
	// record in file order (upstream "pre") and b = the SECOND ("cur").
	aTLen, bTLen := computeTLen(a, b)
	a.TLen = aTLen
	b.TLen = bTLen

	// MQ (mate MAPQ) and MC (mate CIGAR) are written BY DEFAULT, matching
	// upstream sync_mq_mc (called unconditionally from sync_mate for every
	// pair). The gating mirrors bam_mate.c exactly:
	//   - MQ is appended to dest only when the SOURCE (mate) is mapped.
	//   - MC is appended to dest when either the source OR dest is mapped.
	syncMQMC(a, b)
	syncMQMC(b, a)

	if opts.AddMateCigar {
		templateCigar(a, b)
	}
	if !opts.DisableFR {
		left, right := a, b
		if fivePrime(left) > fivePrime(right) {
			left, right = right, left
		}
		if left.IsUnmapped() || right.IsUnmapped() || left.RName != right.RName || left.Flag&sam.FlagReverse != 0 || right.Flag&sam.FlagReverse == 0 {
			a.Flag &^= sam.FlagProperPair
			b.Flag &^= sam.FlagProperPair
		}
	}
	if opts.RemoveUnmapped {
		if a.IsUnmapped() {
			b.Flag &^= sam.FlagProperPair | sam.FlagMateReverse
		}
		if b.IsUnmapped() {
			a.Flag &^= sam.FlagProperPair | sam.FlagMateReverse
		}
	}
	if opts.AddMateScore {
		a.Aux = stripAuxTags(a.Aux, "ms")
		b.Aux = stripAuxTags(b.Aux, "ms")
		setAuxInt(a, "ms", int64(mateScore(b)))
		setAuxInt(b, "ms", int64(mateScore(a)))
	}
}

// syncMQMC writes dest's MQ (mate MAPQ) and MC (mate CIGAR) aux tags from src,
// matching upstream bam_mate.c sync_mq_mc EXACTLY:
//   - MQ: copied from src->core.qual, but only when src is mapped.
//   - MC: src's CIGAR string, added when either src OR dest is mapped
//     (an all-unmapped pair gets no MC, as upstream leaves it out).
//
// Existing MQ/MC tags on dest are replaced (setAuxInt/setAuxString overwrite).
// An unmapped record's CIGAR renders as "*" (Cigar.String()), matching how
// bam_format_cigar emits a 0-length CIGAR for an unmapped read.
func syncMQMC(src, dest *sam.Record) {
	srcMapped := !src.IsUnmapped()
	destMapped := !dest.IsUnmapped()
	if srcMapped {
		dest.Aux = stripAuxTags(dest.Aux, "MQ")
		setAuxInt(dest, "MQ", int64(src.MapQ))
	}
	if srcMapped || destMapped {
		dest.Aux = stripAuxTags(dest.Aux, "MC")
		setAuxString(dest, "MC", src.Cigar.String())
	}
}

// syncMateFlags copies the mate-state bits from src into dst's mate
// flags. Specifically: dst's 0x8 mirrors src's 0x4, and dst's 0x20
// mirrors src's 0x10.
func syncMateFlags(dst, src *sam.Record) {
	if src.IsUnmapped() {
		dst.Flag |= sam.FlagMateUnmapped
	}
	if src.Flag&sam.FlagReverse != 0 {
		dst.Flag |= sam.FlagMateReverse
	} else {
		dst.Flag &^= sam.FlagMateReverse
	}
}

// mateRName returns "=" when both mates align to the same reference,
// otherwise it returns the mate's reference name verbatim.
func mateRName(self, mate string) string {
	if mate == "" || mate == "*" {
		return "*"
	}
	if mate == self && self != "" && self != "*" {
		return "="
	}
	return mate
}

// computeTLen returns the signed template lengths (a.TLen, b.TLen) for a pair,
// reproducing bam_mate.c exactly (a = the FIRST record in file order, upstream
// "pre"; b = the SECOND, "cur"). Upstream uses strand-aware 5' ends with
// bam_endpos (the 0-based EXCLUSIVE end, pos0 + reference-consumed length):
//
//	cur5 = cur.reverse ? bam_endpos(cur) : cur.pos
//	pre5 = pre.reverse ? bam_endpos(pre) : pre.pos
//	cur.isize = pre5 - cur5
//	pre.isize = cur5 - pre5
//
// TLEN is 0 when either read OR its mate is unmapped, or when the two are on
// different references. Both records are guaranteed to be mapped here for a
// non-zero result, so bam_endpos never falls back to the rlen==0 case in a way
// that diverges from EndPosition (see bamEndposExcl0).
func computeTLen(a, b *sam.Record) (int64, int64) {
	if a.IsUnmapped() || b.IsUnmapped() {
		return 0, 0
	}
	if a.IsMateUnmapped() || b.IsMateUnmapped() {
		return 0, 0
	}
	if a.RName == "" || a.RName != b.RName {
		return 0, 0
	}
	pre5 := fivePrime(a)
	cur5 := fivePrime(b)
	// a == pre, b == cur.
	aTLen := cur5 - pre5 // pre.isize
	bTLen := pre5 - cur5 // cur.isize
	return aTLen, bTLen
}

// fivePrime returns the strand-aware 5' end coordinate upstream uses for TLEN:
// the alignment's own POS on the forward strand, or bam_endpos (0-based
// exclusive end) on the reverse strand. Both are returned in the same
// coordinate frame so their difference is the signed insert size.
func fivePrime(r *sam.Record) int64 {
	if r.Flag&sam.FlagReverse != 0 {
		return bamEndposExcl0(r)
	}
	// r.Pos is 1-based; bam_endpos is 0-based exclusive. They differ by a
	// constant +1 that cancels in the TLEN subtraction, so using r.Pos (which
	// keeps the frame of EndPosition below) yields the identical difference.
	return r.Pos - 1
}

// bamEndposExcl0 returns the 0-based exclusive end coordinate (htslib
// bam_endpos): pos0 + max(reference-consumed CIGAR length, 1). For a mapped
// record this equals EndPosition() (1-based inclusive) numerically, but the
// helper spells out the bam_endpos semantics used by the TLEN computation.
func bamEndposExcl0(r *sam.Record) int64 {
	rlen := int64(r.Cigar.ReferenceLength())
	if rlen == 0 {
		rlen = 1
	}
	return (r.Pos - 1) + rlen
}

// mateScore is the sum of every base quality >= 15 in the read,
// matching upstream's `bam_aux_get_str("ms")` definition.
func mateScore(r *sam.Record) int {
	if len(r.Qual) == 0 {
		return 255 * r.SeqLength()
	}
	score := 0
	for _, q := range r.Qual {
		if q >= 15 {
			score += int(q)
		}
	}
	return score
}

// setAuxString sets or replaces a 'Z'-typed aux tag.
func setAuxString(r *sam.Record, tag, value string) {
	for i, a := range r.Aux {
		if a.Tag == tag {
			r.Aux[i].Type = 'Z'
			r.Aux[i].Value = value
			return
		}
	}
	r.Aux = append(r.Aux, sam.Aux{Tag: tag, Type: 'Z', Value: value})
}

// setAuxInt sets or replaces an integer-typed aux tag.
func setAuxInt(r *sam.Record, tag string, value int64) {
	for i, a := range r.Aux {
		if a.Tag == tag {
			r.Aux[i].Type = 'i'
			r.Aux[i].Value = value
			return
		}
	}
	r.Aux = append(r.Aux, sam.Aux{Tag: tag, Type: 'i', Value: value})
}
