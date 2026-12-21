// Package samtools — markdup implementation.
//
// Mirrors `samtools markdup`. The algorithm follows upstream's bam_markdup.c:
//
//  1. Compute a per-record "pair key" comprised of:
//     (this_ref, this_unclipped_coord, other_ref, other_unclipped_coord,
//     orientation, leftmost-of-pair flag, read_group, barcode).
//     For singleton (mate unmapped) records a single-end key is used instead:
//     (this_ref, this_unclipped_coord, orientation, read_group, barcode).
//  2. All records sharing a key form a duplicate bucket. Within each bucket
//     the record with the **highest sum of base qualities >= 15** is kept;
//     every other record in the bucket gets the 0x400 (duplicate) flag set.
//  3. By default supplementary/secondary records are emitted untouched. Under
//     `-S` they inherit the duplicate state of their primary mate via a
//     (qname → dup) lookup built during pass 1.
package samtools

import (
	"bufio"
	"bytes"
	"fmt"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"io"
	"math"
	"os"
	"strconv"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// MarkdupMode selects which keying scheme upstream uses.
type MarkdupMode int

const (
	// MarkdupModeTemplate matches `-s t` (the default): orientation is
	// decided by the leftmost mate's strand.
	MarkdupModeTemplate MarkdupMode = iota
	// MarkdupModeSequence matches `-s s`: orientation always reflects the
	// record's own strand.
	MarkdupModeSequence
	// MarkdupModeTemplatePos matches `-s tp`: a template-keyed run that
	// additionally uses position-resolved tie-breaks. We fold it into
	// MarkdupModeTemplate.
	MarkdupModeTemplatePos
)

// MarkdupOptions configures Markdup.
type MarkdupOptions struct {
	IncludeFails, DuplicateCount, NoMultiDup, UseReadGroups         bool
	BarcodeTag, BarcodeRegex, ReadCoords, CoordsOrder, UMISeparator string
	BarcodeName, MoveUMI                                            bool
	Input                                                           AlignmentInput
	Output                                                          AlignmentOutput
	WriteIndex                                                      bool
	path                                                            string
	groups                                                          *markdupGroups

	// RemoveDups drops marked records from the output instead of just
	// flagging them.
	RemoveDups bool
	// MaxDist is upstream's `-d` optical-duplicate distance. When greater
	// than zero, each flagged duplicate is compared to the chosen original by
	// Illumina read-name tile coordinates; if both axes are within MaxDist the
	// duplicate is counted as optical and tagged dt:Z:SQ, otherwise dt:Z:LB.
	MaxDist int
	// Mode selects the keying scheme. Default zero value is template mode.
	Mode MarkdupMode
	// TmpDir selects the temporary prefix for spooling stdin.
	TmpDir string
	// MaxLen sets the active duplicate window.
	MaxLen int
	// IncludeFlags requires ALL bits set (--include-flags). Default 0.
	IncludeFlags uint16
	// ExcludeFlags drops records with ANY bit set (--exclude-flags). The
	// default excludes secondary + supplementary + duplicate + qcfail to
	// match upstream's "primary-only" pass.
	ExcludeFlags uint16
	// ClearTags resets duplicate flags and removes do/dt from prior duplicates.
	ClearTags bool
	// AddTag writes the `do` aux tag (qname of the kept record) onto each
	// flagged duplicate.
	AddTag bool
	// Threads sets the BGZF compression worker count from `-@/--threads`. A
	// value above 1 compresses the marked BAM output in parallel; the decoded
	// records are byte-identical to the single-threaded path.
	Threads int
	// Supp mirrors upstream's `-S`: when set, supplementary, secondary and
	// mate-unmapped non-primary alignments whose primary was flagged as a
	// duplicate are themselves flagged (and counted under "DUPLICATE NON
	// PRIMARY"). When clear — the upstream default — non-primary records are
	// never marked, even if a same-qname primary is a duplicate.
	Supp bool
	// Stats requests the summary statistics report (upstream `-s`). When
	// StatsFile is empty the report goes to StatsWriter (typically stderr);
	// otherwise it is written to StatsFile.
	Stats bool
	// StatsFile, when non-empty, writes the stats report to the named file
	// (upstream `-f FILE`, which also implies Stats).
	StatsFile string
	// StatsWriter receives the text stats report when Stats is set and
	// StatsFile is empty. A nil value silences the report.
	StatsWriter io.Writer
	// NoPG suppresses CLI program metadata.
	// no-op kept for flag-compat.
	NoPG bool
}

// MarkdupResult summarises a Markdup run. The fields mirror the counters
// upstream's bam_markdup.c prints under `-s`.
type MarkdupResult struct {
	// Reading is the total number of records read from the input.
	Reading int
	// Writing counts records before supplementary removal, as in upstream WRITTEN.
	Writing int
	// Excluded is the number of records skipped from scoring because they hit
	// the exclude mask (secondary, supplementary, unmapped or qcfail).
	Excluded int
	// Examined is the number of primary records processed (after include /
	// exclude flag filtering).
	Examined int
	// Paired is the number of primary records that were paired and had a
	// usable MC tag.
	Paired int
	// Single is the number of singletons keyed (mate unmapped or unpaired).
	Single int
	// DuplicatePair is the number of paired primary records flagged duplicate.
	DuplicatePair int
	// DuplicateSingle is the number of single primary records flagged duplicate.
	DuplicateSingle int
	// DuplicatePairOptical / DuplicateSingleOptical count the optical subset of
	// the paired / single duplicates (nonzero only when MaxDist > 0).
	DuplicatePairOptical   int
	DuplicateSingleOptical int
	// DuplicateNonPrimary is the number of non-primary (supplementary /
	// secondary) records flagged duplicate (nonzero only with Supp).
	DuplicateNonPrimary int
	// DuplicateNonPrimaryOptical is the optical subset of DuplicateNonPrimary.
	DuplicateNonPrimaryOptical int
	// Duplicates is the total number of records flagged as duplicates (0x400
	// added), kept for backward compatibility with existing callers/tests.
	Duplicates int
	// Written counts records actually emitted, including the effect of -rS.
	Written int
}

// ReaderOpener returns a fresh sam.Reader-able io.Reader for each pass. Used
// to support two-pass streaming without seek.
type ReaderOpener func() (io.ReadCloser, error)

// Markdup runs two passes over input and emits marked BAM records.
func Markdup(opener ReaderOpener, out io.Writer, opts MarkdupOptions) (MarkdupResult, error) {
	open := func() (alnio.Reader, error) {
		rc, err := opener()
		if err != nil {
			return nil, err
		}
		r, err := sam.NewReader(rc)
		if err != nil {
			rc.Close()
			return nil, err
		}
		return &markdupReader{r, rc}, nil
	}
	dst := alignmentDestination{dst: out, format: "bam", level: -1, threads: opts.Threads}
	return markdupPasses(open, dst.write, opts)
}

type markdupReader struct {
	sam.Reader
	io.Closer
}

// markdupPasses identifies duplicates by input ordinal, not by name. The
// two ends of a template can compete in different single-end buckets.
func markdupPasses(open func() (alnio.Reader, error), write func(*sam.Header, func(sam.Writer) error) error, opts MarkdupOptions) (MarkdupResult, error) {
	var res MarkdupResult
	rules, err := newMarkdupRules(opts)
	if err != nil {
		return res, err
	}
	br1, err := open()
	if err != nil {
		return res, err
	}
	defer br1.Close()
	hdr := br1.Header()
	for _, field := range hdr.HDFields {
		if field.Tag == "SO" && field.Value == "queryname" {
			return res, fmt.Errorf("queryname sorted, must be sorted by coordinate")
		}
	}
	if opts.UseReadGroups && len(hdr.ReadGroups) == 0 {
		opts.UseReadGroups = false
	}
	groups := newMarkdupGroups(hdr, opts.UseReadGroups)
	if opts.groups != nil {
		*opts.groups = groups
	}
	pairSlots := make(map[markdupKey]*markdupSlot)
	singleSlots := make(map[markdupKey]*markdupSlot)
	losses := make(map[int]*markdupEntry)
	linked := make(map[string]*markdupEntry)
	counts := make(map[int]int)
	mark := func(loser, winner *markdupEntry) {
		loser.parent = winner
		// The supplementary lookup records the first winner, before
		// any later displacement or duplicate-chain retagging.
		if opts.Supp && loser.suppLink && linked[loser.qname] == nil {
			snapshot := *loser
			snapshot.optical = rules.optical(winner.qname, loser.qname)
			linked[loser.qname] = &snapshot
		}
		losses[loser.id] = loser
		if opts.DuplicateCount {
			increment := 1
			if loser.paired == winner.paired && counts[loser.id] > 0 {
				increment = counts[loser.id]
			}
			counts[winner.id] = max(1, counts[winner.id]) + increment
		}
	}
	maxLen := int64(opts.MaxLen)
	if maxLen <= 0 {
		maxLen = 300
	}
	var lastPos int64
	var lastTid int32 = -1
	var inputErr error
	// Track the prefix already flushed by the upstream moving window.
	// On malformed input only that prefix can be sent to stdout.
	var pending []int64
	flushed := 0
	for {
		rec, err := br1.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return res, err
		}
		res.Reading++
		tid := int32(hdr.RefIndex(rec.RName)) + 1
		if tid > 0 && (tid < lastTid || tid == lastTid && rec.Pos < lastPos) {
			inputErr = fmt.Errorf("not in coordinate sorted order")
			break
		}
		if tid != lastTid {
			pending = pending[:0]
		}
		lastTid, lastPos = tid, rec.Pos
		for len(pending) > 0 && pending[0]+maxLen < rec.Pos {
			pending = pending[1:]
		}
		pending = append(pending, rec.Pos-1)
		flushed = res.Reading - len(pending)
		if !primaryEligible(rec, opts) {
			res.Excluded++
			continue
		}
		res.Examined++
		e := &markdupEntry{id: res.Reading, qname: rec.QName, flag: rec.Flag, score: calcScore(rec), paired: hasMate(rec), suppLink: hasSuppLink(rec)}
		key := singleKey(rec, hdr)
		key.ReadGroup = groups.id(rec)
		key.barcode = rules.barcode(rec)
		pos := key.ThisCoord
		pending[len(pending)-1] = pos
		for _, slots := range []map[markdupKey]*markdupSlot{singleSlots, pairSlots} {
			for k, s := range slots {
				if s.tid != tid || s.coord+maxLen < rec.Pos {
					delete(slots, k)
				}
			}
		}
		if slot := singleSlots[key]; slot != nil {
			cur := slot.entry
			switch {
			case e.paired && !cur.paired || !cur.paired && betterSingle(e, cur):
				mark(cur, e)
				slot.entry = e
			case !e.paired:
				mark(e, cur)
			}
		} else {
			singleSlots[key] = &markdupSlot{e, tid, pos}
		}
		if !e.paired {
			res.Single++
			continue
		}
		res.Paired++
		if opts.path != "" {
			if _, ok := mateCigarString(rec); !ok {
				inputErr = fmt.Errorf("no MC tag. Please run samtools fixmate on file first")
				break
			}
			ms, ok := rec.GetAux("ms")
			_, valid := ms.Int()
			e.missingScore = !ok || !valid
		}
		pk, _ := buildKey(rec, opts.Mode, hdr)
		pk.ReadGroup, pk.barcode = key.ReadGroup, key.barcode
		if slot := pairSlots[pk]; slot != nil {
			if (e.missingScore || slot.entry.missingScore) && (e.flag^slot.entry.flag)&sam.FlagQCFail == 0 {
				inputErr = fmt.Errorf("no ms score tag. Please run samtools fixmate on file first")
				break
			}
			if betterPair(e, slot.entry) {
				mark(slot.entry, e)
				slot.entry = e
			} else {
				mark(e, slot.entry)
			}
		} else {
			pairSlots[pk] = &markdupSlot{e, tid, pos}
		}
	}
	if inputErr != nil && (opts.path == "" || opts.Output.Path != "-") {
		return res, inputErr
	}
	if opts.Supp {
		flushed = 0
	}
	rules.resolve(losses)
	br2, err := open()
	if err != nil {
		return res, err
	}
	defer br2.Close()
	h := br2.Header()
	if !opts.NoPG {
		opts.Output.addProgram(h)
	}
	err = write(h, func(w sam.Writer) error {
		for id := 1; ; id++ {
			if inputErr != nil && id > flushed {
				return nil
			}
			rec, err := br2.Read()
			if err == io.EOF {
				return nil
			}
			if err != nil {
				return err
			}
			if opts.ClearTags && rec.Flag&sam.FlagDuplicate != 0 {
				rec.Flag &^= sam.FlagDuplicate
				rec.Aux = stripAuxTags(rec.Aux, "do", "dt")
				rebuildAuxIndex(rec)
			}
			nonPrimary := rec.Flag&(sam.FlagSecondary|sam.FlagSupplementary|sam.FlagUnmapped) != 0
			alreadyMarked := rec.Flag&sam.FlagDuplicate != 0
			e := losses[id]
			if opts.Supp && nonPrimary {
				e = linked[rec.QName]
			}
			if e != nil {
				rec.Flag |= sam.FlagDuplicate
				if opts.AddTag {
					setAuxStringMD(rec, "do", e.parent.qname)
				}
				if opts.MaxDist > 0 {
					kind := "LB"
					if e.optical {
						kind = "SQ"
					}
					setAuxStringMD(rec, "dt", kind)
				}
				res.addLoss(e, nonPrimary)
			}
			if opts.DuplicateCount {
				if rec.Flag&sam.FlagDuplicate == 0 {
					setAuxInt(rec, "dc", int64(max(1, counts[id])))
				} else if opts.Supp {
					rec.Aux = stripAuxTags(rec.Aux, "dc")
				}
			}
			if opts.MoveUMI {
				rules.move(rec)
			}
			drop := opts.RemoveDups && rec.Flag&sam.FlagDuplicate != 0
			// WRITTEN counts the first pass, before -S removes newly
			// marked supplementary, secondary and unmapped alignments.
			countDrop := drop && (!nonPrimary || alreadyMarked)
			if !countDrop {
				res.Writing++
			}
			if opts.UseReadGroups {
				groups.record(rec, e, nonPrimary, countDrop, opts)
			}
			if drop {
				continue
			}
			if err := w.Write(rec); err != nil {
				return err
			}
			res.Written++
		}
	})
	if inputErr != nil {
		return res, inputErr
	}
	res.Duplicates = res.DuplicatePair + res.DuplicateSingle + res.DuplicateNonPrimary
	if err != nil {
		return res, err
	}
	return res, writeMarkdupStats(opts, &res)
}

func (r *MarkdupResult) addLoss(e *markdupEntry, nonPrimary bool) {
	switch {
	case nonPrimary:
		r.DuplicateNonPrimary++
		if e.optical {
			r.DuplicateNonPrimaryOptical++
		}
	case e.paired:
		r.DuplicatePair++
		if e.optical {
			r.DuplicatePairOptical++
		}
	default:
		r.DuplicateSingle++
		if e.optical {
			r.DuplicateSingleOptical++
		}
	}
}

// markdupKey is the bucket key. For singletons OtherRef/OtherCoord are zero
// and Single==1 — keeping single and paired keys partitioned even if they
// happen to collide on (this_ref,this_coord).
type markdupKey struct {
	barcode     string
	ThisRef     int32
	ThisCoord   int64
	OtherRef    int32
	OtherCoord  int64
	Orientation int8
	Leftmost    int8
	Single      int8
	ReadGroup   int32
}

// markdupSlot is the current winner held in a coordinate-windowed hash. It
// carries the winning entry plus the reference id and coordinate used to purge
// the slot once the sweep front has moved more than MaxLen past it.
type markdupSlot struct {
	entry *markdupEntry
	tid   int32
	coord int64
}

type markdupEntry struct {
	id                    int
	parent                *markdupEntry
	optical, missingScore bool
	qname                 string
	flag                  uint16
	score                 int64
	paired                bool
	// suppLink records whether this record carries the links upstream uses to
	// gate supplementary-duplicate marking (an SA or XA aux tag, or a flagged
	// unmapped mate). Only when the *chosen duplicate* primary has suppLink set
	// does upstream add the qname to its dup_hash, so a non-primary alignment
	// is marked under -S only in that case.
	suppLink bool
}

// singleKey returns the upstream "single_key" for rec — the key used in
// the single-end duplicate hash that every primary record participates in.
func singleKey(rec *sam.Record, hdr *sam.Header) markdupKey {
	thisRef := int32(hdr.RefIndex(rec.RName)) + 1
	var coord int64
	var orient int8
	if rec.Flag&sam.FlagReverse != 0 {
		coord = unclippedEnd(rec)
		orient = mdOrientRR
	} else {
		coord = unclippedStart(rec)
		orient = mdOrientFF
	}
	return markdupKey{
		ThisRef:     thisRef,
		ThisCoord:   coord,
		Orientation: orient,
		Single:      1,
	}
}

// betterPair reports whether a should replace incumbent b in a PAIR bucket.
// It mirrors upstream's pair-hash swap (bam_markdup.c ~1795): the higher score
// wins, and an exact score tie is broken by lexicographically smaller qname
// (tie_add = +1 when qname(a) < qname(b), so a swaps in). a is the newer
// arrival, b the incumbent.
func betterPair(a, b *markdupEntry) bool {
	if (a.flag^b.flag)&sam.FlagQCFail != 0 {
		return a.flag&sam.FlagQCFail == 0
	}
	if a.score != b.score {
		return a.score > b.score
	}
	return a.qname < b.qname
}

// betterSingle reports whether a should replace incumbent b in the SINGLE hash.
// Upstream's single-hash swap is a STRICT `new_score > old_score`
// (bam_markdup.c ~1901) with NO qname tie-break, so an exact score tie leaves
// the incumbent in place and marks the newcomer as the duplicate.
func betterSingle(a, b *markdupEntry) bool {
	return a.score > b.score
}

const (
	mdOrientFF = 0
	mdOrientFR = 1
	mdOrientRF = 2
	mdOrientRR = 3
	mdLeftLE   = 0
	mdLeftRI   = 1
)

// primaryEligible reports whether the record is EXAMINED (eligible for
// duplicate scoring) rather than EXCLUDED. It mirrors upstream's exclude mask
// SECONDARY|SUPPLEMENTARY|UNMAP|QCFAIL (bam_markdup.c:1692-1699): unmapped
// reads are excluded, but records that merely already carry the duplicate
// flag are NOT — they are re-examined (and, under -c, would have had FDUP
// cleared first).
func primaryEligible(rec *sam.Record, opts MarkdupOptions) bool {
	if opts.IncludeFlags != 0 && rec.Flag&opts.IncludeFlags != opts.IncludeFlags {
		return false
	}
	if opts.ExcludeFlags != 0 && rec.Flag&opts.ExcludeFlags != 0 {
		return false
	}
	if rec.Flag&(sam.FlagSecondary|sam.FlagSupplementary|sam.FlagUnmapped) != 0 || !opts.IncludeFails && rec.Flag&sam.FlagQCFail != 0 {
		return false
	}
	return true
}

// calcScore mirrors upstream's calc_score: sum of base qualities >= 15.
// When the record is part of a mate-mapped pair, the mate's score
// (`ms` aux tag, written by `samtools fixmate -m`) is added so that
// bucket scoring sees the full pair-total — matching upstream's
// new_score = calc_score(read) + get_mate_score(read).
func calcScore(rec *sam.Record) int64 {
	var s int64
	for _, q := range rec.Qual {
		if q >= 15 {
			s += int64(q)
		}
	}
	if hasMate(rec) {
		if a, ok := rec.GetAux("ms"); ok {
			if v, ok := a.Int(); ok {
				s += v
			}
		}
	}
	return s
}

// hasMate mirrors upstream bam_markdup.c has_mate: a record counts as paired
// (participates in the pair hash) only when it is PAIRED, its mate is NOT
// flagged unmapped, and its mate has a real coordinate — i.e. NOT the
// (mtid==-1, mpos==-1) sentinel a fixmate singleton fixup leaves behind. In
// our record model mtid==-1 is RNext "*"/"" and mpos==-1 is PNext 0.
func hasMate(rec *sam.Record) bool {
	if !rec.IsPaired() || rec.IsMateUnmapped() {
		return false
	}
	mateNoRef := rec.RNext == "" || rec.RNext == "*"
	if mateNoRef && rec.PNext == 0 {
		return false
	}
	return true
}

// buildKey returns the bucket key for rec. The second return is true when
// the record is keyed as a singleton.
func buildKey(rec *sam.Record, mode MarkdupMode, hdr *sam.Header) (markdupKey, bool) {
	thisRef := int32(hdr.RefIndex(rec.RName)) + 1 // +1 so zero never appears
	thisCoord := unclippedStart(rec)
	thisEnd := unclippedEnd(rec)
	rev := rec.Flag&sam.FlagReverse != 0

	mateMapped := hasMate(rec)
	if !mateMapped {
		// Singleton key.
		var coord int64
		var orient int8
		if rev {
			coord = thisEnd
			orient = mdOrientRR
		} else {
			coord = thisCoord
			orient = mdOrientFF
		}
		return markdupKey{
			ThisRef:     thisRef,
			ThisCoord:   coord,
			Orientation: orient,
			Single:      1,
		}, true
	}

	// Pair key. We need other (mate) coord/end derived from the MC tag.
	mateRef := mateRefIndex(rec, hdr) + 1
	mateCigar, hasMC := mateCigarString(rec)
	otherCoord := otherUnclippedStart(rec.PNext, mateCigar)
	otherEnd := otherUnclippedEnd(rec.PNext, mateCigar)
	if !hasMC {
		// No MC tag: degrade to PNext-only ends (no unclipping). Upstream
		// errors out here; we keep the bucket so the run completes. This
		// is the "missing MC" code path documented in PARITY_VALIDATION.md.
		otherCoord = int64(rec.PNext)
		otherEnd = int64(rec.PNext)
	}
	mateRev := rec.Flag&sam.FlagMateReverse != 0

	var leftmost bool
	if thisRef != mateRef {
		leftmost = thisRef < mateRef
	} else {
		if rev == mateRev {
			if !rev {
				leftmost = thisCoord <= otherCoord
			} else {
				leftmost = thisEnd <= otherEnd
			}
		} else {
			if rev {
				leftmost = thisEnd <= otherCoord
			} else {
				leftmost = thisCoord <= otherEnd
			}
		}
	}

	var orient int8
	switch mode {
	case MarkdupModeSequence:
		orient = sequenceOrient(rev, mateRev, leftmost)
		// In sequence mode, both coords use their own strand's unclipped point.
		if rev {
			thisCoord = thisEnd
		}
		if mateRev {
			otherCoord = otherEnd
		}
	default: // template + template-pos
		thisCoord, otherCoord, orient = templateCoords(thisCoord, thisEnd, otherCoord, otherEnd, rev, mateRev, leftmost, rec.IsRead1())
	}
	var left int8 = mdLeftLE
	if !leftmost {
		left = mdLeftRI
	}
	return markdupKey{
		ThisRef:     thisRef,
		ThisCoord:   thisCoord,
		OtherRef:    mateRef,
		OtherCoord:  otherCoord,
		Orientation: orient,
		Leftmost:    left,
	}, false
}

// templateCoords reproduces the upstream MD_MODE_TEMPLATE branch of
// make_pair_key, returning the final this_coord / other_coord / orientation.
func templateCoords(thisCoord, thisEnd, otherCoord, otherEnd int64, rev, mateRev, leftmost, read1 bool) (int64, int64, int8) {
	var orient int8
	if leftmost {
		if rev == mateRev {
			otherCoord = otherEnd
			if !rev {
				if read1 {
					orient = mdOrientFF
				} else {
					orient = mdOrientRR
				}
			} else {
				if read1 {
					orient = mdOrientRR
				} else {
					orient = mdOrientFF
				}
			}
		} else {
			if !rev {
				orient = mdOrientFR
				otherCoord = otherEnd
			} else {
				orient = mdOrientRF
				thisCoord = thisEnd
			}
		}
	} else {
		if rev == mateRev {
			thisCoord = thisEnd
			if !rev {
				if read1 {
					orient = mdOrientRR
				} else {
					orient = mdOrientFF
				}
			} else {
				if read1 {
					orient = mdOrientFF
				} else {
					orient = mdOrientRR
				}
			}
		} else {
			if !rev {
				orient = mdOrientRF
				otherCoord = otherEnd
			} else {
				orient = mdOrientFR
				thisCoord = thisEnd
			}
		}
	}
	return thisCoord, otherCoord, orient
}

// sequenceOrient mirrors the MD_MODE_SEQUENCE orientation table in
// bam_markdup.c.
func sequenceOrient(rev, mateRev, leftmost bool) int8 {
	if leftmost {
		if rev == mateRev {
			if !rev {
				return mdOrientFF
			}
			return mdOrientRR
		}
		if !rev {
			return mdOrientFR
		}
		return mdOrientRF
	}
	if rev == mateRev {
		if !rev {
			return mdOrientRR
		}
		return mdOrientFF
	}
	if !rev {
		return mdOrientRF
	}
	return mdOrientFR
}

// unclippedStart computes the 1-based unclipped start (matches upstream's
// unclipped_start in bam.c — including the "+1 for SAM 1-based" convention).
func unclippedStart(rec *sam.Record) int64 {
	clipped := int64(0)
	for _, op := range rec.Cigar {
		c := op.Char()
		if c == 'S' || c == 'H' {
			clipped += int64(op.Length())
			continue
		}
		break
	}
	return int64(rec.Pos) - clipped
}

// unclippedEnd is the unclipped end position computed from the record's
// own CIGAR.
func unclippedEnd(rec *sam.Record) int64 {
	end := int64(rec.EndPosition())
	clipped := int64(0)
	for i := len(rec.Cigar) - 1; i >= 0; i-- {
		c := rec.Cigar[i].Char()
		if c == 'S' || c == 'H' {
			clipped += int64(rec.Cigar[i].Length())
			continue
		}
		break
	}
	return end + clipped
}

// otherUnclippedStart computes the mate's unclipped start from the MC tag.
func otherUnclippedStart(matePos int64, mateCigar string) int64 {
	clipped := int64(0)
	i := 0
	for i < len(mateCigar) {
		j := i
		for j < len(mateCigar) && mateCigar[j] >= '0' && mateCigar[j] <= '9' {
			j++
		}
		if j == i || j >= len(mateCigar) {
			break
		}
		n, _ := strconv.Atoi(mateCigar[i:j])
		op := mateCigar[j]
		if op == 'S' || op == 'H' {
			clipped += int64(n)
			i = j + 1
			continue
		}
		break
	}
	return int64(matePos) - clipped
}

// otherUnclippedEnd computes the mate's unclipped end from the MC tag.
func otherUnclippedEnd(matePos int64, mateCigar string) int64 {
	refLen := int64(0)
	tailClip := int64(0)
	i := 0
	seenRef := false
	for i < len(mateCigar) {
		j := i
		for j < len(mateCigar) && mateCigar[j] >= '0' && mateCigar[j] <= '9' {
			j++
		}
		if j == i || j >= len(mateCigar) {
			break
		}
		n, _ := strconv.Atoi(mateCigar[i:j])
		op := mateCigar[j]
		switch op {
		case 'M', 'D', 'N', '=', 'X':
			refLen += int64(n)
			seenRef = true
			tailClip = 0
		case 'S', 'H':
			if seenRef {
				tailClip += int64(n)
			}
		}
		i = j + 1
	}
	if refLen == 0 {
		return int64(matePos)
	}
	return int64(matePos) + refLen - 1 + tailClip
}

// mateCigarString extracts the MC aux tag string.
func mateCigarString(rec *sam.Record) (string, bool) {
	a, ok := rec.GetAux("MC")
	if !ok {
		return "", false
	}
	if s, ok := a.String(); ok {
		return s, true
	}
	return "", false
}

// mateRefIndex returns the mate's reference index (0-based), or -1 if
// unknown. Handles the SAM "=" same-chromosome shortcut.
func mateRefIndex(rec *sam.Record, hdr *sam.Header) int32 {
	name := rec.RNext
	if name == "=" {
		name = rec.RName
	}
	if name == "" || name == "*" {
		return -1
	}
	return int32(hdr.RefIndex(name))
}

// stripAuxTags returns aux with any of the named tags removed.
func stripAuxTags(aux []sam.Aux, tags ...string) []sam.Aux {
	if len(aux) == 0 {
		return aux
	}
	want := make(map[string]struct{}, len(tags))
	for _, t := range tags {
		want[t] = struct{}{}
	}
	out := aux[:0]
	for _, a := range aux {
		if _, drop := want[a.Tag]; drop {
			continue
		}
		out = append(out, a)
	}
	return out
}

// setAuxStringMD sets or replaces a 'Z'-typed aux tag on rec.
// Implemented inline so we don't depend on fixmate.go's package-private
// helper.
func setAuxStringMD(rec *sam.Record, tag, val string) {
	for i, a := range rec.Aux {
		if a.Tag == tag {
			rec.Aux[i].Type = 'Z'
			rec.Aux[i].Value = val
			return
		}
	}
	rec.Aux = append(rec.Aux, sam.Aux{Tag: tag, Type: 'Z', Value: val})
}

// hasSuppLink reports whether rec carries an SA or XA aux tag or has an
// unmapped mate. Upstream's add_duplicate only registers a duplicate's qname
// in the dup_hash (used to mark non-primary alignments under -S) when one of
// these holds, so only such duplicates can propagate to their supplementary /
// secondary alignments.
func hasSuppLink(rec *sam.Record) bool {
	if rec.IsPaired() && rec.IsMateUnmapped() {
		return true
	}
	if _, ok := rec.GetAux("SA"); ok {
		return true
	}
	if _, ok := rec.GetAux("XA"); ok {
		return true
	}
	return false
}

// ----- Optical-duplicate detection (-d) -------------------------------------

// markdupCoords holds the parsed Illumina read-name coordinates: the x/y
// tile coordinates and the [0,tEnd) prefix (machine/run/flowcell/lane/tile)
// that must match between two read names for them to be on the same tile.
type markdupCoords struct {
	x, y int64
	tEnd int
}

// parseMarkdupCoords reproduces upstream bam_markdup.c get_coordinates_colons:
// it counts the colon separators in qname and, for the recognised Illumina
// layouts (3, 4, 6 or 7 colons), extracts the x and y coordinates and the
// prefix length used as the same-tile test. It returns ok=false when the name
// does not match a known layout or a coordinate cannot be parsed.
func parseMarkdupCoords(qname string) (markdupCoords, bool) {
	sep := 0
	xpos, ypos := 0, 0
	for pos := 0; pos < len(qname); pos++ {
		if qname[pos] != ':' {
			continue
		}
		sep++
		switch sep {
		case 2:
			xpos = pos + 1
		case 3:
			ypos = pos + 1
		case 4: // HiSeq style names
			xpos = ypos
			ypos = pos + 1
		case 5: // Newer Illumina format
			xpos = pos + 1
		case 6:
			ypos = pos + 1
		}
	}
	if !(sep == 3 || sep == 4 || sep == 6 || sep == 7) {
		return markdupCoords{}, false
	}
	x, okx := parseLeadingInt(qname[xpos:])
	if !okx {
		return markdupCoords{}, false
	}
	y, oky := parseLeadingInt(qname[ypos:])
	if !oky {
		return markdupCoords{}, false
	}
	return markdupCoords{x: x, y: y, tEnd: xpos}, true
}

// parseLeadingInt mirrors C's strtol(s, &end, 10) used for the x/y
// coordinates: it parses an optional sign and leading decimal digits and
// reports ok=false when no digits were consumed (end == s).
func parseLeadingInt(s string) (int64, bool) {
	i := 0
	neg := false
	if i < len(s) && (s[i] == '+' || s[i] == '-') {
		neg = s[i] == '-'
		i++
	}
	start := i
	var v int64
	overflow := false
	const maxInt64 = int64(^uint64(0) >> 1)
	for i < len(s) && s[i] >= '0' && s[i] <= '9' {
		d := int64(s[i] - '0')
		// Saturate at int64 max on overflow, matching C strtol clamping to
		// LONG_MAX (so an out-of-range coordinate stays "far away" rather
		// than wrapping to a small value).
		if overflow || v > (maxInt64-d)/10 {
			overflow = true
			v = maxInt64
		} else {
			v = v*10 + d
		}
		i++
	}
	if i == start {
		return 0, false
	}
	if neg {
		v = -v
	}
	return v, true
}

// opticalDuplicate reports whether dup is an optical duplicate of ori: the
// two read names must share the same tile prefix and their x and y tile
// coordinates must each be within maxDist. Mirrors upstream's
// is_optical_duplicate.
func opticalDuplicate(ori, dup string, maxDist int) bool {
	oc, ok := parseMarkdupCoords(ori)
	if !ok {
		return false
	}
	dc, ok := parseMarkdupCoords(dup)
	if !ok {
		return false
	}
	if oc.tEnd != dc.tEnd || ori[:oc.tEnd] != dup[:dc.tEnd] {
		return false
	}
	xdiff := oc.x - dc.x
	if xdiff < 0 {
		xdiff = -xdiff
	}
	if xdiff > int64(maxDist) {
		return false
	}
	ydiff := oc.y - dc.y
	if ydiff < 0 {
		ydiff = -ydiff
	}
	return ydiff <= int64(maxDist)
}

// ----- Stats report (-s / -f) -----------------------------------------------

// writeMarkdupStats emits the upstream-format duplicate statistics summary
// when requested. The report goes to opts.StatsFile when set, otherwise to
// opts.StatsWriter. The leading "COMMAND:" line that upstream prints is
// intentionally omitted: it echoes the verbatim argv, which the library layer
// does not have. The CLI runner prepends an equivalent line.
func writeMarkdupStats(opts MarkdupOptions, res *MarkdupResult) error {
	if !opts.Stats && opts.StatsFile == "" {
		return nil
	}
	var w io.Writer
	if opts.StatsFile != "" {
		f, err := os.Create(opts.StatsFile)
		if err != nil {
			return fmt.Errorf("markdup: cannot write stats to %s: %w", opts.StatsFile, err)
		}
		defer f.Close()
		w = f
	} else {
		if opts.StatsWriter == nil {
			return nil
		}
		w = opts.StatsWriter
	}
	FormatMarkdupStats(w, res)
	return nil
}

// FormatMarkdupStats writes the duplicate-statistics block (everything from
// the READ line onward) to w, matching upstream bam_markdup.c write_stats.
func FormatMarkdupStats(w io.Writer, res *MarkdupResult) {
	els := estimateLibrarySize(res.Paired, res.DuplicatePair, res.DuplicatePairOptical)
	fmt.Fprintf(w,
		"READ: %d\n"+
			"WRITTEN: %d\n"+
			"EXCLUDED: %d\n"+
			"EXAMINED: %d\n"+
			"PAIRED: %d\n"+
			"SINGLE: %d\n"+
			"DUPLICATE PAIR: %d\n"+
			"DUPLICATE SINGLE: %d\n"+
			"DUPLICATE PAIR OPTICAL: %d\n"+
			"DUPLICATE SINGLE OPTICAL: %d\n"+
			"DUPLICATE NON PRIMARY: %d\n"+
			"DUPLICATE NON PRIMARY OPTICAL: %d\n"+
			"DUPLICATE PRIMARY TOTAL: %d\n"+
			"DUPLICATE TOTAL: %d\n"+
			"ESTIMATED_LIBRARY_SIZE: %d\n",
		res.Reading, res.Writing, res.Excluded, res.Examined, res.Paired, res.Single,
		res.DuplicatePair, res.DuplicateSingle, res.DuplicatePairOptical, res.DuplicateSingleOptical,
		res.DuplicateNonPrimary, res.DuplicateNonPrimaryOptical,
		res.DuplicateSingle+res.DuplicatePair,
		res.DuplicateSingle+res.DuplicatePair+res.DuplicateNonPrimary, els)
}

// coverageEquation is the rearranged Lander/Waterman coverage equation solved
// by estimateLibrarySize. Mirrors upstream bam_markdup.c coverage_equation.
func coverageEquation(x, c, n float64) float64 {
	return c/x - 1 + math.Exp(-n/x)
}

// estimateLibrarySize ports upstream bam_markdup.c estimate_library_size: a
// bisection solve of the coverage equation over the paired-read counts. It
// returns 0 when the inputs cannot yield an estimate (matching upstream's
// guarded early returns; the accompanying warnings are not reproduced).
func estimateLibrarySize(pairedReads, pairedDuplicateReads, optical int) int {
	nonOpticalPairs := (pairedReads - optical) / 2
	uniquePairs := (pairedReads - pairedDuplicateReads) / 2
	duplicatePairs := (pairedDuplicateReads - optical) / 2

	if !(nonOpticalPairs != 0 && duplicatePairs != 0 && uniquePairs != 0 && nonOpticalPairs > duplicatePairs) {
		return 0
	}
	m := 1.0
	M := 100.0
	if coverageEquation(m*float64(uniquePairs), float64(uniquePairs), float64(nonOpticalPairs)) < 0 {
		return 0
	}
	for coverageEquation(M*float64(uniquePairs), float64(uniquePairs), float64(nonOpticalPairs)) > 0 {
		M *= 10
	}
	for i := 0; i < 40; i++ {
		r := (m + M) / 2
		u := coverageEquation(r*float64(uniquePairs), float64(uniquePairs), float64(nonOpticalPairs))
		if u > 0 {
			m = r
		} else if u < 0 {
			M = r
		} else {
			break
		}
	}
	return int(float64(uniquePairs) * (m + M) / 2)
}

// ----- Helpers used by the CLI runner ---------------------------------------

// MarkdupBytes runs Markdup against an in-memory byte slice (BAM or SAM). It
// is a convenience for callers that already have the whole input buffered;
// production callers should use the streaming Markdup with a real opener.
func MarkdupBytes(input []byte, out io.Writer, opts MarkdupOptions) (MarkdupResult, error) {
	opener := func() (io.ReadCloser, error) {
		return io.NopCloser(bufio.NewReader(bytes.NewReader(input))), nil
	}
	return Markdup(opener, out, opts)
}
