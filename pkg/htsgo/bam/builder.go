// BAI builder helpers that consume a BAMReader and emit a *BAIIndex.
// These live in the bam package (alongside the BAI format primitives in
// bai.go) so the BAM reader and the BAI builder share a single import
// edge — the htslib precedent for the same coupling. The runtime
// `samtools index` orchestration (option parsing, file I/O) stays in
// `tools/samtools` because it's CLI-level, not format-level.

package bam

import (
	"fmt"
	"io"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// BuildBAI streams every record from a BAMReader and returns the assembled
// BAI index, rejecting discontiguous reference blocks and unsorted positions.
func BuildBAI(br *sam.BAMReader, numRefs int) (*BAIIndex, error) {
	bld := NewBAIBuilder(numRefs)
	// The BAI build only needs refID (via RName), pos, flag and CIGAR — exactly
	// the fields ReadDepthInto decodes. Using it here skips the read-name, SEQ,
	// QUAL and aux parsing (the dominant per-record decode cost) and reuses the
	// record's backing buffers across the whole stream, so the index build is
	// allocation-free per record. The emitted BAI is byte-identical.
	var rec sam.Record
	for {
		vBeg := br.VirtualOffset()
		err := br.ReadDepthInto(&rec, false)
		if indexEOF(br, vBeg, err) {
			break
		}
		if err != nil {
			return nil, err
		}
		vEnd := br.VirtualOffset()

		// Resolve refID from RName via header order.
		refID := -1
		if rec.RName != "" && rec.RName != "*" {
			refID = br.Header().RefIndex(rec.RName)
			if refID < 0 {
				return nil, fmt.Errorf("bam: record references unknown @SQ %q", rec.RName)
			}
		}
		mapped := !rec.IsUnmapped()
		// Unmapped records that nevertheless carry a refID + pos still go
		// into the regular bin/linear index per the SAM spec: htslib treats
		// them as "placed but unmapped". Records with refID == -1 are the
		// truly unplaced ones that bump n_no_coor.
		beg := int(rec.Pos) - 1
		if beg < 0 {
			beg = 0
		}
		end := beg + rec.Cigar.ReferenceLength()
		if err := bld.AddRecord(refID, beg, end, vBeg, vEnd, mapped); err != nil {
			return nil, err
		}
	}
	return bld.Finish(), nil
}

// A reference may appear in any order, but only in one contiguous block.
// haveOff is the current reference's existing builder state.
type indexOrder struct {
	ref   int
	start int64
}

func (o *indexOrder) check(ref int, beg, end, limit int64, haveOff bool, noCoor uint64) error {
	switch {
	case noCoor != 0:
		return fmt.Errorf("bam: coordinate-bearing record follows unplaced reads")
	case haveOff && o.ref != ref:
		return fmt.Errorf("bam: non-contiguous reference %d", ref)
	case haveOff && beg < o.start:
		return fmt.Errorf("bam: unsorted positions on reference %d: %d followed by %d", ref, o.start+1, beg+1)
	case end > limit:
		return fmt.Errorf("bam: interval [%d,%d) exceeds index coordinate limit %d", beg, end, limit)
	}
	o.ref, o.start = ref, beg
	return nil
}

// htslib update_loff backfills each uncovered window from the next
// occupied one. The last slot is always populated by AddRecord.
func fillLinearGaps(offsets []uint64) {
	for i := len(offsets) - 2; i >= 0; i-- {
		if offsets[i] == ^uint64(0) {
			offsets[i] = offsets[i+1]
		}
	}
}

// htslib permits an absent BGZF terminator only between complete records.
// If even one byte of a length prefix was read, the virtual offset changed.
func indexEOF(br *sam.BAMReader, start uint64, err error) bool {
	return err == io.EOF || err == bgzf.ErrTruncated && br.VirtualOffset() == start
}
