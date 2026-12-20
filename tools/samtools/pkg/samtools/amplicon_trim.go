package samtools

import (
	"fmt"
	"math"
	"slices"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// trimAmplicon clips bases measured along the reference. Insertions and soft
// clips through the cut boundary contribute to the query clip too.
func trimAmplicon(rec *sam.Record, bases int, left, hard bool) error {
	if bases < 0 {
		return fmt.Errorf("ampliconclip: negative clip length %d", bases)
	}
	if bases == 0 {
		return nil
	}

	cigar := rec.Cigar
	cut, stop, step := 0, len(cigar), 1
	if !left {
		cut, stop, step = len(cigar)-1, -1, -1
	}
	remaining, queryRemoved, hardClipped := bases, 0, 0
	for ; cut != stop; cut += step {
		op := cigar[cut]
		length := int(op.Length())
		switch op.Op() {
		case sam.CigarHardClip:
			hardClipped += length
			continue
		case sam.CigarInsertion, sam.CigarSoftClip:
			queryRemoved += length
			continue
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch:
			queryRemoved += min(length, remaining)
		case sam.CigarDeletion, sam.CigarSkipped:
		default:
			continue
		}
		if length > remaining {
			break
		}
		remaining -= length
	}

	seqLen := rec.SeqLength()
	var retained sam.CigarOp
	var refRemoved int
	if cut != stop {
		retained = sam.CigarOp((cigar[cut].Length()-uint32(remaining))<<4 | cigar[cut].Op())
		refRemoved = bases
	} else if hard {
		// A fully hard-clipped record has no CIGAR or sequence. Keep its
		// start coordinate for the caller's subsequent filtering/unmapping.
		rec.Cigar, rec.Qual, rec.RawSeq = nil, nil, nil
		rec.Seq, rec.SeqLen = "", 0
		return nil
	} else {
		queryRemoved = seqLen
		refRemoved = bases - remaining
	}
	if left && rec.Pos > math.MaxInt64-int64(refRemoved) {
		return fmt.Errorf("ampliconclip: clipping %q would overflow its start position", rec.QName)
	}
	if hard && len(rec.Qual) != 0 && len(rec.Qual) != seqLen {
		return fmt.Errorf("ampliconclip: quality and sequence lengths differ for %q", rec.QName)
	}
	if hard && seqLen != 0 && queryRemoved > seqLen {
		return fmt.Errorf("ampliconclip: clip removes %d query bases from %q with length %d", queryRemoved, rec.QName, seqLen)
	}

	softClipped := queryRemoved
	if hard {
		hardClipped += queryRemoved
		softClipped = 0
	}
	const maxCigarOpLength = 1<<28 - 1
	if hardClipped > maxCigarOpLength || softClipped > maxCigarOpLength {
		return fmt.Errorf("ampliconclip: clip of %q exceeds maximum CIGAR operation length", rec.QName)
	}
	var clipBuffer [2]sam.CigarOp
	clips := clipBuffer[:0]
	if hardClipped > 0 {
		clips = append(clips, sam.CigarOp(uint32(hardClipped)<<4|sam.CigarHardClip))
	}
	if softClipped > 0 {
		clips = append(clips, sam.CigarOp(uint32(softClipped)<<4|sam.CigarSoftClip))
	}

	switch {
	case cut == stop:
		if !left {
			slices.Reverse(clips)
		}
		rec.Cigar = slices.Clone(clips)
	case left:
		out := make(sam.Cigar, 0, len(clips)+len(cigar)-cut)
		out = append(out, clips...)
		out = append(out, retained)
		rec.Cigar = append(out, cigar[cut+1:]...)
	default:
		out := make(sam.Cigar, 0, len(clips)+cut+1)
		out = append(out, cigar[:cut]...)
		out = append(out, retained)
		slices.Reverse(clips)
		rec.Cigar = append(out, clips...)
	}

	if left {
		rec.Pos += int64(refRemoved)
	}
	if hard && queryRemoved > 0 && seqLen > 0 {
		rec.MaterialiseSeq()
		if left {
			rec.Seq = rec.Seq[queryRemoved:]
			if len(rec.Qual) != 0 {
				rec.Qual = rec.Qual[queryRemoved:]
			}
		} else {
			keep := seqLen - queryRemoved
			rec.Seq = rec.Seq[:keep]
			if len(rec.Qual) != 0 {
				rec.Qual = rec.Qual[:keep]
			}
		}
	}
	return nil
}
