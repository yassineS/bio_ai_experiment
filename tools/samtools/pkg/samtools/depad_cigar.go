// CIGAR conversion follows samtools padding.c.
// Copyright (C) 2011, 2012 Broad Institute.
// Copyright (C) 2014-2016, 2019-2020, 2026 Genome Research Ltd.
// Portions copyright (C) 2012, 2013 Peter Cock, The James Hutton Institute.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

package samtools

import (
	"fmt"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// paddedSequence reconstructs an embedded reference, which needs actual bases.
func paddedSequence(rec *sam.Record) ([]byte, error) {
	return paddedColumns(rec, false)
}

// paddedColumns skips clips and represents deletions and reference skips as
// gaps. Ordinary reads may have SEQ=* (e.g. secondary alignments). In that
// case M, = and X still establish which columns consume query bases.
func paddedColumns(rec *sam.Record, allowMissing bool) ([]byte, error) {
	missing := allowMissing && rec.SeqLength() == 0
	if !missing && rec.Cigar.QueryLength() != rec.SeqLength() {
		return nil, fmt.Errorf("read %q has inconsistent SEQ and CIGAR lengths", rec.QName)
	}
	aligned := make([]byte, 0, rec.Cigar.ReferenceLength())
	queryPos := 0
	for _, op := range rec.Cigar {
		length := int(op.Length())
		switch op.Op() {
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch:
			if missing {
				// Zero marks an occupied column of unknown identity. Only
				// '-' counts as a gap when projecting onto the reference.
				aligned = aligned[:len(aligned)+length]
				continue
			}
			for range length {
				base := samSequenceBase(rec.SeqBaseAt(queryPos))
				queryPos++
				// Samtools represents both gaps and BAM base code 0 with zero.
				if base == '=' {
					base = '-'
				}
				aligned = append(aligned, base)
			}
		case sam.CigarSoftClip:
			queryPos += length
		case sam.CigarHardClip:
		case sam.CigarDeletion, sam.CigarSkipped:
			for range length {
				aligned = append(aligned, '-')
			}
		default:
			return nil, fmt.Errorf("unexpected CIGAR op %c in read %q", op.Char(), rec.QName)
		}
	}
	return aligned, nil
}

// depadCigar converts a mapped read's CIGAR while the read still has its
// original padded position. The reference uses '-' for gaps.
func depadCigar(rec *sam.Record, paddedRef []byte) (sam.Cigar, error) {
	if len(rec.Cigar) == 0 {
		return nil, nil
	}
	if rec.Pos < 1 || rec.Pos > int64(len(paddedRef)) ||
		int64(rec.Cigar.ReferenceLength()) > int64(len(paddedRef))-rec.Pos+1 {
		return nil, fmt.Errorf("read %q lies outside padded reference %q at position %d", rec.QName, rec.RName, rec.Pos)
	}
	aligned, err := paddedColumns(rec, true)
	if err != nil {
		return nil, err
	}
	if len(aligned) == 0 {
		return rec.Cigar, nil
	}

	start := int(rec.Pos - 1)
	for i, queryBase := range aligned {
		refGap := paddedRef[start+i] == '-'
		switch {
		case queryBase == '-' && refGap:
			aligned[i] = sam.CigarPadding
		case queryBase == '-':
			aligned[i] = sam.CigarDeletion
		case refGap:
			aligned[i] = sam.CigarInsertion
		default:
			aligned[i] = sam.CigarMatch
		}
	}

	original := rec.Cigar
	cigar := make(sam.Cigar, 0, len(original))
	if first := original[0]; first.Op() == sam.CigarSoftClip || first.Op() == sam.CigarHardClip {
		cigar = append(cigar, first)
		if first.Op() == sam.CigarHardClip && len(original) > 2 && original[1].Op() == sam.CigarSoftClip {
			cigar = append(cigar, original[1])
		}
	}
	precedingPads := 0
	if aligned[0] == sam.CigarInsertion || aligned[0] == sam.CigarPadding {
		// Samtools stops at the first reference column when looking backward.
		for j := start - 1; j > 0 && paddedRef[j] == '-'; j-- {
			precedingPads++
		}
	}
	if aligned[0] == sam.CigarInsertion && precedingPads > 0 {
		cigar = appendDepadRun(cigar, sam.CigarPadding, precedingPads)
		precedingPads = 0
	}
	op, runLength := aligned[0], 1+precedingPads
	for _, next := range aligned[1:] {
		if next != op {
			cigar = appendDepadRun(cigar, uint32(op), runLength)
			op, runLength = next, 0
		}
		runLength++
	}
	cigar = appendDepadRun(cigar, uint32(op), runLength)
	last := len(original) - 1
	if end := original[last]; end.Op() == sam.CigarSoftClip || end.Op() == sam.CigarHardClip {
		if end.Op() == sam.CigarHardClip && len(original) > 2 && original[last-1].Op() == sam.CigarSoftClip {
			cigar = append(cigar, original[last-1])
		}
		cigar = append(cigar, end)
	}

	// A pad adds information beside an insertion or at an end. Between two
	// reference-consuming operations it is redundant. Merge equal neighbors
	// through the removed pads while compacting the output in place.
	kept := 0
	for i, run := range cigar {
		if run.Op() == sam.CigarPadding && kept > 0 && i+1 < len(cigar) {
			left, right := cigar[kept-1], cigar[i+1]
			if (left.Op() == sam.CigarMatch || left.Op() == sam.CigarDeletion) &&
				(right.Op() == sam.CigarMatch || right.Op() == sam.CigarDeletion) {
				if left.Op() == right.Op() && left.Length()+right.Length() <= depadMaxRun {
					cigar[i+1] = sam.CigarOp((left.Length()+right.Length())<<4 | right.Op())
					kept--
				}
				continue
			}
		}
		cigar[kept] = run
		kept++
	}
	return cigar[:kept], nil
}

const depadMaxRun = 1<<28 - 1

func appendDepadRun(cigar sam.Cigar, op uint32, length int) sam.Cigar {
	for length > depadMaxRun {
		cigar = append(cigar, sam.CigarOp(depadMaxRun<<4|op))
		length -= depadMaxRun
	}
	return append(cigar, sam.CigarOp(uint32(length)<<4|op))
}
