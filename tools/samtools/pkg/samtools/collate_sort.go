// The collate partition and comb sorts are adapted from htslib's ksort.h.
// Copyright (c) 2008, 2012-2013, 2017-2019, 2026 Genome Research Ltd (GRL).
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in
// all copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
// THE SOFTWARE.

package samtools

import (
	"math/bits"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

type collateSortEntry struct {
	record *sam.Record
	hash   uint32
}

func (a collateSortEntry) less(b collateSortEntry) bool {
	if a.hash != b.hash {
		return a.hash < b.hash
	}
	if a.record.QName != b.record.QName {
		return a.record.QName < b.record.QName
	}
	const mateMask = sam.FlagRead1 | sam.FlagRead2
	return a.record.Flag&mateMask < b.record.Flag&mateMask
}

// sortCollate reproduces samtools' ks_introsort for one spill bucket.
// Equal keys must move through the same swaps so downstream FASTQ conversion
// sees tied alignments in the same order.
func sortCollate(records []*sam.Record) {
	if len(records) < 2 {
		return
	}
	entries := make([]collateSortEntry, len(records))
	for i, record := range records {
		entries[i] = collateSortEntry{record: record, hash: wangHash(x31Hash(record.QName))}
	}
	if len(entries) > 2 {
		depth := 2 * max(2, bits.Len(uint(len(entries)-1)))
		partitionCollate(entries, depth)
	}
	insertionSortCollate(entries)
	for i, entry := range entries {
		records[i] = entry.record
	}
}

func partitionCollate(entries []collateSortEntry, depth int) {
	depth--
	if depth == 0 {
		combSortCollate(entries)
		return
	}

	last := len(entries) - 1
	pivotIndex := last/2 + 1
	if entries[pivotIndex].less(entries[0]) {
		if entries[pivotIndex].less(entries[last]) {
			pivotIndex = last
		}
	} else if entries[last].less(entries[0]) {
		pivotIndex = 0
	} else {
		pivotIndex = last
	}
	pivot := entries[pivotIndex]
	entries[pivotIndex], entries[last] = entries[last], entries[pivotIndex]

	left, right := 0, last
	for {
		left++
		for entries[left].less(pivot) {
			left++
		}
		right--
		for left <= right && pivot.less(entries[right]) {
			right--
		}
		if right <= left {
			break
		}
		entries[left], entries[right] = entries[right], entries[left]
	}
	entries[left], entries[last] = entries[last], entries[left]

	// The partition itself runs even for small initial buckets. Only child
	// partitions of at most 16 records go directly to final insertion sort.
	const insertionThreshold = 16
	if left > insertionThreshold {
		partitionCollate(entries[:left], depth)
	}
	if last-left > insertionThreshold {
		partitionCollate(entries[left+1:], depth)
	}
}

func combSortCollate(entries []collateSortEntry) {
	const shrinkFactor = 1.2473309501039786540366528676643
	for gap := len(entries); ; {
		if gap > 2 {
			gap = int(float64(gap) / shrinkFactor)
			if gap == 9 || gap == 10 {
				gap = 11
			}
		}
		swapped := false
		for i := 0; i+gap < len(entries); i++ {
			j := i + gap
			if entries[j].less(entries[i]) {
				entries[i], entries[j] = entries[j], entries[i]
				swapped = true
			}
		}
		if gap <= 2 && !swapped {
			break
		}
	}
	insertionSortCollate(entries)
}

func insertionSortCollate(entries []collateSortEntry) {
	for i := 1; i < len(entries); i++ {
		for j := i; j > 0 && entries[j].less(entries[j-1]); j-- {
			entries[j], entries[j-1] = entries[j-1], entries[j]
		}
	}
}
