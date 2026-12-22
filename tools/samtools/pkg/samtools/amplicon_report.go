package samtools

import (
	"bufio"
	"cmp"
	"fmt"
	"io"
	"math"
	"slices"
)

// Unbinned TCOORD rows follow htslib's integer khash bucket order. Capture
// every insertion, including duplicates, because a repeated key can resize
// the table. Combined tables are populated in each sample's bucket order.
func (s *ampStats) noteAmpCoord(index int, key ampCoord) {
	if s.coordOrder[index] == nil {
		s.coordOrder[index] = new(int64Khash[struct{}])
	}
	s.coordOrder[index].put(uint64(uint32(key.start)) | uint64(uint32(key.end))<<32)
}

func unpackAmpCoord(key uint64) ampCoord {
	return ampCoord{int(uint32(key)), int(uint32(key >> 32))}
}

func (s *ampStats) ampCoordKeys(index int) []ampCoord {
	h := s.coordOrder[index]
	if h == nil {
		return nil
	}
	keys := make([]ampCoord, 0, len(s.coords[index]))
	for i := range h.end() {
		if h.exist(i) {
			key := unpackAmpCoord(h.keys[i])
			if s.coords[index][key].count != 0 {
				keys = append(keys, key)
			}
		}
	}
	return keys
}

// samtools resets local counters between samples and deletes only entries
// whose packed (status << 32 | count) is below five.
func (s *ampStats) reuseAmpCoordOrder(prev *ampStats) {
	if prev == nil {
		return
	}
	for index, h := range prev.coordOrder {
		if h == nil {
			continue
		}
		for i := range h.end() {
			if h.exist(i) {
				v := prev.coords[index][unpackAmpCoord(h.keys[i])]
				if v.status == 0 && v.count < 5 {
					h.del(i)
				}
			}
		}
		s.coordOrder[index] = h
	}
}

type ampTuple struct {
	ampCoord
	ampFreq
}

// Coordinates with similar endpoints and the same classification are
// merged into the most frequent template. The tie-breaking procedure is
// the midpoint selection from samtools aggregate_tcoord.
func binAmpCoords(rows []ampTuple, bin int) []ampTuple {
	slices.SortFunc(rows, func(a, b ampTuple) int {
		return cmp.Or(cmp.Compare(b.count, a.count), cmp.Compare(a.start, b.start), cmp.Compare(a.end, b.end))
	})
	for i := 0; i < len(rows); {
		j := i + 1
		for j < len(rows) && rows[i].count == rows[j].count && rows[j].start-rows[i].start < bin {
			j++
		}
		if j > i+1 {
			m := (i + j - 1) / 2
			// The upstream scan stops at index one, even in later ties.
			for m > 1 && rows[m].start == rows[m-1].start {
				m--
			}
			k := m + 1
			for k < j && rows[k].start == rows[m].start && rows[m].end-rows[k].end < bin {
				k++
			}
			m = (m + k - 1) / 2
			rows[i], rows[m] = rows[m], rows[i]
		}
		i = j
	}
	out := rows[:0]
	for i, row := range rows {
		if row.count == 0 {
			continue
		}
		for j := i + 1; j < len(rows); j++ {
			other := &rows[j]
			if row.status == other.status &&
				max(row.start, other.start)-min(row.start, other.start) < bin/2 &&
				max(row.end, other.end)-min(row.end, other.end) < bin/2 {
				row.count += other.count
				other.count = 0
			}
		}
		out = append(out, row)
	}
	return out
}

// writeAmpDepth emits run-length pairs directly from sparse depth changes.
// Each accepted value expands the range, shifting the midpoint and the
// tolerance for the next change. The midpoint is truncated only on output.
func writeAmpDepth(w *bufio.Writer, changes map[int]int, length int, tolerance float64) {
	if length == 0 {
		return
	}
	points := make([]int, 0, len(changes))
	for x, delta := range changes {
		if x > 0 && x < length && delta != 0 {
			points = append(points, x)
		}
	}
	slices.Sort(points)
	start, depth := 0, changes[0]
	low, high := depth, depth
	emit := func(end int) {
		mid := float64(low+high) / 2
		// A negative tolerance can invert the acceptance bounds, so
		// even identical adjacent depths must then be printed separately.
		if mid*(1-tolerance) > mid*(1+tolerance) {
			for i := start; i < end; i++ {
				if _, err := fmt.Fprintf(w, "\t%d,1", int(mid)); err != nil {
					return
				}
			}
			return
		}
		fmt.Fprintf(w, "\t%d,%d", int(mid), end-start)
	}
	for _, x := range points {
		depth += changes[x]
		mid := float64(low+high) / 2
		if float64(depth) < mid*(1-tolerance) || float64(depth) > mid*(1+tolerance) {
			emit(x)
			start, low, high = x, depth, depth
		} else {
			low, high = min(low, depth), max(high, depth)
		}
	}
	emit(length)
}

// ampColumn holds one amplicon in reference order across the entire BED.
type ampColumn struct {
	*ampValues
	number  int
	length  float64
	matched int
}

func reportAmpStats(w io.Writer, o AmpliconStatsOptions, name string, combined bool, nfiles int, stats []*ampStats) error {
	out := bufio.NewWriter(w)
	prefix := "F"
	if combined {
		prefix = "C"
	}
	heading := func(tag, title string) {
		fmt.Fprintf(out, "# %s\n# Use 'grep ^%s%s | cut -f 2-' to extract this part.\n", title, prefix, tag)
	}
	sample := func(s *ampStats) string {
		if o.SingleRef {
			return name
		}
		return name + "\t" + s.ref.name
	}

	heading("SS", "Summary stats.")
	var cols []ampColumn
	var totals [3]int
	allMatched := 0
	for _, s := range stats {
		matched := s.total - s.filtered - s.failed
		allMatched += matched
		label := prefix + "SS\t" + sample(s)
		fmt.Fprintf(out, "%s\traw total sequences:\t%d\n", label, s.total)
		fmt.Fprintf(out, "%s\tfiltered sequences:\t%d\n", label, s.filtered)
		fmt.Fprintf(out, "%s\tfailed primer match:\t%d\n", label, s.failed)
		fmt.Fprintf(out, "%s\tmatching sequences:\t%d\n", label, matched)
		for i, region := range s.ref.regions {
			v := &s.values[i]
			length := region.minRight - region.maxLeft + 1
			if length <= 0 || region.minRight-region.minLeft >= len(v.coverage) {
				return fmt.Errorf("ampliconstats: invalid coverage interval for %s amplicon %d", s.ref.name, i+1)
			}
			cols = append(cols, ampColumn{v, s.ref.first + i + 1, float64(length), matched})
			for j, value := range v.dist {
				totals[j] += value
			}
		}
		// Consensus counts each base once across overlaps. PCOV counts
		// the complete interior of every amplicon separately.
		for d, threshold := range o.Depths {
			end, total, covered := 0, 0, 0
			for i, region := range s.ref.regions {
				v := &s.values[i]
				count := 0
				for pos := region.maxLeft - 1; pos < region.minRight; pos++ {
					hit := v.coverage[pos-(region.minLeft-1)] >= threshold
					if hit {
						count++
					}
					if pos >= end {
						total++
						if hit {
							covered++
						}
					}
				}
				if !combined {
					v.covered[d] = 100 * float64(count) / float64(region.minRight-region.maxLeft+1)
				}
				end = max(end, region.minRight)
			}
			fmt.Fprintf(out, "%s\tconsensus depth count < %d and >= %d:\t%d\t%d\n", label, threshold, threshold, total-covered, covered)
		}
	}

	row := func(tag, sample string, digits int, value func(ampColumn) float64) {
		fmt.Fprintf(out, "%s%s\t%s", prefix, tag, sample)
		for _, c := range cols {
			fmt.Fprintf(out, "\t%.*f", digits, value(c))
		}
		out.WriteByte('\n')
	}
	// Combined reports show population statistics across files. The
	// per-file percentages must be computed before merging counts.
	n := float64(nfiles)
	moments := func(tag string, digits int, sum, sumSquares func(ampColumn) float64) {
		if !combined {
			return
		}
		row(tag, "MEAN", digits, func(c ampColumn) float64 { return sum(c) / n })
		row(tag, "STDDEV", digits, func(c ampColumn) float64 {
			mean := sum(c) / n
			return math.Sqrt(max(0, sumSquares(c)/n-mean*mean))
		})
	}
	heading("READS", "Absolute matching read counts per amplicon.")
	reads := func(c ampColumn) float64 { return float64(c.reads) }
	row("READS", name, 0, reads)
	// Convert through an integer like upstream so fractions in (-1, 0) print as 0.
	row("VDEPTH", name, 0, func(c ampColumn) float64 { return float64(int(c.full)) })
	moments("READS", 1, reads, func(c ampColumn) float64 { return c.reads2 })

	heading("RPERC", "Read percentage of distribution between amplicons.")
	row("RPERC", name, 3, func(c ampColumn) float64 {
		if combined {
			return c.percent / n
		}
		if allMatched == 0 {
			return 0
		}
		return 100 * float64(c.reads) / float64(allMatched)
	})
	moments("RPERC", 3, func(c ampColumn) float64 { return c.percent }, func(c ampColumn) float64 { return c.percent2 })

	heading("DEPTH", "Read depth per amplicon.")
	depth := func(c ampColumn) float64 {
		if c.matched == 0 {
			return 0
		}
		return float64(c.bases) / c.length
	}
	row("DEPTH", name, 1, depth)
	moments("DEPTH", 1, depth, func(c ampColumn) float64 { return c.bases2 / (c.length * c.length) })

	if !combined {
		heading("PCOV", "Percentage coverage per amplicon")
	}
	for d, threshold := range o.Depths {
		tag := fmt.Sprintf("PCOV-%d", threshold)
		perc := func(c ampColumn) float64 { return c.covered[d] }
		if combined {
			moments(tag, 1, perc, func(c ampColumn) float64 { return c.covered2[d] })
		} else {
			row(tag, name, 2, perc)
		}
	}

	heading("DP_ALL", "Depth per reference base for ALL data.")
	for _, s := range stats {
		fmt.Fprintf(out, "%sDP_ALL\t%s", prefix, sample(s))
		writeAmpDepth(out, s.all, s.ref.length, o.DepthBin)
		out.WriteByte('\n')
	}
	heading("DP_VALID", "Depth per reference base for full-length valid amplicon data.")
	for _, s := range stats {
		fmt.Fprintf(out, "%sDP_VALID\t%s", prefix, sample(s))
		writeAmpDepth(out, s.valid, s.ref.length, o.DepthBin)
		out.WriteByte('\n')
	}

	heading("TCOORD", "Distribution of aligned template coordinates.")
	for _, s := range stats {
		for i, coords := range s.coords {
			if i == 0 && s.ref.nref != 1 {
				continue
			}
			fmt.Fprintf(out, "%sTCOORD\t%s\t%d", prefix, name, s.ref.first+i)
			rows := make([]ampTuple, 0, len(coords))
			for _, key := range s.ampCoordKeys(i) {
				rows = append(rows, ampTuple{key, coords[key]})
			}
			if o.Bin > 1 {
				rows = binAmpCoords(rows, o.Bin)
			}
			for _, r := range rows {
				if r.count >= o.MinCount {
					fmt.Fprintf(out, "\t%d,%d,%d,%d", int32(r.start), int32(r.end), r.count, r.status)
				}
			}
			out.WriteByte('\n')
		}
	}

	heading("AMP", "Classification of amplicon status.  Columns are\n"+
		"# number with both primers from this amplicon, number with\n"+
		"# primers from different amplicon, and number with a position\n"+
		"# not matching any valid amplicon primer site")
	dist := func(number int, v [3]int) {
		fmt.Fprintf(out, "%sAMP\t%s\t%d\t%d\t%d\t%d\n", prefix, name, number, v[0], v[1], v[2])
	}
	dist(0, totals)
	for _, c := range cols {
		dist(c.number, c.dist)
	}
	return out.Flush()
}
