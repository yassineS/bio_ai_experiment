package samtools

import (
	"math"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func newAmpStats(ref *ampRef, o AmpliconStatsOptions) *ampStats {
	values := make([]ampValues, len(ref.regions))
	for i, region := range ref.regions {
		values[i].coverage = make([]int, max(0, region.maxRight-region.minLeft+1))
		values[i].covered = make([]float64, len(o.Depths))
		values[i].covered2 = make([]float64, len(o.Depths))
	}
	coords := make([]map[ampCoord]ampFreq, len(values)+1)
	for i := range coords {
		coords[i] = make(map[ampCoord]ampFreq)
	}
	return &ampStats{
		ref:        ref,
		values:     values,
		coords:     coords,
		coordOrder: make([]*int64Khash[struct{}], len(coords)),
		all:        make(map[int]int),
		valid:      make(map[int]int),
		pending:    make(map[string]ampCoord),
	}
}

func (s *ampStats) addRecord(r *sam.Record, o AmpliconStatsOptions) {
	s.total++
	if flag := int(r.Flag); flag&o.Require != o.Require || flag&o.Filter != 0 {
		s.filtered++
		return
	}

	paired := r.Flag&sam.FlagPaired != 0
	reverse := r.Flag&sam.FlagReverse != 0
	unmapped := r.Flag&sam.FlagUnmapped != 0
	start := int(r.Pos - 1)
	span := 1
	if !unmapped {
		span = max(1, r.Cigar.ReferenceLength())
	}
	end := ampSaturatingAdd(start, span)
	depthStart := start

	// Count each reference position once where paired primary reads overlap.
	var previous ampCoord
	if paired && r.Flag&(sam.FlagSupplementary|sam.FlagSecondary) == 0 {
		if mate, ok := s.pending[r.QName]; ok {
			previous = mate
			depthStart = max(depthStart, mate.end)
			delete(s.pending, r.QName)
		} else {
			s.pending[r.QName] = ampCoord{start: start, end: end}
		}
	}
	s.addDepth(s.all, depthStart, end, 1)

	region := s.regionAt(s.ref.starts, start)
	if reverse || !paired {
		region = s.regionAt(s.ref.ends, end-1)
	}
	if end == start && o.Filter&int(sam.FlagUnmapped) != 0 {
		s.filtered++
		return
	}

	if region < 0 {
		s.failed++
	} else {
		a := s.ref.regions[region]
		inside := min(end, a.minRight+1) - max(start, a.maxLeft)
		if inside > 0 {
			v := &s.values[region]
			v.reads++
			v.bases += inside
			start, end = max(start, 0), min(end, s.ref.length)
			offset := a.minLeft - 1
			for pos := max(start, offset); pos < min(end, a.maxRight); pos++ {
				v.coverage[pos-offset]++
			}
		} else {
			s.failed++
		}
	}

	mateRegion, templateEnd := -1, end
	if paired {
		anchor := start
		delta := o.TLENAdjust
		if reverse {
			anchor = end
		}
		if r.TLen > 0 {
			delta = -delta
		}
		templateEnd = ampSaturatingAdd(anchor, ampSaturatingAdd(int(r.TLen), delta))
		if templateEnd > 0 && r.TLen != 0 {
			if reverse {
				mateRegion = s.regionAt(s.ref.starts, templateEnd)
			} else {
				mateRegion = s.regionAt(s.ref.ends, templateEnd)
			}
		}
	} else {
		mateRegion = s.regionAt(s.ref.starts, start)
	}

	const (
		matchingPrimers = iota
		differentPrimers
		unknownPrimer
	)
	status := unknownPrimer
	if region >= 0 {
		v := &s.values[region]
		if mateRegion >= 0 {
			status = differentPrimers
			if mateRegion == region {
				status = matchingPrimers
			}
			if start <= templateEnd {
				v.dist[status]++
			}
		} else {
			v.dist[status]++
		}
		if status == matchingPrimers && r.Flag&(sam.FlagUnmapped|sam.FlagMateUnmapped) == 0 {
			full := 1.0
			if paired {
				full = 0.5
			}
			if previous.end != 0 && depthStart > previous.end {
				// A gap between mates invalidates the earlier contribution.
				s.addDepth(s.valid, previous.start, previous.end, -1)
				v.full -= full
			} else {
				s.addDepth(s.valid, depthStart, end, 1)
				v.full += full
			}
		}
	}

	// The positive TLEN side reports pair coordinates once for both mates.
	start = int(r.Pos - 1)
	if paired {
		if r.TLen <= 0 {
			return
		}
		templateEnd = ampSaturatingAdd(start, int(r.TLen)-1)
	} else {
		templateEnd = end
	}
	coord := ampCoord{start: ampReportCoord(start), end: ampReportCoord(templateEnd)}
	index := region + 1
	s.noteAmpCoord(index, coord)
	freq := s.coords[index][coord]
	freq.count++
	freq.status |= status
	s.coords[index][coord] = freq
}

func (s *ampStats) regionAt(positions map[int]int, pos int) int {
	if pos >= 0 && pos < s.ref.length {
		if region, ok := positions[pos]; ok {
			return region
		}
	}
	return -1
}

func (s *ampStats) addDepth(events map[int]int, start, end, delta int) {
	start, end = max(start, 0), min(end, s.ref.length)
	if start < end {
		events[start] += delta
		events[end] -= delta
	}
}

func ampReportCoord(pos int) int {
	value, limit := int64(ampSaturatingAdd(pos, 1)), int64(math.MaxUint32)
	if value > limit {
		value = limit
	}
	return int(value)
}

func ampSaturatingAdd(a, b int) int {
	switch {
	case b > 0 && a > math.MaxInt-b:
		return math.MaxInt
	case b < 0 && a < math.MinInt-b:
		return math.MinInt
	}
	return a + b
}

func (s *ampStats) merge(local *ampStats, totalMatched int) {
	s.total += local.total
	s.filtered += local.filtered
	s.failed += local.failed

	for index := range local.coords {
		for _, key := range local.ampCoordKeys(index) {
			value := local.coords[index][key]
			s.noteAmpCoord(index, key)
			value.count += s.coords[index][key].count
			s.coords[index][key] = value
		}
	}
	for i, v := range local.values {
		target := &s.values[i]
		target.reads += v.reads
		target.reads2 += float64(v.reads) * float64(v.reads)
		target.full += v.full
		target.bases += v.bases
		target.bases2 += float64(v.bases) * float64(v.bases)
		if totalMatched != 0 {
			percent := 100 * float64(v.reads) / float64(totalMatched)
			target.percent += percent
			target.percent2 += percent * percent
		}
		for j, coverage := range v.covered {
			target.covered[j] += coverage
			target.covered2[j] += coverage * coverage
		}
		for j, count := range v.dist {
			target.dist[j] += count
		}
	}
	for pos, delta := range local.valid {
		s.valid[pos] += delta
	}
	for pos, delta := range local.all {
		s.all[pos] += delta
	}
}
