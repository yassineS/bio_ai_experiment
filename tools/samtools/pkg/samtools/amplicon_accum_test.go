package samtools

import (
	"reflect"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestAmpStatsMateOverlapAndGap(t *testing.T) {
	ref := &ampRef{
		length: 70,
		regions: []ampRegion{
			{minLeft: 11, maxLeft: 11, minRight: 39, maxRight: 39},
		},
		starts: map[int]int{10: 0},
		ends:   map[int]int{39: 0, 40: 0},
	}
	tests := []struct {
		name     string
		leftLen  int
		full     float64
		bases    int
		allDepth []int
		valid    []int
	}{
		{"overlap", 20, 1, 39, []int{1, 1, 1, 1, 0}, []int{1, 1, 1, 1, 0}},
		{"gap", 8, 0, 27, []int{1, 0, 1, 1, 0}, []int{0, 0, 0, 0, 0}},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			o := AmpliconStatsOptions{Depths: []int{1, 10}}
			s := newAmpStats(ref, o)
			left := sam.Record{
				QName: "pair", Pos: 11, TLen: 30, Flag: sam.FlagPaired | sam.FlagRead1,
				Cigar: sam.Cigar{sam.CigarOp(uint32(tt.leftLen) << 4)},
			}
			right := sam.Record{
				QName: "pair", Pos: 21, TLen: -30, Flag: sam.FlagPaired | sam.FlagRead2 | sam.FlagReverse,
				Cigar: sam.Cigar{sam.CigarOp(20 << 4)},
			}
			s.addRecord(&left, o)
			s.addRecord(&right, o)
			v := s.values[0]
			if s.total != 2 || s.filtered != 0 || s.failed != 0 || len(s.pending) != 0 ||
				v.reads != 2 || v.bases != tt.bases || v.full != tt.full || v.dist != [3]int{1, 0, 0} {
				t.Errorf("unexpected stats %+v with totals (%d, %d, %d), pending %v", v, s.total, s.filtered, s.failed, s.pending)
			}
			if got := s.coords[1][ampCoord{start: 11, end: 40}]; got != (ampFreq{count: 1, status: 0}) {
				t.Errorf("template coordinates = %#v", s.coords)
			}
			checkAt := []int{10, 18, 20, 39, 40}
			if got := sampleAmpDepth(s.all, checkAt); !reflect.DeepEqual(got, tt.allDepth) {
				t.Errorf("all template depth = %v, want %v", got, tt.allDepth)
			}
			if got := sampleAmpDepth(s.valid, checkAt); !reflect.DeepEqual(got, tt.valid) {
				t.Errorf("valid template depth = %v, want %v", got, tt.valid)
			}
			overlapDepth := 1
			if tt.leftLen > 10 {
				overlapDepth = 2
			}
			if v.coverage[0] != 1 || v.coverage[10] != overlapDepth || v.coverage[len(v.coverage)-1] != 1 {
				t.Errorf("amplicon depths = %v", v.coverage)
			}
		})
	}
}

func TestAmpStatsSingleEndAndMerge(t *testing.T) {
	ref := &ampRef{
		length: 70,
		regions: []ampRegion{
			{minLeft: 11, maxLeft: 11, minRight: 39, maxRight: 39},
		},
		starts: map[int]int{10: 0},
		ends:   map[int]int{39: 0},
	}
	o := AmpliconStatsOptions{Filter: int(sam.FlagSecondary), Depths: []int{1, 10}}
	local := newAmpStats(ref, o)
	matched := sam.Record{QName: "match", Pos: 11, Cigar: sam.Cigar{sam.CigarOp(30 << 4)}}
	unmatched := sam.Record{QName: "miss", Pos: 3, Cigar: sam.Cigar{sam.CigarOp(5 << 4)}}
	excluded := sam.Record{QName: "ignore", Flag: sam.FlagSecondary, Pos: 11, Cigar: matched.Cigar}
	for _, rec := range []*sam.Record{&matched, &unmatched, &excluded} {
		local.addRecord(rec, o)
	}
	if got := local.coords[0][ampCoord{start: 3, end: 8}]; got != (ampFreq{count: 1, status: 2}) {
		t.Errorf("unmatched template coordinates = %#v", local.coords[0])
	}
	if got := local.coords[1][ampCoord{start: 11, end: 41}]; got != (ampFreq{count: 1, status: 0}) {
		t.Errorf("matched template coordinates = %#v", local.coords[1])
	}
	local.values[0].covered[0] = 75
	combined := newAmpStats(ref, o)
	combined.merge(local, 2)
	combined.merge(local, 4)
	v := combined.values[0]
	if combined.total != 6 || combined.filtered != 2 || combined.failed != 2 ||
		v.reads != 2 || v.reads2 != 2 || v.bases != 58 || v.bases2 != 1682 || v.full != 2 ||
		v.percent != 75 || v.percent2 != 3125 || v.covered[0] != 150 || v.covered2[0] != 11250 ||
		v.dist != [3]int{2, 0, 0} {
		t.Errorf("unexpected merged stats %+v with totals (%d, %d, %d)", v, combined.total, combined.filtered, combined.failed)
	}
	if got := combined.coords[1][ampCoord{start: 11, end: 41}]; got.count != 2 {
		t.Errorf("merged coordinate frequency = %d, want 2", got.count)
	}
	if all, valid := sampleAmpDepth(combined.all, []int{2, 15, 40}), sampleAmpDepth(combined.valid, []int{2, 15, 40}); !reflect.DeepEqual(all, []int{2, 2, 0}) || !reflect.DeepEqual(valid, []int{0, 2, 0}) {
		t.Errorf("merged template depths = %v, %v", all, valid)
	}
}

func sampleAmpDepth(events map[int]int, positions []int) []int {
	depth := make([]int, len(positions))
	for i, position := range positions {
		for eventPos, delta := range events {
			if eventPos <= position {
				depth[i] += delta
			}
		}
	}
	return depth
}
