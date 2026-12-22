package samtools

// AmpliconStatsOptions controls the per-sample and combined coverage reports.
type AmpliconStatsOptions struct {
	Input                                                      AlignmentInput
	Require, Filter                                            int
	Margin, MaxAmp, MaxLen, TLENAdjust, MinCount, Bin, Threads int
	Depths                                                     []int
	DepthBin                                                   float64
	SampleName, SingleRef                                      bool
	Reference, Invocation, Version                             string
}

type ampRegion struct {
	minLeft, maxLeft, minRight, maxRight int
	left, right                          []primerSite
}
type ampRef struct {
	nref, tid     int
	name          string
	length, first int
	regions       []ampRegion
	starts, ends  map[int]int
}
type ampCoord struct{ start, end int }
type ampFreq struct{ count, status int }
type ampValues struct {
	reads, bases                            int
	reads2, bases2, full, percent, percent2 float64
	covered, covered2                       []float64
	coverage                                []int
	dist                                    [3]int
}
type ampStats struct {
	coordOrder              []*int64Khash[struct{}]
	ref                     *ampRef
	total, filtered, failed int
	values                  []ampValues
	coords                  []map[ampCoord]ampFreq
	all, valid              map[int]int // depth differences at 0-based interval endpoints
	pending                 map[string]ampCoord
}
