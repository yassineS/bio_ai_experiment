package bcftools

import "sort"

// bcftools 1.25 resolves identical intervals by their insertion order.
// Restore that order before the stable coordinate sort, including on Darwin.
func sortCSQRegions(n int, original, less func(int, int) bool, swap func(int, int)) {
	r := csqRegions{n, original, swap}
	sort.Sort(r)
	r.less = less
	sort.Stable(r)
}

type csqRegions struct {
	n    int
	less func(int, int) bool
	swap func(int, int)
}

func (r csqRegions) Len() int           { return r.n }
func (r csqRegions) Less(i, j int) bool { return r.less(i, j) }
func (r csqRegions) Swap(i, j int)      { r.swap(i, j) }
