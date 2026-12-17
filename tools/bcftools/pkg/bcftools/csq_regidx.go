package bcftools

import (
	"runtime"
	"sort"
)

// bcftools uses its own regidx.c. Unlike htslib's comparator it returns
// equality for identical intervals. Preserve the order in which regidx_push
// received the features, then reproduce the host's sort of the pointer array.
// Ties affect both INFO/BCSQ order and the associated FORMAT bit positions.
func sortCSQRegions(n int, original, less func(int, int) bool, swap func(int, int)) {
	r := csqRegions{n, original, swap}
	sort.Sort(r)
	r.less = less
	if sort.IsSorted(r) {
		return
	}
	if runtime.GOOS == "darwin" {
		r.partition(0, n)
		return
	}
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

func (r csqRegions) median(a, b, c int) int {
	if r.less(a, b) {
		if r.less(b, c) {
			return b
		}
		if r.less(a, c) {
			return c
		}
		return a
	}
	if r.less(c, b) {
		return b
	}
	if r.less(a, c) {
		return a
	}
	return c
}

// Darwin qsort uses a three-way partition. Equal elements collected at
// either end are swapped back to the middle after the scan.
func (r csqRegions) partition(lo, hi int) {
	n := hi - lo
	if n <= 7 {
		r.insertion(lo, hi, n*n)
		return
	}
	a, m, b := lo, lo+n/2, hi-1
	if n > 40 {
		d := n / 8
		a = r.median(a, a+d, a+2*d)
		m = r.median(m-d, m, m+d)
		b = r.median(b-2*d, b-d, b)
	}
	r.swap(lo, r.median(a, m, b))
	i, j := lo+1, hi-1
	left, right := i, j
	swapped := false
	for {
		for i <= j && !r.less(lo, i) {
			if !r.less(i, lo) {
				r.swap(left, i)
				left++
				swapped = true
			}
			i++
		}
		for i <= j && !r.less(j, lo) {
			if !r.less(lo, j) {
				r.swap(right, j)
				right--
				swapped = true
			}
			j--
		}
		if i > j {
			break
		}
		r.swap(i, j)
		i++
		j--
		swapped = true
	}
	for k, size := 0, min(left-lo, i-left); k < size; k++ {
		r.swap(lo+k, i-size+k)
	}
	for k, size := 0, min(right-j, hi-1-right); k < size; k++ {
		r.swap(i+k, hi-size+k)
	}
	// On an already partitioned range Darwin attempts insertion sort
	// and resumes partitioning if it costs more than n/4+1 exchanges.
	if !swapped && r.insertion(lo, hi, n/4+1) {
		return
	}
	r.partition(lo, lo+i-left)
	r.partition(hi-(right-j), hi)
}

func (r csqRegions) insertion(lo, hi, budget int) bool {
	for i := lo + 1; i < hi; i++ {
		for j := i; j > lo && r.less(j, j-1); j-- {
			r.swap(j, j-1)
			budget--
			if budget < 0 {
				return false
			}
		}
	}
	return true
}
