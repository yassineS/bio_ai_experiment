package samtools

import (
	"container/heap"
	"fmt"
	"io"
	"math"
	"strconv"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// CoverageOptions configures Coverage. Defaults match `samtools coverage`'s
// tabular mode: one row per reference (or per region when Regions is set).
type CoverageOptions struct {
	Input      AlignmentInput
	Reference  string
	Threads    int
	MaxDepth   int
	ExcludeSet bool
	// Regions restricts output to the given chr[:start-end] specs. When
	// empty, every @SQ entry is reported.
	Regions []string
	// MinMAPQ skips records with MAPQ < MinMAPQ.
	MinMAPQ int
	// MinBaseQ skips bases with quality < MinBaseQ from depth/baseq stats.
	MinBaseQ int
	// IncludeFlags requires any flag bit in the mask.
	IncludeFlags uint16
	// ExcludeFlags drops records with any of these flag bits. Defaults to
	// FlagUnmapped|FlagSecondary|FlagQCFail|FlagDuplicate unless explicitly set.
	ExcludeFlags uint16
	// MinReadLen mirrors upstream's `-l`: records whose query length is
	// shorter than MinReadLen are skipped (and do not count toward
	// n_selected_reads). Zero disables the filter.
	MinReadLen int
	// MinDepth mirrors upstream's `--min-depth` (default 1): a position with
	// depth below MinDepth is not counted as covered. A zero value is treated
	// as 1, matching upstream which only overrides the default for atoi(opt)>0.
	MinDepth int
	// Histogram requests the ASCII/UTF histogram output mode. Upstream enables
	// this for any of -m / -A / -D / -w.
	Histogram bool
	// PlotDepth selects upstream's `-D` "plot depth" mode (histogram of summed
	// depth per bin instead of breadth of coverage). Only meaningful with
	// Histogram.
	PlotDepth bool
	// ASCII selects upstream's `-A` mode: render the histogram with the
	// two-character ASCII ramp (".", ":") rather than the eight UTF-8 block
	// glyphs. Only meaningful with Histogram.
	ASCII bool
	// NBins is the histogram column count (upstream `-w`). Zero means "use the
	// default 40 columns" (upstream derives this from the terminal width minus
	// 40, falling back to 40 when there is no TTY; the Go port has no TTY when
	// writing to a pipe/file so 40 is the byte-parity default).
	NBins int
	// HeaderOff (-H) suppresses the column-header line in tabular mode.
	HeaderOff bool
}

// CoverageRow is one line of `samtools coverage`'s tabular output.
type CoverageRow struct {
	RName     string
	StartPos  int32
	EndPos    int32
	NumReads  uint64
	CovBases  uint64
	Coverage  float64
	MeanDepth float64
	MeanBaseQ float64
	MeanMapQ  float64
}

// coverageRefState holds only summary counts, histogram bins and the query window.
type coverageRefState struct {
	length                                       int32
	nReads, nSelectedReads, mapQSum              uint64
	regionRestricted, visited                    bool
	regBeg, regEnd                               int
	covBases, summedCoverage, baseQSum, baseQCnt uint64
	hist                                         []uint32
	binWidth                                     int
}

const defaultCoverageNBins = 40

// Coverage summarises one SAM or BAM stream.
func Coverage(in io.Reader, w io.Writer, opts CoverageOptions) error {
	r, err := sam.NewReader(in)
	if err != nil {
		return err
	}
	return coverageReaders([]sam.Reader{r}, w, opts)
}

// CoverageFiles combines coordinate-sorted alignment inputs before applying
// the minimum depth threshold. The maximum pileup depth applies per input.
func CoverageFiles(paths []string, w io.Writer, opts CoverageOptions) error {
	if len(paths) == 0 {
		return fmt.Errorf("no input files")
	}
	readers := make([]sam.Reader, len(paths))
	// coverage.c requests FLAG, RNAME, POS, MAPQ, CIGAR and SEQ. QUAL is
	// only requested with a base quality filter; missing scores read as 255.
	mask := 0x23e
	if opts.MinBaseQ != 0 {
		mask |= 0x400
	}
	opts.Input.RequiredFields = &mask
	opts.Input.DisableMDNM = true
	for i, path := range paths {
		if len(opts.Regions) > 0 {
			r, c, err := opts.Input.openIndexed(path, opts.Reference, "", opts.Regions)
			if err != nil {
				return err
			}
			defer c.Close()
			readers[i] = r
		} else {
			r, err := opts.Input.open(path, opts.Reference, opts.Threads)
			if err != nil {
				return err
			}
			defer r.Close()
			readers[i] = r
		}
	}
	return coverageReaders(readers, w, opts)
}

func coverageReaders(readers []sam.Reader, w io.Writer, opts CoverageOptions) error {
	hdr := readers[0].Header()
	excl := opts.ExcludeFlags
	if excl == 0 && !opts.ExcludeSet {
		excl = sam.FlagUnmapped | sam.FlagSecondary | sam.FlagQCFail | sam.FlagDuplicate
	}
	minDepth := max(opts.MinDepth, 1)
	if opts.NBins <= 0 {
		opts.NBins = defaultCoverageNBins
	}
	states := make([]*coverageRefState, len(hdr.Refs))
	refs := map[string]int{}
	for i, ref := range hdr.Refs {
		refs[ref.Name] = i
		states[i] = &coverageRefState{length: ref.Length, regEnd: int(ref.Length)}
	}

	// Resolve regions list — when empty, every @SQ counts as the full
	// reference. Resolved up-front (before the read loop) so region windows can
	// be stamped onto the per-reference states: under `-r` upstream fetches
	// reads through a BAI iterator, so only reads overlapping the window are
	// counted, and we reproduce that by gating the read counters below.
	type spec struct {
		name     string
		idx      int
		startPos int32
		endPos   int32
	}
	var specs []spec
	if len(opts.Regions) == 0 {
		for i, ref := range hdr.Refs {
			specs = append(specs, spec{name: ref.Name, idx: i, startPos: 1, endPos: ref.Length})
		}
	} else {
		for _, rr := range opts.Regions {
			rg, perr := region.ParseRegion(rr)
			if perr != nil {
				return perr
			}
			i := hdr.RefIndex(rg.Chrom)
			if i < 0 {
				return fmt.Errorf("samtools coverage: unknown ref %q", rg.Chrom)
			}
			startPos := int32(1)
			endPos := hdr.Refs[i].Length
			if rg.Beg > 0 {
				startPos = int32(rg.Beg)
			}
			if rg.End > 0 {
				endPos = int32(rg.End)
			}
			specs = append(specs, spec{name: rg.Chrom, idx: i, startPos: startPos, endPos: endPos})
			// Stamp the window onto the state so the read loop only counts reads
			// overlapping it. Upstream supports a single -r region; when several
			// specs share a reference the last window wins (an over-fetch our
			// multi-region extension accepts — upstream never hits this case).
			states[i].regionRestricted = true
			states[i].regBeg = int(startPos) - 1
			states[i].regEnd = int(endPos)
		}
	}

	for _, s := range specs {
		st := states[s.idx]
		if st.regEnd < st.regBeg {
			return fmt.Errorf("invalid region for %s", s.name)
		}
		if opts.Histogram {
			n := max(1, min(opts.NBins, st.regEnd-st.regBeg))
			st.hist = make([]uint32, n)
			st.binWidth = max(1, (st.regEnd-st.regBeg)/n)
		}
	}
	it := newMergeIterator(readers, func(a, b *sam.Record) bool { return coordLess(a, b, refs) })
	mi, ok := it.(*mergeIterator)
	if !ok {
		_, e := it.Next()
		return e
	}
	caps := make([]coverageLimit, len(readers))
	active, last := -1, -1
	var pile coveragePile
	for {
		rec, src, e := mi.nextWithSrc()
		if e == io.EOF {
			break
		}
		if e != nil {
			return e
		}
		idx, valid := refs[rec.RName]
		if !valid {
			continue
		}
		st := states[idx]
		if len(opts.Regions) > 0 && !st.regionRestricted {
			continue
		}
		start, end := int(rec.Pos)-1, int(rec.EndPosition())
		if st.regionRestricted && (start >= st.regEnd || end <= st.regBeg) {
			continue
		}
		st.nReads++
		if rec.Flag&excl != 0 || opts.IncludeFlags != 0 && rec.Flag&opts.IncludeFlags == 0 || int(rec.MapQ) < opts.MinMAPQ || opts.MinReadLen > 0 && cigarQueryLen(rec.Cigar) < opts.MinReadLen {
			continue
		}
		st.nSelectedReads++
		st.mapQSum += uint64(rec.MapQ)
		if rec.IsUnmapped() || start < 0 || rec.Cigar.ReferenceLength() == 0 {
			continue
		}
		if idx < active || idx == active && start < last {
			return fmt.Errorf("input is not coordinate-sorted at %s:%d", rec.RName, rec.Pos)
		}
		if idx != active {
			if active >= 0 {
				pile.flush(states[active], math.MaxInt, minDepth, opts.PlotDepth)
			}
			active = idx
			st.visited = true
			clear(caps)
		}
		last = start
		if opts.MaxDepth > 0 && !caps[src].admit(start, end, opts.MaxDepth) {
			continue
		}
		pile.flush(st, start, minDepth, opts.PlotDepth)
		pile.add(rec, st, opts.MinBaseQ)
	}
	if active >= 0 {
		pile.flush(states[active], math.MaxInt, minDepth, opts.PlotDepth)
	}

	if opts.Histogram {
		// Upstream only prints a histogram for references the pileup actually
		// visits — i.e. those with at least one selected read producing a
		// pileup column. References with no selected reads are silently
		// skipped (unlike the tabular form, which lists every @SQ). A
		// region-restricted run (-r) always renders its single requested
		// reference, matching upstream which seeds the iterator's tid.
		regionRestricted := len(opts.Regions) > 0
		first := true
		for _, s := range specs {
			if !regionRestricted && !states[s.idx].visited {
				continue
			}
			if !first {
				fmt.Fprint(w, "\n")
			}
			first = false
			printCoverageHist(w, s.name, s.startPos, s.endPos, states[s.idx], opts)
		}
		return nil
	}

	if !opts.HeaderOff {
		fmt.Fprintln(w, "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq")
	}
	// Emission order matches upstream coverage.c exactly. In whole-reference
	// (non-region) tabular mode upstream prints every reference the pileup
	// visits FIRST — in the order the coordinate-sorted pileup encounters them,
	// which is header/@SQ order for sorted input (print_tabular_line is called
	// on each tid transition, coverage.c:597/676) — and only then walks the
	// remaining, never-covered references in header order (the trailing
	// `if (!opt_reg)` loop, coverage.c:681-688). A reference is "covered" iff at
	// least one selected read reached a pileup column, the same
	// criterion the histogram path uses. Region-restricted output (`-r`) keeps
	// the requested order: upstream never runs its reorder loop under opt_reg,
	// so specs are emitted as given. Only the O(#references) summary rows are
	// buffered/reordered here; the per-position streaming accumulators are
	// untouched, preserving the bounded-memory RSS fix.
	order := make([]int, 0, len(specs))
	if len(opts.Regions) == 0 {
		for i, s := range specs {
			if states[s.idx].visited {
				order = append(order, i)
			}
		}
		for i, s := range specs {
			if !states[s.idx].visited {
				order = append(order, i)
			}
		}
	} else {
		for i := range specs {
			order = append(order, i)
		}
	}
	for _, oi := range order {
		s := specs[oi]
		row := summariseCoverage(s.name, s.startPos, s.endPos, states[s.idx])
		// Match upstream coverage.c print_tabular_line exactly: %g for the
		// coverage percentage and mean depth, %.3g for mean baseQ / mapQ.
		fmt.Fprintf(w, "%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\n",
			row.RName, row.StartPos, row.EndPos, row.NumReads, row.CovBases,
			formatGShortest(row.Coverage), formatGShortest(row.MeanDepth),
			formatG(row.MeanBaseQ, 3), formatG(row.MeanMapQ, 3))
	}
	return nil
}

// HTSlib admits the first read at a new start before advancing the pileup.
// Additional reads at that same start compete for the remaining slots.
type coverageLimit struct {
	last int
	ends covEndHeap
}

func (c *coverageLimit) admit(start, end, limit int) bool {
	for len(c.ends) > 0 && c.ends[0] < start {
		heap.Pop(&c.ends)
	}
	if start == c.last && len(c.ends) >= limit {
		return false
	}
	c.last = start
	heap.Push(&c.ends, end)
	return true
}

// Store only blocks still reachable by an overlapping alignment. A skipped
// intron costs no space, even for a chromosome-wide depth histogram.
const coverageBlockSize = 1024

type coverageColumn struct{ depth, count, sum uint64 }
type coverageBlock [coverageBlockSize]coverageColumn
type coveragePile struct {
	blocks map[int]*coverageBlock
	starts covEndHeap
	spare  *coverageBlock
}

func (p *coveragePile) block(start int) *coverageBlock {
	if b := p.blocks[start]; b != nil {
		return b
	}
	if p.blocks == nil {
		p.blocks = make(map[int]*coverageBlock)
	}
	b := p.spare
	if b == nil {
		b = new(coverageBlock)
	} else {
		clear(b[:])
		p.spare = nil
	}
	p.blocks[start] = b
	heap.Push(&p.starts, start)
	return b
}

func (p *coveragePile) add(r *sam.Record, st *coverageRefState, minQ int) {
	pos, q := int(r.Pos)-1, 0
	seqLen := max(len(r.Seq), r.SeqLen)
	for _, op := range r.Cigar {
		n := int(op.Length())
		switch op.Op() {
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch:
			stop := min(st.regEnd, pos+n)
			for i := max(pos, st.regBeg); i < stop; {
				start := i / coverageBlockSize * coverageBlockSize
				block := p.block(start)
				until := min(start+coverageBlockSize, stop)
				for ; i < until; i++ {
					col := &block[i-start]
					j := q + i - pos
					if j < seqLen {
						quality := 255
						if j < len(r.Qual) {
							quality = int(r.Qual[j])
						}
						if quality < minQ {
							continue
						}
						col.sum += uint64(quality)
						col.count++
					}
					col.depth++
				}
			}
			pos += n
			q += n
		case sam.CigarInsertion, sam.CigarSoftClip:
			q += n
		case sam.CigarDeletion, sam.CigarSkipped:
			pos += n
		}
	}
}

func (p *coveragePile) flush(st *coverageRefState, before, minDepth int, plot bool) {
	for len(p.starts) > 0 && p.starts[0]+coverageBlockSize <= before {
		start := heap.Pop(&p.starts).(int)
		b := p.blocks[start]
		delete(p.blocks, start)
		for i, col := range b {
			if col.depth == 0 {
				continue
			}
			covered := col.depth >= uint64(minDepth)
			if covered {
				st.covBases++
				st.summedCoverage += col.depth
				st.baseQSum += col.sum
				st.baseQCnt += col.count
			}
			if len(st.hist) > 0 {
				bin := (start + i - st.regBeg) / st.binWidth
				if bin < len(st.hist) {
					if plot {
						st.hist[bin] += uint32(col.depth)
					} else if covered {
						st.hist[bin]++
					}
				}
			}
		}
		p.spare = b
	}
}

// covEndHeap is a min-heap of open-interval end positions.
type covEndHeap []int

func (h covEndHeap) Len() int           { return len(h) }
func (h covEndHeap) Less(i, j int) bool { return h[i] < h[j] }
func (h covEndHeap) Swap(i, j int)      { h[i], h[j] = h[j], h[i] }
func (h *covEndHeap) Push(x any)        { *h = append(*h, x.(int)) }
func (h *covEndHeap) Pop() any {
	old := *h
	n := len(old)
	v := old[n-1]
	*h = old[:n-1]
	return v
}

// cigarQueryLen returns the number of query bases consumed by cig (M/I/S/=/X),
// matching htslib's bam_cigar2qlen used by coverage's -l filter.
func cigarQueryLen(cig []sam.CigarOp) int {
	n := 0
	for _, op := range cig {
		switch op.Op() {
		case sam.CigarMatch, sam.CigarInsertion, sam.CigarSoftClip, sam.CigarEqual, sam.CigarMismatch:
			n += int(op.Length())
		}
	}
	return n
}

// summariseCoverage computes the per-region tabular row from a refState.
func summariseCoverage(name string, start, end int32, st *coverageRefState) CoverageRow {
	row := CoverageRow{
		RName:    name,
		StartPos: start,
		EndPos:   end,
		NumReads: st.nSelectedReads,
	}
	if st.nSelectedReads > 0 {
		row.MeanMapQ = float64(st.mapQSum) / float64(st.nSelectedReads)
	}
	if st.baseQCnt > 0 {
		row.MeanBaseQ = float64(st.baseQSum) / float64(st.baseQCnt)
	}
	row.CovBases = st.covBases
	regionLen := float64(end - (start - 1))
	if regionLen > 0 {
		row.Coverage = 100.0 * float64(st.covBases) / regionLen
		row.MeanDepth = float64(st.summedCoverage) / regionLen
	}
	return row
}

// blockChars8 are the eight UTF-8 block glyphs (LOWER ONE EIGHTH BLOCK …
// FULL BLOCK) used by upstream's default histogram. blockChars2 is the ASCII
// fallback selected by -A.
var (
	blockChars8 = []string{"▁", "▂", "▃", "▄", "▅", "▆", "▇", "█"}
	blockChars2 = []string{".", ":"}
)

const verticalLine = "│" // BOX DRAWINGS LIGHT VERTICAL

// printCoverageHist renders the per-reference histogram, mirroring upstream
// coverage.c print_hist. start/end are 1-based inclusive region bounds.
func printCoverageHist(w io.Writer, name string, start, end int32, st *coverageRefState, opts CoverageOptions) {
	beg := int64(start) - 1 // 0-based, half-open with end
	endPos := int64(end)
	regionLen := float64(endPos - beg)

	nBins := len(st.hist)
	binWidth := int64(st.binWidth)
	hist := st.hist

	full := !opts.ASCII
	blockChars := blockChars8
	blockLen := 8
	if !full {
		blockChars = blockChars2
		blockLen = 2
	}
	const nRows = 10

	histData := make([]float64, nBins)
	maxVal := 0.0
	scale := 100.0
	if opts.PlotDepth {
		scale = 1.0
	}
	for i := 0; i < nBins; i++ {
		histData[i] = scale * float64(hist[i]) / float64(binWidth)
		if histData[i] > maxVal {
			maxVal = histData[i]
		}
	}

	fmt.Fprintf(w, "%s (%sbp)\n", name, readableBPs(float64(st.length)))

	rowBinSize := maxVal / float64(nRows)
	for i := nRows - 1; i >= 0; i-- {
		currentBin := rowBinSize * float64(i)
		if opts.PlotDepth {
			fmt.Fprintf(w, ">%8.1f ", float64(i)*rowBinSize)
		} else {
			fmt.Fprintf(w, ">%7.2f%% ", currentBin)
		}
		if full {
			fmt.Fprint(w, verticalLine)
		} else {
			fmt.Fprint(w, "|")
		}
		for col := 0; col < nBins; col++ {
			// Upstream: int cur_val_diff = round(blockchar_len * (hist_data[col]
			// - current_bin) / row_bin_size) - 1; (coverage.c:256). When the
			// histogram is empty (max_val == 0, so row_bin_size == 0) this is
			// (int)(round(NaN) - 1) == (int)NaN — platform-dependent undefined
			// behaviour: 0 on ARM64 (FCVTZS), so the bar shows blockChars[0]
			// (▁); INT_MIN on x86-64 (CVTTSD2SI), which is < 0, so it shows a
			// space. Replicate upstream's cast with a float64->int32 conversion
			// (same hardware instruction as C) so the bar matches the upstream
			// binary byte-for-byte on either platform rather than pinning one.
			curValDiff := int(int32(math.Round(float64(blockLen)*(histData[col]-currentBin)/rowBinSize) - 1))
			if curValDiff < 0 {
				fmt.Fprint(w, " ")
			} else {
				if curValDiff >= blockLen {
					curValDiff = blockLen - 1
				}
				fmt.Fprint(w, blockChars[curValDiff])
			}
		}
		if full {
			fmt.Fprint(w, verticalLine)
		} else {
			fmt.Fprint(w, "|")
		}
		fmt.Fprint(w, " ")
		switch i {
		case 9:
			fmt.Fprintf(w, "Number of reads: %d", st.nSelectedReads)
		case 8:
			if st.nReads-st.nSelectedReads > 0 {
				fmt.Fprintf(w, "    (%d filtered)", st.nReads-st.nSelectedReads)
			}
		case 7:
			fmt.Fprintf(w, "Covered bases:   %sbp", readableBPs(float64(st.covBases)))
		case 6:
			fmt.Fprintf(w, "Percent covered: %s%%", formatG(100.0*float64(st.covBases)/regionLen, 4))
		case 5:
			fmt.Fprintf(w, "Mean coverage:   %sx", formatG(float64(st.summedCoverage)/regionLen, 3))
		case 4:
			mbq := 0.0
			if st.baseQCnt > 0 {
				mbq = float64(st.baseQSum) / float64(st.baseQCnt)
			}
			fmt.Fprintf(w, "Mean baseQ:      %s", formatG(mbq, 3))
		case 3:
			// The histogram uses the raw quotient, unlike tabular output.
			mmq := "nan"
			if st.nSelectedReads > 0 {
				mmq = formatG(float64(st.mapQSum)/float64(st.nSelectedReads), 3)
			}
			fmt.Fprintf(w, "Mean mapQ:       %s", mmq)
		case 1:
			fmt.Fprintf(w, "Histo bin width: %sbp", readableBPs(float64(binWidth)))
		case 0:
			if opts.PlotDepth {
				fmt.Fprintf(w, "Histo max cov:   %s", formatG(maxVal, 5))
			} else {
				fmt.Fprintf(w, "Histo max bin:   %s%%", formatG(maxVal, 5))
			}
		}
		fmt.Fprint(w, "\n")
	}

	// x-axis labels, centered in 10-char fields. Upstream prints a label at
	// beg+1, then every tenth bin, then the end coordinate.
	fmt.Fprintf(w, "     %s", centerText(readableBPs(float64(beg+1)), 10))
	for rest := 10; rest < 10*(nBins/10); rest += 10 {
		fmt.Fprint(w, centerText(readableBPs(float64(beg+binWidth*int64(rest))), 10))
	}
	lastPadding := nBins % 10
	fmt.Fprintf(w, "%*s%s", lastPadding, " ", centerText(readableBPs(float64(endPos)), 10))
	fmt.Fprint(w, "\n")
}

// readableBPs renders a base-pair count with K/M/G/T units, mirroring
// upstream coverage.c readable_bps (the decimal precision equals the chosen
// unit index, so "1000" -> "1K", "1500000" -> "1.50M").
func readableBPs(bp float64) string {
	units := []string{"", "K", "M", "G", "T"}
	i := 0
	for bp >= 1000 && i < len(units)-1 {
		bp /= 1000
		i++
	}
	return strconv.FormatFloat(bp, 'f', i, 64) + units[i]
}

// centerText centers text in a field of the given width, prefixing a single
// leading space, mirroring upstream coverage.c center_text. When the text is
// at least as wide as the field it is returned unpadded.
func centerText(text string, width int) string {
	l := len(text)
	if l > width {
		// Upstream asserts len <= width; defensively return the text as-is.
		return text
	}
	padding := (width - l) / 2
	paddingEx := (width - l) % 2
	if padding >= 1 {
		// " %*s%*s": a leading space, then text right-justified in l+padding,
		// then (padding-1+paddingEx) trailing spaces.
		return " " + fmt.Sprintf("%*s%*s", l+padding, text, padding-1+paddingEx, " ")
	}
	return text
}

// formatG renders v using C's "%.<prec>g" semantics (shortest of %e/%f with
// the given number of significant digits, trailing zeros stripped), matching
// the histogram side-panel statistics printed by upstream coverage.c.
func formatG(v float64, prec int) string {
	return strconv.FormatFloat(v, 'g', prec, 64)
}

// formatGShortest renders v using C's bare "%g" semantics, which defaults to
// 6 significant digits. Used by the tabular coverage / mean-depth columns.
func formatGShortest(v float64) string {
	return strconv.FormatFloat(v, 'g', 6, 64)
}
