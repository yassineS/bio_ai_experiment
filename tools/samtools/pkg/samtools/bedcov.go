package samtools

import (
	"bufio"
	"cmp"
	"fmt"
	"io"
	"slices"
	"sort"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bed"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// BedcovOptions configures per-file coverage and optional columns.
type BedcovOptions struct {
	MinMQ, Threshold, MaxDepth           int
	Exclude                              uint16
	SkipGaps, Header, Count, CustomIndex bool
	Reference                            string
}

type covSpan struct{ start, end int }
type covResult struct {
	sum          int64
	bases, count int
	spans        []covSpan
	ends         []int
	last         int
}
type covRow struct {
	bed.Record
	line      string
	prefixEnd int
	results   []covResult
	union     []covSpan
}

// A threshold of zero counts positions visited by the joint pileup,
// including deletions and skips, even for files with no reads there.
func coveredBases(spans []covSpan, threshold int) int {
	type event struct{ x, delta int }
	events := make([]event, 0, 2*len(spans))
	for _, s := range spans {
		events = append(events, event{s.start, 1}, event{s.end, -1})
	}
	slices.SortFunc(events, func(a, b event) int { return cmp.Compare(a.x, b.x) })
	total, depth, last := 0, 0, 0
	for _, e := range events {
		if depth >= threshold {
			total += e.x - last
		}
		depth += e.delta
		last = e.x
	}
	return total
}

func (row *covRow) add(rec *sam.Record, file, start, end int, o BedcovOptions) {
	c := &row.results[file]
	// HTSlib uses a one-base footprint for index queries, but the
	// pileup only admits a zero-span read ahead of its cursor.
	if end == start && c.last == start {
		return
	}
	// HTSlib admits the first read at a new pileup position before
	// checking the live depth for subsequent reads at that position.
	limit := max(o.Threshold, o.MaxDepth)
	if limit < 1<<31-1 {
		if c.last != start {
			c.ends = slices.DeleteFunc(c.ends, func(x int) bool { return x < start })
		} else if len(c.ends) >= limit {
			return
		}
		c.ends = append(c.ends, end)
	}
	c.last = start
	c.count++
	if o.Threshold == 0 && end > start {
		// Coalesce consecutive spans in each sorted stream before computing
		// the union across files.
		span := covSpan{max(row.ChromStart, start), min(row.ChromEnd, end)}
		if n := len(row.union); n > 0 && row.union[n-1].start <= span.start && row.union[n-1].end >= span.start {
			row.union[n-1].end = max(row.union[n-1].end, span.end)
		} else {
			row.union = append(row.union, span)
		}
	}
	for _, op := range rec.Cigar {
		gap := false
		switch op.Op() {
		case sam.CigarDeletion, sam.CigarSkipped:
			gap = true
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch:
		default:
			continue
		}
		stop := start + int(op.Length())
		lo, hi := max(row.ChromStart, start), min(row.ChromEnd, stop)
		if lo < hi && (!gap || !o.SkipGaps && o.Threshold < 0) {
			c.sum += int64(hi - lo)
			if o.Threshold > 0 {
				c.spans = append(c.spans, covSpan{lo, hi})
			}
		}
		start = stop
	}
}

func scanCoverage(path, index string, file int, byChrom map[string][]*covRow, o BedcovOptions) error {
	path, inline, _ := strings.Cut(path, "##idx##")
	if !o.CustomIndex {
		index = inline
	}
	isCRAM, err := pathIsCRAM(path)
	if err != nil {
		return err
	}
	idx, err := openAlignmentIndex(path, index, isCRAM)
	if err != nil {
		return err
	}
	defer idx.Close()
	add := func(rec *sam.Record) {
		if rec.Flag&(o.Exclude|sam.FlagUnmapped) != 0 || int(rec.MapQ) < o.MinMQ {
			return
		}
		rows := byChrom[rec.RName]
		if len(rows) == 0 {
			return
		}
		start := int(rec.Pos) - 1
		end := start + rec.Cigar.ReferenceLength()
		i := sort.Search(len(rows), func(i int) bool { return rows[i].prefixEnd > start })
		for ; i < len(rows) && rows[i].ChromStart < max(end, start+1); i++ {
			row := rows[i]
			if row.ChromEnd > start && row.ChromEnd > row.ChromStart {
				row.add(rec, file, start, end, o)
			}
		}
	}
	if isCRAM {
		err = scanBedCRAM(path, o.Reference, idx, byChrom, add)
	} else {
		err = scanBedBAM(path, idx, byChrom, add)
	}
	if err != nil {
		return err
	}
	for _, rows := range byChrom {
		for _, row := range rows {
			c := &row.results[file]
			if o.Threshold > 0 {
				c.bases = coveredBases(c.spans, o.Threshold)
			}
			c.spans = nil
			c.ends = nil
		}
	}
	return nil
}

func bedcovHeader(raw string, paths []string, o BedcovOptions) string {
	if !strings.HasPrefix(raw, "#chrom\t") {
		cols := strings.Fields("chrom chromStart chromEnd name score strand thickStart thickEnd itemRgb blockCount blockSizes blockStarts")
		n := strings.Count(raw, "\t") + 1
		for len(cols) < n {
			cols = append(cols, ".")
		}
		raw = "#" + strings.Join(cols[:n], "\t")
	}
	for _, col := range []string{"cov", "depth", "count"} {
		if col == "depth" && o.Threshold < 0 || col == "count" && !o.Count {
			continue
		}
		for _, path := range paths {
			raw += "\t" + path + "_" + col
		}
	}
	return raw
}

// Bedcov accumulates coverage for overlapping intervals while preserving
// BED input order and all original fields, including nonstandard columns.
func Bedcov(bedPath string, paths []string, out, diag io.Writer, o BedcovOptions) error {
	var indexes []string
	if o.CustomIndex {
		if len(paths)%2 != 0 {
			return fmt.Errorf("expected one index per alignment")
		}
		indexes = paths[len(paths)/2:]
		paths = paths[:len(paths)/2]
	}
	if len(paths) == 0 {
		return fmt.Errorf("no alignment inputs")
	}
	firstPath, _, _ := strings.Cut(paths[0], "##idx##")
	first, err := alnio.OpenReader(firstPath, "")
	if err != nil {
		return err
	}
	hdr := first.Header()
	first.Close()
	f, err := iohelper.OpenReader(bedPath)
	if err != nil {
		return err
	}
	defer f.Close()
	sc := bufio.NewScanner(f)
	sc.Buffer(nil, 16<<20)
	var rows []*covRow
	byChrom := map[string][]*covRow{}
	var header string
	bad := 0
	for sc.Scan() {
		line := sc.Text()
		if line == "" || strings.HasPrefix(line, "track ") || strings.HasPrefix(line, "browser ") {
			continue
		}
		if strings.HasPrefix(line, "#") && !strings.HasPrefix(line, "#chrom\t") {
			continue
		}
		if o.Header && header == "" {
			header = bedcovHeader(line, paths, o)
		}
		if line[0] == '#' {
			continue
		}
		fields := strings.Fields(line)
		if len(fields) >= 3 {
			lo, a := strconv.Atoi(fields[1])
			hi, b := strconv.Atoi(fields[2])
			if a == nil && b == nil && hi >= lo && hdr.RefIndex(fields[0]) >= 0 {
				row := &covRow{Record: bed.Record{Chrom: fields[0], ChromStart: lo, ChromEnd: hi}, line: line, results: make([]covResult, len(paths))}
				rows = append(rows, row)
				byChrom[row.Chrom] = append(byChrom[row.Chrom], row)
				continue
			}
		}
		fmt.Fprintf(diag, "Errors in BED line '%s'\n", line)
		bad++
	}
	if err := sc.Err(); err != nil {
		return err
	}
	for _, group := range byChrom {
		slices.SortFunc(group, func(a, b *covRow) int { return cmp.Compare(a.ChromStart, b.ChromStart) })
		end := 0
		for _, row := range group {
			end = max(end, row.ChromEnd)
			row.prefixEnd = end
		}
	}
	for i, path := range paths {
		idx := ""
		if o.CustomIndex {
			idx = indexes[i]
		}
		if err := scanCoverage(path, idx, i, byChrom, o); err != nil {
			return err
		}
	}
	w := bufio.NewWriter(out)
	if header != "" {
		fmt.Fprintln(w, header)
	}
	for _, row := range rows {
		w.WriteString(row.line)
		for _, c := range row.results {
			fmt.Fprintf(w, "\t%d", c.sum)
		}
		if o.Threshold >= 0 {
			union := coveredBases(row.union, 1)
			for _, c := range row.results {
				if o.Threshold == 0 {
					c.bases = union
				}
				fmt.Fprintf(w, "\t%d", c.bases)
			}
		}
		if o.Count {
			for _, c := range row.results {
				fmt.Fprintf(w, "\t%d", c.count)
			}
		}
		w.WriteByte('\n')
	}
	if err := w.Flush(); err != nil {
		return err
	}
	if bad > 0 {
		return fmt.Errorf("%d invalid BED lines", bad)
	}
	return nil
}

// ChangeFlags updates the bedcov exclusion mask in command-line order.
func (o *BedcovOptions) ChangeFlags(s string, add bool) error {
	n, ok := parseFlagWord(s)
	if !ok || n > 4095 {
		return fmt.Errorf("unsupported SAM flag %q", s)
	}
	if add {
		o.Exclude |= uint16(n)
	} else {
		o.Exclude &^= uint16(n)
	}
	return nil
}
