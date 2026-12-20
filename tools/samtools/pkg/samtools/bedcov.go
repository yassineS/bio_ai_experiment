package samtools

import (
	"bufio"
	"cmp"
	"errors"
	"fmt"
	"io"
	"os"
	"slices"
	"sort"
	"strconv"
	"strings"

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
	Filter                               *string
	RequiredFields                       *int
	DecodeMD                             *bool
	IgnoreMD5                            bool
	SuppressHTSErrors                    bool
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

// ErrBedcovReported means the command has already emitted diagnostics.
var ErrBedcovReported = errors.New("bedcov failed")

type bedcovSource struct {
	path string
	idx  referenceIndex
}

func bedcovIOError(err error) string {
	var pe *os.PathError
	if errors.As(err, &pe) {
		err = pe.Err
	}
	msg := err.Error()
	return strings.ToUpper(msg[:1]) + msg[1:]
}

func openBedcovSource(name, index string, diag io.Writer, o BedcovOptions) (bedcovSource, *sam.Header, error) {
	path, _, _ := strings.Cut(name, "##idx##")
	indexed := name
	if o.CustomIndex {
		indexed = path + "##idx##" + index
	}
	hts := diag
	if o.SuppressHTSErrors {
		hts = io.Discard
	}
	hdr, isCRAM, err := bedcovHeaderFromPath(path)
	if err != nil {
		var pe *os.PathError
		if errors.As(err, &pe) {
			fmt.Fprintf(hts, "[E::hts_open_format] Failed to open file \"%s\" : %s\n", path, bedcovIOError(err))
		}
		fmt.Fprintf(diag, "ERROR: fail to open index BAM file '%s'\n", name)
		return bedcovSource{}, nil, ErrBedcovReported
	}
	idx, err := loadReferenceIndex(indexed, isCRAM, hts)
	if err != nil {
		fmt.Fprintf(diag, "ERROR: fail to open index BAM file '%s'\n", name)
		return bedcovSource{}, nil, ErrBedcovReported
	}
	return bedcovSource{path, idx}, hdr, nil
}

func scanCoverage(src bedcovSource, file int, byChrom map[string][]*covRow, o BedcovOptions) error {
	// Indexed streams advance in coordinate order within a contig. Once
	// the read start reaches the end of a BED interval, later reads can
	// no longer contribute. Release the spans before scanning the next
	// intervals, keeping only the output values and any joint -d 0 union.
	var active []*covRow
	var chrom string
	finish := func(rows []*covRow) {
		for _, row := range rows {
			c := &row.results[file]
			if o.Threshold > 0 {
				c.bases = coveredBases(c.spans, o.Threshold)
			}
			c.spans = nil
			c.ends = nil
		}
	}
	add := func(rec *sam.Record) {
		if rec.Flag&(o.Exclude|sam.FlagUnmapped) != 0 || int(rec.MapQ) < o.MinMQ {
			return
		}
		if rec.RName != chrom {
			finish(active)
			chrom = rec.RName
			active = byChrom[chrom]
		}
		if len(active) == 0 {
			return
		}
		start := int(rec.Pos) - 1
		end := start + rec.Cigar.ReferenceLength()
		if active[0].prefixEnd <= start {
			i := sort.Search(len(active), func(i int) bool { return active[i].prefixEnd > start })
			finish(active[:i])
			active = active[i:]
		}
		for _, row := range active {
			if row.ChromStart >= max(end, start+1) {
				break
			}
			if row.ChromEnd > start && row.ChromEnd > row.ChromStart {
				row.add(rec, file, start, end, o)
			}
		}
	}
	var err error
	if src.idx.crai != nil {
		err = scanBedCRAM(src.path, src.idx.crai, byChrom, o, add)
	} else {
		err = scanBedBAM(src.path, src.idx, byChrom, o, add)
	}
	if err != nil {
		return err
	}
	finish(active)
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

func bedcovCoord(s string) (int, string, bool) {
	s = strings.TrimLeft(s, " \t\v\f\r")
	i := 0
	if len(s) > 0 && (s[0] == '+' || s[0] == '-') {
		i++
	}
	for i < len(s) && s[i] >= '0' && s[i] <= '9' {
		i++
	}
	n, err := strconv.Atoi(s[:i])
	return n, s[i:], err == nil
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
	// Validate alignments and indexes before consuming any BED records.
	var hdr *sam.Header
	sources := make([]bedcovSource, len(paths))
	for i, path := range paths {
		idx := ""
		if o.CustomIndex {
			idx = indexes[i]
		}
		src, h, err := openBedcovSource(path, idx, diag, o)
		if err != nil {
			return err
		}
		sources[i] = src
		if i == 0 {
			hdr = h
		}
	}
	f, err := iohelper.OpenReader(bedPath)
	if err != nil {
		return fmt.Errorf("can't open BED file '%s': %s", bedPath, bedcovIOError(err))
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
		// The first field starts in column one. Upstream reads two signed
		// decimals with sscanf and preserves all trailing text verbatim.
		if i := strings.IndexAny(line, " \t\v\f\r"); i > 0 {
			chrom := line[:i]
			lo, rest, ok := bedcovCoord(line[i:])
			hi, _, okEnd := bedcovCoord(rest)
			if ok && okEnd && hi >= lo && hdr.RefIndex(chrom) >= 0 {
				row := &covRow{Record: bed.Record{Chrom: chrom, ChromStart: lo, ChromEnd: hi}, line: line, results: make([]covResult, len(paths))}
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
	if header != "" {
		if _, err := fmt.Fprintln(out, header); err != nil {
			return err
		}
	}
	if len(rows) > 0 {
		for i, src := range sources {
			if err := scanCoverage(src, i, byChrom, o); err != nil {
				if errors.Is(err, ErrBedcovFilter) && !o.SuppressHTSErrors {
					fmt.Fprintln(diag, "[E::sam_passes_filter]", ErrBedcovFilter)
				}
				return err
			}
		}
	}
	w := bufio.NewWriter(out)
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
		return ErrBedcovReported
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
