package samtools

import (
	"fmt"
	"io"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// FlagstatCounts is the tally of flag combinations needed to render the
// samtools flagstat report. Each counter is a [QC-passed,
// QC-failed] pair where QC-failed sums records with the 0x200 flag bit set.
type FlagstatCounts struct {
	Total             [2]int
	Primary           [2]int
	Secondary         [2]int
	Supplementary     [2]int
	Duplicates        [2]int
	PrimaryDuplicates [2]int
	Mapped            [2]int
	PrimaryMapped     [2]int
	Paired            [2]int
	Read1             [2]int
	Read2             [2]int
	ProperlyPaired    [2]int
	WithItselfAndMate [2]int
	Singletons        [2]int
	MateDiffChr       [2]int
	MateDiffChrMapq5  [2]int
}

// CountFlagstat consumes a SAM/BAM stream from r and returns the flagstat
// tallies. The header is parsed first via sam.NewReader.
func CountFlagstat(r io.Reader) (*FlagstatCounts, error) {
	return CountFlagstatThreaded(r, 0)
}

// CountFlagstatThreaded is CountFlagstat with block-parallel BGZF input decode
// wired to a thread count (`-@/--threads`). When threads >= 2 and the input is
// a BGZF-wrapped BAM, its blocks are inflated concurrently; the tallies are
// identical for any thread count because the decoded record stream is identical.
func CountFlagstatThreaded(r io.Reader, threads int) (*FlagstatCounts, error) {
	return countFlags(r, "stream", CountOptions{Threads: threads})
}

func countFlags(r io.Reader, path string, o CountOptions) (*FlagstatCounts, error) {
	rd, closeReader, err := newCountReader(r, o, byFlag)
	if err != nil {
		return nil, fmt.Errorf("Failed to read header for %q: %w", path, err)
	}
	defer closeReader()
	var names map[string]int
	if _, ok := rd.(*sam.SAMReader); ok {
		names, _, err = samIndexReferences(rd.Header())
		if err != nil {
			return nil, fmt.Errorf("Failed to read header for %q: %w", path, err)
		}
	}
	c := &FlagstatCounts{}
	err = scanCounts(rd, o, names, byFlag, func(rec *sam.Record) error { c.add(rec); return nil })
	if err != nil {
		return nil, fmt.Errorf("error reading from %q: %w", path, err)
	}
	return c, nil
}

// add updates the counters for one record.
func (c *FlagstatCounts) add(r *sam.Record) {
	idx := 0
	if r.IsQCFail() {
		idx = 1
	}
	c.Total[idx]++

	mapped, duplicate := r.IsMapped(), r.IsDuplicate()
	if mapped {
		c.Mapped[idx]++
	}
	if duplicate {
		c.Duplicates[idx]++
	}

	switch {
	case r.IsSecondary():
		c.Secondary[idx]++
		return
	case r.IsSupplementary():
		c.Supplementary[idx]++
		return
	default:
		c.Primary[idx]++
	}

	if mapped {
		c.PrimaryMapped[idx]++
	}
	if duplicate {
		c.PrimaryDuplicates[idx]++
	}

	if !r.IsPaired() {
		return
	}
	c.Paired[idx]++
	if r.IsRead1() {
		c.Read1[idx]++
	}
	if r.IsRead2() {
		c.Read2[idx]++
	}
	if !mapped {
		return
	}
	if r.IsProperPair() {
		c.ProperlyPaired[idx]++
	}
	if r.IsMateUnmapped() {
		c.Singletons[idx]++
		return
	}
	c.WithItselfAndMate[idx]++
	// RNEXT can refer to the read's reference by name or by "=".
	if r.RNext != "=" && r.RNext != r.RName {
		c.MateDiffChr[idx]++
		if r.MapQ >= 5 {
			c.MateDiffChrMapq5[idx]++
		}
	}
}

// flagstatPercent divides in single precision to match samtools's rounding.
func flagstatPercent(num, denom int) float64 {
	return float64(float32(num)/float32(denom)) * 100
}

// Format writes the 16-line samtools flagstat report to w.
func (c *FlagstatCounts) Format(w io.Writer) error {
	pct := func(num, denom int) string {
		if denom == 0 {
			return "N/A"
		}
		return fmt.Sprintf("%.2f%%", flagstatPercent(num, denom))
	}

	lines := []string{
		fmt.Sprintf("%d + %d in total (QC-passed reads + QC-failed reads)", c.Total[0], c.Total[1]),
		fmt.Sprintf("%d + %d primary", c.Primary[0], c.Primary[1]),
		fmt.Sprintf("%d + %d secondary", c.Secondary[0], c.Secondary[1]),
		fmt.Sprintf("%d + %d supplementary", c.Supplementary[0], c.Supplementary[1]),
		fmt.Sprintf("%d + %d duplicates", c.Duplicates[0], c.Duplicates[1]),
		fmt.Sprintf("%d + %d primary duplicates", c.PrimaryDuplicates[0], c.PrimaryDuplicates[1]),
		fmt.Sprintf("%d + %d mapped (%s : %s)", c.Mapped[0], c.Mapped[1], pct(c.Mapped[0], c.Total[0]), pct(c.Mapped[1], c.Total[1])),
		fmt.Sprintf("%d + %d primary mapped (%s : %s)", c.PrimaryMapped[0], c.PrimaryMapped[1], pct(c.PrimaryMapped[0], c.Primary[0]), pct(c.PrimaryMapped[1], c.Primary[1])),
		fmt.Sprintf("%d + %d paired in sequencing", c.Paired[0], c.Paired[1]),
		fmt.Sprintf("%d + %d read1", c.Read1[0], c.Read1[1]),
		fmt.Sprintf("%d + %d read2", c.Read2[0], c.Read2[1]),
		fmt.Sprintf("%d + %d properly paired (%s : %s)", c.ProperlyPaired[0], c.ProperlyPaired[1], pct(c.ProperlyPaired[0], c.Paired[0]), pct(c.ProperlyPaired[1], c.Paired[1])),
		fmt.Sprintf("%d + %d with itself and mate mapped", c.WithItselfAndMate[0], c.WithItselfAndMate[1]),
		fmt.Sprintf("%d + %d singletons (%s : %s)", c.Singletons[0], c.Singletons[1], pct(c.Singletons[0], c.Paired[0]), pct(c.Singletons[1], c.Paired[1])),
		fmt.Sprintf("%d + %d with mate mapped to a different chr", c.MateDiffChr[0], c.MateDiffChr[1]),
		fmt.Sprintf("%d + %d with mate mapped to a different chr (mapQ>=5)", c.MateDiffChrMapq5[0], c.MateDiffChrMapq5[1]),
	}
	for _, ln := range lines {
		if _, err := fmt.Fprintln(w, ln); err != nil {
			return err
		}
	}
	return nil
}

// Flagstat is the high-level entry point used by the CLI: reads from r,
// writes the report to w.
func Flagstat(r io.Reader, w io.Writer) error {
	return FlagstatThreaded(r, w, 0)
}

// FlagstatThreaded is Flagstat with block-parallel BGZF input decode wired to a
// thread count (`-@/--threads`). The report is byte-identical for any thread
// count; threading only changes decode throughput.
func FlagstatThreaded(r io.Reader, w io.Writer, threads int) error {
	c, err := CountFlagstatThreaded(r, threads)
	if err != nil {
		return err
	}
	return c.Format(w)
}

// FlagstatFile opens the alignment file at path (SAM, BAM, or CRAM; "-" is
// stdin) and writes its flagstat report to w. When threads >= 2 and the input
// is a BGZF-wrapped BAM, the BGZF blocks are inflated concurrently across up to
// threads worker goroutines; the report is identical to the single-threaded
// path. Opening the raw file here (rather than a pre-decompressed stream) is
// what lets the parallel BGZF reader engage.
func FlagstatFile(path string, w io.Writer, threads int) error {
	return FlagstatFileFormat(path, w, threads, "default")
}

// FlagstatFileFormat emits the requested text, JSON or TSV report.
func FlagstatFileFormat(path string, w io.Writer, threads int, format string) error {
	return FlagstatWithOptions(path, w, format, CountOptions{Threads: threads})
}

// FlagstatWithOptions counts alignments using the selected input and report options.
func FlagstatWithOptions(path string, w io.Writer, format string, o CountOptions) error {
	f, err := iohelper.OpenRaw(path)
	if err != nil {
		return fmt.Errorf("Cannot open input file %q: %w", path, err)
	}
	defer f.Close()
	c, err := countFlags(f, path, o)
	if err != nil {
		return err
	}
	// Upstream recognizes only the exact lower- and upper-case spellings.
	switch format {
	case "json", "JSON":
		return c.formatTable(w, true)
	case "tsv", "TSV":
		return c.formatTable(w, false)
	default:
		return c.Format(w)
	}
}

func (c *FlagstatCounts) formatTable(w io.Writer, json bool) error {
	type row struct {
		name  string
		n     [2]int
		denom *[2]int
	}
	rows := []row{
		{"total", c.Total, nil}, {"primary", c.Primary, nil}, {"secondary", c.Secondary, nil}, {"supplementary", c.Supplementary, nil},
		{"duplicates", c.Duplicates, nil}, {"primary duplicates", c.PrimaryDuplicates, nil},
		{"mapped", c.Mapped, nil}, {"mapped %", c.Mapped, &c.Total},
		{"primary mapped", c.PrimaryMapped, nil}, {"primary mapped %", c.PrimaryMapped, &c.Primary},
		{"paired in sequencing", c.Paired, nil}, {"read1", c.Read1, nil}, {"read2", c.Read2, nil},
		{"properly paired", c.ProperlyPaired, nil}, {"properly paired %", c.ProperlyPaired, &c.Paired},
		{"with itself and mate mapped", c.WithItselfAndMate, nil}, {"singletons", c.Singletons, nil}, {"singletons %", c.Singletons, &c.Paired},
		{"with mate mapped to a different chr", c.MateDiffChr, nil}, {"with mate mapped to a different chr (mapQ>=5)", c.MateDiffChrMapq5, nil},
	}
	value := func(r row, i int) string {
		if r.denom == nil {
			return fmt.Sprint(r.n[i])
		}
		if r.denom[i] == 0 {
			if json {
				return "null"
			}
			return "N/A"
		}
		v := fmt.Sprintf("%.2f", flagstatPercent(r.n[i], r.denom[i]))
		if !json {
			v += "%"
		}
		return v
	}
	var b strings.Builder
	if json {
		b.WriteString("{\n")
		for i, label := range []string{"QC-passed reads", "QC-failed reads"} {
			if i != 0 {
				b.WriteString(",\n")
			}
			fmt.Fprintf(&b, " %q: { \n", label)
			for j, r := range rows {
				if j > 0 {
					b.WriteString(", \n")
				}
				fmt.Fprintf(&b, "  %q: %s", strings.Replace(r.name, "mapQ>=5", "mapQ >= 5", 1), value(r, i))
			}
			b.WriteString(" \n }")
		}
		b.WriteString("\n}\n")
	} else {
		rows[0].name = "total (QC-passed reads + QC-failed reads)"
		for _, r := range rows {
			fmt.Fprintf(&b, "%s\t%s\t%s\n", value(r, 0), value(r, 1), r.name)
		}
	}
	_, err := io.WriteString(w, b.String())
	return err
}
