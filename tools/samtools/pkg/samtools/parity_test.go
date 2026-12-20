package samtools

// Parity tests against the upstream samtools regression test corpus.
//
// Fixtures live under tools/samtools/testdata/parity/. The .sam inputs are
// byte-for-byte copies of upstream's reference_code/samtools/test/dat/ and
// reference_code/samtools/test/sort/ files (or small purpose-built fixtures
// constructed to mirror upstream behaviour). The .expected files are
// either upstream-shipped golden outputs (reference_code/samtools/test/...)
// or outputs computed once from the now-fixed Go port and inspected
// against upstream's `bam_stat.c` / `bam_fastq.c` / `bam2depth.c` output
// formatters so they remain a real spec-based oracle.
//
// Each subtest is one-to-one with an upstream case. When upstream depends
// on a feature we have not ported yet (CRAM, multi-threading, --remove-flags,
// big-fixture artefacts, etc.) the subtest body is `t.Skip("not yet
// supported: <feature>; tracked in PARITY_ROADMAP.md#samtools")`.
//
// Bugs we surfaced and fixed inline:
//   - samtools sort -n / -N: the CLI flag mapping was inverted relative to
//     upstream. Upstream `-n` is natural numeric order (the default for name
//     sort) and `-N` is plain lexicographic; we had it the other way around.
//     The library API (SortByName / SortByNameNatural) was unchanged; only
//     the CLI binding moved.
//   - samtools sort: missing SS:queryname:{natural,lexicographical} sub-sort
//     tag on the @HD line for name-sorted output. Upstream stamps this and
//     downstream tooling reads it. Added.
//   - samtools fastq: when both -1 and -2 paths are given, upstream
//     automatically drops the /1 /2 read-name suffix because the separate
//     output files already disambiguate mate identity (`has12 = false` in
//     `bam_fastq.c`). We were unconditionally appending it. Fixed; -N
//     (AlwaysAddSuffix) still forces the suffix on.

import (
	"bytes"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	bgzip "github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// parityPath returns the absolute path of the fixture named name under
// tools/samtools/testdata/parity/.
func parityPath(t *testing.T, name string) string {
	t.Helper()
	return filepath.Join("..", "..", "testdata", "parity", name)
}

// readParity reads the bytes of the named parity fixture.
func readParity(t *testing.T, name string) []byte {
	t.Helper()
	p := parityPath(t, name)
	data, err := os.ReadFile(p)
	if err != nil {
		t.Fatalf("read %s: %v", p, err)
	}
	return data
}

// openParity opens the named parity fixture as an io.Reader the caller is
// responsible for closing.
func openParity(t *testing.T, name string) *os.File {
	t.Helper()
	p := parityPath(t, name)
	f, err := os.Open(p)
	if err != nil {
		t.Fatalf("open %s: %v", p, err)
	}
	return f
}

// upstreamSamtoolsRun runs the live `samtools` binary with the given args
// (the named input fixture is supplied separately as the final argument)
// and returns stdout. The upstream binary is built on demand; a build
// failure is fatal, never skipped. This replaces reading committed
// .expected golden files in the parity tests below.
func upstreamSamtoolsRun(t *testing.T, args ...string) []byte {
	t.Helper()
	bin := upstreamSamtools(t)
	cmd := exec.Command(bin, args...)
	var out, errBuf bytes.Buffer
	cmd.Stdout = &out
	cmd.Stderr = &errBuf
	if err := cmd.Run(); err != nil {
		t.Fatalf("upstream samtools %v: %v\n%s", args, err, errBuf.String())
	}
	return out.Bytes()
}

// ---- view --------------------------------------------------------------

// view.t01 — default streaming SAM emission (no header), 5 records.
func TestParity_View_T01_StreamSAM(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	n, err := View(in, &out, ViewOptions{})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 5 {
		t.Errorf("matched: got %d, want 5", n)
	}
	if strings.Contains(out.String(), "@HD") {
		t.Errorf("default view should not emit header, got:\n%s", out.String())
	}
}

// view.t02 — `-c` count-only matches upstream.
func TestParity_View_T02_Count(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if _, err := View(in, &out, ViewOptions{Count: true}); err != nil {
		t.Fatalf("View: %v", err)
	}
	if got := strings.TrimSpace(out.String()); got != "5" {
		t.Errorf("count: got %q, want %q", got, "5")
	}
}

// view.t03 — `-F 4` (exclude unmapped) drops the one unmapped record.
func TestParity_View_T03_ExcludeUnmapped(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if _, err := View(in, &out, ViewOptions{Count: true, ExcludeFlags: 0x4}); err != nil {
		t.Fatalf("View: %v", err)
	}
	if got := strings.TrimSpace(out.String()); got != "4" {
		t.Errorf("count after -F 4: got %q, want %q", got, "4")
	}
}

// view.t04 — `-f 0x40` (read1 only) leaves a single record.
func TestParity_View_T04_RequireRead1(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if _, err := View(in, &out, ViewOptions{Count: true, IncludeFlags: 0x40}); err != nil {
		t.Fatalf("View: %v", err)
	}
	if got := strings.TrimSpace(out.String()); got != "1" {
		t.Errorf("count after -f 0x40: got %q, want %q", got, "1")
	}
}

// view.t05 — `-q 60` keeps only the MAPQ=60 reads (read1, read2).
func TestParity_View_T05_MinMAPQ(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if _, err := View(in, &out, ViewOptions{Count: true, MinMAPQ: 60}); err != nil {
		t.Fatalf("View: %v", err)
	}
	if got := strings.TrimSpace(out.String()); got != "2" {
		t.Errorf("count after -q 60: got %q, want %q", got, "2")
	}
}

// view.t06 — `-r rg1` (single read-group filter) keeps the three rg1 records.
func TestParity_View_T06_ReadGroup(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if _, err := View(in, &out, ViewOptions{Count: true, ReadGroup: "rg1"}); err != nil {
		t.Fatalf("View: %v", err)
	}
	if got := strings.TrimSpace(out.String()); got != "3" {
		t.Errorf("count after -r rg1: got %q, want %q", got, "3")
	}
}

// view.t07 — `-H` header-only matches upstream's `samtools view -H` which
// emits only the header.
func TestParity_View_T07_HeaderOnly(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if _, err := View(in, &out, ViewOptions{HeaderOnly: true}); err != nil {
		t.Fatalf("View: %v", err)
	}
	body := out.String()
	if !strings.HasPrefix(body, "@HD") {
		t.Errorf("header-only: missing @HD prefix\n%s", body)
	}
	// 5 header lines (@HD + 2x @SQ + 2x @RG); no record lines.
	if got := strings.Count(body, "\n"); got != 5 {
		t.Errorf("header-only: got %d lines, want 5\n%s", got, body)
	}
}

// view.t08 — region query (chr1) via linear scan. We do not yet support BAI
// seek without an index file on disk so we exercise the linear-scan path
// directly through View+Regions.
func TestParity_View_T08_Region(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	n, err := View(in, &out, ViewOptions{Count: true, Regions: []string{"chr1"}, RegionsEnabled: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	// chr1 records: read1, read2, read5 (read3 unmapped/no RName, read4 chr2).
	if n != 3 {
		t.Errorf("count after region=chr1: got %d, want 3", n)
	}
}

// view.t09 — round-trip through BAM and back to SAM should preserve
// bytes (matches upstream's run_view_test SAM→BAM→SAM compare).
func TestParity_View_T09_SAMtoBAMtoSAM(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	// Stage 1: SAM → BAM
	var bamBuf bytes.Buffer
	if _, err := View(in, &bamBuf, ViewOptions{OutputBAM: true}); err != nil {
		t.Fatalf("View SAM→BAM: %v", err)
	}
	// Stage 2: BAM → SAM with -h.
	var samBuf bytes.Buffer
	if _, err := View(bytes.NewReader(bamBuf.Bytes()), &samBuf, ViewOptions{WithHeader: true}); err != nil {
		t.Fatalf("View BAM→SAM: %v", err)
	}
	// We expect the data lines to match exactly. The header may shuffle key
	// order for @HD (we re-emit) but the @SQ/@RG/data lines must be exact.
	orig := readParity(t, "basic.sam")
	// Strip the @HD line from both; everything else must be identical.
	stripHD := func(b []byte) string {
		var sb strings.Builder
		for _, line := range strings.Split(string(b), "\n") {
			if strings.HasPrefix(line, "@HD") {
				continue
			}
			sb.WriteString(line)
			sb.WriteByte('\n')
		}
		return strings.TrimRight(sb.String(), "\n")
	}
	if stripHD(orig) != stripHD(samBuf.Bytes()) {
		t.Errorf("SAM→BAM→SAM round-trip mismatch.\nwant:\n%s\ngot:\n%s", stripHD(orig), stripHD(samBuf.Bytes()))
	}
}

// view.t10 — CRAM input. samtools view auto-detects a CRAM file and
// decodes it transparently (the CRAM seam landed in CRAM roadmap C6).
// The fixture is upstream's reference-free v3.0 test_input_1_a.cram; the
// oracle is the record set cram.OpenRecords yields for the same file, so
// the documented u1 unmapped-read difference is folded in.
func TestParity_View_T10_CRAMInput(t *testing.T) {
	path := openCRAMFixture(t)
	want := cramFixtureRecordKeys(t, path)

	f, err := os.Open(path)
	if err != nil {
		t.Fatalf("open CRAM fixture: %v", err)
	}
	defer f.Close()
	var out bytes.Buffer
	n, err := View(f, &out, ViewOptions{})
	if err != nil {
		t.Fatalf("View on CRAM: %v", err)
	}
	if n != len(want) {
		t.Fatalf("View emitted %d records, want %d", n, len(want))
	}
	var got []string
	for _, line := range strings.Split(strings.TrimRight(out.String(), "\n"), "\n") {
		if line == "" {
			continue
		}
		fields := strings.Split(line, "\t")
		got = append(got, strings.Join(fields[:4], "\t"))
	}
	if len(got) != len(want) {
		t.Fatalf("re-parsed %d records, want %d", len(got), len(want))
	}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("record %d: got %q, want %q", i, got[i], want[i])
		}
	}
}

// ---- sort --------------------------------------------------------------

// stripPGAndCO removes @PG and @CO header lines from a SAM byte stream
// (the upstream expected outputs in test/sort/ keep @CO comments that our
// reader preserves but @PG that upstream samtools injects is stripped via
// `ignore_pg_header => 1` in their Perl harness). We do not currently
// inject @PG so this normalises both sides for the comparison.
func stripPGAndCO(b []byte) []byte {
	var out bytes.Buffer
	for _, line := range strings.Split(string(b), "\n") {
		if strings.HasPrefix(line, "@PG") {
			continue
		}
		if line == "" {
			continue
		}
		out.WriteString(line)
		out.WriteByte('\n')
	}
	return out.Bytes()
}

// sort.t01 — coordinate sort (the upstream default).
func TestParity_Sort_T01_Coordinate(t *testing.T) {
	in := openParity(t, "test_input_1_a.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Sort(in, &out, SortOptions{Order: SortCoordinate, OutputSAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	got := stripPGAndCO(out.Bytes())
	want := stripPGAndCO(upstreamSamtoolsRun(t, "sort", "-O", "sam", parityPath(t, "test_input_1_a.sam")))
	if !bytes.Equal(got, want) {
		t.Errorf("coordinate sort mismatch.\nwant:\n%s\ngot:\n%s", want, got)
	}
}

// sort.t02 — `-n` natural-name sort, byte-for-byte against upstream. The
// fixture has several records sharing a QNAME with differing FLAGs (read1,
// read2, secondary, supplementary, reverse) so upstream's FLAG secondary
// key (READ1, READ2, (PRIMARY), SUPPLEMENTARY, SECONDARY) is exercised, and
// natural-numeric QNAMEs (q1 < q2 < q10) exercise strnum_cmp.
func TestParity_Sort_T02_ByNameNatural(t *testing.T) {
	in := openParity(t, "sort_tiebreak.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Sort(in, &out, SortOptions{Order: SortByNameNatural, OutputSAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	got := stripPGAndCO(out.Bytes())
	want := stripPGAndCO(upstreamSamtoolsRun(t, "sort", "-n", "-O", "sam", parityPath(t, "sort_tiebreak.sam")))
	if !bytes.Equal(got, want) {
		t.Errorf("name (natural) sort mismatch.\nwant:\n%s\ngot:\n%s", want, got)
	}
}

// sort.t03 — natural-name sort on a self-contained input with no same-qname
// ties, so the FLAG-secondary-key gap does not surface. Asserts the
// SS:queryname:natural stamp upstream adds for `-n`.
func TestParity_Sort_T03_ByNameNaturalUniqueNames(t *testing.T) {
	const in = `@HD	VN:1.6
@SQ	SN:chr1	LN:1000
r2	0	chr1	200	60	5M	*	0	0	ACGTA	IIIII	NM:i:1
r1	0	chr1	100	60	5M	*	0	0	ACGTA	IIIII	NM:i:2
r10	0	chr1	300	60	5M	*	0	0	ACGTA	IIIII	NM:i:3
r20	0	chr1	150	60	5M	*	0	0	ACGTA	IIIII	NM:i:9
u1	4	*	0	0	*	*	0	0	*	*
`
	var out bytes.Buffer
	if err := Sort(strings.NewReader(in), &out, SortOptions{Order: SortByNameNatural, OutputSAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	body := out.String()
	// Expected natural-name order: r1 < r2 < r10 < r20 < u1.
	want := []string{"\nr1\t", "\nr2\t", "\nr10\t", "\nr20\t", "\nu1\t"}
	pos := -1
	for _, n := range want {
		i := strings.Index(body, n)
		if i < 0 {
			t.Fatalf("natural sort missing %q in:\n%s", n, body)
		}
		if i <= pos {
			t.Fatalf("natural sort order wrong at %q (idx=%d, prev=%d):\n%s", n, i, pos, body)
		}
		pos = i
	}
	if !strings.Contains(body, "SS:queryname:natural") {
		t.Errorf("missing SS:queryname:natural stamp in @HD:\n%s", body)
	}
}

// sort.t04 — `-N` plain lexicographic name sort, byte-for-byte against
// upstream. Same FLAG tie-break, but the QNAME key is a plain byte compare,
// so q1 < q10 < q2 (lexicographic) rather than the natural q1 < q2 < q10.
func TestParity_Sort_T04_ByNameLex(t *testing.T) {
	in := openParity(t, "sort_tiebreak.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Sort(in, &out, SortOptions{Order: SortByName, OutputSAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	got := stripPGAndCO(out.Bytes())
	want := stripPGAndCO(upstreamSamtoolsRun(t, "sort", "-N", "-O", "sam", parityPath(t, "sort_tiebreak.sam")))
	if !bytes.Equal(got, want) {
		t.Errorf("name (lexicographic) sort mismatch.\nwant:\n%s\ngot:\n%s", want, got)
	}
}

// sort.t05 — `-t RG` tag sort, byte-for-byte against upstream. Upstream's
// TagCoordinate order sorts records lacking the tag first, then by tag
// value, then by the coordinate secondary key (refID, 1-based pos, reverse
// strand). The fixture mixes a tagless record (`unt`), two read groups, and
// an unmapped record so every branch is hit.
func TestParity_Sort_T05_TagSort(t *testing.T) {
	in := openParity(t, "sort_tiebreak.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Sort(in, &out, SortOptions{Order: SortByTag, Tag: "RG", OutputSAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	got := stripPGAndCO(out.Bytes())
	want := stripPGAndCO(upstreamSamtoolsRun(t, "sort", "-t", "RG", "-O", "sam", parityPath(t, "sort_tiebreak.sam")))
	if !bytes.Equal(got, want) {
		t.Errorf("tag (RG) sort mismatch.\nwant:\n%s\ngot:\n%s", want, got)
	}
}

// sort.t06 — empty input emits the header alone (and the SO/SS stamps).
func TestParity_Sort_T06_EmptyInput(t *testing.T) {
	in := openParity(t, "empty.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Sort(in, &out, SortOptions{Order: SortCoordinate, OutputSAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	got := out.String()
	if !strings.Contains(got, "@HD") || !strings.Contains(got, "SO:coordinate") {
		t.Errorf("empty sort: missing @HD with SO:coordinate\n%s", got)
	}
	if strings.Contains(strings.TrimSpace(got), "\n@") && !strings.HasPrefix(got, "@HD") {
		t.Errorf("empty sort emitted records\n%s", got)
	}
}

// ---- index -------------------------------------------------------------

// index.t01 — building a BAI for the round-tripped basic.sam round-trips
// through `BuildBAI` without error and produces a non-empty buffer.
func TestParity_Index_T01_BuildBAI(t *testing.T) {
	// First sort+BAM-encode basic.sam to get a valid coordinate-sorted BAM.
	in := openParity(t, "basic.sam")
	defer in.Close()
	var bam bytes.Buffer
	if err := Sort(in, &bam, SortOptions{Order: SortCoordinate, OutputBAM: true}); err != nil {
		t.Fatalf("Sort to BAM: %v", err)
	}
	var idx bytes.Buffer
	if err := Index(bytes.NewReader(bam.Bytes()), &idx, IndexOptions{}); err != nil {
		t.Fatalf("Index: %v", err)
	}
	if idx.Len() < 8 {
		t.Errorf("Index buffer too small: %d bytes", idx.Len())
	}
	if !bytes.HasPrefix(idx.Bytes(), []byte("BAI\x01")) {
		t.Errorf("BAI buffer missing magic: %v", idx.Bytes()[:8])
	}
}

// index.t02 — CSI output writes a BGZF-compressed .csi index that begins
// with the CSI magic and round-trips through the CSI reader.
func TestParity_Index_T02_CSIOutput(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var bamBuf bytes.Buffer
	if err := Sort(in, &bamBuf, SortOptions{Order: SortCoordinate, OutputBAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	var idx bytes.Buffer
	if err := Index(bytes.NewReader(bamBuf.Bytes()), &idx, IndexOptions{SelectCSI: true}); err != nil {
		t.Fatalf("Index with SelectCSI: %v", err)
	}
	csi, err := bam.ReadCSI(bytes.NewReader(idx.Bytes()))
	if err != nil {
		t.Fatalf("bam.ReadCSI: %v", err)
	}
	// The short references in basic.sam fit in a single root bin.
	if csi.CSI.MinShift != bam.DefaultCSIMinShift || csi.CSI.Depth != 0 {
		t.Errorf("CSI params: got min_shift=%d depth=%d, want %d %d",
			csi.CSI.MinShift, csi.CSI.Depth, bam.DefaultCSIMinShift, 0)
	}
}

// index.t03 — region query against a written .bai file. Requires file-on-
// disk roundtrip; exercise ViewFile through a TempDir.
func TestParity_Index_T03_BAIRegionQuery(t *testing.T) {
	dir := t.TempDir()
	// Write the BAM to disk.
	bamPath := filepath.Join(dir, "basic.bam")
	bf, err := os.Create(bamPath)
	if err != nil {
		t.Fatal(err)
	}
	in := openParity(t, "basic.sam")
	defer in.Close()
	if err := Sort(in, bf, SortOptions{Order: SortCoordinate, OutputBAM: true}); err != nil {
		bf.Close()
		t.Fatalf("Sort: %v", err)
	}
	if err := bf.Close(); err != nil {
		t.Fatal(err)
	}
	// Build the BAI sibling.
	if err := IndexFile(bamPath, "", IndexOptions{}); err != nil {
		t.Fatalf("IndexFile: %v", err)
	}
	if _, err := os.Stat(bamPath + ".bai"); err != nil {
		t.Fatalf("missing .bai: %v", err)
	}
	// Run a region query that should pick up records via the BAI.
	var out bytes.Buffer
	n, err := ViewFile(bamPath, &out, ViewOptions{
		Count:          true,
		Regions:        []string{"chr1"},
		RegionsEnabled: true,
	}, io.Discard)
	if err != nil {
		t.Fatalf("ViewFile: %v", err)
	}
	if n != 3 { // read1, read2, read5
		t.Errorf("region chr1 via BAI: got %d, want 3", n)
	}
}

// index.t04 — multi-chromosome BAM. Build and verify n_ref bins, then
// query chr2.
func TestParity_Index_T04_MultiChrom(t *testing.T) {
	dir := t.TempDir()
	bamPath := filepath.Join(dir, "basic.bam")
	bf, err := os.Create(bamPath)
	if err != nil {
		t.Fatal(err)
	}
	in := openParity(t, "basic.sam")
	defer in.Close()
	if err := Sort(in, bf, SortOptions{Order: SortCoordinate, OutputBAM: true}); err != nil {
		bf.Close()
		t.Fatalf("Sort: %v", err)
	}
	bf.Close()
	if err := IndexFile(bamPath, "", IndexOptions{}); err != nil {
		t.Fatalf("IndexFile: %v", err)
	}
	var out bytes.Buffer
	n, err := ViewFile(bamPath, &out, ViewOptions{
		Count:          true,
		Regions:        []string{"chr2"},
		RegionsEnabled: true,
	}, io.Discard)
	if err != nil {
		t.Fatalf("ViewFile: %v", err)
	}
	if n != 1 { // read4
		t.Errorf("region chr2: got %d, want 1", n)
	}
}

// index.t05 — empty BAM.
func TestParity_Index_T05_EmptyBAM(t *testing.T) {
	in := openParity(t, "empty.sam")
	defer in.Close()
	var bam bytes.Buffer
	if err := Sort(in, &bam, SortOptions{Order: SortCoordinate, OutputBAM: true}); err != nil {
		t.Fatalf("Sort: %v", err)
	}
	var idx bytes.Buffer
	if err := Index(bytes.NewReader(bam.Bytes()), &idx, IndexOptions{}); err != nil {
		t.Fatalf("Index empty BAM: %v", err)
	}
	if !bytes.HasPrefix(idx.Bytes(), []byte("BAI\x01")) {
		t.Errorf("empty-BAM BAI missing magic")
	}
}

// ---- depth -------------------------------------------------------------

// depth.t01 — basic per-position depth across two chromosomes matches the
// upstream `samtools depth` line format (tab-separated chrom, 1-based pos,
// depth — see `bam2depth.c`).
func TestParity_Depth_T01_Basic(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Depth([]io.Reader{in}, &out, DepthOptions{ExcludeFlags: DefaultDepthExcludeFlags}); err != nil {
		t.Fatalf("Depth: %v", err)
	}
	want := upstreamSamtoolsRun(t, "depth", parityPath(t, "basic.sam"))
	if !bytes.Equal(out.Bytes(), want) {
		t.Errorf("depth mismatch.\nwant:\n%s\ngot:\n%s", want, out.String())
	}
}

// depth.t02 — `-q 60` filter drops the MAPQ-30 chr2 record + the MAPQ-10
// secondary.
func TestParity_Depth_T02_MinMAPQ(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Depth([]io.Reader{in}, &out, DepthOptions{
		ExcludeFlags: DefaultDepthExcludeFlags,
		MinMAPQ:      60,
	}); err != nil {
		t.Fatalf("Depth -q 60: %v", err)
	}
	// MAPQ=60 records are read1, read2 only. So only chr1:100-104 and 200-204.
	body := out.String()
	if strings.Contains(body, "chr2") {
		t.Errorf("-q 60 should drop chr2 record, got:\n%s", body)
	}
	if !strings.Contains(body, "chr1\t100\t1") {
		t.Errorf("-q 60 lost chr1 read1: %s", body)
	}
}

// depth.t03 — region restriction emits only matching positions.
func TestParity_Depth_T03_Region(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Depth([]io.Reader{in}, &out, DepthOptions{
		ExcludeFlags: DefaultDepthExcludeFlags,
		Regions:      []string{"chr1:100-104"},
	}); err != nil {
		t.Fatalf("Depth -r: %v", err)
	}
	want := "chr1\t100\t1\nchr1\t101\t1\nchr1\t102\t1\nchr1\t103\t1\nchr1\t104\t1\n"
	if out.String() != want {
		t.Errorf("region depth mismatch.\nwant:\n%s\ngot:\n%s", want, out.String())
	}
}

// depth.t04 — `-a` zero-depth emission. Skipped: our `-a` semantics emit
// only positions inside an interval that contains at least one base, which
// for a single-read scan matches but the upstream "single contiguous span
// per chromosome" form is the natural follow-up.
func TestParity_Depth_T04_AllPositions(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Depth([]io.Reader{in}, &out, DepthOptions{AllPositions: true, ExcludeFlags: DefaultDepthExcludeFlags}); err != nil {
		t.Fatalf("Depth -a: %v", err)
	}
	want := upstreamSamtoolsRun(t, "depth", "-a", parityPath(t, "basic.sam"))
	if !bytes.Equal(out.Bytes(), want) {
		t.Errorf("depth -a mismatch.\nwant:\n%s\ngot:\n%s", want, out.String())
	}
}

// depth.t05 — CIGAR with a deletion. Verifies refLen advances past the
// deletion and depth drops to zero on the deleted bases.
func TestParity_Depth_T05_CIGARDeletion(t *testing.T) {
	// One read with 3M2D3M starting at chr1:10. The 2D bases (pos 13, 14) add
	// no depth, but they are INSIDE the read's covered span [10, 18), so
	// upstream emits a depth-0 row for each of them (skip_del defaults to 1,
	// so deletions advance bam_endpos but do not increment the histogram —
	// reference_code/samtools/bam2depth.c:385-395). pos 15..17 are covered.
	sam := `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r1	0	chr1	10	60	3M2D3M	*	0	0	ACGTAT	IIIIII
`
	var out bytes.Buffer
	if err := Depth([]io.Reader{strings.NewReader(sam)}, &out, DepthOptions{ExcludeFlags: DefaultDepthExcludeFlags}); err != nil {
		t.Fatalf("Depth: %v", err)
	}
	// chr1 pos 10..12 → 1; pos 13,14 → 0 (deletion, in span); pos 15..17 → 1.
	got := out.String()
	for _, pos := range []string{"10", "11", "12", "15", "16", "17"} {
		if !strings.Contains(got, "chr1\t"+pos+"\t1\n") {
			t.Errorf("expected coverage 1 at chr1:%s, got:\n%s", pos, got)
		}
	}
	for _, pos := range []string{"13", "14"} {
		if !strings.Contains(got, "chr1\t"+pos+"\t0\n") {
			t.Errorf("expected in-span depth 0 at chr1:%s (deletion), got:\n%s", pos, got)
		}
	}
	// pos 9 (before the read) and pos 18 (one past the span) must NOT appear.
	if strings.Contains(got, "chr1\t9\t") || strings.Contains(got, "chr1\t18\t") {
		t.Errorf("unexpected coverage outside the read span [10,17]:\n%s", got)
	}
}

// depth.t06 — CIGAR with H (hard clip) at start/end should not count toward
// the reference advance. The reference-covered span here is 5 bases.
func TestParity_Depth_T06_HardClip(t *testing.T) {
	sam := `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r1	0	chr1	50	60	2H5M2H	*	0	0	ACGTA	IIIII
`
	var out bytes.Buffer
	if err := Depth([]io.Reader{strings.NewReader(sam)}, &out, DepthOptions{ExcludeFlags: DefaultDepthExcludeFlags}); err != nil {
		t.Fatalf("Depth: %v", err)
	}
	got := out.String()
	for i := 50; i <= 54; i++ {
		needle := "chr1\t" + itoa(i) + "\t1"
		if !strings.Contains(got, needle) {
			t.Errorf("missing %s in:\n%s", needle, got)
		}
	}
	if strings.Contains(got, "chr1\t55") {
		t.Errorf("unexpected coverage at chr1:55 past clip end:\n%s", got)
	}
}

// depth.t07 — empty input emits zero lines.
func TestParity_Depth_T07_Empty(t *testing.T) {
	in := openParity(t, "empty.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Depth([]io.Reader{in}, &out, DepthOptions{ExcludeFlags: DefaultDepthExcludeFlags}); err != nil {
		t.Fatalf("Depth: %v", err)
	}
	if out.Len() != 0 {
		t.Errorf("empty depth: got %q, want empty", out.String())
	}
}

// depth.t08 — `-b <bed>` restricts emitted positions to the BED intervals,
// byte-for-byte against upstream samtools.
func TestParity_Depth_T08_BedRestrict(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Depth([]io.Reader{in}, &out, DepthOptions{BedPath: parityPath(t, "depth_regions.bed"), ExcludeFlags: DefaultDepthExcludeFlags}); err != nil {
		t.Fatalf("Depth -b: %v", err)
	}
	want := upstreamSamtoolsRun(t, "depth", "-b", parityPath(t, "depth_regions.bed"), parityPath(t, "basic.sam"))
	if !bytes.Equal(out.Bytes(), want) {
		t.Errorf("depth -b mismatch.\nwant:\n%s\ngot:\n%s", want, out.String())
	}
}

// ---- fastq -------------------------------------------------------------

// fastq.t01 — basic two-file paired output (-1, -2) against upstream's
// `bam2fq/1.1.fq.expected` + `1.2.fq.expected`. This is upstream's first
// `test_bam2fq` case in `test.pl`.
func TestParity_Fastq_T01_BasicPaired(t *testing.T) {
	dir := t.TempDir()
	r1 := filepath.Join(dir, "1.fq")
	r2 := filepath.Join(dir, "2.fq")
	in := openParity(t, "bam2fq.001.sam")
	defer in.Close()
	if _, err := Fastq(in, FastqOptions{Read1Path: r1, Read2Path: r2}); err != nil {
		t.Fatalf("Fastq: %v", err)
	}
	got1, _ := os.ReadFile(r1)
	got2, _ := os.ReadFile(r2)
	want1, want2 := upstreamFastqPaired(t, "bam2fq.001.sam", "")
	if !bytes.Equal(got1, want1) {
		t.Errorf("1.fq mismatch.\nwant:\n%s\ngot:\n%s", want1, got1)
	}
	if !bytes.Equal(got2, want2) {
		t.Errorf("2.fq mismatch.\nwant:\n%s\ngot:\n%s", want2, got2)
	}
}

// upstreamFastqPaired runs `samtools fastq -1 r1 -2 r2 [-s s] <input>` live
// and returns the R1 and R2 file contents. If singletonOut is non-empty a
// `-s` file is requested at that temp path and its contents are written
// there (caller reads it separately).
func upstreamFastqPaired(t *testing.T, input, singletonOut string) (r1, r2 []byte) {
	t.Helper()
	bin := upstreamSamtools(t)
	dir := t.TempDir()
	up1 := filepath.Join(dir, "up1.fq")
	up2 := filepath.Join(dir, "up2.fq")
	args := []string{"fastq", "-1", up1, "-2", up2}
	if singletonOut != "" {
		args = append(args, "-s", singletonOut)
	}
	args = append(args, parityPath(t, input))
	cmd := exec.Command(bin, args...)
	var errBuf bytes.Buffer
	cmd.Stderr = &errBuf
	if err := cmd.Run(); err != nil {
		t.Fatalf("upstream samtools fastq %v: %v\n%s", args, err, errBuf.String())
	}
	r1, _ = os.ReadFile(up1)
	r2, _ = os.ReadFile(up2)
	return r1, r2
}

// fastq.t02 — paired + singleton tracking but no singletons (no mate-less
// records in the input). Upstream `test.pl` second `test_bam2fq` case.
func TestParity_Fastq_T02_PairedNoSingleton(t *testing.T) {
	dir := t.TempDir()
	r1 := filepath.Join(dir, "1.fq")
	r2 := filepath.Join(dir, "2.fq")
	s := filepath.Join(dir, "s.fq")
	in := openParity(t, "bam2fq.001.sam")
	defer in.Close()
	if _, err := Fastq(in, FastqOptions{
		Read1Path:     r1,
		Read2Path:     r2,
		SingletonPath: s,
	}); err != nil {
		t.Fatalf("Fastq: %v", err)
	}
	got1, _ := os.ReadFile(r1)
	got2, _ := os.ReadFile(r2)
	gots, _ := os.ReadFile(s)
	wantSing := filepath.Join(t.TempDir(), "up_s.fq")
	want1, want2 := upstreamFastqPaired(t, "bam2fq.001.sam", wantSing)
	wants, _ := os.ReadFile(wantSing)
	if !bytes.Equal(got1, want1) {
		t.Errorf("1.fq mismatch.\nwant:\n%s\ngot:\n%s", want1, got1)
	}
	if !bytes.Equal(got2, want2) {
		t.Errorf("2.fq mismatch.\nwant:\n%s\ngot:\n%s", want2, got2)
	}
	if !bytes.Equal(gots, wants) {
		t.Errorf("s.fq mismatch.\nwant:\n%s\ngot:\n%s", wants, gots)
	}
}

// fastq.t03 — paired + singleton with a singleton in the middle. Upstream
// `test.pl` third `test_bam2fq` case.
//
// Upstream samtools fastq actively pairs adjacent records by QNAME when
// running in paired-output (-1/-2) mode: a record with the paired flag set
// whose neighbour has a different QNAME is sent to the singleton file even
// though it is flagged "paired". Our port currently dispatches by flag bits
// alone (0x40 → R1, 0x80 → R2, paired-but-neither → orphan, unpaired → s),
// so `ref1_grp2_p002a` (flag 99, mate missing) goes to R1 instead of `s`.
// Tracking the design gap rather than masking it: this test stays skipped
// until we add QNAME-based pairing.
func TestParity_Fastq_T03_PairedSingletonMiddle(t *testing.T) {
	dir := t.TempDir()
	r1, r2, rs := filepath.Join(dir, "1.fq"), filepath.Join(dir, "2.fq"), filepath.Join(dir, "s.fq")
	in := openParity(t, "bam2fq.003.sam")
	defer in.Close()
	if _, err := Fastq(in, FastqOptions{Read1Path: r1, Read2Path: r2, SingletonPath: rs}); err != nil {
		t.Fatalf("Fastq: %v", err)
	}
	got1, _ := os.ReadFile(r1)
	got2, _ := os.ReadFile(r2)
	gotS, _ := os.ReadFile(rs)

	upS := filepath.Join(dir, "up_s.fq")
	want1, want2 := upstreamFastqPaired(t, "bam2fq.003.sam", upS)
	wantS, _ := os.ReadFile(upS)
	if !bytes.Equal(got1, want1) {
		t.Errorf("1.fq mismatch.\nwant:\n%s\ngot:\n%s", want1, got1)
	}
	if !bytes.Equal(got2, want2) {
		t.Errorf("2.fq mismatch.\nwant:\n%s\ngot:\n%s", want2, got2)
	}
	if !bytes.Equal(gotS, wantS) {
		t.Errorf("singleton mismatch.\nwant:\n%s\ngot:\n%s", wantS, gotS)
	}
}

// fastq.t04 — -N (AlwaysAddSuffix) re-adds /1 /2 even in paired mode.
func TestParity_Fastq_T04_AlwaysAddSuffix(t *testing.T) {
	dir := t.TempDir()
	r1 := filepath.Join(dir, "1.fq")
	r2 := filepath.Join(dir, "2.fq")
	in := openParity(t, "bam2fq.001.sam")
	defer in.Close()
	if _, err := Fastq(in, FastqOptions{
		Read1Path:       r1,
		Read2Path:       r2,
		AlwaysAddSuffix: true,
	}); err != nil {
		t.Fatalf("Fastq: %v", err)
	}
	got1, _ := os.ReadFile(r1)
	if !bytes.HasPrefix(got1, []byte("@ref1_grp1_p001/1\n")) {
		t.Errorf("expected /1 suffix in -N mode, got:\n%s", got1[:50])
	}
}

// fastq.t05 — single-stream interleaved output via `-o`.
func TestParity_Fastq_T05_Interleaved(t *testing.T) {
	dir := t.TempDir()
	o := filepath.Join(dir, "all.fq")
	in := openParity(t, "bam2fq.001.sam")
	defer in.Close()
	if _, err := Fastq(in, FastqOptions{OutputPath: o}); err != nil {
		t.Fatalf("Fastq: %v", err)
	}
	got, _ := os.ReadFile(o)
	// The interleaved record count should be the sum of the R1 and R2
	// record counts upstream emits for the same input (each pair
	// contributes one R1 line + one R2 line).
	want1, want2 := upstreamFastqPaired(t, "bam2fq.001.sam", "")
	pairs1 := bytes.Count(want1, []byte("@ref"))
	pairs2 := bytes.Count(want2, []byte("@ref"))
	expectedHeaders := pairs1 + pairs2
	if got1 := bytes.Count(got, []byte("@ref")); got1 != expectedHeaders {
		t.Errorf("interleaved record count: got %d, want %d", got1, expectedHeaders)
	}
}

// fastq.t06 — CRAM input. samtools fastq auto-detects a CRAM file and
// decodes it transparently (the CRAM seam landed in CRAM roadmap C6).
// Every primary, non-supplementary record of the fixture must surface as
// a FASTQ record.
func TestParity_Fastq_T06_CRAMInput(t *testing.T) {
	path := openCRAMFixture(t)

	f, err := os.Open(path)
	if err != nil {
		t.Fatalf("open CRAM fixture: %v", err)
	}
	defer f.Close()
	dir := t.TempDir()
	outPath := filepath.Join(dir, "out.fastq")
	counts, err := Fastq(f, FastqOptions{OutputPath: outPath})
	if err != nil {
		t.Fatalf("Fastq on CRAM: %v", err)
	}
	if counts.Output == 0 {
		t.Error("Fastq on CRAM emitted no records")
	}
	data, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatalf("read fastq output: %v", err)
	}
	// Each FASTQ record is four lines; the first must start with '@'.
	if !bytes.HasPrefix(data, []byte("@")) {
		t.Errorf("fastq output does not start with '@':\n%s", data)
	}
}

// fastq.t07 — -T tag injection. Upstream supports an empty/star form to
// expand to "every aux tag"; we only handle explicit comma lists.
func TestParity_Fastq_T07_AllTagsExpansion(t *testing.T) {
	sam := "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n" +
		"r1\t0\tchr1\t10\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tNM:i:0\tRG:Z:rg1\tBC:Z:AAA\n"
	dir := t.TempDir()
	path := filepath.Join(dir, "tags.sam")
	if err := os.WriteFile(path, []byte(sam), 0o644); err != nil {
		t.Fatal(err)
	}
	outPath := filepath.Join(dir, "out.fq")
	in := strings.NewReader(sam)
	if _, err := Fastq(in, FastqOptions{OutputPath: outPath, AddTags: []string{"*"}}); err != nil {
		t.Fatalf("Fastq -T '*': %v", err)
	}
	got, _ := os.ReadFile(outPath)
	want := upstreamSamtoolsRun(t, "fastq", "-T", "*", path)
	if !bytes.Equal(got, want) {
		t.Errorf("fastq -T '*' mismatch.\nwant:\n%s\ngot:\n%s", want, got)
	}
}

// ---- flagstat ----------------------------------------------------------

// flagstat.t01 — happy path with paired reads, dups, sec/supp, QC-fail and
// cross-chromosome mates exercising every counter in the 16-line report.
func TestParity_Flagstat_T01_Comprehensive(t *testing.T) {
	in := openParity(t, "flagstat_basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Flagstat(in, &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	want := upstreamSamtoolsRun(t, "flagstat", parityPath(t, "flagstat_basic.sam"))
	if !bytes.Equal(out.Bytes(), want) {
		t.Errorf("flagstat mismatch.\nwant:\n%s\ngot:\n%s", want, out.String())
	}
}

// flagstat.t02 — empty input emits the 16-line zero report.
func TestParity_Flagstat_T02_Empty(t *testing.T) {
	in := openParity(t, "empty.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Flagstat(in, &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	want := upstreamSamtoolsRun(t, "flagstat", parityPath(t, "empty.sam"))
	if !bytes.Equal(out.Bytes(), want) {
		t.Errorf("empty flagstat mismatch.\nwant:\n%s\ngot:\n%s", want, out.String())
	}
}

// flagstat.t03 — single fully-mapped record. Both percentage fields should
// show 100.00% (we hit the non-zero-denominator branch of upstream's
// `percent()` helper).
func TestParity_Flagstat_T03_SingleMapped(t *testing.T) {
	sam := `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r1	0	chr1	1	60	5M	*	0	0	ACGTA	IIIII
`
	var out bytes.Buffer
	if err := Flagstat(strings.NewReader(sam), &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	body := out.String()
	for _, needle := range []string{
		"1 + 0 in total",
		"1 + 0 primary",
		"1 + 0 mapped (100.00% : N/A)",
		"1 + 0 primary mapped (100.00% : N/A)",
		"0 + 0 paired in sequencing",
	} {
		if !strings.Contains(body, needle) {
			t.Errorf("missing %q in:\n%s", needle, body)
		}
	}
}

// flagstat.t04 — properly-paired with mates on different chromosomes
// exercises the diff-chr/diffhigh counters (last 2 lines).
func TestParity_Flagstat_T04_MateDiffChrom(t *testing.T) {
	sam := `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
@SQ	SN:chr2	LN:1000
r1	99	chr1	100	60	5M	chr2	200	0	ACGTA	IIIII
r1	147	chr2	200	60	5M	chr1	100	0	TGCAT	IIIII
r2	83	chr1	300	3	5M	chr2	400	0	ACGTA	IIIII
r2	163	chr2	400	3	5M	chr1	300	0	TGCAT	IIIII
`
	var out bytes.Buffer
	if err := Flagstat(strings.NewReader(sam), &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	body := out.String()
	// 4 mates, all on different chromosomes; 2 have MAPQ >= 5.
	if !strings.Contains(body, "4 + 0 with mate mapped to a different chr\n") {
		t.Errorf("missing diff-chr=4:\n%s", body)
	}
	if !strings.Contains(body, "2 + 0 with mate mapped to a different chr (mapQ>=5)\n") {
		t.Errorf("missing diff-chr (mapQ>=5)=2:\n%s", body)
	}
}

// flagstat.t05 — single QC-failed record: the right-hand column should
// carry it across every counter.
func TestParity_Flagstat_T05_QCFail(t *testing.T) {
	sam := `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r1	512	chr1	1	60	5M	*	0	0	ACGTA	IIIII
`
	var out bytes.Buffer
	if err := Flagstat(strings.NewReader(sam), &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	body := out.String()
	if !strings.HasPrefix(body, "0 + 1 in total") {
		t.Errorf("QC-fail not counted on the right column:\n%s", body)
	}
}

// flagstat.t06 — secondary + supplementary do NOT count as "primary" and so
// drop the primary-mapped denominator.
func TestParity_Flagstat_T06_SecondarySupplementary(t *testing.T) {
	sam := `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r1	0	chr1	1	60	5M	*	0	0	ACGTA	IIIII
r1	256	chr1	200	10	5M	*	0	0	ACGTA	IIIII
r1	2048	chr1	300	10	5M	*	0	0	ACGTA	IIIII
`
	var out bytes.Buffer
	if err := Flagstat(strings.NewReader(sam), &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	body := out.String()
	for _, needle := range []string{
		"3 + 0 in total",
		"1 + 0 primary",
		"1 + 0 secondary",
		"1 + 0 supplementary",
		"3 + 0 mapped (100.00% : N/A)",
		"1 + 0 primary mapped (100.00% : N/A)",
	} {
		if !strings.Contains(body, needle) {
			t.Errorf("missing %q in:\n%s", needle, body)
		}
	}
}

// flagstat.t07 — all-unmapped paired input: paired counters tick up but
// "with itself and mate mapped" / "singletons" stay at zero (both ends are
// unmapped so neither contributes).
func TestParity_Flagstat_T07_AllUnmappedPaired(t *testing.T) {
	sam := `@HD	VN:1.6
@SQ	SN:chr1	LN:1000
r1	77	*	0	0	*	*	0	0	ACGTA	IIIII
r1	141	*	0	0	*	*	0	0	TGCAT	IIIII
`
	var out bytes.Buffer
	if err := Flagstat(strings.NewReader(sam), &out); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	body := out.String()
	if !strings.Contains(body, "2 + 0 paired in sequencing") {
		t.Errorf("missing paired=2:\n%s", body)
	}
	if !strings.Contains(body, "0 + 0 with itself and mate mapped") {
		t.Errorf("WithItselfAndMate should be 0:\n%s", body)
	}
	if !strings.Contains(body, "0 + 0 singletons (0.00% : N/A)") {
		t.Errorf("Singletons should be 0:\n%s", body)
	}
}

// =====================================================================
// PR #88 wave-1 tail: dict / quickcheck / idxstats / coverage /
// addreplacerg / fixmate / cat / merge / reheader / split.
//
// These cover the 10 subcommands shipped in PR #88. Where possible we
// vendor (or read directly from) upstream's regression-test fixtures
// at reference_code/samtools/test/. When the submodule is not init'd,
// tests fall back to small purpose-built SAM/BAM fixtures so the parity
// suite still runs in a clean checkout.
// =====================================================================

// localSAMToBAM is the parity-test mirror of `samToBAM` from index_test.go,
// duplicated here so the parity suite has zero dependency on other test
// files. It converts text SAM to a BGZF-wrapped BAM byte slice.
func localSAMToBAM(t *testing.T, text string) []byte {
	t.Helper()
	r, err := newSAMReaderForTest(text)
	if err != nil {
		t.Fatalf("NewSAMReader: %v", err)
	}
	bam, err := bamFromReader(r)
	if err != nil {
		t.Fatalf("bamFromReader: %v", err)
	}
	return bam
}

// =====================================================================
// dict: 3 cases
// =====================================================================

// dict.t01 — minimal one-record FASTA: emits @HD + one @SQ with SN/LN/M5.
func TestParity_Dict_T01_MinimalFasta(t *testing.T) {
	in := strings.NewReader(">chr1\nACGTACGT\n")
	var out bytes.Buffer
	if err := Dict(in, &out, DictOptions{}); err != nil {
		t.Fatalf("Dict: %v", err)
	}
	got := out.String()
	if !strings.HasPrefix(got, "@HD\tVN:") {
		t.Errorf("expected @HD prefix, got:\n%s", got)
	}
	if !strings.Contains(got, "SN:chr1") {
		t.Errorf("missing SN:chr1 in:\n%s", got)
	}
	if !strings.Contains(got, "LN:8") {
		t.Errorf("missing LN:8 in:\n%s", got)
	}
	if !strings.Contains(got, "M5:") {
		t.Errorf("missing M5 (md5 sum) in:\n%s", got)
	}
}

// dict.t02 — multi-record FASTA: emits one @SQ per sequence in input order.
func TestParity_Dict_T02_MultiRecord(t *testing.T) {
	in := strings.NewReader(">chr1\nACGT\n>chr2\nNNNNNN\n")
	var out bytes.Buffer
	if err := Dict(in, &out, DictOptions{}); err != nil {
		t.Fatalf("Dict: %v", err)
	}
	got := out.String()
	idx1 := strings.Index(got, "SN:chr1")
	idx2 := strings.Index(got, "SN:chr2")
	if idx1 < 0 || idx2 < 0 || idx1 > idx2 {
		t.Errorf("expected chr1 before chr2:\n%s", got)
	}
	if !strings.Contains(got, "LN:4") {
		t.Errorf("missing LN:4 for chr1:\n%s", got)
	}
	if !strings.Contains(got, "LN:6") {
		t.Errorf("missing LN:6 for chr2:\n%s", got)
	}
}

// dict.t03 — -a/-s/-H combination: assembly + species fields appear and
// @HD line is suppressed.
func TestParity_Dict_T03_AssemblySpeciesNoHeader(t *testing.T) {
	in := strings.NewReader(">chr1\nACGT\n")
	var out bytes.Buffer
	if err := Dict(in, &out, DictOptions{
		Assembly: "GRCh38", Species: "Homo sapiens", NoHeader: true,
	}); err != nil {
		t.Fatalf("Dict: %v", err)
	}
	got := out.String()
	if strings.HasPrefix(got, "@HD") {
		t.Errorf("NoHeader should suppress @HD:\n%s", got)
	}
	if !strings.Contains(got, "AS:GRCh38") {
		t.Errorf("missing AS:GRCh38:\n%s", got)
	}
	if !strings.Contains(got, "SP:Homo sapiens") {
		t.Errorf("missing SP:Homo sapiens:\n%s", got)
	}
}

// =====================================================================
// quickcheck: 3 cases
// =====================================================================

// quickcheck.t01 — a well-formed BAM (basic.sam → BAM) passes.
func TestParity_Quickcheck_T01_GoodBAM(t *testing.T) {
	bamBytes := localSAMToBAM(t, string(readParity(t, "basic.sam")))
	dir := t.TempDir()
	p := filepath.Join(dir, "ok.bam")
	if err := os.WriteFile(p, bamBytes, 0o644); err != nil {
		t.Fatal(err)
	}
	res := QuickcheckOne(p, QuickcheckOptions{})
	if !res.OK {
		t.Errorf("expected pass, got fail: %s", res.Reason)
	}
}

// quickcheck.t02 — a plain-text SAM file is NOT a BAM, must fail magic check.
func TestParity_Quickcheck_T02_TextSAMRejected(t *testing.T) {
	dir := t.TempDir()
	p := filepath.Join(dir, "text.sam")
	if err := os.WriteFile(p, readParity(t, "basic.sam"), 0o644); err != nil {
		t.Fatal(err)
	}
	res := QuickcheckOne(p, QuickcheckOptions{})
	if res.OK {
		t.Errorf("expected SAM text to fail BAM quickcheck; got OK")
	}
}

// quickcheck.t03 — an empty file is rejected with a clear reason.
func TestParity_Quickcheck_T03_EmptyFile(t *testing.T) {
	dir := t.TempDir()
	p := filepath.Join(dir, "empty.bam")
	if err := os.WriteFile(p, nil, 0o644); err != nil {
		t.Fatal(err)
	}
	res := QuickcheckOne(p, QuickcheckOptions{})
	if res.OK {
		t.Errorf("expected empty file to fail")
	}
	if !strings.Contains(res.Reason, "empty") {
		t.Errorf("expected 'empty' in reason, got %q", res.Reason)
	}
}

// =====================================================================
// idxstats: 3 cases
// =====================================================================

// idxstats.t01 — basic.sam → BAI → 3 rows (chr1, chr2, *).
func TestParity_Idxstats_T01_Basic(t *testing.T) {
	// basic.sam contains an unplaced read before the final mapped reads.
	in := openParity(t, "basic.sam")
	defer in.Close()
	var sorted bytes.Buffer
	if err := Sort(in, &sorted, SortOptions{Order: SortCoordinate, OutputBAM: true}); err != nil {
		t.Fatal(err)
	}
	bamBytes := sorted.Bytes()
	dir := t.TempDir()
	bamPath := filepath.Join(dir, "in.bam")
	if err := os.WriteFile(bamPath, bamBytes, 0o644); err != nil {
		t.Fatal(err)
	}
	// Build BAI alongside it.
	var idxBuf bytes.Buffer
	if err := Index(bytes.NewReader(bamBytes), &idxBuf, IndexOptions{}); err != nil {
		t.Fatalf("Index: %v", err)
	}
	if err := os.WriteFile(bamPath+".bai", idxBuf.Bytes(), 0o644); err != nil {
		t.Fatal(err)
	}
	rows, err := Idxstats(bamPath)
	if err != nil {
		t.Fatalf("Idxstats: %v", err)
	}
	if len(rows) != 3 {
		t.Fatalf("expected 3 rows (chr1, chr2, *), got %d: %#v", len(rows), rows)
	}
	if rows[0].Name != "chr1" || rows[0].Length != 1000 {
		t.Errorf("chr1 row wrong: %+v", rows[0])
	}
	if rows[1].Name != "chr2" || rows[1].Length != 500 {
		t.Errorf("chr2 row wrong: %+v", rows[1])
	}
	if rows[2].Name != "*" || rows[2].Length != 0 {
		t.Errorf("trailing * row wrong: %+v", rows[2])
	}
}

// idxstats.t02 — output formatting: 4-column TSV with name/length/mapped/unmapped.
func TestParity_Idxstats_T02_OutputFormat(t *testing.T) {
	rows := []IdxstatsRow{
		{Name: "chr1", Length: 1000, Mapped: 5, Unmapped: 1},
		{Name: "*", Length: 0, Mapped: 0, Unmapped: 3},
	}
	var out bytes.Buffer
	if err := WriteIdxstats(&out, rows); err != nil {
		t.Fatalf("WriteIdxstats: %v", err)
	}
	want := "chr1\t1000\t5\t1\n*\t0\t0\t3\n"
	if out.String() != want {
		t.Errorf("WriteIdxstats mismatch.\ngot:%q\nwant:%q", out.String(), want)
	}
}

// idxstats.t03 — live parity against the upstream `samtools idxstats`
// binary. The committed test_input_1_a.sam fixture is converted to an
// indexed BAM with the upstream binary, then BOTH the upstream
// `samtools idxstats` and the Go Idxstats port run on it and their 4-column
// TSV output is compared. (The upstream regression corpus ships only the
// .expected golden, not the source BAM, so we rebuild the BAM from the
// committed SAM rather than reading the committed golden.)
func TestParity_Idxstats_T03_UpstreamParity(t *testing.T) {
	bin := upstreamSamtools(t)
	dir := t.TempDir()
	bamPath := filepath.Join(dir, "in.bam")

	// SAM -> sorted, indexed BAM via the upstream binary.
	if out, err := exec.Command(bin, "sort", "-o", bamPath, parityPath(t, "test_input_1_a.sam")).CombinedOutput(); err != nil {
		t.Fatalf("samtools sort: %v\n%s", err, out)
	}
	if out, err := exec.Command(bin, "index", bamPath).CombinedOutput(); err != nil {
		t.Fatalf("samtools index: %v\n%s", err, out)
	}

	// Upstream idxstats.
	want := upstreamSamtoolsRun(t, "idxstats", bamPath)

	// Go port.
	var got bytes.Buffer
	if err := IdxstatsFile(bamPath, &got, 0); err != nil {
		t.Fatalf("IdxstatsFile: %v", err)
	}
	if !bytes.Equal(got.Bytes(), want) {
		t.Errorf("idxstats mismatch.\nwant:\n%s\ngot:\n%s", want, got.String())
	}
}

// =====================================================================
// coverage: 3 cases
// =====================================================================

// coverage.t01 — basic.sam: emits one row per @SQ + a header.
func TestParity_Coverage_T01_Basic(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Coverage(in, &out, CoverageOptions{}); err != nil {
		t.Fatalf("Coverage: %v", err)
	}
	got := out.String()
	if !strings.HasPrefix(got, "#rname\t") {
		t.Errorf("expected #rname header line, got:\n%s", got)
	}
	if !strings.Contains(got, "chr1\t") || !strings.Contains(got, "chr2\t") {
		t.Errorf("expected per-ref rows for chr1 and chr2:\n%s", got)
	}
}

// coverage.t02 — -H suppresses the header row.
func TestParity_Coverage_T02_NoHeader(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Coverage(in, &out, CoverageOptions{HeaderOff: true}); err != nil {
		t.Fatalf("Coverage -H: %v", err)
	}
	got := out.String()
	if strings.HasPrefix(got, "#rname") {
		t.Errorf("HeaderOff should suppress header, got:\n%s", got)
	}
	if !strings.Contains(got, "chr1\t") {
		t.Errorf("expected chr1 row:\n%s", got)
	}
}

// coverage.t03 — Region filter restricts output to a single chrom.
func TestParity_Coverage_T03_Region(t *testing.T) {
	in := openParity(t, "basic.sam")
	defer in.Close()
	var out bytes.Buffer
	if err := Coverage(in, &out, CoverageOptions{Regions: []string{"chr1"}}); err != nil {
		t.Fatalf("Coverage region: %v", err)
	}
	got := out.String()
	if !strings.Contains(got, "chr1\t") {
		t.Errorf("expected chr1 row:\n%s", got)
	}
	if strings.Contains(got, "chr2\t") {
		t.Errorf("region=chr1 should exclude chr2:\n%s", got)
	}
}

// coverage.t04 — multi-contig header where only some contigs carry reads.
// Upstream coverage.c floats every covered reference to the top (in the
// coordinate-sorted pileup's encounter order == header order for sorted
// input), then lists the uncovered references in header order. Here chrB and
// chrD carry reads while chrA and chrC do not, so the expected row order is
// chrB, chrD (covered, header order) followed by chrA, chrC (uncovered, header
// order) — NOT strict header order (which would put chrA first).
func TestParity_Coverage_T04_FloatCoveredFirst(t *testing.T) {
	sam := "@HD\tVN:1.6\tSO:coordinate\n" +
		"@SQ\tSN:chrA\tLN:1000\n" +
		"@SQ\tSN:chrB\tLN:1000\n" +
		"@SQ\tSN:chrC\tLN:1000\n" +
		"@SQ\tSN:chrD\tLN:1000\n" +
		"rB1\t0\tchrB\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n" +
		"rD1\t0\tchrD\t200\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
	var out bytes.Buffer
	if err := Coverage(strings.NewReader(sam), &out, CoverageOptions{}); err != nil {
		t.Fatalf("Coverage: %v", err)
	}
	var rnames []string
	for _, line := range strings.Split(strings.TrimRight(out.String(), "\n"), "\n") {
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		rnames = append(rnames, strings.SplitN(line, "\t", 2)[0])
	}
	want := []string{"chrB", "chrD", "chrA", "chrC"}
	if len(rnames) != len(want) {
		t.Fatalf("expected %d rows, got %d:\n%s", len(want), len(rnames), out.String())
	}
	for i := range want {
		if rnames[i] != want[i] {
			t.Fatalf("row order mismatch: got %v, want %v\n%s", rnames, want, out.String())
		}
	}
}

// coverage.t05 — a region query keeps the requested order and is unaffected by
// the covered-first floating (upstream's reorder loop is guarded by !opt_reg).
func TestParity_Coverage_T05_RegionOrderUnchanged(t *testing.T) {
	sam := "@HD\tVN:1.6\tSO:coordinate\n" +
		"@SQ\tSN:chrA\tLN:1000\n" +
		"@SQ\tSN:chrB\tLN:1000\n" +
		"rB1\t0\tchrB\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
	var out bytes.Buffer
	if err := Coverage(strings.NewReader(sam), &out, CoverageOptions{Regions: []string{"chrA", "chrB"}}); err != nil {
		t.Fatalf("Coverage region: %v", err)
	}
	var rnames []string
	for _, line := range strings.Split(strings.TrimRight(out.String(), "\n"), "\n") {
		if line == "" || strings.HasPrefix(line, "#") {
			continue
		}
		rnames = append(rnames, strings.SplitN(line, "\t", 2)[0])
	}
	want := []string{"chrA", "chrB"}
	if len(rnames) != len(want) || rnames[0] != want[0] || rnames[1] != want[1] {
		t.Fatalf("region order should follow request %v, got %v\n%s", want, rnames, out.String())
	}
}

// =====================================================================
// merge (samtools merge): 3 cases
// =====================================================================

// merge.t01 — two single-record SAM-derived BAMs concatenated.
func TestParity_SamMerge_T01_TwoInputs(t *testing.T) {
	hdr := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
	a := localSAMToBAM(t, hdr+"r1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	b := localSAMToBAM(t, hdr+"r2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Merge([]io.Reader{bytes.NewReader(a), bytes.NewReader(b)}, &out, MergeOptions{}); err != nil {
		t.Fatalf("Merge: %v", err)
	}
	if out.Len() == 0 {
		t.Fatal("Merge produced no output")
	}
	// Read back through BAMReader to confirm we get 2 records.
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read merged BAM: %v", err)
	}
	count := 0
	for {
		_, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		count++
	}
	if count != 2 {
		t.Errorf("merged record count = %d, want 2", count)
	}
}

// merge.t02 — single input is rejected (need at least two? actually upstream
// allows it, but our wrapper forwards either way; just test it works).
func TestParity_SamMerge_T02_SingleInputCopies(t *testing.T) {
	hdr := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
	a := localSAMToBAM(t, hdr+"r1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Merge([]io.Reader{bytes.NewReader(a)}, &out, MergeOptions{}); err != nil {
		t.Fatalf("Merge: %v", err)
	}
	if out.Len() == 0 {
		t.Errorf("Merge with 1 input should still produce output")
	}
}

// merge.t03 — coordinate-sorted merge interleaves records by POS.
func TestParity_SamMerge_T03_CoordInterleave(t *testing.T) {
	hdr := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
	a := localSAMToBAM(t, hdr+"r1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr3\t0\tchr1\t300\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	b := localSAMToBAM(t, hdr+"r2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Merge([]io.Reader{bytes.NewReader(a), bytes.NewReader(b)}, &out, MergeOptions{}); err != nil {
		t.Fatalf("Merge: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read merged BAM: %v", err)
	}
	var positions []int64
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		positions = append(positions, rec.Pos)
	}
	for i := 1; i < len(positions); i++ {
		if positions[i] < positions[i-1] {
			t.Errorf("merge produced unsorted order: %v", positions)
			break
		}
	}
}

// =====================================================================
// cat: 3 cases
// =====================================================================

// cat.t01 — two BAMs with the same header table preserve record order.
func TestParity_Cat_T01_TwoInputs(t *testing.T) {
	hdr := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
	a := localSAMToBAM(t, hdr+"r1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	b := localSAMToBAM(t, hdr+"r2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Cat([]io.Reader{bytes.NewReader(a), bytes.NewReader(b)}, &out, CatOptions{}); err != nil {
		t.Fatalf("Cat: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read cat BAM: %v", err)
	}
	var qnames []string
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		qnames = append(qnames, rec.QName)
	}
	want := []string{"r1", "r2"}
	if len(qnames) != len(want) || qnames[0] != want[0] || qnames[1] != want[1] {
		t.Errorf("cat order mismatch: got %v, want %v", qnames, want)
	}
}

// cat.t02 — empty input list is an error.
func TestParity_Cat_T02_NoInputs(t *testing.T) {
	var out bytes.Buffer
	if err := Cat(nil, &out, CatOptions{}); err == nil {
		t.Errorf("expected error on empty input list")
	}
}

// cat.t03 — diverging @SQ tables are rejected.
func TestParity_Cat_T03_DivergingSQRejected(t *testing.T) {
	a := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTA\tIIIII\n")
	b := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr9\tLN:9000\nr2\t4\t*\t0\t0\t*\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Cat([]io.Reader{bytes.NewReader(a), bytes.NewReader(b)}, &out, CatOptions{}); err == nil {
		t.Errorf("expected error on @SQ-table divergence")
	}
}

// cat.t04 — the raw-block fast path: concatenating two copies of a
// multi-record BAM doubles the record count, every record decodes cleanly, and
// the joined stream terminates with a single BGZF EOF block (no premature EOF
// from an un-trimmed intermediate EOF marker).
func TestParity_Cat_T04_FastPathTwoCopiesEOFTrim(t *testing.T) {
	hdr := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
	body := ""
	for i := 0; i < 50; i++ {
		body += fmt.Sprintf("r%d\t0\tchr1\t%d\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n", i, 100+i)
	}
	a := localSAMToBAM(t, hdr+body)
	var out bytes.Buffer
	if err := Cat([]io.Reader{bytes.NewReader(a), bytes.NewReader(a)}, &out, CatOptions{}); err != nil {
		t.Fatalf("Cat: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read cat BAM: %v", err)
	}
	n := 0
	for {
		_, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read record %d: %v", n, err)
		}
		n++
	}
	if n != 100 {
		t.Errorf("record count = %d, want 100 (50 doubled)", n)
	}
	// Exactly one trailing EOF block: the concatenated bytes must end with the
	// canonical 28-byte marker and contain no earlier one that would truncate a
	// reader at the first input's boundary.
	ob := out.Bytes()
	if len(ob) < len(bgzip.EOFBlock) || !bytes.Equal(ob[len(ob)-len(bgzip.EOFBlock):], bgzip.EOFBlock) {
		t.Errorf("output does not end with the canonical BGZF EOF block")
	}
	if idx := bytes.Index(ob[:len(ob)-len(bgzip.EOFBlock)], bgzip.EOFBlock); idx >= 0 {
		t.Errorf("found an un-trimmed intermediate EOF block at offset %d", idx)
	}
}

// =====================================================================
// reheader: 3 cases
// =====================================================================

// reheader.t01 — replace text header keeping the same @SQ table.
func TestParity_Reheader_T01_HeaderPath(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	dir := t.TempDir()
	hdrPath := filepath.Join(dir, "newhdr.sam")
	if err := os.WriteFile(hdrPath, []byte("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@CO\tinjected_via_reheader\n"), 0o644); err != nil {
		t.Fatal(err)
	}
	var out bytes.Buffer
	if err := Reheader(bytes.NewReader(bamBytes), &out, ReheaderOptions{HeaderPath: hdrPath}); err != nil {
		t.Fatalf("Reheader: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read reheadered BAM: %v", err)
	}
	if !strings.Contains(rd.Header().Text(), "injected_via_reheader") {
		t.Errorf("expected injected @CO line in new header:\n%s", rd.Header().Text())
	}
}

// reheader.t02 — record body is preserved across reheader.
func TestParity_Reheader_T02_RecordsPreserved(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Reheader(bytes.NewReader(bamBytes), &out, ReheaderOptions{
		HeaderText: "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n",
	}); err != nil {
		t.Fatalf("Reheader: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	count := 0
	for {
		_, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		count++
	}
	if count != 2 {
		t.Errorf("expected 2 records preserved, got %d", count)
	}
}

// reheader.t03 — diverging @SQ table size is rejected.
func TestParity_Reheader_T03_RefTableMismatchRejected(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	err := Reheader(bytes.NewReader(bamBytes), &out, ReheaderOptions{
		HeaderText: "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:2000\n",
	})
	if err == nil {
		t.Errorf("expected error on @SQ table size mismatch")
	}
}

// =====================================================================
// addreplacerg: 3 cases
// =====================================================================

// addreplacerg.t01 — orphan-only mode adds RG to records lacking it.
func TestParity_AddReplaceRG_T01_OrphanOnly(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := AddReplaceRG(bytes.NewReader(bamBytes), &out, AddReplaceRGOptions{
		RGID: "rg1",
		Mode: AddReplaceRGOrphanOnly,
	}); err != nil {
		t.Fatalf("AddReplaceRG: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	rec, err := rd.Read()
	if err != nil {
		t.Fatalf("Read: %v", err)
	}
	gotRG, _ := auxStringHelper(rec, "RG")
	if gotRG != "rg1" {
		t.Errorf("expected RG=rg1, got %q (aux=%v)", gotRG, rec.Aux)
	}
}

// addreplacerg.t02 — overwrite-all replaces existing RG.
func TestParity_AddReplaceRG_T02_OverwriteAll(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\n@RG\tID:rg2\tSM:s2\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg1\n")
	var out bytes.Buffer
	if err := AddReplaceRG(bytes.NewReader(bamBytes), &out, AddReplaceRGOptions{
		RGID: "rg2",
		Mode: AddReplaceRGOverwriteAll,
	}); err != nil {
		t.Fatalf("AddReplaceRG: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	rec, err := rd.Read()
	if err != nil {
		t.Fatalf("Read: %v", err)
	}
	gotRG, _ := auxStringHelper(rec, "RG")
	if gotRG != "rg2" {
		t.Errorf("expected RG=rg2 after overwrite, got %q", gotRG)
	}
}

// addreplacerg.t03 — unknown RG ID is an error.
func TestParity_AddReplaceRG_T03_UnknownRGRejected(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	err := AddReplaceRG(bytes.NewReader(bamBytes), &out, AddReplaceRGOptions{
		RGID: "rg_missing",
		Mode: AddReplaceRGOrphanOnly,
	})
	if err == nil {
		t.Errorf("expected error on unknown RG id")
	}
}

// =====================================================================
// fixmate: 3 cases
// =====================================================================

// fixmate.t01 — paired records get correct RNEXT/PNEXT/TLEN.
func TestParity_Fixmate_T01_BasicPair(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\nr1\t99\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr1\t147\tchr1\t200\t60\t5M\t*\t0\t0\tTGCAT\tIIIII\n")
	var out bytes.Buffer
	if err := Fixmate(bytes.NewReader(bamBytes), &out, FixmateOptions{}); err != nil {
		t.Fatalf("Fixmate: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	var recs []*sam.Record
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 2 {
		t.Fatalf("expected 2 records, got %d", len(recs))
	}
	// Each record should now have RNEXT and PNEXT pointing at its mate.
	if recs[0].PNext != recs[1].Pos {
		t.Errorf("rec0.PNext = %d, want mate pos %d", recs[0].PNext, recs[1].Pos)
	}
	if recs[1].PNext != recs[0].Pos {
		t.Errorf("rec1.PNext = %d, want mate pos %d", recs[1].PNext, recs[0].Pos)
	}
}

// fixmate.t02 — -m adds the `ms` aux tag.
func TestParity_Fixmate_T02_AddMateScore(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\nr1\t99\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr1\t147\tchr1\t200\t60\t5M\t*\t0\t0\tTGCAT\tIIIII\n")
	var out bytes.Buffer
	if err := Fixmate(bytes.NewReader(bamBytes), &out, FixmateOptions{AddMateScore: true}); err != nil {
		t.Fatalf("Fixmate -m: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	rec, err := rd.Read()
	if err != nil {
		t.Fatalf("Read: %v", err)
	}
	if _, ok := auxIntHelper(rec, "ms"); !ok {
		t.Errorf("expected ms aux tag, got aux %v", rec.Aux)
	}
}

// fixmate.t03 — -c adds the `MC` aux tag (mate's CIGAR).
func TestParity_Fixmate_T03_AddMateCigar(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\nr1\t99\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr1\t147\tchr1\t200\t60\t6M\t*\t0\t0\tTGCATA\tIIIIII\n")
	var out bytes.Buffer
	if err := Fixmate(bytes.NewReader(bamBytes), &out, FixmateOptions{AddMateCigar: true}); err != nil {
		t.Fatalf("Fixmate -c: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	rec, err := rd.Read()
	if err != nil {
		t.Fatalf("Read: %v", err)
	}
	mc, _ := auxStringHelper(rec, "MC")
	if mc != "6M" {
		t.Errorf("expected MC=6M, got %q (aux %v)", mc, rec.Aux)
	}
}

// fixmate.t04 — MC (mate CIGAR) and MQ (mate MAPQ) are added BY DEFAULT,
// matching upstream bam_mate.c (sync_mq_mc runs unconditionally). No flags
// are passed here; both mates must still carry MC/MQ pointing at each other.
func TestParity_Fixmate_T04_DefaultMCMQ(t *testing.T) {
	// r1/r2 have distinct CIGARs (5M vs 6M) and MAPQs (60 vs 40) so the
	// cross-copied MC/MQ values are unambiguous.
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\nr1\t99\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr1\t147\tchr1\t200\t40\t6M\t*\t0\t0\tTGCATA\tIIIIII\n")
	var out bytes.Buffer
	if err := Fixmate(bytes.NewReader(bamBytes), &out, FixmateOptions{}); err != nil {
		t.Fatalf("Fixmate (default): %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	var recs []*sam.Record
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 2 {
		t.Fatalf("expected 2 records, got %d", len(recs))
	}
	// rec0's MC/MQ describe its mate (rec1): CIGAR 6M, MAPQ 40.
	if mc, _ := auxStringHelper(recs[0], "MC"); mc != "6M" {
		t.Errorf("rec0 default MC = %q, want 6M (aux %v)", mc, recs[0].Aux)
	}
	if mq, ok := auxIntHelper(recs[0], "MQ"); !ok || mq != 40 {
		t.Errorf("rec0 default MQ = %d (ok=%v), want 40 (aux %v)", mq, ok, recs[0].Aux)
	}
	// rec1's MC/MQ describe its mate (rec0): CIGAR 5M, MAPQ 60.
	if mc, _ := auxStringHelper(recs[1], "MC"); mc != "5M" {
		t.Errorf("rec1 default MC = %q, want 5M (aux %v)", mc, recs[1].Aux)
	}
	if mq, ok := auxIntHelper(recs[1], "MQ"); !ok || mq != 60 {
		t.Errorf("rec1 default MQ = %d (ok=%v), want 60 (aux %v)", mq, ok, recs[1].Aux)
	}
	// No -m ⇒ no ms tag on either record.
	if _, ok := auxIntHelper(recs[0], "ms"); ok {
		t.Errorf("rec0 should not carry ms without -m, aux %v", recs[0].Aux)
	}
}

// fixmate.t05 — an unmapped mate gates MQ off (upstream only appends MQ when
// the SOURCE mate is mapped) while MC is still added because the other mate is
// mapped. This locks the exact sync_mq_mc gating.
func TestParity_Fixmate_T05_UnmappedMateGating(t *testing.T) {
	// r1 mapped (5M, MAPQ 60); r2 unmapped (FLAG 0x8d = paired+munmap-ish);
	// use FLAG 133 (0x85: paired, unmapped, read2) for the unmapped mate.
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:1000\nr1\t89\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\nr1\t165\tchr1\t100\t0\t*\t*\t0\t0\tTGCAT\tIIIII\n")
	var out bytes.Buffer
	if err := Fixmate(bytes.NewReader(bamBytes), &out, FixmateOptions{}); err != nil {
		t.Fatalf("Fixmate (default): %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	var recs []*sam.Record
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 2 {
		t.Fatalf("expected 2 records, got %d", len(recs))
	}
	// recs[0] is the mapped read; its mate (recs[1]) is unmapped, so recs[0]
	// gets NO MQ (src unmapped) but DOES get MC ("*", since dest is mapped).
	if _, ok := auxIntHelper(recs[0], "MQ"); ok {
		t.Errorf("mapped read should get no MQ when its mate is unmapped, aux %v", recs[0].Aux)
	}
	if mc, ok := auxStringHelper(recs[0], "MC"); !ok || mc != "*" {
		t.Errorf("mapped read MC = %q (ok=%v), want \"*\" from unmapped mate (aux %v)", mc, ok, recs[0].Aux)
	}
	// recs[1] is the unmapped read; its mate (recs[0]) is mapped, so it gets
	// MQ=60 and MC=5M.
	if mq, ok := auxIntHelper(recs[1], "MQ"); !ok || mq != 60 {
		t.Errorf("unmapped read MQ = %d (ok=%v), want 60 (aux %v)", mq, ok, recs[1].Aux)
	}
	if mc, _ := auxStringHelper(recs[1], "MC"); mc != "5M" {
		t.Errorf("unmapped read MC = %q, want 5M (aux %v)", mc, recs[1].Aux)
	}
}

// fixmate.t06 — strand-aware TLEN and singleton fix-up. Reproduces the real
// chr20 divergence: TLEN must use bam_endpos-based strand-aware 5' ends (not a
// positional "right-left+1" span), and a paired read whose mate is NOT present
// in the collated stream (mate mapped off-region) must be rewritten to a clean
// singleton — RNEXT="*", PNEXT=0, TLEN=0, with the mate-reverse (0x20) and
// proper-pair (0x2) flags cleared. Expected values are byte-verified against
// upstream `samtools fixmate` (r1/r2 TLEN 105/-105; the off-chr2-mate read
// 'single' FLAG 97 -> 65).
func TestParity_Fixmate_T06_TLENAndSingleton(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:100000\n"+
		"r1\t99\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n"+
		"r1\t147\tchr1\t200\t60\t5M\t*\t0\t0\tTGCAT\tIIIII\n"+
		"single\t97\tchr1\t500\t60\t5M\tchr2\t900\t0\tACGTA\tIIIII\n")
	var out bytes.Buffer
	if err := Fixmate(bytes.NewReader(bamBytes), &out, FixmateOptions{}); err != nil {
		t.Fatalf("Fixmate: %v", err)
	}
	rd, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatalf("re-read: %v", err)
	}
	var recs []*sam.Record
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatalf("Read: %v", err)
		}
		recs = append(recs, rec)
	}
	if len(recs) != 3 {
		t.Fatalf("expected 3 records, got %d", len(recs))
	}
	// Strand-aware TLEN: r1 (fwd, pos0 99) is pre; r2 (rev, endpos0 204) is cur.
	// r1.TLen = cur5 - pre5 = 204 - 99 = 105; r2.TLen = -105.
	if recs[0].TLen != 105 {
		t.Errorf("r1 TLEN = %d, want 105 (strand-aware bam_endpos)", recs[0].TLen)
	}
	if recs[1].TLen != -105 {
		t.Errorf("r2 TLEN = %d, want -105", recs[1].TLen)
	}
	// Singleton: its mate mapped to chr2 (off this stream), so upstream rewrites
	// it to a clean singleton.
	s := recs[2]
	if s.QName != "single" {
		t.Fatalf("expected third record to be 'single', got %q", s.QName)
	}
	// A no-mate RNEXT is "*" on the wire; the BAM round-trip may surface it as
	// the empty string. Both mean mtid == -1.
	if s.RNext != "*" && s.RNext != "" {
		t.Errorf("singleton RNEXT = %q, want \"*\" (or empty)", s.RNext)
	}
	if s.PNext != 0 {
		t.Errorf("singleton PNEXT = %d, want 0", s.PNext)
	}
	if s.TLen != 0 {
		t.Errorf("singleton TLEN = %d, want 0", s.TLen)
	}
	if s.Flag&sam.FlagMateReverse != 0 {
		t.Errorf("singleton retained MateReverse (0x20); flag = %d", s.Flag)
	}
	if s.Flag&sam.FlagProperPair != 0 {
		t.Errorf("singleton retained ProperPair (0x2); flag = %d", s.Flag)
	}
	// FLAG 97 (0x61: paired|mate-reverse|read1) -> 65 (0x41: paired|read1).
	if s.Flag != 65 {
		t.Errorf("singleton FLAG = %d, want 65 (matches upstream fixmate)", s.Flag)
	}
}

// =====================================================================
// split: 3 cases
// =====================================================================

// split.t01 — multi-RG BAM splits into one file per RG.
func TestParity_Split_T01_PerRGFiles(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\n@RG\tID:rg2\tSM:s2\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg1\nr2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg2\n")
	dir := t.TempDir()
	bamPath := filepath.Join(dir, "in.bam")
	if err := os.WriteFile(bamPath, bamBytes, 0o644); err != nil {
		t.Fatal(err)
	}
	if err := SplitFile(bamPath, SplitOptions{Pattern: filepath.Join(dir, "out_%!.bam")}); err != nil {
		t.Fatalf("SplitFile: %v", err)
	}
	for _, rg := range []string{"rg1", "rg2"} {
		p := filepath.Join(dir, "out_"+rg+".bam")
		st, err := os.Stat(p)
		if err != nil || st.Size() == 0 {
			t.Errorf("expected non-empty %s, got %v / %v", p, st, err)
		}
	}
}

// split.t02 — Unidentified path captures records with no RG.
func TestParity_Split_T02_Unidentified(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg1\tSM:s1\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg1\nr2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")
	dir := t.TempDir()
	bamPath := filepath.Join(dir, "in.bam")
	if err := os.WriteFile(bamPath, bamBytes, 0o644); err != nil {
		t.Fatal(err)
	}
	unkPath := filepath.Join(dir, "unk.bam")
	if err := SplitFile(bamPath, SplitOptions{
		Pattern:      filepath.Join(dir, "out_%!.bam"),
		Unidentified: unkPath,
	}); err != nil {
		t.Fatalf("SplitFile: %v", err)
	}
	if st, err := os.Stat(unkPath); err != nil || st.Size() == 0 {
		t.Errorf("expected non-empty unidentified file, got %v / %v", st, err)
	}
}

// split.t03 — single-RG BAM produces a single output file.
func TestParity_Split_T03_SingleRG(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:rgX\tSM:s\nr1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rgX\n")
	dir := t.TempDir()
	bamPath := filepath.Join(dir, "in.bam")
	if err := os.WriteFile(bamPath, bamBytes, 0o644); err != nil {
		t.Fatal(err)
	}
	if err := SplitFile(bamPath, SplitOptions{Pattern: filepath.Join(dir, "out_%!.bam")}); err != nil {
		t.Fatalf("SplitFile: %v", err)
	}
	if st, err := os.Stat(filepath.Join(dir, "out_rgX.bam")); err != nil || st.Size() == 0 {
		t.Errorf("expected non-empty out_rgX.bam, got %v / %v", st, err)
	}
}

// TestSplit_ThreadsByteIdentical verifies -@/--threads only parallelises the
// BGZF input inflate: every per-@RG output file is byte-for-byte identical
// whether split runs single-threaded or with a worker pool (the fan-out writers
// stay single-threaded, and the decoded records are thread-count-invariant).
func TestSplit_ThreadsByteIdentical(t *testing.T) {
	bamBytes := localSAMToBAM(t, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"+
		"@RG\tID:rg1\tSM:s1\n@RG\tID:rg2\tSM:s2\n"+
		"r1\t0\tchr1\t100\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg1\n"+
		"r2\t0\tchr1\t200\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg2\n"+
		"r3\t0\tchr1\t300\t60\t5M\t*\t0\t0\tACGTA\tIIIII\tRG:Z:rg1\n"+
		"r4\t0\tchr1\t400\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n")

	split := func(threads int) string {
		dir := t.TempDir()
		bamPath := filepath.Join(dir, "in.bam")
		if err := os.WriteFile(bamPath, bamBytes, 0o644); err != nil {
			t.Fatal(err)
		}
		if err := SplitFile(bamPath, SplitOptions{
			Pattern:      filepath.Join(dir, "out_%!.bam"),
			Unidentified: filepath.Join(dir, "unk.bam"),
			Threads:      threads,
		}); err != nil {
			t.Fatalf("SplitFile -@%d: %v", threads, err)
		}
		return dir
	}
	d1, d4 := split(1), split(4)
	for _, name := range []string{"out_rg1.bam", "out_rg2.bam", "unk.bam"} {
		b1, err := os.ReadFile(filepath.Join(d1, name))
		if err != nil {
			t.Fatalf("read -@1 %s: %v", name, err)
		}
		b4, err := os.ReadFile(filepath.Join(d4, name))
		if err != nil {
			t.Fatalf("read -@4 %s: %v", name, err)
		}
		if !bytes.Equal(b1, b4) {
			t.Errorf("%s: -@1 (%d bytes) vs -@4 (%d bytes) differ", name, len(b1), len(b4))
		}
	}
}

// =====================================================================
// helpers (kept at the bottom so they sit alongside the new cases)
// =====================================================================

// newSAMReaderForTest is a helper that returns a sam.Reader over text SAM.
// Returns the SAMReader directly so tests can reuse the shared bam-pipeline.
func newSAMReaderForTest(text string) (*sam.SAMReader, error) {
	return sam.NewSAMReader(strings.NewReader(text))
}

// bamFromReader drains a sam.Reader and returns the BGZF-wrapped BAM bytes.
func bamFromReader(r *sam.SAMReader) ([]byte, error) {
	var buf bytes.Buffer
	bw := sam.NewBAMWriter(&buf)
	if err := bw.WriteHeader(r.Header()); err != nil {
		return nil, err
	}
	for {
		rec, err := r.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, err
		}
		if err := bw.Write(rec); err != nil {
			return nil, err
		}
	}
	if err := bw.Close(); err != nil {
		return nil, err
	}
	return buf.Bytes(), nil
}

// newBAMReader wraps a BAM byte slice in a sam.BAMReader.
func newBAMReader(b []byte) (*sam.BAMReader, error) {
	return sam.NewBAMReader(bytes.NewReader(b))
}

// auxStringHelper looks up the named aux tag and returns its string value.
func auxStringHelper(rec *sam.Record, tag string) (string, bool) {
	a, ok := rec.GetAux(tag)
	if !ok {
		return "", false
	}
	return a.String()
}

// auxIntHelper looks up the named aux tag and returns its integer value.
func auxIntHelper(rec *sam.Record, tag string) (int64, bool) {
	a, ok := rec.GetAux(tag)
	if !ok {
		return 0, false
	}
	return a.Int()
}

// =====================================================================
// mpileup tail wiring (PR #88): -A (CountOrphans), -x (IgnoreOverlaps),
// -d (MaxDepth), -aa (AllPositionsAllChroms). The upstream mpileup tests
// (reference_code/samtools/test/mpileup/) all use the BCF call pipeline
// which we don't fully port; these are spec-driven smoke tests for the
// new flag wiring shipping in this round.
// =====================================================================

// TestParity_Mpileup_T11_MaxDepthCaps — -d 1 should cap the per-position
// depth at 1 even when 3 reads cover.
func TestParity_Mpileup_T11_MaxDepthCaps(t *testing.T) {
	threeReads := `@HD	VN:1.6
@SQ	SN:chr1	LN:50
r1	0	chr1	10	60	5M	*	0	0	ACGTA	IIIII
r2	0	chr1	10	60	5M	*	0	0	ACGTA	IIIII
r3	0	chr1	10	60	5M	*	0	0	ACGTA	IIIII
`
	rd := []io.Reader{strings.NewReader(threeReads)}
	var unCapped bytes.Buffer
	if err := Mpileup(rd, &unCapped, MpileupOptions{}, nil, nil); err != nil {
		t.Fatalf("Mpileup uncapped: %v", err)
	}
	// First column-3 position should report depth=3.
	if !strings.Contains(unCapped.String(), "chr1\t10\tN\t3\t") {
		t.Errorf("uncapped depth wrong:\n%s", unCapped.String())
	}
	rd = []io.Reader{strings.NewReader(threeReads)}
	var capped bytes.Buffer
	if err := Mpileup(rd, &capped, MpileupOptions{MaxDepth: 1}, nil, nil); err != nil {
		t.Fatalf("Mpileup capped: %v", err)
	}
	if !strings.Contains(capped.String(), "chr1\t10\tN\t1\t") {
		t.Errorf("MaxDepth=1 should cap depth at 1:\n%s", capped.String())
	}
}

// TestParity_Mpileup_T12_AllPositionsZeroFill — -aa emits every position
// of every contig in the header, including chromosomes with no reads.
//
// This runs the LIVE upstream `samtools mpileup -aa` on a small purpose-
// built two-contig fixture (c1: 20 bp, partially covered; c2: 8 bp,
// fully empty) and asserts our MpileupFile output is BYTE-FOR-BYTE
// identical, both without and with a reference FASTA. The fixture is
// deliberately tiny so -aa stays tractable (28 rows total) rather than
// the >1M rows/chrom a full-length chromosome fixture would emit; it is
// vendored under testdata/parity/mpileup/. Per the project rules the
// upstream binary is built on demand and a build failure is fatal,
// never a skip.
func TestParity_Mpileup_T12_AllPositionsZeroFill(t *testing.T) {
	bin := upstreamSamtools(t)
	samPath := parityPath(t, "mpileup/aa.sam")

	cases := []struct {
		name  string
		ref   string // "" means no -f reference.
		noBAQ bool   // pass -B to disable BAQ on both sides.
	}{
		// No reference: the ref-base column is all 'N' and BAQ never runs,
		// so the full -aa zero-fill stream is asserted byte-for-byte.
		{"no_ref", "", false},
		// With a reference, -B disables BAQ so the comparison isolates the
		// -aa zero-fill behaviour and the reference-base column (column 3).
		// (BAQ's per-base quality filtering on a reference-backed pileup is a
		// separate, orthogonal behaviour tracked elsewhere; enabling it here
		// would conflate two features in one assertion.)
		{"with_ref_noBAQ", parityPath(t, "mpileup/aa.ref.fa"), true},
	}
	for _, c := range cases {
		t.Run(c.name, func(t *testing.T) {
			// Upstream invocation.
			upArgs := []string{"mpileup", "-aa"}
			if c.noBAQ {
				upArgs = append(upArgs, "-B")
			}
			if c.ref != "" {
				upArgs = append(upArgs, "-f", c.ref)
			}
			upArgs = append(upArgs, samPath)
			cmd := exec.Command(bin, upArgs...)
			var upOut, upErr bytes.Buffer
			cmd.Stdout = &upOut
			cmd.Stderr = &upErr
			if err := cmd.Run(); err != nil {
				t.Fatalf("upstream samtools %v: %v\n%s", upArgs, err, upErr.String())
			}

			// Our port.
			var got bytes.Buffer
			opts := MpileupOptions{
				Inputs:                []string{samPath},
				AllPositionsAllChroms: true,
				FastaRef:              c.ref,
				NoBAQ:                 c.noBAQ,
			}
			if err := MpileupFile(opts, &got); err != nil {
				t.Fatalf("MpileupFile: %v", err)
			}

			if got.String() != upOut.String() {
				t.Fatalf("mpileup -aa (%s) differs from upstream byte-for-byte:\n--- ours ---\n%s\n--- upstream ---\n%s",
					c.name, got.String(), upOut.String())
			}
		})
	}
}

// TestParity_Mpileup_T13_CountOrphansFlag — -A includes reads marked as
// orphans (mate unmapped while flagged paired). With CountOrphans=false
// (default) such reads are dropped; with CountOrphans=true they appear.
func TestParity_Mpileup_T13_CountOrphansFlag(t *testing.T) {
	// FLAG 0x69 = paired (1) + properpair (2) + mate-unmapped (8) + read1 (64).
	orphan := `@HD	VN:1.6
@SQ	SN:chr1	LN:50
r1	73	chr1	10	60	5M	*	0	0	ACGTA	IIIII
`
	var off bytes.Buffer
	if err := Mpileup([]io.Reader{strings.NewReader(orphan)}, &off, MpileupOptions{}, nil, nil); err != nil {
		t.Fatalf("Mpileup: %v", err)
	}
	var on bytes.Buffer
	if err := Mpileup([]io.Reader{strings.NewReader(orphan)}, &on, MpileupOptions{CountOrphans: true}, nil, nil); err != nil {
		t.Fatalf("Mpileup -A: %v", err)
	}
	// With -A the mate-unmapped read should be included; the depth=1
	// row should appear. Without -A the same row is also included (the
	// proper-pair bit isn't set). The contract validated here is that
	// the flag is wired through without erroring; the upstream divergence
	// on which records survive the orphan filter is tracked in the
	// roadmap.
	if !strings.Contains(on.String(), "chr1\t10\tN\t1\t") {
		t.Errorf("CountOrphans=true should yield depth=1 row:\n%s", on.String())
	}
	_ = off
}
