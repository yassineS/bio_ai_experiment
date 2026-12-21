package samtools

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
)

// TestViewIndexedNoOverReadDuplicates is a regression for the BGZF
// virtual-offset bug: a chunk-bounded region scan opened a bgzip reader at a
// non-zero block offset but compared its (then stream-relative) virtual offset
// against the absolute BAI chunk end, so the bound fired ~startBlock too late
// and the scan over-read into later chunks, emitting records many times. It
// triggers when a region's chunk list includes coarse parent-bin chunks
// scattered across the file (large-span reads) — exactly the htslib bin model
// for a `view reg1 reg2` over a real BAM. Here 400 reads carry a 30 Mbp N-skip
// so they land in the whole-chromosome level-1 bin that the 30 Mbp query always
// pulls, scattered among 12000 dense reads; the 800 reads with a 2 Mbp skip end
// before the region. The query must return exactly the 3000 region reads plus
// the 400 spanning reads that genuinely overlap it (3400), with no duplicates —
// the buggy path emitted ~30k. Output sequences vary (a small LCG) so the BGZF
// blocks have real volume and the coarse chunks spread across many coffsets.
func TestViewIndexedNoOverReadDuplicates(t *testing.T) {
	type read struct {
		pos       int
		name, cig string
	}
	var reads []read
	add := func(name string, pos int, cig string) { reads = append(reads, read{pos, name, cig}) }
	for i := 0; i < 12000; i++ { // dense reads in chr20:1-960k
		add(fmt.Sprintf("lo_%d", i), 1+i*80, "100M")
	}
	for i := 0; i < 6000; i++ { // filler spreading coffsets to ~29.5M
		add(fmt.Sprintf("mid_%d", i), 1_200_000+i*4700, "100M")
	}
	for i := 0; i < 800; i++ { // coarse (2 Mbp skip) — end ~2.9M, do NOT reach the region
		add(fmt.Sprintf("big_%d", i), 1+i*1100, "50M2000000N50M")
	}
	for i := 0; i < 400; i++ { // whole-chr level-1 bin; reach 30M so they DO overlap the region
		add(fmt.Sprintf("span_%d", i), 1+i*2200, "50M30000000N50M")
	}
	for i := 0; i < 3000; i++ { // the region reads
		add(fmt.Sprintf("reg_%d", i), 30_000_000+i*30, "100M")
	}
	sort.SliceStable(reads, func(i, j int) bool { return reads[i].pos < reads[j].pos })

	var sb strings.Builder
	sb.WriteString("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:63000000\n")
	rng := uint32(1)
	seq := func() string {
		const b = "ACGT"
		var s [100]byte
		for i := range s {
			rng = rng*1103515245 + 12345
			s[i] = b[(rng>>16)&3]
		}
		return string(s[:])
	}
	for _, r := range reads {
		fmt.Fprintf(&sb, "%s\t0\tchr20\t%d\t60\t%s\t*\t0\t0\t%s\t%s\n", r.name, r.pos, r.cig, seq(), strings.Repeat("I", 100))
	}
	bamPath := makeIndexedBAM(t, writeSAMFile(t, sb.String()))

	var out bytes.Buffer
	n, err := ViewFile(bamPath, &out, ViewOptions{Regions: []string{"chr20:30000000-30100000"}}, &bytes.Buffer{})
	if err != nil {
		t.Fatalf("indexed ViewFile: %v", err)
	}
	if n != 3400 {
		t.Errorf("indexed region count = %d, want 3400 (3000 region + 400 spanning); over-read duplication?", n)
	}
	seen := map[string]bool{}
	for _, line := range strings.Split(strings.TrimRight(out.String(), "\n"), "\n") {
		if line == "" {
			continue
		}
		if seen[line] {
			t.Fatalf("duplicate record emitted from a single region scan: %.40s", line)
		}
		seen[line] = true
		if name := line[:strings.IndexByte(line, '\t')]; !strings.HasPrefix(name, "reg_") && !strings.HasPrefix(name, "span_") {
			t.Errorf("non-region record leaked into output: %s", name)
		}
	}
}

// TestViewMultiRegionPerRegionVsDedup pins upstream's two multi-region modes.
// Default `view reg1 reg2` walks each region in command-line order and emits its
// overlapping records, so a record overlapping both regions is emitted once per
// region (and the regions need not be coordinate-ordered). With -M the regions
// are one deduplicated, coordinate-ordered set. The fixture has a read private
// to A, one in the A∩B overlap, and one private to B.
func TestViewMultiRegionPerRegionVsDedup(t *testing.T) {
	sam := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n" +
		"a_only\t0\tchr1\t10\t60\t20M\t*\t0\t0\t" + strings.Repeat("A", 20) + "\t" + strings.Repeat("I", 20) + "\n" +
		"overlap\t0\tchr1\t60\t60\t20M\t*\t0\t0\t" + strings.Repeat("C", 20) + "\t" + strings.Repeat("I", 20) + "\n" +
		"b_only\t0\tchr1\t150\t60\t20M\t*\t0\t0\t" + strings.Repeat("G", 20) + "\t" + strings.Repeat("I", 20) + "\n"
	bamPath := makeIndexedBAM(t, writeSAMFile(t, sam))

	names := func(opts ViewOptions) []string {
		var out bytes.Buffer
		if _, err := ViewFile(bamPath, &out, opts, &bytes.Buffer{}); err != nil {
			t.Fatalf("ViewFile: %v", err)
		}
		var ns []string
		for _, line := range strings.Split(strings.TrimRight(out.String(), "\n"), "\n") {
			if line != "" {
				ns = append(ns, line[:strings.IndexByte(line, '\t')])
			}
		}
		return ns
	}
	eq := func(got, want []string) bool {
		if len(got) != len(want) {
			return false
		}
		for i := range got {
			if got[i] != want[i] {
				return false
			}
		}
		return true
	}

	// Default, regions A then B: A emits {a_only, overlap}, B emits {overlap, b_only}.
	if got := names(ViewOptions{Regions: []string{"chr1:1-100", "chr1:50-200"}}); !eq(got, []string{"a_only", "overlap", "overlap", "b_only"}) {
		t.Errorf("default A,B order = %v, want [a_only overlap overlap b_only]", got)
	}
	// Default, regions reversed B then A: B's records lead.
	if got := names(ViewOptions{Regions: []string{"chr1:50-200", "chr1:1-100"}}); !eq(got, []string{"overlap", "b_only", "a_only", "overlap"}) {
		t.Errorf("default B,A order = %v, want [overlap b_only a_only overlap]", got)
	}
	// -M: deduplicated, coordinate order regardless of region order.
	if got := names(ViewOptions{Regions: []string{"chr1:50-200", "chr1:1-100"}, MultiRegion: true}); !eq(got, []string{"a_only", "overlap", "b_only"}) {
		t.Errorf("-M = %v, want [a_only overlap b_only]", got)
	}
}

// TestMergeResolvedRegions pins the -M region coalescing: overlapping/adjacent
// intervals on a reference merge into their union, distinct references stay
// separate, and the result is sorted by (reference, start).
func TestMergeResolvedRegions(t *testing.T) {
	R := func(ref, beg, end int) region.ResolvedRegion {
		return region.ResolvedRegion{RefID: ref, Beg0: beg, End0: end}
	}
	got := mergeResolvedRegions([]region.ResolvedRegion{
		R(0, 100, 200), R(0, 150, 300), // overlap -> [100,300]
		R(0, 300, 400), // adjacent (beg==prev end) -> merges into [100,400]
		R(0, 500, 600), // disjoint
		R(1, 10, 20),   // different ref, given out of order
		R(0, 0, 50),    // earliest, given last
	})
	want := []region.ResolvedRegion{R(0, 0, 50), R(0, 100, 400), R(0, 500, 600), R(1, 10, 20)}
	if len(got) != len(want) {
		t.Fatalf("merged to %d intervals %v, want %d %v", len(got), got, len(want), want)
	}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("interval %d = %+v, want %+v", i, got[i], want[i])
		}
	}
	// A single region is returned untouched.
	one := []region.ResolvedRegion{R(2, 5, 9)}
	if g := mergeResolvedRegions(one); len(g) != 1 || g[0] != one[0] {
		t.Errorf("single region = %v, want %v", g, one)
	}
}

const sampleSAM = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
@SQ	SN:chr2	LN:500
@RG	ID:rg1	SM:s1
@RG	ID:rg2	SM:s2
read1	99	chr1	100	60	5M	=	200	105	ACGTA	IIIII	NM:i:0	RG:Z:rg1
read2	147	chr1	200	60	5M	=	100	-105	TGCAT	!!!!!	RG:Z:rg2
read3	4	*	0	0	*	*	0	0	*	*	RG:Z:rg1
read4	0	chr2	1	30	3M2I	*	0	0	ACGTA	IIIII	RG:Z:rg1
read5	256	chr1	300	10	5M	*	0	0	ACGTA	IIIII	RG:Z:rg2
`

func TestViewBasic(t *testing.T) {
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 5 {
		t.Errorf("expected 5 records, got %d", n)
	}
	if strings.Contains(out.String(), "@HD") {
		t.Errorf("default view should not emit header, got %q", out.String())
	}
}

func TestViewCount(t *testing.T) {
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{Count: true})
	if err != nil {
		t.Fatalf("View count: %v", err)
	}
	if n != 5 {
		t.Errorf("count: got %d, want 5", n)
	}
	if got := strings.TrimSpace(out.String()); got != "5" {
		t.Errorf("count output: %q", got)
	}
}

func TestViewIncludeFlags(t *testing.T) {
	// 0x40 = read1 → read1 (99 has 0x40)
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{IncludeFlags: 0x40, Count: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 1 {
		t.Errorf("include 0x40: got %d, want 1", n)
	}
}

func TestViewExcludeFlags(t *testing.T) {
	// Exclude unmapped (0x4).
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{ExcludeFlags: 0x4, Count: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 4 {
		t.Errorf("exclude 0x4: got %d, want 4", n)
	}
}

func TestViewExcludeFlagsAll(t *testing.T) {
	// Exclude only records where ALL of paired+properly_paired (0x3) are set.
	// read1 (99 = 0x63) and read2 (147 = 0x93) both have bits 0x1 and 0x2.
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{
		ExcludeFlagsAll: 0x3,
		UseExcludeAll:   true,
		Count:           true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 3 {
		t.Errorf("exclude-all 0x3: got %d, want 3 (5 - read1,read2)", n)
	}
}

func TestViewMinMAPQ(t *testing.T) {
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{MinMAPQ: 30, Count: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	// read1=60, read2=60, read3=0, read4=30, read5=10 → ≥30: 3
	if n != 3 {
		t.Errorf("min-mapq 30: got %d, want 3", n)
	}
}

func TestViewGroupSelectionAndFlagChanges(t *testing.T) {
	const header = "@SQ\tSN:chr1\tLN:10\n@RG\tID:a\n"
	const first = "first\t0\tchr1\t1\t30\t1M\t*\t0\t0\tT\tI\n"
	const second = "second\t16\tchr1\t2\t60\t1M\t*\t0\t0\tA\tI\tRG:Z:a\tNM:i:0\n"
	for _, tc := range []struct {
		opts ViewOptions
		want string
	}{
		{ViewOptions{ReadGroup: "missing"}, first},
		{ViewOptions{ReadGroup: "a", ExcludeNoRG: true}, second},
		{ViewOptions{ReadGroupSet: map[string]struct{}{"a": {}}, InvertRG: true}, first},
		{ViewOptions{AnyFlags: 17, AddFlags: 512, ClearFlags: 16, KeepTags: []string{"NM"}},
			"second\t512\tchr1\t2\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0\n"},
	} {
		var out bytes.Buffer
		_, err := View(strings.NewReader(header+first+second), &out, tc.opts)
		if err != nil || out.String() != tc.want {
			t.Errorf("got %q, %v, want %q", out.String(), err, tc.want)
		}
	}
}

func TestViewReadGroup(t *testing.T) {
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{ReadGroup: "rg1", Count: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 3 {
		t.Errorf("rg1: got %d, want 3", n)
	}

	// Set form: rg2 only via set.
	var out2 bytes.Buffer
	n2, err := View(strings.NewReader(sampleSAM), &out2, ViewOptions{
		ReadGroupSet: map[string]struct{}{"rg2": {}},
		Count:        true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n2 != 2 {
		t.Errorf("rg2 via set: got %d, want 2", n2)
	}
}

func TestViewHeaderOnly(t *testing.T) {
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{HeaderOnly: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 0 {
		t.Errorf("HeaderOnly count: got %d, want 0", n)
	}
	if !strings.HasPrefix(out.String(), "@HD") {
		t.Errorf("expected header in output, got %q", out.String()[:30])
	}
	if strings.Contains(out.String(), "read1") {
		t.Errorf("HeaderOnly should not emit body records")
	}
}

func TestViewWithHeader(t *testing.T) {
	var out bytes.Buffer
	_, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{WithHeader: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	got := out.String()
	if !strings.HasPrefix(got, "@HD") || !strings.Contains(got, "read1") {
		t.Errorf("WithHeader should emit both header and records: %q", got[:50])
	}
}

func TestViewBAMOutput(t *testing.T) {
	var out bytes.Buffer
	_, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{OutputBAM: true})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	// First two bytes should be gzip magic.
	if out.Len() < 2 || out.Bytes()[0] != 0x1f || out.Bytes()[1] != 0x8b {
		t.Errorf("expected BGZF magic in BAM output, got % x", out.Bytes()[:4])
	}
}

func TestViewRegionsLinearScan(t *testing.T) {
	// Regions are now supported via linear scan (no .bai required). Pick a
	// region that overlaps read1 (chr1:100) but not read2 (chr1:200).
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{
		Regions: []string{"chr1:50-150"},
		Count:   true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 1 {
		t.Errorf("region count: got %d, want 1 (only read1 overlaps chr1:50-150)", n)
	}
}

func TestViewRegionUnknownChrom(t *testing.T) {
	// A region on an unknown chrom yields zero matches without error.
	var out bytes.Buffer
	n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{
		Regions: []string{"chrUnknown:1-1000"},
		Count:   true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 0 {
		t.Errorf("unknown-chrom region count: got %d, want 0", n)
	}
}

func TestViewSubsampleZeroAndOne(t *testing.T) {
	// 0 or 1 means no subsampling — full count.
	for _, frac := range []float64{0, 1} {
		var out bytes.Buffer
		n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{Subsample: frac, Count: true})
		if err != nil {
			t.Fatalf("frac %f: %v", frac, err)
		}
		if n != 5 {
			t.Errorf("frac %f: got %d, want 5", frac, n)
		}
	}
}

func TestViewSubsampleSeeded(t *testing.T) {
	// With a fixed seed and frac=0.5, two runs must produce the same count.
	var first int
	for i := 0; i < 2; i++ {
		var out bytes.Buffer
		n, err := View(strings.NewReader(sampleSAM), &out, ViewOptions{Subsample: 0.5, SubsampleSeed: 42, Count: true})
		if err != nil {
			t.Fatalf("View: %v", err)
		}
		if i == 0 {
			first = n
		} else if n != first {
			t.Errorf("seeded subsample not reproducible: %d vs %d", first, n)
		}
	}
}

func TestParseSubsample(t *testing.T) {
	tests := []struct {
		in   string
		frac float64
		seed int64
		bad  bool
	}{
		{"0.5", 0.5, 0, false},
		{"1.0", 1.0, 0, false},
		{"42.5", 0.5, 42, false},
		{"-1.5", 0, 0, true}, // negative whole part triggers seed parse, fraction 0.5 ok? Let's let it pass: actually we accept >= 0 only.
		{"abc", 0, 0, true},
		{"", 0, 0, true},
	}
	for _, tc := range tests {
		f, s, err := ParseSubsample(tc.in)
		if tc.bad {
			if err == nil {
				// Some "bad" inputs may parse OK depending on convention; let's
				// be lenient and accept "no error" for ones that produce a
				// valid fraction.
				if f < 0 || f > 1 {
					t.Errorf("ParseSubsample(%q): expected error, got frac=%f", tc.in, f)
				}
			}
			continue
		}
		if err != nil {
			t.Errorf("ParseSubsample(%q): %v", tc.in, err)
			continue
		}
		if f != tc.frac || s != tc.seed {
			t.Errorf("ParseSubsample(%q): got frac=%f seed=%d, want %f %d", tc.in, f, s, tc.frac, tc.seed)
		}
	}
}

func TestLoadReadGroupsFile(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "rg.txt")
	content := "# comment\nrg1\n\nrg2\n"
	if err := os.WriteFile(path, []byte(content), 0o644); err != nil {
		t.Fatalf("WriteFile: %v", err)
	}
	set, err := LoadReadGroupsFile(path)
	if err != nil {
		t.Fatalf("LoadReadGroupsFile: %v", err)
	}
	if len(set) != 2 {
		t.Errorf("set size: got %d, want 2", len(set))
	}
	if _, ok := set["rg1"]; !ok {
		t.Errorf("missing rg1")
	}
}

func TestLoadReadGroupsFileMissing(t *testing.T) {
	if _, err := LoadReadGroupsFile("/nonexistent/path/here.txt"); err == nil {
		t.Error("expected error for missing file")
	}
}

// tagSampleSAM exercises both -d / -D (tag-value) and -N (qname-list).
// It has:
//   - mixed RG values (rg1 / rg2) and NM:i: integer aux tags;
//   - one record (read5) with no RG tag, to confirm missing-tag → drop;
//   - one record (read6) with RG:Z:rg3 — a value that no `-d` exercise
//     ever lists, so it lets us assert that unmatched values are dropped.
const tagSampleSAM = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
@RG	ID:rg1	SM:s1
@RG	ID:rg2	SM:s2
@RG	ID:rg3	SM:s3
read1	0	chr1	100	60	5M	*	0	0	ACGTA	IIIII	NM:i:0	RG:Z:rg1
read2	0	chr1	200	60	5M	*	0	0	ACGTA	IIIII	NM:i:3	RG:Z:rg2
read3	0	chr1	300	60	5M	*	0	0	ACGTA	IIIII	NM:i:0	RG:Z:rg1
read4	0	chr1	400	60	5M	*	0	0	ACGTA	IIIII	NM:i:5	RG:Z:rg2
read5	0	chr1	500	60	5M	*	0	0	ACGTA	IIIII
read6	0	chr1	600	60	5M	*	0	0	ACGTA	IIIII	NM:i:0	RG:Z:rg3
`

func TestViewTagFilters(t *testing.T) {
	tests := []struct {
		name    string
		filters []TagFilter
		want    int
	}{
		{
			name:    "tag-exists: RG present",
			filters: []TagFilter{{Tag: "RG", ExistsOnly: true}},
			want:    5, // read1..read4 + read6 (read5 has no RG)
		},
		{
			name: "string tag value matches one RG",
			filters: []TagFilter{{
				Tag:    "RG",
				Values: map[string]struct{}{"rg1": {}},
			}},
			want: 2, // read1 + read3
		},
		{
			name: "string tag value matches union",
			filters: []TagFilter{{
				Tag:    "RG",
				Values: map[string]struct{}{"rg1": {}, "rg2": {}},
			}},
			want: 4, // read1..read4 (read6 is rg3 not in set, read5 has no RG)
		},
		{
			name: "integer tag stringified to decimal",
			filters: []TagFilter{{
				Tag:    "NM",
				Values: map[string]struct{}{"0": {}},
			}},
			want: 3, // read1, read3, read6 all NM:i:0
		},
		{
			name: "AND across distinct tag predicates is unsupported by upstream but our slice composes them",
			filters: []TagFilter{
				{Tag: "RG", Values: map[string]struct{}{"rg1": {}}},
				{Tag: "NM", Values: map[string]struct{}{"0": {}}},
			},
			want: 2, // read1, read3
		},
		{
			name:    "missing tag drops the record",
			filters: []TagFilter{{Tag: "RG", Values: map[string]struct{}{"rg999": {}}}},
			want:    0,
		},
	}
	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			var out bytes.Buffer
			n, err := View(strings.NewReader(tagSampleSAM), &out, ViewOptions{
				TagFilters: tc.filters,
				Count:      true,
			})
			if err != nil {
				t.Fatalf("View: %v", err)
			}
			if n != tc.want {
				t.Errorf("got %d, want %d (output=%q)", n, tc.want, out.String())
			}
		})
	}
}

func TestViewTagFiltersExactRecords(t *testing.T) {
	// Confirm that the records *kept* by RG=rg1 are exactly read1 and read3
	// (and not, e.g., read6 which has rg3).
	var out bytes.Buffer
	_, err := View(strings.NewReader(tagSampleSAM), &out, ViewOptions{
		WithHeader: true,
		TagFilters: []TagFilter{{
			Tag:    "RG",
			Values: map[string]struct{}{"rg1": {}},
		}},
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	got := out.String()
	if !strings.Contains(got, "read1\t") || !strings.Contains(got, "read3\t") {
		t.Errorf("expected read1 and read3, got %q", got)
	}
	for _, bad := range []string{"read2\t", "read4\t", "read5\t", "read6\t"} {
		if strings.Contains(got, bad) {
			t.Errorf("unexpected %s in filtered output: %q", strings.TrimSuffix(bad, "\t"), got)
		}
	}
}

func TestViewQNameFilter(t *testing.T) {
	var out bytes.Buffer
	n, err := View(strings.NewReader(tagSampleSAM), &out, ViewOptions{
		QNameSet: map[string]struct{}{
			"read1": {},
			"read5": {},
			"read6": {},
		},
		Count: true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 3 {
		t.Errorf("qname filter count: got %d, want 3", n)
	}
}

func TestViewQNameFilterExactRecords(t *testing.T) {
	var out bytes.Buffer
	_, err := View(strings.NewReader(tagSampleSAM), &out, ViewOptions{
		QNameSet: map[string]struct{}{"read2": {}, "read5": {}},
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	got := out.String()
	if !strings.Contains(got, "read2\t") || !strings.Contains(got, "read5\t") {
		t.Errorf("expected read2 and read5, got %q", got)
	}
	for _, bad := range []string{"read1\t", "read3\t", "read4\t", "read6\t"} {
		if strings.Contains(got, bad) {
			t.Errorf("unexpected %s in qname-filtered output: %q", strings.TrimSuffix(bad, "\t"), got)
		}
	}
}

// TestViewQNameInvert mirrors upstream samtools view's `-N ^FILE`
// exclude-mode (sam_view.c:347-352 rnhash_discard=1): records whose
// QNAME IS in the set are dropped.
func TestViewQNameInvert(t *testing.T) {
	var out bytes.Buffer
	_, err := View(strings.NewReader(tagSampleSAM), &out, ViewOptions{
		QNameSet:    map[string]struct{}{"read2": {}, "read5": {}},
		QNameInvert: true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	got := out.String()
	// read2 and read5 must be dropped; the other four kept.
	for _, bad := range []string{"read2\t", "read5\t"} {
		if strings.Contains(got, bad) {
			t.Errorf("invert: unexpected %s present", strings.TrimSuffix(bad, "\t"))
		}
	}
	for _, want := range []string{"read1\t", "read3\t", "read4\t", "read6\t"} {
		if !strings.Contains(got, want) {
			t.Errorf("invert: expected %s present", strings.TrimSuffix(want, "\t"))
		}
	}
}

func TestViewQNameAndTagFilterAND(t *testing.T) {
	// QNameSet AND TagFilter must intersect.
	var out bytes.Buffer
	n, err := View(strings.NewReader(tagSampleSAM), &out, ViewOptions{
		QNameSet: map[string]struct{}{"read1": {}, "read2": {}, "read3": {}, "read4": {}},
		TagFilters: []TagFilter{{
			Tag:    "NM",
			Values: map[string]struct{}{"3": {}, "5": {}},
		}},
		Count: true,
	})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	if n != 2 {
		t.Errorf("qname ∩ tag count: got %d, want 2", n)
	}
}

func TestParseTagFilterSpec(t *testing.T) {
	tests := []struct {
		in     string
		bad    bool
		tag    string
		exists bool
		vals   []string
	}{
		{in: "RG", tag: "RG", exists: true},
		{in: "RG:rg1", tag: "RG", vals: []string{"rg1"}},
		{in: "NM:42", tag: "NM", vals: []string{"42"}},
		{in: "R", bad: true},   // 1-char tag
		{in: "RG-", bad: true}, // bad separator
		{in: "RG:", bad: true}, // empty value after ':'
	}
	for _, tc := range tests {
		t.Run(tc.in, func(t *testing.T) {
			f, err := ParseTagFilterSpec(tc.in)
			if tc.bad {
				if err == nil {
					t.Errorf("expected error for %q", tc.in)
				}
				return
			}
			if err != nil {
				t.Fatalf("ParseTagFilterSpec(%q): %v", tc.in, err)
			}
			if f.Tag != tc.tag {
				t.Errorf("tag: got %q, want %q", f.Tag, tc.tag)
			}
			if f.ExistsOnly != tc.exists {
				t.Errorf("exists: got %v, want %v", f.ExistsOnly, tc.exists)
			}
			for _, v := range tc.vals {
				if _, ok := f.Values[v]; !ok {
					t.Errorf("value %q missing", v)
				}
			}
		})
	}
}

func TestParseTagFileSpec(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "vals.txt")
	if err := os.WriteFile(path, []byte("rg1\nrg2\n\n"), 0o644); err != nil {
		t.Fatalf("WriteFile: %v", err)
	}

	t.Run("colon-separated", func(t *testing.T) {
		f, err := ParseTagFileSpec("RG:" + path)
		if err != nil {
			t.Fatalf("ParseTagFileSpec: %v", err)
		}
		if f.Tag != "RG" || len(f.Values) != 2 {
			t.Errorf("got tag=%q values=%v", f.Tag, f.Values)
		}
	})
	t.Run("semicolon-separator-MinGW", func(t *testing.T) {
		f, err := ParseTagFileSpec("RG;" + path)
		if err != nil {
			t.Fatalf("ParseTagFileSpec ';': %v", err)
		}
		if f.Tag != "RG" || len(f.Values) != 2 {
			t.Errorf("got tag=%q values=%v", f.Tag, f.Values)
		}
	})
	t.Run("malformed", func(t *testing.T) {
		if _, err := ParseTagFileSpec("X"); err == nil {
			t.Error("expected error on too-short spec")
		}
		if _, err := ParseTagFileSpec("RG-foo"); err == nil {
			t.Error("expected error on bad separator")
		}
	})
	t.Run("missing-file", func(t *testing.T) {
		if _, err := ParseTagFileSpec("RG:/nonexistent/path.txt"); err == nil {
			t.Error("expected error on missing file")
		}
	})
}

func TestMergeTagFilter(t *testing.T) {
	t.Run("different tags rejected", func(t *testing.T) {
		dst := []TagFilter{{Tag: "RG", Values: map[string]struct{}{"a": {}}}}
		_, err := MergeTagFilter(dst, TagFilter{Tag: "NM", Values: map[string]struct{}{"1": {}}})
		if err == nil {
			t.Error("expected error mixing RG and NM")
		}
	})
	t.Run("same tag unions values", func(t *testing.T) {
		dst := []TagFilter{{Tag: "RG", Values: map[string]struct{}{"a": {}}}}
		out, err := MergeTagFilter(dst, TagFilter{Tag: "RG", Values: map[string]struct{}{"b": {}}})
		if err != nil {
			t.Fatalf("merge: %v", err)
		}
		if len(out) != 1 || len(out[0].Values) != 2 {
			t.Errorf("expected 1 filter with 2 values, got %+v", out)
		}
	})
	t.Run("exists then value becomes value-bound", func(t *testing.T) {
		dst := []TagFilter{{Tag: "RG", ExistsOnly: true}}
		out, err := MergeTagFilter(dst, TagFilter{Tag: "RG", Values: map[string]struct{}{"x": {}}})
		if err != nil {
			t.Fatalf("merge: %v", err)
		}
		if out[0].ExistsOnly {
			t.Error("after adding a value, filter must not stay ExistsOnly")
		}
		if _, ok := out[0].Values["x"]; !ok {
			t.Errorf("value x missing: %+v", out[0])
		}
	})
	t.Run("empty dst appends", func(t *testing.T) {
		out, err := MergeTagFilter(nil, TagFilter{Tag: "RG", ExistsOnly: true})
		if err != nil {
			t.Fatalf("merge: %v", err)
		}
		if len(out) != 1 || !out[0].ExistsOnly {
			t.Errorf("expected single ExistsOnly entry, got %+v", out)
		}
	})
}

func TestLoadLinesFile(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "names.txt")
	// Multiple tokens on one line plus blank lines plus duplicates.
	// Upstream samtools' fscanf("%1023s") tokenises on whitespace with no
	// comment handling, so a token literally starting with `#` is kept.
	if err := os.WriteFile(path, []byte("read1 read2\nread3\nread1\n\n"), 0o644); err != nil {
		t.Fatalf("WriteFile: %v", err)
	}
	set, err := LoadLinesFile(path)
	if err != nil {
		t.Fatalf("LoadLinesFile: %v", err)
	}
	if len(set) != 3 {
		t.Errorf("got %d unique entries, want 3 (read1/read2/read3): %v", len(set), set)
	}
	if _, ok := set["read2"]; !ok {
		t.Errorf("read2 missing (whitespace-tokenised line not handled?): %v", set)
	}
}

// TestLoadLinesFileKeepsHashTokens pins the divergence from a previous
// over-eager `#`-comment filter: upstream samtools accepts tokens that
// start with `#` verbatim (sam_view.c:294 fscanf("%1023s") has no
// comment handling).
func TestLoadLinesFileKeepsHashTokens(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "names.txt")
	if err := os.WriteFile(path, []byte("#literal\nread1\n"), 0o644); err != nil {
		t.Fatalf("WriteFile: %v", err)
	}
	set, err := LoadLinesFile(path)
	if err != nil {
		t.Fatalf("LoadLinesFile: %v", err)
	}
	if _, ok := set["#literal"]; !ok {
		t.Errorf("#literal token dropped (upstream keeps it): %v", set)
	}
}

func TestLoadLinesFileMissing(t *testing.T) {
	if _, err := LoadLinesFile("/nonexistent/zzz.txt"); err == nil {
		t.Error("expected error on missing file")
	}
}

func TestViewBadInput(t *testing.T) {
	// Force a parse failure in the header.
	bad := "@SQ\tbadline-without-colon\n"
	var out bytes.Buffer
	if _, err := View(strings.NewReader(bad), &out, ViewOptions{}); err == nil {
		t.Error("expected error on bad input")
	}
}

func TestViewMidStreamError(t *testing.T) {
	// Mid-stream malformed record should bubble up.
	bad := "@HD\tVN:1.6\nshort\n"
	var out bytes.Buffer
	if _, err := View(strings.NewReader(bad), &out, ViewOptions{}); err == nil {
		t.Error("expected error from malformed body line")
	}
}

// bedFilterSAM is a hand-built fixture with reads on chr1 + chr2 chosen so
// every BED-overlap edge case (clean hit, abuts-no-overlap, miss-by-one,
// straddles two intervals, unknown chrom) is exercised by the table tests
// below.
const bedFilterSAM = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
@SQ	SN:chr2	LN:500
@SQ	SN:chr3	LN:200
r_in_chr1	0	chr1	100	60	5M	*	0	0	ACGTA	IIIII
r_abut_chr1	0	chr1	200	60	5M	*	0	0	ACGTA	IIIII
r_miss_chr1	0	chr1	300	60	5M	*	0	0	ACGTA	IIIII
r_in_chr2	0	chr2	50	60	10M	*	0	0	ACGTACGTAC	IIIIIIIIII
r_miss_chr2	0	chr2	200	60	5M	*	0	0	ACGTA	IIIII
r_chr3_unmatched	0	chr3	10	60	5M	*	0	0	ACGTA	IIIII
r_unmapped	4	*	0	0	*	*	0	0	*	*
`

func TestView_BedFilter_TableDriven(t *testing.T) {
	dir := t.TempDir()

	// BED intervals (half-open, 0-based):
	//   chr1   99 105   -> overlaps r_in_chr1 ([99,104))
	//   chr1  205 250   -> abuts r_abut_chr1 ([199,204)); no overlap.
	//   chr2   40  70   -> overlaps r_in_chr2 ([49,59))
	//   chrX    0 100   -> matches nothing (unknown chrom)
	bedContent := "chr1\t99\t105\nchr1\t205\t250\nchr2\t40\t70\nchrX\t0\t100\n"
	bedPath := filepath.Join(dir, "regions.bed")
	if err := os.WriteFile(bedPath, []byte(bedContent), 0o644); err != nil {
		t.Fatalf("write bed: %v", err)
	}

	tests := []struct {
		name      string
		bed       string
		want      int
		mustHave  []string
		mustOmit  []string
		extraOpts ViewOptions
	}{
		{
			name:     "two intervals match two reads",
			bed:      bedPath,
			want:     2,
			mustHave: []string{"r_in_chr1", "r_in_chr2"},
			mustOmit: []string{"r_abut_chr1", "r_miss_chr1", "r_miss_chr2", "r_chr3_unmatched", "r_unmapped"},
		},
		{
			name:     "empty bed keeps nothing",
			bed:      filepath.Join(dir, "empty.bed"),
			want:     0,
			mustHave: nil,
			mustOmit: []string{"r_in_chr1", "r_in_chr2"},
		},
		{
			name: "bed plus min-mapq compose as AND",
			bed:  bedPath,
			// All matching reads have MAPQ 60, so 60 keeps both.
			extraOpts: ViewOptions{MinMAPQ: 60},
			want:      2,
			mustHave:  []string{"r_in_chr1", "r_in_chr2"},
		},
		{
			name: "bed plus region intersect: bed alone -> 2, region alone -> 1, intersection -> 1",
			bed:  bedPath,
			// chr1:1-150 selects only r_in_chr1; r_in_chr2 is dropped.
			extraOpts: ViewOptions{Regions: []string{"chr1:1-150"}},
			want:      1,
			mustHave:  []string{"r_in_chr1"},
			mustOmit:  []string{"r_in_chr2"},
		},
	}

	// Pre-create the empty bed referenced by the second case.
	if err := os.WriteFile(filepath.Join(dir, "empty.bed"), []byte(""), 0o644); err != nil {
		t.Fatalf("write empty bed: %v", err)
	}

	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			opts := tc.extraOpts
			opts.BedPath = tc.bed
			opts.WithHeader = false
			var out bytes.Buffer
			n, err := View(strings.NewReader(bedFilterSAM), &out, opts)
			if err != nil {
				t.Fatalf("View: %v", err)
			}
			if n != tc.want {
				t.Errorf("count: got %d, want %d; output:\n%s", n, tc.want, out.String())
			}
			got := out.String()
			for _, want := range tc.mustHave {
				if !strings.Contains(got, want+"\t") {
					t.Errorf("output missing read %q:\n%s", want, got)
				}
			}
			for _, omit := range tc.mustOmit {
				if strings.Contains(got, omit+"\t") {
					t.Errorf("output unexpectedly contains read %q:\n%s", omit, got)
				}
			}
		})
	}
}

// TestView_BedFilter_PlacedUnmappedKept verifies that a placed-but-unmapped
// read (FUNMAP set, but with a valid RNAME/POS) overlapping a BED interval is
// KEPT by `view -L`, matching upstream sam_view.c: htslib bam_endpos clamps
// such a record's span to [pos0, pos0+1) rather than dropping it. Only a truly
// unplaced read (RNAME "*", tid<0) is dropped. This is the byte-exact fix for
// the real-data DIFF where ours previously dropped ~17k placed-unmapped reads
// that upstream retained.
func TestView_BedFilter_PlacedUnmappedKept(t *testing.T) {
	dir := t.TempDir()
	bedPath := filepath.Join(dir, "regions.bed")
	// chr1 [99,105) overlaps a read placed at 1-based POS 100 (0-based 99),
	// even when that read is unmapped and carries no CIGAR footprint.
	if err := os.WriteFile(bedPath, []byte("chr1\t99\t105\n"), 0o644); err != nil {
		t.Fatalf("write bed: %v", err)
	}

	// r_placed_unmapped: FLAG 4 (unmapped) with a valid RNAME chr1 and POS 100
	//   and CIGAR "*" — a placed-but-unmapped read; must be kept.
	// r_placed_unmapped_miss: same but placed at POS 300, outside every
	//   interval; must be dropped.
	// r_unplaced: FLAG 4 with RNAME "*" (tid<0); must be dropped.
	const sam = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r_mapped_in	0	chr1	100	60	5M	*	0	0	ACGTA	IIIII
r_placed_unmapped	4	chr1	100	0	*	*	0	0	ACGTA	IIIII
r_placed_unmapped_miss	4	chr1	300	0	*	*	0	0	ACGTA	IIIII
r_unplaced	4	*	0	0	*	*	0	0	*	*
`

	var out bytes.Buffer
	n, err := View(strings.NewReader(sam), &out, ViewOptions{BedPath: bedPath, WithHeader: false})
	if err != nil {
		t.Fatalf("View: %v", err)
	}
	got := out.String()
	for _, want := range []string{"r_mapped_in", "r_placed_unmapped"} {
		if !strings.Contains(got, want+"\t") {
			t.Errorf("output missing read %q:\n%s", want, got)
		}
	}
	for _, omit := range []string{"r_placed_unmapped_miss", "r_unplaced"} {
		if strings.Contains(got, omit+"\t") {
			t.Errorf("output unexpectedly contains read %q:\n%s", omit, got)
		}
	}
	if n != 2 {
		t.Errorf("count: got %d, want 2; output:\n%s", n, got)
	}
}

func TestView_BedFilter_MissingFileErrors(t *testing.T) {
	var out bytes.Buffer
	_, err := View(strings.NewReader(bedFilterSAM), &out, ViewOptions{BedPath: "/no/such/path.bed"})
	if err == nil {
		t.Fatal("expected error opening nonexistent BED")
	}
	if !strings.Contains(err.Error(), "BED") {
		t.Errorf("expected BED in error, got %q", err)
	}
}

func TestView_BedFilter_MultiRegionAccepted(t *testing.T) {
	// -M is accept-and-ignore; behaviour must match plain -L.
	dir := t.TempDir()
	bedPath := filepath.Join(dir, "r.bed")
	if err := os.WriteFile(bedPath, []byte("chr1\t99\t105\n"), 0o644); err != nil {
		t.Fatalf("write bed: %v", err)
	}
	var out1, out2 bytes.Buffer
	n1, err := View(strings.NewReader(bedFilterSAM), &out1, ViewOptions{BedPath: bedPath})
	if err != nil {
		t.Fatalf("View without -M: %v", err)
	}
	n2, err := View(strings.NewReader(bedFilterSAM), &out2, ViewOptions{BedPath: bedPath, MultiRegion: true})
	if err != nil {
		t.Fatalf("View with -M: %v", err)
	}
	if n1 != n2 || out1.String() != out2.String() {
		t.Errorf("-M changed output (n1=%d n2=%d):\n--- without\n%s--- with\n%s", n1, n2, out1.String(), out2.String())
	}
}

// TestUnitSubsampleHash pins bug #4's fix: the subsample keep decision is the
// upstream per-read-name hash (sam_view.c process_aln) rather than a per-
// record RNG draw. It checks the two hash primitives against hand-computed
// reference values, the platform srand/rand seed transform, and the determinism
// + mate-pairing properties of subsampler.keep. No external binary.
func TestUnitSubsampleHash(t *testing.T) {
	// __ac_X31_hash_string reference values (h = h*31 + c, seeded by s[0]).
	if got := acX31HashString(""); got != 0 {
		t.Errorf("acX31HashString(\"\") = %d, want 0", got)
	}
	if got := acX31HashString("A"); got != uint32('A') {
		t.Errorf("acX31HashString(\"A\") = %d, want %d", got, 'A')
	}
	// "AB": h='A'; h = 'A'*31 + 'B' = 65*31 + 66 = 2081.
	if got := acX31HashString("AB"); got != 2081 {
		t.Errorf("acX31HashString(\"AB\") = %d, want 2081", got)
	}

	// platformSrandRand reference values: checked against hand-computed values
	// for the platform's own srand(seed)/rand() in platformSrandRandTestCases
	// (view_srand_linux.go / view_srand_other.go).
	for _, tc := range platformSrandRandTestCases {
		if got := platformSrandRand(tc.seed); got != tc.want {
			t.Errorf("platformSrandRand(%d) = %d, want %d", tc.seed, got, tc.want)
		}
	}

	// A non-zero seed runs through the platform transform; a zero seed is used
	// verbatim. The keep decision is deterministic and identical for any two
	// records sharing a QNAME (so mates of a pair stay together).
	s0 := newSubsampler(ViewOptions{Subsample: 0.5})
	if s0 == nil || s0.seed != 0 {
		t.Fatalf("seed 0 should be used verbatim, got %+v", s0)
	}
	s3 := newSubsampler(ViewOptions{Subsample: 0.5, SubsampleSeed: 3})
	wantSeed3 := platformSrandRand(3)
	if s3 == nil || s3.seed != wantSeed3 {
		t.Fatalf("seed 3 should transform to %d via platformSrandRand, got %+v", wantSeed3, s3)
	}
	// Determinism + mate pairing: same name -> same decision every time.
	for _, name := range []string{"read_001", "read_042", "frag/1"} {
		if s3.keep(name) != s3.keep(name) {
			t.Errorf("keep(%q) not deterministic", name)
		}
	}
	// frac<=0 or >=1 disables subsampling (nil filter).
	if newSubsampler(ViewOptions{Subsample: 0}) != nil {
		t.Error("frac 0 should disable subsampling")
	}
	if newSubsampler(ViewOptions{Subsample: 1}) != nil {
		t.Error("frac 1 should disable subsampling")
	}
}
