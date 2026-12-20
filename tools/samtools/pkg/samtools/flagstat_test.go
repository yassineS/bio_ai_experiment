package samtools

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

// flagstatSAM includes eight primary, one secondary, and one supplementary
// alignment. The secondary and supplementary alignments also carry pairing
// flags to verify that those flags only affect counters for primary reads.
const flagstatSAM = `@HD	VN:1.6
@SQ	SN:chr1	LN:1000
@SQ	SN:chr2	LN:1000
r1	99	chr1	100	60	5M	=	200	105	ACGTA	IIIII
r2	147	chr1	200	60	5M	=	100	-105	TGCAT	IIIII
r3	83	chr1	300	60	5M	=	400	105	ACGTA	IIIII
r4	163	chr1	400	60	5M	=	300	-105	TGCAT	IIIII
r5	73	chr1	500	60	5M	*	0	0	ACGTA	IIIII
r6	77	*	0	0	*	*	0	0	ACGTA	IIIII
r7	89	chr1	600	30	5M	chr2	100	0	ACGTA	IIIII
r8	1097	chr1	700	0	5M	chr2	100	0	ACGTA	IIIII
r9	2147	chr1	200	60	5M	=	100	-105	TGCAT	IIIII
r10	337	chr1	800	60	5M	=	900	105	ACGTA	IIIII
`

func TestFlagstatCounts(t *testing.T) {
	c, err := CountFlagstat(strings.NewReader(flagstatSAM))
	if err != nil {
		t.Fatalf("CountFlagstat: %v", err)
	}
	checks := []struct {
		name string
		got  [2]int
		want [2]int
	}{
		{"Total", c.Total, [2]int{10, 0}},
		{"Secondary", c.Secondary, [2]int{1, 0}},
		{"Supplementary", c.Supplementary, [2]int{1, 0}},
		{"Primary", c.Primary, [2]int{8, 0}},
		{"Duplicates", c.Duplicates, [2]int{1, 0}},
		{"PrimaryDuplicates", c.PrimaryDuplicates, [2]int{1, 0}},
		{"Mapped", c.Mapped, [2]int{9, 0}},
		{"PrimaryMapped", c.PrimaryMapped, [2]int{7, 0}},
		{"Paired", c.Paired, [2]int{8, 0}},
		{"Read1", c.Read1, [2]int{6, 0}},
		{"Read2", c.Read2, [2]int{2, 0}},
		{"ProperlyPaired", c.ProperlyPaired, [2]int{4, 0}},
		{"WithItselfAndMate", c.WithItselfAndMate, [2]int{4, 0}},
		{"Singletons", c.Singletons, [2]int{3, 0}},
		{"MateDiffChr", c.MateDiffChr, [2]int{0, 0}},
		{"MateDiffChrMapq5", c.MateDiffChrMapq5, [2]int{0, 0}},
	}
	for _, tc := range checks {
		if tc.got != tc.want {
			t.Errorf("%s: got %v, want %v", tc.name, tc.got, tc.want)
		}
	}
}

func TestFlagstatFormat(t *testing.T) {
	c, err := CountFlagstat(strings.NewReader(flagstatSAM))
	if err != nil {
		t.Fatalf("CountFlagstat: %v", err)
	}
	var buf bytes.Buffer
	if err := c.Format(&buf); err != nil {
		t.Fatalf("Format: %v", err)
	}
	lines := strings.Split(strings.TrimSpace(buf.String()), "\n")
	// samtools flagstat reports 16 lines.
	if len(lines) != 16 {
		t.Errorf("expected 16 lines, got %d:\n%s", len(lines), buf.String())
	}
	if !strings.Contains(lines[0], "in total") {
		t.Errorf("first line wrong: %q", lines[0])
	}
	if !strings.Contains(lines[6], "mapped") {
		t.Errorf("mapped line not at index 6: %q", lines[6])
	}
}

func TestFlagstatFormatPercentages(t *testing.T) {
	// Synthesise zero-record stream — every percentage should be N/A.
	in := "@HD\tVN:1.6\n"
	var buf bytes.Buffer
	if err := Flagstat(strings.NewReader(in), &buf); err != nil {
		t.Fatalf("Flagstat: %v", err)
	}
	out := buf.String()
	if !strings.Contains(out, "N/A") {
		t.Errorf("expected N/A for zero-record stream, got:\n%s", out)
	}
}

func TestFlagstatQCFailSplit(t *testing.T) {
	// Add one QC-failed record and verify it counts on the right side.
	in := "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr1\t512\tchr1\t1\t60\t5M\t*\t0\t0\tACGTA\tIIIII\n"
	c, err := CountFlagstat(strings.NewReader(in))
	if err != nil {
		t.Fatalf("CountFlagstat: %v", err)
	}
	if c.Total[0] != 0 || c.Total[1] != 1 {
		t.Errorf("QC-failed total: got %v, want [0 1]", c.Total)
	}
	if c.Mapped[1] != 1 {
		t.Errorf("QC-failed mapped: got %v, want [0 1]", c.Mapped)
	}
}

func TestFlagstatMateDifferentChr(t *testing.T) {
	// Two paired+mapped records whose mates are on a different chromosome.
	in := `@HD	VN:1.6
@SQ	SN:chr1	LN:1000
@SQ	SN:chr2	LN:1000
m1	97	chr1	100	60	5M	chr2	500	0	ACGTA	IIIII
m2	145	chr2	500	30	5M	chr1	100	0	TGCAT	IIIII
m3	97	chr1	200	3	5M	chr2	600	0	ACGTA	IIIII
`
	c, err := CountFlagstat(strings.NewReader(in))
	if err != nil {
		t.Fatalf("CountFlagstat: %v", err)
	}
	if c.MateDiffChr[0] != 3 {
		t.Errorf("MateDiffChr: got %v, want [3 0]", c.MateDiffChr)
	}
	if c.MateDiffChrMapq5[0] != 2 {
		t.Errorf("MateDiffChrMapq5 (≥5): got %v, want [2 0]", c.MateDiffChrMapq5)
	}
}

// TestFlagstatMateDiffChrRNextInterpretation pins the "with mate mapped to a
// different chr" counter to upstream's reference-id comparison (bam_stat.c:
// flagstat_loop, c->mtid != c->tid) rather than a raw RNEXT-string test. Two
// RNEXT spellings used to diverge from upstream (gap A17, bug_corpus.md):
//
//   - RNEXT names the read's own reference by name (not "="): htslib decodes
//     mtid == tid, so it is NOT a different chr. The old `RNext != "="` test
//     over-counted these.
//   - RNEXT is "*" (or empty) while the mate is flagged mapped (FMUNMAP clear):
//     htslib decodes mtid == -1, distinct from the mapped read's tid >= 0, so
//     it IS a different chr. The old `RNext != ""` test under-counted these
//     (counted 0 where upstream counts the mate elsewhere).
func TestFlagstatMateDiffChrRNextInterpretation(t *testing.T) {
	const hdr = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n"
	cases := []struct {
		name     string
		records  string
		wantDiff int
		wantHigh int
	}{
		{
			name: "rnext_eq_marker_same_chr",
			records: "a\t99\tchr1\t100\t30\t5M\t=\t200\t100\tACGTA\tIIIII\n" +
				"a\t147\tchr1\t200\t30\t5M\t=\t100\t-100\tACGTA\tIIIII\n",
			wantDiff: 0, wantHigh: 0,
		},
		{
			name: "rnext_same_name_spelled_out",
			// RNEXT == RNAME by name (not "="): mtid == tid → NOT diff chr.
			records: "b\t99\tchr1\t100\t30\t5M\tchr1\t200\t100\tACGTA\tIIIII\n" +
				"b\t147\tchr1\t200\t30\t5M\tchr1\t100\t-100\tACGTA\tIIIII\n",
			wantDiff: 0, wantHigh: 0,
		},
		{
			name: "rnext_different_name",
			records: "c\t99\tchr1\t100\t30\t5M\tchr2\t200\t0\tACGTA\tIIIII\n" +
				"c\t147\tchr2\t200\t30\t5M\tchr1\t100\t0\tACGTA\tIIIII\n",
			wantDiff: 2, wantHigh: 2,
		},
		{
			name: "rnext_star_with_mate_mapped",
			// FMUNMAP clear (flags 97/145) but RNEXT == "*": mtid == -1,
			// tid >= 0 → diff chr. This is the previously under-counted case.
			records: "d\t97\tchr1\t100\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n" +
				"d\t145\tchr2\t300\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n",
			wantDiff: 2, wantHigh: 2,
		},
		{
			name: "different_name_low_mapq_excluded_from_high",
			records: "e\t99\tchr1\t100\t3\t5M\tchr2\t200\t0\tACGTA\tIIIII\n" +
				"e\t147\tchr2\t200\t3\t5M\tchr1\t100\t0\tACGTA\tIIIII\n",
			wantDiff: 2, wantHigh: 0,
		},
	}
	for _, tc := range cases {
		t.Run(tc.name, func(t *testing.T) {
			c, err := CountFlagstat(strings.NewReader(hdr + tc.records))
			if err != nil {
				t.Fatalf("CountFlagstat: %v", err)
			}
			if c.MateDiffChr[0] != tc.wantDiff {
				t.Errorf("MateDiffChr: got %d, want %d", c.MateDiffChr[0], tc.wantDiff)
			}
			if c.MateDiffChrMapq5[0] != tc.wantHigh {
				t.Errorf("MateDiffChrMapq5: got %d, want %d", c.MateDiffChrMapq5[0], tc.wantHigh)
			}
		})
	}
}

// TestFlagstatMateDiffChrUpstreamParity runs the live upstream `samtools
// flagstat` on the same crafted RNEXT-interpretation fixture and asserts the
// Go port produces byte-identical output. It skips gracefully when a prebuilt
// upstream binary is not available under reference_code/samtools (this is a
// fast, opportunistic check; the deterministic unit test above is the
// regression gate that always runs).
func TestFlagstatMateDiffChrUpstreamParity(t *testing.T) {
	root := mustRepoRoot()
	bin := filepath.Join(root, "reference_code", "samtools", "samtools")
	if !fileExists(bin) {
		t.Skipf("upstream samtools binary not present at %s; skipping live parity", bin)
	}

	const sam = "@HD\tVN:1.6\tSO:coordinate\n" +
		"@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n" +
		// "=" marker (same chr), spelled-out same name, different name,
		// RNEXT="*" with mate mapped, and a low-mapQ different-name pair.
		"a\t99\tchr1\t100\t30\t5M\t=\t200\t100\tACGTA\tIIIII\n" +
		"a\t147\tchr1\t200\t30\t5M\t=\t100\t-100\tACGTA\tIIIII\n" +
		"b\t99\tchr1\t100\t30\t5M\tchr1\t200\t100\tACGTA\tIIIII\n" +
		"b\t147\tchr1\t200\t30\t5M\tchr1\t100\t-100\tACGTA\tIIIII\n" +
		"c\t99\tchr1\t100\t30\t5M\tchr2\t200\t0\tACGTA\tIIIII\n" +
		"c\t147\tchr2\t200\t30\t5M\tchr1\t100\t0\tACGTA\tIIIII\n" +
		"d\t97\tchr1\t100\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n" +
		"d\t145\tchr2\t300\t30\t5M\t*\t0\t0\tACGTA\tIIIII\n" +
		"e\t99\tchr1\t100\t3\t5M\tchr2\t200\t0\tACGTA\tIIIII\n" +
		"e\t147\tchr2\t200\t3\t5M\tchr1\t100\t0\tACGTA\tIIIII\n"

	dir := t.TempDir()
	path := filepath.Join(dir, "diffchr.sam")
	if err := os.WriteFile(path, []byte(sam), 0o644); err != nil {
		t.Fatalf("write fixture: %v", err)
	}

	for _, format := range []string{"default", "json", "tsv"} {
		want, err := exec.Command(bin, "flagstat", "-O", format, path).Output()
		if err != nil {
			t.Fatal(err)
		}
		var got bytes.Buffer
		if err := FlagstatFileFormat(path, &got, 0, format); err != nil {
			t.Fatal(err)
		}
		if !bytes.Equal(got.Bytes(), want) {
			t.Errorf("flagstat %s differs: got %q, want %q", format, got.Bytes(), want)
		}
	}
}

func TestFlagstatBadInput(t *testing.T) {
	bad := "@HD\nshort\trecord\n"
	if _, err := CountFlagstat(strings.NewReader(bad)); err == nil {
		t.Error("expected error for malformed input")
	}
}
