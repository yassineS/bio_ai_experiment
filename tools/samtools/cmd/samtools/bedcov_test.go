package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestBedcovUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	version, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || !strings.HasPrefix(version, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(version))
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	file := func(name, data string) string {
		t.Helper()
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	const header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n@SQ\tSN:chr2\tLN:200\n"
	makeBAM := func(name, reads string) string {
		t.Helper()
		src := file(name+".sam", header+reads)
		path := filepath.Join(dir, name+".bam")
		for _, args := range [][]string{{"view", "-b", "-o", path, src}, {"index", path}} {
			if _, msg, code := runSam(t, upstream, args...); code != 0 {
				t.Fatalf("fixture %v: exit %d: %s", args, code, msg)
			}
		}
		return path
	}
	// Multiple reads at the same start exercise the pileup admission limit.
	a := makeBAM("a", `deletion	0	chr1	5	60	3M2D3M	*	0	0	AAAAAA	IIIIII
splice	16	chr1	5	50	2M5N4M	*	0	0	CCCCCC	IIIIII
insertion	0	chr1	5	10	2M1I3M	*	0	0	GGGGGG	IIIIII
dup	1024	chr1	6	60	4M	*	0	0	ACTG	IIII
qc	512	chr1	8	60	4M	*	0	0	ACTG	IIII
secondary	256	chr1	10	60	4M	*	0	0	ACTG	IIII
later	0	chr1	12	60	4M	*	0	0	TATA	IIII
`)
	b := makeBAM("b", `other	0	chr1	9	40	6M	*	0	0	ATCGAT	IIIIII
next	0	chr2	4	45	4M	*	0	0	AGCT	IIII
`)
	intervals := "chr1\t4\t15\twhole\nchr1\t7\t9\tgap\nchr2\t1\t20\tsecond\nchr1\t0\t8\tleft\nchr1\t70\t80\tempty\n"
	bed := file("regions.bed", intervals)
	named := file("named.bed", "track name=demo\n#chrom\tstart\tend\tlabel\n"+intervals)
	bad := file("bad.bed", "unknown\t1\t2\nchr1\t12\t10\n"+intervals)
	// A separate copy has no default index, so -X must honor the supplied path.
	data, err := os.ReadFile(b)
	if err != nil {
		t.Fatal(err)
	}
	custom := file("custom.bam", string(data))
	for _, tc := range []struct {
		name string
		code int
		args []string
	}{
		{"default", 0, []string{bed, a}},
		{"skip_gaps", 0, []string{"-j", "-c", bed, a}},
		{"depth_and_counts", 0, []string{"-H", "-d", "2", "-c", bed, a, b}},
		{"depth_zero", 0, []string{"-d", "0", bed, b, a}},
		{"limit", 0, []string{"--max-depth", "1", "-c", bed, a}},
		{"threshold_over_limit", 0, []string{"--max-depth", "1", "-d", "3", bed, a}},
		{"mapping_quality", 0, []string{"--min-MQ", "50", "-c", bed, a}},
		{"flag_masks", 0, []string{"-g", "DUP,QCFAIL", "-G", "REVERSE", "-Q", "20", bed, a}},
		{"flag_order", 0, []string{"-G", "0x10", "-g", "0x110", bed, a}},
		{"named_header", 0, []string{"-H", "-c", named, b}},
		{"invalid_intervals", 2, []string{bad, a}},
		{"missing_index", 2, []string{"-X", bed, b, custom + ".missing"}},
		{"custom_indexes", 0, []string{"-X", "-H", "-d", "1", "-c", bed, a, custom, a + ".bai", b + ".bai"}},
		{"odd_paths", 1, []string{"-X", bed, a}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			args := append([]string{"bedcov"}, tc.args...)
			want, upErr, expected := runSam(t, upstream, args...)
			if expected != tc.code || expected == 0 && want == "" {
				t.Fatalf("unexpected oracle result: status=%d stdout=%q stderr=%q", expected, want, upErr)
			}
			got, msg, code := runSam(t, ours, args...)
			if code != expected || got != want {
				t.Fatalf("%v: exit %d, want %d\nstdout %q\nwant   %q\nstderr %s", args, code, expected, got, want, msg)
			}
		})
	}
}
