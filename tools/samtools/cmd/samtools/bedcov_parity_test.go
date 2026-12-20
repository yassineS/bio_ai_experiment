package main

import (
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestBedcovCLIUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("requires upstream samtools on PATH")
	}
	version, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || strings.SplitN(strings.TrimSpace(version), "+", 2)[0] != "1.25" {
		t.Skipf("requires upstream samtools 1.25, found %q", version)
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	file := func(name string, data []byte) string {
		t.Helper()
		path := filepath.Join(dir, name)
		writeIndexFixture(t, path, data)
		return path
	}
	src := file("reads.sam", []byte(`@HD	VN:1.6	SO:coordinate
@SQ	SN:toy	LN:20
low	0	toy	1	19	4M	*	0	0	ACGT	*
high	2048	toy	2	20	1S2=1X1M	*	0	0	AACGT	*
`))
	bam, cram := filepath.Join(dir, "reads.bam"), filepath.Join(dir, "reads.cram")
	ref := file("ref.fa", []byte(">toy\nACGTACGTACGTACGTACGT\n"))
	csi := filepath.Join(dir, "custom.csi")
	for _, args := range [][]string{
		{"view", "-bo", bam, src},
		{"index", "-c", bam, csi},
		{"faidx", ref},
		{"view", "-Co", cram, "-T", ref, src},
		{"index", cram},
	} {
		if _, msg, code := runSam(t, upstream, args...); code != 0 {
			t.Fatalf("fixture %v: exit %d: %s", args, code, msg)
		}
	}
	indexed := bam + "##idx##" + csi
	t.Run("empty interval has no overlapping records", func(t *testing.T) {
		zero := file("zero.bed", []byte("toy\t2\t2\n"))
		// Upstream counts overlapping CRAM reads here despite the empty
		// interval. The port follows the BAM result for both formats.
		want, stderr, status := runSam(t, upstream, "bedcov", "-c", zero, indexed)
		if status != 0 || stderr != "" || want != "toy\t2\t2\t0\t0\n" {
			t.Fatalf("unexpected BAM oracle: %d %q %s", status, want, stderr)
		}
		for _, path := range []string{indexed, cram} {
			got, msg, status := runSam(t, ours, "bedcov", "-c", "--reference", ref, zero, path)
			if status != 0 || msg != "" || got != want {
				t.Errorf("%s: %d %q %s", path, status, got, msg)
			}
		}
	})
	bed := file("wide.bed.gz", dictGzip(t, "browser position toy:1-8\n# comment\n\ntoy\t0\t8\tname\t1\t+\t0\t8\t0\t1\t8\t0\textra\r\ntoy\t2\t2\n"))
	region := file("region.bed", []byte("toy\t1\t4\n"))
	bad := file("bad.bed", []byte("toy\t0\t2\ntoy\ntoy\tbad\t6\ntoy\t3\t5\n"))
	header := file("header.bed", []byte("#chrom\tfrom\tto\n#chrom\tignored\n"))
	missing := filepath.Join(dir, "missing")
	for _, tc := range []struct {
		name       string
		code       int
		diagnostic string
		args       []string
	}{
		{"inline CSI and wide header", 0, "", []string{"-Hcjd1", bed, indexed}},
		{"lowercase mapping quality", 0, "", []string{"--min-mq=20", "-c", bed, indexed}},
		{"attached quality and mask", 0, "", []string{"-cQ19", "-Gsupplementary", bed, indexed}},
		{"mixed CSI and CRAI", 0, "", []string{"--verbosity", "0", "--reference", ref, "-XHcd0", region, bam, cram, csi, cram + ".crai"}},
		{"format reference", 0, "", []string{"--input-fmt-option", "reference=" + ref, "-cd1", region, cram}},
		{"trailing options", 0, "", []string{region, indexed, "-Q20", "-c"}},
		{"header only", 0, "", []string{"-Hc", header, indexed}},
		{"continue after malformed rows", 2, "Errors in BED line 'toy'", []string{"-H", bad, indexed}},
		{"missing BED", 2, missing, []string{missing, indexed}},
		{"missing second alignment", 2, missing, []string{bed, indexed, missing}},
		{"no default index", 2, bam, []string{bed, bam}},
		{"unknown mask", 1, "BOGUS", []string{"-g", "BOGUS", bed, indexed}},
		{"mask over 12 bits", 1, "4096", []string{"-G", "4096", bed, indexed}},
		{"missing alignment", 1, "Usage", []string{bed}},
		{"decimal prefixes", 0, "", []string{"-Q020", "--max-depth", "100xyz", "-d", "junk", region, indexed}},
		{"mixed input fields", 2, "Errors in BED line", []string{"-H", file("mixed.bed", []byte("toy 0 4xyz\n toy 0 4\ntoy\t+1\t3\n")), indexed}},
		{"empty CRAM query skips filter", 0, "", []string{"-H", "--input-fmt-option", "filter=mapq>", file("empty.bed", []byte("toy\t15\t20\n")), cram}},
		{"nonempty CRAM query evaluates filter", 2, "error reading", []string{"-H", "--input-fmt-option", "filter=mapq>", region, cram}},
		{"invalid input filter", 2, "error reading", []string{"-H", "--input-fmt-option", "filter=mapq>", region, indexed}},
		{"quiet invalid filter", 2, "error reading", []string{"--verbosity", "0", "--input-fmt-option", "filter=mapq>", region, indexed}},
		{"unknown input format option", 1, "Unknown option", []string{"--input-fmt-option", "unknown=5", bed, indexed}},
		{"unsupported global", 1, "Usage", []string{"--threads", "2", bed, indexed}},
		{"invalid verbosity", 1, "Invalid verbosity", []string{"--verbosity", "bad", bed, indexed}},
		{"quiet missing index", 2, "ERROR:", []string{"--verbosity", "0", bed, bam}},
		{"bad BAM index", 2, "ERROR:", []string{"-X", region, bam, bad}},
		{"bad CRAM index", 2, "ERROR:", []string{"-X", region, cram, bad}},
		{"explicit missing index", 2, "ERROR:", []string{"-X", bed, bam, missing}},
		{"write-index accepted", 0, "", []string{"--write-index", "-c", region, indexed}},
		{"missing option value", 1, "-Q", []string{"-Q"}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			args := append([]string{"bedcov"}, tc.args...)
			want, diag, code := runSam(t, upstream, args...)
			if code != tc.code || code == 0 && want == "" || !strings.Contains(diag, tc.diagnostic) {
				t.Fatalf("unexpected oracle result: exit %d stdout %q stderr %q", code, want, diag)
			}
			got, msg, status := runSam(t, ours, args...)
			if status != code || got != want || msg != diag {
				t.Fatalf("exit %d stdout %q stderr %q\nupstream exit %d stdout %q stderr %q", status, got, msg, code, want, diag)
			}
		})
	}
}
