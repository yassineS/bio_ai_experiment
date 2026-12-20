package main

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestIdxstatsUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("requires upstream samtools on PATH")
	}
	version, stderr, code := runSam(t, upstream, "--version-only")
	if code != 0 || strings.SplitN(strings.TrimSpace(version), "+", 2)[0] != "1.25" {
		t.Skipf("requires upstream samtools 1.25, got exit %d, version %q, stderr %q", code, version, stderr)
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	fixtures := indexFixtures(t, upstream)
	fixtures["missing-eof.bam"] = fixtures["reads.bam"][:len(fixtures["reads.bam"])-28]
	const header = "@SQ\tSN:toy\tLN:32\n"
	fixtures["unmapped.sam"] = []byte(header + "a\t0\ttoy\t3\t60\t*\t*\t0\t0\tA\t*\nb\t0\ttoy\t0\t60\t1M\t*\t0\t0\tA\t*\n")
	fixtures["invalid.sam"] = []byte(header + "r\t0\ttoy\t3\t60\t2M\t*\t0\t0\tA\t*\n")
	fixtures["filter.sam"] = []byte(header +
		"low\t0\ttoy\t2\t10\t4M\t*\t0\t0\tCGTA\tIIII\n" +
		"high\t0\ttoy\t11\t60\t4M\t*\t0\t0\tGTAC\tIIII\n" +
		"placed\t4\ttoy\t20\t0\t*\t*\t0\t0\tGTAC\tIIII\n" +
		"unplaced\t4\t*\t0\t0\t*\t*\t0\t0\tGTAC\tIIII\n")
	for name, data := range fixtures {
		writeIndexFixture(t, filepath.Join(dir, name), data)
	}
	ref := filepath.Join(dir, "toy.fa")
	writeIndexFixture(t, ref, []byte(">toy\n"+strings.Repeat("ACGT", 8)+"\n"))
	externalCRAM := filepath.Join(dir, "external-reference.cram")
	cmd := exec.Command(upstream, "view", "-CT", ref, "--output-fmt-option", "embed_ref=0",
		"-o", externalCRAM, filepath.Join(dir, "plain.sam"))
	if output, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("preparing external-reference CRAM: %v (%s)", err, output)
	}
	filterSAM := filepath.Join(dir, "filter.sam")
	for _, args := range [][]string{
		{"view", "-b", "-o", filepath.Join(dir, "filter.bam"), filterSAM},
		{"view", "-b", "-o", filepath.Join(dir, "filter-indexed.bam"), filterSAM},
		{"index", filepath.Join(dir, "filter-indexed.bam")},
		{"view", "-CT", ref, "--output-fmt-option", "embed_ref=0", "-o", filepath.Join(dir, "filter.cram"), filterSAM},
	} {
		if _, stderr, code := runSam(t, upstream, args...); code != 0 {
			t.Fatalf("preparing filter fixture with %v: exit %d, stderr %q", args, code, stderr)
		}
	}
	if err := os.Remove(ref); err != nil {
		t.Fatal(err)
	}
	t.Setenv("REF_PATH", filepath.Join(dir, "missing-reference"))
	t.Setenv("REF_CACHE", filepath.Join(dir, "missing-cache"))

	writeIndexFixture(t, filepath.Join(dir, "indexed.bam"), fixtures["reads.bam"])
	writeIndexFixture(t, filepath.Join(dir, "custom.bam"), fixtures["reads.bam"])
	// A zero-read adjacent BAI lets the custom-index cases distinguish
	// selecting the explicit index from loading the adjacent one.
	emptyBAM := filepath.Join(dir, "empty.bam")
	cmd = exec.Command(upstream, "view", "-bH", "-o", emptyBAM, filepath.Join(dir, "reads.bam"))
	if output, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("preparing empty BAM: %v (%s)", err, output)
	}
	for _, args := range [][]string{
		{filepath.Join(dir, "indexed.bam")},
		{"-o", filepath.Join(dir, "custom.bam.bai"), emptyBAM},
		{"-o", filepath.Join(dir, "explicit.bai"), filepath.Join(dir, "reads.bam")},
		{"-c", "-o", filepath.Join(dir, "explicit.csi"), filepath.Join(dir, "reads.bam")},
	} {
		if _, stderr, code := runSam(t, upstream, append([]string{"index"}, args...)...); code != 0 {
			t.Fatalf("preparing index: exit %d, stderr %q", code, stderr)
		}
	}
	noncontiguous := strings.Replace(string(fixtures["plain.sam"]), "\nfirst\t",
		"\n@SQ\tSN:other\tLN:32\nfirst\t", 1)
	noncontiguous = strings.Replace(noncontiguous, "\nsecond\t",
		"\nother-read\t0\tother\t3\t60\t4M\t*\t0\t0\tGTAC\tIIII\nsecond\t", 1)
	writeIndexFixture(t, filepath.Join(dir, "noncontiguous.sam"), []byte(noncontiguous))
	cmd = exec.Command(upstream, "view", "-b", "-o", filepath.Join(dir, "noncontiguous.bam"), filepath.Join(dir, "noncontiguous.sam"))
	if output, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("preparing noncontiguous BAM: %v (%s)", err, output)
	}
	bam := fixtures["reads.bam"]
	// Remove the 28-byte BGZF EOF marker and one byte of the final data block.
	writeIndexFixture(t, filepath.Join(dir, "truncated.bam"), bam[:len(bam)-29])

	const counts = "toy\t32\t2\t0\n*\t0\t0\t0\n"
	const mixedCounts = "toy\t32\t2\t1\n*\t0\t0\t1\n"
	const unmappedCounts = "toy\t32\t0\t1\n*\t0\t0\t1\n"
	const oneMappedCount = "toy\t32\t1\t0\n*\t0\t0\t0\n"
	const zeroCounts = "toy\t32\t0\t0\n*\t0\t0\t0\n"
	const usage = "Usage: samtools idxstats"
	const fallback = "reverting to slow method"
	for _, tc := range []struct {
		name       string
		args       []string
		stdin      string
		wantOutput string
		diagnostic string
		wantExit   int
	}{
		{name: "missing BGZF terminator", args: []string{"-@2", "missing-eof.bam"}, wantOutput: counts, diagnostic: "EOF marker is absent"},
		{name: "missing CIGAR and position", diagnostic: "treated as unmapped", args: []string{"unmapped.sam"}, wantOutput: "toy\t32\t0\t1\n*\t0\t0\t1\n"},
		{name: "inconsistent CIGAR", diagnostic: "failed to process", args: []string{"invalid.sam"}, wantExit: 1},
		{name: "negative long arguments", diagnostic: "Using alignment file", args: []string{"--threads", "-1", "--verbosity", "-1", "indexed.bam"}, wantOutput: counts},
		{name: "invalid explicit reference", args: []string{"--input-fmt-option", "reference=absent.fa", "filter.cram"}, wantExit: 1, diagnostic: "failed to open"},
		{name: "empty expression", args: []string{"--input-fmt-option", "filter=", "filter.sam"}, wantExit: 1, diagnostic: "failed to process"},
		{name: "adjacent BAI", args: []string{"indexed.bam"}, wantOutput: counts},
		{name: "threaded unindexed BAM", args: []string{"--threads", "2", "reads.bam"}, wantOutput: counts, diagnostic: fallback},
		{name: "threaded BAM stdin", args: []string{"-@2", "-"}, stdin: "reads.bam", wantOutput: counts, diagnostic: fallback},
		{name: "plain SAM stdin", args: []string{"-"}, stdin: "plain.sam", wantOutput: counts},
		{name: "CRAM stdin", args: []string{"-"}, stdin: "reads.cram", wantOutput: counts},
		{name: "custom BAI", args: []string{"-X", "custom.bam", "explicit.bai"}, wantOutput: counts},
		{name: "custom CSI", args: []string{"-X", "custom.bam", "explicit.csi"}, wantOutput: counts},
		{name: "missing custom index", args: []string{"-X", "reads.bam", "missing.csi"}, wantOutput: counts, diagnostic: fallback},
		{name: "plain SAM file", args: []string{"plain.sam"}, wantOutput: counts},
		{name: "BGZF SAM file", args: []string{"reads.sam.gz"}, wantOutput: counts},
		{name: "ordinary gzip SAM file", args: []string{"ordinary.sam.gz"}, wantOutput: counts},
		{name: "unindexed CRAM file", args: []string{"reads.cram"}, wantOutput: counts},
		{name: "CRAM without external reference", args: []string{"external-reference.cram"}, wantOutput: counts},
		{name: "CRAM with format option", args: []string{"--input-fmt-option", "ignore_md5=1", "reads.cram"}, wantOutput: counts},
		{name: "indexed BAM ignores flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "filter-indexed.bam"}, wantOutput: mixedCounts},
		{name: "BAM scan applies flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "filter.bam"}, wantOutput: unmappedCounts, diagnostic: fallback},
		{name: "SAM scan applies flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "filter.sam"}, wantOutput: unmappedCounts},
		{name: "CRAM scan applies flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "filter.cram"}, wantOutput: unmappedCounts},
		{name: "SAM scan uses stored MAPQ", args: []string{"--input-fmt-option", "filter=mapq>=40", "filter.sam"}, wantOutput: oneMappedCount},
		// Upstream reads only reference IDs and flags for CRAM idxstats. Its
		// reader supplies MAPQ 40 for mapped reads and 0 for unmapped reads.
		{name: "CRAM scan includes mapped reads at MAPQ 40", args: []string{"--input-fmt-option", "filter=mapq>=40", "filter.cram"}, wantOutput: counts},
		{name: "CRAM scan excludes mapped reads above MAPQ 40", args: []string{"--input-fmt-option", "filter=mapq>=41", "filter.cram"}, wantOutput: zeroCounts},
		{name: "CRAM scan selects unmapped reads by MAPQ", args: []string{"--input-fmt-option", "filter=mapq==0", "filter.cram"}, wantOutput: unmappedCounts},
		{name: "repeated CRAM format options", args: []string{"--input-fmt-option", "no_ref=1", "--input-fmt-option", "nthreads=2", "filter.cram"}, wantOutput: mixedCounts},
		{name: "descending positions on one reference", args: []string{"unsorted.sam.gz"}, wantOutput: counts},
		{name: "noncontiguous SAM", args: []string{"noncontiguous.sam"}, wantExit: 1, diagnostic: "file is not position sorted"},
		{name: "noncontiguous BAM", args: []string{"noncontiguous.bam"}, wantExit: 1, diagnostic: "file is not position sorted"},
		{name: "truncated BAM", args: []string{"truncated.bam"}, wantExit: 1, diagnostic: "failed to process"},
		{name: "missing alignment", args: []string{"missing.bam"}, wantExit: 1, diagnostic: "failed to open"},
		{name: "extra argument", args: []string{"reads.bam", "extra"}, wantExit: 1, diagnostic: usage},
		{name: "missing custom index argument", args: []string{"-X", "reads.bam"}, wantExit: 1, diagnostic: usage},
		{name: "extra argument with custom index", args: []string{"-X", "reads.bam", "explicit.csi", "extra"}, wantExit: 1, diagnostic: usage},
		{name: "invalid thread count", args: []string{"--threads", "3.5", "reads.bam"}, wantExit: 1, diagnostic: "Invalid threads value."},
		{name: "invalid format option", args: []string{"--input-fmt-option", "unknown=1", "reads.bam"}, wantExit: 1, diagnostic: "Unknown option 'unknown'"},
		{name: "hexadecimal required fields", args: []string{"--input-fmt-option", "required_fields=0x06", "filter.cram"}, wantExit: 1, diagnostic: "Unrecognised suffix 'x06'"},
		{name: "no arguments"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) string {
				t.Helper()
				cmd := exec.Command(bin, append([]string{"idxstats"}, tc.args...)...)
				cmd.Dir = dir
				var buf bytes.Buffer
				cmd.Stderr = &buf
				if tc.stdin != "" {
					cmd.Stdin = bytes.NewReader(fixtures[tc.stdin])
				}
				stdout, err := cmd.Output()
				exit := 0
				if err != nil {
					if e, ok := err.(*exec.ExitError); ok {
						exit = e.ExitCode()
					} else {
						t.Fatal(err)
					}
				}
				stderr := buf.String()
				if exit != tc.wantExit {
					t.Fatalf("%s exit %d, want %d (stdout %q, stderr %q)", bin, exit, tc.wantExit, stdout, stderr)
				}
				quiet := tc.diagnostic == ""
				if quiet && stderr != "" || !quiet && !strings.Contains(stderr, tc.diagnostic) {
					t.Errorf("%s stderr %q, want diagnostic %q", bin, stderr, tc.diagnostic)
				}
				if len(tc.args) == 0 {
					if !strings.HasPrefix(string(stdout), usage) {
						t.Errorf("%s stdout %q, want usage", bin, stdout)
					}
				} else if string(stdout) != tc.wantOutput {
					t.Errorf("%s stdout %q, want %q", bin, stdout, tc.wantOutput)
				}
				return string(stdout)
			}
			want, got := run(upstream), run(ours)
			if got != want {
				t.Errorf("stdout differs from upstream: got %q, want %q", got, want)
			}
		})
	}
}
