package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestAmpliconclipUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	version, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || !strings.HasPrefix(version, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(version))
	}

	dir := t.TempDir()
	writeFixture := func(name, contents string) string {
		t.Helper()
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(contents), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	// BED reference order and coordinate order within toy are intentionally
	// different from the header and from each other.
	bed := writeFixture("sites.bed", `# Synthetic intervals
extra	8	11	unused	0	+
toy	112	116	right	9	-
toy	100	104	left	3	+
`)
	input := writeFixture("reads.sam", `@HD	VN:1.6	SO:coordinate
@SQ	SN:toy	LN:200
@SQ	SN:extra	LN:200
@SQ	SN:unlisted	LN:200
ends	0	toy	101	60	16M	*	0	0	AACCGGTTAACCGGTT	ABCDEFGHIJKLMNOP	ZZ:Z:retained	NM:i:1	MD:Z:15A0	OA:Z:toy,100,+,16M,60,1;
short	0	toy	101	55	5M	*	0	0	ACGTA	ABCDE	NM:i:0	MD:Z:5
left	0	toy	102	45	2S9M	*	0	0	GGACGTACGTA	ABCDEFGHIJK	NM:i:0	MD:Z:9
right	16	toy	107	50	10M	*	0	0	ACGTACGTAC	ABCDEFGHIJ	NM:i:0	MD:Z:10
prefailed	512	toy	108	20	4M	*	0	0	GGTT	ABCD
unmatched	0	toy	151	35	6M	*	0	0	ACGTAC	ABCDEF
other	0	unlisted	12	35	6M	*	0	0	ACGTAC	ABCDEF
unmapped	4	*	0	0	*	*	0	0	ACGT	ABCD
`)
	type results struct {
		output, rejected, counts, stats string
	}
	tests := []struct {
		name, clipped, rejected, rightCount, statsEnd string
		args                                          []string
	}{
		{
			name:       "strand-aware soft clips",
			clipped:    "ends\t0\ttoy\t105\t60\t4S12M\t",
			rightCount: "toy\t112\t116\tright\t9\t-\t1\n",
			statsEnd:   "FILTERED: 0\nFAILED: 0\nWRITTEN: 8\n",
			args:       []string{"--soft-clip"},
		},
		{
			name:       "two-ended hard clips",
			clipped:    "ends\t0\ttoy\t105\t60\t4H8M4H\t*\t0\t0\tGGTTAACC\tEFGHIJKL\t",
			rightCount: "toy\t112\t116\tright\t9\t-\t2\n",
			statsEnd:   "FILTERED: 0\nFAILED: 0\nWRITTEN: 8\n",
			args:       []string{"--hard-clip", "--both-ends", "--keep-tag"},
		},
		{
			name:       "filtered rejects and failure counts",
			clipped:    "ends\t0\ttoy\t105\t60\t4S8M4S\t",
			rejected:   "short\t512\ttoy\t105\t55\t4S1M\t",
			rightCount: "toy\t112\t116\tright\t9\t-\t2\n",
			statsEnd:   "FILTERED: 5\nFAILED: 2\nWRITTEN: 3\n",
			args: []string{
				"--soft-clip", "--both-ends", "--clipped", "--fail",
				"--fail-len", "2", "--filter-len", "2", "--no-excluded",
			},
		},
	}
	ours := buildSamtoolsCLI(t)
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			run := func(bin string) results {
				t.Helper()
				outputDir := t.TempDir()
				out := filepath.Join(outputDir, "out.sam")
				reject := filepath.Join(outputDir, "reject.sam")
				counts := filepath.Join(outputDir, "counts.tsv")
				stats := filepath.Join(outputDir, "stats.txt")
				args := []string{
					"ampliconclip", "--no-PG", "-b", bed, "-O", "SAM", "-o", out,
					"-f", stats, "--rejects-file", reject, "--primer-counts", counts,
					"--strand", "--tolerance", "0", "--original",
				}
				args = append(args, tt.args...)
				stdout, stderr, code := runSam(t, bin, append(args, input)...)
				if code != 0 || stdout != "" || stderr != "" {
					t.Fatalf("%s: exit %d, stdout %q, stderr %q", bin, code, stdout, stderr)
				}
				read := func(path string) string {
					t.Helper()
					data, err := os.ReadFile(path)
					if err != nil {
						t.Fatal(err)
					}
					return string(data)
				}
				command, report, ok := strings.Cut(read(stats), "\n")
				// The command line contains binary and sidecar paths that differ
				// across calls. Compare every line reporting a statistic.
				if !ok || !strings.HasPrefix(command, "COMMAND: ") || !strings.Contains(command, " ampliconclip ") {
					t.Fatalf("unexpected statistics command line %q", command)
				}
				return results{output: read(out), rejected: read(reject), counts: read(counts), stats: report}
			}
			want := run(upstream)
			if !strings.Contains(want.output, "\n"+tt.clipped) ||
				!strings.Contains(want.output, "OA:Z:toy,100,+,16M,60,1;ends,101,+,16M,60,1;") {
				t.Fatalf("fixture did not exercise clipping and --original:\n%s", want.output)
			}
			if tt.rejected != "" && !strings.Contains(want.rejected, "\n"+tt.rejected) {
				t.Fatalf("fixture did not exercise length-based rejection:\n%s", want.rejected)
			}
			if !strings.Contains(want.counts, tt.rightCount) || !strings.HasSuffix(want.stats, tt.statsEnd) {
				t.Fatalf("unexpected upstream counts or statistics:\n%s\n%s", want.counts, want.stats)
			}
			got := run(ours)
			for _, diff := range []struct{ name, got, want string }{
				{"clipped SAM", got.output, want.output},
				{"rejected SAM", got.rejected, want.rejected},
				{"primer counts", got.counts, want.counts},
				{"statistics", got.stats, want.stats},
			} {
				if diff.got != diff.want {
					t.Errorf("%s differs:\ngot:\n%s\nwant:\n%s", diff.name, diff.got, diff.want)
				}
			}
		})
	}
}

func TestAmpliconclipWriteIndex(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	sam := filepath.Join(dir, "reads.sam")
	bed := filepath.Join(dir, "sites.bed")
	if err := os.WriteFile(sam, []byte("@SQ\tSN:toy\tLN:40\nq\t0\ttoy\t3\t60\t6M\t*\t0\t0\tACGTAC\t*\n"), 0600); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(bed, []byte("toy\t2\t4\n"), 0600); err != nil {
		t.Fatal(err)
	}
	for _, ext := range []string{"bam", "cram"} {
		t.Run(ext, func(t *testing.T) {
			output := filepath.Join(dir, "clipped."+ext)
			stats := filepath.Join(dir, "stats.txt")
			if _, stderr, code := runSam(t, bin, "ampliconclip", "-b", bed, "-o", output, "-f", stats, "--write-index", sam); code != 0 {
				t.Fatalf("ampliconclip: exit %d: %s", code, stderr)
			}
			indexExt := ".csi"
			if ext == "cram" {
				indexExt = ".crai"
			}
			if fi, err := os.Stat(output + indexExt); err != nil || fi.Size() == 0 {
				t.Fatalf("missing or empty %s index: %v", ext, err)
			}
			stdout, stderr, code := runSam(t, bin, "view", output, "toy:5-8")
			if code != 0 || stderr != "" || !strings.Contains(stdout, "q\t0\ttoy\t5\t60\t2S4M\t") {
				t.Fatalf("indexed query: exit %d, stdout %q, stderr %q", code, stdout, stderr)
			}
		})
	}
}
