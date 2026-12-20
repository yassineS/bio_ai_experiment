package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func ampliconclipUpstream(t *testing.T) string {
	t.Helper()
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	version, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || !strings.HasPrefix(version, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(version))
	}
	return upstream
}

func TestAmpliconclipUpstream(t *testing.T) {
	upstream := ampliconclipUpstream(t)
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
			name:       "filter before clipping and counting",
			clipped:    "ends\t0\ttoy\t105\t60\t4S12M\t",
			rightCount: "toy\t112\t116\tright\t9\t-\t0\n",
			statsEnd:   "FILTERED: 0\nFAILED: 0\nWRITTEN: 1\n",
			args:       []string{"--hard-clip", "--soft-clip", "--input-fmt-option", "filter=mapq==60", "--input-fmt-option", "nthreads=2", "--write-index"},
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
	checkAmpliconclipWriteIndex(t, buildSamtoolsCLI(t))
}

func TestAmpliconclipWriteIndexUpstream(t *testing.T) {
	checkAmpliconclipWriteIndex(t, ampliconclipUpstream(t))
}

func checkAmpliconclipWriteIndex(t *testing.T, bin string) {
	dir := t.TempDir()
	bed := filepath.Join(dir, "sites.bed")
	if err := os.WriteFile(bed, []byte("toy\t2\t4\n"), 0600); err != nil {
		t.Fatal(err)
	}
	// The forward read moves past the reverse read, which is unaffected
	// because its right end lies outside the interval.
	const header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:toy\tLN:40\n"
	const forward = "q\t0\ttoy\t3\t60\t6M\t*\t0\t0\tACGTAC\t*\n"
	const clipped = "q\t0\ttoy\t5\t60\t2S4M\t*\t0\t0\tACGTAC\t*\n"
	const reverse = "r\t16\ttoy\t4\t60\t6M\t*\t0\t0\tACGTAC\t*\n"
	for _, tc := range []struct{ name, extra string }{{"sorted", ""}, {"reordered", reverse}} {
		for _, ext := range []string{"bam", "cram"} {
			t.Run(tc.name+"/"+ext, func(t *testing.T) {
				dir := t.TempDir()
				input := filepath.Join(dir, "reads.sam")
				if err := os.WriteFile(input, []byte(header+forward+tc.extra), 0600); err != nil {
					t.Fatal(err)
				}
				output := filepath.Join(dir, "clipped."+ext)
				if _, stderr, code := runSam(t, bin, "ampliconclip", "--no-PG", "--tolerance", "0", "-b", bed, "-o", output, "--write-index", input); code != 0 {
					t.Fatalf("ampliconclip: exit %d: %s", code, stderr)
				}
				files, err := os.ReadDir(dir)
				if err != nil || len(files) != 2 {
					t.Fatalf("expected only input and output, got %v, err %v", files, err)
				}
				stdout, stderr, code := runSam(t, bin, "view", "-h", "--no-PG", output)
				want := strings.Replace(header, "SO:coordinate", "SO:unknown", 1) + clipped + tc.extra
				if code != 0 || stdout != want {
					t.Fatalf("view: exit %d, stdout %q, want %q, stderr %q", code, stdout, want, stderr)
				}
			})
		}
	}
}

func TestAmpliconclipErrorsUpstream(t *testing.T) {
	up, ours := ampliconclipUpstream(t), buildSamtoolsCLI(t)
	dir := t.TempDir()
	input := filepath.Join(dir, "input.sam")
	bed := filepath.Join(dir, "sites.bed")
	missing := filepath.Join(dir, "missing", "report")
	writeIndexFixture(t, input, []byte("@HD\tVN:1.6\n@SQ\tSN:toy\tLN:40\nq\t0\ttoy\t3\t60\t6M\t*\t0\t0\tACGTAC\t*\n"))
	writeIndexFixture(t, bed, []byte("toy\t2\t4\n"))
	for _, tc := range []struct {
		name string
		args []string
	}{
		{"usage", nil}, {"short help", []string{"-h"}}, {"long help", []string{"--help"}},
		{"missing bed", []string{"-b", missing, input}},
		{"missing strand", []string{"-b", bed, "--strand", input}},
		{"missing input", []string{"-b", bed, missing}},
		{"missing output directory", []string{"-b", bed, "-o", missing, input}},
		{"missing rejects directory", []string{"-b", bed, "--rejects-file", missing, input}},
		{"invalid input option", []string{"-b", bed, "--input-fmt-option", "unknown=1", input}},
		{"invalid expression", []string{"-b", bed, "--input-fmt-option", "filter=mapq>", input}},
		{"invalid verbosity", []string{"-b", bed, "--verbosity", "bad", input}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			args := append([]string{"ampliconclip", "--no-PG", "-O", "sam"}, tc.args...)
			want, diag, status := runSam(t, up, args...)
			got, msg, code := runSam(t, ours, args...)
			if status != 1 || code != status || diag != msg || got != want {
				t.Fatalf("got %d %q %q, want %d %q %q", code, got, msg, status, want, diag)
			}
		})
	}
	// 1.25 dereferences a failed report stream. Our command returns an
	// ordinary file error, so do not invoke the crashing oracle here.
	for _, flag := range []string{"-f", "--primer-counts"} {
		_, msg, code := runSam(t, ours, "ampliconclip", "--no-PG", "-O", "sam", "-b", bed, flag, missing, input)
		if code != 1 || !strings.Contains(msg, missing) {
			t.Errorf("%s exit %d: %s", flag, code, msg)
		}
	}
}
