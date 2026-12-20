package main

import (
	"bytes"
	"compress/gzip"
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
)

func TestIndexUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("requires upstream samtools on PATH")
	}
	version, stderr, code := runSam(t, upstream, "--version-only")
	if code != 0 || strings.SplitN(strings.TrimSpace(version), "+", 2)[0] != "1.25" {
		t.Skipf("requires upstream samtools 1.25, got exit %d, version %q, stderr %q", code, version, stderr)
	}
	ours := buildSamtoolsCLI(t)
	fixtures := indexFixtures(t, upstream)

	type index struct {
		input string
		path  string
	}
	for _, tc := range []struct {
		name    string
		args    []string
		indexes []index
		fail    bool
	}{
		{
			name:    "positional output",
			args:    []string{"reads.bam", "custom.bai"},
			indexes: []index{{"reads.bam", "custom.bai"}},
		},
		{
			name:    "output option with threads",
			args:    []string{"-@2", "--output", "custom.csi", "-c", "reads.bam"},
			indexes: []index{{"reads.bam", "custom.csi"}},
		},
		{
			name:    "stdout",
			args:    []string{"-o", "-", "reads.bam"},
			indexes: []index{{"reads.bam", "-"}},
		},
		{
			name:    "min shift selects CSI",
			args:    []string{"-b", "--min-shift", "10", "reads.bam"},
			indexes: []index{{"reads.bam", "reads.bam.csi"}},
		},
		{
			name:    "BAI overrides min shift",
			args:    []string{"-m10", "-b", "reads.bam"},
			indexes: []index{{"reads.bam", "reads.bam.bai"}},
		},
		{
			name:    "zero min shift selects BAI",
			args:    []string{"-c", "-m0", "reads.bam"},
			indexes: []index{{"reads.bam", "reads.bam.bai"}},
		},
		{
			name:    "BGZF SAM CSI with custom path",
			args:    []string{"-c", "reads.sam.gz", "custom.csi"},
			indexes: []index{{"reads.sam.gz", "custom.csi"}},
		},
		{
			name:    "CRAM ignores CSI selection",
			args:    []string{"-c", "reads.cram"},
			indexes: []index{{"reads.cram", "reads.cram.crai"}},
		},
		{
			name:    "batch with single custom output",
			args:    []string{"-M", "-o", "custom.bai", "reads.bam"},
			indexes: []index{{"reads.bam", "custom.bai"}},
		},
		{
			name: "mixed batch",
			args: []string{"-M", "reads.bam", "reads.sam.gz", "reads.cram"},
			indexes: []index{
				{"reads.bam", "reads.bam.bai"},
				{"reads.sam.gz", "reads.sam.gz.bai"},
				{"reads.cram", "reads.cram.crai"},
			},
		},
		{
			name: "multiple inputs without batch",
			args: []string{"reads.bam", "reads.sam.gz", "reads.cram"},
			fail: true,
		},
		{
			name: "batch with shared output",
			args: []string{"-M", "-o", "shared.bai", "reads.bam", "reads.cram"},
			fail: true,
		},
		{
			name: "positional and option output",
			args: []string{"-o", "custom.bai", "reads.bam", "other.bai"},
			fail: true,
		},
		{
			name:    "batch stops at missing input",
			args:    []string{"-M", "reads.bam", "missing.bam", "reads.cram"},
			indexes: []index{{"reads.bam", "reads.bam.bai"}},
			fail:    true,
		},
		{name: "plain SAM", args: []string{"plain.sam"}, fail: true},
		{name: "ordinary gzip SAM", args: []string{"ordinary.sam.gz"}, fail: true},
		{name: "unsorted BGZF SAM", args: []string{"unsorted.sam.gz"}, fail: true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) []string {
				t.Helper()
				dir := t.TempDir()
				var expectedFiles []string
				for name, data := range fixtures {
					writeIndexFixture(t, filepath.Join(dir, name), data)
					expectedFiles = append(expectedFiles, name)
				}
				cmd := exec.Command(bin, append([]string{"index"}, tc.args...)...)
				cmd.Dir = dir
				var stderr bytes.Buffer
				cmd.Stderr = &stderr
				stdout, err := cmd.Output()
				if tc.fail {
					exit, ok := err.(*exec.ExitError)
					if !ok || exit.ExitCode() != 1 || stderr.Len() == 0 {
						t.Fatalf("%s index %v: want exit 1 with a diagnostic, got %v (%s)", bin, tc.args, err, &stderr)
					}
				} else if err != nil {
					t.Fatalf("%s index %v: %v (%s)", bin, tc.args, err, &stderr)
				}

				indexes := slices.Clone(tc.indexes)
				for i, idx := range indexes {
					if idx.path == "-" {
						indexes[i].path = "stdout.bai"
						writeIndexFixture(t, filepath.Join(dir, indexes[i].path), stdout)
						stdout = nil
					}
					expectedFiles = append(expectedFiles, indexes[i].path)
				}
				if len(stdout) != 0 {
					t.Errorf("%s index unexpectedly wrote %d bytes to stdout", bin, len(stdout))
				}
				entries, err := os.ReadDir(dir)
				if err != nil {
					t.Fatal(err)
				}
				var files []string
				for _, entry := range entries {
					files = append(files, entry.Name())
				}
				slices.Sort(expectedFiles)
				if !slices.Equal(files, expectedFiles) {
					t.Fatalf("%s index left files %v, want %v", bin, files, expectedFiles)
				}

				var queries []string
				for _, idx := range indexes {
					for _, q := range []struct{ region, name string }{{"toy:2-2", "first"}, {"toy:11-11", "second"}, {"toy:25-25", ""}} {
						out, errOut, status := runSam(t, upstream, "view", "-X", filepath.Join(dir, idx.input), filepath.Join(dir, idx.path), q.region)
						name, _, _ := strings.Cut(out, "\t")
						if status != 0 || name != q.name || strings.Count(out, "\n") > 1 {
							t.Fatalf("upstream query of %s index %s at %s: exit %d, stdout %q, stderr %q, want read name %q", bin, idx.path, q.region, status, out, errOut, q.name)
						}
						queries = append(queries, out)
					}
				}
				return queries
			}
			want, got := run(upstream), run(ours)
			if !slices.Equal(got, want) {
				t.Errorf("upstream returned %q using our index, want %q", got, want)
			}
		})
	}
}

func indexFixtures(t *testing.T, upstream string) map[string][]byte {
	t.Helper()
	const header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:toy\tLN:32\n"
	const first = "first\t0\ttoy\t2\t60\t4M\t*\t0\t0\tCGTA\tIIII\n"
	const second = "second\t0\ttoy\t11\t60\t4M\t*\t0\t0\tGTAC\tIIII\n"
	const sam = header + first + second
	dir := t.TempDir()
	ref := filepath.Join(dir, "toy.fa")
	writeIndexFixture(t, ref, []byte(">toy\n"+strings.Repeat("ACGT", 8)+"\n"))
	binary := func(args ...string) []byte {
		t.Helper()
		viewArgs := append([]string{"view"}, args...)
		cmd := exec.Command(upstream, append(viewArgs, "-")...)
		cmd.Stdin = strings.NewReader(sam)
		data, err := cmd.Output()
		if err != nil {
			t.Fatalf("prepare fixture with samtools view %v: %v", args, err)
		}
		return data
	}
	bgzipped := func(a, b string) []byte {
		t.Helper()
		var buf bytes.Buffer
		writer := bgzf.NewWriter(&buf)
		if _, err := writer.Write([]byte(header + a)); err != nil {
			t.Fatal(err)
		}
		// Put the records in different BGZF blocks to test virtual offsets.
		if err := writer.Flush(); err != nil {
			t.Fatal(err)
		}
		if _, err := writer.Write([]byte(b)); err != nil {
			t.Fatal(err)
		}
		if err := writer.Close(); err != nil {
			t.Fatal(err)
		}
		return buf.Bytes()
	}
	var gzipped bytes.Buffer
	z := gzip.NewWriter(&gzipped)
	if _, err := z.Write([]byte(sam)); err != nil {
		t.Fatal(err)
	}
	if err := z.Close(); err != nil {
		t.Fatal(err)
	}
	return map[string][]byte{
		"reads.bam":       binary("-b"),
		"reads.cram":      binary("-CT", ref, "--output-fmt-option", "embed_ref=1"),
		"reads.sam.gz":    bgzipped(first, second),
		"unsorted.sam.gz": bgzipped(second, first),
		"plain.sam":       []byte(sam),
		"ordinary.sam.gz": gzipped.Bytes(),
	}
}

func writeIndexFixture(t *testing.T, path string, data []byte) {
	t.Helper()
	if err := os.WriteFile(path, data, 0600); err != nil {
		t.Fatal(err)
	}
}

func TestIndexUsageUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("requires samtools")
	}
	version, _, _ := runSam(t, upstream, "--version-only")
	if !strings.HasPrefix(version, "1.25") {
		t.Skip("usage snapshot requires samtools 1.25")
	}
	ours := buildSamtoolsCLI(t)
	for _, opts := range [][]string{nil, {"-m", "bad"}, {"-@", "3.5"}, {"-m", "0x10"}, {"--no-such-flag"}, {"--input-fmt", "bam"}, {"--input-fmt-option", "ignore_md5"}, {"--output-fmt", "bam"}, {"--output-fmt-option", "level=1"}, {"--reference", "ref"}, {"--write-index"}, {"--verbosity", "2"}} {
		args := append([]string{"index"}, opts...)
		wantOut, wantErr, want := runSam(t, upstream, args...)
		out, diag, code := runSam(t, ours, args...)
		if code != want || out != wantOut || !strings.HasSuffix(wantErr, diag) || (wantErr != "" && diag == "") {
			t.Errorf("%v: code %d want %d; stdout %q, stderr %q, upstream %q", args, code, want, out, diag, wantErr)
		}
	}
}
