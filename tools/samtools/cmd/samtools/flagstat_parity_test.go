package main

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestFlagstatUpstream(t *testing.T) {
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
	fixtures := flagstatFixtures(t, upstream, dir)
	t.Setenv("REF_PATH", filepath.Join(dir, "missing-reference"))
	t.Setenv("REF_CACHE", filepath.Join(dir, "missing-cache"))

	const usage = "Usage: samtools flagstat"
	const text = "6 + 2 in total"
	const tsv = "6\t2\ttotal"
	const json = "{\n"
	for _, tc := range []struct {
		name       string
		args       []string
		stdin      string
		prefix     string
		diagnostic string
		wantExit   int
	}{
		{name: "legacy CRAM", args: []string{"-@2", "-Otsv", "legacy.cram"}, prefix: tsv},
		{name: "CRAM with multiple references per slice", args: []string{"-@2", "-Ojson", "multi.cram"}, prefix: json},
		{name: "CRAM with several slices", args: []string{"-@2", "slices.cram"}, prefix: text},
		{name: "CRAM without reference encoding", args: []string{"--input-fmt-option", "filter=mapq>=40", "noref.cram"}, prefix: "2 + 1 in total"},
		{name: "SAM mate alias", args: []string{"aliases.sam"}, prefix: "2 + 0 in total", diagnostic: "zero coordinate"},
		{name: "text", args: []string{"stats.bam"}, prefix: text},
		{name: "short output format", args: []string{"-O", "tsv", "stats.bam"}, prefix: tsv},
		{name: "long output format", args: []string{"--output-fmt=json", "stats.bam"}, prefix: json},
		{name: "uppercase TSV", args: []string{"-OTSV", "stats.bam"}, prefix: tsv},
		{name: "uppercase JSON", args: []string{"-OJSON", "stats.bam"}, prefix: json},
		{name: "mixed case falls back to text", args: []string{"-O", "Json", "stats.bam"}, prefix: text},
		{name: "unknown output format falls back to text", args: []string{"-O", "bogus", "stats.bam"}, prefix: text},
		{name: "output format suffix falls back to text", args: []string{"-O", "json,level=1", "stats.bam"}, prefix: text},
		{name: "last output format wins", args: []string{"-Ojson", "-Otsv", "stats.bam"}, prefix: tsv},
		{name: "output option after input", args: []string{"stats.bam", "--output-fmt", "json"}, prefix: json},
		{name: "short threads", args: []string{"-@2", "-Otsv", "stats.bam"}, prefix: tsv},
		{name: "long threads", args: []string{"--threads", "2", "stats.bam"}, prefix: text},
		{name: "negative threads", args: []string{"--threads", "-1", "stats.bam"}, prefix: text},
		{name: "hidden write-index option", args: []string{"--write-index", "stats.bam"}, prefix: text},
		{name: "threaded BAM stdin", args: []string{"-@2", "-Ojson", "-"}, stdin: "stats.bam", prefix: json},
		{name: "SAM stdin", args: []string{"-"}, stdin: "stats.sam", prefix: text},
		{name: "CRAM stdin without reference", args: []string{"-Otsv", "-"}, stdin: "stats.cram", prefix: tsv},
		{name: "CRAM without reference", args: []string{"--threads", "2", "stats.cram"}, prefix: text},
		{name: "header-only text", args: []string{"empty.sam"}, prefix: "0 + 0 in total"},
		{name: "header-only TSV", args: []string{"-Otsv", "empty.sam"}, prefix: "0\t0\ttotal"},
		{name: "header-only JSON", args: []string{"-Ojson", "empty.sam"}, prefix: json},
		{name: "BAM flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "stats.bam"}, prefix: "1 + 1 in total"},
		{name: "SAM flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "stats.sam"}, prefix: "1 + 1 in total"},
		{name: "CRAM flag filter", args: []string{"--input-fmt-option", "filter=flag.unmap", "stats.cram"}, prefix: "1 + 1 in total"},
		{name: "CRAM retains stored MAPQ for filters", args: []string{"--input-fmt-option", "filter=mapq>=40", "stats.cram"}, prefix: "2 + 1 in total"},
		{name: "last filter wins", args: []string{"--input-fmt-option", "filter=flag.unmap", "--input-fmt-option", "filter=mapq>=40", "stats.bam"}, prefix: "2 + 1 in total"},
		{name: "repeated CRAM format options", args: []string{"--input-fmt-option", "no_ref=1", "--input-fmt-option", "nthreads=2", "stats.cram"}, prefix: text},
		{name: "BAM missing EOF marker", args: []string{"no-eof.bam"}, prefix: text, diagnostic: "EOF marker is absent"},
		{name: "quiet BAM missing EOF marker", args: []string{"--verbosity", "0", "no-eof.bam"}, prefix: text},
		{name: "no arguments", prefix: usage},
		{name: "extra argument", args: []string{"stats.bam", "extra"}, wantExit: 1, diagnostic: usage},
		{name: "missing format argument", args: []string{"-O"}, wantExit: 1, diagnostic: "option requires an argument"},
		{name: "invalid threads", args: []string{"--threads", "3.5", "stats.bam"}, wantExit: 1, diagnostic: "Invalid threads value."},
		{name: "invalid verbosity", args: []string{"--verbosity", "3.5", "stats.bam"}, wantExit: 1, diagnostic: "Invalid verbosity value."},
		{name: "unknown input format option", args: []string{"--input-fmt-option", "unknown=1", "stats.bam"}, wantExit: 1, diagnostic: "Unknown option 'unknown'"},
		{name: "hexadecimal required fields", args: []string{"--input-fmt-option", "required_fields=0x06", "stats.bam"}, wantExit: 1, diagnostic: "Unrecognised suffix 'x06'"},
		{name: "invalid filter", args: []string{"--input-fmt-option", "filter=mapq%", "stats.bam"}, wantExit: 1, diagnostic: "Couldn't process filter expression"},
		{name: "missing input", args: []string{"missing.bam"}, wantExit: 1, diagnostic: "Cannot open input file"},
		{name: "invalid header", args: []string{"invalid.sam"}, wantExit: 1, diagnostic: "Failed to read header"},
		{name: "truncated BAM", args: []string{"truncated.bam"}, wantExit: 1, diagnostic: "error reading from"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) string {
				t.Helper()
				cmd := exec.Command(bin, append([]string{"flagstat"}, tc.args...)...)
				cmd.Dir = dir
				if tc.stdin != "" {
					cmd.Stdin = bytes.NewReader(fixtures[tc.stdin])
				}
				var buf bytes.Buffer
				cmd.Stderr = &buf
				out, err := cmd.Output()
				exit := 0
				if err != nil {
					if e, ok := err.(*exec.ExitError); ok {
						exit = e.ExitCode()
					} else {
						t.Fatal(err)
					}
				}
				if exit != tc.wantExit {
					t.Fatalf("%s exit %d, want %d (stdout %q, stderr %q)", bin, exit, tc.wantExit, out, buf.String())
				}
				if tc.diagnostic == "" && buf.Len() != 0 || tc.diagnostic != "" && !strings.Contains(buf.String(), tc.diagnostic) {
					t.Errorf("%s stderr %q, want diagnostic %q", bin, buf.String(), tc.diagnostic)
				}
				if !bytes.HasPrefix(out, []byte(tc.prefix)) {
					t.Errorf("%s stdout %q, want prefix %q", bin, out, tc.prefix)
				}
				return string(out)
			}
			want, got := run(upstream), run(ours)
			if got != want {
				t.Errorf("stdout differs from upstream: got %q, want %q", got, want)
			}
		})
	}

	t.Run("unsupported global options", func(t *testing.T) {
		for _, options := range [][]string{
			{"--input-fmt", "bam"},
			{"--output-fmt-option", "level=1"},
			{"--reference", "toy.fa"},
			{"--no-PG"},
			{"-T", "toy.fa"},
			{"-X"},
			{"-o", filepath.Join(dir, "stats.txt")},
		} {
			t.Run(options[0], func(t *testing.T) {
				args := append([]string{"flagstat"}, options...)
				args = append(args, filepath.Join(dir, "stats.bam"))
				for _, bin := range []string{upstream, ours} {
					out, stderr, code := runSam(t, bin, args...)
					if code != 1 || out != "" || !strings.Contains(stderr, usage) {
						t.Errorf("%s: exit %d, stdout %q, stderr %q; want exit 1 with usage on stderr", bin, code, out, stderr)
					}
				}
			})
		}
	})
	for _, name := range []string{"stats.bam.bai", "stats.bam.csi", "stats.txt"} {
		if _, err := os.Stat(filepath.Join(dir, name)); !os.IsNotExist(err) {
			t.Errorf("unexpected output file %s (stat error %v)", name, err)
		}
	}
}

func flagstatFixtures(t *testing.T, upstream, dir string) map[string][]byte {
	t.Helper()
	const header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:toy\tLN:32\n@SQ\tSN:other\tLN:32\n"
	sam := header +
		"cross\t65\ttoy\t2\t3\t4M\tother\t11\t0\tCGTA\tIIII\n" +
		"dup\t1024\ttoy\t3\t60\t4M\t*\t0\t0\tGTAC\tIIII\n" +
		"qc\t512\ttoy\t5\t60\t4M\t*\t0\t0\tACGT\tIIII\n" +
		"secondary\t256\ttoy\t6\t10\t4M\t*\t0\t0\tCGTA\tIIII\n" +
		"supplementary\t2048\ttoy\t7\t10\t4M\t*\t0\t0\tGTAC\tIIII\n" +
		"cross\t129\tother\t11\t60\t4M\ttoy\t2\t0\tGTAC\tIIII\n" +
		"unplaced\t4\t*\t0\t0\t*\t*\t0\t0\tGTAC\tIIII\n" +
		"qc-unplaced\t516\t*\t0\t0\t*\t*\t0\t0\tGTAC\tIIII\n"
	ref := filepath.Join(dir, "toy.fa")
	sequence := strings.Repeat("ACGT", 8)
	writeIndexFixture(t, ref, []byte(">toy\n"+sequence+"\n>other\n"+sequence+"\n"))
	encode := func(args ...string) []byte {
		t.Helper()
		cmd := exec.Command(upstream, append(append([]string{"view"}, args...), "-")...)
		cmd.Stdin = strings.NewReader(sam)
		out, err := cmd.Output()
		if err != nil {
			t.Fatalf("preparing alignment fixture with %v: %v", args, err)
		}
		return out
	}
	bam := encode("-b")
	cram := encode("-CT", ref, "--output-fmt-option", "embed_ref=0")
	legacy := encode("-T", ref, "-O", "cram,version=2.1")
	multi := encode("-T", ref, "-O", "cram,version=3.1,multi_seq_per_slice=1")
	slices := encode("-T", ref, "-O", "cram,version=3.0,seqs_per_slice=2,slices_per_container=3")
	noref := encode("-T", ref, "-O", "cram,no_ref=1")
	if err := os.Remove(ref); err != nil {
		t.Fatal(err)
	}
	fixtures := map[string][]byte{
		"legacy.cram":   legacy,
		"multi.cram":    multi,
		"slices.cram":   slices,
		"noref.cram":    noref,
		"aliases.sam":   []byte("@SQ\tSN:toy\tLN:32\tAN:alias\nr\t65\ttoy\t2\t10\t1M\talias\t3\t0\tC\tI\ns\t65\ttoy\t2\t10\t1M\t=\t0\t0\tC\tI\n"),
		"stats.sam":     []byte(sam),
		"stats.bam":     bam,
		"stats.cram":    cram,
		"empty.sam":     []byte(header),
		"invalid.sam":   []byte("invalid\n"),
		"no-eof.bam":    bam[:len(bam)-28],
		"truncated.bam": bam[:len(bam)-29],
	}
	for name, data := range fixtures {
		writeIndexFixture(t, filepath.Join(dir, name), data)
	}
	return fixtures
}
