package main

import (
	"bytes"
	"compress/gzip"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestDictUpstream(t *testing.T) {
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
	ref := filepath.Join("references", "reference #.fa")
	if err := os.Mkdir(filepath.Join(dir, filepath.Dir(ref)), 0755); err != nil {
		t.Fatal(err)
	}
	const fasta = ">chr1 description\r\nacg t\tn-1!\r\n>1\nT\n>chrM\nA\n>MT\nC\n>M\nG\n>chrMT\nT\n" +
		">chr\nA\n>CHR1\nC\n>chr1\nTT\n>empty\n"
	const alt = "@HD\tVN:1.0\n\nchr1\t0\nchr1\t1\n1\nMT\r\nchr\t\nchrM trailing space\n"
	writeIndexFixture(t, filepath.Join(dir, ref), []byte(fasta))
	if err := os.Symlink(ref, filepath.Join(dir, "alias.fa")); err != nil {
		t.Fatal(err)
	}
	canonical, err := filepath.EvalSymlinks(filepath.Join(dir, ref))
	if err != nil {
		t.Fatal(err)
	}
	const fastq = "@read1 comment\nact\n+\nIII\n@truncated\nAA\n+\nI\n"
	fixtures := map[string][]byte{
		"reference.gz": dictGzip(t, fasta),
		"ref.alt":      []byte(alt),
		"ref.alt.gz":   dictGzip(t, alt),
		"ignored.alt":  []byte("empty\n"),
		"reads.fastq":  []byte(fastq),
		"invalid.fa":   []byte("no FASTA records here\n"),
	}
	for name, data := range fixtures {
		writeIndexFixture(t, filepath.Join(dir, name), data)
	}

	const header = "@HD\tVN:1.0\tSO:unsorted\n"
	const usage = "samtools dict [options]"
	t.Run("truncated FASTQ preserves complete records and reports failure", func(t *testing.T) {
		// See docs/UPSTREAM_BUGS.md. Upstream silently stops at a bad quality.
		path := filepath.Join(dir, "reads.fastq")
		want, _, code := runSam(t, upstream, "dict", path)
		got, stderr, status := runSam(t, ours, "dict", path)
		if code != 0 || status != 1 || !strings.Contains(stderr, "quality") || got != want || !strings.Contains(got, "SN:read1\tLN:3") || strings.Contains(got, "SN:truncated") {
			t.Fatalf("upstream exit %d, got %d, stdout %q stderr %q", code, status, got, stderr)
		}
	})
	for _, tc := range []struct {
		name       string
		args       []string
		stdin      []byte
		output     string
		contains   string
		absent     string
		diagnostic string
		exit       int
	}{
		{name: "default URI preserves literal path", args: []string{ref}, contains: "UR:file://" + canonical},
		{name: "symlink URI resolves to target", args: []string{"alias.fa"}, contains: "UR:file://" + canonical},
		{name: "short metadata flags", args: []string{"-ai1", "-sSynthetic species", "-uhttps://example.test/reference.fa", "-HA", "alias.fa"}, contains: "AN:1\tUR:https://example.test/reference.fa\tAS:i1\tSP:Synthetic species", absent: "@HD"},
		{name: "long metadata flags", args: []string{"--assembly", "i2", "--species", "Synthetic", "--uri", "urn:reference:toy", "--no-header", "alias.fa"}, contains: "UR:urn:reference:toy\tAS:i2\tSP:Synthetic", absent: "@HD"},
		{name: "explicit empty metadata", args: []string{"-a", "", "-s", "", "-u", "", "alias.fa"}, contains: "\tUR:\tAS:\tSP:\n"},
		{name: "chr and mitochondrial alias collisions", args: []string{"--alias", "alias.fa"}, contains: "\tAN:M,chrMT,MT\t"},
		{name: "alternate loci and aliases", args: []string{"-l", "ref.alt", "-A", "alias.fa"}, contains: "\tAH:*\tAN:1\t"},
		{name: "compressed alternate loci and alternative-name synonym", args: []string{"--no-header", "--alternative-name", "--alt", "ref.alt.gz", "alias.fa"}, contains: "\tAH:*\tAN:1\t", absent: "@HD"},
		{name: "alternate loci read from stdin", args: []string{"--alt", "-", "alias.fa"}, stdin: []byte(alt), contains: "\tAH:*\t", absent: "\tAN:"},
		{name: "last alt file wins", args: []string{"-l", "ignored.alt", "--alt", "ref.alt", "alias.fa"}, contains: "\tAH:*\t", absent: "empty\tLN:0\tM5:d41d8cd98f00b204e9800998ecf8427e\tAH:*"},
		{name: "gzip file", args: []string{"reference.gz"}, contains: "SN:chr1\tLN:8"},
		{name: "explicit FASTA stdin", args: []string{"-"}, stdin: []byte(fasta), contains: "SN:chr1\tLN:8", absent: "\tUR:"},
		{name: "implicit FASTA stdin", stdin: []byte(fasta), contains: "SN:chr1\tLN:8", absent: "\tUR:"},
		{name: "gzip stdin with explicit URI", args: []string{"-u", "urn:gzip", "-"}, stdin: fixtures["reference.gz"], contains: "\tUR:urn:gzip"},
		{name: "empty implicit stdin", stdin: []byte{}, contains: header, absent: "@SQ"},
		{name: "extra positional is ignored", args: []string{"alias.fa", "unknown.fa"}, contains: "SN:chr1\tLN:8"},
		{name: "text without records", args: []string{"invalid.fa"}, contains: header, absent: "@SQ"},
		{name: "valid FASTQ", args: []string{"-"}, stdin: []byte("@read1 comment\nact\n+\nIII\n"), contains: "SN:read1\tLN:3"},
		{name: "short output file", args: []string{"-o", "short.dict", "alias.fa"}, output: "short.dict", contains: header},
		{name: "long output file", args: []string{"--output=long.dict", "-H", "alias.fa"}, output: "long.dict", contains: "@SQ", absent: "@HD"},
		{name: "dash output is literal file", args: []string{"-o", "-", "alias.fa"}, output: "-", contains: header},
		{name: "missing FASTA leaves output absent", args: []string{"-o", "no-ref.dict", "missing.fa"}, output: "no-ref.dict", exit: 1, diagnostic: "Cannot open missing.fa"},
		{name: "missing alt file leaves output absent", args: []string{"-l", "missing.alt", "-o", "no-alt.dict", "alias.fa"}, output: "no-alt.dict", exit: 1, diagnostic: "Cannot open missing.alt"},
		{name: "missing output directory", args: []string{"--output", "absent/failed.dict", "alias.fa"}, output: "absent/failed.dict", exit: 1, diagnostic: "Cannot open absent/failed.dict for writing"},
		{name: "file URI is not an input path", args: []string{"file://alias.fa"}, exit: 1, diagnostic: "Cannot open file://alias.fa"},
		{name: "short help", args: []string{"-h"}, exit: 1, diagnostic: usage},
		{name: "long help", args: []string{"--help"}, exit: 1, diagnostic: usage},
		{name: "question mark help", args: []string{"-?"}, exit: 1, diagnostic: usage},
		{name: "missing option argument", args: []string{"-a"}, exit: 1, diagnostic: usage},
		{name: "unsupported global option", args: []string{"--threads", "2", "alias.fa"}, exit: 1, diagnostic: usage},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) string {
				t.Helper()
				cmd := exec.Command(bin, append([]string{"dict"}, tc.args...)...)
				cmd.Dir = dir
				if tc.stdin != nil {
					cmd.Stdin = bytes.NewReader(tc.stdin)
				}
				var buf bytes.Buffer
				cmd.Stderr = &buf
				stdout, err := cmd.Output()
				exit := 0
				if err != nil {
					e, ok := err.(*exec.ExitError)
					if !ok {
						t.Fatal(err)
					}
					exit = e.ExitCode()
				}
				if exit != tc.exit {
					t.Errorf("%s exit %d, want %d (stdout %q, stderr %q)", bin, exit, tc.exit, stdout, buf.String())
				}
				if tc.diagnostic == "" && buf.Len() != 0 || tc.diagnostic != "" && !strings.Contains(buf.String(), tc.diagnostic) {
					t.Errorf("%s stderr %q, want diagnostic %q", bin, buf.String(), tc.diagnostic)
				}
				dict := stdout
				if tc.output != "" {
					if len(stdout) != 0 {
						t.Errorf("%s stdout %q, want empty stdout with -o", bin, stdout)
					}
					path := filepath.Join(dir, tc.output)
					dict, err = os.ReadFile(path)
					if err == nil {
						if err := os.Remove(path); err != nil {
							t.Fatal(err)
						}
					}
					if tc.exit == 0 && err != nil || tc.exit != 0 && !os.IsNotExist(err) {
						t.Errorf("%s output file %q: unexpected read result %v", bin, tc.output, err)
					}
				}
				if tc.contains != "" && !bytes.Contains(dict, []byte(tc.contains)) {
					t.Errorf("%s output %q, want %q", bin, dict, tc.contains)
				}
				if tc.absent != "" && bytes.Contains(dict, []byte(tc.absent)) {
					t.Errorf("%s output contains unexpected text %q", bin, tc.absent)
				}
				return string(dict)
			}
			want, got := run(upstream), run(ours)
			if got != want {
				t.Errorf("dictionary differs from upstream: got %q, want %q", got, want)
			}
		})
	}
}

func dictGzip(t *testing.T, data string) []byte {
	t.Helper()
	var buf bytes.Buffer
	z := gzip.NewWriter(&buf)
	if _, err := z.Write([]byte(data)); err != nil {
		t.Fatal(err)
	}
	if err := z.Close(); err != nil {
		t.Fatal(err)
	}
	return buf.Bytes()
}
