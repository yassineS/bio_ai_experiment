package main

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestCRAMSizeCLIUpstream(t *testing.T) {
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
	cram := fixtures["reads.cram"]
	fixtures["no-eof.cram"] = cram[:len(cram)-38]
	fixtures["partial-eof.cram"] = cram[:len(cram)-1]
	fixtures["partial-block.cram"] = cram[:len(cram)-39]
	fixtures["trailing-bytes.cram"] = append(bytes.Clone(cram), []byte("garbage")...)
	fixtures["invalid"] = []byte("not an alignment\n")
	fixtures["empty"] = nil
	headerOnly := exec.Command(upstream, "view", "-C", "--output-fmt-option", "no_ref=1", "-")
	headerOnly.Stdin = strings.NewReader("@HD\tVN:1.6\n@SQ\tSN:toy\tLN:32\n")
	fixtures["header.cram"], err = headerOnly.Output()
	if err != nil {
		t.Fatal(err)
	}
	for name, data := range fixtures {
		writeIndexFixture(t, filepath.Join(dir, name), data)
	}

	const usage = "Usage: samtools cram_size"
	const totals = "Total file size"
	const blocks = "Content_ID"
	const encodings = "Container encodings"
	const decoding = "Failed in decoding CRAM file"
	for _, tc := range []struct {
		name        string
		args        []string
		stdin       string
		output      string
		earlier     string
		contains    string
		absent      string
		diagnostic  string
		exit        int
		outputFails bool
	}{
		{name: "implicit stdin", stdin: "reads.cram", contains: totals},
		{name: "explicit stdin with combined flags", args: []string{"-ve", "-"}, stdin: "reads.cram", contains: encodings},
		{name: "empty implicit stdin", stdin: "empty", exit: 1},
		{name: "invalid explicit stdin", args: []string{"-"}, stdin: "invalid", exit: 1},
		{name: "long flags to stdout", args: []string{"--encodings", "--verbose", "reads.cram"}, contains: encodings},
		{name: "repeated flags", args: []string{"-evv", "-e", "reads.cram"}, contains: encodings},
		{name: "long output file from stdin", args: []string{"--output=long.size", "--encodings", "-"}, stdin: "reads.cram", output: "long.size", contains: encodings},
		{name: "short output flag without space", args: []string{"-oshort.size", "reads.cram"}, output: "short.size", contains: totals},
		{name: "dash output is a literal file", args: []string{"-o", "-", "reads.cram"}, output: "-", contains: totals},
		{name: "repeated output files", args: []string{"-o", "first.size", "--output", "last.size", "reads.cram"}, output: "last.size", earlier: "first.size", contains: totals},
		{name: "missing output directory", args: []string{"-o", "absent/missing.size", "reads.cram"}, output: "absent/missing.size", exit: 1, diagnostic: "absent/missing.size", outputFails: true},
		{name: "missing file", args: []string{"missing.cram"}, exit: 1, diagnostic: "failed to open file 'missing.cram'"},
		{name: "missing file leaves empty output", args: []string{"-o", "missing.size", "missing.cram"}, output: "missing.size", exit: 1, diagnostic: "failed to open file 'missing.cram'"},
		{name: "header only", args: []string{"header.cram"}, exit: 1, diagnostic: decoding, absent: totals},
		{name: "empty file", args: []string{"empty"}, exit: 1},
		{name: "arbitrary text", args: []string{"invalid"}, exit: 1},
		{name: "BAM is not CRAM", args: []string{"-ve", "reads.bam"}, exit: 1, diagnostic: "Input is not a CRAM file"},
		{name: "SAM is not CRAM", args: []string{"plain.sam"}, exit: 1, diagnostic: "Input is not a CRAM file"},
		{name: "no EOF marker", args: []string{"no-eof.cram"}, diagnostic: "EOF marker is absent", contains: totals},
		{name: "no EOF marker over stdin", args: []string{"-"}, stdin: "no-eof.cram", diagnostic: "EOF marker is absent", contains: totals},
		{name: "negative verbosity", args: []string{"--verbosity", "-1", "no-eof.cram"}, diagnostic: "EOF marker is absent", contains: totals},
		{name: "error level only", args: []string{"--verbosity", "2", "no-eof.cram"}, contains: totals},
		{name: "quiet no EOF marker", args: []string{"--verbosity", "0", "no-eof.cram"}, contains: totals},
		{name: "incomplete EOF marker", args: []string{"partial-eof.cram"}, exit: 1, diagnostic: decoding, contains: blocks, absent: totals},
		{name: "incomplete data block", args: []string{"-ve", "partial-block.cram"}, exit: 1, diagnostic: decoding, contains: encodings, absent: totals},
		{name: "trailing bytes after EOF", args: []string{"trailing-bytes.cram"}, contains: totals},
		{name: "extra input paths are ignored", args: []string{"reads.cram", "missing.cram"}, contains: totals},
		{name: "hidden write-index option", args: []string{"--write-index", "reads.cram"}, contains: totals},
		{name: "format filter does not change the report", args: []string{"--input-fmt-option", "filter=flag.unmap", "reads.cram"}, contains: "Number of sequences                    2"},
		{name: "repeated input format options", args: []string{"--input-fmt-option", "no_ref=1", "--input-fmt-option", "nthreads=2", "reads.cram"}, contains: totals},
		{name: "invalid input format option", args: []string{"--input-fmt-option", "unknown=1", "reads.cram"}, diagnostic: "Unknown option 'unknown'", contains: usage},
		{name: "invalid hexadecimal required fields", args: []string{"--input-fmt-option", "required_fields=0x06", "reads.cram"}, diagnostic: "Unrecognised suffix 'x06'", contains: usage},
		{name: "invalid verbosity", args: []string{"--verbosity", "bad", "reads.cram"}, diagnostic: "Invalid verbosity value.", contains: usage},
		{name: "missing output argument", args: []string{"-o"}, diagnostic: "option requires an argument", contains: usage},
		{name: "unsupported threads option", args: []string{"--threads", "2", "reads.cram"}, contains: usage},
		{name: "unsupported input format", args: []string{"--input-fmt", "cram", "reads.cram"}, contains: usage},
		{name: "unsupported output format option", args: []string{"--output-fmt-option", "level=1", "reads.cram"}, contains: usage},
		{name: "unsupported reference option", args: []string{"--reference", "ref.fa", "reads.cram"}, contains: usage},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) string {
				t.Helper()
				cmd := exec.Command(bin, append([]string{"cram-size"}, tc.args...)...)
				cmd.Dir = dir
				if tc.stdin != "" {
					cmd.Stdin = bytes.NewReader(fixtures[tc.stdin])
				}
				var buf bytes.Buffer
				cmd.Stderr = &buf
				report, err := cmd.Output()
				exit := 0
				if err != nil {
					e, ok := err.(*exec.ExitError)
					if !ok {
						t.Fatal(err)
					}
					exit = e.ExitCode()
				}
				if exit != tc.exit {
					t.Errorf("%s exit %d, want %d (stdout %q, stderr %q)", bin, exit, tc.exit, report, buf.String())
				}
				if tc.diagnostic == "" && buf.Len() != 0 || tc.diagnostic != "" && !strings.Contains(buf.String(), tc.diagnostic) {
					t.Errorf("%s stderr %q, want diagnostic %q", bin, buf.String(), tc.diagnostic)
				}
				if tc.earlier != "" {
					path := filepath.Join(dir, tc.earlier)
					data, err := os.ReadFile(path)
					if err != nil || len(data) != 0 {
						t.Errorf("%s earlier output file %q should be empty, got %q (%v)", bin, tc.earlier, data, err)
					}
					if err == nil {
						if err := os.Remove(path); err != nil {
							t.Fatal(err)
						}
					}
				}
				if tc.output != "" {
					if len(report) != 0 {
						t.Errorf("%s stdout %q, want empty stdout with -o", bin, report)
					}
					path := filepath.Join(dir, tc.output)
					report, err = os.ReadFile(path)
					if tc.outputFails && !os.IsNotExist(err) || !tc.outputFails && err != nil {
						t.Errorf("%s report file %q: unexpected read result %v", bin, tc.output, err)
					}
					if err == nil {
						if err := os.Remove(path); err != nil {
							t.Fatal(err)
						}
					}
				}
				if tc.contains != "" && !bytes.Contains(report, []byte(tc.contains)) {
					t.Errorf("%s report %q, want %q", bin, report, tc.contains)
				}
				if tc.absent != "" && bytes.Contains(report, []byte(tc.absent)) {
					t.Errorf("%s report contains unexpected text %q", bin, tc.absent)
				}
				return string(report)
			}
			want, got := run(upstream), run(ours)
			if got != want {
				t.Errorf("report differs from upstream: got %q, want %q", got, want)
			}
		})
	}

	t.Run("help", func(t *testing.T) {
		for _, flag := range []string{"-h", "--help"} {
			t.Run(flag, func(t *testing.T) {
				want, upstreamErr, code := runSam(t, upstream, "cram-size", flag)
				if code != 0 || !strings.Contains(want, usage) || !strings.Contains(upstreamErr, "option") {
					t.Fatalf("upstream help: exit %d, stdout %q, stderr %q", code, want, upstreamErr)
				}
				got, oursErr, code := runSam(t, ours, "cram-size", flag)
				if code != 0 || !strings.Contains(got+oursErr, "Usage") {
					t.Errorf("help: exit %d, stdout %q, stderr %q", code, got, oursErr)
				}
			})
		}
	})
}

func TestCRAMSizeProtectInput(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	path, alias := filepath.Join(dir, "input"), filepath.Join(dir, "alias")
	const original = "do not truncate"
	if err := os.WriteFile(path, []byte(original), 0600); err != nil {
		t.Fatal(err)
	}
	if err := os.Link(path, alias); err != nil {
		t.Fatal(err)
	}
	for _, name := range []string{path, "-"} {
		f, err := os.Open(path)
		if err != nil {
			t.Fatal(err)
		}
		cmd := exec.Command(bin, "cram-size", "-o", alias, name)
		cmd.Stdin = f
		msg, err := cmd.CombinedOutput()
		f.Close()
		if err == nil || !bytes.Contains(msg, []byte("refusing to overwrite")) {
			t.Fatalf("%s: %v %s", name, err, msg)
		}
		if got, err := os.ReadFile(path); err != nil || string(got) != original {
			t.Fatalf("input %q: %v", got, err)
		}
	}
}

func TestCRAMSizeTruncatedDefinition(t *testing.T) {
	cmd := exec.Command(buildSamtoolsCLI(t), "cram-size", "-")
	cmd.Stdin = bytes.NewReader(append([]byte("CRAM\x03\x01"), make([]byte, 18)...))
	msg, err := cmd.CombinedOutput()
	if err == nil || !bytes.Contains(msg, []byte("truncated file definition")) {
		t.Fatalf("expected a truncated CRAM header error, got %v %s", err, msg)
	}
}
