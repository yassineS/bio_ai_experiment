package main

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestReferenceCLIUpstream(t *testing.T) {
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
	sam := []byte("@SQ\tSN:toy\tLN:8\nr\t0\ttoy\t3\t60\t4M\t*\t0\t0\tACGT\t*\tMD:Z:4\n")
	writeIndexFixture(t, filepath.Join(dir, "x.sam"), sam)
	ref := filepath.Join(dir, "ref.fa")
	writeIndexFixture(t, ref, []byte(">toy\nTTACGTAA\n"))
	prepare := func(args ...string) {
		t.Helper()
		cmd := exec.Command(upstream, args...)
		cmd.Dir = dir
		if msg, err := cmd.CombinedOutput(); err != nil {
			t.Fatalf("%v: %v %s", args, err, msg)
		}
	}
	prepare("view", "-bo", "x.bam", "x.sam")
	prepare("index", "x.bam")
	prepare("view", "-Co", "plain.cram", "--output-fmt-option", "no_ref=1", "x.sam")
	prepare("view", "-Co", "x.cram", "-T", "ref.fa", "--output-fmt-option", "embed_ref=1", "x.sam")
	prepare("index", "x.cram")
	if err := os.Remove(ref); err != nil {
		t.Fatal(err)
	}
	cram, err := os.ReadFile(filepath.Join(dir, "x.cram"))
	if err != nil {
		t.Fatal(err)
	}
	const full = ">toy\nNNACGTNN\n"
	const usage = "Usage: samtools reference"
	for _, tc := range []struct {
		name       string
		args       []string
		stdin      []byte
		output     string
		earlier    string
		want       string
		exit       int
		diagnostic string
	}{
		{name: "implicit SAM stdin", stdin: sam, want: full},
		{name: "combined flags on stdin", args: []string{"-q@2", "-"}, stdin: sam, want: full},
		{name: "embedded stdin", args: []string{"-e"}, stdin: cram, want: full},
		{name: "embedded stdin to file", args: []string{"-eq", "--output=out.fa", "-"}, stdin: cram, output: "out.fa", want: full},
		{name: "embedded region", args: []string{"--embedded", "--region=toy:4-5", "--threads", "2", "x.cram"}, want: ">toy:4-5\nCG\n"},
		{name: "attached region and file", args: []string{"-qrtoy:5", "-oout.fa", "x.bam"}, output: "out.fa", want: ">toy:5-8\nGTNN\n"},
		{name: "dash is a file", args: []string{"-o", "-", "x.sam"}, output: "-", want: full},
		{name: "repeated output", args: []string{"-o", "first.fa", "--output", "last.fa", "x.sam"}, output: "last.fa", earlier: "first.fa", want: full},
		{name: "extra path ignored", args: []string{"x.sam", "missing"}, want: full},
		{name: "trailing flags", args: []string{"x.sam", "-q"}, want: full},
		{name: "global flags", args: []string{"--verbosity", "0", "--write-index", "x.bam"}, want: full},
		{name: "empty stdin", exit: 1},
		{name: "invalid stdin", args: []string{"-"}, stdin: []byte("garbage\n"), exit: 1},
		{name: "missing input leaves empty file", args: []string{"-o", "out.fa", "missing"}, output: "out.fa", exit: 1, diagnostic: "missing"},
		{name: "missing directory", args: []string{"-o", "absent/out.fa", "x.sam"}, exit: 1, diagnostic: "absent/out.fa"},
		{name: "unindexed", args: []string{"-r", "toy", "x.sam"}, exit: 1, diagnostic: "load the index"},
		{name: "unknown contig", args: []string{"-r", "unknown", "x.bam"}, exit: 255, diagnostic: "failed to parse region 'unknown'"},
		{name: "reversed region", args: []string{"-r", "toy:2-1", "x.bam"}, exit: 255, diagnostic: "failed to parse region 'toy:2-1'"},
		{name: "no embedded reference", args: []string{"-e", "plain.cram"}, exit: 255, diagnostic: "without embedded reference"},
		{name: "missing input", args: []string{"missing.bam"}, exit: 1, diagnostic: "failed to open file"},
		{name: "quiet missing input", args: []string{"--verbosity", "0", "missing.bam"}, exit: 1, diagnostic: "failed to open file"},
		{name: "missing output directory", args: []string{"-o", "absent/ref.fa", "x.sam"}, exit: 1, diagnostic: "absent/ref.fa"},
		{name: "empty prefix", args: []string{"-r", "toy:1-2", "x.bam"}, want: ">toy\nNN\n"},
		{name: "missing output argument", args: []string{"-o"}, want: usage, diagnostic: "requires an argument"},
		{name: "invalid threads", args: []string{"-@", "bad"}, want: usage, diagnostic: "Invalid threads value."},
		{name: "invalid verbosity", args: []string{"--verbosity", "bad"}, want: usage, diagnostic: "Invalid verbosity value."},
		{name: "unexpected switch value", args: []string{"--quiet=0", "x.sam"}, want: usage, diagnostic: "doesn't allow an argument"},
		{name: "long help", args: []string{"--help"}, want: usage, diagnostic: "unrecognized option"},
		{name: "literal switch as filename", args: []string{"--output", "--quiet=0", "x.sam"}, output: "--quiet=0", want: full},
		{name: "unknown option", args: []string{"--unknown"}, want: usage, diagnostic: "option"},
		{name: "unsupported format", args: []string{"--input-fmt", "sam", "x.sam"}, want: usage},
		{name: "unsupported format option", args: []string{"--input-fmt-option", "no_ref=1", "x.sam"}, want: usage},
		{name: "unsupported reference", args: []string{"--reference", "ref.fa", "x.sam"}, want: usage},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) (string, string) {
				t.Helper()
				cmd := exec.Command(bin, append([]string{"reference"}, tc.args...)...)
				cmd.Dir = dir
				cmd.Stdin = bytes.NewReader(tc.stdin)
				var diag bytes.Buffer
				cmd.Stderr = &diag
				out, err := cmd.Output()
				exit := 0
				if err != nil {
					e, ok := err.(*exec.ExitError)
					if !ok {
						t.Fatal(err)
					}
					exit = e.ExitCode()
				}
				if exit != tc.exit {
					t.Errorf("%s exit %d, want %d (stderr %q)", bin, exit, tc.exit, diag.String())
				}
				if tc.output != "" {
					if len(out) != 0 {
						t.Errorf("%s unexpected stdout %q", bin, out)
					}
					readOutput := func(name string) []byte {
						t.Helper()
						path := filepath.Join(dir, name)
						data, err := os.ReadFile(path)
						if err != nil {
							t.Fatalf("%s: %v", bin, err)
						}
						if err := os.Remove(path); err != nil {
							t.Fatal(err)
						}
						return data
					}
					out = readOutput(tc.output)
					if tc.earlier != "" && len(readOutput(tc.earlier)) != 0 {
						t.Errorf("%s wrote FASTA to first file", bin)
					}
				}
				if tc.diagnostic != "" && !strings.Contains(diag.String(), tc.diagnostic) {
					t.Errorf("%s stderr %q, want %q", bin, diag.String(), tc.diagnostic)
				}
				return string(out), diag.String()
			}
			want, stderr := run(upstream)
			if want != tc.want && !(tc.want == usage && strings.HasPrefix(want, usage)) {
				t.Fatalf("unexpected upstream output %q, want %q", want, tc.want)
			}
			got, diag := run(ours)
			if got != want || diag != stderr {
				t.Errorf("got output %q, stderr %q, upstream output %q, stderr %q", got, diag, want, stderr)
			}
		})
	}
}
