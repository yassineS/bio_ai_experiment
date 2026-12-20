package main

import (
	"bytes"
	"encoding/binary"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
)

func TestQuickcheckUpstream(t *testing.T) {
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
	fixtures := quickcheckFixtures(t, upstream, dir)
	t.Setenv("REF_PATH", filepath.Join(dir, "missing-reference"))
	t.Setenv("REF_CACHE", filepath.Join(dir, "missing-cache"))

	mixed := []string{"reads.bam", "invalid", "missing.bam", "plain.sam", "unmapped-no-eof.bam"}
	const mixedFailures = "invalid\nmissing.bam\nunmapped-no-eof.bam\n"
	const usage = "Usage: samtools quickcheck"
	const missingEOF = "was missing EOF block"
	const noTargets = "had no targets in header"
	const badHeader = "caused an error whilst reading its header"
	const notSequence = "was not identified as sequence data"
	const badInput = "could not be opened for reading"
	t.Run("truncated CRAM reports decoding failure", func(t *testing.T) {
		// The file exists. Do not reproduce htslib's stale errno at -vvvv.
		for _, bin := range []string{upstream, ours} {
			out, stderr, status := runSam(t, bin, "quickcheck", "-vvvv", filepath.Join(dir, "short.cram"))
			if status != 2 || !strings.HasSuffix(out, "short.cram\n") || !strings.Contains(stderr, "could not be opened for reading.") {
				t.Fatalf("%s: exit %d, stdout %q stderr %q", bin, status, out, stderr)
			}
			if bin == ours && !strings.Contains(stderr, "unexpected EOF") {
				t.Errorf("missing truncation diagnostic: %s", stderr)
			}
		}
	})
	for _, tc := range []struct {
		name         string
		args         []string
		stdin        string
		redirected   bool
		stdout       string
		stdoutPrefix string
		stderr       string
		exit         int
	}{
		{name: "incomplete gzip header", args: []string{"short.gz"}, exit: 4, stderr: notSequence},
		{name: "truncated first block", args: []string{"-vvvv", "short.bam"}, exit: 56, stdout: "short.bam\n", stderr: "Failed to read BGZF block"},
		{name: "truncated second block", args: []string{"-vvv", "second.bam"}, exit: 16, stdout: "second.bam\n", stderr: missingEOF},
		{name: "invalid target diagnostics", args: []string{"-vvvv", "bad-header.sam", "dup.sam"}, exit: 8, stdout: "bad-header.sam\ndup.sam\n", stderr: "Duplicate entry"},
		{name: "valid alignment formats", args: []string{"plain.sam", "ordinary.sam.gz", "reads.sam.gz", "reads.bam", "reads.cram"}},
		{name: "valid verbose", args: []string{"-v", "reads.bam"}},
		{name: "only headers are checked", args: []string{"invalid-body.sam"}},
		{name: "missing", args: []string{"missing.bam"}, stderr: badInput, exit: 2},
		{name: "invalid file", args: []string{"invalid"}, stderr: notSequence, exit: 4},
		{name: "empty file", args: []string{"empty"}, stderr: notSequence, exit: 4},
		{name: "invalid SAM header", args: []string{"bad-header.sam"}, stderr: badHeader, exit: 8},
		{name: "invalid BAM header", args: []string{"bad-header.bam"}, stderr: badHeader, exit: 8},
		{name: "unmapped SAM without targets", args: []string{"unmapped.sam"}, stderr: noTargets, exit: 8},
		{name: "unmapped BAM without targets", args: []string{"unmapped.bam"}, stderr: noTargets, exit: 8},
		{name: "allow unmapped input", args: []string{"-u", "unmapped.sam", "unmapped.bam"}},
		{name: "allowing no targets still requires valid header", args: []string{"-u", "bad-header.sam"}, stderr: badHeader, exit: 8},
		{name: "BAM missing EOF", args: []string{"bam-no-eof.bam"}, stderr: missingEOF, exit: 16},
		{name: "CRAM missing EOF", args: []string{"cram-no-eof.cram"}, stderr: missingEOF, exit: 16},
		{name: "BGZF SAM missing EOF", args: []string{"sam-no-eof.sam.gz"}, stderr: missingEOF, exit: 16},
		{name: "two errors in one file", args: []string{"-v", "unmapped-no-eof.bam"}, stdout: "unmapped-no-eof.bam\n", stderr: missingEOF, exit: 24},
		{name: "allowing no targets still requires EOF", args: []string{"-vu", "unmapped-no-eof.bam"}, stdout: "unmapped-no-eof.bam\n", stderr: missingEOF, exit: 16},
		{name: "mixed files", args: append([]string{"-v"}, mixed...), stdout: mixedFailures, stderr: missingEOF, exit: 30},
		{name: "quiet mixed files", args: append([]string{"-q"}, mixed...), exit: 30},
		{name: "quiet verbose lists only failures", args: append([]string{"-qv"}, mixed...), stdout: mixedFailures, exit: 30},
		{name: "quiet level two restores warnings", args: append([]string{"-qvv"}, mixed...), stdout: mixedFailures, stderr: "verbosity set to 2", exit: 30},
		{name: "repeated verbosity", args: []string{"-v", "-v", "missing.bam"}, stdout: "missing.bam\n", stderr: "verbosity set to 2", exit: 2},
		{name: "level three traces file checks", args: []string{"-vvv", "reads.bam", "reads.cram", "plain.sam", "ordinary.sam.gz", "reads.sam.gz"}, stderr: "checking reads.bam"},
		{name: "level four enables HTS diagnostics", args: []string{"-vvvv", "missing.bam"}, stdout: "missing.bam\n", stderr: "[E::hts_open_format]", exit: 2},
		{name: "SAM stdin", args: []string{"-"}, stdin: "plain.sam"},
		{name: "CRAM stdin", args: []string{"-"}, stdin: "reads.cram"},
		{name: "BAM pipe stdin does not require EOF", args: []string{"-vvv", "-"}, stdin: "bam-no-eof.bam", stderr: "as it is not seekable"},
		{name: "BAM redirected stdin requires EOF", args: []string{"-vvv", "-"}, stdin: "bam-no-eof.bam", redirected: true, stdout: "-\n", stderr: missingEOF, exit: 16},
		{name: "empty stdin", args: []string{"-v", "-"}, stdin: "empty", stdout: "-\n", stderr: notSequence, exit: 4},
		{name: "no input arguments", stdoutPrefix: usage, exit: 1},
		{name: "options without input", args: []string{"-q"}, stdoutPrefix: usage, exit: 1},
		{name: "unknown option", args: []string{"-z"}, stderr: usage, exit: 1},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) (string, string) {
				t.Helper()
				cmd := exec.Command(bin, append([]string{"quickcheck"}, tc.args...)...)
				cmd.Dir = dir
				if tc.redirected {
					f, err := os.Open(filepath.Join(dir, tc.stdin))
					if err != nil {
						t.Fatal(err)
					}
					defer f.Close()
					cmd.Stdin = f
				} else if tc.stdin != "" {
					cmd.Stdin = bytes.NewReader(fixtures[tc.stdin])
				}
				var buf bytes.Buffer
				cmd.Stderr = &buf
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
					t.Errorf("%s exit %d, want %d (stdout %q, stderr %q)", bin, exit, tc.exit, out, buf.String())
				}
				if tc.stdoutPrefix != "" {
					if !strings.HasPrefix(string(out), tc.stdoutPrefix) {
						t.Errorf("%s stdout %q, want prefix %q", bin, out, tc.stdoutPrefix)
					}
				} else if string(out) != tc.stdout {
					t.Errorf("%s stdout %q, want %q", bin, out, tc.stdout)
				}
				stderr := buf.String()
				if tc.stderr == "" && stderr != "" || tc.stderr != "" && !strings.Contains(stderr, tc.stderr) {
					t.Errorf("%s stderr %q, want diagnostic %q", bin, stderr, tc.stderr)
				}
				return string(out), stderr
			}
			wantOut, wantErr := run(upstream)
			gotOut, gotErr := run(ours)
			if gotOut != wantOut {
				t.Errorf("stdout differs from upstream: got %q, want %q", gotOut, wantOut)
			}
			// Unknown-option messages come from the host C library's getopt.
			if tc.stderr != usage && gotErr != wantErr {
				t.Errorf("stderr differs from upstream: got %q, want %q", gotErr, wantErr)
			}
		})
	}
}

func quickcheckFixtures(t *testing.T, upstream, dir string) map[string][]byte {
	t.Helper()
	fixtures := indexFixtures(t, upstream)
	bam := fixtures["reads.bam"]
	end := int(binary.LittleEndian.Uint16(bam[16:18])) + 1
	fixtures["short.cram"] = fixtures["reads.cram"][:70]
	fixtures["short.gz"] = bam[:10]
	fixtures["short.bam"] = bam[:end-1]
	fixtures["second.bam"] = bam[:end+1]
	fixtures["dup.sam"] = []byte("@SQ\tSN:toy\tLN:32\n@SQ\tSN:toy\tLN:32\n")
	fixtures["empty"] = nil
	fixtures["invalid"] = []byte("not an alignment\n")
	fixtures["bad-header.sam"] = []byte("@SQ\tSN:toy\n")
	fixtures["invalid-body.sam"] = []byte("@HD\tVN:1.6\n@SQ\tSN:toy\tLN:32\ninvalid alignment\n")
	fixtures["unmapped.sam"] = []byte("@HD\tVN:1.6\nu\t4\t*\t0\t0\t*\t*\t0\t0\tGTAC\tIIII\n")
	cmd := exec.Command(upstream, "view", "-b", "-")
	cmd.Stdin = bytes.NewReader(fixtures["unmapped.sam"])
	unmapped, err := cmd.Output()
	if err != nil {
		t.Fatalf("preparing unmapped BAM: %v", err)
	}
	fixtures["unmapped.bam"] = unmapped

	var malformed bytes.Buffer
	w := bgzf.NewWriter(&malformed)
	// The BAM magic identifies the format before the invalid header length.
	if _, err := w.Write([]byte("BAM\x01\xff\xff\xff\xff")); err != nil {
		t.Fatal(err)
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	fixtures["bad-header.bam"] = malformed.Bytes()
	for _, file := range []struct {
		src, dst string
		eofSize  int
	}{
		{"reads.bam", "bam-no-eof.bam", 28},
		{"unmapped.bam", "unmapped-no-eof.bam", 28},
		{"reads.sam.gz", "sam-no-eof.sam.gz", 28},
		{"reads.cram", "cram-no-eof.cram", 38},
	} {
		data := fixtures[file.src]
		fixtures[file.dst] = data[:len(data)-file.eofSize]
	}
	for name, data := range fixtures {
		writeIndexFixture(t, filepath.Join(dir, name), data)
	}
	return fixtures
}
