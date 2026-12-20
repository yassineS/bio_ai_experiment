package runner

import (
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pipeline/fixtures"
	"github.com/yassineS/bio_ai_experiment/pipeline/matrix"
)

// fakeManifest returns a manifest with the new fixture kinds populated.
func fakeManifest() *fixtures.Manifest {
	return &fixtures.Manifest{
		Files: map[string]string{
			"fastq":           "/fix/reads.fastq",
			"fastq1":          "/fix/r1.fastq",
			"fastq2":          "/fix/r2.fastq",
			"gff":             "/fix/a.gff3",
			"vcf_multi_plain": "/fix/multi.vcf",
			"bed":             "/fix/i.bed",
		},
	}
}

// TestResolvePlaceholders_NewKinds covers the FASTQ/GFF/multi-VCF tokens and
// the per-invocation {out} prefix.
func TestResolvePlaceholders_NewKinds(t *testing.T) {
	m := fakeManifest()
	got, err := resolvePlaceholders([]string{"-i", "{fastq}", "--in2", "{fastq2}", "-g", "{gff}", "-o", "{out}.fastq"}, m, "/tmp/run/out")
	if err != nil {
		t.Fatalf("resolve: %v", err)
	}
	want := []string{"-i", "/fix/reads.fastq", "--in2", "/fix/r2.fastq", "-g", "/fix/a.gff3", "-o", "/tmp/run/out.fastq"}
	for i := range want {
		if got[i] != want[i] {
			t.Errorf("arg %d = %q, want %q", i, got[i], want[i])
		}
	}
}

// TestResolvePlaceholders_OutWithoutPrefix errors when {out} is used but no
// prefix was provided (an entry that forgot to declare OutputFiles).
func TestResolvePlaceholders_OutWithoutPrefix(t *testing.T) {
	if _, err := resolvePlaceholders([]string{"-o", "{out}.x"}, fakeManifest(), ""); err == nil {
		t.Fatal("expected error for {out} without a prefix")
	}
}

// TestResolvePlaceholders_MissingFixture errors clearly for an unknown kind.
func TestResolvePlaceholders_MissingFixture(t *testing.T) {
	if _, err := resolvePlaceholders([]string{"{cram}"}, fakeManifest(), ""); err == nil {
		t.Fatal("expected error for fixture absent from the manifest")
	}
}

func TestBothCommandsFail(t *testing.T) {
	dir := t.TempDir()
	cfg := Config{OurDir: dir, UpstreamDir: dir, CacheDir: dir, Manifest: fakeManifest()}
	for _, mode := range []matrix.CompareMode{matrix.ByteExact, matrix.Similarity} {
		got := RunEntry(cfg, matrix.Entry{Tool: "missing", Name: "both_missing", Compare: mode})
		if got.Status != StatusError {
			t.Fatalf("%s: two missing binaries gave %s", mode, got.Status)
		}
	}
}

func TestRunEntryExpectedExit(t *testing.T) {
	const diagnostic = "printf 'Usage: test\\n' >&2\n"
	const usage = diagnostic + "exit 1\n"
	const success = diagnostic + "exit 0\n"
	for _, tc := range []struct {
		name           string
		ours, upstream string
		expected       int
		want           Status
		detail         string
	}{
		{name: "matching usage failure", ours: usage, upstream: usage, expected: 1, want: StatusPass},
		{name: "nonzero status other than one", ours: diagnostic + "exit 2\n", upstream: diagnostic + "exit 2\n", expected: 2, want: StatusPass},
		{name: "unexpected success", ours: success, upstream: success, expected: 1, want: StatusDiverge, detail: "ours=0 upstream=0"},
		{name: "exit mismatch", ours: usage, upstream: diagnostic + "exit 2\n", expected: 1, want: StatusDiverge, detail: "ours=1 upstream=2"},
		{name: "matching wrong status", ours: usage, upstream: usage, expected: 2, want: StatusDiverge, detail: "ours=1 upstream=1"},
		{name: "no diagnostic", ours: "exit 1\n", upstream: "exit 1\n", expected: 1, want: StatusDiverge, detail: "nonblank stderr diagnostic"},
		{name: "blank diagnostic", ours: "printf ' \\n' >&2\nexit 1\n", upstream: "printf ' \\n' >&2\nexit 1\n", expected: 1, want: StatusDiverge, detail: "nonblank stderr diagnostic"},
		{name: "different diagnostic", ours: usage, upstream: "printf 'other\\n' >&2\nexit 1\n", expected: 1, want: StatusDiverge, detail: "stderr differs"},
		{name: "different raw stdout", ours: "printf '@PG\\tPN:ours\\n'\n" + usage, upstream: "printf '@PG\\tPN:upstream\\n'\n" + usage, expected: 1, want: StatusDiverge, detail: "stdout differs"},
		{name: "missing executable", upstream: usage, expected: 1, want: StatusError, detail: "could not exit normally"},
		{name: "signal", ours: diagnostic + "kill -TERM $$\n", upstream: diagnostic + "kill -TERM $$\n", expected: 143, want: StatusError, detail: "could not exit normally"},
		{name: "nonzero remains an error by default", ours: usage, upstream: usage, want: StatusError, detail: "both commands failed"},
		{name: "stderr ignored on ordinary success", ours: success, upstream: "exit 0\n", want: StatusPass},
	} {
		t.Run(tc.name, func(t *testing.T) {
			ourDir, upDir := t.TempDir(), t.TempDir()
			for dir, body := range map[string]string{ourDir: tc.ours, upDir: tc.upstream} {
				if body == "" {
					continue
				}
				if err := os.WriteFile(filepath.Join(dir, "usage"), []byte("#!/bin/sh\n"+body), 0700); err != nil {
					t.Fatal(err)
				}
			}
			entry := matrix.Entry{Tool: "usage", ExpectedExit: tc.expected}
			cfg := Config{OurDir: ourDir, UpstreamDir: upDir, Manifest: fakeManifest()}
			got := RunEntry(cfg, entry)
			if got.Status != tc.want || !strings.Contains(got.Detail, tc.detail) {
				t.Fatalf("RunEntry = %s (%s), want %s containing %q", got.Status, got.Detail, tc.want, tc.detail)
			}
		})
	}
}

func TestRunEntryExpectedExitInvalidConfiguration(t *testing.T) {
	for _, tc := range []struct {
		name   string
		entry  matrix.Entry
		detail string
	}{
		{"non-byte comparison", matrix.Entry{Compare: matrix.Similarity, ExpectedExit: 1}, "requires ByteExact"},
		{"output files", matrix.Entry{OutputFiles: []string{".out"}, ExpectedExit: 1}, "no output files"},
		{"negative status", matrix.Entry{ExpectedExit: -1}, "invalid ExpectedExit"},
		{"out-of-range status", matrix.Entry{ExpectedExit: 256}, "invalid ExpectedExit"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir := t.TempDir()
			cfg := Config{OurDir: dir, UpstreamDir: dir, Manifest: fakeManifest()}
			got := RunEntry(cfg, tc.entry)
			if got.Status != StatusError || !strings.Contains(got.Detail, tc.detail) {
				t.Fatalf("RunEntry = %s (%s), want ERROR containing %q", got.Status, got.Detail, tc.detail)
			}
		})
	}
}

func TestRunEntryExpectedExitMissingPerlScript(t *testing.T) {
	dir := t.TempDir()
	cfg := Config{OurDir: dir, UpstreamDir: dir, Manifest: fakeManifest()}
	got := RunEntry(cfg, matrix.Entry{Tool: "missing.pl", ExpectedExit: 2})
	if got.Status != StatusError || !strings.Contains(got.Detail, "missing.pl") {
		t.Fatalf("missing Perl script gave %s (%s), want a launch error", got.Status, got.Detail)
	}
}

func TestRecordProjection(t *testing.T) {
	const row = "chr1\t1\t.\tA\tG\t.\tPASS\t.\n"
	if _, err := compareRecords(matrix.VCFRecords, []byte("#header\n"), []byte(row), ""); err == nil {
		t.Fatal("accepted empty records")
	}
	cmp, err := compareRecords(matrix.VCFRecords, []byte("#a\n"+row), []byte("#b\n"+row), "")
	if err != nil || !cmp.Equal {
		t.Fatalf("%v %v", cmp, err)
	}
	cmp, err = compareRecords(matrix.VCFRecords, []byte(row), []byte(row+row), "")
	if err != nil || cmp.Equal {
		t.Fatalf("accepted extra record: %v %v", cmp, err)
	}
}

func TestManifestTokens(t *testing.T) {
	m := fakeManifest()
	if _, err := resolvePlaceholders([]string{"{misspelled}"}, m, ""); err == nil {
		t.Fatal("unknown fixture accepted")
	}
	got, err := resolvePlaceholders([]string{"{vcf_multi_plain}", "%ALT{0}"}, m, "")
	if err != nil || got[0] != "/fix/multi.vcf" || got[1] != "%ALT{0}" {
		t.Fatalf("got %v %v", got, err)
	}
}
