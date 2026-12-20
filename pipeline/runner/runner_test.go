package runner

import (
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
