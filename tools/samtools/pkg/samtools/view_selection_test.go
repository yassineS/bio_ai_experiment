package samtools

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestViewSelectionReportsAndRejects(t *testing.T) {
	const hdr = "@SQ\tSN:c\tLN:100\tUR:file:///example.fa\n@RG\tID:g\tLB:lib\n"
	const a = "one\t0\tc\t1\t60\t1M\t*\t0\t0\tT\tI\tRG:Z:g\n"
	const b = "two\t0\tc\t2\t20\t1M\t*\t0\t0\tA\tI\tRG:Z:g\n"
	const c = "three\t0\tc\t3\t60\t1M\t*\t0\t0\tT\tI\n"
	dir := t.TempDir()
	o := ViewOptions{ViewSelection: ViewSelection{
		CountsPath: filepath.Join(dir, "counts.json"), RejectPath: filepath.Join(dir, "excluded.sam"),
		Library: "lib", Expression: "mapq>30", Unmap: true, RemoveUR: true,
	}}
	var out bytes.Buffer
	n, err := View(strings.NewReader(hdr+a+b+c), &out, o)
	if err != nil || n != 1 || out.String() != a {
		t.Fatalf("got %d %q %v", n, out.String(), err)
	}
	for file, want := range map[string]string{
		o.CountsPath: "{\n    \"records_processed\" : 3,\n    \"records_filter_accepted\" : 1,\n    \"records_filter_rejected\" : 2\n}\n",
		o.RejectPath: "two\t4\tc\t2\t0\t*\t*\t0\t0\tA\tI\tRG:Z:g\nthree\t4\tc\t3\t0\t*\t*\t0\t0\tT\tI\n",
	} {
		data, err := os.ReadFile(file)
		if err != nil || string(data) != want {
			t.Errorf("%s: got %q, %v", file, data, err)
		}
	}
}

func TestViewBackwardOverlap(t *testing.T) {
	const input = "@SQ\tSN:c\tLN:10\na\t0\tc\t1\t60\t4M2B3M\t*\t0\t0\tACTTATG\tII55III\n"
	var out bytes.Buffer
	_, err := View(strings.NewReader(input), &out, ViewOptions{ViewSelection: ViewSelection{RemoveBack: true}})
	if err != nil || out.String() != "a\t0\tc\t1\t60\t5M\t*\t0\t0\tACATG\tII5II\n" {
		t.Fatalf("%q: %v", out.String(), err)
	}
}

func TestViewFetchOutsidePair(t *testing.T) {
	const a = "pair\t99\tc\t2\t60\t1M\t=\t10\t9\tA\tI\n"
	const b = "pair\t147\tc\t10\t60\t1M\t=\t2\t-9\tT\tI\n"
	const other = "other\t0\tc\t10\t60\t1M\t*\t0\t0\tA\tI\n"
	path := filepath.Join(t.TempDir(), "reads.bam")
	var bam bytes.Buffer
	if _, err := View(strings.NewReader("@SQ\tSN:c\tLN:20\n"+a+b+other), &bam, ViewOptions{OutputBAM: true}); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(path, bam.Bytes(), 0600); err != nil {
		t.Fatal(err)
	}
	if err := IndexFile(path, "", IndexOptions{}); err != nil {
		t.Fatal(err)
	}
	var out bytes.Buffer
	o := ViewOptions{Regions: []string{"c:2-2"}, ViewSelection: ViewSelection{FetchPairs: true}}
	n, err := ViewFile(path, &out, o, nil)
	if err != nil || n != 2 || out.String() != a+b {
		t.Fatalf("got %d %q, %v", n, out.String(), err)
	}
}
