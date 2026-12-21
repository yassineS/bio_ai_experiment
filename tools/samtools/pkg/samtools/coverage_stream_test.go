package samtools

import (
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestCoverageCombinedThreshold(t *testing.T) {
	path := filepath.Join(t.TempDir(), "in.sam")
	data := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:4\n" +
		"a\t0\tc\t1\t40\t2M\t*\t0\t0\tAA\tII\n" +
		"b\t0\tc\t1\t30\t4M\t*\t0\t0\tAAAA\t!!!!\n" +
		"c\t2048\tc\t3\t20\t2M\t*\t0\t0\tAA\t*\n" +
		"d\t512\tc\t3\t10\t2M\t*\t0\t0\tAA\t!!\n"
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		o    CoverageOptions
		want string
	}{
		{CoverageOptions{MaxDepth: 1, MinDepth: 2}, "6\t4\t100\t2\t148\t30"},
		{CoverageOptions{MinDepth: 3}, "6\t4\t100\t4\t73.8\t30"},
		{CoverageOptions{IncludeFlags: 0xa00, ExcludeSet: true}, "4\t2\t50\t2\t128\t15"},
		{CoverageOptions{MinDepth: 5}, "6\t0\t0\t0\t0\t30"},
	} {
		tc.o.HeaderOff = true
		var buf strings.Builder
		if err := CoverageFiles([]string{path, path}, &buf, tc.o); err != nil {
			t.Fatal(err)
		}
		if got := buf.String(); got != "c\t1\t4\t"+tc.want+"\n" {
			t.Errorf("%+v: got %q want suffix %q", tc.o, got, tc.want)
		}
	}
}

const coverageGapSAM = "@SQ\tSN:c\tLN:100000010\n" +
	"a\t0\tc\t1024\t20\t2M90000000N2M\t*\t0\t0\tAAAA\tIIII\n" +
	"b\t0\tc\t1025\t30\t1M\t*\t0\t0\tA\tI\n"

func TestCoverageSparseWindow(t *testing.T) {
	var out strings.Builder
	err := Coverage(strings.NewReader(coverageGapSAM), &out, CoverageOptions{MinDepth: 2, Histogram: true, ASCII: true, NBins: 10})
	if err != nil || !strings.Contains(out.String(), "Covered bases:   1bp") {
		t.Fatalf("%v: %s", err, out.String())
	}
}

func BenchmarkCoverageSparseWindow(b *testing.B) {
	b.ReportAllocs()
	for b.Loop() {
		if err := Coverage(strings.NewReader(coverageGapSAM), io.Discard, CoverageOptions{MinDepth: 2, Histogram: true}); err != nil {
			b.Fatal(err)
		}
	}
}
