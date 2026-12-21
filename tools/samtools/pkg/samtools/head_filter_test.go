package samtools

import (
	"bytes"
	"os"
	"path/filepath"
	"testing"
)

func TestHeadCountsOnlyMatchingRecords(t *testing.T) {
	path := filepath.Join(t.TempDir(), "reads.sam")
	const match = "second\t0\tchr1\t2\t60\t1M\t*\t0\t0\tA\tI\n"
	input := "@SQ\tSN:chr1\tLN:100\nfirst\t0\tchr1\t1\t5\t1M\t*\t0\t0\tT\tI\n" + match + match
	if err := os.WriteFile(path, []byte(input), 0600); err != nil {
		t.Fatal(err)
	}
	expr := "mapq >= 30"
	var out bytes.Buffer
	if err := Head(path, &out, HeadOptions{Records: 1, Filter: &expr}); err != nil {
		t.Fatal(err)
	}
	if out.String() != match {
		t.Fatalf("got %q, want %q", out.String(), match)
	}
}
