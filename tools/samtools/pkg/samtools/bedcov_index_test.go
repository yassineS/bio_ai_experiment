package samtools

import (
	"bytes"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestBedcovUsesIndexAndContigNames(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	dir := t.TempDir()
	makeBAM := func(name, first, second, record string) string {
		path := filepath.Join(dir, name+".bam")
		cmd := exec.Command(bin, "view", "-bo", path, "-")
		cmd.Stdin = strings.NewReader("@HD\tVN:1.6\n@SQ\tSN:" + first + "\tLN:200\n@SQ\tSN:" + second + "\tLN:200\n" + record)
		if b, err := cmd.CombinedOutput(); err != nil {
			t.Fatalf("%v: %s", err, b)
		}
		if b, err := exec.Command(bin, "index", path).CombinedOutput(); err != nil {
			t.Fatalf("%v: %s", err, b)
		}
		return path
	}
	a := makeBAM("a", "c", "d", "a\t0\tc\t1\t50\t8M\t*\t0\t0\tAGGTAGCT\t*\n")
	b := makeBAM("b", "d", "c", "b\t0\td\t1\t50\t4M\t*\t0\t0\tAGGT\t*\n")
	empty := makeBAM("empty", "c", "d", "")
	bed := filepath.Join(dir, "regions.bed")
	if err := os.WriteFile(bed, []byte("c\t0\t2\n"), 0600); err != nil {
		t.Fatal(err)
	}
	// Upstream uses the first file's numeric tid for both files. The
	// second file has d at tid zero and no reads on c, so its total is zero.
	for _, tc := range []struct {
		args   []string
		custom bool
		want   string
	}{
		{[]string{a, b}, false, "c\t0\t2\t2\t0\t1\t0\n"},
		{[]string{a, empty + ".bai"}, true, "c\t0\t2\t0\t0\n"},
	} {
		var out bytes.Buffer
		opts := BedcovOptions{Threshold: -1, MaxDepth: 1<<31 - 1, Count: true, CustomIndex: tc.custom}
		if err := Bedcov(bed, tc.args, &out, io.Discard, opts); err != nil {
			t.Fatal(err)
		}
		if out.String() != tc.want {
			t.Fatalf("got %q, want %q", out.String(), tc.want)
		}
	}
}
