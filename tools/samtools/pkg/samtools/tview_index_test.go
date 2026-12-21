package samtools

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestTviewDeepPileUpstream(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	var data strings.Builder
	data.WriteString("@SQ\tSN:chr1\tLN:120\n")
	// A truncated prefix would contain only A. The second half supports C.
	for i := 0; i < 510; i++ {
		base := "A"
		if i >= 255 {
			base = "C"
		}
		fmt.Fprintf(&data, "read%d\t0\tchr1\t1\t60\t30M\t*\t0\t0\t%s\t%s\n", i, strings.Repeat(base, 30), strings.Repeat("I", 30))
	}
	input, _ := buildTviewFixture(t, bin, data.String(), tviewParityRef)
	want := runUpstreamTview(t, bin, "-d", "T", "-w", "30", input)
	var got bytes.Buffer
	if err := Tview(TviewOptions{Input: input, Width: 30}, &got); err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(got.Bytes(), want) {
		t.Fatal("deep pileup differs from upstream")
	}
}

func TestTviewCustomIndexUpstream(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	input, ref := buildTviewFixture(t, bin, tviewParitySAM, tviewParityRef)
	want := runUpstreamTview(t, bin, "-d", "T", "-p", "chr1:14", "-w", "40", input, ref)
	index := filepath.Join(t.TempDir(), "custom.index")
	if err := os.Rename(input+".bai", index); err != nil {
		t.Fatal(err)
	}
	var got bytes.Buffer
	opts := TviewOptions{Input: input, Reference: ref, Width: 40, Position: "chr1:14"}
	if err := Tview(opts, &got); err == nil || got.Len() != 0 {
		t.Fatal("missing index should fail before output")
	}
	opts.Index = index
	if err := Tview(opts, &got); err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(got.Bytes(), want) {
		t.Fatal("custom index changed display")
	}
}
