package main

import (
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestTargetcutTileBoundaries(t *testing.T) {
	exe := buildSamtoolsCLI(t)
	dir := t.TempDir()
	in := filepath.Join(dir, "reads.sam")
	header := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:50000\n@SQ\tSN:d\tLN:30\n"
	data := header +
		"a\t0\tc\t16381\t50\t8M\t*\t0\t0\tACGTACGT\t!!!!!!!!\n" +
		"b\t0\tc\t16385\t10\t4M\t*\t0\t0\tTTTT\tIIII\n" +
		"c\t0\tc\t32765\t55\t4M1D4M\t*\t0\t0\tTTGGCCAA\tIIIIIIII\n" +
		"d\t0\td\t2\t55\t4M\t*\t0\t0\tTTGG\tIIII\n"
	if err := os.WriteFile(in, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	args := []string{"targetcut", "-Q0", "-i0", "--input-fmt-option", "filter=mapq>=20", in}
	got, msg, rc := runSam(t, exe, args...)
	if rc != 0 || !strings.Contains(got, "\tACGTACGT\t") || !strings.Contains(got, "d:2-5\t") {
		t.Fatalf("%d %s %q", rc, msg, got)
	}
	bad := filepath.Join(dir, "bad.sam")
	for _, records := range []string{
		"x\t0\td\t30\t40\t2M\t*\t0\t0\tAA\tII\n",
		"x\t0\tc\t3\t40\t2M\t*\t0\t0\tAA\tII\ny\t0\tc\t2\t40\t2M\t*\t0\t0\tAA\tII\n",
	} {
		if err := os.WriteFile(bad, []byte(header+records), 0600); err != nil {
			t.Fatal(err)
		}
		if _, _, status := runSam(t, exe, "targetcut", bad); status == 0 {
			t.Fatal("accepted invalid input")
		}
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools not installed")
		}
		// A first-255 truncation would favour A across this entire run.
		// Sampling must instead advance across the tile and contig edges.
		var deep strings.Builder
		deep.WriteString(header)
		for _, locus := range []string{"c\t16381", "d\t2"} {
			for i := 0; i < 400; i++ {
				base := "A"
				if i >= 200 {
					base = "T"
				}
				fmt.Fprintf(&deep, "r%d\t0\t%s\t60\t8M\t*\t0\t0\t%s\tIIIIIIII\n", i, locus, strings.Repeat(base, 8))
			}
		}
		path := filepath.Join(dir, "deep.sam")
		if err := os.WriteFile(path, []byte(deep.String()), 0600); err != nil {
			t.Fatal(err)
		}
		want, diag, status := runSam(t, up, "targetcut", "-i0", path)
		if status != 0 || want == "" {
			t.Fatalf("deep oracle: %d %s", status, diag)
		}
		got, diag, status := runSam(t, exe, "targetcut", "-i0", path)
		if status != 0 || got != want {
			t.Fatalf("deep columns: got %q, want %q: %s", got, want, diag)
		}
		cram := filepath.Join(dir, "reads.cram")
		if _, diag, status := runSam(t, up, "view", "-O", "cram,no_ref=1", "-o", cram, in); status != 0 {
			t.Fatal(diag)
		}
		for _, file := range []string{in, cram} {
			for _, flags := range [][]string{nil, {"-Q0", "-i0"}, {"-i5", "-0", "-6", "-1", "0", "-2", "8"}, {"--input-fmt-option", "filter=mapq>=20", "-Q0", "-i0"}} {
				args := append(append([]string{"targetcut"}, flags...), file)
				x, diag, status := runSam(t, up, args...)
				if status != 0 {
					t.Fatal(diag)
				}
				y, diag, status := runSam(t, exe, args...)
				if status != 0 || x != y {
					t.Errorf("%v: upstream %q, ours %q %s", args, x, y, diag)
				}
			}
		}
	})
}
