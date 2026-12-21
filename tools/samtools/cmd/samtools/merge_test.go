package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestMergeCLI(t *testing.T) {
	exe := buildSamtoolsCLI(t)
	dir := t.TempDir()
	write := func(name, data string) string {
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	header := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n@RG\tID:g\tSM:s\n@PG\tID:p\tPN:example\n"
	a := write("first.sam", header+"r10\t0\tc\t1\t30\t1M\t*\t0\t0\tA\tI\tRG:Z:g\tPG:Z:p\tXA:i:2\n")
	b := write("second.sam", header+"r2\t0\tc\t2\t50\t1M\t*\t0\t0\tC\tI\tRG:Z:g\tPG:Z:p\tXA:i:1\n")
	// PG relocation must not invalidate the MC lookup. The first mate starts
	// at 120 - 35 = 85, before the other template at 100.
	mate := write("mate.sam", header+"mate\t83\tc\t300\t60\t1M\t=\t120\t-181\tA\tI\tPG:Z:p\tMC:Z:35S1M\n")
	next := write("next.sam", header+"next\t163\tc\t100\t60\t1M\t=\t400\t301\tA\tI\tPG:Z:p\tMC:Z:1M\n")
	got, msg, code := runSam(t, exe, "merge", "--no-PG", "--template-coordinate", "-cp", "-O", "sam", "-", next, mate)
	if code != 0 || !strings.Contains(got, "\nmate\t") || strings.Index(got, "\nmate\t") >= strings.Index(got, "\nnext\t") {
		t.Fatalf("template order: %q %s", got, msg)
	}
	for opts, first := range map[string]string{"-n": "r2", "-N": "r10", "-t XA": "r2", "-cp": "r10"} {
		args := append([]string{"merge", "--no-PG", "-O", "sam", "-s", "17"}, strings.Fields(opts)...)
		got, msg, code := runSam(t, exe, append(args, "-o", "-", a, b)...)
		if code != 0 || strings.Index(got, "\n"+first+"\t") != strings.Index(got, "\nr") || !strings.Contains(got, "\nr2\t") || !strings.Contains(got, "\nr10\t") {
			t.Errorf("%s: %s %s", opts, got, msg)
		}
	}
	out := write("out.bam", "preserve")
	if _, _, status := runSam(t, exe, "merge", out, a, b); status != 1 {
		t.Fatal("overwrote without -f")
	}
	if got, _ := os.ReadFile(out); string(got) != "preserve" {
		t.Fatal("output changed")
	}
	if _, msg, status := runSam(t, exe, "merge", "--no-PG", "-fcp", "--write-index", "-o", out, a, b); status != 0 {
		t.Fatal(msg)
	}
	idx := write("custom.idx", "")
	if err := os.Rename(out+".csi", idx); err != nil {
		t.Fatal(err)
	}
	for _, r := range []string{"c:2-2", "missing"} {
		got, msg, status := runSam(t, exe, "merge", "--no-PG", "-O", "sam", "-R", r, "-X", "-", out, idx)
		if r == "missing" {
			if status != 1 {
				t.Fatal("accepted missing reference")
			}
			continue
		}
		if status != 0 || strings.Contains(got, "\nr10\t") || !strings.Contains(got, "\nr2\t") {
			t.Fatalf("%q %s", got, msg)
		}
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("upstream samtools unavailable")
		}
		list := write("paths", a+"\n"+b+"\n")
		bed := write("ranges.bed", "c\t0\t2\nc\t1\t3\n")
		for _, args := range [][]string{
			{"-r", "-", a, b}, {"-cp", "-h", a, "-", a, b}, {"-n", "-t", "XA", "-", a, b}, {"-b", list, "-", a},
			{"-X", "-L", bed, "-", out, idx}, {"--template-coordinate", "-", a, b},
			{"--input-fmt-option", "filter=mapq>40", "-", a, b}, {"-N", "-", a, b, a},
		} {
			args = append([]string{"merge", "--no-PG", "-s", "17", "-O", "sam"}, args...)
			want, wmsg, wc := runSam(t, up, args...)
			got, msg, code := runSam(t, exe, args...)
			if wc != 0 || code != 0 || want != got {
				t.Errorf("%v: upstream %s %s ours %s %s", args, want, wmsg, got, msg)
			}
		}
	})
}
