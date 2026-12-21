package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestSortSelection(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	src := filepath.Join(dir, "reads.sam")
	ref := filepath.Join(dir, "ref.fa")
	reads := "@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:c\tLN:100\n" +
		"r10\t0\tc\t7\t20\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\n" +
		"r2\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\n" +
		"r3\t4\t*\t0\t0\t*\t*\t0\t0\tTTTTAGGT\tABCDEFGH\n" +
		"r4\t4\t*\t0\t0\t*\t*\t0\t0\tGGATTCGA\tHHHHHHHH\n"
	for name, data := range map[string]string{src: reads, ref: ">c\n" + strings.Repeat("ACGTTTTAGG", 10) + "\n"} {
		if err := os.WriteFile(name, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
	}
	for _, tc := range []struct{ flag, first, order string }{{"-n", "r2", "natural"}, {"-N", "r10", "lexicographical"}} {
		got, msg, rc := runSam(t, bin, "sort", "--no-PG", "-O", "sam", "-t", "NM", tc.flag, src)
		if rc != 0 || !strings.Contains(got, "SS:unsorted:NM:queryname:"+tc.order) || !strings.Contains(got, "\n"+tc.first+"\t") || strings.Index(got, "\nr2\t") < strings.Index(got, "\nr10\t") != (tc.first == "r2") {
			t.Fatalf("%s %s", got, msg)
		}
	}
	out := filepath.Join(dir, "sorted.bam")
	if _, msg, rc := runSam(t, bin, "sort", "-@2", "-m1M", "-o", out, "--write-index", src); rc != 0 {
		t.Fatal(msg)
	}
	if _, err := os.Stat(out + ".csi"); err != nil {
		t.Fatal(err)
	}
	got, msg, rc := runSam(t, bin, "view", "-c", out, "c:1-4")
	if rc != 0 || got != "1\n" {
		t.Fatalf("index query: %s %s", got, msg)
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools unavailable")
		}
		for _, flags := range [][]string{{}, {"-n"}, {"-N"}, {"-t", "NM", "-N"}, {"--template-coordinate"}, {"-M"}, {"-MK3"}, {"-MHR", "-K4"}, {"-I", ref, "-K3", "-w10"}, {"-H", "-I", ref, "-K3", "-w8"}, {"--input-fmt-option", "filter=mapq>30", "-@2"}} {
			args := append(append([]string{"sort", "--no-PG", "-O", "sam"}, flags...), src)
			want, err := exec.Command(up, args...).Output()
			if err != nil {
				t.Fatalf("%v: %v", flags, err)
			}
			got, msg, rc := runSam(t, bin, args...)
			if rc != 0 || got != string(want) {
				t.Errorf("%v: %s got %q want %q", flags, msg, got, want)
			}
		}
	})
}
