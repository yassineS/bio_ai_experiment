package main

import (
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestCatUpstreamGroupsAndListOrder(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("samtools unavailable on PATH")
	}
	ours := buildSamtoolsCLI(t)
	d := t.TempDir()
	ref := filepath.Join(d, "ref.fa")
	if err := os.WriteFile(ref, []byte(">c\n"+strings.Repeat("A", 50)+"\n"), 0600); err != nil {
		t.Fatal(err)
	}
	if _, msg, status := runSam(t, up, "faidx", ref); status != 0 {
		t.Fatal(msg)
	}
	for _, ext := range []string{"bam", "cram"} {
		for _, id := range []string{"a", "b"} {
			input := filepath.Join(d, id+".sam")
			data := fmt.Sprintf("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:50\n@RG\tID:%[1]s\tSM:%[1]s\n%[1]s\t0\tc\t1\t60\t4M\t*\t0\t0\tAAAA\tIIII\tRG:Z:%[1]s\n", id)
			if err := os.WriteFile(input, []byte(data), 0600); err != nil {
				t.Fatal(err)
			}
			if _, msg, status := runSam(t, up, "view", "--no-PG", "-T", ref, "-O", ext, "-o", filepath.Join(d, id+"."+ext), input); status != 0 {
				t.Fatal(msg)
			}
		}
		list := filepath.Join(d, "inputs.list")
		if err := os.WriteFile(list, []byte(filepath.Join(d, "a."+ext)+"\n"), 0600); err != nil {
			t.Fatal(err)
		}
		run := func(exe string) string {
			dest := filepath.Join(t.TempDir(), "out."+ext)
			if _, msg, status := runSam(t, exe, "cat", "--no-PG", "-o", dest, "-b", list, filepath.Join(d, "b."+ext)); status != 0 {
				t.Fatalf("cat: %s", msg)
			}
			got, msg, status := runSam(t, up, "view", "--no-PG", "-T", ref, "-h", dest)
			if status != 0 {
				t.Fatalf("decode: %s", msg)
			}
			return got
		}
		if want, got := run(up), run(ours); want != got {
			t.Errorf("%s: got %q, want %q", ext, got, want)
		}
	}
}
