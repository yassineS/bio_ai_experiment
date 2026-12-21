package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestCalmdSelection(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	ref := filepath.Join(dir, "ref.fa")
	src := filepath.Join(dir, "reads.sam")
	for name, data := range map[string]string{
		ref: ">c\nACGTACGT\n", ref + ".fai": "c\t8\t3\t8\t9\n",
		src: "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:8\n@SQ\tSN:unused\tLN:10\n" +
			"a\t0\tc\t1\t60\t4M\t*\t0\t0\tACCT\tIIII\tNM:i:8\tMD:Z:0\tXX:i:2\n" +
			"b\t4\tc\t3\t0\t*\t*\t0\t0\tAA\tII\tXX:i:3\n",
	} {
		if err := os.WriteFile(name, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
	}
	empty := filepath.Join(dir, "missing.sam")
	if err := os.WriteFile(empty, []byte("@SQ\tSN:c\tLN:8\nx\t0\tc\t1\t60\t4M\t*\t0\t0\t*\t*\n"), 0600); err != nil {
		t.Fatal(err)
	}
	_, warnings, rc := runSam(t, bin, "calmd", "-Q", empty, ref)
	if rc != 0 || warnings != "[calmd] Warning: 1 records skipped due to no query sequence\n" {
		t.Fatalf("missing sequence: %d %q", rc, warnings)
	}
	got, msg, status := runSam(t, bin, "calmd", "-NQ", src, ref)
	if status != 0 || !strings.Contains(got, "@PG\t") || !strings.Contains(got, "NM:i:8\tMD:Z:0") {
		t.Fatalf("%s %s", got, msg)
	}
	got, msg, status = runSam(t, bin, "calmd", "--no-PG", "-Qdeq", "-n1", src, ref)
	if status != 0 || strings.Contains(got, "@PG") || strings.Contains(got, "XX:i:") || !strings.Contains(got, "\tNNCN\t!!P!\n") || !strings.HasSuffix(got, "\tAA\tPP\n") {
		t.Fatalf("%s %s", got, msg)
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools unavailable")
		}
		for _, flags := range [][]string{{}, {"-hN"}, {"-edq", "-n1"}, {"-rEA", "-C50"}, {"-bSq", "-@2"}, {"-uN"}, {"--input-fmt-option", "filter=mapq>20"}, {"--output-fmt", "cram", "--reference", ref, "-@2"}} {
			args := append(append([]string{"calmd", "--no-PG", "-Q"}, flags...), src, ref)
			compare := func(exe string) string {
				data, msg, status := runSam(t, exe, args...)
				if status != 0 {
					t.Fatalf("%s %v: %s", exe, args, msg)
				}
				if strings.HasPrefix(data, "CRAM") || strings.HasPrefix(data, "\x1f") {
					cmd := exec.Command(up, "view", "-T", ref, "-")
					cmd.Stdin = strings.NewReader(data)
					decoded, err := cmd.Output()
					if err != nil {
						t.Fatal(err)
					}
					return string(decoded)
				}
				return data
			}
			if got, want := compare(bin), compare(up); got != want {
				t.Errorf("%v got %q want %q", flags, got, want)
			}
		}
	})
}
