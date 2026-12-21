package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestAddReplaceRGCLI(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	src := filepath.Join(t.TempDir(), "groups.sam")
	header := "@HD\tVN:1.6\n@SQ\tSN:c\tLN:10\n@RG\tID:a\n@RG\tID:b\n"
	first := "one\t0\tc\t1\t60\t1M\t*\t0\t0\tA\tI\tNM:i:0\tMD:Z:1\tXX:i:7"
	second := "two\t0\tc\t2\t10\t1M\t*\t0\t0\tC\tI"
	if err := os.WriteFile(src, []byte(header+first+"\tRG:Z:b\n"+second+"\n"), 0600); err != nil {
		t.Fatal(err)
	}
	got, msg, code := runSam(t, bin, "addreplacerg", "--no-PG", "-m", "orphan_only", src)
	if code != 0 || got != header+first+"\tRG:Z:b\n"+second+"\tRG:Z:a\n" {
		t.Fatalf("default group: %q %s", got, msg)
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools unavailable")
		}
		for _, opts := range [][]string{
			{}, {"-R", "b"}, {"-R", "missing"}, {"-w", "-r", "ID:b", "-m", "orphan_only"}, {"-r", "ID:b"},
			{"-r", "SM:sample", "-r", "ID:new"}, {"-r", "ID:x", "-R", "a"}, {"-r", "ID:x", "--input-fmt", "sam,filter=mapq>20"},
			{"-r", "ID:x", "-O", "cram,no_ref=1", "-@2"}, {"-r", "ID:x", "-O", "bam", "-u"},
		} {
			t.Run(strings.Join(opts, "_"), func(t *testing.T) {
				args := append(append([]string{"addreplacerg", "--no-PG"}, opts...), src)
				result := func(exe string) (string, int) {
					out, msg, status := runSam(t, exe, args...)
					if status == 0 && (strings.HasPrefix(out, "CRAM") || strings.HasPrefix(out, "\x1f\x8b")) {
						cmd := exec.Command(up, "view", "--no-PG", "-h", "-")
						cmd.Stdin = strings.NewReader(out)
						decoded, err := cmd.Output()
						if err != nil {
							t.Fatal(err, msg)
						}
						out = string(decoded)
					}
					return out, status
				}
				want, wc := result(up)
				got, gc := result(bin)
				if got != want || gc != wc {
					t.Fatalf("got %d %q, upstream %d %q", gc, got, wc, want)
				}
			})
		}
	})
}
