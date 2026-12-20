package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestCRAMSizeUpstream(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("requires samtools on PATH")
	}
	if ver, _, _ := runSam(t, up, "--version-only"); !strings.HasPrefix(ver, "1.25") {
		t.Skip("requires the 1.25 reporting format")
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	fa := filepath.Join(dir, "r.fa")
	if err := os.WriteFile(fa, []byte(">r\nACGTACGTACGTACGT\n"), 0600); err != nil {
		t.Fatal(err)
	}
	sam := "@HD\tVN:1.6\n@SQ\tSN:r\tLN:16\n@RG\tID:g\tSM:sample\nread01\t0\tr\t1\t60\t4M\t*\t0\t0\tATGT\tIIII\tRG:Z:g\tXX:Z:abc\n"
	for _, embed := range []string{"0", "1"} {
		path := filepath.Join(dir, embed+".cram")
		c := exec.Command(up, "view", "-CT", fa, "--output-fmt-option", "embed_ref="+embed, "-o", path, "-")
		c.Stdin = strings.NewReader(sam)
		if b, err := c.CombinedOutput(); err != nil {
			t.Fatalf("fixture: %v %s", err, b)
		}
		for _, opts := range [][]string{nil, {"--verbose"}, {"-e"}, {"-ve", "-o", path + ".txt"}} {
			run := func(bin string) string {
				args := append([]string{"cram-size"}, opts...)
				out, msg, status := runSam(t, bin, append(args, path)...)
				if status != 0 {
					t.Fatalf("%s %v: %s", bin, opts, msg)
				}
				if len(opts) == 3 {
					b, err := os.ReadFile(path + ".txt")
					if err != nil {
						t.Fatal(err)
					}
					if err = os.Remove(path + ".txt"); err != nil {
						t.Fatal(err)
					}
					return string(b)
				}
				return out
			}
			want := run(up)
			if got := run(ours); got != want {
				t.Fatalf("embed %s %v: got %q, want %q", embed, opts, got, want)
			}
		}
	}
}
