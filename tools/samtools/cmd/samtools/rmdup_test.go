package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

const rmdupSAM = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:x\tLN:100\n" +
	"@RG\tID:a\tLB:one\n@RG\tID:b\tLB:one\n@RG\tID:c\tLB:two\n" +
	"low\t99\tx\t1\t20\t4M\t=\t10\t13\tAAAA\t!!!!\tRG:Z:a\n" +
	"high\t99\tx\t1\t60\t4M\t=\t10\t13\tAAAA\tIIII\tRG:Z:b\n" +
	"other\t99\tx\t1\t60\t4M\t=\t10\t13\tAAAA\tHHHH\tRG:Z:c\n" +
	"low\t147\tx\t10\t60\t4M\t=\t1\t-13\tTTTT\tIIII\tRG:Z:a\n" +
	"high\t147\tx\t10\t60\t4M\t=\t1\t-13\tTTTT\t!!!!\tRG:Z:b\n" +
	"other\t147\tx\t10\t60\t4M\t=\t1\t-13\tTTTT\tHHHH\tRG:Z:c\n" +
	"reverse\t16\tx\t20\t60\t2M1D2M\t*\t0\t0\tCCCC\t!!!!\n" +
	"forward\t0\tx\t21\t60\t4M\t*\t0\t0\tGGGG\tIIII\n" +
	"tie\t0\tx\t21\t60\t4M\t*\t0\t0\tGGGG\tIIII\n" +
	"winner\t16\tx\t22\t60\t3M\t*\t0\t0\tCCC\tIII\n" +
	"unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n"

func TestRmdup(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	input := filepath.Join(t.TempDir(), "reads.sam")
	if err := os.WriteFile(input, []byte(rmdupSAM), 0600); err != nil {
		t.Fatal(err)
	}
	for _, c := range []struct{ flag, want string }{
		{"", "high other high other reverse forward tie winner unmapped"},
		{"-s", "low high other low high other forward winner unmapped"},
		{"-S", "high other low other forward winner unmapped"},
	} {
		args := []string{"rmdup", "--output-fmt", "sam"}
		if c.flag != "" {
			args = append(args, c.flag)
		}
		out, msg, code := runSam(t, bin, append(args, input, "-")...)
		if code != 0 || !strings.Contains(out, "@PG\t") {
			t.Fatalf("rmdup %s: %d %s %s", c.flag, code, msg, out)
		}
		var names []string
		for _, line := range strings.Split(out, "\n") {
			if line != "" && line[0] != '@' {
				name, _, _ := strings.Cut(line, "\t")
				names = append(names, name)
			}
		}
		if got := strings.Join(names, " "); got != c.want {
			t.Errorf("%s: got %q want %q", c.flag, got, c.want)
		}
	}
	if _, _, code := runSam(t, bin, "rmdup", input, input); code == 0 {
		t.Fatal("accepted identical paths")
	}
	if data, err := os.ReadFile(input); err != nil || string(data) != rmdupSAM {
		t.Fatal("changed input")
	}
}

func TestRmdupUpstream(t *testing.T) {
	u, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream unavailable")
	}
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	input := filepath.Join(dir, "reads.sam")
	if err := os.WriteFile(input, []byte(rmdupSAM), 0600); err != nil {
		t.Fatal(err)
	}
	for _, c := range []struct {
		ext  string
		args []string
	}{
		{"sam", nil},
		{"sam.gz", []string{"-s"}},
		{"bam", []string{"-S", "--output-fmt-option", "level=0"}},
		{"cram", []string{"-sS", "--output-fmt", "cram,no_ref", "--input-fmt-option", "filter=mapq>=50"}},
	} {
		t.Run(c.ext, func(t *testing.T) {
			run := func(exe string) string {
				path := filepath.Join(t.TempDir(), "out."+c.ext)
				args := append([]string{"rmdup", "--no-PG"}, c.args...)
				if _, msg, code := runSam(t, exe, append(args, input, path)...); code != 0 {
					t.Fatalf("%s: %s", exe, msg)
				}
				out, msg, code := runSam(t, u, "view", "--no-PG", "-h", path)
				if code != 0 {
					t.Fatal(msg)
				}
				return out
			}
			if want, got := run(u), run(bin); got != want {
				t.Fatalf("got %s want %s", got, want)
			}
		})
	}
}
