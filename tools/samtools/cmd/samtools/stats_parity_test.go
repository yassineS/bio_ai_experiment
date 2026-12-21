package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestStatsSelection(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	input := filepath.Join(dir, "pairs.sam")
	prefix := filepath.Join(dir, "reports")
	data := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:200\n@RG\tID:a\tSM:s1\n@RG\tID:b\tSM:s2\n" +
		"r\t99\tc\t1\t60\t6M\t=\t4\t9\tACGTAC\tIIIIII\tRG:Z:a\n" +
		"r\t147\tc\t4\t60\t6M\t=\t1\t-9\tTACGTA\tIIIIII\tRG:Z:a\n" +
		"long-read-name\t1024\tc\t14\t20\t4M\t*\t0\t0\tAAAA\tIIII\tXX:Z:different-offset\tRG:Z:a\n" +
		"other\t0\tc\t18\t50\t4M\t*\t0\t0\tAAAA\tIIII\tRG:Z:b\n"
	if err := os.WriteFile(input, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	run := func(flags ...string) string {
		args := append(append([]string{"stats"}, flags...), input)
		got, msg, rc := runSam(t, bin, args...)
		if rc != 0 {
			t.Fatalf("%v: %s", flags, msg)
		}
		return got
	}
	got := run("-dp", "-fPAIRED", "-l6", "--id", "s1", "-i0", "-x", "-m1")
	if !strings.Contains(got, "SN\tbases mapped (cigar):\t9\t") || !strings.Contains(got, "IS\t9\t1\t1\t0\t0") {
		t.Fatalf("unexpected overlap or insert statistics: %.1200s", got)
	}
	run("-S", "RG", "-P", prefix)
	for group, count := range map[string]string{"a": "3", "b": "1"} {
		b, err := os.ReadFile(prefix + "_" + group + ".bamstat")
		if err != nil || !strings.Contains(string(b), "SN\traw total sequences:\t"+count+"\t") {
			t.Fatalf("split %s: %v %.400s", group, err, b)
		}
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools unavailable")
		}
		body := func(s string) string {
			var lines []string
			for _, l := range strings.Split(s, "\n") {
				if !strings.HasPrefix(l, "#") {
					lines = append(lines, l)
				}
			}
			return strings.Join(lines, "\n")
		}
		for _, flags := range [][]string{{"-p"}, {"-dp", "-f", "PAIRED", "-F", "SECONDARY", "-x"}, {"-l4", "-I", "s2"}, {"--id", "a", "--most-inserts", "0.9"}, {"-i0", "-x", "--GC-depth", "1e4"}} {
			args := append(append([]string{"stats"}, flags...), input)
			want, err := exec.Command(up, args...).Output()
			if err != nil {
				t.Fatalf("%v: %v", args, err)
			}
			if got := run(flags...); body(got) != body(string(want)) {
				t.Errorf("%v: report data differs", flags)
			}
		}
	})
}
