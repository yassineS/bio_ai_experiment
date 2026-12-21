package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestConsensusProfiles(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	write := func(name, data string) string {
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	sam := write("reads.sam", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:22\n"+
		"a\t0\tc\t1\t55\t4M1I3M\t*\t0\t0\tAAAACGTT\tI!GAIDCE\n"+
		"b\t16\tc\t1\t42\t7M\t*\t0\t0\tACTAGTT\tIIHHHHH\n"+
		"d\t1024\tc\t9\t35\t6M\t*\t0\t0\tCTGGCC\tHHHHHH\n")
	bed := write("ranges.bed", "c\t0\t5\nc\t8\t14\n")
	cal := write("cal", "QUAL 0 0 0 0\nQUAL 20 12 13 14\nQUAL 35 30 31 32\n")
	got, diag, rc := runSam(t, bin, "consensus", "-m", "simple", "--rf", "REVERSE,DUP", "--ff", "0", "-l0", sam)
	if rc != 0 || got != ">c\nACTAGTTNCTGGCC\n" {
		t.Fatalf("%d: %q %s", rc, got, diag)
	}
	for _, bad := range []string{":invalid", write("bad", "QUAL 22 1 2 3\nQUAL 1 1 2 3\n")} {
		if _, _, rc := runSam(t, bin, "consensus", "-t", bad, sam); rc == 0 {
			t.Fatal("accepted invalid calibration")
		}
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools not installed")
		}
		bam := filepath.Join(dir, "reads.bam")
		for _, args := range [][]string{{"view", "-b", "-o", bam, sam}, {"index", bam}} {
			if _, msg, status := runSam(t, up, args...); status != 0 {
				t.Fatal(msg)
			}
		}
		cases := [][]string{{"-t", cal, "-f", "pileup"}, {"--regions-file", bed, "-a", "--ff", "0"}, {"-m", "simple", "-A", "-H0", "-c0", "--no-use-qual", "-q", "-l0"}, {"--use-MQ", "--no-use-MQ", "-f", "pileup"}, {"-m", "simple", "--min-BQ", "38", "--mark-ins", "-f", "fastq"}, {"-X", "hiseq", "-p", "-C5", "-Z4", "-r", "c:1-7", "-f", "pileup"}}
		for _, profile := range []string{"hiseq", "hifi", "r10.4_sup", "r10.4_dup", "ultima"} {
			cases = append(cases, []string{"-X", profile, "-f", "pileup"}, []string{"-t", ":" + profile, "-f", "fastq"})
		}
		for _, flags := range cases {
			args := append(append([]string{"consensus"}, flags...), bam)
			a, msg, rc := runSam(t, up, args...)
			if rc != 0 {
				t.Fatalf("oracle %s: %s", flags, msg)
			}
			b, msg, rc := runSam(t, bin, args...)
			if a != b || rc != 0 {
				t.Errorf("%s: upstream %q, ours %q %s", strings.Join(flags, " "), a, b, msg)
			}
		}
	})
}
