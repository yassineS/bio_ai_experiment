package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestPhaseOutputFormats(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	in := filepath.Join(dir, "input.sam")
	data := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:30\n" +
		"first\t0\tc\t1\t50\t6M\t*\t0\t0\tAAAGTC\tIIIIII\n" +
		"second\t0\tc\t3\t10\t6M\t*\t0\t0\tGGGATG\tIIIIII\n"
	if err := os.WriteFile(in, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	buckets := []string{"0", "1", "chimera"}
	for _, pg := range []bool{true, false} {
		prefix := filepath.Join(dir, "split")
		args := []string{"phase", "--min-BQ", "0", "--output-fmt", "sam", "--input-fmt-option", "filter=mapq>20", "-b", prefix}
		if !pg {
			args = append(args, "--no-PG")
		}
		if _, msg, rc := runSam(t, bin, append(args, in)...); rc != 0 {
			t.Fatal(msg)
		}
		count := 0
		for _, b := range buckets {
			raw, err := os.ReadFile(prefix + "." + b + ".sam")
			if err != nil {
				t.Fatal(err)
			}
			s := string(raw)
			if strings.Contains(s, "@PG\t") != pg || strings.Contains(s, "\nsecond\t") {
				t.Fatalf("unexpected SAM: %s", s)
			}
			count += strings.Count(s, "\nfirst\t")
		}
		if count != 1 {
			t.Fatalf("got %d filtered records", count)
		}
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools not installed")
		}
		cram := filepath.Join(dir, "input.cram")
		if _, msg, rc := runSam(t, up, "view", "-O", "cram,no_ref=1", "-o", cram, in); rc != 0 {
			t.Fatal(msg)
		}
		for _, format := range []string{"sam", "bam,level=1", "cram,no_ref=1"} {
			run := func(exe string) string {
				prefix := filepath.Join(t.TempDir(), "p")
				report, msg, rc := runSam(t, exe, "phase", "-FA", "-q0", "--min-BQ", "0", "-D20", "-k7", "--no-PG", "--output-fmt", format, "-b", prefix, cram)
				if rc != 0 {
					t.Fatal(msg)
				}
				ext, _, _ := strings.Cut(format, ",")
				for _, b := range buckets {
					records, msg, rc := runSam(t, up, "view", "--no-PG", prefix+"."+b+"."+ext)
					if rc != 0 {
						t.Fatal(msg)
					}
					report += "\n" + b + "\n" + records
				}
				return report
			}
			if run(up) != run(bin) {
				t.Errorf("%s report or split differs", format)
			}
		}
	})
}
