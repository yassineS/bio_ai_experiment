package main

import (
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestCommandHelpDispatch(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	output := filepath.Join(t.TempDir(), "unused")
	for _, line := range strings.Split(rootUsage, "\n") {
		fields := strings.Fields(line)
		if !strings.HasPrefix(line, "  ") || len(fields) == 0 || fields[0] == "samtools" || fields[0] == "help" || fields[0] == "version" {
			continue
		}
		for _, prefix := range []string{"help", "--help"} {
			out, err, code := runSam(t, bin, prefix, fields[0], "-o", output)
			if code != 0 || out+err == "" || strings.Contains(out+err, "Subcommands:") {
				t.Errorf("%s %s: status %d, %s%s", prefix, fields[0], code, out, err)
			}
		}
	}
	if _, err := os.Stat(output); !os.IsNotExist(err) {
		t.Fatal("help processed trailing output path")
	}
	if _, _, code := runSam(t, bin, "help", "not-a-command"); code != 1 {
		t.Fatalf("unknown help topic exit %d", code)
	}
	if out, _, code := runSam(t, bin, "--version-only"); code != 0 || strings.TrimSpace(out) != version {
		t.Fatalf("version-only: %d %q", code, out)
	}
}

func TestLegacyCommandAliases(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	for alias, canonical := range map[string]string{"flag": "flags", "flagstats": "flagstat", "idxstat": "idxstats", "stat": "stats", "bamshuf": "collate", "pad2unpad": "depad", "fillmd": "calmd", "bam2fq": "fastq"} {
		want, we, wc := runSam(t, bin, "help", canonical)
		got, ge, gc := runSam(t, bin, "help", alias)
		if gc != wc || got != want || ge != we {
			t.Errorf("%s did not dispatch to %s", alias, canonical)
		}
	}
	if _, err, code := runSam(t, bin, "pileup"); code != 1 || !strings.Contains(err, "mpileup") {
		t.Errorf("pileup: %d %q", code, err)
	}
}
