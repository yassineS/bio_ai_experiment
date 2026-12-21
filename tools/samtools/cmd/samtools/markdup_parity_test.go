package main

import (
	"encoding/json"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestMarkdupSelection(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	src := filepath.Join(dir, "reads.sam")
	stats := filepath.Join(dir, "counts.json")
	data := "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:200\n@RG\tID:a\tSM:s\n@RG\tID:b\tSM:s\n" +
		"i:1:fc:2:3:100:50:AC\t0\tc\t12\t60\t4M\t*\t0\t0\tAAAA\tAAAA\tRG:Z:a\tBC:Z:AC\tSA:Z:c,90,+,4M,60,0;\n" +
		"i:1:fc:2:3:110:50:AG\t0\tc\t12\t60\t4M\t*\t0\t0\tAAAA\tBBBB\tRG:Z:b\tBC:Z:AG\n" +
		"i:1:fc:2:3:95:50:AC\t0\tc\t12\t60\t4M\t*\t0\t0\tAAAA\tIIII\tRG:Z:a\tBC:Z:AC\n" +
		"i:1:fc:2:3:100:50:AC\t2048\tc\t90\t60\t4M\t*\t0\t0\tAAAA\tAAAA\tRG:Z:a\n"
	if err := os.WriteFile(src, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	got, msg, rc := runSam(t, bin, "markdup", "--no-PG", "-rS", "-O", "sam", "-f", stats, "--json", "--duplicate-count", src, "-")
	if rc != 0 || !strings.Contains(got, "dc:i:3") || strings.Contains(got, ":100:50:AC") {
		t.Fatalf("%q %s", got, msg)
	}
	raw, err := os.ReadFile(stats)
	if err != nil {
		t.Fatal(err)
	}
	var counts map[string]any
	if err := json.Unmarshal(raw, &counts); err != nil || counts["WRITTEN"] != float64(2) || counts["DUPLICATE NON PRIMARY"] != float64(1) {
		t.Fatalf("unexpected stats: %s", raw)
	}
	dest := filepath.Join(dir, "out.bam")
	cmd := exec.Command(bin, "markdup", "--write-index", "-T", dir, "-", dest)
	cmd.Stdin = strings.NewReader(data)
	if b, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("%v: %s", err, b)
	}
	if _, err := os.Stat(dest + ".csi"); err != nil {
		t.Fatal(err)
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools unavailable")
		}
		help, _ := exec.Command(up, "markdup", "--help").CombinedOutput()
		for _, flags := range [][]string{{"-cSt", "-d100"}, {"-m", "s", "--include-fails", "-rS"}, {"--duplicate-count", "-St"}, {"--use-read-groups", "-t"}, {"--barcode-tag", "BC"}, {"--barcode-name", "--move-umi-to-tag"}, {"--barcode-rgx", "([^:]+)$", "--move-umi-to-tag"}, {"--read-coords", "^(.+):([0-9]+):([0-9]+):[A-Z]+$", "--coords-order", "txy", "-d10", "-t"}, {"--no-multi-dup", "-td100"}} {
			args := append(append([]string{"markdup", "--no-PG", "-O", "sam"}, flags...), src, "-")
			supported := true
			for _, flag := range flags {
				if strings.HasPrefix(flag, "--") && !strings.Contains(string(help), flag) {
					supported = false
				}
			}
			if !supported {
				continue
			}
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
