package main

import (
	"encoding/json"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pipeline/realbench"
)

func TestRunRejectsInvalidOrUnmatchedFilterBeforePreparation(t *testing.T) {
	for _, pattern := range []string{"[", "^unspecified-tool/"} {
		t.Run(pattern, func(t *testing.T) {
			scratch := filepath.Join(t.TempDir(), "scratch")
			reports := filepath.Join(t.TempDir(), "reports")
			if code := run([]string{"-run", pattern, "-tmp", scratch, "-out", reports}); code != 1 {
				t.Fatalf("run returned %d, want 1", code)
			}
			for _, path := range []string{scratch, reports} {
				if _, err := os.Stat(path); !os.IsNotExist(err) {
					t.Errorf("invalid selection should leave %s absent, stat returned %v", path, err)
				}
			}
		})
	}
}

func TestRunFilterLimitsPreparationAndPreservesSkips(t *testing.T) {
	for _, tc := range []struct {
		name      string
		missing   string
		wantCalls string
	}{
		{name: "samtools_index_crai", missing: "-cram"},
		{name: "samtools_fixmate", missing: "-bam (name-collated)", wantCalls: "sort -n\n"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dir := t.TempDir()
			log := filepath.Join(dir, "calls")
			t.Setenv("REALBENCH_FILTER_TEST_LOG", log)
			bin := "#!/bin/sh\nprintf '%s %s\\n' \"$1\" \"$2\" >> \"$REALBENCH_FILTER_TEST_LOG\"\nexit 1\n"
			if err := os.WriteFile(filepath.Join(dir, "samtools"), []byte(bin), 0755); err != nil {
				t.Fatal(err)
			}
			bam := filepath.Join(dir, "input.bam")
			if err := os.WriteFile(bam, nil, 0644); err != nil {
				t.Fatal(err)
			}
			code := run([]string{
				"-run", "^samtools/" + tc.name + "$",
				"-our-bin", dir, "-upstream-bin", dir, "-out", dir, "-tmp", dir,
				"-bam", bam, "-bed", filepath.Join(dir, "missing.bed"),
			})
			if code != 0 {
				t.Fatalf("run returned %d, want 0", code)
			}

			data, err := os.ReadFile(filepath.Join(dir, "realbench.chr20.json"))
			if err != nil {
				t.Fatal(err)
			}
			var report realbench.Report
			if err := json.Unmarshal(data, &report); err != nil {
				t.Fatal(err)
			}
			if len(report.Cells) != 1 {
				t.Fatalf("report contains %d cells, want 1", len(report.Cells))
			}
			cell := report.Cells[0]
			if cell.Name != tc.name || cell.Parity != "SKIP" || !strings.Contains(cell.Note, tc.missing) {
				t.Errorf("got %+v, want %s SKIP for missing %s", cell, tc.name, tc.missing)
			}

			calls, err := os.ReadFile(log)
			if err != nil && !os.IsNotExist(err) {
				t.Fatal(err)
			}
			if string(calls) != tc.wantCalls {
				t.Errorf("samtools calls = %q, want %q", calls, tc.wantCalls)
			}
		})
	}
}
