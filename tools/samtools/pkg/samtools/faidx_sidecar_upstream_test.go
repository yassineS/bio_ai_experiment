package samtools

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestFaidxUpstreamCustomBGZFIndexes(t *testing.T) {
	upstream := upstreamSamtools(t)
	sequence := strings.Repeat(strings.Repeat("ACGT", 16)+"\n", 2200)
	quality := strings.Repeat(strings.Repeat("IJ", 32)+"\n", 2200)
	for _, tt := range []struct {
		name, payload string
		format        FaidxFormat
		customFAI     bool
	}{
		{"faidx", ">read\n" + sequence, FaidxFASTA, true},
		{"gzi-only", ">read\n" + sequence, FaidxFASTA, false},
		{"fqidx", "@read\n" + sequence + "+\n" + quality, FaidxFASTQ, true},
	} {
		t.Run(tt.name, func(t *testing.T) {
			dir := t.TempDir()
			path := filepath.Join(dir, "input.gz")
			if err := writeBGZF(t, path, []byte(tt.payload)); err != nil {
				t.Fatal(err)
			}
			opts := DefaultFaidxOptions(tt.format)
			opts.GziName = filepath.Join(dir, "selected.gzi")
			command := "faidx"
			if tt.format == FaidxFASTQ {
				command = "fqidx"
			}
			args := []string{command, "--gzi-idx", opts.GziName}
			if tt.customFAI {
				opts.FaiName = filepath.Join(dir, "selected.fai")
				args = append(args, "--fai-idx", opts.FaiName)
				if err := os.WriteFile(path+".fai", []byte("wrong default FASTA index\n"), 0o600); err != nil {
					t.Fatal(err)
				}
			}
			if err := os.WriteFile(path+".gzi", []byte("wrong default BGZF index\n"), 0o600); err != nil {
				t.Fatal(err)
			}
			args = append(args, path)
			if out, err := exec.Command(upstream, args...).CombinedOutput(); err != nil {
				t.Fatalf("upstream index build: %v\n%s", err, out)
			}

			const region = "read:64255-64380"
			want, err := exec.Command(upstream, append(args, region)...).Output()
			if err != nil {
				t.Fatalf("upstream fetch: %v", err)
			}
			checkFetch := func() {
				t.Helper()
				var out, diagnostics bytes.Buffer
				if code := Faidx(path, []string{region}, opts, &out, &diagnostics); code != 0 {
					t.Fatalf("fetch failed with code %d: %s", code, diagnostics.String())
				}
				if got := out.Bytes(); !bytes.Equal(got, want) {
					t.Errorf("fetch = %q, want %q", got, want)
				}
			}
			checkFetch()

			if err := os.Remove(opts.GziName); err != nil {
				t.Fatal(err)
			}
			checkFetch()
			if _, err := os.Stat(opts.GziName); err != nil {
				t.Fatalf("selected .gzi was not rebuilt: %v", err)
			}

			validGZI, err := os.ReadFile(opts.GziName)
			if err != nil {
				t.Fatal(err)
			}
			if err := os.WriteFile(path+".gzi", validGZI, 0o600); err != nil {
				t.Fatal(err)
			}
			if err := os.WriteFile(opts.GziName, []byte{0x01}, 0o600); err != nil {
				t.Fatal(err)
			}
			if err := exec.Command(upstream, append(args, region)...).Run(); err == nil {
				t.Error("upstream accepted a corrupt selected .gzi")
			}
			var out, diagnostics bytes.Buffer
			if code := Faidx(path, []string{region}, opts, &out, &diagnostics); code == 0 {
				t.Errorf("fetch accepted a corrupt selected .gzi: %q", out.Bytes())
			}
		})
	}
}
