package main

import (
	"bytes"
	"compress/gzip"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
)

func TestFaidxOutputUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	version, _, code := runSam(t, upstream, "--version-only")
	if code != 0 || !strings.HasPrefix(version, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(version))
	}

	dir := t.TempDir()
	write := func(name, content string) string {
		t.Helper()
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(content), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	// The long synthetic sequence crosses two BGZF block boundaries after
	// rewrapping. A query beyond the first block exercises both output indexes.
	fasta := write("input.fa", ">toy description\n"+strings.Repeat(strings.Repeat("ACGT", 20)+"\n", 2000)+">other\nGATTACA\n")
	fastq := write("input.fq", "@one comments\nACGTTGCAACTGAG\n+\nABCDEFGHIJKLMN\n@two\nTGCATGCATGCATG\n+\nOPQRSTUVWXYZab\n")

	inputIndex := filepath.Join(dir, "custom-input.fai")
	if _, stderr, code := runSam(t, upstream, "faidx", "--fai-idx", inputIndex, fasta); code != 0 {
		t.Fatalf("could not prepare the custom input index: exit %d: %s", code, stderr)
	}
	tests := []struct {
		name, output, input, query, command string
		args, regions                       []string
		bgzipped, stored, multi             bool
	}{
		{
			name: "plain reverse complement with strand suffix", output: "out.fa", input: fasta,
			args:    []string{"-n", "0", "-i", "--mark-strand", "sign", "--fai-idx", inputIndex, "--output-fmt-option", "level=0"},
			regions: []string{"toy:6-20", "other:2-5"}, query: "toy:6-20(-)",
		},
		{
			name: "default BGZF compression with threaded writer", output: "out.fa.gz", input: fasta,
			args:    []string{"-n", "73", "-@", "2"},
			regions: []string{"toy", "other:2-5"}, query: "toy:100003-100021", bgzipped: true, multi: true,
		},
		{
			name: "level zero BGZF", output: "out.fa.bgz", input: fasta,
			args:    []string{"-n", "73", "-@", "2", "--output-fmt-option", "level=0"},
			regions: []string{"toy", "other:2-5"}, query: "toy:100003-100021", bgzipped: true, stored: true, multi: true,
		},
		{
			name: "FASTQ quality offsets with BGZF", output: "out.fq.bgzf", input: fastq,
			args:    []string{"-f", "-n", "5", "--output-fmt-option", "level=9"},
			regions: []string{"one", "two:2-11"}, query: "two:2-11", bgzipped: true,
		},
		{
			name: "fqidx indexed output", command: "fqidx", output: "reads.fastq.gz", input: fastq,
			args:    []string{"-i", "--mark-strand", "sign", "-n", "3", "-@", "2"},
			regions: []string{"one", "two:2-11"}, query: "two:2-11(-)", bgzipped: true,
		},
	}
	type result struct {
		sequence, fai []byte
		query         string
	}
	ours := buildSamtoolsCLI(t)
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			run := func(bin string) result {
				t.Helper()
				output := filepath.Join(t.TempDir(), tt.output)
				command := tt.command
				if command == "" {
					command = "faidx"
				}
				args := append([]string{command, "--write-index", "-o", output}, tt.args...)
				args = append(args, tt.input)
				args = append(args, tt.regions...)
				if stdout, stderr, code := runSam(t, bin, args...); code != 0 || stdout != "" || stderr != "" {
					t.Fatalf("%s: exit %d, stdout %q, stderr %q", bin, code, stdout, stderr)
				}
				read := func(path string) []byte {
					t.Helper()
					data, err := os.ReadFile(path)
					if err != nil {
						t.Fatal(err)
					}
					return data
				}

				sequence := read(output)
				fai := read(output + ".fai")
				if tt.bgzipped {
					sequence = checkFaidxBGZF(t, sequence, read(output+".gzi"), tt.stored, tt.multi)
				} else if _, err := os.Stat(output + ".gzi"); !os.IsNotExist(err) {
					t.Fatalf("plain output should have no .gzi file, stat error = %v", err)
				}
				queryArgs := []string{"faidx"}
				if tt.input == fastq {
					queryArgs = append(queryArgs, "-f")
				}
				// Read both outputs with the upstream decoder to verify that
				// the generated indexes interoperate across implementations.
				fetched, stderr, code := runSam(t, upstream, append(queryArgs, output, tt.query)...)
				if code != 0 || stderr != "" || fetched == "" {
					t.Fatalf("indexed query on %s output: exit %d, stdout %q, stderr %q", bin, code, fetched, stderr)
				}
				return result{sequence: sequence, fai: fai, query: fetched}
			}
			want, got := run(upstream), run(ours)
			if !bytes.Equal(got.sequence, want.sequence) {
				t.Errorf("sequence output differs (got %d bytes, want %d)", len(got.sequence), len(want.sequence))
			}
			if !bytes.Equal(got.fai, want.fai) {
				t.Errorf(".fai output differs:\ngot:\n%s\nwant:\n%s", got.fai, want.fai)
			}
			if got.query != want.query {
				t.Errorf("indexed query differs: got %q, want %q", got.query, want.query)
			}
		})
	}
}

func checkFaidxBGZF(t *testing.T, compressed, gzi []byte, stored, multi bool) []byte {
	t.Helper()
	blocks, err := bgzf.Scan(bytes.NewReader(compressed))
	if err != nil {
		t.Fatalf("invalid BGZF output: %v", err)
	}
	if len(blocks) == 0 || multi && len(blocks) < 3 {
		t.Fatalf("unexpected BGZF data block count %d", len(blocks))
	}
	entries, err := bgzf.ReadGZI(bytes.NewReader(gzi))
	if err != nil {
		t.Fatalf("invalid .gzi output: %v", err)
	}
	// The first BGZF block starts at implicit offset 0:0. The compressed
	// offsets depend on the encoder, so check them against the actual blocks.
	if len(entries) != len(blocks)-1 || len(gzi) != 8+16*len(entries) {
		t.Fatalf(".gzi has %d entries in %d bytes for %d BGZF blocks", len(entries), len(gzi), len(blocks))
	}
	for i, entry := range entries {
		block := blocks[i+1]
		if entry.CompressedOffset != block.CompressedOffset || entry.UncompressedOffset != block.UncompressedOffset {
			t.Fatalf(".gzi entry %d = %d:%d, want %d:%d", i, entry.CompressedOffset, entry.UncompressedOffset,
				block.CompressedOffset, block.UncompressedOffset)
		}
	}
	z, err := gzip.NewReader(bytes.NewReader(compressed))
	if err != nil {
		t.Fatal(err)
	}
	defer z.Close()
	sequence, err := io.ReadAll(z)
	if err != nil {
		t.Fatal(err)
	}
	if stored && len(compressed) <= len(sequence) {
		t.Errorf("level-zero BGZF should include stored blocks: got %d compressed bytes for %d bytes", len(compressed), len(sequence))
	}
	if !stored && multi && len(compressed) >= len(sequence)/2 {
		t.Errorf("default BGZF level did not compress the repeated sequence: got %d compressed bytes for %d bytes", len(compressed), len(sequence))
	}
	return sequence
}
