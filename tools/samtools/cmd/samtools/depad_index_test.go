package main

import (
	"compress/gzip"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestDepadIndexedOutputUpstream(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("requires upstream samtools")
	}
	if v, _, _ := runSam(t, up, "--version-only"); !strings.HasPrefix(v, "1.25+") {
		t.Skip("requires samtools 1.25")
	}
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	fixture := func(name, data string) string {
		p := filepath.Join(dir, name)
		if err := os.WriteFile(p, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	ref := fixture("padded.fa", ">a\nA-cG*T\n")
	const header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:6\n"
	const records = "r\t0\ta\t1\t60\t1M1D4M\t*\t0\t0\tAcGAT\t*\ns\t16\ta\t3\t40\t2M1D1M\t*\t0\t0\tCGT\tABC\n"
	src := fixture("padded.sam", header+records)
	for _, tc := range []struct{ file, idx, version string }{
		{"out.bam", ".csi", ""}, {"out.sam.gz", ".csi", ""}, {"custom.bam", "custom.bai", ""},
		{"v30.cram", ".crai", "3.0"}, {"v31.cram", ".crai", "3.1"}, {"plain.sam", "", ""},
	} {
		t.Run(tc.file, func(t *testing.T) {
			dst := filepath.Join(dir, tc.file)
			args := []string{"depad", "--no-PG", "-T", ref, "--write-index"}
			if tc.version != "" {
				args = append(args, "--output-fmt", "cram,version="+tc.version+",seqs_per_slice=1")
			}
			out, idx := dst, dst+tc.idx
			if tc.idx == "custom.bai" {
				idx = filepath.Join(dir, tc.idx)
				out += "##idx##" + idx
			}
			args = append(args, "-o", out, src)
			run := func(exe string) (string, string) {
				t.Helper()
				stdout, msg, status := runSam(t, exe, args...)
				if tc.idx == "" {
					if status != 1 {
						t.Fatalf("plain SAM index exit %d", status)
					}
					return stdout, msg
				}
				if status != 0 || stdout != "" {
					t.Fatalf("%s status %d: %s", exe, status, msg)
				}
				if info, err := os.Stat(idx); err != nil || info.Size() == 0 {
					t.Fatalf("index %s: %v", idx, err)
				}
				if tc.version != "" {
					data, err := os.ReadFile(dst)
					if err != nil || len(data) < 6 || string(data[:5]) != "CRAM\x03" || data[5] != tc.version[2]-'0' {
						t.Fatalf("CRAM %s not emitted", tc.version)
					}
					f, err := os.Open(idx)
					if err != nil {
						t.Fatal(err)
					}
					defer f.Close()
					z, err := gzip.NewReader(f)
					if err != nil {
						t.Fatal(err)
					}
					defer z.Close()
					rows, err := io.ReadAll(z)
					if err != nil || strings.Count(string(rows), "\n") != 2 {
						t.Fatalf("expected two slices: %q, %v", rows, err)
					}
				}
				data, diag, code := runSam(t, up, "view", "--no-PG", dst+"##idx##"+idx, "a:2-3")
				if code != 0 || strings.Count(data, "\n") != 2 {
					t.Fatalf("indexed lookup: %d %s %s", code, diag, data)
				}
				return data, msg
			}
			want, wmsg := run(up)
			if tc.idx != "" {
				if err := os.Remove(idx); err != nil {
					t.Fatal(err)
				}
			}
			if err := os.Remove(dst); err != nil {
				t.Fatal(err)
			}
			got, gmsg := run(bin)
			if got != want || gmsg != wmsg {
				t.Fatalf("got %q %q, want %q %q", got, gmsg, want, wmsg)
			}
		})
	}
	for _, data := range []string{records, "@SQ\tSN:unused\tLN:20\n" + header + records, header + "a\t0\ta\t1\t60\t1M1D2M1D1M\t*\t0\t0\tAcGT\t*\n", header + strings.Replace(records, "1M1D4M", "1M1I3M", 1)} {
		in := fixture("other.sam", data)
		args := []string{"depad", "--no-PG", "-T", ref, "-s", in}
		want, msg, status := runSam(t, up, args...)
		got, diag, code := runSam(t, bin, args...)
		if got != want || msg != diag || status != code {
			t.Errorf("got %d %q %q, want %d %q %q", code, got, diag, status, want, msg)
		}
	}
}
