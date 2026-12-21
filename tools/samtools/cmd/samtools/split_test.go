package main

import (
	"bytes"
	"crypto/sha256"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
)

func TestSplitRouting(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	src := filepath.Join(dir, "values.sam")
	body := "@SQ\tSN:c\tLN:10\n@RG\tID:g\n" +
		"a\t0\tc\t1\t50\t1M\t*\t0\t0\tA\tI\tXA:i:-5\tRG:Z:g\n" +
		"b\t0\tc\t2\t50\t1M\t*\t0\t0\tA\tI\tXA:i:2\tRG:Z:new\n"
	for _, sorted := range []bool{true, false} {
		hd := "@HD\tVN:1.6"
		if sorted {
			hd += "\tSO:unsorted\tSS:unsorted:XA:coordinate"
		}
		if err := os.WriteFile(src, []byte(hd+"\n"+body), 0600); err != nil {
			t.Fatal(err)
		}
		out := t.TempDir()
		fallback := filepath.Join(out, "rest.sam")
		_, msg, status := runSam(t, bin, "split", "--no-PG", "-d", "XA", "-p2", "--max-split", "1", "-f", filepath.Join(out, "%*_%#_%!_%%.sam"), "-u", fallback, src)
		if status != 0 {
			t.Fatal(msg)
		}
		second := fallback
		if sorted {
			second = filepath.Join(out, "values_01_02_%.sam")
		}
		for path, name := range map[string]string{filepath.Join(out, "values_00_-05_%.sam"): "a", second: "b"} {
			data, err := os.ReadFile(path)
			if err != nil || !strings.Contains(string(data), "\n"+name+"\t") || bytes.Count(data, []byte("\tXA:i:")) != 1 {
				t.Fatalf("%s: %v %q", path, err, data)
			}
		}
	}
	for _, args := range [][]string{{"-p", "21"}, {"-M", "0"}, {"-f", "bad_%x"}, {"-f", filepath.Join(dir, "group_%#.sam")}} {
		_, _, status := runSam(t, bin, append(append([]string{"split"}, args...), src)...)
		if status != 1 {
			t.Errorf("expected failure for %v, got %d", args, status)
		}
	}
}

func TestSplitUpstream(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable")
	}
	up, err = filepath.Abs(up)
	if err != nil {
		t.Fatal(err)
	}
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	src := filepath.Join(dir, "groups.sam")
	data := "@HD\tVN:1.6\n@SQ\tSN:c\tLN:10\n@RG\tID:g\tSM:S\n@RG\tID:empty\n" +
		"a\t0\tc\t1\t50\t1M\t*\t0\t0\tA\tI\tRG:Z:g\n" +
		"b\t0\tc\t2\t10\t1M\t*\t0\t0\tC\tI\tRG:Z:new\n"
	if err := os.WriteFile(src, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	compare := func(t *testing.T, path string, args ...string) {
		t.Helper()
		run := func(exe string) map[string][]byte {
			out := t.TempDir()
			cmd := exec.Command(exe, append(append([]string{"split", "--no-PG"}, args...), path)...)
			cmd.Dir = out
			if msg, e := cmd.CombinedOutput(); e != nil {
				t.Fatalf("%s: %v %s", exe, e, msg)
			}
			files, e := os.ReadDir(out)
			if e != nil {
				t.Fatal(e)
			}
			result := map[string][]byte{}
			for _, entry := range files {
				name := entry.Name()
				if strings.HasSuffix(name, ".csi") || strings.HasSuffix(name, ".crai") {
					result[name] = nil
					continue
				}
				digest := sha256.New()
				decode := exec.Command(up, "view", "--no-PG", "-h", filepath.Join(out, name))
				decode.Stdout = digest
				if e := decode.Run(); e != nil {
					t.Fatalf("decode %s: %v", name, e)
				}
				result[name] = digest.Sum(nil)
			}
			return result
		}
		if !reflect.DeepEqual(run(up), run(bin)) {
			t.Errorf("different filenames or decoded output for %v", args)
		}
	}
	compare(t, src, "-v", "-u", "unknown.sam", "-h", src, "-p", "3", "--output-fmt", "sam")
	compare(t, src, "-d", "RG", "-u", "unknown.bam", "--write-index", "--output-fmt-option", "level=1")
	compare(t, src, "-d", "RG", "--input-fmt-option", "filter=mapq>20", "--output-fmt", "cram,no_ref=1")
	// Opt in to the full real-data check. Compare streams by digest rather
	// than retaining whole chromosomes in memory.
	if root := os.Getenv("SAMTOOLS_SPLIT_CHR20"); root != "" {
		root, err = filepath.Abs(root)
		if err != nil {
			t.Fatal(err)
		}
		for _, ext := range []string{"bam", "cram"} {
			t.Run(ext, func(t *testing.T) {
				compare(t, filepath.Join(root, "chr20."+ext), "-d", "PG", "-p", "3", "-M", "8", "-@2", "-f", "grp_%#.bam", "-u", "other.bam", "--reference", filepath.Join(root, "chr20.ref.fa"))
			})
		}
	}
}
