package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
)

func TestFastqReadExport(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	in := filepath.Join(dir, "reads.sam")
	data := "@SQ\tSN:c\tLN:50\n" +
		"a\t65\tc\t1\t20\t1S2M2S\t*\t0\t0\tACGTG\t*\n" +
		"a\t65\tc\t1\t20\t1S2M2S\t*\t0\t0\tACGTG\tABCDE\tRX:Z:AA-TT\tBC:Z:ACT-GA\tQT:Z:ABC DE\tNM:i:1\tOQ:Z:12345\n" +
		"a\t145\tc\t5\t20\t2S3M\t*\t0\t0\tACGTG\tABCDE\n" +
		"b\t16\tc\t1\t20\t2S3M\t*\t0\t0\tACGTG\t*\n" +
		"c\t65\tc\t1\t20\t2M\t*\t0\t0\tAA\t!!\tBC:Z:AG\n"
	if err := os.WriteFile(in, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	got, msg, rc := runSam(t, bin, "bam2fq", "--rf", "192", "-UO", "--no-sc", "-T", "s0", in)
	want := "@a:AA+TT/1\ts0:Z:1S2M2S:ATG:145\nCG\n+\n23\n@a/2\ts0:Z:3M2S:GT:BA\nCAC\n+\nEDC\n@c/1\nAA\n+\n!!\n"
	if rc != 0 || got != want {
		t.Fatalf("%d %s: %q", rc, msg, got)
	}
	// Upstream 1.25 reuses the original name buffer after replacing a
	// missing-quality representative. It drops c even though view -f65
	// selects a, a, c. Preserve both distinct names.
	got, msg, rc = runSam(t, bin, "fastq", "-F0", "-f1", "-f64", "-N", "-t", in)
	if rc != 0 || !strings.HasSuffix(got, "@c/1\tBC:Z:AG\nAA\n+\n!!\n") || strings.Count(got, "@a/1") != 1 {
		t.Fatalf("%d %s: %q", rc, msg, got)
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools not installed")
		}
		for _, flags := range []string{"", "-UO --no-sc -T s0 --rf 192", "-F0 -f1 -f128 -N -t", "-d NM:1 -T *", "--no-sc --no-sc-bkp -n", "-i --index-format i*i* --i1 :one --i2 :two -v30 -t", "-1 :r1 -2 :r2 -0 :other -s :single", "-o :both -N -s :single", "-i", "--rf READ1"} {
			run := func(exe, command string) (int, map[string]string) {
				d := t.TempDir()
				args := strings.Fields(flags)
				for i, s := range args {
					if strings.HasPrefix(s, ":") {
						args[i] = filepath.Join(d, s[1:])
					}
				}
				out, _, status := runSam(t, exe, append(append([]string{command}, args...), in)...)
				files := map[string]string{"stdout": out}
				entries, e := os.ReadDir(d)
				if e != nil {
					t.Fatal(e)
				}
				for _, entry := range entries {
					b, e := os.ReadFile(filepath.Join(d, entry.Name()))
					if e != nil {
						t.Fatal(e)
					}
					files[entry.Name()] = string(b)
				}
				return status, files
			}
			for _, command := range []string{"fastq", "fasta"} {
				a, x := run(up, command)
				b, y := run(bin, command)
				if a != b || !reflect.DeepEqual(x, y) {
					t.Errorf("%s %s: upstream %d %q, ours %d %q", command, flags, a, x, b, y)
				}
			}
		}
	})
}
