package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestImportUpstreamOptions(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("samtools unavailable")
	}
	help, usage, _ := runSam(t, upstream, "import", "-h")
	if !strings.Contains(help+usage, "--allow-empty") {
		t.Skip("requires upstream import with -E")
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	file := func(name, data string) string {
		p := filepath.Join(dir, name+".fq")
		if err := os.WriteFile(p, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	r1 := file("r1", "@a:1:2:3:4:5:6:AC+GT 1:Y:0:ACTG\nAC\n+\nII\n")
	r2 := file("r2", "@a:1:2:3:4:5:6:AC+GT 2:N:0:0\nGT\n+\nII\n")
	idx := file("index", "@i\nTT\n+\nEF\n")
	sra := file("sra", "@SRR.1 name/2 NM:i:3 XX:Z:other\nTG\n+\nII\n")
	empty := file("empty", "")
	t.Run("documented UMI alias", func(t *testing.T) {
		want, _, wc := runSam(t, upstream, "import", "--no-PG", "-U", r1)
		got, _, gc := runSam(t, ours, "import", "--no-PG", "--UMI", r1)
		if wc != 0 || gc != 0 || !strings.Contains(want, "RX:Z:AC-GT") || got != want {
			t.Fatalf("got %q want %q", got, want)
		}
	})
	for _, c := range []struct {
		name string
		args []string
		fail bool
	}{
		{"single", []string{"-0", r1}, false},
		{"casava", []string{"-iU", "--UMI-tag", "ZU", "--barcode-tag", "XB", r1, r2}, false},
		{"tags", []string{"--name2", "-T", "NM", "--order", "XI:4", "-r", "ID:x", "-r", "SM:y", "-s", sra}, false},
		{"read-options", []string{"--input-fmt-option", "fastq_aux=*", "--input-fmt-option", "fastq_name2", sra}, false},
		{"index", []string{"--i1", idx, "--r1", r1, "--r2", r2}, false},
		{"dual", []string{"--i1", idx, "--i2", idx, "-b", "--quality-tag", "XQ", "--barcode-tag", "XB", "--rg", "x", "--order", "XI", r1, r2}, false},
		{"mixed", []string{"--umi", "-1", r1, "-2", r2, "-0", sra, "-s", idx}, false},
		{"empty", []string{"--allow-empty", empty}, false},
		{"reject-empty", []string{empty}, true},
	} {
		t.Run(c.name, func(t *testing.T) {
			args := append([]string{"import", "--no-PG"}, c.args...)
			want, we, wc := runSam(t, upstream, args...)
			got, ge, gc := runSam(t, ours, args...)
			if (wc != 0) != c.fail || wc != gc || !c.fail && want != got {
				t.Fatalf("upstream (%d): %s%s\nours (%d): %s%s", wc, we, want, gc, ge, got)
			}
		})
	}
	for _, format := range []string{"bam", "bam,level=1", "cram,no_ref"} {
		t.Run(format, func(t *testing.T) {
			decode := func(bin string) string {
				p := filepath.Join(t.TempDir(), "out")
				args := []string{"import", "--no-PG", "-O", format, "-o", p, "-@2"}
				if format == "bam" {
					args = append(args, "-u", "--output-fmt-option", "level=0")
				}
				_, msg, rc := runSam(t, bin, append(args, r1, r2)...)
				if rc != 0 {
					t.Fatal(msg)
				}
				data, msg, rc := runSam(t, upstream, "view", "--no-PG", "-h", p)
				if rc != 0 {
					t.Fatal(msg)
				}
				return data
			}
			if want, got := decode(upstream), decode(ours); want != got {
				t.Fatalf("want %s got %s", want, got)
			}
		})
	}
}
