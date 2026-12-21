package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestMpileupTextColumns(t *testing.T) {
	exe := buildSamtoolsCLI(t)
	dir := t.TempDir()
	write := func(name, data string) string {
		p := filepath.Join(dir, name)
		if err := os.WriteFile(p, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	sam := write("mods.sam", "@SQ\tSN:c\tLN:12\n"+
		"x\t0\tc\t2\t30\t2M1I1M1D2M\t*\t0\t0\tACCGTT\tIIIIII\tMM:Z:C+mh,0,0;T-a,1;\tML:B:C,12,34,56,78,90\tRG:Z:a\n"+
		"y\t16\tc\t2\t30\t6M\t*\t0\t0\tAACGGT\tIIIIII\tMM:Z:C+mh,0,0;T-a,1;\tML:B:C,12,34,56,78,90\n")
	rg := write("exclude", "a\n")
	bed := write("positions", "c\t0\t5\n")
	list := write("files", sam+"\n")
	got, msg, rc := runSam(t, exe, "mpileup", "-M", "--output-extra", "FLAG,QNAME,RG", "--output-empty", "?", "--no-output-ends", sam)
	if rc != 0 || !strings.Contains(got, "c\t3\tN\t2\tC[+m12+h34]+1C[+m56+h78]a\tII\tx,y\t0,16\ta,?\n") {
		t.Fatalf("%d %s %q", rc, msg, got)
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("samtools not installed")
		}
		for _, spec := range []string{"-M", "-6 -Q0", "-d1 -sO", "-a -M --no-output-ins-mods", "--no-output-ins --no-output-del --no-output-ends", "--no-output-ins --no-output-ins --no-output-del --no-output-del", "--reverse-del --output-BP-5 --output-MQ", "--output-extra FLAG,QNAME,RLEN,MAPQ,ENDPOS,POS,RNAME,RNEXT,PNEXT,RG,ML --output-empty ? --output-sep :", "--ff REVERSE", "--rf REVERSE", "--incl-flags 16 --excl-flags 0", "--ff INVALID", "-EB", "-R -G " + rg, "-l " + bed, "-a -l " + bed, "-b " + list} {
			args := append([]string{"mpileup"}, strings.Fields(spec)...)
			if !strings.HasPrefix(spec, "-b ") {
				args = append(args, sam)
			}
			x, _, a := runSam(t, up, args...)
			y, stderr, b := runSam(t, exe, args...)
			if a != b || x != y {
				t.Errorf("%s: upstream %d %q ours %d %q %s", spec, a, x, b, y, stderr)
			}
		}
	})
}
