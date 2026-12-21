package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestDepthSelection(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	write := func(name, content string) string {
		p := filepath.Join(dir, name)
		if err := os.WriteFile(p, []byte(content), 0600); err != nil {
			t.Fatal(err)
		}
		return p
	}
	src := write("sample.sam", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:unused\tLN:3\n@SQ\tSN:c\tLN:20\n"+
		"a\t99\tc\t3\t45\t3M1D2M\t=\t6\t10\tAACGT\tIII!!\n"+
		"a\t147\tc\t6\t60\t3M1D3M\t=\t3\t-10\tGAACGT\tIIIII!\n"+
		"b\t2048\tc\t15\t50\t3S2M\t*\t0\t0\tAACCG\tIIIII\n"+
		"d\t512\tc\t18\t30\t2M\t*\t0\t0\tAC\tII\n")
	bed := write("regions.bed", "unused\t0\t2\nc\t5\t10\n")
	list := write("files", src+"\n"+src+"\n")
	for _, tc := range []struct {
		args []string
		want string
	}{
		{[]string{"-sJ", "-q20", "-b", bed, src}, "c\t6\t0\nc\t7\t0\nc\t8\t0\nc\t9\t1\nc\t10\t1\n"},
		{[]string{"-a", "-G", "0xffff", "-b", bed, src}, ""},
		{[]string{"-g", "QCFAIL", "--incl-flags", "QCFAIL,SUPPLEMENTARY", "-l", "2", "-f", list}, "c\t15\t1\t1\nc\t16\t1\t1\nc\t18\t1\t1\nc\t19\t1\t1\n"},
		{[]string{"--require-flags", "SUPPLEMENTARY", "-l3", src}, ""},
	} {
		got, msg, status := runSam(t, bin, append([]string{"depth"}, tc.args...)...)
		if status != 0 || got != tc.want {
			t.Errorf("%v: %d got %q want %q %s", tc.args, status, got, tc.want, msg)
		}
	}
	t.Run("Upstream", func(t *testing.T) {
		up, err := exec.LookPath("samtools")
		if err != nil {
			t.Skip("upstream unavailable")
		}
		bam := filepath.Join(dir, "sample.bam")
		idx := filepath.Join(dir, "custom.bai")
		for _, args := range [][]string{{"view", "-b", "-o", bam, src}, {"index", bam, idx}} {
			if _, msg, code := runSam(t, up, args...); code != 0 {
				t.Fatal(msg)
			}
		}
		for _, opts := range [][]string{
			{"-sJ", "-q20", bam, bam}, {"-aa", "-b", bed, bam}, {"-g", "QCFAIL", "-G", "SUPPLEMENTARY", bam},
			{"-H", "-X", "-r", "c:6-16", "-b", bed, bam, idx}, {"-sJ", "-a", "-r", "c:5-10", "-X", bam, idx},
			{"--incl-flags", "READ1,READ2", "--require-flags", "PAIRED", "-d1", "-m1", bam},
			{"-H", "-f", list}, {"--input-fmt-option", "filter=mapq>45", bam},
		} {
			args := append([]string{"depth"}, opts...)
			want, wmsg, wc := runSam(t, up, args...)
			got, msg, gc := runSam(t, bin, args...)
			if gc != 0 || wc != 0 || got != want {
				t.Errorf("%s: upstream %q %s ours %q %s", strings.Join(args, " "), want, wmsg, got, msg)
			}
		}
	})
}
