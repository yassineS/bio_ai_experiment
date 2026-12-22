package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"testing"
)

func TestChecksumInputUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable")
	}
	dir := t.TempDir()
	input := filepath.Join(dir, "reads.sam")
	ref := filepath.Join(dir, "ref.fa")
	cram := filepath.Join(dir, "reads.cram")
	for path, data := range map[string]string{
		input: "@HD\tVN:1.6\n@SQ\tSN:x\tLN:8\nr1\t0\tx\t1\t20\t4M\t*\t0\t0\tACGT\tHHHH\nr2\t0\tx\t5\t60\t4M\t*\t0\t0\tACGA\tIIII\n",
		ref:   ">x\nACGTACGT\n",
	} {
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
	}
	if _, _, rc := runSam(t, upstream, "checksum", input); rc != 0 {
		t.Skip("samtools checksum unavailable")
	}
	if _, msg, rc := runSam(t, upstream, "view", "-C", "-T", ref, "-o", cram, input); rc != 0 {
		t.Fatal(msg)
	}
	ours := buildSamtoolsCLI(t)
	for _, c := range []struct {
		name string
		args []string
	}{
		{"filter", []string{"-PCMOcqTv", "--input-fmt-option", "filter=mapq>=50", input}},
		{"tags", []string{"-t", "MD,NM", "--input-fmt-option", "decode_md=0", "--input-fmt-option", "reference=" + ref, cram}},
		{"fields", []string{"--input-fmt-option", "required_fields=511", "--input-fmt-option", "reference=" + ref, "-@2", cram}},
		{"limit", []string{"--count", "1", "--input-fmt-option", "nthreads=2", "-a", input}},
	} {
		t.Run(c.name, func(t *testing.T) {
			args := append([]string{"checksum"}, c.args...)
			want, we, wc := runSam(t, upstream, args...)
			got, ge, gc := runSam(t, ours, args...)
			if wc != 0 || gc != 0 || want == "" || want != got {
				t.Fatalf("upstream (%d): %s%s\nours (%d): %s%s", wc, we, want, gc, ge, got)
			}
		})
	}
}
