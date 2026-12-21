package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestViewUpstreamSelection(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	if v, _, status := runSam(t, up, "--version-only"); status != 0 || !strings.HasPrefix(v, "1.25+") {
		t.Skipf("requires samtools 1.25, found %q", v)
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	src := filepath.Join(dir, "reads.sam")
	const data = `@HD	VN:1.6	SO:coordinate
@SQ	SN:c	LN:100	UR:file:///test.fa
@RG	ID:a	SM:x	LB:L1
@RG	ID:b	SM:y	LB:L2
@RG	ID:c	SM:z	LB:L3
a	0	c	1	60	1M	*	0	0	A	I	RG:Z:a	NM:i:0
b	16	c	2	20	1M	*	0	0	T	I	RG:Z:b	NM:i:1
c	0	c	3	30	1M	*	0	0	C	I	RG:Z:c
d	0	c	4	50	1M	*	0	0	G	I
`
	if err := os.WriteFile(src, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	groups := filepath.Join(dir, "groups")
	if err := os.WriteFile(groups, []byte("b\n"), 0600); err != nil {
		t.Fatal(err)
	}
	for _, args := range [][]string{
		{"-h", "-r", "a", "-r", "b", "-n"}, {"-h", "-R", groups, "-r", "a"}, {"-h", "-R", "^" + groups},
		{"-x", "^RG"}, {"-x", "NM", "--keep-tag", "NM"}, {"-l", "L1", "-e", "mapq >= 50"},
		{"-p", "-q40", "--add-flags", "QCFAIL"}, {"-H", "--remove-ur"}, {"--no-header", "--rf", "REVERSE,READ1"},
		{"-s", "17.3"}, {"--subsample", "0.3", "--subsample-seed", "17"},
	} {
		argv := append(append([]string{"view", "--no-PG"}, args...), src)
		want, msg, code := runSam(t, up, argv...)
		if code != 0 {
			t.Fatalf("upstream %v: %s", args, msg)
		}
		got, msg, code := runSam(t, ours, argv...)
		if code != 0 || got != want {
			t.Errorf("%v: got %q status %d (%s), want %q", args, got, code, msg, want)
		}
	}
	for _, bin := range []string{up, ours} {
		header, msg, status := runSam(t, bin, "view", "-H", src)
		if status != 0 || !strings.Contains(header, "@PG\tID:samtools\tPN:samtools\tVN:") || !strings.Contains(header, "\tCL:"+bin+" view -H "+src+"\n") {
			t.Errorf("missing program provenance: %q (%s)", header, msg)
		}
	}
}
