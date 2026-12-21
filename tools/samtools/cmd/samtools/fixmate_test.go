package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestFixmateUpstreamGroups(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	v, _, code := runSam(t, up, "--version-only")
	if code != 0 || !strings.HasPrefix(v, "1.25+") {
		t.Skipf("requires samtools 1.25, found %q", v)
	}
	ours := buildSamtoolsCLI(t)
	path := filepath.Join(t.TempDir(), "groups.sam")
	const data = `@HD	VN:1.6	SO:queryname
@SQ	SN:c	LN:1000
A	99	c	1	30	8M	=	25	0	CCCCCCCC	IIIIIIII	MM:Z:C+m,0,1,2,0;	ML:B:C,80,90,100,110
A	2147	c	10	60	2H4M2H	=	25	0	CCCC	IIII	MM:Z:C+m,0,1,2,0;	ML:B:C,80,90,100,110
A	147	c	25	55	8M	=	1	0	TTTTTTTT	IIIIIIII
B	0	c	1	20	4M	*	0	0	CCCC	IIII	MM:Z:C+m,9;	ML:B:C,42
C	0	c	2	50	4M	*	0	0	ACGT	IIII	MN:i:8	ML:B:C,100
D	0	c	3	60	4M	*	0	0	ACGT	IIII	Mm:Z:C+m,0;	Ml:B:C,150
E	0	c	4	30	4M	*	0	0	ACGT	IIII	MM:Z:C+m,0;	ML:B:C,10	MN:i:8
F	67	c	50	30	4M	=	55	0	ACGT	IIII	MC:Z:67M	NM:i:0
F	131	c	55	30	4M	=	50	0	ACGT	IIII
G	73	c	25	60	4M	*	0	0	ACGT	IIII
G	133	*	0	0	*	c	25	0	GCTA	*
H	0	c	15	20	4M	*	0	0	CCCC	IIII	MM:Z:C+m,0,1;	ML:B:C,40
I	0	c	1	60	4M	*	0	0	ACGT	IIII	MM:Z:A+m,0;C+h,0;	ML:B:C,20,80
`
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	for _, flags := range [][]string{nil, {"-mMc"}, {"-M"}, {"-pMrcm"}, {"-z", "off", "-r"}, {"-z", "all", "-c"}, {"-@2", "--input-fmt-option", "filter=mapq>=30"}} {
		args := append([]string{"fixmate", "--no-PG", "-O", "sam"}, flags...)
		args = append(args, path, "-")
		want, msg, status := runSam(t, up, args...)
		if status != 0 {
			t.Fatalf("upstream %v: %s", flags, msg)
		}
		got, msg, status := runSam(t, ours, args...)
		if status != 0 || got != want {
			t.Errorf("%v: got %q status %d (%s), want %q", flags, got, status, msg, want)
		}
	}
}

func TestFixmateInvalidSanitizePreservesOutput(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	d := t.TempDir()
	src, dst := filepath.Join(d, "in.sam"), filepath.Join(d, "out.sam")
	for path, data := range map[string]string{src: "@SQ\tSN:c\tLN:100\n", dst: "preserve"} {
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
	}
	if _, _, status := runSam(t, bin, "fixmate", "-z", "bogus", src, dst); status == 0 {
		t.Fatal("accepted invalid sanitize option")
	}
	if data, err := os.ReadFile(dst); err != nil || string(data) != "preserve" {
		t.Fatalf("output changed: %q (%v)", data, err)
	}
}
