package samtools

import (
	"bytes"
	"compress/gzip"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestSamplesUpstream(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	p := filepath.Join(t.TempDir(), "groups.sam")
	for _, n := range []int{0, 1, 4, 7, 35} {
		var s strings.Builder
		s.WriteString("@HD\tVN:1.6\n@SQ\tSN:r\tLN:5\n")
		for i := 0; i < n*2; i++ {
			fmt.Fprintf(&s, "@RG\tID:%d\tSM:sample%d\n", i, i%n)
		}
		if err := os.WriteFile(p, []byte(s.String()), 0600); err != nil {
			t.Fatal(err)
		}
		want, err := exec.Command(bin, "samples", "-hi", p).Output()
		if err != nil {
			t.Fatal(err)
		}
		var out bytes.Buffer
		if err := Samples(nil, strings.NewReader(p+"\n"), &out, SamplesOptions{Header: true, Index: true, Tag: "SM"}); err != nil {
			t.Fatal(err)
		}
		if !bytes.Equal(out.Bytes(), want) {
			t.Fatalf("groups %d: got %q, want %q", n, out.String(), want)
		}
	}
}

func TestSamplesIndexSelection(t *testing.T) {
	p := filepath.Join(t.TempDir(), "groups.sam")
	write := func(name, data string) {
		t.Helper()
		if err := os.WriteFile(name, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
	}
	write(p, "@HD\tVN:1.6\n@SQ\tSN:r\tLN:5\n")
	write(p+".bai", "BAI\x01\x00\x00\x00\x00")
	write(p+".csi", "bad")
	if sampleIndexed(p, "", false) {
		t.Fatal("a corrupt CSI must mask the BAI")
	}
	write(p+".crai", "0\t1\t5\t100\t2\t10\n")
	if !sampleIndexed(p, "", true) {
		t.Fatal("plain CRAI was not recognized")
	}
	var input, out bytes.Buffer
	gz := gzip.NewWriter(&input)
	path := p + "##idx##" + p + ".bai"
	if _, err := fmt.Fprintln(gz, path); err != nil {
		t.Fatal(err)
	}
	if err := gz.Close(); err != nil {
		t.Fatal(err)
	}
	if err := Samples(nil, &input, &out, SamplesOptions{Tag: "SM", Index: true}); err != nil {
		t.Fatal(err)
	}
	if got := out.String(); got != ".\t"+path+"\tY\n" {
		t.Fatalf("got %q", got)
	}
}

func TestSamplesValidateBeforeOpeningOutput(t *testing.T) {
	p := filepath.Join(t.TempDir(), "out")
	if err := os.WriteFile(p, []byte("saved"), 0600); err != nil {
		t.Fatal(err)
	}
	for _, o := range []SamplesOptions{{Tag: "x"}, {Tag: "SM", References: []string{p + ".missing"}}} {
		o.OutputPath = p
		if err := Samples([]string{p}, nil, nil, o); err == nil {
			t.Fatal("expected invalid option error")
		}
		if got, err := os.ReadFile(p); err != nil || string(got) != "saved" {
			t.Fatalf("output %q, error %v", got, err)
		}
	}
}
