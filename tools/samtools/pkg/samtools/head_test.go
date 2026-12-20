package samtools

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestHeadLimits(t *testing.T) {
	const hd = "@HD\tVN:1.6\n"
	const sq = "@SQ\tSN:r\tLN:10\n"
	const rec = "x\t0\tr\t1\t60\t1M\t*\t0\t0\tA\tI\n"
	path := filepath.Join(t.TempDir(), "test.sam")
	if err := os.WriteFile(path, []byte(hd+sq+rec+"broken\n"), 0600); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		h, n uint64
		want string
		fail bool
	}{
		{0, 0, "", false}, {99, 0, hd + sq, false}, {0, 1, rec, false}, {1, 1, hd + rec, false}, {1, 2, hd + rec, true},
	} {
		var out bytes.Buffer
		err := Head(path, &out, HeadOptions{Headers: tc.h, Records: tc.n})
		if (err != nil) != tc.fail || out.String() != tc.want {
			t.Errorf("%+v: got %q, err %v", tc, out.String(), err)
		}
	}
}

func TestHeadCRAMUpstream(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	dir := t.TempDir()
	ref := filepath.Join(dir, "ref.fa")
	path := filepath.Join(dir, "in.cram")
	if err := os.WriteFile(ref, []byte(">chr\nACGTACGTACGT\n"), 0600); err != nil {
		t.Fatal(err)
	}
	cmd := exec.Command(bin, "view", "-C", "-T", ref, "-o", path, "-")
	cmd.Stdin = strings.NewReader("@HD\tVN:1.6\n@SQ\tSN:chr\tLN:12\na\t0\tchr\t1\t40\t4M\t*\t0\t0\tACAT\t!!!!\n")
	if out, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("encode: %v: %s", err, out)
	}
	for _, decode := range []string{"0", "1"} {
		want, err := exec.Command(bin, "head", "-h0", "-n1", "--input-fmt-option", "decode_md="+decode, path).Output()
		if err != nil {
			t.Fatal(err)
		}
		if !bytes.Contains(want, []byte("ACAT")) {
			t.Fatalf("unexpected reference: %s", want)
		}
		if err := os.Remove(ref + ".fai"); err != nil && !os.IsNotExist(err) {
			t.Fatal(err)
		}
		for _, workers := range []int{0, 2} {
			var out bytes.Buffer
			if err := Head(path, &out, HeadOptions{Records: 1, Threads: workers, SkipMDNM: decode == "0"}); err != nil {
				t.Fatal(err)
			}
			if !bytes.Equal(out.Bytes(), want) {
				t.Errorf("decode_md=%s workers=%d: got %q, want %q", decode, workers, out.String(), want)
			}
		}
	}
}

func TestHeadLocalReference(t *testing.T) {
	ref := filepath.Join(t.TempDir(), "ref.fa")
	if err := os.WriteFile(ref, []byte(">chr\nA\n"), 0600); err != nil {
		t.Fatal(err)
	}
	for uri, want := range map[string]string{"file://" + ref: ref, ref: ref, "https://example.invalid/ref.fa": "", "file:///missing/none": "", "": ""} {
		hdr := &sam.Header{Refs: []sam.Reference{{Extra: []sam.HeaderField{{Tag: "UR", Value: uri}}}}}
		if got := localHeaderReference(hdr); got != want {
			t.Errorf("%q: got %q, want %q", uri, got, want)
		}
	}
}
