package samtools

import (
	"bytes"
	"strings"
	"testing"
)

func TestReheaderDictionary(t *testing.T) {
	const header = "@SQ\tSN:old\tLN:50\n"
	bam := localSAMToBAM(t, header+"r\t0\told\t1\t60\t2M\t*\t0\t0\tAC\tII\n")
	for _, suffix := range []string{"@RG\tSM:noid", "@PG\tPN:noid", "@ZZ\tAA:x", "@SQ\tSN:old\tLN:10", "@SQ\tSN:x", "@SQ\tLN:20"} {
		var out bytes.Buffer
		if err := Reheader(bytes.NewReader(bam), &out, ReheaderOptions{HeaderText: header + suffix + "\n"}); err == nil || out.Len() != 0 {
			t.Errorf("accepted malformed line %q or wrote partial output", suffix)
		}
	}
	const replacement = "@SQ\tSN:new\tLN:50\n@SQ\tSN:extra\tLN:10\n"
	var out bytes.Buffer
	if err := Reheader(bytes.NewReader(bam), &out, ReheaderOptions{HeaderText: replacement, NoPG: true}); err != nil {
		t.Fatal(err)
	}
	reader, err := newBAMReader(out.Bytes())
	if err != nil {
		t.Fatal(err)
	}
	if reader.Header().Text() != replacement {
		t.Fatal(reader.Header().Text())
	}
	if rec, err := reader.Read(); err != nil || rec.RName != "new" {
		t.Fatalf("read %v, %v", rec, err)
	}
}

func TestReheaderCommandFailure(t *testing.T) {
	bam := localSAMToBAM(t, "@SQ\tSN:a\tLN:50\n")
	var out bytes.Buffer
	err := Reheader(bytes.NewReader(bam), &out, ReheaderOptions{Command: "cat; exit 4"})
	if err == nil || !strings.Contains(err.Error(), "exit status 4") || out.Len() != 0 {
		t.Fatalf("got %v, %d bytes", err, out.Len())
	}
}
