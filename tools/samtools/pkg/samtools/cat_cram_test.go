package samtools

import (
	"bytes"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestCatCRAMPartitions(t *testing.T) {
	h, err := sam.ParseHeaderText("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n")
	if err != nil {
		t.Fatal(err)
	}
	dir := t.TempDir()
	path := filepath.Join(dir, "input.cram")
	var input bytes.Buffer
	w, err := cram.NewRecordWriterOpts(&input, h, cram.WriterOptions{RecordsPerSlice: 2})
	if err != nil {
		t.Fatal(err)
	}
	cigar, err := sam.ParseCigar("1M")
	if err != nil {
		t.Fatal(err)
	}
	for i := 1; i <= 10; i++ {
		if err := w.Write(&sam.Record{QName: fmt.Sprint(i), RName: "c", Pos: int64(i), Cigar: cigar, Seq: "A", Qual: []byte{30}, RNext: "*"}); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(path, input.Bytes(), 0600); err != nil {
		t.Fatal(err)
	}
	if err := IndexFile(path, "", IndexOptions{}); err != nil {
		t.Fatal(err)
	}
	var report bytes.Buffer
	if err := CatFiles([]string{path}, &report, CatOptions{Query: true}); err != nil || report.String() != path+"\t5\t0\t4\n" {
		t.Fatalf("query %q, %v", report.String(), err)
	}
	for _, tc := range []struct {
		opt  CatOptions
		want string
	}{
		{CatOptions{Part: "1/2"}, "[1 2 3 4]"},
		{CatOptions{Part: "2/2"}, "[5 6 7 8 9 10]"},
		{CatOptions{Region: "#:1-3", Part: "2/2"}, "[5 6 7 8]"},
		{CatOptions{Region: "c:4-5"}, "[4 5]"},
		{CatOptions{Region: "c:4-5", Fast: true}, "[3 4 5 6]"},
	} {
		var out bytes.Buffer
		if err := CatFiles([]string{path}, &out, tc.opt); err != nil {
			t.Fatal(err)
		}
		r, err := cram.NewRecordReader(&out)
		if err != nil {
			t.Fatal(err)
		}
		var got []string
		for {
			rec, err := r.Read()
			if err == io.EOF {
				break
			}
			if err != nil {
				t.Fatal(err)
			}
			got = append(got, rec.QName)
		}
		r.Close()
		if fmt.Sprint(got) != tc.want {
			t.Errorf("%+v: got %v, want %s", tc.opt, got, tc.want)
		}
	}
	for _, opt := range []CatOptions{{Part: "1/0"}, {Region: "#:0-5"}, {Region: "unknown:1-5"}} {
		if err := CatFiles([]string{path}, io.Discard, opt); err == nil {
			t.Errorf("accepted %+v", opt)
		}
	}
}
