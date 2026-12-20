package alnio

import (
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func TestCRAMReaderOptions(t *testing.T) {
	path := filepath.Join(samtoolsTestDir, "quickcheck/7.quickcheck.cram30.ok.cram")
	if _, err := os.Stat(path); os.IsNotExist(err) {
		t.Skip("requires samtools reference-backed CRAM fixture")
	}
	wrong := filepath.Join(t.TempDir(), "wrong.fa")
	if err := os.WriteFile(wrong, []byte(">17\n"+strings.Repeat("A", 4200)+"\n"), 0600); err != nil {
		t.Fatal(err)
	}
	for _, threads := range []int{0, 3} {
		for _, ignore := range []bool{false, true} {
			rd, err := OpenReaderThreaded(path, wrong, threads)
			if err != nil {
				t.Fatal(err)
			}
			defer rd.Close()
			options, ok := rd.(interface {
				SetIgnoreMD5(bool)
				SetRequiredFields(int) error
			})
			if !ok {
				t.Fatalf("%T does not forward CRAM reader options", rd)
			}
			options.SetIgnoreMD5(ignore)
			if err := options.SetRequiredFields(512); err != nil {
				t.Fatal(err)
			}
			rec, err := rd.Read()
			if !ignore {
				if err == nil || !strings.Contains(err.Error(), "MD5 mismatch") {
					t.Fatalf("threads %d: got %v, want reference mismatch", threads, err)
				}
			} else if err != nil || rec.QName != "?" || rec.MapQ != 40 || len(rec.Seq) == 0 {
				t.Fatalf("threads %d: unexpected projected read %+v, err %v", threads, rec, err)
			}
		}
	}
}
