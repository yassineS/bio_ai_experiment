package cram

import (
	"bytes"
	"os/exec"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestRequiredFieldsZero(t *testing.T) {
	var buf bytes.Buffer
	cigar, err := sam.ParseCigar("4M")
	if err != nil {
		t.Fatal(err)
	}
	r := &sam.Record{QName: "a", RName: "chr1", Pos: 5, MapQ: 37, Cigar: cigar, Seq: "ATCG", Aux: []sam.Aux{{Tag: "ZZ", Type: 'Z', Value: "value"}}}
	if err := WriteCRAM(&buf, writerTestHeader(), []*sam.Record{r}); err != nil {
		t.Fatal(err)
	}
	rr, err := NewRecordReader(bytes.NewReader(buf.Bytes()))
	if err != nil {
		t.Fatal(err)
	}
	defer rr.Close()
	for _, invalid := range []int{-1, 8192} {
		if err := rr.SetRequiredFields(invalid); err == nil {
			t.Fatalf("accepted invalid mask %d", invalid)
		}
	}
	if err := rr.SetRequiredFields(0); err != nil {
		t.Fatal(err)
	}
	got, err := rr.Read()
	if err != nil {
		t.Fatal(err)
	}
	if got.QName != "?" || got.MapQ != 37 || got.Cigar.String() != "4M" || got.Pos != 5 || got.Seq != "" || len(got.Aux) != 1 {
		t.Fatalf("sequential mask 0: %+v", got)
	}
	if err := rr.SetRequiredFields(6); err == nil {
		t.Fatal("changed field mask after first record")
	}
	entries, err := BuildCRAI(bytes.NewReader(buf.Bytes()))
	if err != nil {
		t.Fatal(err)
	}
	rg, err := NewRegionReader(bytes.NewReader(buf.Bytes()), &CRAIIndex{Entries: entries})
	if err != nil {
		t.Fatal(err)
	}
	defer rg.Close()
	if err := rg.SetRequiredFields(0); err != nil {
		t.Fatal(err)
	}
	hits, err := rg.Query(region.ResolvedRegion{RefID: 0, Beg0: 4, End0: 5})
	if err != nil {
		t.Fatal(err)
	}
	if len(hits) != 1 {
		t.Fatalf("indexed mask 0: %d hits, want 1", len(hits))
	}
	indexed := hits[0]
	if indexed.MapQ != 40 || indexed.Pos != 5 || len(indexed.Cigar) != 0 || len(indexed.Aux) != 0 {
		t.Fatalf("indexed mask 0: %+v", indexed)
	}
}

func TestRequiredFieldsUpstream(t *testing.T) {
	st := upstreamSamtoolsCram(t)
	ref := writeFASTA(t, "c", "ACTGTATTTTATTTGCGAGC")
	path := filepath.Join(t.TempDir(), "pairs.cram")
	cmd := exec.Command(st, "view", "-CT", ref, "-o", path, "-")
	cmd.Stdin = strings.NewReader("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:20\n@RG\tID:g\tSM:s\n" +
		"p\t99\tc\t1\t55\t5M\t=\t7\t11\tACTGT\tIIIII\tRG:Z:g\tZZ:i:3\n" +
		"p\t147\tc\t7\t5\t5M\t=\t1\t-11\tATTTT\t!!!!!\tRG:Z:g\n")
	if out, err := cmd.CombinedOutput(); err != nil {
		t.Fatalf("%v: %s", err, out)
	}
	for _, mask := range []int{0, 1, 2, 4, 6, 8, 16, 32, 48, 64, 128, 256, 512, 1024, 2048, 4096, 8191} {
		t.Run(strconv.Itoa(mask), func(t *testing.T) {
			out, err := exec.Command(st, "view", "-T", ref, "--input-fmt-option", "required_fields="+strconv.Itoa(mask), path).Output()
			if err != nil {
				t.Fatal(err)
			}
			want := splitNonEmptyLines(string(out))
			for _, threads := range []int{0, 3} {
				rr, err := OpenRecords(path)
				if err != nil {
					t.Fatal(err)
				}
				defer rr.Close()
				rr.SetThreads(threads)
				if err := rr.SetReferenceFASTA(ref); err != nil {
					t.Fatal(err)
				}
				if err := rr.SetRequiredFields(mask); err != nil {
					t.Fatal(err)
				}
				if got := ourSAMBody(t, rr); !slices.Equal(got, want) {
					t.Errorf("threads %d: got %q, want %q", threads, got, want)
				}
			}
		})
	}
}
