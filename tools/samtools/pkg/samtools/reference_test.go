package samtools

import (
	"bytes"
	"errors"
	"io"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestReferenceSkippedBases(t *testing.T) {
	cigar, err := sam.ParseCigar("2M5N2M")
	if err != nil {
		t.Fatal(err)
	}
	r := &sam.Record{Pos: 1, Seq: "ACGT", Cigar: cigar, Aux: []sam.Aux{{Tag: "MD", Type: 'Z', Value: "4"}}}
	bases := []byte("NNNNNNNNNNNN")
	if err := reconstructMD(r, bases, 0); err != nil || string(bases) != "ACNNNNNGTNNN" {
		t.Fatalf("%s: %v", bases, err)
	}
}

const referenceSAM = "@HD\tVN:1.6\tSO:coordinate\n" +
	"@SQ\tSN:chr1\tLN:10\tAN:one\n@SQ\tSN:chr2\tLN:12\n@SQ\tSN:chr3:4\tLN:4\n" +
	"r1\t0\tchr1\t4\t60\t4M\t*\t0\t0\tACTG\tIIII\tMD:Z:4\n" +
	"r2\t0\tchr1\t9\t60\t2M\t*\t0\t0\tCC\tII\n"

func TestReferenceIndexed(t *testing.T) {
	dir := t.TempDir()
	input := writeIndexedBAM(t, dir, "r.bam", referenceSAM)
	custom := filepath.Join(dir, "custom")
	if err := IndexFile(input, custom, IndexOptions{SelectCSI: true}); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct{ spec, want string }{
		{".", ">chr1:1-0\n"},
		{"*", ">chr1\n"},
		{"chr1:1-3", ">chr1\nNNN\n"},
		{"chr1:2-3", ">chr1:2-3\nNN\n"},
		{"chr1:1-4", ">chr1:1-4\nNNNA\n"},
		{"chr1:1-20", ">chr1\nNNNACTGNNN\n"},
		{"chr1:4-20", ">chr1:4-20\nACTGNNN\n"},
		{"chr1:0-4", ">chr1:1-4\nNNNA\n"},
		{"chr1:-5", ">chr1:1-5\nNNNAC\n"},
		{"chr1:5-", ">chr1:5-10\nCTGNNN\n"},
		{"chr1:5", ">chr1:5-10\nCTGNNN\n"},
		{"chr1:11-15", ">chr1:11-15\n"},
		{"chr1:20", ">chr1:20-10\n"},
		{"chr1:9-9", ">chr1:9-9\nN\n"},
		{"chr2:1-5", ">chr2\nNNNNN\n"},
		{"{chr1}:5-6", ">chr1:5-6\nCT\n"},
		{"one:5-6", ">chr1:5-6\nCT\n"},
		{"chr3:4", ">chr3:4\nNNNN\n"},
		{"{chr3:4}:2-3", ">chr3:4:2-3\nNN\n"},
	} {
		t.Run(tc.spec, func(t *testing.T) {
			for _, path := range []string{input, input + "##idx##" + custom} {
				var out bytes.Buffer
				if err := Reference(path, &out, io.Discard, ReferenceOptions{Region: tc.spec}); err != nil {
					t.Fatal(err)
				}
				if out.String() != tc.want {
					t.Errorf("%s: got %q, want %q", path, out.String(), tc.want)
				}
			}
		})
	}
	var diag bytes.Buffer
	if err := Reference(input, io.Discard, &diag, ReferenceOptions{Region: "chr1:11-12"}); err != nil {
		t.Fatal(err)
	}
	if diag.String() != "Dump ref 0 len 0, coverage nan%\n" {
		t.Fatalf("unexpected coverage %q", diag.String())
	}
}

// A valid index with no chunks for chr1 must yield no records, even when
// the data file and its ordinary sidecar both contain records for chr1.
func TestReferenceUsesExplicitIndexChunks(t *testing.T) {
	dir := t.TempDir()
	input := writeIndexedBAM(t, dir, "r.bam", referenceSAM)
	empty := writeIndexedBAM(t, dir, "empty.bam", strings.Split(referenceSAM, "r1\t0\t")[0])
	var out bytes.Buffer
	if err := Reference(input+"##idx##"+empty+".bai", &out, io.Discard, ReferenceOptions{Region: "chr1:4-5"}); err != nil {
		t.Fatal(err)
	}
	if got := out.String(); got != ">chr1:4-5\nNN\n" {
		t.Errorf("explicit index ignored: %q", got)
	}
}

func TestReferenceErrors(t *testing.T) {
	dir := t.TempDir()
	input := writeIndexedBAM(t, dir, "r.bam", referenceSAM)
	for _, spec := range []string{"", "unknown", "chr1:5-4", "chr1:abc", "chr1:4-6x", "{chr1"} {
		var diag bytes.Buffer
		err := Reference(input, io.Discard, &diag, ReferenceOptions{Region: spec, RegionSet: true})
		if !errors.Is(err, ErrReferenceRegion) || err.Error() != "failed to parse region '"+spec+"'" {
			t.Errorf("%q: unexpected error %v", spec, err)
		}
		if spec == "chr1:abc" && diag.String() != "[E::hts_parse_region] Unexpected string \"abc\" after region\n" {
			t.Errorf("region diagnostic %q", diag.String())
		}
	}
	for _, suffix := range []string{"##idx##", "##idx##" + input + ".missing", "##idx##" + input} {
		var diag bytes.Buffer
		err := Reference(input+suffix, io.Discard, &diag, ReferenceOptions{Region: "unknown", SuppressHTSErrors: true})
		if !errors.Is(err, ErrReferenceIndex) || diag.Len() != 0 {
			t.Errorf("index %q: got %v, diagnostic %q", suffix, err, diag.String())
		}
	}
	path := filepath.Join(dir, "r.sam")
	for _, tc := range []struct {
		body string
		want error
	}{
		{"", ErrReferenceFormat},
		{"invalid\n", ErrReferenceFormat},
		{"r1\t0\tchr1\t4\t60\t4M\t*\t0\t0\tACTG\tIIII\n", ErrReferenceAlignment},
		{strings.Replace(referenceSAM, "4M", "4X", 1), ErrReferenceAlignment},
	} {
		if err := os.WriteFile(path, []byte(tc.body), 0600); err != nil {
			t.Fatal(err)
		}
		if err := Reference(path, io.Discard, io.Discard, ReferenceOptions{}); !errors.Is(err, tc.want) {
			t.Errorf("%q: got %v, want %v", tc.body, err, tc.want)
		}
	}
}
