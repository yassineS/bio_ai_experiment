package samtools

import (
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestDepadCigar(t *testing.T) {
	// Expected CIGARs were generated using samtools 1.25 depad -s -T.
	tests := []struct {
		name, ref, seq, cigar, want string
		pos                         int64
	}{
		{"remove pads between matches", "AC--GT-A", "ACGTA", "2M2D2M1D1M", "5M", 1},
		{"remove pads between deletions", "AG--TC", "AC", "1M4D1M", "1M2D1M", 1},
		{"clips and skipped columns", "A---CGTA", "GGATCGTAA", "1H2S1=1N1X1D4M1S2H", "1H2S1M1P1I1P4M1S2H", 1},
		{"pads before an insertion", "A---CTGA", "ACTG", "4M", "2P1I3M", 4},
		{"join preceding pads", "A---CTGA", "CTGA", "1D4M", "3P4M", 4},
		{"reference begins with gaps", "---ACT", "AACT", "4M", "1P1I3M", 3},
		{"pad between insertions", "A---TG-C", "AATGAC", "2M1D3M1D1M", "1M1I1P1I3M", 1},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			cigar, err := sam.ParseCigar(tt.cigar)
			if err != nil {
				t.Fatal(err)
			}
			rec := &sam.Record{Pos: tt.pos, Seq: tt.seq, Cigar: cigar}
			got, err := depadCigar(rec, []byte(tt.ref))
			if err != nil {
				t.Fatal(err)
			}
			if got.String() != tt.want {
				t.Errorf("CIGAR = %s, want %s", got, tt.want)
			}
		})
	}
}

func TestDepadPaddedSequence(t *testing.T) {
	cigar, err := sam.ParseCigar("1H2S1=1N1X1D4M1S2H")
	if err != nil {
		t.Fatal(err)
	}
	for _, rec := range []*sam.Record{
		{Seq: "ggAtcgtAa", Cigar: cigar},
		{RawSeq: sam.PackSeqInto(nil, "ggAtcgtAa"), SeqLen: 9, Cigar: cigar},
	} {
		got, err := paddedSequence(rec)
		if err != nil {
			t.Fatal(err)
		}
		if string(got) != "A-T-CGTA" {
			t.Errorf("padded sequence = %q, want %q", got, "A-T-CGTA")
		}
	}
}

func TestDepadCigarInvalidInput(t *testing.T) {
	tests := []struct {
		name, cigar, seq, errorText string
		pos                         int64
	}{
		{"insertion", "1M1I", "AC", "unexpected CIGAR op I", 1},
		{"padding", "1M1P", "A", "unexpected CIGAR op P", 1},
		{"missing bases", "2M", "A", "inconsistent SEQ and CIGAR lengths", 1},
		{"missing position", "1M", "A", "outside padded reference", 0},
		{"past reference end", "2M", "AC", "outside padded reference", 2},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			cigar, err := sam.ParseCigar(tt.cigar)
			if err != nil {
				t.Fatal(err)
			}
			rec := &sam.Record{Pos: tt.pos, Seq: tt.seq, Cigar: cigar}
			_, err = depadCigar(rec, []byte("AT"))
			if err == nil || !strings.Contains(err.Error(), tt.errorText) {
				t.Errorf("error = %v, want %q", err, tt.errorText)
			}
		})
	}
}
