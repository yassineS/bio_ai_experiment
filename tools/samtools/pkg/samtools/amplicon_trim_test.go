package samtools

import (
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestTrimAmplicon(t *testing.T) {
	const (
		seq     = "ACGTACGTACGTACG"
		qual    = "ABCDEFGHIJKLMNO"
		complex = "2H3S4M1I2D5=2S1H"
	)
	tests := []struct {
		name               string
		cigar, seq, qual   string
		bases              int
		left, hard         bool
		wantCigar, wantSeq string
		wantQual           string
		wantPos            int64
	}{
		{"left soft at indel", complex, seq, qual, 4, true, false, "2H8S2D5=2S1H", seq, qual, 104},
		{"left hard at indel", complex, seq, qual, 4, true, true, "10H2D5=2S1H", seq[8:], qual[8:], 104},
		{"right soft at deletion", complex, seq, qual, 5, false, false, "2H3S4M1I2D7S1H", seq, qual, 100},
		{"right hard at deletion", complex, seq, qual, 5, false, true, "2H3S4M1I2D8H", seq[:8], qual[:8], 100},
		{"left partial match", complex, seq, qual, 1, true, false, "2H4S3M1I2D5=2S1H", seq, qual, 101},
		{"right partial exact match", complex, seq, qual, 2, false, false, "2H3S4M1I2D3=4S1H", seq, qual, 100},
		{"right partial terminal deletion", "10M5D", seq[:10], qual[:10], 2, false, false, "10M3D", seq[:10], qual[:10], 100},
		{"right partial terminal skip", "10M5N", seq[:10], qual[:10], 2, false, true, "10M3N", seq[:10], qual[:10], 100},
		{"left partial initial deletion", "5D10M", seq[:10], qual[:10], 2, true, false, "3D10M", seq[:10], qual[:10], 102},
		{"left full soft", complex, seq, qual, 20, true, false, "3H15S", seq, qual, 111},
		{"right full soft", complex, seq, qual, 20, false, false, "15S3H", seq, qual, 100},
		{"left full hard", complex, seq, qual, 20, true, true, "*", "", "", 100},
		{"right full hard", complex, seq, qual, 20, false, true, "*", "", "", 100},
		{"hard without sequence", "10M", "", "", 2, true, true, "2H8M", "", "", 102},
		{"hard without qualities", "10M", seq[:10], "", 2, true, true, "2H8M", seq[2:10], "", 102},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			cigar, err := sam.ParseCigar(tt.cigar)
			if err != nil {
				t.Fatal(err)
			}
			rec := sam.Record{Cigar: cigar, Pos: 100, Seq: tt.seq, Qual: []byte(tt.qual)}
			if err := trimAmplicon(&rec, tt.bases, tt.left, tt.hard); err != nil {
				t.Fatal(err)
			}
			if rec.Cigar.String() != tt.wantCigar || rec.Seq != tt.wantSeq ||
				string(rec.Qual) != tt.wantQual || rec.Pos != tt.wantPos {
				t.Errorf("got (%s, %q, %q, %d), want (%s, %q, %q, %d)",
					rec.Cigar, rec.Seq, rec.Qual, rec.Pos, tt.wantCigar, tt.wantSeq, tt.wantQual, tt.wantPos)
			}
		})
	}
}

func TestTrimAmpliconPackedSequence(t *testing.T) {
	cigar, err := sam.ParseCigar("7M")
	if err != nil {
		t.Fatal(err)
	}
	rec := sam.Record{
		Cigar: cigar, Pos: 1, RawSeq: sam.PackSeqInto(nil, "ACGTTAA"), SeqLen: 7,
	}
	if err := trimAmplicon(&rec, 3, true, true); err != nil {
		t.Fatal(err)
	}
	if rec.Cigar.String() != "3H4M" || rec.Pos != 4 || rec.RawSeq != nil || rec.Seq != "TTAA" {
		t.Errorf("got CIGAR %s, POS %d, SEQ %q and packed SEQ %v", rec.Cigar, rec.Pos, rec.Seq, rec.RawSeq)
	}
}
