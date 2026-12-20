package samtools

import (
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"testing"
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
