package samtools

import (
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestRecordFilter(t *testing.T) {
	sr, err := sam.NewSAMReader(strings.NewReader(
		"@SQ\tSN:chr1\tLN:10000\tAN:one\n" +
			"@SQ\tSN:chr2\tLN:10000\n" +
			"@RG\tID:blue\tLB:lib1\n" +
			"read1\t1025\tchr1\t101\t25\t3H2S4M1D2M1S\t=\t120\t-20\tACGTACGTA\tIHHHHHHHH\tNM:i:0\tRG:Z:blue\tZZ:Z:\tAS:f:2.5\tXX:A:T\tXA:B:i,1,2\n"))
	if err != nil {
		t.Fatal(err)
	}
	r, err := sr.Read()
	if err != nil {
		t.Fatal(err)
	}
	tests := []struct {
		expr string
		want bool
	}{
		{`!flag.unmap && flag.dup == 1024 && flag & 0x401 == 1025`, true},
		{`flag.read1 || flag.read2`, false},
		{`(flag ^ 1) | 2 == 1026 && ~0 == -1`, true},
		{`0 && 0 || 1`, true},
		{`1 || 0 && 0`, false},
		{`2 == 1 == 0`, false},
		{`rname == "chr1" && mrname == rnext && refid == mrefid`, true},
		{`mapq > 24 && pos + 6 == endpos && tlen == -20 && pnext == 120`, true},
		{`qlen == 9 && rlen == 7 && ncigar == 6 && sclen == 3 && hclen == 3`, true},
		{`seq == "ACGTACGTA" && cigar == "3H2S4M1D2M1S" && library == "lib1"`, true},
		{`qname =~ "^read[0-9]+$" && qname !~ "Q"`, true},
		{`[NM] && [NM] == 0 && [AS] == 2.5 && [XX] == "T" && [ZZ]`, true},
		{`![NM] || [ZZ] != ""`, false},
		{`[XY] != 0`, false},
		{`!([XY] != 0) && exists([NM]) && !exists([XY]) && default([XY], 3) == 3`, true},
		{`exists([XY] || 0)`, true},
		{`exists([XY] || 1)`, true},
		{`exists([XY] && 0)`, true},
		{`length(qual) == 9 && max(qual) == 40 && min(qual) == 39 && avg(qual) > 39`, true},
		{`sqrt(pow(5, 2)) == 5 && 22 % 3 == 1`, true},
		{`rname != 1 && !(mapq == "25")`, true},
	}
	for _, tt := range tests {
		t.Run(tt.expr, func(t *testing.T) {
			filter, err := compileRecordFilter(tt.expr, sr.Header())
			if err != nil {
				t.Fatal(err)
			}
			got, err := filter(r)
			if err != nil || got != tt.want {
				t.Errorf("filter = (%t, %v), want (%t, nil)", got, err, tt.want)
			}
		})
	}

	for _, expr := range []string{`flag.unknown`, `mapq >=`, `1 > (2`, `qname == "unclosed`, `qname =~ "["`, `default([XY])`, `mapq > 10 trailer`} {
		if _, err := compileRecordFilter(expr, sr.Header()); err == nil {
			t.Errorf("compileRecordFilter(%q) succeeded", expr)
		}
	}
	for _, expr := range []string{`[XA]`, `0 && [XA]`, `rname + 1`, `mapq =~ "2"`} {
		filter, err := compileRecordFilter(expr, sr.Header())
		if err != nil {
			t.Fatal(err)
		}
		if _, err := filter(r); err == nil {
			t.Errorf("filter %q evaluated without error", expr)
		}
	}
}

func TestRecordFilterUnmapped(t *testing.T) {
	h := &sam.Header{Refs: []sam.Reference{{Name: "chr1", Length: 100}}}
	filter, err := compileRecordFilter(`flag.unmap && rname == "*" && mrname == "*" && refid == -1 && pos == 0`, h)
	if err != nil {
		t.Fatal(err)
	}
	r := &sam.Record{Flag: sam.FlagUnmapped}
	if got, err := filter(r); err != nil || !got {
		t.Fatalf("unmapped filter = (%t, %v), want (true, nil)", got, err)
	}
}
