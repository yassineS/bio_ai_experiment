package samtools

import (
	"slices"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestChecksumSanitizerOptions(t *testing.T) {
	tests := []struct {
		spec    string
		want    checksumSanitizeFlags
		wantErr bool
	}{
		{spec: ""},
		{spec: "all,none"},
		{spec: "cigarx", want: sanitizeCigarMatch | sanitizeCigarDuplicates},
		{spec: ",,pos,mqualsuffix", want: sanitizePos | sanitizeMapQ},
		{spec: "pos,on", want: sanitizeCigar | sanitizeAux | sanitizeUnmap | sanitizeMapQ},
		{spec: "aux,bad", wantErr: true},
		{spec: "aux,", wantErr: true},
	}
	for _, tt := range tests {
		got, err := parseChecksumSanitize(tt.spec)
		if got != tt.want || (err != nil) != tt.wantErr {
			t.Errorf("parseChecksumSanitize(%q) = (%v, %v), want flags %v with error %v", tt.spec, got, err, tt.want, tt.wantErr)
		}
	}
}

func TestChecksumSanitizerRecords(t *testing.T) {
	// Outputs are generated with samtools 1.25 view -z and the same records.
	header := &sam.Header{Refs: []sam.Reference{
		{Name: "chr", Length: 20},
		{Name: "long", Length: 900000000},
	}}
	tests := []struct {
		name, spec, ref, cigar, wantCigar string
		pos, wantPos                      int64
		flag, wantFlag                    uint16
		wantMapQ                          uint8
		wantRef, wantMate                 string
		wantTags                          []string
	}{
		{
			name: "trim and collapse", spec: "all,cigarx", ref: "chr", cigar: "2M1=1X2M1I2S3H",
			wantCigar: "5M4S3H", pos: 16, wantPos: 16, wantMapQ: 50, wantRef: "chr", wantMate: "=",
			wantTags: []string{"NM", "MD", "CG", "SM", "RG", "NM"},
		},
		{
			name: "overrun at operation boundary", spec: "all", ref: "chr", cigar: "3M3N2M",
			wantCigar: "*", pos: 18, wantPos: 18, flag: 3, wantFlag: 5, wantRef: "chr", wantMate: "=",
			wantTags: []string{"RG"},
		},
		{
			name: "preserve mate reference if read reference clears", spec: "all", ref: "chr", cigar: "5M",
			wantCigar: "*", pos: 21, wantPos: 0, flag: 3, wantFlag: 7, wantMate: "chr",
			wantTags: []string{"RG"},
		},
		{
			name: "on preserves position", spec: "on", ref: "chr", cigar: "5M",
			wantCigar: "*", pos: 21, wantPos: 21, flag: 3, wantFlag: 7, wantRef: "chr", wantMate: "=",
			wantTags: []string{"RG"},
		},
		{
			name: "cigar preserves mapq and tags", spec: "cigar", ref: "chr", cigar: "5M",
			wantCigar: "*", pos: 21, wantPos: 21, flag: 3, wantFlag: 5, wantMapQ: 50, wantRef: "chr", wantMate: "=",
			wantTags: []string{"NM", "MD", "CG", "SM", "RG", "NM"},
		},
		{
			name: "long run remainder", spec: "cigdup", ref: "long", cigar: "1M200000000N100000000N2N1M",
			wantCigar: "1M268435455N200000002N1M", pos: 1, wantPos: 1, wantMapQ: 50, wantRef: "long", wantMate: "=",
			wantTags: []string{"NM", "MD", "CG", "SM", "RG", "NM"},
		},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			sanitize, err := checksumSanitizer(tt.spec, header)
			if err != nil {
				t.Fatal(err)
			}
			cigar, err := sam.ParseCigar(tt.cigar)
			if err != nil {
				t.Fatal(err)
			}
			rec := &sam.Record{RName: tt.ref, RNext: "=", Cigar: cigar, Pos: tt.pos, Flag: tt.flag, MapQ: 50}
			rec.RawAux = []byte{
				'N', 'M', 'C', 1,
				'M', 'D', 'Z', 'A', 0,
				'C', 'G', 'C', 2,
				'S', 'M', 'C', 3,
				'R', 'G', 'Z', 'A', 0,
				'N', 'M', 'C', 5,
			}
			if err := sanitize(rec); err != nil {
				t.Fatal(err)
			}
			if rec.Cigar.String() != tt.wantCigar || rec.Pos != tt.wantPos || rec.Flag != tt.wantFlag ||
				rec.RName != tt.wantRef || rec.RNext != tt.wantMate || rec.MapQ != tt.wantMapQ {
				t.Errorf("got CIGAR=%s POS=%d FLAG=%d RNAME=%q RNEXT=%q MAPQ=%d, want %s %d %d %q %q %d",
					rec.Cigar, rec.Pos, rec.Flag, rec.RName, rec.RNext, rec.MapQ,
					tt.wantCigar, tt.wantPos, tt.wantFlag, tt.wantRef, tt.wantMate, tt.wantMapQ)
			}
			rec.MaterialiseAux()
			var tags []string
			for _, aux := range rec.Aux {
				tags = append(tags, aux.Tag)
			}
			if !slices.Equal(tags, tt.wantTags) {
				t.Errorf("aux tags = %v, want %v", tags, tt.wantTags)
			}
		})
	}
}
