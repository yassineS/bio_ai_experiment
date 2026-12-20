package samtools

import (
	"hash/crc32"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestChecksumAux(t *testing.T) {
	const seqCRC = 0xd34ab4d8
	rec := sam.Record{Aux: []sam.Aux{
		{Tag: "XY", Type: 'I', Value: int64(255)},
		{Tag: "FI", Type: 's', Value: int64(-7)},
		{Tag: "QT", Type: 'Z', Value: "BB"},
		{Tag: "XY", Type: 'S', Value: int64(256)},
		{Tag: "XA", Type: 'B', ArrayType: 's', ArrayValues: []interface{}{int64(1), int64(-2)}},
	}}
	tests := []struct {
		name string
		tags string
		want string
	}{
		{"disabled", "", ""},
		{"missing tags", "BC,RT,TC", ""},
		{"default selection", "BC,FI,QT,RT,TC", "FIc\xf9QTZBB\x00"},
		{"selection order", "QT,XY,FI", "QTZBB\x00XYS\x00\x01FIc\xf9"},
		{"repeated requested tags", "XY,QT,XY,", "QTZBB\x00XYS\x00\x01"},
		{"all tags", "*", "FIc\xf9QTZBB\x00XABs\x02\x00\x00\x00\x01\x00\xfe\xffXYC\xffXYS\x00\x01"},
		{"wildcard exclusions", "*,FI,XA", "QTZBB\x00XYC\xffXYS\x00\x01"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			selection, err := parseChecksumAuxTags(tt.tags)
			if err != nil {
				t.Fatal(err)
			}
			got, err := selection.sum(&rec, seqCRC)
			if err != nil {
				t.Fatal(err)
			}
			want := crc32.Update(seqCRC, crc32.IEEETable, []byte(tt.want))
			if got != want {
				t.Errorf("sum = %08x, want %08x", got, want)
			}
		})
	}
}

func TestChecksumAuxRaw(t *testing.T) {
	selection, err := parseChecksumAuxTags("*")
	if err != nil {
		t.Fatal(err)
	}
	rec := sam.Record{RawAux: []byte("NMi\x00\x00\x00\x00BCZAT\x00")}
	got, err := selection.sum(&rec, 0)
	if err != nil {
		t.Fatal(err)
	}
	want := crc32.ChecksumIEEE([]byte("BCZAT\x00NMC\x00"))
	if got != want {
		t.Errorf("sum = %08x, want %08x", got, want)
	}

	rec.RawAux = []byte("BCZAT")
	if _, err := selection.sum(&rec, 0); err == nil {
		t.Error("expected error for unterminated raw auxiliary string")
	}
}

func TestParseChecksumAuxTagsInvalid(t *testing.T) {
	for _, tags := range []string{"X", ",", "XX,,YY", "*,A!", "XYY"} {
		if _, err := parseChecksumAuxTags(tags); err == nil {
			t.Errorf("parseChecksumAuxTags(%q) succeeded", tags)
		}
	}
}
