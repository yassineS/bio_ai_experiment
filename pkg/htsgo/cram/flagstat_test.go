package cram

import (
	"bytes"
	"errors"
	"fmt"
	"reflect"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestFlagstatOnlyRead(t *testing.T) {
	header, err := sam.ParseHeaderText("@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:100\n@RG\tID:group\tLB:library\n")
	if err != nil {
		t.Fatal(err)
	}
	var data bytes.Buffer
	ref := bytes.Repeat([]byte("ACGT"), 25)
	w, err := NewRecordWriterOpts(&data, header, WriterOptions{
		Reference:     map[string][]byte{"chr1": ref, "chr2": ref},
		EncodeThreads: 1,
	})
	if err != nil {
		t.Fatal(err)
	}
	left := mkRec("pair", "chr1", 10, "4M", "CGTA")
	left.Flag, left.MapQ, left.RNext, left.PNext, left.TLen = 99, 20, "=", 45, 39
	left.Aux = []sam.Aux{{Tag: "NM", Type: 'i', Value: int64(0)}, {Tag: "RG", Type: 'Z', Value: "group"}}
	right := mkRec("pair", "chr1", 45, "4M", "ACGT")
	right.Flag, right.MapQ, right.RNext, right.PNext, right.TLen = 147, 25, "=", 10, -39
	detached := mkRec("cross", "chr1", 55, "4M", "GTAC")
	detached.Flag, detached.MapQ, detached.RNext, detached.PNext = 65, 3, "chr2", 10
	unmapped := &sam.Record{QName: "unmapped", Flag: sam.FlagUnmapped, Seq: "ACGT"}
	for _, rec := range []*sam.Record{left, right, detached, unmapped} {
		if err := w.Write(rec); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	want := []*sam.Record{
		{QName: "?", Flag: 99, RName: "chr1", Pos: 10, MapQ: 20, RNext: "="},
		{QName: "?", Flag: 147, RName: "chr1", Pos: 10, MapQ: 25, RNext: "="},
		{QName: "?", Flag: 65, RName: "chr1", Pos: 10, MapQ: 3, RNext: "chr2"},
		{QName: "?", Flag: sam.FlagUnmapped},
	}
	for _, threads := range []int{1, 3} {
		t.Run(fmt.Sprintf("threads=%d", threads), func(t *testing.T) {
			rr, err := NewRecordReader(bytes.NewReader(data.Bytes()))
			if err != nil {
				t.Fatal(err)
			}
			defer rr.Close()
			rr.SetThreads(threads)
			rr.SetFlagstatOnly(true)
			rr.SetReference(&stubReference{err: errors.New("flagstat requested a reference")})
			got, err := rr.ReadAll()
			if err != nil {
				t.Fatal(err)
			}
			if len(got) != len(want) {
				t.Fatalf("decoded %d records, want %d", len(got), len(want))
			}
			for i, rec := range got {
				if !reflect.DeepEqual(rec, want[i]) {
					t.Errorf("record %d: got %+v, want %+v", i, rec, want[i])
				}
			}
			if rr.NeedsReference() {
				t.Error("flagstat records must not need a reference")
			}
		})
	}
}

func TestFlagstatProjectionResolvesLinkedMates(t *testing.T) {
	h := mappedRecordHeader()
	h.DataSeries[dataSeriesKey{'C', 'F'}] = extEnc(8)
	h.DataSeries[dataSeriesKey{'N', 'F'}] = extEnc(9)
	h.DataSeries[dataSeriesKey{'Q', 'S'}] = extEnc(10)
	sl := &Slice{
		Header:         &SliceHeader{RefSeqID: 0, NumRecords: 2, EmbeddedRefID: -1},
		major:          3,
		containerStart: 10,
		external: map[int32]*Block{
			1: mappingTestExternal(1, append(encITF8(67), encITF8(147)...)),
			2: mappingTestExternal(2, []byte{5, 5}),
			3: mappingTestExternal(3, []byte{10, 45}),
			4: mappingTestExternal(4, []byte("pair\x00pair\x00")),
			5: mappingTestExternal(5, []byte{featBases, featBases}),
			6: mappingTestExternal(6, []byte{5, 5}),
			7: mappingTestExternal(7, []byte("ACGTAACGTA")),
			8: mappingTestExternal(8, []byte{cfHasMateDownstream, 0}),
			9: mappingTestExternal(9, []byte{0}),
			// The skipped block would fail if the full decoder opened it.
			10: {Method: CompressionMethod(255)},
		},
	}
	rr := &RecordReader{refNames: []string{"chr1"}, flagstatOnly: true}
	got, err := rr.decodeSlice(h, sl, 0, 0)
	if err != nil {
		t.Fatal(err)
	}
	want := []*sam.Record{
		{QName: "?", Flag: 99, RName: "chr1", Pos: 10, MapQ: 60, RNext: "=", PNext: 10, TLen: 1},
		{QName: "?", Flag: 147, RName: "chr1", Pos: 10, MapQ: 60, RNext: "=", PNext: 10, TLen: -1},
	}
	if len(got) != len(want) {
		t.Fatalf("decoded %d linked mates, want %d", len(got), len(want))
	}
	for i, rec := range got {
		if !reflect.DeepEqual(rec, want[i]) {
			t.Errorf("record %d: got %+v, want %+v", i, rec, want[i])
		}
	}
}

func TestFlagstatProjectionMultiReference(t *testing.T) {
	h := refFreeHeader()
	h.DataSeries[dataSeriesKey{'B', 'F'}] = extEnc(1)
	h.DataSeries[dataSeriesKey{'C', 'F'}] = extEnc(2)
	h.DataSeries[dataSeriesKey{'M', 'Q'}] = extEnc(3)
	h.DataSeries[dataSeriesKey{'R', 'I'}] = extEnc(4)
	h.DataSeries[dataSeriesKey{'N', 'S'}] = extEnc(5)
	sl := &Slice{
		Header: &SliceHeader{RefSeqID: -2, NumRecords: 3, EmbeddedRefID: -1},
		major:  3,
		external: map[int32]*Block{
			1: mappingTestExternal(1, []byte{65, 1, 4}),
			2: mappingTestExternal(2, []byte{cfDetached, cfDetached, 0}),
			3: mappingTestExternal(3, []byte{20, 50}),
			4: mappingTestExternal(4, append([]byte{0, 1}, encITF8(-1)...)),
			5: mappingTestExternal(5, []byte{1, 0}),
		},
	}
	rr := &RecordReader{refNames: []string{"chr1", "chr2"}, flagstatOnly: true}
	got, err := rr.decodeSlice(h, sl, 0, 0)
	if err != nil {
		t.Fatal(err)
	}
	want := []*sam.Record{
		{QName: "?", Flag: 65, RName: "chr1", RNext: "chr2", MapQ: 20},
		{QName: "?", Flag: 1, RName: "chr2", RNext: "chr1", MapQ: 50},
		{QName: "?", Flag: 4},
	}
	if len(got) != len(want) {
		t.Fatalf("decoded %d records, want %d", len(got), len(want))
	}
	for i, rec := range got {
		if !reflect.DeepEqual(rec, want[i]) {
			t.Errorf("record %d: got %+v, want %+v", i, rec, want[i])
		}
	}
}

func TestFlagstatProjectionIncludesSharedPosition(t *testing.T) {
	h := mappedRecordHeader()
	h.DataSeries[dataSeriesKey{'A', 'P'}] = extEnc(1)
	sl := &Slice{
		Header:         &SliceHeader{RefSeqID: 0, NumRecords: 1, EmbeddedRefID: -1},
		major:          3,
		containerStart: 50,
		external: map[int32]*Block{
			1: mappingTestExternal(1, []byte{0, 100}), // BF and AP share this block.
			2: mappingTestExternal(2, []byte{5}),
			4: mappingTestExternal(4, []byte("read1\x00")),
			5: mappingTestExternal(5, []byte{featBases}),
			6: mappingTestExternal(6, []byte{5}),
			7: mappingTestExternal(7, []byte("ACGTA")),
		},
	}
	rr := &RecordReader{refNames: []string{"chr1"}, flagstatOnly: true}
	got, err := rr.decodeSlice(h, sl, 0, 0)
	if err != nil {
		t.Fatal(err)
	}
	want := []*sam.Record{{QName: "?", RName: "chr1", Pos: 100, MapQ: 60}}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("projected record = %+v, want %+v", got[0], want[0])
	}
}
