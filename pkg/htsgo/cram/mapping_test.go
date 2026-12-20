package cram

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"reflect"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestMappingOnlyRead(t *testing.T) {
	h, err := sam.ParseHeaderText("@SQ\tSN:chr1\tLN:8\n@SQ\tSN:chr2\tLN:8\n")
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	w, err := NewRecordWriterOpts(&buf, h, WriterOptions{
		Reference:     map[string][]byte{"chr1": []byte("ACGTACGT"), "chr2": []byte("ACGTACGT")},
		EncodeThreads: 1,
	})
	if err != nil {
		t.Fatal(err)
	}
	input := []*sam.Record{
		mkRec("mapped", "chr1", 1, "4M", "ACGT"),
		{QName: "placed", RName: "chr1", Pos: 2, Flag: sam.FlagUnmapped, Seq: "CGTA"},
		mkRec("other", "chr2", 1, "4M", "ACGT"),
		{QName: "unplaced", Flag: sam.FlagUnmapped, Seq: "TTTT"},
	}
	input[0].Flag = sam.FlagReverse
	for _, rec := range input {
		if err := w.Write(rec); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	for _, threads := range []int{1, 3} {
		t.Run(fmt.Sprintf("threads=%d", threads), func(t *testing.T) {
			rr, err := NewRecordReader(bytes.NewReader(buf.Bytes()))
			if err != nil {
				t.Fatal(err)
			}
			defer rr.Close()
			rr.SetThreads(threads)
			rr.SetMappingOnly(true)
			rr.SetReference(&stubReference{err: errors.New("projection requested a reference")})
			recs, err := rr.ReadAll()
			if err != nil {
				t.Fatal(err)
			}
			if len(recs) != len(input) {
				t.Fatalf("decoded %d records, want %d", len(recs), len(input))
			}
			positions := [...]int64{1, 1, 1, 0}
			for i, in := range input {
				want := sam.Record{RName: in.RName, Flag: in.Flag, Pos: positions[i]}
				if !reflect.DeepEqual(*recs[i], want) {
					t.Errorf("record %d: got %+v, want %+v", i, recs[i], want)
				}
			}
			if rr.NeedsReference() {
				t.Error("mapping-only records must not require reference bases")
			}
		})
	}
}

func mappingTestExternal(id int32, data []byte) *Block {
	return &Block{
		ContentType:      ContentExternal,
		ContentID:        id,
		UncompressedSize: int32(len(data)),
		Data:             data,
	}
}

func TestMappingOnlyMultiReference(t *testing.T) {
	h := refFreeHeader()
	h.DataSeries[dataSeriesKey{'B', 'F'}] = extEnc(1)
	h.DataSeries[dataSeriesKey{'R', 'I'}] = extEnc(1)
	h.DataSeries[dataSeriesKey{'Q', 'S'}] = extEnc(2)
	// This block alternates BF and RI and can be decoded independently
	// of all other fields. The unsupported quality compression method
	// detects accidental decompression of the skipped block.
	data := []byte{0, 0, byte(sam.FlagUnmapped), 1, byte(sam.FlagUnmapped)}
	data = append(data, encITF8(-1)...)
	sl := &Slice{
		Header: &SliceHeader{RefSeqID: -2, NumRecords: 3, EmbeddedRefID: -1},
		major:  3,
		external: map[int32]*Block{
			1: mappingTestExternal(1, data),
			2: {Method: CompressionMethod(255)},
		},
	}
	rr := &RecordReader{refNames: []string{"chr1", "chr2"}, mappingOnly: true}
	got, err := rr.decodeSlice(h, sl, 0, 0)
	if err != nil {
		t.Fatal(err)
	}
	want := []*sam.Record{{RName: "chr1"}, {RName: "chr2", Flag: sam.FlagUnmapped}, {Flag: sam.FlagUnmapped}}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("decoded %#v, want %#v", got, want)
	}

	sl.Header.NumRecords = 20
	if _, err := rr.decodeSlice(h, sl, 0, 0); err == nil {
		t.Fatal("declared count exceeding the mapping stream was accepted")
	}
}

func TestMappingOnlyCoreBlock(t *testing.T) {
	h := refFreeHeader()
	h.DataSeries[dataSeriesKey{'B', 'F'}] = &Encoding{ID: EncodingBeta, NumBits: 3}
	h.DataSeries[dataSeriesKey{'C', 'F'}] = huffConst(0)
	sl := &Slice{
		Header: &SliceHeader{RefSeqID: 0, NumRecords: 2},
		core: &Block{
			ContentType:      ContentCoreData,
			UncompressedSize: 1,
			Data:             []byte{0b000_100_00}, // BF=0, BF=4, then padding.
		},
		major: 3,
	}
	rr := &RecordReader{refNames: []string{"chr1"}, mappingOnly: true}
	got, used, err := rr.decodeMappingSlice(h, sl)
	want := []*sam.Record{{RName: "chr1"}, {RName: "chr1", Flag: sam.FlagUnmapped}}
	if err != nil || !used || !reflect.DeepEqual(got, want) {
		t.Fatalf("decode independent CORE: records=%v, used=%v, err=%v", got, used, err)
	}

	h.DataSeries[dataSeriesKey{'C', 'F'}] = &Encoding{ID: EncodingBeta, NumBits: 1}
	if _, used, err := rr.decodeMappingSlice(h, sl); used || err != nil {
		t.Fatalf("shared CORE must trigger a fallback, got used=%v, err=%v", used, err)
	}
}

func TestMappingOnlyFallback(t *testing.T) {
	h := mappedRecordHeader()
	h.Preservation.ReferenceRequired = true
	h.DataSeries[dataSeriesKey{'C', 'F'}] = extEnc(1)
	h.DataSeries[dataSeriesKey{'M', 'F'}] = huffConst(mfMateUnmapped)
	h.DataSeries[dataSeriesKey{'N', 'S'}] = huffConst(-1)
	h.DataSeries[dataSeriesKey{'N', 'P'}] = huffConst(0)
	h.DataSeries[dataSeriesKey{'T', 'S'}] = huffConst(0)
	sl := &Slice{
		Header:         &SliceHeader{RefSeqID: 0, NumRecords: 1, EmbeddedRefID: -1},
		major:          3,
		containerStart: 50,
		external: map[int32]*Block{
			1: mappingTestExternal(1, []byte{byte(sam.FlagPaired | sam.FlagReverse), cfDetached}), // BF and CF share a cursor.
			2: mappingTestExternal(2, []byte{5}),
			3: mappingTestExternal(3, []byte{100}),
			4: mappingTestExternal(4, []byte("read1\x00")),
			5: mappingTestExternal(5, []byte{featBases}),
			6: mappingTestExternal(6, []byte{5}),
			7: mappingTestExternal(7, []byte("ACGTA")),
		},
	}
	rr := &RecordReader{refNames: []string{"chr1"}, mappingOnly: true}
	rr.SetReference(&stubReference{err: errors.New("fallback requested a reference")})
	if _, used, err := rr.decodeMappingSlice(h, sl); used || err != nil {
		t.Fatalf("shared cursor must trigger a fallback, got used=%v, err=%v", used, err)
	}
	got, err := rr.decodeSlice(h, sl, 0, 0)
	if err != nil {
		t.Fatal(err)
	}
	want := []*sam.Record{{RName: "chr1", Flag: sam.FlagPaired | sam.FlagReverse, Pos: 50}}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("fallback decoded %#v, want %#v", got, want)
	}
}

func TestMappingOnlySharesNestedTagBlock(t *testing.T) {
	h := refFreeHeader()
	h.DataSeries[dataSeriesKey{'B', 'F'}] = extEnc(1)
	h.Tags = map[tagKey]*Encoding{
		{'X', 'Y', 'Z'}: {
			ID:     EncodingByteArrayLen,
			LenEnc: extEnc(2),
			ValEnc: &Encoding{ID: EncodingXPack, SubEnc: extEnc(1)},
		},
	}
	sl := &Slice{Header: &SliceHeader{RefSeqID: 0}}
	rr := &RecordReader{}
	if _, used, err := rr.decodeMappingSlice(h, sl); used || err != nil {
		t.Fatalf("shared tag block must trigger a fallback, got used=%v, err=%v", used, err)
	}
}

func BenchmarkRecordReaderMappingOnly(b *testing.B) {
	h := writerTestHeader()
	var buf bytes.Buffer
	w, err := NewRecordWriterOpts(&buf, h, WriterOptions{EncodeThreads: 1})
	if err != nil {
		b.Fatal(err)
	}
	for i := range 10000 {
		rec := mkRec("read", "chr1", int32(i%100+1), "12M", "ACGTACGTACGT")
		if err := w.Write(rec); err != nil {
			b.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		b.Fatal(err)
	}
	for _, mappingOnly := range []bool{false, true} {
		b.Run(fmt.Sprintf("mappingOnly=%t", mappingOnly), func(b *testing.B) {
			b.ReportAllocs()
			b.SetBytes(int64(buf.Len()))
			for b.Loop() {
				rr, err := NewRecordReader(bytes.NewReader(buf.Bytes()))
				if err != nil {
					b.Fatal(err)
				}
				rr.SetMappingOnly(mappingOnly)
				for {
					_, err := rr.Read()
					if err == io.EOF {
						break
					}
					if err != nil {
						b.Fatal(err)
					}
				}
			}
		})
	}
}
