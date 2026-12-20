package cram

import (
	"bytes"
	"errors"
	"io"
	"reflect"
	"testing"
)

func encodingContainer(payload []byte) *Container {
	return &Container{Major: 3, Blocks: []Block{{
		ContentType:      ContentCompressionHeader,
		UncompressedSize: int32(len(payload)),
		Data:             payload,
	}}}
}

func TestDescribeEncodings(t *testing.T) {
	// Use noncanonical header and Huffman symbol orders. The report uses
	// htslib's data-series order and canonical Huffman order for both.
	var ds, tags bytes.Buffer
	series := func(name string, id EncodingID, params ...byte) {
		ds.WriteString(name)
		ds.Write(encEncoding(id, params))
	}
	ext := encEncoding(EncodingExternal, []byte{7})
	series("BB", EncodingByteArrayLen, append(ext, ext...)...)
	series("BF", EncodingHuffman, 3, 9, 5, 1, 3, 2, 1, 2)
	series("AP", EncodingBeta, 1, 7)
	series("RN", EncodingByteArrayStop, 9, 7)
	series("RG", EncodingHuffman, 1, 0, 1, 0)
	series("CF", EncodingNull)
	series("MQ", EncodingHuffman, 0, 0)
	series("RL", EncodingGamma, 4)
	series("FN", EncodingSubexp, 1, 3)
	// XAZ and XaZ share a hash bucket, while AAZ hashes earlier.
	for _, name := range []string{"XAZ", "AAZ", "XaZ"} {
		tags.Write(encITF8(int32(name[0])<<16 | int32(name[1])<<8 | int32(name[2])))
		tags.Write(encEncoding(EncodingByteArrayStop, []byte{0, 7}))
	}
	c := encodingContainer(buildCompressionHeader(0, nil, 9, ds.Bytes(), 3, tags.Bytes()))
	ids := map[int][]string{7: {"QS"}}
	var got bytes.Buffer
	if err := c.DescribeEncodings(&got, ids); err != nil {
		t.Fatal(err)
	}
	want := `Container encodings
	RN	BYTE_ARRAY_STOP(stop=9,id=7)
	BF	HUFFMAN(codes={5,1,9},lengths={1,2,2})
	AP	BETA(offset=1, nbits=7)
	RG	HUFFMAN(codes={0},lengths={0})
	MQ	?
	RL	GAMMA(offset=4)
	FN	SUBEXP(offset=1,k=3)
	BB	BYTE_ARRAY_LEN(len_codec={EXTERNAL(id=7)},val_codec={EXTERNAL(id=7)}
	AAZ	BYTE_ARRAY_STOP(stop=0,id=7)
	XaZ	BYTE_ARRAY_STOP(stop=0,id=7)
	XAZ	BYTE_ARRAY_STOP(stop=0,id=7)

`
	if got.String() != want {
		t.Errorf("got %q, want %q", got.String(), want)
	}

	// Repeated containers must not duplicate names. New series sharing
	// a content ID are prepended even when no descriptions are requested.
	if err := c.DescribeEncodings(nil, ids); err != nil {
		t.Fatal(err)
	}
	next := encodingContainer(buildCompressionHeader(0, nil, 1, append([]byte("BA"), ext...), 0, nil))
	if err := next.DescribeEncodings(nil, ids); err != nil {
		t.Fatal(err)
	}
	wantIDs := map[int][]string{
		-1: {"FN", "RL", "MQ", "AP", "BF"},
		7:  {"BA", "XAZ", "XaZ", "AAZ", "BB", "RN", "QS"},
	}
	if !reflect.DeepEqual(ids, wantIDs) {
		t.Errorf("got %v, want %v", ids, wantIDs)
	}
}

func TestDescribeEncodingsErrors(t *testing.T) {
	ids := make(map[int][]string)
	for _, c := range []*Container{nil, {}, {Blocks: []Block{{ContentType: ContentFileHeader}}}, encodingContainer([]byte{1})} {
		if err := c.DescribeEncodings(nil, ids); err == nil {
			t.Errorf("invalid container %+v succeeded", c)
		}
	}
	c := encodingContainer(buildCompressionHeader(0, nil, 0, nil, 0, nil))
	if err := c.DescribeEncodings(nil, nil); err == nil {
		t.Error("missing ID map succeeded")
	}
	if err := c.DescribeEncodings(shortEncodingWriter{}, ids); !errors.Is(err, io.ErrShortWrite) {
		t.Errorf("write error = %v, want io.ErrShortWrite", err)
	}
}

type shortEncodingWriter struct{}

func (shortEncodingWriter) Write(p []byte) (int, error) { return len(p) - 1, nil }

func TestSeriesInNestedEncodings(t *testing.T) {
	enc := &Encoding{
		ID:        EncodingXRLE,
		LenSubEnc: &Encoding{ID: EncodingVarintUnsigned, ExternalID: 10},
		LitSubEnc: &Encoding{ID: EncodingXPack, SubEnc: &Encoding{ID: EncodingExternal, ExternalID: 11}},
	}
	ids := make(map[int][]string)
	enc.addSeries(ids, "QQ")
	(&Encoding{ID: EncodingConstInt}).addSeries(ids, "AP")
	want := map[int][]string{10: {"QQ"}, 11: {"QQ"}}
	if !reflect.DeepEqual(ids, want) {
		t.Errorf("got %v, want %v", ids, want)
	}
}
