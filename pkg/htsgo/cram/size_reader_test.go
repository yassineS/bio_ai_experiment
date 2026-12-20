package cram

import (
	"bytes"
	"errors"
	"io"
	"testing"
)

func newSizeReader(t *testing.T, major, minor byte, body ...[]byte) *Reader {
	t.Helper()
	def := make([]byte, fileDefSize)
	copy(def, "CRAM")
	def[4], def[5] = major, minor
	rd, err := NewReader(bytes.NewReader(append(def, bytes.Join(body, nil)...)))
	if err != nil {
		t.Fatal(err)
	}
	return rd
}

func TestNextForSizeEOF(t *testing.T) {
	for _, tc := range []struct {
		name         string
		major, minor byte
		tail         []byte
		missing      bool
	}{
		{"v2.0 predates markers", 2, 0, nil, false},
		{"missing v2.1", 2, 1, nil, true},
		{"v2.1", 2, 1, eofMarkerV2, false},
		{"missing v3", 3, 0, nil, true},
		{"short length", 3, 0, eofMarkerV3[:3], true},
		{"incomplete header", 3, 0, eofMarkerV3[:4], false},
		{"short length after marker", 3, 1, append(bytes.Clone(eofMarkerV3), 1, 2, 3), false},
		{"short header after marker", 3, 1, append(bytes.Clone(eofMarkerV3), "garbage"...), false},
		{"v4", 4, 0, eofMarkerV4, false},
	} {
		t.Run(tc.name, func(t *testing.T) {
			rd := newSizeReader(t, tc.major, tc.minor, tc.tail)
			if rd.MissingEOF() {
				t.Fatal("missing marker reported before EOF")
			}
			for range 2 {
				if c, err := rd.NextForSize(); c != nil || err != io.EOF || rd.MissingEOF() != tc.missing {
					t.Fatalf("got %v, %v, missing marker %v", c, err, rd.MissingEOF())
				}
			}
			if err := rd.SeekContainer(fileDefSize); err != nil || rd.MissingEOF() {
				t.Fatalf("seek: %v, missing marker %v", err, rd.MissingEOF())
			}
		})
	}
}

func TestNextForSizeSlices(t *testing.T) {
	raw := func(ct BlockContentType, id int32, p []byte) []byte {
		return buildBlock(CompRaw, ct, id, p, int32(len(p)))
	}
	compression := raw(ContentCompressionHeader, 0, []byte{1, 0, 1, 0, 1, 0})
	core := raw(ContentCoreData, 0, nil)
	first := raw(ContentMappedSlice, 0, buildSliceHeader(SliceHeader{NumBlocks: 1, EmbeddedRefID: -1}))
	second := raw(ContentMappedSlice, 0, buildSliceHeader(SliceHeader{NumBlocks: 2, EmbeddedRefID: 7, BlockContentIDs: []int32{7}}))
	data := raw(ContentExternal, 7, []byte("ACGT"))
	blocks := [][]byte{compression, first, core, second, core, data}
	body := bytes.Join(blocks, nil)
	header := buildContainerHeader(ContainerHeader{
		Length:    int32(len(body)),
		NumBlocks: 1, // Some writers leave the container's block count stale.
		Landmarks: []int32{int32(len(compression)), int32(len(compression) + len(first) + len(core))},
	})
	rd := newSizeReader(t, 3, 0, header, body, eofMarkerV3, header, body)
	for i := range 2 {
		c, err := rd.NextForSize()
		if err != nil || c.Index != i || len(c.Blocks) != 6 || len(c.SizeSliceHeaders()) != 2 {
			t.Fatalf("container %d: %v, %v", i, c, err)
		}
	}
	if _, err := rd.NextForSize(); err != io.EOF || !rd.MissingEOF() {
		t.Fatalf("expected missing marker after last container, got %v, %v", err, rd.MissingEOF())
	}

	// At every cut, keep all completed blocks and headers, including
	// the embedded-reference ID even if its data block is missing.
	offset := 0
	for i, block := range blocks {
		for range block {
			rd := newSizeReader(t, 3, 0, header, body[:offset])
			c, err := rd.NextForSize()
			if !errors.Is(err, io.ErrUnexpectedEOF) || c == nil || len(c.Blocks) != i || rd.MissingEOF() {
				t.Fatalf("cut at %d: got %v, %v", offset, c, err)
			}
			headers := c.SizeSliceHeaders()
			if len(headers) != i/2 || len(headers) == 2 && headers[1].EmbeddedRefID != 7 {
				t.Fatalf("cut at %d: got slice headers %v", offset, headers)
			}
			if retry, e := rd.NextForSize(); retry != nil || e != err {
				t.Fatalf("retry returned %v, %v", retry, e)
			}
			offset++
		}
	}

	body[len(body)-1] ^= 1
	if c, err := newSizeReader(t, 3, 0, header, body).NextForSize(); err == nil || c == nil || len(c.Blocks) != len(blocks)-1 {
		t.Fatalf("corrupt final block: got %v, %v", c, err)
	}
}

func TestNextForSizeTruncatedMarkerBlock(t *testing.T) {
	rd := newSizeReader(t, 3, 0, eofMarkerV3[:len(eofMarkerV3)-1])
	if c, err := rd.NextForSize(); c != nil || !errors.Is(err, io.ErrUnexpectedEOF) || rd.MissingEOF() {
		t.Fatalf("unexpected marker result %v, %v", c, err)
	}
}
