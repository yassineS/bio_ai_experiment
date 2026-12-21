package cram

import (
	"bytes"
	"fmt"
	"io"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// WriteStreamHeader writes a file definition and a fresh header container
// before a sequence of copied alignment containers.
func (d FileDefinition) WriteStreamHeader(out io.Writer, h *sam.Header) error {
	b, err := encodeReplacement(d, &Container{}, h.TextCanonical(), 0)
	if err != nil {
		return err
	}
	var def [fileDefSize]byte
	copy(def[:4], fileDefMagic[:])
	def[4], def[5] = d.Major, d.Minor
	copy(def[6:], d.FileID[:])
	if _, err = out.Write(def[:]); err != nil {
		return err
	}
	_, err = out.Write(b)
	return err
}

func (d FileDefinition) marker() []byte {
	switch {
	case d.usesUint7():
		return eofMarkerV4
	case d.Major == 2:
		return eofMarkerV2
	default:
		return eofMarkerV3
	}
}

// WriteStreamEOF terminates a concatenated stream exactly once.
func (d FileDefinition) WriteStreamEOF(out io.Writer) error {
	if d.Major == 2 && d.Minor == 0 {
		return nil
	}
	_, err := out.Write(d.marker())
	return err
}

// CopyContainers forwards up to count alignment containers from the current
// position. A negative count copies to the end, excluding the EOF marker.
func (rd *Reader) CopyContainers(out io.Writer, count int) error {
	marker := rd.def.marker()
	for count != 0 {
		b, err := rd.r.Peek(len(marker))
		if bytes.Equal(b, marker) || err == io.EOF && len(b) == 0 {
			if count > 0 {
				return io.ErrUnexpectedEOF
			}
			return nil
		}
		var raw bytes.Buffer
		h, err := parseContainerHeader(io.TeeReader(rd.r, &raw), rd.def)
		if err != nil {
			return err
		}
		if h.Length < 0 {
			return fmt.Errorf("cram: negative container length")
		}
		if _, err = raw.WriteTo(out); err != nil {
			return err
		}
		if _, err = io.CopyN(out, rd.r, int64(h.Length)); err != nil {
			return err
		}
		if count > 0 {
			count--
		}
	}
	return nil
}
