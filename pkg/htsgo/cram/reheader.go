package cram

import (
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"math"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// htslib reserves this much space for edits inside a raw CRAM v2 header block.
const v2HeaderPadding = 10000

// ErrHeaderTooLarge means a replacement will not fit in the original file-header container.
var ErrHeaderTooLarge = errors.New("cram: new header will not fit in place")

// Reheader replaces the embedded SAM header and copies the file definition
// and all subsequent containers verbatim. The caller must keep the reference
// and read group indices compatible with the existing records.
func Reheader(in io.Reader, out io.Writer, replace func(*sam.Header) (*sam.Header, error)) error {
	rd, header, err := replacementContainer(in, replace, false)
	if err != nil {
		return err
	}
	var def [fileDefSize]byte
	copy(def[:4], fileDefMagic[:])
	def[4], def[5] = rd.def.Major, rd.def.Minor
	copy(def[6:], rd.def.FileID[:])
	if _, err := out.Write(def[:]); err != nil {
		return err
	}
	if _, err := out.Write(header); err != nil {
		return err
	}
	_, err = io.Copy(out, rd.r)
	return err
}

// ReheaderInPlace updates a CRAM v2 or v3 file without moving any data
// containers. If the replacement does not fit, it returns ErrHeaderTooLarge
// without writing to file. The file must be open for reading and writing.
func ReheaderInPlace(file *os.File, replace func(*sam.Header) (*sam.Header, error)) error {
	_, header, err := replacementContainer(io.NewSectionReader(file, 0, math.MaxInt64), replace, true)
	if err != nil {
		return err
	}
	_, err = file.WriteAt(header, fileDefSize)
	return err
}

func replacementContainer(in io.Reader, replace func(*sam.Header) (*sam.Header, error), inPlace bool) (*Reader, []byte, error) {
	cr := &countingReader{r: in}
	rd, err := NewReader(cr)
	if err != nil {
		return nil, nil, err
	}
	if inPlace && rd.def.Major > 3 {
		return nil, nil, fmt.Errorf("cram: in-place reheader is unsupported for version %s", rd.def.VersionString())
	}
	if replace == nil {
		return nil, nil, errFormat("missing header replacement function")
	}
	c, err := rd.Next()
	if err != nil {
		return nil, nil, wrapf(err, "reading the CRAM file-header container")
	}
	if c.Header.NumRecords != 0 {
		return nil, nil, errFormat("the file-header container declares %d records", c.Header.NumRecords)
	}
	old, err := c.samHeader()
	if err != nil {
		return nil, nil, err
	}
	h, err := replace(old)
	if err != nil {
		return nil, nil, err
	}
	if h == nil {
		return nil, nil, errFormat("missing replacement SAM header")
	}
	var available int64
	if inPlace {
		available = cr.offset() - int64(rd.r.Buffered()) - fileDefSize
	}
	header, err := encodeReplacement(rd.def, c, h.TextCanonical(), available)
	return rd, header, err
}

// A nonzero available size requires an exact fit, including the container
// header. Streaming replacements can reserve fresh space for future edits.
func encodeReplacement(def FileDefinition, c *Container, text string, available int64) ([]byte, error) {
	if len(text) > math.MaxInt32-4 {
		return nil, ErrHeaderTooLarge
	}
	payload := binary.LittleEndian.AppendUint32(nil, uint32(len(text)))
	payload = append(payload, text...)

	// A v2 header is a single uncompressed, zero-padded block with no
	// CRC. In v3 the padding is outside the (possibly compressed) block.
	version := VersionV30
	if def.usesUint7() {
		version = VersionV40
	} else if def.Major == 3 && def.Minor == 1 {
		version = VersionV31
	}
	var block []byte
	if def.Major == 2 {
		size := len(payload) + v2HeaderPadding
		if available != 0 {
			if len(c.Blocks) != 1 || c.Blocks[0].Method != CompRaw {
				return nil, errFormat("expected one raw CRAM v2 header block for in-place replacement")
			}
			size = len(c.Blocks[0].Data)
		}
		if len(payload) > size || size > math.MaxInt32 {
			return nil, ErrHeaderTooLarge
		}
		block = []byte{byte(CompRaw), byte(ContentFileHeader), cidSAMHeader}
		block = appendITF8(block, int32(size))
		block = appendITF8(block, int32(size))
		block = append(block, payload...)
		block = append(block, make([]byte, size-len(payload))...)
	} else {
		block = encodeBlock(version, ContentFileHeader, cidSAMHeader, payload)
	}

	// A v2 file-header container uses v3 integer framing with zero
	// counters and omits the trailing CRC. Keep a zero landmark when
	// present, collapsing the original padding blocks into free space.
	fields := containerFields{numBlocks: 1}
	if len(c.Header.Landmarks) > 0 {
		fields.landmarks = []int32{0}
	}
	frame := func(length int32) []byte {
		fields.length = length
		b := containerHeaderBytes(version, fields)
		if !def.hasCRC() {
			b = b[:len(b)-4]
		}
		return b
	}
	length := int64(len(block))
	if available != 0 {
		// Both v2 and v3 encode Length as a fixed-width int32. Changing
		// the landmark count can change the container header's size.
		length = available - int64(len(frame(0)))
		if length < int64(len(block)) || (def.Major == 2 && length != int64(len(block))) {
			return nil, ErrHeaderTooLarge
		}
	} else if def.hasCRC() {
		length += min(length/2, 10000)
	}
	if length > math.MaxInt32 {
		return nil, ErrHeaderTooLarge
	}
	container := append(frame(int32(length)), block...)
	container = append(container, make([]byte, int(length)-len(block))...)
	return container, nil
}
