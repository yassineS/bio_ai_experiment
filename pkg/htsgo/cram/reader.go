package cram

import (
	"bufio"
	"encoding/binary"
	"fmt"
	"io"
	"os"
	"path/filepath"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// Container is one fully-parsed CRAM container: its header and the
// blocks that follow it. The first container of a file holds the SAM
// text header; every later container holds a compression-header block
// followed by one or more slices (a slice-header block plus its data
// blocks).
type Container struct {
	// Header is the container's parsed header.
	Header ContainerHeader
	// Blocks holds the container's blocks in file order. It is nil for
	// the EOF marker container, whose Header.IsEOF is set.
	Blocks []Block
	// Index is the container's zero-based position since opening or seeking.
	Index int
	// Major is the CRAM major version of the file the container came
	// from. It is threaded into the slice-header parse because the
	// record-counter field's width (ITF-8 for v2, LTF-8 for v3+) depends
	// on it. Containers produced by Reader.Next carry it; a zero value
	// (only possible for a hand-built Container) is treated as v3+.
	Major uint8

	// sizeHeaders retains the headers decoded while walking slices for NextForSize.
	sizeHeaders []*SliceHeader
}

// Reader walks the structural tree of a CRAM stream: its file
// definition, then each container and the blocks within. It validates
// the per-structure CRC32 checksums that CRAM v3+ embeds. It does not
// decode the alignment data series; call Block.Decompress to obtain a
// block's uncompressed payload.
//
// A Reader is not safe for concurrent use; Next advances shared state.
type Reader struct {
	def        FileDefinition
	r          *bufio.Reader
	seeker     io.ReadSeeker
	closer     io.Closer
	count      int
	done       bool
	sawEOF     bool
	lastErr    error
	missingEOF bool

	// namePrefix is the basename of the opened file, used to synthesise
	// read names for records whose names were dropped by a lossy-names
	// (read-names-not-preserved) CRAM. htslib derives this prefix from the
	// filename (cram_io.c sets fd->prefix to the path's basename) and emits
	// "<prefix>:<record_number>" for any record without a stored name. A
	// Reader created from a bare io.Reader (no path) leaves this empty, in
	// which case the synthesised name carries no prefix.
	namePrefix string
}

// NewReader reads and validates the CRAM file definition from r and
// returns a Reader positioned at the first container. It returns an
// error if r does not begin with a recognised CRAM file definition.
func NewReader(r io.Reader) (*Reader, error) {
	br := bufio.NewReader(r)
	def, err := readFileDefinition(br)
	if err != nil {
		return nil, err
	}
	seeker, _ := r.(io.ReadSeeker)
	return &Reader{def: def, r: br, seeker: seeker}, nil
}

// Open opens the named CRAM file and returns a Reader over it. The
// caller must call Close to release the underlying file handle.
func Open(path string) (*Reader, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	rd, err := NewReader(f)
	if err != nil {
		f.Close()
		return nil, err
	}
	rd.closer = f
	// htslib's fd->prefix is the path's basename (cram_io.c:
	// strrchr(filename, '/') ? cp+1 : filename); the lossy-names decoder
	// builds synthesised read names from it.
	rd.namePrefix = filepath.Base(path)
	return rd, nil
}

// Close releases the underlying file handle if the Reader was created
// by Open. It is a no-op for a Reader created by NewReader.
func (rd *Reader) Close() error {
	if rd.closer != nil {
		return rd.closer.Close()
	}
	return nil
}

// FileDefinition returns the parsed CRAM file definition.
func (rd *Reader) FileDefinition() FileDefinition { return rd.def }

// ReadSAMHeader reads the CRAM file's first container — the file-header
// container — and parses the SAM text header it carries. Call it before
// Next or SeekContainer. The header block payload is a 4-byte little-endian
// text length followed by that many bytes of SAM header text.
func (rd *Reader) ReadSAMHeader() (*sam.Header, error) {
	c, err := rd.Next()
	if err != nil {
		return nil, wrapf(err, "reading the CRAM file-header container")
	}
	return c.samHeader()
}

func (c *Container) samHeader() (*sam.Header, error) {
	if len(c.Blocks) == 0 {
		return nil, errFormat("the CRAM file-header container has no blocks")
	}
	first := &c.Blocks[0]
	if first.ContentType != ContentFileHeader {
		return nil, errFormat("the first CRAM block is %s, not a SAM file header", first.ContentType)
	}
	payload, err := first.Decompress()
	if err != nil {
		return nil, wrapf(err, "decompressing the SAM header block")
	}
	if len(payload) < 4 {
		return nil, errFormat("SAM header block is %d bytes, too short for a 4-byte length prefix", len(payload))
	}
	textLen := binary.LittleEndian.Uint32(payload[:4])
	if int(textLen) > len(payload)-4 {
		return nil, errFormat("SAM header declares %d text bytes but only %d follow the prefix", textLen, len(payload)-4)
	}
	h, err := sam.ParseHeaderText(string(payload[4 : 4+int(textLen)]))
	if err != nil {
		return nil, wrapf(err, "parsing the embedded SAM header")
	}
	return h, nil
}

// SeekContainer positions the reader at an indexed container byte offset.
// Its underlying stream must support seeking.
func (rd *Reader) SeekContainer(offset int64) error {
	if rd.seeker == nil {
		return fmt.Errorf("cram: cannot seek a non-seekable stream")
	}
	if _, err := rd.seeker.Seek(offset, io.SeekStart); err != nil {
		return wrapf(err, "seeking to container at offset %d", offset)
	}
	rd.r.Reset(rd.seeker)
	rd.count = 0
	rd.done = false
	rd.sawEOF = false
	rd.missingEOF = false
	rd.lastErr = nil
	return nil
}

// Next reads and returns the next container from the stream, including
// all of its blocks. It returns io.EOF once the file is exhausted: the
// CRAM EOF marker container is consumed and reported as io.EOF rather
// than as a data container. A file that runs out before the EOF marker
// is reported as a truncation error, not io.EOF, because a well-formed
// CRAM file always ends with the marker.
func (rd *Reader) Next() (*Container, error) {
	if rd.done {
		if rd.lastErr != nil {
			return nil, rd.lastErr
		}
		return nil, io.EOF
	}
	hdr, err := readContainerHeader(rd.r, rd.def)
	if err == io.EOF {
		// A well-formed CRAM v3 file ends with the EOF marker
		// container; reaching the end of the stream without having
		// seen it means the file is truncated or incomplete.
		rd.done = true
		if !rd.sawEOF {
			rd.lastErr = fmt.Errorf("cram: stream ended after %d container(s) without the CRAM EOF marker (file truncated or incomplete)",
				rd.count)
			return nil, rd.lastErr
		}
		return nil, io.EOF
	}
	if err != nil {
		rd.done = true
		rd.lastErr = err
		return nil, err
	}
	if hdr.IsEOF {
		rd.done = true
		rd.sawEOF = true
		return nil, io.EOF
	}
	c := &Container{Header: hdr, Index: rd.count, Major: rd.def.Major}
	rd.count++
	// The container header's Length field is the byte size of all the
	// blocks that follow. Walking by NumBlocks is the simplest correct
	// approach: each block is self-delimiting (its header carries its
	// own compressed size), and slices contribute their slice-header
	// block plus data blocks to the same flat count.
	limited := &io.LimitedReader{R: rd.r, N: int64(hdr.Length)}
	// htslib sizes a v2 file-header container before adding 10,000
	// bytes of padding. The two ITF-8 block sizes may each grow by
	// one byte. Only allow this discrepancy for that raw header block.
	v2Header := c.Index == 0 && rd.def.Major == 2 && hdr.NumRecords == 0 && hdr.NumBlocks == 1
	if v2Header {
		limited.N += 2
	}
	// Each block occupies at least one byte of the container body, so a
	// declared block count larger than the body is corrupt.
	if int64(hdr.NumBlocks) > int64(hdr.Length) {
		rd.done = true
		rd.lastErr = fmt.Errorf("cram: container %d declares %d blocks but only %d body bytes",
			c.Index, hdr.NumBlocks, hdr.Length)
		return nil, rd.lastErr
	}
	// c.Blocks grows by append rather than being pre-sized to NumBlocks:
	// NumBlocks is untrusted (htslib even documents that it can be
	// stale) and may dwarf the bytes actually present, so a pre-sized
	// make would risk an enormous allocation on malformed input.
	for i := int32(0); i < hdr.NumBlocks; i++ {
		blk, err := readBlock(limited, rd.def, limited.N)
		if err != nil {
			rd.done = true
			rd.lastErr = fmt.Errorf("cram: container %d, block %d: %w", c.Index, i, err)
			return nil, rd.lastErr
		}
		c.Blocks = append(c.Blocks, blk)
	}
	if v2Header {
		limited.N -= 2
		if limited.N == -2 && isPaddedV2Header(&c.Blocks[0]) {
			limited.N = 0
		}
	}
	// samtools reheader -i can leave unallocated space after the
	// final file-header block. Data containers have no such padding.
	if limited.N > 0 && c.Index == 0 && hdr.NumRecords == 0 && len(c.Blocks) > 0 &&
		c.Blocks[0].ContentType == ContentFileHeader && rd.def.hasCRC() {
		if err := readHeaderPadding(limited); err != nil {
			rd.done = true
			rd.lastErr = err
			return nil, rd.lastErr
		}
	}
	if limited.N != 0 {
		rd.done = true
		rd.lastErr = fmt.Errorf("cram: container %d declared length %d but %d bytes unconsumed after %d blocks",
			c.Index, hdr.Length, limited.N, hdr.NumBlocks)
		return nil, rd.lastErr
	}
	return c, nil
}

// htslib computes both ITF-8 widths from the unpadded payload size.
// The text length itself may have changed after an in-place edit.
func isPaddedV2Header(b *Block) bool {
	if b.ContentType != ContentFileHeader || b.ContentID != 0 || b.Method != CompRaw ||
		b.CompressedSize != b.UncompressedSize || b.CompressedSize < v2HeaderPadding+4 {
		return false
	}
	return len(appendITF8(nil, b.CompressedSize)) == 1+len(appendITF8(nil, b.CompressedSize-v2HeaderPadding))
}

// Check zero fill before accepting spare header space. In particular, an
// inflated length must not silently consume the start of a data container.
func readHeaderPadding(r *io.LimitedReader) error {
	var buf [4096]byte
	for r.N > 0 {
		n, err := io.ReadFull(r, buf[:min(r.N, int64(len(buf)))])
		if err != nil {
			return fmt.Errorf("cram: file-header padding: %w", eofToUnexpected(err, "padding"))
		}
		for _, b := range buf[:n] {
			if b != 0 {
				return errFormat("nonzero padding after the file-header blocks")
			}
		}
	}
	return nil
}

// Containers reads every remaining container from the stream and
// returns them as a slice. It is a convenience wrapper over repeated
// Next calls; it returns whatever containers it parsed alongside any
// error encountered before the EOF.
func (rd *Reader) Containers() ([]*Container, error) {
	var out []*Container
	for {
		c, err := rd.Next()
		if err == io.EOF {
			return out, nil
		}
		if err != nil {
			return out, err
		}
		out = append(out, c)
	}
}
