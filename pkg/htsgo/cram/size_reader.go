package cram

import (
	"errors"
	"fmt"
	"io"
)

// NextForSize reads a data container for a samtools cram-size report after
// ReadSAMHeader. A block error returns the completed prefix alongside the
// error. Empty EOF containers are skipped, even between data containers.
// At physical EOF, call MissingEOF to check for a missing marker.
func (rd *Reader) NextForSize() (*Container, error) {
	if rd.done {
		if rd.lastErr != nil {
			return nil, rd.lastErr
		}
		return nil, io.EOF
	}
	for {
		// htslib checks for a missing marker only when it cannot read
		// the next container length. Versions 2 and 3 use four bytes.
		n := 4
		if rd.def.usesUint7() {
			n = 1
		}
		if _, err := rd.r.Peek(n); err != nil {
			rd.done = true
			if err == io.EOF {
				rd.missingEOF = !rd.sawEOF && !(rd.def.Major == 2 && rd.def.Minor == 0)
			} else {
				rd.lastErr = err
			}
			return nil, err
		}
		h, err := parseContainerHeader(rd.r, rd.def)
		if err != nil {
			rd.done = true
			// cram-size stops its loop if the next header is incomplete.
			// Once a header is complete, every declared slice must follow.
			if errors.Is(err, io.ErrUnexpectedEOF) {
				return nil, io.EOF
			}
			rd.lastErr = err
			return nil, err
		}
		c := &Container{Header: h, Index: rd.count, Major: rd.def.Major}
		rd.sawEOF = h.NumRecords == 0 && h.RefSeqID == -1 && h.StartPos == 0x454f46
		if err := c.readSizeBlocks(rd.r, rd.def); err != nil {
			rd.done, rd.lastErr = true, err
			if rd.sawEOF {
				return nil, err
			}
			return c, err
		}
		if !rd.sawEOF {
			rd.count++
			return c, nil
		}
	}
}

// MissingEOF reports whether NextForSize reached physical EOF without
// the expected final marker. CRAM 2.0 predates the marker.
func (rd *Reader) MissingEOF() bool { return rd.missingEOF }

// SizeSliceHeaders returns the slice headers decoded by NextForSize,
// including the final header if its data blocks were truncated.
func (c *Container) SizeSliceHeaders() []*SliceHeader { return c.sizeHeaders }

// Some writers leave the container's NumBlocks stale. Follow the landmark
// count and each slice's own block count, as samtools cram-size does.
func (c *Container) readSizeBlocks(r io.Reader, def FileDefinition) error {
	body := &io.LimitedReader{R: r, N: int64(c.Header.Length)}
	next := func() (Block, error) {
		b, err := readBlock(body, def, body.N)
		if err != nil {
			return Block{}, fmt.Errorf("cram: container %d, block %d: %w", c.Index, len(c.Blocks), err)
		}
		return b, nil
	}
	b, err := next()
	if err != nil {
		return err
	}
	if b.ContentType != ContentCompressionHeader {
		return fmt.Errorf("cram: container %d does not begin with a compression header", c.Index)
	}
	c.Blocks = append(c.Blocks, b)
	for i := range c.Header.Landmarks {
		b, err := next()
		if err != nil {
			return err
		}
		if b.ContentType != ContentMappedSlice {
			return fmt.Errorf("cram: container %d block %d is %s, expected a slice header", c.Index, len(c.Blocks), b.ContentType)
		}
		sh, err := b.decodeSliceHeader(c.Major)
		if err != nil {
			return fmt.Errorf("cram: container %d slice %d header: %w", c.Index, i, err)
		}
		c.Blocks = append(c.Blocks, b)
		c.sizeHeaders = append(c.sizeHeaders, sh)
		for range sh.NumBlocks {
			b, err := next()
			if err != nil {
				return err
			}
			c.Blocks = append(c.Blocks, b)
		}
	}
	if body.N != 0 {
		return fmt.Errorf("cram: container %d has %d bytes left after %d slices", c.Index, body.N, len(c.sizeHeaders))
	}
	return nil
}
