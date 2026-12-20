package cram

import (
	"bytes"
	"fmt"
	"io"
)

// CheckEOF reports whether a seekable CRAM stream has its version's EOF
// marker. CRAM versions before 2.1 satisfy the check without a marker.
// For other versions, the check seeks to the tail and reads to EOF. A seek
// or read failure is returned separately from a marker mismatch.
func CheckEOF(r io.ReadSeeker, major, minor byte) (bool, error) {
	var marker []byte
	switch {
	case major < 2 || major == 2 && minor == 0:
		return true, nil
	case major == 2 && minor == 1:
		marker = eofMarkerV2
	case major < 4:
		marker = eofMarkerV3
	case major == 4:
		marker = eofMarkerV4
	default:
		return false, fmt.Errorf("cram: unsupported EOF check for version %d.%d", major, minor)
	}
	if _, err := r.Seek(-int64(len(marker)), io.SeekEnd); err != nil {
		return false, fmt.Errorf("cram: seeking to EOF marker: %w", err)
	}
	tail := make([]byte, len(marker))
	if _, err := io.ReadFull(r, tail); err != nil {
		return false, fmt.Errorf("cram: reading EOF marker: %w", err)
	}
	if major < 4 {
		// Early Java writers used the spare high nibble in the final
		// ITF-8 byte for the reference ID. htslib ignores those bits.
		tail[8] &= 0x0f
	}
	return bytes.Equal(tail, marker), nil
}
