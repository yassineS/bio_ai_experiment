package samtools

import (
	"bufio"
	"bytes"
	"crypto/md5"
	"encoding/hex"
	"fmt"
	"hash"
	"io"
	"strings"
)

const dictReadBuffer = 64 * 1024

// readDictSequences emits one dictionary entry per complete FASTA or FASTQ
// record. The record name is the only field retained as a whole.
func readDictSequences(in io.Reader, emit func(name string, length int, m5 string) error) error {
	r := bufio.NewReaderSize(in, dictReadBuffer)
	digest := md5.New()
	var sum [md5.Size]byte
	for {
		if err := seekDictHeader(r); err != nil {
			if err == io.EOF {
				return nil
			}
			return err
		}
		name, err := readDictName(r)
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		digest.Reset()
		length, err := digestDictSequence(r, name, digest)
		if err != nil {
			return err
		}
		if err := emit(name, length, hex.EncodeToString(digest.Sum(sum[:0]))); err != nil {
			return err
		}
	}
}

// kseq searches for either header marker anywhere before the first record and
// after a FASTQ record's quality. Between FASTA records it is already at the
// beginning of the next header.
func seekDictHeader(r *bufio.Reader) error {
	for {
		if _, err := r.Peek(1); err != nil {
			return err
		}
		block, _ := r.Peek(r.Buffered())
		if i := bytes.IndexAny(block, ">@"); i >= 0 {
			_, err := r.Discard(i + 1)
			return err
		}
		if _, err := r.Discard(len(block)); err != nil {
			return err
		}
	}
}

// The first ASCII whitespace ends the name. After that, discard the comment
// in bounded chunks even when the header is long.
func readDictName(r *bufio.Reader) (string, error) {
	var name strings.Builder
	done := false
	for {
		chunk, err := r.ReadSlice('\n')
		if !done {
			for i, ch := range chunk {
				switch ch {
				case ' ', '\t', '\n', '\r', '\v', '\f', 0:
					name.Write(chunk[:i])
					done = true
				}
				if done {
					break
				}
			}
			if !done {
				name.Write(chunk)
			}
		}
		switch err {
		case bufio.ErrBufferFull:
			continue
		case io.EOF:
			if len(chunk) == 0 && name.Len() == 0 && !done {
				return "", io.EOF
			}
			return name.String(), nil
		default:
			return name.String(), err
		}
	}
}

func digestDictSequence(r *bufio.Reader, name string, digest hash.Hash) (int, error) {
	var raw dictRawLength
	var length int
	for {
		next, err := r.Peek(1)
		if err == io.EOF {
			return length, nil
		}
		if err != nil {
			return 0, fmt.Errorf("reading sequence %q: %w", name, err)
		}
		switch next[0] {
		case '>', '@':
			return length, nil
		case '+':
			if err := readDictQuality(r, raw.length); err != nil {
				return 0, fmt.Errorf("reading FASTQ quality for %q: %w", name, err)
			}
			return length, nil
		}
		n, err := readDictDataLine(r, &raw, digest)
		length += n
		if err == io.EOF {
			return length, nil
		}
		if err != nil {
			return 0, fmt.Errorf("reading sequence %q: %w", name, err)
		}
	}
}

func readDictQuality(r *bufio.Reader, expected int) error {
	// Discard the '+' line up to and including its newline.
	for {
		_, err := r.ReadSlice('\n')
		if err == bufio.ErrBufferFull {
			continue
		}
		if err == io.EOF {
			return io.ErrUnexpectedEOF
		}
		if err != nil {
			return err
		}
		break
	}
	var quality dictRawLength
	for {
		_, err := readDictDataLine(r, &quality, nil)
		if err != nil && err != io.EOF {
			return err
		}
		if quality.length == expected {
			return nil
		}
		if quality.length > expected || err == io.EOF {
			return fmt.Errorf("quality length %d differs from sequence length %d", quality.length, expected)
		}
	}
}

// Quality lengths are checked before filtering and uppercasing the sequence.
// kseq discards the final CR when the accumulated field has more than one
// byte. Track its trailing CRs without retaining the sequence or quality.
type dictRawLength struct {
	length     int
	trailingCR int
}

func (raw *dictRawLength) add(chunk []byte) {
	raw.length += len(chunk)
	i := len(chunk)
	for i > 0 && chunk[i-1] == '\r' {
		i--
	}
	if i > 0 {
		raw.trailingCR = len(chunk) - i
	} else {
		raw.trailingCR += len(chunk)
	}
}

func readDictDataLine(r *bufio.Reader, raw *dictRawLength, digest hash.Hash) (int, error) {
	start := raw.length
	normalized := 0
	for {
		chunk, err := r.ReadSlice('\n')
		if err == nil {
			chunk = chunk[:len(chunk)-1]
		}
		raw.add(chunk)
		if digest != nil {
			// ReadSlice exposes bytes the reader has consumed. Compact
			// printable uppercase bytes in place and hash a whole chunk.
			n := 0
			for _, ch := range chunk {
				if ch < '!' || ch > '~' {
					continue
				}
				if ch >= 'a' && ch <= 'z' {
					ch -= 'a' - 'A'
				}
				chunk[n] = ch
				n++
			}
			if n != 0 {
				digest.Write(chunk[:n])
				normalized += n
			}
		}
		if err != bufio.ErrBufferFull {
			// Skip empty sequence lines. kseq has already consumed the
			// first sequence byte before scanning the rest of that line.
			lineLength := raw.length - start
			hasLine := err == nil || lineLength > 0
			if digest != nil {
				hasLine = lineLength > 0 && (err == nil || lineLength > 1)
			}
			if hasLine && raw.length > 1 && raw.trailingCR > 0 {
				raw.length--
				raw.trailingCR--
			}
			return normalized, err
		}
	}
}
