package samtools

import (
	"bytes"
	"crypto/md5"
	"errors"
	"fmt"
	"io"
	"os/exec"
	"strings"
	"testing"
	"testing/iotest"
)

type dictSequenceEntry struct {
	name   string
	length int
	m5     string
}

func testDictSequences(in io.Reader) ([]dictSequenceEntry, error) {
	var entries []dictSequenceEntry
	err := readDictSequences(in, func(name string, length int, m5 string) error {
		entries = append(entries, dictSequenceEntry{name, length, m5})
		return nil
	})
	return entries, err
}

const testDictMixed = "preamble >chr1 description\r\n" +
	"ac\x00N=\xff \t+>~\r\n\n" +
	"@first\tFASTQ description\r\n" +
	"a c\r\nn\r\n+optional text\r\n@>\r\n11\r\n" +
	"@second\nca\n+\n22\n" +
	">empty\n>last\ncc"

func TestReadDictSequences(t *testing.T) {
	entries, err := testDictSequences(strings.NewReader(testDictMixed))
	if err != nil {
		t.Fatal(err)
	}
	want := []struct{ name, normalized string }{
		{"chr1", "ACN=+>~"},
		{"first", "ACN"},
		{"second", "CA"},
		{"empty", ""},
		{"last", "CC"},
	}
	if len(entries) != len(want) {
		t.Fatalf("got %d records, want %d: %+v", len(entries), len(want), entries)
	}
	for i, tt := range want {
		m5 := fmt.Sprintf("%x", md5.Sum([]byte(tt.normalized)))
		if got := entries[i]; got.name != tt.name || got.length != len(tt.normalized) || got.m5 != m5 {
			t.Errorf("entry %d = %+v, want %s length %d M5 %s", i, got, tt.name, len(tt.normalized), m5)
		}
	}
}

func TestReadDictSequencesUpstream(t *testing.T) {
	bin := upstreamSamtools(t)
	cmd := exec.Command(bin, "dict", "-H", "-")
	cmd.Stdin = strings.NewReader(testDictMixed)
	want, err := cmd.Output()
	if err != nil {
		t.Fatal(err)
	}
	var got bytes.Buffer
	err = readDictSequences(strings.NewReader(testDictMixed), func(name string, length int, m5 string) error {
		_, err := fmt.Fprintf(&got, "@SQ\tSN:%s\tLN:%d\tM5:%s\n", name, length, m5)
		return err
	})
	if err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(got.Bytes(), want) {
		t.Errorf("dictionary:\ngot:\n%s\nupstream:\n%s", got.Bytes(), want)
	}
}

func TestReadDictSequencesRejectsMalformedFASTQ(t *testing.T) {
	// Upstream dict silently stops on malformed FASTQ. The reader reports
	// the failure and still emits every complete prior record.
	for _, tt := range []struct{ name, data, message string }{
		{"short quality", "@bad\nAC\n+\n!\n", "quality length 1 differs from sequence length 2"},
		{"long quality", "@bad\nAC\n+\n!!!\n>ignored\nA\n", "quality length 3 differs from sequence length 2"},
		{"separator without newline", "@bad\nAC\n+", "unexpected EOF"},
	} {
		t.Run(tt.name, func(t *testing.T) {
			entries, err := testDictSequences(strings.NewReader(">good\nAC\n" + tt.data))
			if err == nil || !strings.Contains(err.Error(), tt.message) {
				t.Errorf("error = %v, want %q", err, tt.message)
			}
			if len(entries) != 1 || entries[0].name != "good" {
				t.Errorf("emitted entries = %+v, want only good", entries)
			}
		})
	}
}

func TestReadDictSequencesPropagatesErrors(t *testing.T) {
	readErr := errors.New("read failed")
	in := io.MultiReader(strings.NewReader(">good\nAC\n>bad\nAC"), iotest.ErrReader(readErr))
	entries, err := testDictSequences(in)
	if !errors.Is(err, readErr) || len(entries) != 1 || entries[0].name != "good" {
		t.Errorf("entries = %+v, error = %v, want good followed by a read error", entries, err)
	}
	emitErr := errors.New("emit failed")
	if err := readDictSequences(strings.NewReader(">a\nAC\n"), func(string, int, string) error {
		return emitErr
	}); !errors.Is(err, emitErr) {
		t.Errorf("error = %v, want %v", err, emitErr)
	}
}

type dictTestSequence byte

func (b dictTestSequence) Read(p []byte) (int, error) {
	for i := range p {
		p[i] = byte(b)
	}
	return len(p), nil
}

func TestReadDictSequencesUnwrapped(t *testing.T) {
	const length = 33*1024*1024 + 17
	// The old scanner rejected sequences whose unwrapped line exceeded 32 MiB.
	in := io.MultiReader(strings.NewReader(">long\n"), io.LimitReader(dictTestSequence('a'), length))
	entries, err := testDictSequences(in)
	if err != nil {
		t.Fatal(err)
	}
	m5 := md5.New()
	if _, err := io.CopyN(m5, dictTestSequence('A'), length); err != nil {
		t.Fatal(err)
	}
	want := dictSequenceEntry{"long", length, fmt.Sprintf("%x", m5.Sum(nil))}
	if len(entries) != 1 || entries[0] != want {
		t.Errorf("entries = %+v, want %+v", entries, want)
	}
}

func BenchmarkReadDictSequences(b *testing.B) {
	for _, tc := range []struct {
		name string
		line string
	}{
		{"wrapped", strings.Repeat("acgt", 16) + "\n"},
		{"unwrapped", strings.Repeat("acgt", 16)},
	} {
		b.Run(tc.name, func(b *testing.B) {
			data := ">chr1\n" + strings.Repeat(tc.line, 64*1024)
			b.SetBytes(int64(len(data)))
			b.ReportAllocs()
			b.ResetTimer()
			for i := 0; i < b.N; i++ {
				err := readDictSequences(strings.NewReader(data), func(string, int, string) error { return nil })
				if err != nil {
					b.Fatal(err)
				}
			}
		})
	}
}
