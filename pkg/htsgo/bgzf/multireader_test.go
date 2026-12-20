package bgzf

import (
	"bytes"
	"crypto/rand"
	"fmt"
	"io"
	"testing"
	"time"
)

// makeBGZF compresses payload into a complete BGZF stream (with EOF block).
func makeBGZF(t *testing.T, payload []byte) []byte {
	t.Helper()
	var buf bytes.Buffer
	w := NewWriter(&buf)
	if _, err := w.Write(payload); err != nil {
		t.Fatalf("write: %v", err)
	}
	if err := w.Close(); err != nil {
		t.Fatalf("close: %v", err)
	}
	return buf.Bytes()
}

// TestMultiReader_MatchesSequential proves the parallel reader decodes a
// multi-block BGZF stream to exactly the same bytes as the sequential Reader,
// for a range of worker counts.
func TestMultiReader_MatchesSequential(t *testing.T) {
	// A payload several blocks long so the parallel path is exercised.
	payload := make([]byte, 5*MaxBlockSize+1234)
	if _, err := rand.Read(payload); err != nil {
		t.Fatalf("rand: %v", err)
	}
	compressed := makeBGZF(t, payload)

	// Sequential reference decode.
	seq, err := NewReader(bytes.NewReader(compressed))
	if err != nil {
		t.Fatalf("NewReader: %v", err)
	}
	want, err := io.ReadAll(seq)
	if err != nil {
		t.Fatalf("sequential ReadAll: %v", err)
	}
	if !bytes.Equal(want, payload) {
		t.Fatalf("sequential decode mismatch: %d vs %d bytes", len(want), len(payload))
	}

	for _, threads := range []int{1, 2, 3, 8} {
		mr, err := NewMultiReader(bytes.NewReader(compressed), threads)
		if err != nil {
			t.Fatalf("NewMultiReader(%d): %v", threads, err)
		}
		got, err := io.ReadAll(mr)
		if err != nil {
			t.Fatalf("threads=%d ReadAll: %v", threads, err)
		}
		_ = mr.Close()
		if !bytes.Equal(got, want) {
			t.Fatalf("threads=%d decode differs from sequential (%d vs %d bytes)", threads, len(got), len(want))
		}
	}
}

// TestMultiReader_Truncated reports ErrTruncated when the EOF block is absent,
// matching the sequential reader's contract.
func TestMultiReader_Truncated(t *testing.T) {
	payload := bytes.Repeat([]byte("ACGT"), 10000)
	compressed := makeBGZF(t, payload)
	// Drop the trailing 28-byte EOF block.
	truncated := compressed[:len(compressed)-len(EOFBlock)]

	mr, err := NewMultiReader(bytes.NewReader(truncated), 4)
	if err != nil {
		t.Fatalf("NewMultiReader: %v", err)
	}
	_, err = io.ReadAll(mr)
	if err != ErrTruncated {
		t.Fatalf("want ErrTruncated, got %v", err)
	}
}

// TestMultiReader_EarlyClose closes a MultiReader after reading only a prefix of
// a multi-block stream, then confirms the goroutines unwind (no leak/hang). Run
// under -race to also assert there is no data race on the teardown path.
func TestMultiReader_EarlyClose(t *testing.T) {
	payload := make([]byte, 8*MaxBlockSize)
	if _, err := rand.Read(payload); err != nil {
		t.Fatalf("rand: %v", err)
	}
	compressed := makeBGZF(t, payload)
	mr, err := NewMultiReader(bytes.NewReader(compressed), 4)
	if err != nil {
		t.Fatalf("NewMultiReader: %v", err)
	}
	// Read only a small prefix, then abandon the stream.
	prefix := make([]byte, 100)
	if _, err := io.ReadFull(mr, prefix); err != nil {
		t.Fatalf("ReadFull prefix: %v", err)
	}
	if err := mr.Close(); err != nil {
		t.Fatalf("Close: %v", err)
	}
	// Close is idempotent.
	if err := mr.Close(); err != nil {
		t.Fatalf("second Close: %v", err)
	}
}

func TestMultiReader_CloseWithOpenSource(t *testing.T) {
	r, w := io.Pipe()
	defer r.Close()
	defer w.Close()
	mr, err := NewMultiReader(r, 4)
	if err != nil {
		t.Fatal(err)
	}
	if err := mr.Close(); err != nil {
		t.Fatal(err)
	}
	select {
	case _, ok := <-mr.results:
		if ok {
			t.Fatal("unexpected decoded block from a source with no data")
		}
	case <-time.After(5 * time.Second):
		t.Fatal("decoder workers did not stop")
	}
}

// TestMultiReader_Empty decodes an empty (EOF-only) BGZF stream to zero bytes.
func TestMultiReader_Empty(t *testing.T) {
	compressed := makeBGZF(t, nil)
	mr, err := NewMultiReader(bytes.NewReader(compressed), 4)
	if err != nil {
		t.Fatalf("NewMultiReader: %v", err)
	}
	got, err := io.ReadAll(mr)
	if err != nil {
		t.Fatalf("ReadAll: %v", err)
	}
	if len(got) != 0 {
		t.Fatalf("want 0 bytes, got %d", len(got))
	}
}

// BenchmarkMultiReader measures pure BGZF block-decode throughput at 1 vs
// several worker goroutines, isolating the inflate work (the part `-@` input
// threading parallelises) from any downstream record parsing. The payload is
// compressible (so deflate does real work per block) and spans many blocks. Run
// with `go test -run=^$ -bench=BenchmarkMultiReader ./pkg/htsgo/bgzf/...`.
func BenchmarkMultiReader(b *testing.B) {
	// ~64 MiB of moderately compressible data => hundreds of BGZF blocks.
	payload := bytes.Repeat([]byte("ACGTACGTNNNNacgtACGTTTTTGGGGCCCCAAAA\n"), 1800000)
	var buf bytes.Buffer
	w := NewWriter(&buf)
	if _, err := w.Write(payload); err != nil {
		b.Fatalf("write: %v", err)
	}
	if err := w.Close(); err != nil {
		b.Fatalf("close: %v", err)
	}
	compressed := buf.Bytes()
	for _, threads := range []int{1, 2, 4, 8} {
		b.Run(fmt.Sprintf("threads=%d", threads), func(b *testing.B) {
			b.SetBytes(int64(len(payload)))
			for i := 0; i < b.N; i++ {
				mr, err := NewMultiReader(bytes.NewReader(compressed), threads)
				if err != nil {
					b.Fatalf("NewMultiReader: %v", err)
				}
				if _, err := io.Copy(io.Discard, mr); err != nil {
					b.Fatalf("Copy: %v", err)
				}
				mr.Close()
			}
		})
	}
}

func TestMultiReader_VirtualOffset(t *testing.T) {
	var compressed bytes.Buffer
	w := NewWriter(&compressed)
	blocks := []string{"abc", "DEFG", "hi"}
	starts := make([]uint64, 0, len(blocks)+1)
	for _, block := range blocks {
		starts = append(starts, uint64(compressed.Len())<<16)
		if _, err := io.WriteString(w, block); err != nil {
			t.Fatal(err)
		}
		if err := w.Flush(); err != nil {
			t.Fatal(err)
		}
	}
	starts = append(starts, uint64(compressed.Len())<<16)
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}

	for _, threads := range []int{1, 4} {
		t.Run(fmt.Sprintf("threads=%d", threads), func(t *testing.T) {
			mr, err := NewMultiReader(bytes.NewReader(compressed.Bytes()), threads)
			if err != nil {
				t.Fatal(err)
			}
			defer mr.Close()
			if got := mr.VirtualOffset(); got != 0 {
				t.Errorf("initial virtual offset = %#x, want 0", got)
			}

			steps := []struct {
				read      string
				remainder string
				offset    uint64
			}{
				{"a", "bc", starts[0] + 1},
				{"bc", "", starts[1]},
				{"DEFGh", "i", starts[2] + 1},
				{"i", "", starts[3]},
			}
			for _, step := range steps {
				data := make([]byte, len(step.read))
				n, err := io.ReadFull(mr, data)
				if n != len(data) || err != nil || string(data) != step.read {
					t.Fatalf("Read = (%q, %d, %v), want %q", data, n, err, step.read)
				}
				if got := mr.VirtualOffset(); got != step.offset {
					t.Errorf("virtual offset after %q = %#x, want %#x", data, got, step.offset)
				}
				if got := string(mr.DecompressedRemainder()); got != step.remainder {
					t.Errorf("remainder after %q = %q, want %q", data, got, step.remainder)
				}
			}
			if n, err := mr.Read(make([]byte, 1)); n != 0 || err != io.EOF {
				t.Fatalf("Read at EOF = (%d, %v), want (0, EOF)", n, err)
			}
			if got, want := mr.VirtualOffset(), uint64(compressed.Len())<<16; got != want {
				t.Errorf("virtual offset after EOF = %#x, want %#x", got, want)
			}
		})
	}
}
