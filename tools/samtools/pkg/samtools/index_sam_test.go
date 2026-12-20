package samtools

import (
	"bytes"
	"compress/gzip"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
)

func indexSAMFixture(t *testing.T, blocks ...string) []byte {
	t.Helper()
	var out bytes.Buffer
	w := bgzf.NewWriter(&out)
	for _, block := range blocks {
		if _, err := io.WriteString(w, block); err != nil {
			t.Fatal(err)
		}
		if err := w.Flush(); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
	return out.Bytes()
}

func TestIndexBGZFSAMVirtualOffsets(t *testing.T) {
	const header = "@SQ\tSN:chr1\tLN:1000\n"
	input := indexSAMFixture(t,
		header+"first\t0",
		"\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\n",
		"second\t4\tchr1\t5\t0\t1M\t*\t0\t0\tA\tI",
	)
	const wantBeg = uint64(len(header))
	wantEnd := uint64(len(input)-len(bgzf.EOFBlock)) << 16
	for _, tc := range []struct {
		name    string
		threads int
		input   []byte
	}{
		{"sequential", 0, input},
		{"threaded", 3, input},
		{"without EOF marker", 0, input[:len(input)-len(bgzf.EOFBlock)]},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var buf bytes.Buffer
			if err := indexBGZFSAM(bytes.NewReader(tc.input), &buf, IndexOptions{Threads: tc.threads}); err != nil {
				t.Fatal(err)
			}
			idx, err := bam.ReadBAI(&buf)
			if err != nil {
				t.Fatal(err)
			}
			beg, end, ok := idx.MetaBounds(0)
			if !ok || beg != wantBeg || end != wantEnd {
				t.Errorf("reference bounds: got (%#x, %#x, %t), want (%#x, %#x, true)", beg, end, ok, wantBeg, wantEnd)
			}
			mapped, unmapped, ok := idx.MetaCounts(0)
			if !ok || mapped != 1 || unmapped != 1 {
				t.Errorf("reference counts: got (%d, %d, %t), want (1, 1, true)", mapped, unmapped, ok)
			}
		})
	}
}

func TestIndexBGZFSAMRejectsInvalidRecords(t *testing.T) {
	const header = "@SQ\tSN:chr1\tLN:1000\n"
	for _, tc := range []struct {
		name, header, record string
	}{
		{"blank line", header, "\n"},
		{"malformed record", header, "bad\t0\tchr1\n"},
		{"CIGAR and SEQ length mismatch", header, "read\t0\tchr1\t1\t60\t1M\t*\t0\t0\tAAA\tIII\n"},
		{"unsorted positions", header, "late\t0\tchr1\t50\t60\t1M\t*\t0\t0\tA\tI\nearly\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\n"},
		{"missing reference length", "@SQ\tSN:chr1\n", ""},
		{"duplicate reference name", header + header, ""},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var out bytes.Buffer
			if err := indexBGZFSAM(bytes.NewReader(indexSAMFixture(t, tc.header, tc.record)), &out, IndexOptions{}); err == nil {
				t.Fatal("index accepted an invalid SAM stream")
			}
			if out.Len() != 0 {
				t.Errorf("invalid SAM yielded %d index bytes", out.Len())
			}
		})
	}
}

func TestIndexBGZFSAMRejectsUnrepresentableCSILength(t *testing.T) {
	input := indexSAMFixture(t, "@SQ\tSN:chr1\tLN:9223372036854775807\n")
	var out bytes.Buffer
	err := indexBGZFSAM(bytes.NewReader(input), &out, IndexOptions{SelectCSI: true})
	if err == nil || !strings.Contains(err.Error(), "exceeds CSI capacity") {
		t.Fatalf("got %v, want CSI capacity error", err)
	}
	if out.Len() != 0 {
		t.Errorf("unrepresentable reference yielded %d index bytes", out.Len())
	}
}

func TestIndexBGZFSAMUpstream(t *testing.T) {
	upstream := upstreamSamtools(t)
	// The header and first alignment cross explicit block boundaries. The
	// first alignment's tag then spans multiple full-sized BGZF blocks.
	input := indexSAMFixture(t,
		"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:",
		"1000000\tAN:alias\n@SQ\tSN:chr2\tLN:4294968000\nfirst\t0X10\talias\t100",
		"\t60\t1M\t*\t0\t0\tA\tI\tZZ:Z:"+strings.Repeat("A", 150000)+"\n"+
			"placed\t04\tchr1\t16383\t0\t20000D1M\t*\t0\t0\tA\tI\n",
		"third\t0\tchr1\t18000\t60\t1M\t*\t0\t0\tA\tI\r\n",
		"last\t0\tchr2\t80\t60\t1M\t*\t0\t0\t*\t*",
	)
	path := filepath.Join(t.TempDir(), "reads.sam.gz")
	if err := os.WriteFile(path, input, 0600); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		name, flag string
		csi        bool
	}{
		{"BAI", "-b", false},
		{"CSI", "-c", true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			indexPath := filepath.Join(t.TempDir(), "upstream.index")
			if out, err := exec.Command(upstream, "index", tc.flag, path, indexPath).CombinedOutput(); err != nil {
				t.Fatalf("upstream index: %v\n%s", err, out)
			}
			want, err := os.ReadFile(indexPath)
			if err != nil {
				t.Fatal(err)
			}
			var buf bytes.Buffer
			if err := indexBGZFSAM(bytes.NewReader(input), &buf, IndexOptions{SelectCSI: tc.csi, Threads: 3}); err != nil {
				t.Fatal(err)
			}
			got := buf.Bytes()
			if tc.csi {
				got = decompressSAMIndex(t, got)
				want = decompressSAMIndex(t, want)
			}
			if !bytes.Equal(got, want) {
				t.Errorf("%s index bytes differ from upstream\ngot  %x\nwant %x", tc.name, got, want)
			}
		})
	}
}

func decompressSAMIndex(t *testing.T, compressed []byte) []byte {
	t.Helper()
	r, err := gzip.NewReader(bytes.NewReader(compressed))
	if err != nil {
		t.Fatal(err)
	}
	defer r.Close()
	out, err := io.ReadAll(r)
	if err != nil {
		t.Fatal(err)
	}
	return out
}
