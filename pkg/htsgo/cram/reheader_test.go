package cram

import (
	"bytes"
	"encoding/base64"
	"errors"
	"io"
	"math/rand"
	"os"
	"os/exec"
	"path/filepath"
	"reflect"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func reheaderTestFile(t *testing.T, data []byte) *os.File {
	t.Helper()
	f, err := os.CreateTemp(t.TempDir(), "*.cram")
	if err != nil {
		t.Fatal(err)
	}
	t.Cleanup(func() { f.Close() })
	if _, err := f.Write(data); err != nil {
		t.Fatal(err)
	}
	return f
}

func reheaderTestBytes(t *testing.T, f *os.File) []byte {
	t.Helper()
	b, err := os.ReadFile(f.Name())
	if err != nil {
		t.Fatal(err)
	}
	return b
}

func TestReheaderInPlaceFailures(t *testing.T) {
	var src bytes.Buffer
	if err := WriteCRAM(&src, writerTestHeader(), nil); err != nil {
		t.Fatal(err)
	}
	bad := bytes.Clone(src.Bytes())
	bad[len(bad)-len(eofMarkerV3)-1] ^= 1 // Header block CRC.
	fail := errors.New("replacement failed")
	for _, tc := range []struct {
		name    string
		data    []byte
		replace func(*sam.Header) (*sam.Header, error)
		want    error
	}{
		{"size", src.Bytes(), func(h *sam.Header) (*sam.Header, error) {
			return sam.ParseHeaderText(h.Text() + "@CO\t" + strings.Repeat("x", 50000) + "\n")
		}, ErrHeaderTooLarge},
		{"callback", src.Bytes(), func(*sam.Header) (*sam.Header, error) { return nil, fail }, fail},
		{"missingCallback", src.Bytes(), nil, nil},
		{"nil", src.Bytes(), func(*sam.Header) (*sam.Header, error) { return nil, nil }, nil},
		{"crc", bad, func(*sam.Header) (*sam.Header, error) { t.Fatal("callback on corrupt input"); return nil, nil }, nil},
	} {
		t.Run(tc.name, func(t *testing.T) {
			f := reheaderTestFile(t, tc.data)
			if err := ReheaderInPlace(f, tc.replace); err == nil || (tc.want != nil && !errors.Is(err, tc.want)) {
				t.Fatalf("ReheaderInPlace error = %v, want failure (%v)", err, tc.want)
			}
			if !bytes.Equal(reheaderTestBytes(t, f), tc.data) {
				t.Fatal("failed reheader changed the file")
			}
		})
	}
}

func TestReheaderWithoutLandmarks(t *testing.T) {
	var src bytes.Buffer
	h := writerTestHeader()
	if err := WriteCRAM(&src, h, nil); err != nil {
		t.Fatal(err)
	}
	f := reheaderTestFile(t, src.Bytes())
	if err := ReheaderInPlace(f, func(old *sam.Header) (*sam.Header, error) { return old, nil }); err != nil {
		t.Fatal(err)
	}
	if !bytes.Equal(reheaderTestBytes(t, f), src.Bytes()) {
		t.Fatal("exact-fit replacement changed file")
	}
	if err := ReheaderInPlace(f, func(*sam.Header) (*sam.Header, error) {
		return sam.ParseHeaderText("@HD\tVN:1.6\n")
	}); err != nil {
		t.Fatal(err)
	}
	data := reheaderTestBytes(t, f)
	rd, err := NewReader(bytes.NewReader(data))
	if err != nil {
		t.Fatal(err)
	}
	if got, err := rd.ReadSAMHeader(); err != nil || got.Text() != "@HD\tVN:1.6\n" {
		t.Fatalf("shorter replacement = %v, %v", got, err)
	}
	if _, err := rd.Next(); err != io.EOF {
		t.Fatalf("lost EOF marker: %v", err)
	}
	truncated := data[:len(data)-len(eofMarkerV3)-1]
	if err := Reheader(bytes.NewReader(truncated), io.Discard, func(h *sam.Header) (*sam.Header, error) {
		return h, nil
	}); !errors.Is(err, io.ErrUnexpectedEOF) {
		t.Fatalf("truncated padding: %v", err)
	}
	data[len(truncated)] = 1
	if _, err := BuildCRAI(bytes.NewReader(data)); err == nil {
		t.Fatal("accepted nonzero header padding")
	}
}

func TestReheaderUpstream(t *testing.T) {
	tool := upstreamSamtoolsCram(t)
	const old = "@HD\tVN:1.6\n@SQ\tSN:x\tLN:40\n"
	const updated = old + "@CO\tchanged\n"
	const record = "r\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
	hdrPath := filepath.Join(t.TempDir(), "header.sam")
	if err := os.WriteFile(hdrPath, []byte(updated), 0600); err != nil {
		t.Fatal(err)
	}
	for _, v := range []string{"2.1", "3.0", "3.1"} {
		t.Run(v, func(t *testing.T) {
			cmd := exec.Command(tool, "view", "--no-PG", "-C", "--output-fmt-option", "no_ref", "--output-fmt-option", "version="+v)
			cmd.Stdin = strings.NewReader(old + record)
			src, err := cmd.Output()
			if err != nil {
				t.Fatal(err)
			}
			idx, err := BuildCRAI(bytes.NewReader(src))
			if err != nil || len(idx) != 1 {
				t.Fatalf("original CRAI = %v, %v", idx, err)
			}
			oracle := reheaderTestFile(t, src)
			if out, err := exec.Command(tool, "reheader", "-i", "-P", hdrPath, oracle.Name()).CombinedOutput(); err != nil {
				t.Fatalf("upstream in-place reheader: %v, %s", err, out)
			}
			wantHeader := samtoolsHeader(t, tool, oracle.Name())
			wantRecords := samtoolsViewRecords(t, tool, oracle.Name())
			check := func(f *os.File, inPlace bool, text string) {
				t.Helper()
				if got := samtoolsHeader(t, tool, f.Name()); got != text {
					t.Fatalf("samtools header = %q, want %q", got, text)
				}
				if got := samtoolsViewRecords(t, tool, f.Name()); !reflect.DeepEqual(got, wantRecords) {
					t.Fatalf("records = %v, want %v", got, wantRecords)
				}
				got := reheaderTestBytes(t, f)
				after, err := BuildCRAI(bytes.NewReader(got))
				if err != nil || len(after) != 1 {
					t.Fatalf("updated CRAI = %v, %v", after, err)
				}
				if inPlace && !reflect.DeepEqual(after, idx) {
					t.Fatalf("in-place CRAI changed from %v to %v", idx, after)
				}
				if !bytes.Equal(src[:fileDefSize], got[:fileDefSize]) ||
					!bytes.Equal(src[idx[0].ContainerOffset:], got[after[0].ContainerOffset:]) {
					t.Fatal("file definition or compressed data changed")
				}
			}
			f := reheaderTestFile(t, src)
			err = ReheaderInPlace(f, func(h *sam.Header) (*sam.Header, error) {
				if h.Text() != old {
					t.Fatalf("original header = %q", h.Text())
				}
				return sam.ParseHeaderText(updated)
			})
			if err != nil {
				t.Fatal(err)
			}
			check(f, true, wantHeader)

			// Use the upstream-edited file as input. Its v3 container has
			// trailing free space instead of a second padding block.
			text := updated + "@CO\t" + strings.Repeat("compressible", 500) + "\n"
			var buf bytes.Buffer
			err = Reheader(bytes.NewReader(reheaderTestBytes(t, oracle)), &buf, func(h *sam.Header) (*sam.Header, error) {
				if h.Text() != wantHeader {
					t.Fatalf("upstream-edited header = %q", h.Text())
				}
				return sam.ParseHeaderText(text)
			})
			if err != nil {
				t.Fatal(err)
			}
			check(reheaderTestFile(t, buf.Bytes()), false, text)

			before := reheaderTestBytes(t, f)
			noise := make([]byte, 16000)
			rand.New(rand.NewSource(1)).Read(noise)
			err = ReheaderInPlace(f, func(h *sam.Header) (*sam.Header, error) {
				return sam.ParseHeaderText(h.Text() + "@CO\t" + base64.StdEncoding.EncodeToString(noise) + "\n")
			})
			if !errors.Is(err, ErrHeaderTooLarge) || !bytes.Equal(before, reheaderTestBytes(t, f)) {
				t.Fatalf("oversized in-place replacement: %v, original must be intact", err)
			}
		})
	}
}

func TestReheaderDraftV4(t *testing.T) {
	var src, out bytes.Buffer
	if err := WriteCRAMVersion(&src, writerTestHeader(), nil, VersionV40); err != nil {
		t.Fatal(err)
	}
	const updated = "@HD\tVN:1.6\n"
	replace := func(*sam.Header) (*sam.Header, error) { return sam.ParseHeaderText(updated) }
	if err := Reheader(bytes.NewReader(src.Bytes()), &out, replace); err != nil {
		t.Fatal(err)
	}
	rd, err := NewReader(&out)
	if err != nil {
		t.Fatal(err)
	}
	if got, err := rd.ReadSAMHeader(); err != nil || got.Text() != updated || rd.def.Major != 4 {
		t.Fatalf("CRAM v4 header = %v, %v", got, err)
	}
	if _, err := rd.Next(); err != io.EOF {
		t.Fatalf("lost EOF marker: %v", err)
	}
	f := reheaderTestFile(t, src.Bytes())
	if err := ReheaderInPlace(f, replace); err == nil || !bytes.Equal(src.Bytes(), reheaderTestBytes(t, f)) {
		t.Fatal("in-place edit must reject draft CRAM v4 without writing")
	}
}
