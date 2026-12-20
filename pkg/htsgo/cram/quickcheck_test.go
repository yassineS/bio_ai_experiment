package cram

import (
	"bytes"
	"errors"
	"io"
	"testing"
)

func TestCheckEOF(t *testing.T) {
	for _, tc := range []struct {
		name         string
		major, minor byte
		marker       []byte
	}{
		{"2.1", 2, 1, eofMarkerV2},
		{"3.0", 3, 0, eofMarkerV3},
		{"3.1", 3, 1, eofMarkerV3},
		{"4.0", 4, 0, eofMarkerV4},
	} {
		t.Run(tc.name, func(t *testing.T) {
			input := append([]byte("other file contents"), tc.marker...)
			check := func(input []byte, want bool) {
				t.Helper()
				ok, err := CheckEOF(bytes.NewReader(input), tc.major, tc.minor)
				if err != nil || ok != want {
					t.Errorf("CheckEOF = (%t, %v), want (%t, nil)", ok, err, want)
				}
			}
			check(input, true)
			check(append(bytes.Clone(input), 'x'), false)

			changedNibble := bytes.Clone(input)
			index := len(input) - len(tc.marker) + 8
			changedNibble[index] ^= 0xf0
			check(changedNibble, tc.major < 4)
			changedNibble[index] ^= 1
			check(changedNibble, false)

			if ok, err := CheckEOF(bytes.NewReader(tc.marker[:len(tc.marker)-1]), tc.major, tc.minor); ok || err == nil {
				t.Errorf("CheckEOF on undersized file = (%t, %v), want an error", ok, err)
			}
		})
	}
}

func TestCheckEOFWithoutMarkerRequirement(t *testing.T) {
	for _, version := range [][2]byte{{1, 0}, {2, 0}} {
		r := bytes.NewReader(nil)
		if ok, err := CheckEOF(r, version[0], version[1]); !ok || err != nil {
			t.Errorf("CheckEOF(%d.%d) = (%t, %v), want (true, nil)", version[0], version[1], ok, err)
		}
	}
}

type eofCheckShortRead struct{ *bytes.Reader }

func (r eofCheckShortRead) Read(p []byte) (int, error) {
	if len(p) == 0 {
		return 0, nil
	}
	n, _ := r.Reader.Read(p[:1])
	return n, io.EOF
}

func TestCheckEOFUnexpectedShortRead(t *testing.T) {
	r := eofCheckShortRead{bytes.NewReader(eofMarkerV3)}
	if ok, err := CheckEOF(r, 3, 0); ok || !errors.Is(err, io.ErrUnexpectedEOF) {
		t.Errorf("CheckEOF = (%t, %v), want (false, unexpected EOF)", ok, err)
	}
}
