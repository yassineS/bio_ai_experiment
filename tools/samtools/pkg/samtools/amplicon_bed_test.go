package samtools

import (
	"os"
	"path/filepath"
	"reflect"
	"strings"
	"testing"
)

func TestReadPrimerBED(t *testing.T) {
	path := writePrimerBEDFixture(t, "# primer annotations\n\ntrack name=primers\nbrowser position chr1:1-20\n"+
		"chr2 40 50 first 007 - extra ignored\r\nchr1\t8\t19\nchr2 2 10 second")
	got, err := readPrimerBED(path, false)
	if err != nil {
		t.Fatal(err)
	}
	want := primerBED{
		names: []string{"chr2", "chr1"},
		sites: map[string][]primerSite{
			"chr2": {{start: 40, end: 50, name: "first", score: "007"}, {start: 2, end: 10, name: "second"}},
			"chr1": {{start: 8, end: 19}},
		},
	}
	if !reflect.DeepEqual(got, want) {
		t.Errorf("readPrimerBED() = %#v, want %#v", got, want)
	}
}

func TestReadPrimerBEDStrand(t *testing.T) {
	path := writePrimerBEDFixture(t, "chr1 1 3 forward n/a +\nchr1 8 9 reverse . -\n")
	got, err := readPrimerBED(path, true)
	if err != nil {
		t.Fatal(err)
	}
	want := []primerSite{
		{start: 1, end: 3, name: "forward", score: "n/a"},
		{start: 8, end: 9, name: "reverse", score: ".", reverse: true},
	}
	if !reflect.DeepEqual(got.sites["chr1"], want) {
		t.Errorf("chr1 sites = %#v, want %#v", got.sites["chr1"], want)
	}
}

func TestReadPrimerBEDErrors(t *testing.T) {
	tests := []struct {
		name, content string
		strand        bool
		want          string
	}{
		{"empty", "# no sites\n", false, "contains no sites"},
		{"missing end", "chr1 10\n", false, "line 1 has 2 columns"},
		{"missing strand", "chr1 10 11 p 1\n", true, "line 1 has 5 columns"},
		{"bad strand", "chr1 0 2 p 1 .\n", true, "invalid strand"},
		{"bad start", "chr1 x 10\n", false, "invalid start"},
		{"bad end", "# comment\nchr1 0 x\n", false, "line 2 invalid end"},
		{"long reference", strings.Repeat("r", 1024) + " 0 1\n", false, "reference name exceeds 1023 bytes"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			path := writePrimerBEDFixture(t, tt.content)
			_, err := readPrimerBED(path, tt.strand)
			if err == nil || !strings.Contains(err.Error(), tt.want) {
				t.Errorf("readPrimerBED() error = %v, want %q", err, tt.want)
			}
		})
	}
}

func writePrimerBEDFixture(t *testing.T, content string) string {
	t.Helper()
	path := filepath.Join(t.TempDir(), "primers.bed")
	if err := os.WriteFile(path, []byte(content), 0o600); err != nil {
		t.Fatal(err)
	}
	return path
}
