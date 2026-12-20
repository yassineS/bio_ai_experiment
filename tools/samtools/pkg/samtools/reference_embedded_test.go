package samtools

import (
	"bytes"
	"fmt"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestEmbeddedReferenceUpstreamParity(t *testing.T) {
	bin := upstreamSamtools(t)
	dir := t.TempDir()
	fasta := filepath.Join(dir, "ref.fa")
	alignments := filepath.Join(dir, "reads.sam")
	const ref = ">chr1\nACGTACGTACGTACGTACGT\n>chr2\nAACCTTAACC\n>chr3\nCCCCC\n"
	const reads = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:20
@SQ	SN:chr2	LN:10
@SQ	SN:chr3	LN:5
r1	0	chr1	3	60	4M	*	0	0	GTAC	IIII
r2	0	chr1	15	60	3M	*	0	0	GTA	III
r3	0	chr2	1	60	3M	*	0	0	AAC	III
r4	4	*	0	0	*	*	0	0	TTA	III
`
	for path, body := range map[string]string{fasta: ref, alignments: reads} {
		if err := os.WriteFile(path, []byte(body), 0o600); err != nil {
			t.Fatal(err)
		}
	}
	runOracle := func(t *testing.T, args ...string) []byte {
		t.Helper()
		out, err := exec.Command(bin, args...).CombinedOutput()
		if err != nil {
			t.Fatalf("samtools %v: %v\n%s", args, err, out)
		}
		return out
	}
	runOracle(t, "faidx", fasta)
	for _, version := range []string{"2.1", "3.0", "3.1"} {
		t.Run(version, func(t *testing.T) {
			input := filepath.Join(dir, version+".cram")
			runOracle(t, "view", "-C", "-T", fasta, "--output-fmt-option", "version="+version,
				"--output-fmt-option", "embed_ref=1", "--output-fmt-option", "seqs_per_slice=1",
				"--output-fmt-option", "slices_per_container=2", "-o", input, alignments)
			runOracle(t, "index", input)
			for _, spec := range []string{"", "chr1:4-16", "chr1:7-12", "chr1:1-2", "chr1:17-19", "chr1:10-30", "chr1:4", "chr2", "chr3:1-2", "chr3:2-3"} {
				t.Run(spec, func(t *testing.T) {
					args := []string{"reference", "-e", "-q"}
					if spec != "" {
						args = append(args, "-r", spec)
					}
					want := runOracle(t, append(args, input)...)
					var got bytes.Buffer
					err := embeddedReference(input, spec, func(_ int, name string, bases []byte) error {
						_, err := fmt.Fprintf(&got, ">%s\n%s\n", name, bases)
						return err
					})
					if err != nil {
						t.Fatal(err)
					}
					if !bytes.Equal(got.Bytes(), want) {
						t.Fatalf("got %q, want %q", got.Bytes(), want)
					}
				})
			}
			emitted := false
			if err := embeddedReference(input, "chr1:30-32", func(_ int, name string, bases []byte) error {
				emitted = true
				if name != "chr1:30-32" || len(bases) != 0 {
					t.Fatalf("got %q %q for out-of-bounds region", name, bases)
				}
				return nil
			}); err != nil {
				t.Fatal(err)
			}
			if !emitted {
				t.Fatal("out-of-bounds region did not emit a header")
			}
		})
	}
	withoutRef := filepath.Join(dir, "no-ref.cram")
	runOracle(t, "view", "-C", "--output-fmt-option", "no_ref=1", "-o", withoutRef, alignments)
	if err := embeddedReference(withoutRef, "", func(_ int, _ string, _ []byte) error { return nil }); err == nil || !strings.Contains(err.Error(), "without embedded reference") {
		t.Fatalf("CRAM without embedded reference returned %v", err)
	}
}
