package samtools

import (
	"bytes"
	"errors"
	"io"
	"os"
	"os/exec"
	"path/filepath"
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
	check := func(t *testing.T, input string, o ReferenceOptions) {
		t.Helper()
		args := []string{"reference", "-q"}
		if o.Embedded {
			args = append(args, "-e")
		}
		if o.Region != "" {
			args = append(args, "-r", o.Region)
		}
		want := runOracle(t, append(args, input)...)
		var got bytes.Buffer
		o.Quiet = true
		if err := Reference(input, &got, io.Discard, o); err != nil {
			t.Fatal(err)
		}
		if !bytes.Equal(got.Bytes(), want) {
			t.Errorf("%v: got %q, want %q", args, got.Bytes(), want)
		}
	}
	bam := filepath.Join(dir, "reads.bam")
	runOracle(t, "view", "-b", "-o", bam, alignments)
	runOracle(t, "index", bam)
	for _, spec := range []string{".", "*", "chr1:1-2", "chr1:1-4"} {
		check(t, bam, ReferenceOptions{Region: spec})
	}
	runOracle(t, "faidx", fasta)
	for _, version := range []string{"2.1", "3.0", "3.1"} {
		t.Run(version, func(t *testing.T) {
			input := filepath.Join(dir, version+".cram")
			runOracle(t, "view", "-C", "-T", fasta, "--output-fmt-option", "version="+version,
				"--output-fmt-option", "embed_ref=1", "--output-fmt-option", "seqs_per_slice=1",
				"--output-fmt-option", "slices_per_container=2", "-o", input, alignments)
			runOracle(t, "index", input)
			// The MD iterator filters individual records, while -e uses the
			// embedded slice bounds. Exercise both against the same CRAI.
			for _, spec := range []string{"", ".", "*", "chr1:4-16", "chr1:7-12", "chr1:1-2", "chr1:17-19", "chr1:10-30", "chr1:4", "chr2", "chr3:1-2", "chr3:2-3"} {
				t.Run(spec, func(t *testing.T) {
					check(t, input, ReferenceOptions{Region: spec, Embedded: true})
					check(t, input+"##idx##"+input+".crai", ReferenceOptions{Region: spec})
				})
			}
			var got bytes.Buffer
			if err := Reference(input, &got, io.Discard, ReferenceOptions{Embedded: true, Region: "chr1:30-32"}); err != nil {
				t.Fatal(err)
			}
			if got.String() != ">chr1:30-32\n" {
				t.Fatalf("out-of-bounds region: got %q", got.String())
			}
		})
	}
	withoutRef := filepath.Join(dir, "no-ref.cram")
	runOracle(t, "view", "-C", "--output-fmt-option", "no_ref=1", "-o", withoutRef, alignments)
	if err := Reference(withoutRef, io.Discard, io.Discard, ReferenceOptions{Embedded: true}); !errors.Is(err, ErrReferenceNoEmbedded) {
		t.Fatalf("CRAM without embedded reference returned %v", err)
	}
}
