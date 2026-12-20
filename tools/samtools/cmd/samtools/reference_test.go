package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestReferenceUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	version, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || !strings.HasPrefix(version, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(version))
	}

	dir := t.TempDir()
	writeFixture := func(name, data string) string {
		t.Helper()
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	prepare := func(args ...string) {
		t.Helper()
		if _, stderr, code := runSam(t, upstream, args...); code != 0 {
			t.Fatalf("prepare %v: exit %d: %s", args, code, stderr)
		}
	}
	// The first alignment has terminal hard and soft clipping, a mismatch,
	// an insertion and a deletion. The record without MD must leave Ns.
	sam := writeFixture("md.sam", `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:68
@SQ	SN:chr2	LN:8
@SQ	SN:chrEmpty	LN:12
complex	0	chr1	3	60	1H2S2=1X1I2D2M1S1H	*	0	0	GGACTACGT	*	MD:Z:2G0^TA2
noMD	0	chr1	14	60	4M	*	0	0	AAAA	*
second	0	chr2	2	60	3M	*	0	0	TGC	*	MD:Z:3
unmapped	4	*	0	0	*	*	0	0	AC	*
`)
	bam := filepath.Join(dir, "md.bam")
	prepare("view", "--no-PG", "-b", "-o", bam, sam)
	prepare("index", bam)

	fasta := writeFixture("reference.fa", ">chr1\nACGTACGTACGTACGTACGT\n>chr2\nTGCATGCA\n")
	// The two chr1 reads share a slice. The embedded bases cover the gap
	// between the reads as well as the aligned positions.
	embeddedSAM := writeFixture("embedded.sam", `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:20
@SQ	SN:chr2	LN:8
first	0	chr1	3	60	4M	*	0	0	GTAC	*
second	0	chr1	10	60	4M	*	0	0	CGTA	*
third	0	chr2	2	60	3M	*	0	0	GCA	*
unmapped	4	*	0	0	*	*	0	0	AC	*
`)
	cram := filepath.Join(dir, "embedded.cram")
	prepare("view", "--no-PG", "-C", "-T", fasta, "--output-fmt-option", "embed_ref=1", "-o", cram, embeddedSAM)
	prepare("index", cram)
	if err := os.Remove(fasta); err != nil {
		t.Fatal(err)
	}

	ours := buildSamtoolsCLI(t)
	for _, tc := range []struct {
		name    string
		input   string
		options []string
		file    bool
		fasta   string
		stderr  string
	}{
		{
			name: "MD_from_SAM", input: sam,
			fasta:  ">chr1\nNNACGTACG" + strings.Repeat("N", 51) + "\nNNNNNNNN\n>chr2\nNTGCNNNN\n",
			stderr: "Dump ref 0 len 68, coverage 10.29%\nDump ref 1 len 8, coverage 37.50%\n",
		},
		{
			name: "MD_indexed_region", input: bam, options: []string{"--region", "chr1:4-15", "-@", "2"},
			fasta: ">chr1:4-15\nCGTACGNNNNNN\n", stderr: "Dump ref 0 len 12, coverage 50.00%\n",
		},
		{
			name: "MD_empty_reference", input: bam, options: []string{"-r", "chrEmpty", "-q"},
			fasta: ">chrEmpty\nNNNNNNNNNNNN\n",
		},
		{
			name: "embedded_full", input: cram, options: []string{"-e"},
			fasta:  ">chr1\nNNGTACGTACGTANNNNNNN\n>chr2\nNGCANNNN\n",
			stderr: "Dump ref 0 len 20, coverage 55.00%\nDump ref 1 len 8, coverage 37.50%\n",
		},
		{
			name: "embedded_region_to_file", input: cram, options: []string{"--embedded", "--region", "chr1:4-15", "--quiet"}, file: true,
			fasta: ">chr1:4-15\nTACGTACGTANN\n",
		},
		{
			name: "embedded_uncovered_region", input: cram, options: []string{"-e", "-r", "chr1:16-18", "-q"},
			fasta: ">chr1:16-18\nNNN\n",
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			check := func(bin string) (string, string) {
				t.Helper()
				args := append([]string{"reference"}, tc.options...)
				var path string
				if tc.file {
					path = filepath.Join(t.TempDir(), "out.fa")
					args = append(args, "-o", path)
				}
				args = append(args, tc.input)
				stdout, stderr, code := runSam(t, bin, args...)
				if code != 0 {
					t.Fatalf("%s %v: exit %d: %s", bin, args, code, stderr)
				}
				if tc.file {
					if stdout != "" {
						t.Fatalf("%s: unexpected stdout with -o: %q", bin, stdout)
					}
					content, err := os.ReadFile(path)
					if err != nil {
						t.Fatal(err)
					}
					stdout = string(content)
				}
				return stdout, stderr
			}
			want, wantErr := check(upstream)
			if want != tc.fasta || wantErr != tc.stderr {
				t.Fatalf("unexpected upstream FASTA %q and stderr %q; fixture expected %q and %q",
					want, wantErr, tc.fasta, tc.stderr)
			}
			got, gotErr := check(ours)
			if got != want || gotErr != wantErr {
				t.Fatalf("FASTA got %q, want %q; stderr got %q, want %q", got, want, gotErr, wantErr)
			}
		})
	}
}
