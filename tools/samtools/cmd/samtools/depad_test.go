package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestDepadUpstream(t *testing.T) {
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
	const header = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:12
@SQ	SN:chr2	LN:8
`
	const correctedHeader = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:8
@SQ	SN:chr2	LN:6
`
	fasta := writeFixture("padded.fa", ">chr1\nAC--GT*A-CGT\n>chr2\nT-CGA-GT\n")
	// The named chr1 and chr2 alignments carry the padded references.
	// The first pair uses clips, an insertion, a deletion and a skip; the
	// gap read starts at the second base of a two-base reference gap.
	embedded := writeFixture("embedded.sam", header+`chr1	0	chr1	1	60	2M2D2M1D1M1D3M	*	0	0	ACGTACGT	*
pair	99	chr1	2	60	1H1S1=1D2M1D1N1M1D1M1S1H	=	10	11	GCTGACA	*	ZZ:Z:keep
gap	0	chr1	4	60	1M1D1M	*	0	0	CT	*
pair	147	chr1	10	60	3M	=	2	-11	CGT	*
chr2	0	chr2	1	60	1M1D3M1D2M	*	0	0	TCGAGT	*
second	0	chr2	7	60	2M	*	0	0	GT	*
unmapped	4	*	0	0	*	*	0	0	AC	*
`)
	const embeddedRecords = `chr1	0	chr1	1	60	8M	*	0	0	ACGTACGT	*
pair	99	chr1	2	60	1H1S1M1P1I1M1D2M1S1H	=	6	11	GCTGACA	*	ZZ:Z:keep
gap	0	chr1	3	60	1P1I1D1M	*	0	0	CT	*
pair	147	chr1	6	60	3M	=	2	-11	CGT	*
chr2	0	chr2	1	60	6M	*	0	0	TCGAGT	*
second	0	chr2	5	60	2M	*	0	0	GT	*
unmapped	4	*	0	0	*	*	0	0	AC	*
`
	const skipWarning = "[depad] WARNING: CIGAR op N treated as op D in read pair\n"
	const headerWarning = "[depad] Warning - reference lengths will not be corrected without FASTA reference\n"

	// The unpaired read checks that a cross-contig mate lookup has restored
	// the reference map for records on the current contig.
	external := writeFixture("external.sam", header+`cross	65	chr1	5	60	2M	chr2	7	0	GT	*
plain	0	chr1	10	60	3M	*	0	0	CGT	*
cross	129	chr2	7	60	2M	chr1	5	0	GT	*
`)
	const externalRecords = `cross	65	chr1	3	60	2M	chr2	5	0	GT	*
plain	0	chr1	6	60	3M	*	0	0	CGT	*
cross	129	chr2	5	60	2M	chr1	3	0	GT	*
`
	bam := filepath.Join(dir, "external.bam")
	if _, stderr, code := runSam(t, upstream, "view", "--no-PG", "-b", "-o", bam, external); code != 0 {
		t.Fatalf("prepare BAM: exit %d: %s", code, stderr)
	}
	ours := buildSamtoolsCLI(t)
	for _, tc := range []struct {
		name    string
		input   string
		flags   []string
		bam     bool
		outFile bool
		want    string
		wantErr string
	}{
		{
			name: "embedded_SAM", input: embedded, flags: []string{"-S", "-s"},
			want: header + embeddedRecords, wantErr: headerWarning + skipWarning,
		},
		{
			name: "embedded_with_FASTA", input: embedded, flags: []string{"--reference", fasta, "-s"},
			want: correctedHeader + embeddedRecords, wantErr: skipWarning,
		},
		{
			name: "external_BAM_stdout", input: bam, flags: []string{"-T", fasta},
			bam: true, want: correctedHeader + externalRecords,
		},
		{
			name: "external_BAM_file", input: bam, flags: []string{"-T", fasta, "-u"},
			bam: true, outFile: true, want: correctedHeader + externalRecords,
		},
	} {
		t.Run(tc.name, func(t *testing.T) {
			run := func(bin string) (string, string) {
				t.Helper()
				args := append([]string{"depad", "--no-PG"}, tc.flags...)
				out := filepath.Join(t.TempDir(), "depad.bam")
				if tc.outFile {
					args = append(args, "-o", out)
				}
				stdout, stderr, code := runSam(t, bin, append(args, tc.input)...)
				if code != 0 {
					t.Fatalf("%s: exit %d: %s", bin, code, stderr)
				}
				if !tc.bam {
					return stdout, stderr
				}
				if tc.outFile {
					if stdout != "" {
						t.Fatalf("%s: unexpected stdout with -o (%d bytes)", bin, len(stdout))
					}
				} else if err := os.WriteFile(out, []byte(stdout), 0600); err != nil {
					t.Fatal(err)
				}
				content, err := os.ReadFile(out)
				if err != nil {
					t.Fatal(err)
				}
				if !strings.HasPrefix(string(content), "\x1f\x8b") {
					t.Fatalf("%s: expected BGZF-framed BAM", bin)
				}
				decoded, msg, code := runSam(t, upstream, "view", "--no-PG", "-h", out)
				if code != 0 {
					t.Fatalf("%s: decode BAM: exit %d: %s", bin, code, msg)
				}
				return decoded, stderr
			}
			upOut, upErr := run(upstream)
			if upOut != tc.want || upErr != tc.wantErr {
				t.Fatalf("unexpected upstream output:\n%s\nstderr: %q\nwant:\n%s\nstderr: %q", upOut, upErr, tc.want, tc.wantErr)
			}
			got, gotErr := run(ours)
			if got != upOut || gotErr != upErr {
				t.Fatalf("got:\n%s\nstderr: %q\nwant:\n%s\nstderr: %q", got, gotErr, upOut, upErr)
			}
		})
	}
}
