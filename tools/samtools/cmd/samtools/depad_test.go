package main

import (
	"compress/gzip"
	"io"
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

func TestDepadCLIUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable")
	}
	if v, _, _ := runSam(t, upstream, "--version-only"); !strings.HasPrefix(v, "1.25+") {
		t.Skip("requires samtools 1.25")
	}
	ours := buildSamtoolsCLI(t)
	path := filepath.Join(t.TempDir(), "padded.sam")
	const data = "@SQ\tSN:x\tLN:1\nx\t0\tx\t1\t10\t1M\t*\t0\t0\tA\t*\n"
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	for _, args := range [][]string{
		{}, {"-?"}, {"--input-fmt", "sam"}, {"--threads", "2"}, {"-o"}, {"-h"}, {"--invalid"}, {"--no-PG=1"}, {"--verbosity", "oops"},
		{"--output-fmt", "unknown"}, {"--input-fmt-option", "bad=1"}, {"--output-fmt-option", "bad=1"},
		{"--verbosity", "0", "--output-fmt", "sam,bad=1"},
		{"--no-PG", "-SCsu", path}, {"--no-PG", "-s1", path}, {"--no-PG", "--output-fmt", "BAM", "-s", path},
		{"--no-PG", "--output-fmt-option", "level=1", "-s", path},
		{"--no-PG", "--input-fmt-option", "reference=unused", "-s", path},
		{"--no-PG", "--input-fmt-option", "filter=mapq>20", "-s", path},
		{"--no-PG", "--output-fmt=sam", path, "extra"},
	} {
		t.Run(strings.Join(args, " "), func(t *testing.T) {
			argv := append([]string{"depad"}, args...)
			wantOut, wantErr, wantCode := runSam(t, upstream, argv...)
			gotOut, gotErr, gotCode := runSam(t, ours, argv...)
			if gotCode != wantCode || gotOut != wantOut || gotErr != wantErr {
				t.Fatalf("got %d %q %q, want %d %q %q", gotCode, gotOut, gotErr, wantCode, wantOut, wantErr)
			}
		})
	}
}

func TestDepadOutputSelection(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	path := filepath.Join(dir, "padded.sam")
	const data = "@SQ\tSN:x\tLN:1\nx\t0\tx\t1\t10\t1M\t*\t0\t0\tA\t*\n"
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	for _, tc := range []struct {
		name, ext, magic string
		flags            []string
	}{
		{"inferred", ".sam.gz", data, nil},
		{"explicit", ".bam", data, []string{"--output-fmt", "sam.gz"}},
		{"inline", ".sam", data, []string{"--output-fmt", "sam,level=1"}},
		{"separate", ".sam", data, []string{"-s", "--output-fmt-option", "level=1"}},
		{"binary", ".sam", "BAM\x01", []string{"-s", "--output-fmt", "bam"}},
		{"raw", ".sam", "BAM\x01", []string{"-u"}},
		{"cram", ".sam", "CRAM", []string{"-sC"}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			dest := filepath.Join(dir, tc.name+tc.ext)
			args := append([]string{"depad", "--no-PG", "-o", dest}, tc.flags...)
			stdout, stderr, code := runSam(t, bin, append(args, path)...)
			if code != 0 || stdout != "" {
				t.Fatalf("exit %d, stdout %q, stderr %q", code, stdout, stderr)
			}
			file, err := os.Open(dest)
			if err != nil {
				t.Fatal(err)
			}
			defer file.Close()
			var r io.Reader = file
			if tc.magic != "CRAM" {
				z, err := gzip.NewReader(file)
				if err != nil {
					t.Fatal(err)
				}
				defer z.Close()
				r = z
			}
			got, err := io.ReadAll(r)
			if err != nil || !strings.HasPrefix(string(got), tc.magic) {
				t.Fatalf("output %q, err %v", got, err)
			}
		})
	}
}

func TestDepadFastx(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	dir := t.TempDir()
	path := filepath.Join(dir, "padded.sam")
	const data = "@SQ\tSN:x\tLN:1\nx\t0\tx\t1\t10\t1M\t*\t0\t0\tA\t*\nq\t93\t*\t0\t0\t*\t*\t0\t0\tACG\t!34\tBC:Z:AT\tXY:Z:GC\n"
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	const fa = ">x\nA\n>q\nCGT\n"
	const fq = "@x\nA\n+\nB\n@q\nCGT\n+\n43!\n"
	for _, tc := range []struct {
		ext, want string
		flags     []string
	}{
		{".fa", fa, nil}, {".fasta.gz", fa, nil}, {".fq.gz", fq, []string{"--output-fmt-option", "level=1"}}, {".fastq", fq, nil},
		{"", fq, []string{"--output-fmt", "fq.gz"}},
		{"", fa, []string{"--output-fmt", "fa"}},
		{"", ">x\nA\n>q\tBC:Z:AT\tXY:Z:GC\nCGT\n", []string{"--output-fmt", "fasta,fastq_aux"}},
		{"", "@x 0:N:0:0\nA\n+\nB\n@q/1 1:N:0:GC\tBC:Z:AT\nCGT\n+\n43!\n", []string{"--output-fmt", "fastq,fastq_rnum,fastq_casava,fastq_barcode=XY", "--output-fmt-option", "fastq_aux=BC"}},
	} {
		t.Run(tc.ext+strings.Join(tc.flags, " "), func(t *testing.T) {
			args := append([]string{"depad", "--no-PG"}, tc.flags...)
			dest := filepath.Join(dir, "reads"+tc.ext)
			if tc.ext != "" {
				args = append(args, "-o", dest)
			}
			args = append(args, path)
			check := func(bin string) {
				t.Helper()
				got, stderr, code := runSam(t, bin, args...)
				if code != 0 {
					t.Fatalf("%s exit %d: %s", bin, code, stderr)
				}
				if tc.ext != "" {
					if got != "" {
						t.Fatalf("unexpected stdout %q", got)
					}
					data, err := os.ReadFile(dest)
					if err != nil {
						t.Fatal(err)
					}
					got = string(data)
					if strings.HasSuffix(tc.ext, ".gz") {
						z, err := gzip.NewReader(strings.NewReader(got))
						if err != nil {
							t.Fatal(err)
						}
						defer z.Close()
						data, err = io.ReadAll(z)
						if err != nil {
							t.Fatal(err)
						}
						got = string(data)
					}
				}
				if got != tc.want {
					t.Fatalf("%s got %q, want %q", bin, got, tc.want)
				}
			}
			if upstream, err := exec.LookPath("samtools"); err == nil {
				if v, _, _ := runSam(t, upstream, "--version-only"); strings.HasPrefix(v, "1.25+") {
					check(upstream)
				}
			}
			check(bin)
		})
	}
}
