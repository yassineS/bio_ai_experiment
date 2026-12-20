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

func TestResetUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	version, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || !strings.HasPrefix(version, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(version))
	}
	ours := buildSamtoolsCLI(t)
	dir := t.TempDir()
	src := filepath.Join(dir, "mapped.sam")
	const data = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
@RG	ID:g1	SM:sampleA	LB:a
@RG	ID:g2	SM:sampleB
@PG	ID:prep	PN:prep	VN:1.1
@PG	ID:align	PN:align	PP:prep
@PG	ID:sort	PN:sort	PP:align
@CO	comment
pair	1123	chr1	3	60	1S4M	=	24	26	AATCG	ABCDE	RG:Z:g1	AS:i:4	NM:i:0	RX:Z:TAG	MC:Z:5M	ZZ:i:7
secondary	256	chr1	5	40	5M	*	0	0	ACTGA	ABCDE
supp	2048	chr1	6	40	5M	*	0	0	ACTGA	ABCDE
single	528	chr1	13	50	5M	*	0	0	ATNGT	*	RG:Z:g2	MD:Z:5	BC:Z:TGA
pair	147	chr1	24	60	5M	=	3	-26	ATTGC	FGHIJ	RG:Z:g1	MD:Z:5	SA:Z:chr1,50,+,5M,30,0;	XX:B:i,1,2,3
lower	4	*	0	0	*	*	0	0	acgtu0123X.	*
reverse	16	chr1	50	60	16M	*	0	0	=acmgrsvuwyhkdbn	ABCDEFGHIJKLMNOP
free	4	*	0	0	*	*	0	0	GATC	IJKL	RG:Z:g2	ZZ:i:42
`
	if err := os.WriteFile(src, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	bam := filepath.Join(dir, "mapped.bam")
	if _, msg, code := runSam(t, upstream, "view", "--no-PG", "-b", "-o", bam, src); code != 0 {
		t.Fatalf("fixture: %s", msg)
	}
	for _, tc := range []struct {
		name   string
		args   []string
		binary bool
	}{
		{"reset_flags_and_orientation", nil, false},
		{"retain_duplicate", []string{"--dupflag"}, false},
		{"drop_rg", []string{"--no-RG"}, false},
		{"remove", []string{"-x", "RX,ZZ", "--remove-tag", "XX"}, false},
		{"keep", []string{"--keep-tag", "RG,NM,MD,XX"}, false},
		{"empty_keep", []string{"--keep-tag", ""}, false},
		{"empty_caret", []string{"-x", "^"}, false},
		{"trailing_comma", []string{"--remove-tag", "RX,ZZ,"}, false},
		{"filter_original_tags", []string{"--input-fmt-option", "filter=[NM] == 0 && mapq >= 50"}, false},
		{"keep_without_rg", []string{"--no-RG", "-x", "^RG,AS,RX"}, false},
		{"reject_middle", []string{"--reject-PG", "align"}, false},
		{"reject_first", []string{"--reject-PG", "prep"}, false},
		{"reject_absent", []string{"--reject-PG", "unknown"}, false},
		{"bam", []string{"-O", "BAM", "-@", "2", "--dupflag", "--reject-PG", "sort", "-x", "BC"}, true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			check := func(bin string) string {
				t.Helper()
				args := append([]string{"reset", "--no-PG"}, tc.args...)
				dst := filepath.Join(t.TempDir(), "reset.bam")
				if tc.binary {
					args = append(args, "-o", dst, bam)
				} else {
					args = append(args, src)
				}
				out, msg, code := runSam(t, bin, args...)
				if code != 0 {
					t.Fatalf("%s %v: exit %d: %s", bin, args, code, msg)
				}
				if tc.binary {
					// Re-read both binaries with the same upstream decoder. A SAM file
					// with a BAM extension would otherwise also pass a view roundtrip.
					f, err := os.Open(dst)
					if err != nil {
						t.Fatal(err)
					}
					defer f.Close()
					z, err := gzip.NewReader(f)
					if err != nil {
						t.Fatal(err)
					}
					defer z.Close()
					var magic [4]byte
					if _, err := io.ReadFull(z, magic[:]); err != nil || string(magic[:]) != "BAM\x01" {
						t.Fatalf("invalid BAM magic %q: %v", magic, err)
					}
					out, msg, code = runSam(t, upstream, "view", "--no-PG", "-h", dst)
					if code != 0 {
						t.Fatalf("reading %s output: %s", bin, msg)
					}
				}
				if !strings.Contains(out, "\npair\t") {
					t.Fatalf("%s: missing primary records: %q", bin, out)
				}
				return out
			}
			want := check(upstream)
			if got := check(ours); got != want {
				t.Fatalf("reset %v\ngot:\n%s\nwant:\n%s", tc.args, got, want)
			}
		})
	}

	for _, args := range [][]string{{"--no-RG", "--no-RG"}, {"--no-PG", "--no-PG"}, {"--reject-PG", "sort", "--reject-PG", "align"}, {"-x", "XY,,"}, {"-x", "XYZ"}, {"--input-fmt-option", "unknown"}, {"-O", "blah"}, {"--output-fmt-option", "nonsense"}, {"-O", "sam,level=invalid"}, {"--no-PG", "--input-fmt-option", "filter=foo"}, {"--no-PG", "--verbosity", "0", "--input-fmt-option", "filter=foo"}} {
		args = append(append([]string{"reset"}, args...), src)
		out, msg, status := runSam(t, ours, args...)
		want, wmsg, wstatus := runSam(t, upstream, args...)
		if status != 1 || status != wstatus || out != want || msg != wmsg {
			t.Errorf("%q: status %d/%d, stderr %q/%q", args, status, wstatus, msg, wmsg)
		}
	}

	for _, tc := range []struct {
		file string
		args []string
	}{
		{"inferred.sam.gz", nil}, {"explicit.sam", []string{"-O", "sam.gz", "-@", "2"}}, {"level.sam", []string{"-O", "sam,level=0"}}, {"option.sam", []string{"-O", "sam", "--output-fmt-option", "level=10"}},
	} {
		t.Run(tc.file, func(t *testing.T) {
			check := func(bin string) string {
				dst := filepath.Join(t.TempDir(), tc.file)
				args := append([]string{"reset", "--no-PG", "-o", dst}, tc.args...)
				if _, msg, status := runSam(t, bin, append(args, src)...); status != 0 {
					t.Fatal(msg)
				}
				f, err := os.Open(dst)
				if err != nil {
					t.Fatal(err)
				}
				defer f.Close()
				z, err := gzip.NewReader(f)
				if err != nil {
					t.Fatal(err)
				}
				defer z.Close()
				if !strings.HasPrefix(string(z.Extra), "BC") {
					t.Fatal("expected BGZF")
				}
				data, err := io.ReadAll(z)
				if err != nil {
					t.Fatal(err)
				}
				if !strings.HasPrefix(string(data), "@HD") {
					t.Fatal("expected SAM text")
				}
				return string(data)
			}
			if check(ours) != check(upstream) {
				t.Error("decompressed reset output differs")
			}
		})
	}
}

func TestResetDisconnectedPrograms(t *testing.T) {
	bin := buildSamtoolsCLI(t)
	src := filepath.Join(t.TempDir(), "input.sam")
	if err := os.WriteFile(src, []byte("@SQ\tSN:ref\tLN:15\n@PG\tID:a\n@PG\tID:b\n"), 0600); err != nil {
		t.Fatal(err)
	}
	out, msg, status := runSam(t, bin, "reset", src)
	if status != 0 || strings.Count(out, "@PG\t") != 3 || !strings.Contains(out, "PN:samtools\tPP:b\t") {
		t.Fatalf("unexpected program links: %q %q", out, msg)
	}
}
