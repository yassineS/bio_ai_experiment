package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"slices"
	"strings"
	"testing"
)

func TestCollateUpstream(t *testing.T) {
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
	src := filepath.Join(dir, "in.sam")
	// Aa and BB collide under X31. Reverse arrival of mates exercises the
	// read-part tie breaker. Fast mode filters secondary, supplementary,
	// neither-end and both-end records but must retain the orphan.
	const data = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
@RG	ID:g	SM:s
BB	147	chr1	1	60	4M	=	8	11	AAAA	IIII	RG:Z:g
Aa	99	chr1	2	60	4M	=	9	11	CCCC	IIII	RG:Z:g
single	0	chr1	3	60	4M	*	0	0	GGGG	IIII
Aa	355	chr1	4	60	4M	=	9	9	ATGC	IIII
mixed	193	chr1	5	60	4M	*	0	0	TATA	IIII
orphan	73	chr1	6	60	4M	*	0	0	AGCT	IIII
BB	2195	chr1	7	60	4M	=	8	5	TGCA	IIII
BB	99	chr1	8	60	4M	=	1	-11	CCCC	IIII
Aa	147	chr1	9	60	4M	=	2	-11	AGTC	IIII
adjacent	147	chr1	10	60	4M	=	11	5	TCGA	IIII
adjacent	99	chr1	11	60	4M	=	10	-5	GCTA	IIII
`
	if err := os.WriteFile(src, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	bam := filepath.Join(dir, "in.bam")
	if _, msg, code := runSam(t, upstream, "view", "--no-PG", "-b", "-o", bam, src); code != 0 {
		t.Fatalf("fixture: %s", msg)
	}
	for _, tc := range []struct {
		name    string
		options []string
		output  string
		fast    bool
	}{
		{"prefix_default", nil, "prefix.bam", false},
		{"prefix_sam", []string{"--output-fmt", "sam", "-n", "1"}, "prefix.sam", false},
		{"file_sam", []string{"-n", "3", "-@", "2"}, "out.sam", false},
		{"stdout_bam", []string{"-O", "-u", "-n", "3"}, "", false},
		{"stdout_sam", []string{"-O", "--output-fmt", "sam", "-n", "4"}, "", false},
		{"fast", []string{"-f", "-l", "3", "-n", "3"}, "out.bam", true},
		{"fast_tiny", []string{"-f", "-r", "2", "-n", "1", "-O", "--output-fmt", "sam"}, "", true},
		{"fast_one", []string{"-f", "-r", "1", "-n", "3"}, "prefix.bam", true},
		{"fast_zero", []string{"-f", "-r", "0", "-n", "3"}, "prefix.bam", true},
		{"level_fallback", []string{"-O", "-l", "10", "-n", "3"}, "", false},
		{"primary_filter", []string{"-O", "-n", "3", "--input-fmt-option", "filter=!flag.secondary && !flag.supplementary && (flag.read1 || flag.read2) && !(flag.read1 && flag.read2)", "--output-fmt", "sam"}, "", true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			check := func(bin string) string {
				t.Helper()
				temp := t.TempDir()
				args := append([]string{"collate", "--no-PG"}, tc.options...)
				path := filepath.Join(temp, tc.output)
				if strings.HasPrefix(tc.output, "prefix") {
					args = append(args, bam, filepath.Join(temp, "prefix"))
				} else {
					if tc.output != "" {
						args = append(args, "-o", path)
					}
					args = append(args, "-T", filepath.Join(temp, "tmp"), bam)
				}
				out, msg, code := runSam(t, bin, args...)
				if code != 0 {
					t.Fatalf("%s %v: exit %d: %s", bin, args, code, msg)
				}
				files, err := os.ReadDir(temp)
				if err != nil {
					t.Fatal(err)
				}
				if tc.output == "" {
					if len(files) != 0 {
						t.Fatalf("unremoved temporary files: %v", files)
					}
					path = filepath.Join(temp, "stdout")
					if err := os.WriteFile(path, []byte(out), 0600); err != nil {
						t.Fatal(err)
					}
				} else if out != "" || len(files) != 1 || files[0].Name() != tc.output {
					t.Fatalf("%s unexpected stdout (%d bytes) or files %v", bin, len(out), files)
				}
				content, err := os.ReadFile(path)
				if err != nil {
					t.Fatal(err)
				}
				if strings.HasSuffix(tc.output, ".sam") || slices.Contains(tc.options, "sam") {
					if len(content) == 0 || content[0] != '@' {
						t.Fatal("expected SAM output")
					}
					return string(content)
				}
				if len(content) < 2 || content[0] != 0x1f || content[1] != 0x8b {
					t.Fatalf("%s: expected compressed BAM", bin)
				}
				decoded, msg, code := runSam(t, upstream, "view", "--no-PG", "-h", path)
				if code != 0 {
					t.Fatalf("decoding %s: %s", bin, msg)
				}
				return decoded
			}
			want := check(upstream)
			n := 0
			for _, line := range strings.Split(want, "\n") {
				if line != "" && line[0] != '@' {
					n++
				}
			}
			if tc.fast && n != 7 || !tc.fast && n != 11 {
				t.Fatalf("unexpected upstream record count %d:\n%s", n, want)
			}
			if got := check(ours); got != want {
				t.Fatalf("got:\n%s\nwant:\n%s", got, want)
			}
		})
	}
	for _, args := range [][]string{{bam}, {"--help"}, {"-h"}, {"-?"}, {"-n", "0", "-O", bam}, {"-o", filepath.Join(dir, "conflict.bam"), "-O", bam}} {
		args = append([]string{"collate"}, args...)
		_, _, want := runSam(t, upstream, args...)
		if _, msg, got := runSam(t, ours, args...); want == 0 || got != want {
			t.Errorf("%v: exit %d, want %d, stderr %s", args, got, want, msg)
		}
	}
}
