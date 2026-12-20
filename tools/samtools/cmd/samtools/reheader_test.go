package main

import (
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestReheaderUpstream(t *testing.T) {
	up, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("samtools unavailable")
	}
	bin := buildSamtoolsCLI(t)
	t.Setenv("REF_PATH", "/dev/null")
	dir := t.TempDir()
	input := filepath.Join(dir, "original.sam")
	bam := filepath.Join(dir, "original.bam")
	cram := filepath.Join(dir, "original.cram")
	text := "@HD\tVN:1.6\n@SQ\tSN:a\tLN:100\n@PG\tID:samtools\n@PG\tID:b\tPP:samtools\n@PG\tID:c\tPP:samtools\n@CO\tkeep\nread\t0\ta\t1\t60\t2M\t*\t0\t0\tAC\tII\tZZ:Z:ok\n"
	if err := os.WriteFile(input, []byte(text), 0600); err != nil {
		t.Fatal(err)
	}
	for _, flags := range [][]string{{"-b", "-o", bam}, {"-C", "--output-fmt-option", "no_ref", "-o", cram}} {
		args := append([]string{"view", "--no-PG"}, flags...)
		if _, msg, status := runSam(t, up, append(args, input)...); status != 0 {
			t.Fatal(msg)
		}
	}
	for _, args := range [][]string{
		{"-P", input, bam}, {"--no-PG", cram, bam}, {"-P", bam, cram},
		{"-Pc", "sed s/SN:a/SN:renamed/", bam}, {"--command=cat", bam}, {"-c", "cat", cram},
		{"-c", "false", "--command", "cat", "-P", bam},
	} {
		t.Run(strings.Join(args, " "), func(t *testing.T) {
			decode := func(exe string) string {
				data, msg, status := runSam(t, exe, append([]string{"reheader"}, args...)...)
				if status != 0 {
					t.Fatalf("%s: %s", exe, msg)
				}
				cmd := exec.Command(up, "view", "--no-PG", "-h", "-")
				cmd.Stdin = strings.NewReader(data)
				out, err := cmd.Output()
				if err != nil {
					t.Fatal(err)
				}
				// Only the new program's binary name and build version differ.
				lines := strings.Split(string(out), "\n")
				for i, line := range lines {
					if strings.HasPrefix(line, "@PG\tID:samtools.") {
						prefix, _, ok := strings.Cut(line, "\tVN:")
						if !ok || !strings.Contains(line, "\tCL:"+exe+" reheader ") {
							t.Fatalf("missing provenance: %s", line)
						}
						lines[i] = prefix
					}
				}
				return strings.Join(lines, "\n")
			}
			if want, got := decode(up), decode(bin); got != want {
				t.Fatalf("upstream %q, got %q", want, got)
			}
		})
	}
	before, err := os.ReadFile(bam)
	if err != nil {
		t.Fatal(err)
	}
	for _, args := range [][]string{{"-i", "-c", "cat", bam}, {"-c", "cat; exit 3", bam}, {"-c", "true", bam}, {"-c", "cat", input, bam}, {"-P", input, input}, {"-c", "printf garbage", bam}, {"-c"}, {"--invalid"}} {
		for _, exe := range []string{up, bin} {
			out, msg, status := runSam(t, exe, append([]string{"reheader"}, args...)...)
			if status != 1 || out != "" || msg == "" {
				t.Errorf("%s %q: status %d, stdout %d bytes, stderr %q", exe, args, status, len(out), msg)
			}
		}
	}
	if after, err := os.ReadFile(bam); err != nil || !bytes.Equal(after, before) {
		t.Fatal("failed in-place request modified BAM", err)
	}
}
