package main

import (
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestAmpliconStatsUpstream(t *testing.T) {
	upstream, err := exec.LookPath("samtools")
	if err != nil {
		t.Skip("upstream samtools unavailable on PATH")
	}
	versionOut, _, status := runSam(t, upstream, "--version-only")
	if status != 0 || !strings.HasPrefix(versionOut, "1.25+") {
		t.Skipf("requires upstream samtools 1.25, found %q", strings.TrimSpace(versionOut))
	}

	dir := t.TempDir()
	write := func(name, content string) string {
		t.Helper()
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(content), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	const firstRef = "toyA\t10\t14\tA_left\t0\t+\ntoyA\t32\t36\tA_right\t0\t-\n"
	bed := write("intervals.bed", "toyB\t4\t7\tB_left\t0\t+\ntoyB\t26\t29\tB_right\t0\t-\n"+firstRef)
	singleBed := write("single.bed", firstRef)
	const header = `@HD	VN:1.6	SO:coordinate
@SQ	SN:toyA	LN:60
@SQ	SN:toyB	LN:54
`
	first := write("input0.sam", header+`@RG	ID:g	SM:sample_0
off	0	toyA	3	60	4M	*	0	0	AAAA	*	RG:Z:g
pairA	99	toyA	15	60	10M	=	23	18	AAAAAAAAAA	*	RG:Z:g
pairA	147	toyA	23	60	10M	=	15	-18	AAAAAAAAAA	*	RG:Z:g
pairB	99	toyB	8	60	12M	=	15	19	AAAAAAAAAAAA	*	RG:Z:g
pairB	147	toyB	15	60	12M	=	8	-19	AAAAAAAAAAAA	*	RG:Z:g
`)
	second := write("input1.sam", header+`@RG	ID:g	SM:sample_1
full	0	toyA	15	60	18M	*	0	0	AAAAAAAAAAAAAAAAAA	*	RG:Z:g
pairA	99	toyA	15	60	9M	=	24	18	AAAAAAAAA	*	RG:Z:g
pairA	147	toyA	24	60	9M	=	15	-18	AAAAAAAAA	*	RG:Z:g
secondary	256	toyA	25	60	4M	*	0	0	AAAA	*	RG:Z:g
pairB	99	toyB	8	60	12M	=	15	19	AAAAAAAAAAAA	*	RG:Z:g
pairB	147	toyB	15	60	12M	=	8	-19	AAAAAAAAAAAA	*	RG:Z:g
`)
	tests := []struct {
		name, bed, sampleCoord string
		args                   []string
		file                   bool
	}{
		{
			name: "sample names depths and template bins", bed: bed,
			sampleCoord: "FTCOORD\tsample_0\t1\t15,32,1,0\n",
			args: []string{
				"-s", "-m2", "-d1,2,4", "-b2", "-c1", "-D0.0",
			},
		},
		{
			name: "paired filters and file output", bed: bed,
			sampleCoord: "FTCOORD\tinput0\t2\t8,26,1,0\n",
			args: []string{
				"-m2", "-f", "PAIRED", "-F", "SECONDARY", "-F", "QCFAIL", "-c1", "--input-fmt", "SAM",
			},
			file: true,
		},
		{
			name: "inline format and input expression", bed: singleBed,
			sampleCoord: "FTCOORD\tinput0\t1\t15,32,1,0\n",
			args:        []string{"--input-fmt", "sam,decode_md=0", "--input-fmt-option", "filter=flag.paired", "--pos-margin", "2", "--tcoord-min-count", "1"},
		},
		{
			name: "single reference output", bed: singleBed,
			sampleCoord: "FTCOORD\tinput0\t1\t15,32,1,0\n",
			args:        []string{"-S", "-m2", "-c1", "-a1", "-l17"},
		},
	}
	ours := buildSamtoolsCLI(t)
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			run := func(binary string) []string {
				t.Helper()
				args := append([]string{"ampliconstats"}, tt.args...)
				var output string
				if tt.file {
					output = filepath.Join(t.TempDir(), "report.tsv")
					args = append(args, "-o", output)
				}
				args = append(args, tt.bed, first, second)
				stdout, stderr, code := runSam(t, binary, args...)
				if code != 0 || stderr != "" {
					t.Fatalf("%s: exit %d, stderr %q", binary, code, stderr)
				}
				report := stdout
				if output != "" {
					if stdout != "" {
						t.Fatalf("%s: unexpected stdout with -o: %q", binary, stdout)
					}
					data, err := os.ReadFile(output)
					if err != nil {
						t.Fatal(err)
					}
					report = string(data)
				}
				if !strings.Contains(report, tt.sampleCoord) || !strings.Contains(report, "CAMP\tCOMBINED\t0\t") {
					t.Fatalf("%s: missing per-sample template coordinates or combined counts", binary)
				}
				command := "SS\tCommand line: " + strings.Join(args, " ") + "\n"
				if !strings.Contains(report, command) {
					t.Errorf("%s: report did not record the invocation %q", binary, command)
				}
				lines := make([]string, 0, strings.Count(report, "\n"))
				for _, line := range strings.Split(report, "\n") {
					if !strings.HasPrefix(line, "SS\tSamtools version: ") && !strings.HasPrefix(line, "SS\tCommand line: ") {
						lines = append(lines, line)
					}
				}
				return lines
			}
			want, got := run(upstream), run(ours)
			// 1.25 advertises -I and --required-flag/--filter-flag but
			// only accepts their alternative spellings. Test the documented
			// forms against the corresponding supported upstream invocation.
			if tt.name == "paired filters and file output" {
				tt.args = []string{"-m2", "--required-flag", "PAIRED", "--filter-flag", "SECONDARY", "--filter-flag", "QCFAIL", "-c1", "-I", "SAM"}
				if strings.Join(run(ours), "\n") != strings.Join(want, "\n") {
					t.Fatal("documented aliases changed report")
				}
			}
			for i := range min(len(got), len(want)) {
				if got[i] != want[i] {
					t.Fatalf("report line %d differs\ngot  %q\nwant %q", i+1, got[i], want[i])
				}
			}
			if len(got) != len(want) {
				t.Errorf("report line count = %d, want %d", len(got), len(want))
			}
		})
	}
}
