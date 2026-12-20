package samtools

import (
	"bytes"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func TestReportChecksums(t *testing.T) {
	g := newChecksumGroup()
	g[0] = checksumRow{Count: 2<<32 + 3, Values: [7]uint32{2, 3, 5, 7, 1, 1, 1}}
	groups := map[string]*checksumGroup{checksumAll: g, "": newChecksumGroup(), "G": g}
	o := ChecksumOptions{Mask: 1, Tags: "XX", Tabs: true}
	var out bytes.Buffer
	if err := reportChecksums(&out, "test", o, groups); err != nil {
		t.Fatal(err)
	}
	// The combined value includes both count words and sequence twice:
	// 2 * 3 * 2 * 3 * 2 * 7 = 504.
	want := "# Checksum 2.0 for file:\ttest\n# Aux tags:\tXX\n# BAM flags:\tPAIRED\n\n" +
		"# Group\tQC\tcount\tflag+seq\t+name\t+qual\t+aux\tcombined\n" +
		"all\tall\t8589934595\t2\t3\t5\t7\t1f8\nG\tall\t8589934595\t2\t3\t5\t7\t1f8\n"
	if out.String() != want {
		t.Fatalf("got %q, want %q", out.String(), want)
	}
}

func TestMergeChecksumReports(t *testing.T) {
	dir := t.TempDir()
	a, b := filepath.Join(dir, "a"), filepath.Join(dir, "b")
	// A different column order must still associate each value with
	// its own checksum. The 'all' input rows must not be counted twice.
	for path, text := range map[string]string{
		a: "# Aux tags: XX\n# BAM flags: READ1\n# Group QC count flag+seq +name +qual +aux combined\n" +
			"all all 3 2 3 5 7 0\nZ all 3 2 3 5 7 0\n",
		b: "# Aux tags: XX\n# Group QC count +mate +qual +aux +name flag+seq combined\n" +
			"Z all 1 b 3 2 5 7 0\nA all 2 1 1 1 1 1 0\n",
	} {
		if err := os.WriteFile(path, []byte(text), 0600); err != nil {
			t.Fatal(err)
		}
	}
	var out bytes.Buffer
	if err := mergeChecksums(&out, []string{a, b}, ChecksumOptions{Tabs: true}); err != nil {
		t.Fatal(err)
	}
	got := strings.Split(out.String(), "\n")
	if len(got) != 9 || got[1] != "# Aux tags:\tXX" || got[2] != "# BAM flags:\tREAD1" ||
		!strings.HasPrefix(got[5], "all\tall\t6\te\tf\tf\te\tb\t") ||
		!strings.HasPrefix(got[6], "A\tall\t2\t") || !strings.HasPrefix(got[7], "Z\tall\t4\te\tf\tf\te\tb\t") {
		t.Fatalf("unexpected merged report\n%s", out.String())
	}
}

func TestMergeChecksumErrors(t *testing.T) {
	const header = "# Group QC count flag+seq +name +qual +aux combined\n"
	for name, input := range map[string]string{
		"missing header":  "",
		"version":         "# Checksum 1.0 for file: test\n" + header,
		"tags":            "# Aux tags: XX\n# Aux tags: YY\n" + header,
		"repeated header": header + header,
		"unknown field":   strings.Replace(header, "+qual", "+unknown", 1),
		"short row":       header + "- all 3 2 3 5 7\n",
		"QC":              header + "- bad 3 2 3 5 7 0\n",
		"count":           header + "- all -1 2 3 5 7 0\n",
		"checksum":        header + "- all 3 2 3 5 xx 0\n",
	} {
		t.Run(name, func(t *testing.T) {
			path := filepath.Join(t.TempDir(), "bad")
			if err := os.WriteFile(path, []byte(input), 0600); err != nil {
				t.Fatal(err)
			}
			if err := mergeChecksums(io.Discard, []string{path}, ChecksumOptions{}); err == nil {
				t.Fatal("bad report accepted")
			}
		})
	}
}

func TestMergeChecksumsUpstream(t *testing.T) {
	bin := upstreamSamtools(t)
	dir := t.TempDir()
	input := filepath.Join(dir, "reads.sam")
	text := "@HD\tVN:1.6\n@RG\tID:Z\n@RG\tID:A\n@RG\tID:*\n" +
		"r1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tFF\tRG:Z:Z\n" +
		"r2\t516\t*\t0\t0\t*\t*\t0\t0\tCT\tII\tRG:Z:A\n" +
		"r3\t4\t*\t0\t0\t*\t*\t0\t0\tGA\t**\n" +
		"r4\t4\t*\t0\t0\t*\t*\t0\t0\tGG\t##\tRG:Z:*\n"
	if err := os.WriteFile(input, []byte(text), 0600); err != nil {
		t.Fatal(err)
	}
	run := func(args ...string) []byte {
		t.Helper()
		data, err := exec.Command(bin, append([]string{"checksum"}, args...)...).CombinedOutput()
		if err != nil {
			t.Fatalf("samtools checksum %v: %v\n%s", args, err, data)
		}
		return data
	}
	for _, tc := range []struct {
		name    string
		sources []string
		flags   string
		opts    ChecksumOptions
	}{
		{"mixed", []string{"-q", "-B"}, "-mqv", ChecksumOptions{QC: true, Verbose: true}},
		{"compat", []string{"-B", "-T"}, "-mB", ChecksumOptions{Compat: true}},
		{"all fields", []string{"-PCq", "-MTq"}, "-mTq", ChecksumOptions{Tabs: true, QC: true}},
		{"version 1", []string{"-Va", "-Va"}, "-mV", ChecksumOptions{Version1: true}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var paths []string
			for _, flags := range tc.sources {
				path := filepath.Join(dir, flags)
				if err := os.WriteFile(path, run(flags, input), 0600); err != nil {
					t.Fatal(err)
				}
				paths = append(paths, path)
			}
			want := run(append([]string{tc.flags}, paths...)...)
			var out bytes.Buffer
			if err := mergeChecksums(&out, paths, tc.opts); err != nil {
				t.Fatal(err)
			}
			if !bytes.Equal(out.Bytes(), want) {
				t.Fatalf("got\n%s\nwant\n%s", out.String(), want)
			}
		})
	}
}
