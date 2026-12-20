package samtools

import (
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func quickcheckTextFixtures() []struct {
	name   string
	prefix string
	kind   string
} {
	const fields = "\t4\t*\t0\t0\t*\t*\t0\t0"
	const record = "r" + fields + "\t*\t*"
	return []struct {
		name   string
		prefix string
		kind   string
	}{
		{"empty", "", ""},
		{"hd", "@HD\tVN:1.6\n", "sam"},
		{"sq", "@SQ\tSN:x\tLN:1\n", "sam"},
		{"rg", "@RG\tID:one\n", "sam"},
		{"pg", "@PG\tID:one\n", "sam"},
		{"co", "@CO\t", "sam"},
		{"header tag without tab", "@CO\n", "fastq"},
		{"sam after a blank line", "\n@SQ\tSN:x\tLN:1\n", ""},
		{"headerless newline", record + "\n", "sam"},
		{"headerless eof", record, "sam"},
		{"headerless with optional tag", record + "\tNM:i:0\r\n", "sam"},
		{"headerless with invalid optional tag", record + "\tbroken\n", ""},
		{"headerless partial sequence", "r" + fields + "\t" + strings.Repeat("A", 2000), "sam"},
		{"headerless short complete row", "r" + fields + "\tA\n", ""},
		{"headerless cigar", "r\t+0\tx\t1\t60\t1M2D4=\t*\t0\t-1\tAAAAA\tIIIII\n", "sam"},
		{"headerless non-numeric flag", "r\t0x4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n", ""},
		{"headerless invalid cigar", "r\t0\tx\t1\t60\t1M+2\t*\t0\t0\tA\tI\n", ""},
		{"fasta nucleotide alphabet", ">id\n0123AcMGRSVTUWYHKDBN\n", "fasta"},
		{"fasta equals base", ">id\nAC=GT\n", ""},
		{"fasta no sequence", ">id\n", "fasta"},
		{"fasta sequence after sniff window", ">" + strings.Repeat("i", 1022) + "\nX\n", "fasta"},
		{"fasta control in identifier", ">bad\x00name\nACGT\n", ""},
		{"fastq", "@read\nACTG\n+\nIIII\n", "fastq"},
		{"fastq partial record", "@read\nACTG", "fastq"},
		{"fastq with utf8 identifier", "@réad\nACTG\n+\nIIII\n", "fastq"},
		{"fastq invalid sequence", "@read\nACTX\n+\nIIII\n", ""},
		{"bed", "chr1\t1\t2\n", ""},
		{"vcf", "##fileformat=VCFv4.2\n", ""},
		{"vcf signature before tab test", "##fileformat=VCF" + fields + "\t*\t*\n", ""},
		{"htsget signature before tab test", ` {"htsget":` + fields + "\t*\t*\n", ""},
		{"crypt4gh signature before tab test", "crypt4gh" + fields + "\t*\t*\n", ""},
		{"text", "ordinary text\n", ""},
	}
}

func TestQuickcheckTextKind(t *testing.T) {
	for _, tc := range quickcheckTextFixtures() {
		t.Run(tc.name, func(t *testing.T) {
			if got := quickcheckTextKind([]byte(tc.prefix)); got != tc.kind {
				t.Errorf("kind = %q, want %q", got, tc.kind)
			}
		})
	}
}

func TestQuickcheckTextKindUpstream(t *testing.T) {
	if testing.Short() {
		t.Skip("skipping live htsfile parity in short mode")
	}
	path := filepath.Join(mustRepoRoot(), "reference_code", "htslib", "htsfile")
	if !fileExists(path) {
		t.Skip("upstream htsfile binary is unavailable")
	}
	for _, tc := range quickcheckTextFixtures() {
		t.Run(tc.name, func(t *testing.T) {
			cmd := exec.Command(path, "-")
			cmd.Stdin = strings.NewReader(tc.prefix)
			data, err := cmd.Output()
			if err != nil {
				t.Fatal(err)
			}
			_, desc, ok := strings.Cut(string(data), "\t")
			if !ok {
				t.Fatalf("unexpected htsfile output %q", data)
			}
			name, _, _ := strings.Cut(desc, " ")
			var want string
			switch name {
			case "SAM", "FASTA", "FASTQ":
				want = strings.ToLower(name)
			}
			if got := quickcheckTextKind([]byte(tc.prefix)); got != want {
				t.Errorf("kind = %q, upstream: %s", got, desc)
			}
		})
	}
}
