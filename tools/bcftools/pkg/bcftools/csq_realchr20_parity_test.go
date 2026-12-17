package bcftools

import (
	"bufio"
	"bytes"
	"os"
	"os/exec"
	"path/filepath"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
)

// TestCSQ_RealChr20_UpstreamParity is a real-data parity test: it runs the Go
// csq engine and the live upstream `bcftools csq` on the GIAB HG002 chr20 VCF
// against the GENCODE chr20 GFF, and asserts the INFO/BCSQ annotation matches
// upstream record-for-record.
//
// Upstream `bcftools csq` exits 255 on a bare GENCODE GFF3 (it needs the
// `biotype=` attribute), so the GFF is first normalised through
// reference_code/bcftools/misc/gff2gff — the same normaliser the realbench
// harness reproduces in Go. The SAME normalised GFF feeds both sides.
//
// Disable the command/version header and compare the entire VCF, including
// consequence order and the corresponding per-sample FORMAT bitmasks.
func TestCSQ_RealChr20_UpstreamParity(t *testing.T) {
	if testing.Short() {
		t.Skip("skipping real-data upstream parity test in -short mode")
	}
	root := mustRepoRoot()
	fixDir := filepath.Join(root, "pipeline", ".fixtures", "realchr20")
	vcfPath := filepath.Join(fixDir, "chr20.vcf.gz")
	refPath := filepath.Join(fixDir, "chr20.ref.fa")
	gffPath := filepath.Join(fixDir, "chr20.gff.gz")
	for _, p := range []string{vcfPath, refPath, gffPath} {
		if !fileExists(p) {
			t.Skipf("real chr20 fixture missing (%s); skipping", p)
		}
	}

	perl, err := exec.LookPath("perl")
	if err != nil {
		t.Skipf("perl unavailable: %v", err)
	}
	gff2gff := filepath.Join(root, "reference_code", "bcftools", "misc", "gff2gff")
	if !fileExists(gff2gff) {
		t.Skipf("gff2gff normaliser missing (%s); skipping", gff2gff)
	}

	// Normalise the GFF: gzip-decode -> perl gff2gff -> plain GFF3 in a temp
	// dir. bcftools csq accepts a plain (uncompressed) GFF, so no bgzip/tabix
	// is needed.
	normGFF := filepath.Join(t.TempDir(), "chr20.norm.gff")
	if err := normaliseGFFViaGff2gff(perl, gff2gff, gffPath, normGFF); err != nil {
		t.Fatalf("gff2gff normalisation failed: %v", err)
	}

	bin := upstreamBcftools(t)

	// Upstream: bcftools csq -p a -f ref -g norm.gff -Ov vcf.
	upCmd := exec.Command(bin, "csq", "--no-version", "-p", "a", "-f", refPath, "-g", normGFF, "-O", "v", vcfPath)
	var upOut, upErr bytes.Buffer
	upCmd.Stdout = &upOut
	upCmd.Stderr = &upErr
	if err := upCmd.Run(); err != nil {
		t.Fatalf("upstream bcftools csq on real chr20: %v\n%s", err, upErr.String())
	}
	if !bytes.Contains(upOut.Bytes(), []byte("&NMD_transcript|")) {
		t.Fatal("upstream fixture did not exercise NMD annotation")
	}
	// Ours: run the Go engine in-process with the same normalised GFF.
	var ourOut bytes.Buffer
	if _, err := CSQFile(vcfPath, &ourOut, CSQOptions{
		FastaRef:  refPath,
		GFFAnnot:  normGFF,
		Phase:     'a',
		NoVersion: true,
	}); err != nil {
		t.Fatalf("CSQFile on real chr20: %v", err)
	}
	got, want := ourOut.Bytes(), upOut.Bytes()
	if !bytes.Equal(got, want) {
		i := 0
		for i < len(got) && i < len(want) && got[i] == want[i] {
			i++
		}
		t.Fatalf("chr20 VCF differs at line %d, byte %d: got %q, want %q", 1+bytes.Count(got[:i], []byte("\n")), i, got[i:min(i+100, len(got))], want[i:min(i+100, len(want))])
	}
}

// TestClassifyBiotype locks in the biotype -> (canonical string, coding)
// mapping against upstream gff.c gff_parse_biotype + gf_type2gff_string +
// GF_is_coding. It runs always (no upstream binary needed) and covers the
// prefix rules that the byte-parity fix hinges on: the 14-char protein_coding
// prefix, the pseudogene/coding IG_*/TR_* ordering, mRNA/MRNA case-folding,
// NMD, and the non-coding fall-through.
func TestClassifyBiotype(t *testing.T) {
	cases := []struct {
		in         string
		canonWant  string
		codingWant bool
	}{
		// The bug-triggering case: no CDS, but coding by biotype prefix.
		{"protein_coding_CDS_not_defined", "protein_coding", true},
		{"protein_coding", "protein_coding", true},
		{"polymorphic_pseudogene", "polymorphic_pseudogene", true},
		{"mRNA", "protein_coding", true},
		{"MRNA", "protein_coding", true},
		{"nonsense_mediated_decay", "NMD", true},
		{"NMD", "NMD", true},
		{"non_stop_decay", "non_stop_decay", true},
		{"IG_C_gene", "IG_C", true},
		{"IG_V_gene", "IG_V", true},
		{"IG_LV_gene", "IG_LV", true},
		{"TR_C_gene", "TR_C", true},
		{"TR_V_gene", "TR_V", true},
		// Pseudogene branches tested before the coding IG_*/TR_* ones: non-coding.
		{"IG_C_pseudogene", "IG_C_pseudogene", false},
		{"IG_pseudogene", "IG_pseudogene", false},
		{"TR_V_pseudogene", "TR_V_pseudogene", false},
		{"pseudogene", "pseudogene", false},
		{"processed_pseudogene", "processed_pseudogene", false},
		// Non-coding RNAs.
		{"lncRNA", "lncRNA", false},
		{"lincRNA", "lincRNA", false},
		{"miRNA", "miRNA", false},
		{"snRNA", "snRNA", false},
		{"retained_intron", "retained_intron", false},
		{"Mt_tRNA", "MT_tRNA", false},
		{"Mt_rRNA", "MT_rRNA", false},
		// Unrecognised biotypes are ignored.
		{"TEC", "", false},
		{"", "", false},
	}
	for _, tc := range cases {
		gotCanon, gotCoding := classifyBiotype(tc.in)
		if gotCanon != tc.canonWant || gotCoding != tc.codingWant {
			t.Errorf("classifyBiotype(%q) = (%q, %v), want (%q, %v)",
				tc.in, gotCanon, gotCoding, tc.canonWant, tc.codingWant)
		}
	}
}

// normaliseGFFViaGff2gff runs `perl gff2gff` on the gzip-decoded src and writes
// the resulting plain GFF3 to dst.
func normaliseGFFViaGff2gff(perl, gff2gff, src, dst string) error {
	r, err := iohelper.OpenReader(src)
	if err != nil {
		return err
	}
	defer r.Close()

	out, err := os.Create(dst)
	if err != nil {
		return err
	}
	defer out.Close()
	bw := bufio.NewWriter(out)

	cmd := exec.Command(perl, gff2gff)
	cmd.Stdin = r
	cmd.Stdout = bw
	var errBuf bytes.Buffer
	cmd.Stderr = &errBuf
	if err := cmd.Run(); err != nil {
		return errf("gff2gff: %v: %s", err, errBuf.String())
	}
	return bw.Flush()
}
