package realbench

import (
	"bytes"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func copyPaddedFixture(t *testing.T, w sam.Writer, r sam.Reader) {
	t.Helper()
	if err := w.WriteHeader(r.Header()); err != nil {
		t.Fatal(err)
	}
	for {
		rec, err := r.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			t.Fatal(err)
		}
		if err := w.Write(rec); err != nil {
			t.Fatal(err)
		}
	}
	if err := w.Close(); err != nil {
		t.Fatal(err)
	}
}

func paddedInputs(t *testing.T, records string) Inputs {
	t.Helper()
	dir := t.TempDir()
	in := Inputs{Ref: filepath.Join(dir, "slice.fa"), BAM: filepath.Join(dir, "input.bam")}
	if err := os.WriteFile(in.Ref, []byte(">chr20\nNNAACCGGTT\n"), 0600); err != nil {
		t.Fatal(err)
	}
	// Only the sampled contig is available in the FASTA.
	r, err := sam.NewSAMReader(strings.NewReader("@SQ\tSN:chr1\tLN:20\n@SQ\tSN:chr20\tLN:10\n" + records))
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	w := sam.NewBAMWriter(&buf)
	copyPaddedFixture(t, w, r)
	if err := os.WriteFile(in.BAM, buf.Bytes(), 0600); err != nil {
		t.Fatal(err)
	}
	return in
}

func TestDerivePadded(t *testing.T) {
	in := paddedInputs(t, `pair	83	chr20	3	41	1S2M2I2M	=	5	6	CAATTCC	ABCDEFG	NM:i:2	MC:Z:4M
short	0	chr20	3	42	2M1I2M	*	0	0	AATCC	*
del	0	chr20	3	43	2M1D2M	*	0	0	AACG	*
pair	163	chr20	5	50	4M	=	3	-6	CCGG	*
after	0	chr20	5	44	4M	*	0	0	CCGG	*
`)
	got, err := deriveInputsForNeeds(in, t.TempDir(), "", NeedPadded)
	if err != nil {
		t.Fatal(err)
	}
	if missing := got.missing(NeedPadded); missing != "" {
		t.Fatal(missing)
	}
	const header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20_3_10\tLN:10\n"
	const embedded = "chr20_3_10\t0\tchr20_3_10\t1\t0\t2M2D6M\t*\t0\t0\tAACCGGTT\t*\n"
	const reads = `pair	16	chr20_3_10	1	41	1S6M	*	0	0	CAATTCC	ABCDEFG
short	0	chr20_3_10	1	42	3M1D2M	*	0	0	AATCC	*
del	0	chr20_3_10	1	43	2M3D2M	*	0	0	AACG	*
after	0	chr20_3_10	5	44	4M	*	0	0	CCGG	*
`
	for path, want := range map[string]string{
		got.PaddedRef:          ">chr20_3_10\nAA--CCGGTT\n",
		got.PaddedRef + ".fai": "chr20_3_10\t10\t12\t10\t11\n",
		got.PaddedSAM:          header + embedded + reads,
	} {
		if data, err := os.ReadFile(path); err != nil || string(data) != want {
			t.Errorf("%s: got %q (%v), want %q", path, data, err, want)
		}
	}
	data, err := os.ReadFile(got.PaddedBAM)
	if err != nil {
		t.Fatal(err)
	}
	r, err := sam.NewBAMReader(bytes.NewReader(data))
	if err != nil {
		t.Fatal(err)
	}
	defer r.Close()
	var buf bytes.Buffer
	w := sam.NewSAMWriter(&buf)
	copyPaddedFixture(t, w, r)
	if buf.String() != header+reads {
		t.Fatalf("unexpected padded BAM:\n%s", buf.String())
	}
	cfg, err := WithFilter(Config{}, "^samtools/samtools_depad")
	if err != nil {
		t.Fatal(err)
	}
	want := map[string]struct {
		post   PostKind
		suffix string
		args   []string
	}{
		"samtools_depad":          {PostStdout, "", []string{got.PaddedBAM, got.PaddedRef, "-s"}},
		"samtools_depad_fastq":    {PostStdout, "", []string{got.PaddedBAM, got.PaddedRef, "fastq"}},
		"samtools_depad_embedded": {PostViewSAM, ".bam", []string{got.PaddedSAM, "out.bam"}},
		"samtools_depad_cram":     {PostViewSAM, ".cram", []string{got.PaddedBAM, got.PaddedRef, "filter=mapq>=20", "-C", "--write-index", "out.cram"}},
	}
	for _, cell := range cfg.cells {
		expected, ok := want[cell.Name]
		if !ok {
			t.Errorf("unexpected or duplicate cell %s", cell.Name)
			continue
		}
		delete(want, cell.Name)
		if cell.Need != NeedPadded || cell.Post != expected.post || cell.WriteOut != expected.suffix {
			t.Errorf("unexpected configuration for %s: %+v", cell.Name, cell)
		}
		args := substituteArgs(cell.OurArgs, got, "out"+cell.WriteOut, "")
		for _, arg := range expected.args {
			if !slices.Contains(args, arg) {
				t.Errorf("%s missing %q in %v", cell.Name, arg, args)
			}
		}
	}
	for name := range want {
		t.Errorf("missing cell %s", name)
	}
}

func TestDerivePaddedPrerequisites(t *testing.T) {
	in := paddedInputs(t, "read\t0\tchr20\t3\t30\t4M\t*\t0\t0\tAACC\t*\n")
	for _, tc := range []struct {
		in   Inputs
		need InputKind
	}{
		{Inputs{BAM: in.BAM}, NeedPadded},
		{Inputs{Ref: in.Ref}, NeedPadded},
		{in, NeedBAM | NeedRef},
	} {
		got, err := deriveInputsForNeeds(tc.in, t.TempDir(), "", tc.need)
		if err != nil || got.missing(NeedPadded) == "" {
			t.Errorf("unexpected derivation: %+v, %v", got, err)
		}
	}
	if _, err := deriveInputsForNeeds(in, t.TempDir(), "", NeedPadded); err == nil || !strings.Contains(err.Error(), "no insertions") {
		t.Fatalf("expected a missing insertion error, got %v", err)
	}
	if err := os.WriteFile(in.Ref, []byte(">chr20\nAACC\n"), 0600); err != nil {
		t.Fatal(err)
	}
	if _, err := deriveInputsForNeeds(in, t.TempDir(), "", NeedPadded); err == nil || !strings.Contains(err.Error(), "dictionaries disagree") {
		t.Fatalf("expected a dictionary mismatch, got %v", err)
	}
}
