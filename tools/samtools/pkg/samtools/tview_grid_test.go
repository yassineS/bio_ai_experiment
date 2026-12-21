package samtools

import (
	"bytes"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/errmod"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestTviewPaddedInsertions(t *testing.T) {
	recs := []*sam.Record{
		mkRec(t, "padded", 0, 1, "ACGTCGTAC", "2M1P1I2P2I1P4M"),
		mkRec(t, "reverse", 16, 1, "ACTAGTAC", "2M1I1I4M"),
		mkRec(t, "missing", 256, 1, "", "2M2I4M"),
		mkRec(t, "plain", 0, 1, "ACGTAC", "2M2P4M"),
	}
	em := errmod.Init(tvErrModDepCorr)
	ref := []byte("ACGTACGTACGTA")
	for _, tc := range []struct {
		name string
		hide bool
		want []string
	}{
		{"expand", false, []string{"AC*******GTAC", "..       ....", "..*G**TC*....", ",,ta*****,,,,", "NNNN*****NNNN", "..*******...."}},
		{"hide", true, []string{"ACGTACGTACGTA", "......       ", "......       ", ",,,,,,       ", "NNNNNN       ", "......       "}},
	} {
		t.Run(tc.name, func(t *testing.T) {
			rows := renderRows(drawTviewScreen(recs, ref, 0, len(ref), em, tc.hide))
			if len(rows) != len(tc.want)+1 {
				t.Fatalf("unexpected grid %q", rows)
			}
			for i, want := range tc.want {
				if rows[i+1] != want {
					t.Errorf("row %d = %q, want %q", i+1, rows[i+1], want)
				}
			}
		})
	}
}

func TestTviewClippedReadPacking(t *testing.T) {
	// The old alignment ends at the left edge, so bam_lpileup releases
	// its level in time for the next alignment to reuse it.
	recs := []*sam.Record{
		mkRec(t, "old", 16, 1, "A", "1M1000000N"),
		mkRec(t, "new", 0, 1000001, "=A=", "1M2P1I1M"),
	}
	recs[1].Qual = nil // SAM QUAL=* is encoded as 0xff for every BAM base.
	em := errmod.Init(tvErrModDepCorr)
	rows := renderRows(drawTviewScreen(recs, []byte("ACGTA"), 1000000, 5, em, false))
	if len(rows) != 4 || rows[1] != "A***C" || rows[2] != ".   ." || rows[3] != "=**A=" {
		t.Fatalf("unexpected clipped grid %q", rows)
	}
}

func TestTviewClippedInsertions(t *testing.T) {
	for _, tc := range []struct {
		cigar, seq, want string
	}{
		{"1M4P1M", "AC", ""},
		{"1M1000000P1I1M", "ACG", "***"},
		{"1M1I2P1I1M", "ACGT", "C**"},
		{"1I1M2I1M", "ACGTA", "GT"},
	} {
		rec := mkRec(t, "read", 0, 1, tc.seq, tc.cigar)
		cols := buildTviewColumns([]*sam.Record{rec}, 0, 4, false)
		if got := cols[0].reads[0].insAfter; got != tc.want {
			t.Errorf("%s inserted %q, want %q", tc.cigar, got, tc.want)
		}
	}
}

func TestTviewUpstreamPaddedInsertions(t *testing.T) {
	const input = `@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:120
padded	0	chr1	1	60	2M1P1I2P2I1P4M	*	0	0	ACGTCGTAC	IIIIIIIII
reverse	16	chr1	1	25	2M1I1I4M	*	0	0	ACTAGTAC	IIIIIIII
missing	256	chr1	1	12	2M2I4M	*	0	0	*	*
plain	0	chr1	1	60	2M2P4M	*	0	0	ACGTAC	*
del	0	chr1	2	40	1M1D2I2M	*	0	0	CGGTA	IIIII
skip	16	chr1	2	40	1M1N1P2I2M	*	0	0	CGATA	IIIII
single	0	chr1	11	60	1M2I	*	0	0	GAG	III
anchor	0	chr1	11	60	5M	*	0	0	GTACG	IIIII
next	0	chr1	12	60	2M	*	0	0	TA	II
equal	0	chr1	17	60	4M	*	0	0	====	IIII
`
	bin := upstreamSamtoolsBinary(t)
	bam, ref := buildTviewFixture(t, bin, input, tviewParityRef)
	for _, tc := range []struct {
		position string
		width    int
		hide     bool
	}{
		{"chr1:1", 34, false},
		{"chr1:1", 34, true},
		{"chr1:2", 11, false},
		{"chr1:3", 14, false},
	} {
		for mode, flag := range map[TviewMode]string{TviewText: "T", TviewHTML: "H"} {
			args := []string{"-d", flag, "-w", itoa(tc.width), "-p", tc.position}
			if tc.hide {
				args = append(args, "-i")
			}
			want := runUpstreamTview(t, bin, append(args, bam, ref)...)
			opts := TviewOptions{Input: bam, Reference: ref, Position: tc.position, Width: tc.width, Mode: mode, HideInserts: tc.hide}
			var got bytes.Buffer
			if err := Tview(opts, &got); err != nil {
				t.Fatal(err)
			}
			if !bytes.Equal(got.Bytes(), want) {
				t.Errorf("tview %v\ngot  %s\nwant %s", args, got.Bytes(), want)
			}
		}
	}
}
