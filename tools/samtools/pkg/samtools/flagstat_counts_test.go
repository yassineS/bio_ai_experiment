package samtools

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

const flagstatPairingSAM = `@HD	VN:1.6
@SQ	SN:chr1	LN:1000
@SQ	SN:chr2	LN:1000
primary	67	chr1	1	5	1M	chr2	1	0	A	I
secondary	1347	chr1	2	60	1M	chr2	2	0	A	I
supplementary	3715	chr1	3	60	1M	chr2	3	0	A	I
unmapped	79	*	0	0	*	*	0	0	A	I
secondaryAndSupplementary	2947	chr1	4	60	1M	chr2	4	0	A	I
singleton	649	chr1	5	60	1M	*	0	0	A	I
lowMapQ	129	chr1	6	4	1M	chr2	6	0	A	I
`

func TestFlagstatPrimaryPairCounts(t *testing.T) {
	counts, err := CountFlagstat(strings.NewReader(flagstatPairingSAM))
	if err != nil {
		t.Fatal(err)
	}
	want := FlagstatCounts{
		Total:             [2]int{4, 3},
		Primary:           [2]int{3, 1},
		Secondary:         [2]int{1, 1},
		Supplementary:     [2]int{0, 1},
		Duplicates:        [2]int{1, 1},
		Mapped:            [2]int{3, 3},
		PrimaryMapped:     [2]int{2, 1},
		Paired:            [2]int{3, 1},
		Read1:             [2]int{2, 0},
		Read2:             [2]int{1, 1},
		ProperlyPaired:    [2]int{1, 0},
		WithItselfAndMate: [2]int{2, 0},
		Singletons:        [2]int{0, 1},
		MateDiffChr:       [2]int{2, 0},
		MateDiffChrMapq5:  [2]int{1, 0},
	}
	if *counts != want {
		t.Errorf("flagstat counters:\ngot  %+v\nwant %+v", *counts, want)
	}
}

func TestFlagstatReportsUpstream(t *testing.T) {
	// One mapped read out of 160 exercises a rounding difference between
	// single- and double-precision division at the displayed hundredth.
	var rounded strings.Builder
	rounded.WriteString("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nmapped\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\n")
	for i := 0; i < 159; i++ {
		fmt.Fprintf(&rounded, "unmapped%d\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n", i)
	}
	for _, tc := range []struct {
		name string
		sam  string
	}{
		{"pairing", flagstatPairingSAM},
		{"percent", rounded.String()},
	} {
		t.Run(tc.name, func(t *testing.T) {
			path := filepath.Join(t.TempDir(), "reads.sam")
			if err := os.WriteFile(path, []byte(tc.sam), 0o644); err != nil {
				t.Fatal(err)
			}
			for _, format := range []string{"default", "json", "tsv"} {
				t.Run(format, func(t *testing.T) {
					want := upstreamSamtoolsRun(t, "flagstat", "-O", format, path)
					var got bytes.Buffer
					if err := FlagstatFileFormat(path, &got, 1, format); err != nil {
						t.Fatal(err)
					}
					if !bytes.Equal(got.Bytes(), want) {
						t.Errorf("flagstat report:\ngot:\n%s\nwant:\n%s", got.Bytes(), want)
					}
				})
			}
		})
	}
}
