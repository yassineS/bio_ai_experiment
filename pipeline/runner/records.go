package runner

import (
	"bytes"
	"fmt"
	"os"
	"path/filepath"

	"github.com/yassineS/bio_ai_experiment/pipeline/matrix"
)

// compareRecords compares the declared output across different interfaces.
// A missing or empty projection is a harness error.
func compareRecords(mode matrix.CompareMode, ours, up []byte, dir string) (CompareResult, error) {
	var err error
	switch mode {
	case matrix.CNVRegions:
		up, err = os.ReadFile(filepath.Join(dir, "summary.S.tab"))
	case matrix.PolysomyCalls:
		up, err = os.ReadFile(filepath.Join(dir, "dist.dat"))
	}
	if err != nil {
		return CompareResult{}, err
	}
	var rows [2]bytes.Buffer
	for side, data := range [][]byte{ours, up} {
		for _, line := range bytes.Split(data, []byte("\n")) {
			if len(line) == 0 || line[0] == '#' {
				continue
			}
			f := bytes.Split(line, []byte("\t"))
			switch mode {
			case matrix.CNVRegions:
				if !bytes.Equal(f[0], []byte("RG")) {
					continue
				}
				if len(f) != 8 {
					return CompareResult{}, fmt.Errorf("bad region %q", line)
				}
			case matrix.PolysomyCalls:
				if side == 1 {
					if string(f[0]) != "CN" {
						continue
					}
					if len(f) < 3 {
						return CompareResult{}, fmt.Errorf("bad CN %q", line)
					}
					line = bytes.Join(f[1:3], []byte("\t"))
				} else {
					if len(f) != 6 || string(f[0]) != "S" {
						return CompareResult{}, fmt.Errorf("bad result %q", line)
					}
					if string(f[5]) == "?" {
						f[5] = []byte("-1.00")
					}
					line = bytes.Join([][]byte{f[1], f[5]}, []byte("\t"))
				}
			case matrix.VCFRecords:
				if len(f) < 8 {
					return CompareResult{}, fmt.Errorf("bad VCF record %q", line)
				}
			}
			rows[side].Write(line)
			rows[side].WriteByte('\n')
		}
		if rows[side].Len() == 0 {
			return CompareResult{}, fmt.Errorf("empty %s output on side %d", mode, side)
		}
	}
	return CompareByteExact(rows[0].Bytes(), rows[1].Bytes()), nil
}
