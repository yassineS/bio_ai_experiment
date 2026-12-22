package samtools

import (
	"encoding/binary"
	"fmt"
	"hash/crc32"
)

// ChecksumOptions selects the record filters, checksum columns and report format.
type ChecksumOptions struct {
	Input                                                               AlignmentInput
	Require, Exclude, Mask                                              int
	NoRev, Pos, Cigar, Mate, QC, Verbose, Tabs, Compat, Version1, Merge bool
	Tags, Sanitize                                                      string
	Order, Threads                                                      int
	Count                                                               uint64
	Reference                                                           string
}

// ChecksumFlag parses numeric and comma-separated SAM flag lists.
func ChecksumFlag(s string) (int, error) {
	n, ok := parseFlagWord(s)
	if !ok {
		return 0, fmt.Errorf("invalid SAM flags %q", s)
	}
	return n, nil
}

type checksumGroup [3]checksumRow
type checksumRow struct {
	Count  uint64
	Values [7]uint32
}

func checksumProduct(a, b uint32) uint32 {
	const prime = 1<<31 - 1
	b &= prime
	if b == 0 || b == prime {
		b = 1
	}
	return uint32(uint64(a) * uint64(b) % prime)
}
func newChecksumGroup() *checksumGroup {
	var g checksumGroup
	for i := range g {
		for j := range g[i].Values {
			g[i].Values[j] = 1
		}
	}
	return &g
}
func (g *checksumGroup) add(crcs [7]uint32, pass bool, localCount uint64, o ChecksumOptions) {
	var salt uint32
	if o.Order != 0 {
		if o.Order > 1 {
			localCount = g[0].Count
		}
		var data [8]byte
		binary.LittleEndian.PutUint64(data[:], localCount)
		salt = crc32.ChecksumIEEE(data[:])
	}
	for i := range g {
		if i == 1 && (!pass || !o.QC && !o.Compat) || i == 2 && (pass || !o.QC) {
			continue
		}
		row := &g[i]
		for j, v := range crcs {
			row.Values[j] = checksumProduct(row.Values[j], salt^v)
		}
		row.Count++
	}
}
