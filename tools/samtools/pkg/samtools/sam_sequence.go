package samtools

import "strings"

func samSequenceBase(b byte) byte { return "=ACMGRSVTWYHKDBN"[samNibbles[b]] }

// SAM text enters htslib through the BAM nucleotide alphabet, including
// numeric bases and uracil. Decode and orient it in a single pass.
var samNibbles = func() [256]byte {
	table := seqNibble
	table['U'], table['u'] = 8, 8
	table['0'], table['1'], table['2'], table['3'] = 1, 2, 4, 8
	return table
}()

func orientedSAMSequence(seq string, reverse bool) string {

	const complement = "=TGKCYSBAWRDMHVN"
	if seq == "*" {
		return seq
	}
	var b strings.Builder
	if reverse {
		b.Grow(len(seq))
		for i := len(seq) - 1; i >= 0; i-- {
			b.WriteByte(complement[samNibbles[seq[i]]])
		}
		return b.String()
	}
	for i := 0; i < len(seq); i++ {
		if seq[i] != samSequenceBase(seq[i]) {
			b.Grow(len(seq))
			b.WriteString(seq[:i])
			for ; i < len(seq); i++ {
				b.WriteByte(samSequenceBase(seq[i]))
			}
			return b.String()
		}
	}
	return seq
}
