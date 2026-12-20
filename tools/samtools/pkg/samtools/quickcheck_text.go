package samtools

import (
	"bytes"
	"strings"
)

// quickcheckTextKind recognizes the text sequence formats identified by htslib
// within its 1 KiB decompressed prefix. Header and record parsing happen later.
func quickcheckTextKind(prefix []byte) string {
	prefix = prefix[:min(len(prefix), 1024)]
	if len(prefix) == 0 {
		return ""
	}
	if len(prefix) >= 4 {
		switch string(prefix[:4]) {
		case "@HD\t", "@SQ\t", "@RG\t", "@PG\t", "@CO\t":
			return "sam"
		}
	}
	if prefix[0] == '>' || prefix[0] == '@' {
		if quickcheckFastaqPrefix(prefix) {
			if prefix[0] == '>' {
				return "fasta"
			}
			return "fastq"
		}
	}
	// These signatures take precedence over the headerless SAM heuristic.
	if bytes.HasPrefix(prefix, []byte("##fileformat=VCF")) ||
		len(prefix) > 8 && bytes.HasPrefix(prefix, []byte("crypt4gh")) ||
		quickcheckHTSGetPrefix(prefix) {
		return ""
	}
	if quickcheckTabDelimitedSAM(prefix) {
		return "sam"
	}
	return ""
}

func quickcheckHTSGetPrefix(prefix []byte) bool {
	const signature = `{"htsget":`
	n := 0
	for _, ch := range prefix {
		if strings.IndexByte(" \t\n\r\v\f", ch) >= 0 {
			continue
		}
		if ch != signature[n] {
			return false
		}
		n++
		if n == len(signature) {
			return true
		}
	}
	return false
}

// quickcheckFastaqPrefix checks the identifier and first sequence line. The
// identifier or sequence line can extend beyond the sniff window.
func quickcheckFastaqPrefix(prefix []byte) bool {
	header, seq, _ := bytes.Cut(prefix, []byte{'\n'})
	for _, ch := range header {
		if ch < ' ' && ch != '\t' && ch != '\r' {
			return false
		}
	}
	for _, ch := range seq {
		if ch == '\r' || ch == '\n' {
			return true
		}
		if ch >= 'a' && ch <= 'z' {
			ch -= 'a' - 'A'
		}
		// htslib uses its BAM base-code table, including the colour-space
		// digits and U, but rejects '='.
		if strings.IndexByte("0123ACMGRSVTUWYHKDBN", ch) < 0 {
			return false
		}
	}
	return true
}

func quickcheckTabDelimitedSAM(prefix []byte) bool {
	// The detector reads at most 23 columns. Z accepts any text field,
	// i requires a signed or unsigned integer, C a CIGAR and O a tag.
	const columns = "ZiZiiCZiiZZOOOOOOOOOOOO"
	col, start := 0, 0
	for i, ch := range prefix {
		switch {
		case ch == '\t' || ch == '\r' || ch == '\n':
			if !quickcheckSAMColumn(prefix[start:i], columns[col]) {
				return false
			}
			col++
			if ch != '\t' || col == len(columns) {
				return col >= 11
			}
			start = i + 1
		case ch < ' ' || ch >= 0x80:
			return false
		}
	}
	// Only fields ending in a delimiter were classified. A peek may end
	// within SEQ or QUAL on a headerless record with a long sequence.
	return col >= 9
}

func quickcheckSAMColumn(field []byte, kind byte) bool {
	switch kind {
	case 'i':
		if len(field) > 0 && (field[0] == '+' || field[0] == '-') {
			field = field[1:]
		}
		for _, ch := range field {
			if !quickcheckDigit(ch) {
				return false
			}
		}
		return len(field) > 0
	case 'C':
		if len(field) == 1 && field[0] == '*' {
			return true
		}
		hasOperator := false
		for i, ch := range field {
			if quickcheckDigit(ch) {
				continue
			}
			if i == 0 || !quickcheckDigit(field[i-1]) || strings.IndexByte("MIDNSHP=XB", ch) < 0 {
				return false
			}
			hasOperator = true
		}
		return hasOperator
	case 'O':
		return len(field) >= 5 && field[2] == ':' && field[4] == ':'
	default:
		return true
	}
}

func quickcheckDigit(ch byte) bool {
	return ch >= '0' && ch <= '9'
}
