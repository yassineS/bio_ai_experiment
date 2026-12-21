package samtools

import (
	"fmt"
	"io"
	"regexp"
	"strconv"
	"strings"
)

// The table order is the bit position in a SAM FLAG.
var flagBits = []struct{ name, description string }{
	{"PAIRED", "paired-end / multiple-segment sequencing technology"},
	{"PROPER_PAIR", "each segment properly aligned according to aligner"},
	{"UNMAP", "segment unmapped"},
	{"MUNMAP", "next segment in the template unmapped"},
	{"REVERSE", "SEQ is reverse complemented"},
	{"MREVERSE", "SEQ of next segment in template is rev.complemented"},
	{"READ1", "the first segment in the template"},
	{"READ2", "the last segment in the template"},
	{"SECONDARY", "secondary alignment"},
	{"QCFAIL", "not passing quality controls or other filters"},
	{"DUP", "PCR or optical duplicate"},
	{"SUPPLEMENTARY", "supplementary alignment"},
}

// HTSlib uses strtol with base zero and accepts a numeric prefix.
var flagNumber = regexp.MustCompile(`^[+-]?(?:0[xX][[:xdigit:]]+|0[0-7]*|[1-9][0-9]*)`)

func parseFlagWord(arg string) (int, bool) {
	if prefix := flagNumber.FindString(strings.TrimLeft(arg, " \t\n\r\v\f")); prefix != "" {
		// strtol saturates at the signed long limits before htslib
		// narrows the result to a C int and checks its sign.
		n, _ := strconv.ParseInt(prefix, 0, 64)
		word := int32(n)
		return int(word), word >= 0
	}
	if arg == "" {
		return 0, true
	}
	value := 0
	for token := range strings.SplitSeq(arg, ",") {
		found := false
		for i, bit := range flagBits {
			if strings.EqualFold(token, bit.name) {
				value |= 1 << i
				found = true
				break
			}
		}
		if !found {
			return 0, false
		}
	}
	return value, true
}

// ParseFlagWord accepts either an integer mask or comma-separated SAM names.
func ParseFlagWord(arg string) (int, bool) {
	return parseFlagWord(arg)
}

// Flags converts SAM flag words to hexadecimal, decimal and canonical names.
func Flags(w io.Writer, args []string) error {
	if len(args) == 0 {
		if _, err := io.WriteString(w, `About: Convert between textual and numeric flag representation
Usage: samtools flags FLAGS...

Each FLAGS argument is either an INT (in decimal/hexadecimal/octal) representing
a combination of the following numeric flag values, or a comma-separated string
NAME,...,NAME representing a combination of the following flag names:

`); err != nil {
			return err
		}
		for i, bit := range flagBits {
			if _, err := fmt.Fprintf(w, "%6s %5d  %-14s %s\n", fmt.Sprintf("0x%x", 1<<i), 1<<i, bit.name, bit.description); err != nil {
				return err
			}
		}
	}
	for _, arg := range args {
		n, ok := parseFlagWord(arg)
		if !ok {
			return fmt.Errorf("Could not parse \"%s\"", arg)
		}
		var names []string
		for i, bit := range flagBits {
			if n&(1<<i) != 0 {
				names = append(names, bit.name)
			}
		}
		if _, err := fmt.Fprintf(w, "0x%x\t%d\t%s\n", n, n, strings.Join(names, ",")); err != nil {
			return err
		}
	}
	return nil
}
