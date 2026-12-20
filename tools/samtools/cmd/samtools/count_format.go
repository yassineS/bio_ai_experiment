package main

import (
	"fmt"
	"math"
	"strconv"
	"strings"
)

// parseCountFormat validates HTS input options for commands that scan
// alignments for counts. Encoding parameters have no effect on a scan.
func parseCountFormat(arg string) (key, value string, err error) {
	key, value, hasValue := strings.Cut(arg, "=")
	if !hasValue {
		value = "1"
	}
	if key == strings.ToUpper(key) {
		key = strings.ToLower(key)
	}
	lo, hi := int64(0), int64(math.MaxInt32)
	scale := int64(1)
	switch key {
	case "reference", "filter", "version", "name_prefix", "fast", "normal", "small", "archive",
		"fastq_aux", "fastq_barcode", "fastq_rnum", "fastq_casava", "fastq_name2", "fastq_umi", "fastq_umi_regex":
		return key, value, nil
	case "decode_md", "ignore_md5", "no_ref", "pos_delta", "store_md", "store_nm", "remove_ur",
		"use_bzip2", "use_rans", "use_lzma", "use_tok", "use_fqz", "use_arith":
		hi = 1
	case "required_fields":
		hi = 8191
	case "verbosity", "lossy_names":
	case "seqs_per_slice":
		lo, hi = 1, hi/512
	case "bases_per_slice":
		lo = 1
	case "slices_per_container":
		lo, hi = 1, 512
	case "embed_ref":
		lo, hi = -1, 2
	case "multi_seq_per_slice":
		lo, hi = -1, 1
	case "level":
		lo = -1
	case "nthreads":
		hi /= 2
	case "cache_size", "block_size":
		if key == "cache_size" {
			hi /= 2
		}
		if len(value) > 0 {
			if i := strings.IndexByte("kmg", value[len(value)-1]|0x20); i >= 0 {
				scale <<= 10 * (i + 1)
				value = value[:len(value)-1]
			}
		}
	default:
		return "", "", fmt.Errorf("[E::hts_opt_add] Unknown option '%s'", key)
	}
	if value == "" {
		value = "0"
	}
	value = strings.TrimLeft(value, " \t")
	digits := strings.TrimPrefix(value, "+")
	if digits == value {
		digits = strings.TrimPrefix(value, "-")
	}
	if i := strings.IndexFunc(digits, func(r rune) bool { return r < '0' || r > '9' }); i >= 0 {
		return "", "", fmt.Errorf("[E::get_int_kmg] Unrecognised suffix '%s'", digits[i:])
	}
	n, e := strconv.ParseInt(value, 10, 32)
	if e != nil || n*scale < lo || n*scale > hi {
		return "", "", fmt.Errorf("[E::get_int_kmg] Value of out range: expected >= %d_val and <= %d", lo, hi)
	}
	return key, strconv.FormatInt(n*scale, 10), nil
}
