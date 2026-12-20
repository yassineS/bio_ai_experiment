package main

import (
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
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

func runCountCommand(command, usage string, args []string) int {
	fs := flag.NewFlagSet("samtools "+command, flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	var help, ver, custom bool
	var format string
	opts := samtools.CountOptions{Diagnostics: os.Stderr}
	cliflag.BoolVar(fs, &help, "h", "help", false, "Show usage")
	cliflag.BoolVar(fs, &ver, "v", "version", false, "Show version")
	if command == "idxstats" {
		fs.BoolVar(&custom, "X", false, "Use a custom index")
	} else {
		cliflag.StringVar(fs, &format, "O", "output-fmt", "", "Report format")
	}
	var diagnostic string
	integer := func(dst *int, label string) func(string) error {
		return func(v string) error {
			n, err := strconv.ParseInt(v, 10, 32)
			if err != nil {
				diagnostic = "Invalid " + label + " value."
				return err
			}
			*dst = int(n)
			return nil
		}
	}
	for _, name := range []string{"@", "threads"} {
		fs.Func(name, "Additional threads", integer(&opts.Threads, "threads"))
	}
	opts.Verbosity = 3
	fs.Func("verbosity", "Diagnostic level", integer(&opts.Verbosity, "verbosity"))
	// The global write-index option has no effect on a text report.
	fs.Bool("write-index", false, "Accepted for compatibility with the global output options")
	fs.Func("input-fmt-option", "Alignment input option", func(arg string) error {
		key, value, err := parseCountFormat(arg)
		if err != nil {
			diagnostic = err.Error()
			return err
		}
		switch key {
		case "filter":
			opts.Filter = &value
		case "reference":
			opts.Reference = value
		case "nthreads":
			if opts.Threads == 0 {
				opts.Threads, _ = strconv.Atoi(value)
			}
		}
		return nil
	})

	if err := cliflag.Parse(fs, args); err != nil {
		if name, ok := strings.CutPrefix(err.Error(), "flag needs an argument: -"); ok {
			if len(name) == 1 {
				diagnostic = "samtools: option requires an argument -- " + name
			} else {
				diagnostic = "samtools: option `--" + name + "' requires an argument"
			}
		}
		if diagnostic != "" {
			fmt.Fprintln(os.Stderr, diagnostic)
		}
		fmt.Fprint(os.Stderr, usage)
		return 1
	}
	if ver {
		fmt.Println(version)
		return 0
	}
	if help || fs.NArg() == 0 {
		fmt.Print(usage)
		return 0
	}
	n := 1
	if custom {
		n = 2
	}
	if fs.NArg() != n {
		fmt.Fprint(os.Stderr, usage)
		return 1
	}
	// htslib compares its logging level as an unsigned enum.
	if opts.Verbosity < 0 {
		opts.Verbosity = 5
	}
	var err error
	if command == "idxstats" {
		var rows []samtools.IdxstatsRow
		rows, err = samtools.IdxstatsWithOptions(fs.Arg(0), samtools.IdxstatsOptions{CountOptions: opts, Index: fs.Arg(1)})
		if err == nil {
			err = samtools.WriteIdxstats(os.Stdout, rows)
		}
	} else {
		err = samtools.FlagstatWithOptions(fs.Arg(0), os.Stdout, format, opts)
	}
	if err != nil {
		fmt.Fprintf(os.Stderr, "samtools %s: %v\n", command, err)
		return 1
	}
	return 0
}
