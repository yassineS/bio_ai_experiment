package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"slices"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const depadUsage = `
Usage:   samtools depad <in.bam>

Options:
  -s           Output is SAM (default is BAM)
  -S           Input is SAM (default is BAM)
  -u           Uncompressed BAM output (can't use with -s)
  -1           Fast compression BAM output (can't use with -s)
  -T, --reference FILE
               Padded reference sequence file [null]
  -o FILE      Output file name [stdout]
  --no-PG      do not add a PG line
  -?           Longer help
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
      --write-index
               Automatically index the output files [off]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
`

const depadNotes = `Notes:

1. Requires embedded reference sequences (before the reads for that reference),
   or ideally a FASTA file of the padded reference sequences (via a -T option).

2. Input padded alignment reads' CIGAR strings must not use P or I operators.

`

// depadGlobalFlag tracks which HTS option failed and reapplies SAM
// compression after each successful global option, as parse_sam_global_opt does.
type depadGlobalFlag struct {
	flag.Value
	after func(error)
}

func (f depadGlobalFlag) Set(value string) error {
	err := f.Value.Set(value)
	f.after(err)
	return err
}

func (f depadGlobalFlag) IsBoolFlag() bool {
	b, ok := f.Value.(interface{ IsBoolFlag() bool })
	return ok && b.IsBoolFlag()
}

func runDepad(args []string) int {
	fs := flag.NewFlagSet("samtools depad", flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	var o samtools.DepadOptions
	var input samtools.AlignmentOutput
	flags := reportFlags{verbosity: 3}
	alignmentInputFlags(fs, &flags, &o.AlignmentInput, &input)
	fs.Bool("S", false, "SAM input (auto-detected)")
	fs.StringVar(&o.Path, "o", "", "Output file")
	fs.BoolVar(&o.WriteIndex, "write-index", false, "Build output index")
	noPG := fs.Bool("no-PG", false, "Omit new program line")
	notes := fs.Bool("?", false, "Show longer help")
	help := fs.Bool("help", false, "Show usage")
	ver := fs.Bool("version", false, "Show version")

	// HTS global options enable BGZF on explicit SAM with a level.
	// Short -s resets the compression mode even if a level was seen earlier.
	var samLevel, hasLevel bool

	// The disabled getopt_long entries consume a value and act like -?.
	for _, name := range []string{"input-fmt", "threads"} {
		fs.Func(name, "", func(string) error { *notes = true; return nil })
	}
	for _, name := range []string{"T", "reference"} {
		fs.Func(name, "Padded reference", func(s string) error {
			o.Reference, input.Reference = s, s
			return nil
		})
	}
	for name, format := range map[string]string{"s": "sam", "C": "cram"} {
		fs.BoolFunc(name, "Output format", func(string) error {
			o.Format = format
			samLevel = false
			return nil
		})
	}
	for name, level := range map[string]int{"u": 0, "1": 1} {
		fs.BoolFunc(name, "BAM compression", func(string) error {
			o.BAMLevel = &level
			if o.Format == "" {
				o.Format = "bam"
			}
			return nil
		})
	}

	outputOption := func(arg string) error {
		key, value, err := parseCountFormat(arg)
		if err != nil {
			flags.diagnostic = err.Error()
			return err
		}
		switch key {
		case "version":
			o.CRAMVersion = value
			return nil
		case "seqs_per_slice":
			o.RecordsPerSlice, err = strconv.Atoi(value)
			return err
		case "level":
			hasLevel = true
		case "nthreads", "no_ref", "fastq_aux", "fastq_casava", "fastq_rnum", "fastq_barcode", "fastq_umi":
		case "reference":
			// A padded reference cannot be used to encode unpadded CRAM.
			return nil
		default:
			if o.Format == "cram" {
				return fmt.Errorf("unsupported CRAM option %q", arg)
			}
			return nil
		}
		o.FormatOptions = append(o.FormatOptions, key+"="+value)
		return nil
	}
	fs.Func("output-fmt", "Output format", func(s string) error {
		parts := strings.Split(s, ",")
		o.Format = strings.ToLower(parts[0])
		switch o.Format {
		case "sam", "sam.gz", "bam", "cram":
		case "fa", "fa.gz", "fasta", "fasta.gz":
			o.Format = "fasta"
		case "fq", "fq.gz", "fastq", "fastq.gz":
			o.Format = "fastq"
		default:
			return fmt.Errorf("unknown alignment format %q", s)
		}
		for _, opt := range parts[1:] {
			if opt == "" {
				continue
			}
			if err := outputOption(opt); err != nil {
				return err
			}
		}
		return nil
	})
	fs.Func("output-fmt-option", "Output option", outputOption)
	fs.Func("verbosity", "Diagnostic level", flags.integer(&flags.verbosity, "verbosity"))
	// Upstream prints the low byte of the getopt_long ID on parse failures.
	var badOption byte
	for name, id := range map[string]byte{
		"input-fmt-option": 0x81, "output-fmt": 0x82, "output-fmt-option": 0x83,
		"T": 'T', "reference": 'T', "write-index": 0x86, "verbosity": 0x87,
	} {
		f := fs.Lookup(name)
		f.Value = depadGlobalFlag{f.Value, func(err error) {
			if err != nil {
				badOption = id
			}
			samLevel = o.Format == "sam" && hasLevel
		}}
	}
	err := flags.parseOptions(fs, args)
	if err != nil {
		diagnostic := reportDiagnostic(err)
		if err == flag.ErrHelp && strings.HasPrefix(flags.diagnostic, "samtools: unrecognized option") {
			diagnostic = "samtools: invalid option -- h"
		}
		if badOption == 0 {
			if diagnostic == "" {
				diagnostic = flags.diagnostic
			}
			fmt.Fprintln(os.Stderr, diagnostic)
			*notes = true
		} else {
			if flags.diagnostic != "" && (flags.verbosity > 0 || badOption == 0x87) {
				fmt.Fprintln(os.Stderr, flags.diagnostic)
			}
			fmt.Fprintf(os.Stderr, "[bam_fillmd] unrecognized option '-%s'\n\n", []byte{badOption})
		}
	}
	if *help {
		fmt.Print(depadUsage, depadNotes)
		return 0
	}
	if *ver {
		fmt.Println(version)
		return 0
	}
	if err != nil || fs.NArg() == 0 {
		fmt.Fprint(os.Stderr, depadUsage)
		if *notes {
			fmt.Fprint(os.Stderr, depadNotes)
		}
		return 1
	}
	o.Verbosity = flags.verbosity
	o.InputReference = input.Reference
	o.Threads = input.Threads
	depadOutputFormat(&o.AlignmentOutput, samLevel)
	if !*noPG {
		o.Command = strings.Join(append([]string{os.Args[0], "depad"}, args...), " ")
		o.Version = version
	}
	if err := samtools.Depad(fs.Arg(0), o, os.Stderr); err != nil {
		if !errors.Is(err, samtools.ErrDepadIndexStdout) {
			fmt.Fprintln(os.Stderr, err)
		}
		return 1
	}
	return 0
}

func depadOutputFormat(o *samtools.AlignmentOutput, samLevel bool) {
	if o.Format == "" {
		path, _, _ := strings.Cut(o.Path, "##idx##")
		path = strings.ToLower(path)
		base := strings.TrimSuffix(path, ".gz")
		switch {
		case strings.HasSuffix(base, ".fa"), strings.HasSuffix(base, ".fasta"):
			o.Format = "fasta"
		case strings.HasSuffix(base, ".fq"), strings.HasSuffix(base, ".fastq"):
			o.Format = "fastq"
		case strings.HasSuffix(path, ".sam.gz"):
			o.Format = "sam.gz"
		case strings.HasSuffix(path, ".sam"):
			o.Format = "sam"
		case strings.HasSuffix(path, ".cram"):
			o.Format = "cram"
		default:
			o.Format = "bam"
		}
	}
	if o.Format != "fasta" && o.Format != "fastq" {
		o.FormatOptions = slices.DeleteFunc(o.FormatOptions, func(opt string) bool { return strings.HasPrefix(opt, "fastq_") })
	}
	if o.Format == "sam" && !samLevel {
		o.FormatOptions = slices.DeleteFunc(o.FormatOptions, func(opt string) bool { return strings.HasPrefix(opt, "level=") })
	}
}
