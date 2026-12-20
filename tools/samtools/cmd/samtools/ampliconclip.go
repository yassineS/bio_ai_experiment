package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const clipUsage = `Usage: samtools ampliconclip -b BED file <input.bam> -o <output.bam>

Option:` + " " + `
 -b  FILE             BED file of regions (eg amplicon primers) to be removed.
 -o  FILE             output file name (default: stdout).
 -f  FILE             write stats to file name (default: stderr)
 -u                   Output uncompressed data
 --soft-clip          soft clip amplicon primers from reads (default)
 --hard-clip          hard clip amplicon primers from reads.
 --both-ends          clip on both 5' and 3' ends.
 --strand             use strand data from BED file to match read direction.
 --clipped            only output clipped reads.
 --fail               mark unclipped, mapped reads as QCFAIL.
 --filter-len INT     do not output reads INT size or shorter.
 --fail-len   INT     mark as QCFAIL reads INT size or shorter.
 --unmap-len  INT     unmap reads INT size or shorter, default 0.
 --no-excluded        do not write excluded reads (unmapped or QCFAIL).
 --rejects-file FILE  file to write filtered reads.
 --primer-counts FILE file to write read counts per bed entry (bedgraph format).
 --original           for clipped entries add an OA tag with original data.
 --keep-tag           for clipped entries keep the old NM and MD tags.
 --tolerance          match region within this number of bases, default 5.
 --no-PG              do not add an @PG line.
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

About: Soft clips read alignments where they match BED file defined regions.
Default clipping is only on the 5' end.

`

func runAmpliconClip(args []string) int {
	fs := flag.NewFlagSet("samtools ampliconclip", flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	flags := reportFlags{verbosity: 3}
	var o samtools.AmpliconClipOptions
	alignmentOutputFlags(fs, &o.AlignmentOutput)
	fs.Func("input-fmt-option", "Input option", func(arg string) error {
		key, value, err := parseCountFormat(arg)
		if err != nil {
			flags.diagnostic = err.Error()
			return err
		}
		switch key {
		case "reference":
			o.Reference = value
		case "filter":
			o.Filter = &value
		case "nthreads":
			if o.Threads == 0 {
				o.Threads, _ = strconv.Atoi(value)
			}
		case "decode_md":
			o.DisableMDNM = value == "0"
		case "ignore_md5":
			o.IgnoreMD5 = value == "1"
		case "required_fields":
			mask, _ := strconv.Atoi(value)
			o.RequiredFields = &mask
		}
		return nil
	})
	cliflag.StringVar(fs, &o.BED, "b", "bed", "", "BED intervals used for clipping")
	cliflag.StringVar(fs, &o.Path, "o", "output", "", "Alignment output file (default stdout)")
	cliflag.StringVar(fs, &o.Stats, "f", "stats", "", "Statistics output file (default stderr)")
	fs.StringVar(&o.Rejects, "rejects-file", "", "Write filtered reads to this file")
	fs.StringVar(&o.Counts, "primer-counts", "", "Write the number of reads clipped at each BED interval")

	clipMode := func(hard bool) func(string) error {
		return func(value string) error {
			enabled, err := strconv.ParseBool(value)
			if err == nil {
				o.Hard = hard == enabled
			}
			return err
		}
	}
	fs.BoolFunc("hard-clip", "Hard clip matching alignments", clipMode(true))
	fs.BoolFunc("soft-clip", "Soft clip matching alignments (default)", clipMode(false))
	fs.BoolVar(&o.Both, "both-ends", false, "Clip both ends of each alignment")
	fs.BoolVar(&o.Strand, "strand", false, "Match intervals on the same strand")
	fs.BoolVar(&o.Clipped, "clipped", false, "Write only clipped reads")
	fs.BoolVar(&o.Fail, "fail", false, "Mark unclipped mapped reads as QCFAIL")
	fs.BoolVar(&o.NoExcluded, "no-excluded", false, "Filter excluded reads")
	fs.BoolVar(&o.Original, "original", false, "Record the original alignment in OA")
	fs.BoolVar(&o.KeepTag, "keep-tag", false, "Keep NM and MD after clipping")

	const defaultTolerance = 5
	o.Tolerance, o.FilterLen, o.FailLen = defaultTolerance, -1, -1
	fs.Func("tolerance", "Maximum distance from a BED interval", decimalPrefixOption(&o.Tolerance))
	fs.Func("filter-len", "Filter short reads", decimalPrefixOption(&o.FilterLen))
	fs.Func("fail-len", "Mark short reads as QCFAIL", decimalPrefixOption(&o.FailLen))
	fs.Func("unmap-len", "Unmap short reads", decimalPrefixOption(&o.UnmapLen))
	fs.Func("verbosity", "Diagnostic level", flags.integer(&flags.verbosity, "verbosity"))

	var uncompressed, noPG, showVersion bool
	cliflag.BoolVar(fs, &uncompressed, "u", "uncompressed", false, "Write uncompressed output")
	fs.BoolVar(&noPG, "no-PG", false, "Omit the program header record")
	// Clipping can change coordinate order. Samtools 1.25 accepts this
	// global option but never builds an index for ampliconclip.
	fs.Bool("write-index", false, "Accepted for compatibility with samtools 1.25 (no effect)")
	cliflag.BoolVar(fs, &showVersion, "v", "version", false, "Show version")
	if err := flags.parseOptions(fs, args); err != nil {
		if flags.diagnostic == "" {
			flags.diagnostic = reportDiagnostic(err)
		}
		if flags.diagnostic != "" {
			fmt.Fprintln(os.Stderr, flags.diagnostic)
		}
		fmt.Fprint(os.Stderr, clipUsage)
		return 1
	}
	if showVersion {
		fmt.Println(version)
		return 0
	}
	if o.BED == "" || fs.NArg() == 0 {
		fmt.Fprint(os.Stderr, clipUsage)
		return 1
	}
	if o.Tolerance < 0 {
		fmt.Fprintf(os.Stderr, "[ampliconclip] warning: invalid tolerance of %d, resetting tolerance to default of %d.\n", o.Tolerance, defaultTolerance)
		o.Tolerance = defaultTolerance
	}
	if uncompressed {
		o.FormatOptions = append(o.FormatOptions, "level=0")
	}
	o.Invocation = strings.ReplaceAll(strings.Join(append([]string{os.Args[0], "ampliconclip"}, args...), " "), "\t", " ")
	if !noPG {
		o.Command = o.Invocation
		o.Version = version
	}
	if err := samtools.AmpliconClip(fs.Arg(0), o); err != nil {
		var pe *os.PathError
		var format *samtools.PrimerBEDFormatError
		switch {
		case errors.Is(err, samtools.ErrAmpliconClipBED):
			switch {
			case errors.As(err, &pe):
				fmt.Fprintf(os.Stderr, "samtools amplicon: unable to open file %s.: %s\n", o.BED, reportOpenError(err))
			case errors.As(err, &format):
				if format.BadStrand != 0 {
					fmt.Fprintf(os.Stderr, "[amplicon] error: bad strand value in line %d, expecting '+' or '-', found '%c'.\n", format.Line, format.BadStrand)
				} else {
					fmt.Fprintf(os.Stderr, "[amplicon] error: invalid bed file format in line %d of %s.\nParsed %d columns, but need at least %d\n(N.B. ref/chrom name limited to 1023 characters.)\n", format.Line, o.BED, format.Parsed, format.Required)
				}
			}
			fmt.Fprintln(os.Stderr, "[ampliconclip] error: unable to load bed file.")
		case errors.As(err, &pe) && pe.Op == "open" && (pe.Path == fs.Arg(0) || pe.Path == o.Path || pe.Path == o.Rejects):
			name := "input"
			if pe.Path == o.Path {
				name = "output"
			} else if pe.Path == o.Rejects {
				name = "rejects"
			}
			msg := reportOpenError(err)
			if flags.verbosity != 0 {
				fmt.Fprintf(os.Stderr, "[E::hts_open_format] Failed to open file \"%s\" : %s\n", pe.Path, msg)
			}
			fmt.Fprintf(os.Stderr, "samtools ampliconclip: cannot open %s file: %s\n", name, msg)
		case errors.Is(err, samtools.ErrAmpliconClipFilter):
			if flags.verbosity != 0 {
				fmt.Fprintln(os.Stderr, "[E::sam_passes_filter] Couldn't process filter expression")
			}
			fmt.Fprintln(os.Stderr, "[ampliconclip] error: failed to read input.")
		default:
			fmt.Fprintln(os.Stderr, "samtools ampliconclip:", err)
		}
		return 1
	}
	return 0
}
