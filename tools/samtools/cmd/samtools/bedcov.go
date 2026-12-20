package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const bedcovUsage = `Usage: samtools bedcov [options] <in.bed> <in1.bam> [...]

Options:
      -Q, --min-MQ <int>  mapping quality threshold [0]
      -X                  use customized index files
      -g <flags>          remove the specified flags from the set used to filter out reads
      -G <flags>          add the specified flags to the set used to filter out reads
                          The default set is UNMAP,SECONDARY,QCFAIL,DUP or 0x704
      -j                  do not include deletions (D) and ref skips (N) in bedcov computation
      --max-depth <int>   sets the maximum depth used in the mpileup algorithm
      -d <int>            depth threshold. Number of reference bases with coverage above and
                          including this value will be displayed in a separate column
      -c                  add an additional column showing read count
      -H                  print a comment/header line with column information.
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
`

// bedcov uses atoi for the three numeric pileup options. Parse the
// signed decimal prefix regardless of any base prefix or trailing text.
func bedcovNumber(dest *int) func(string) error {
	return func(s string) error {
		s = strings.TrimLeft(s, " \t\n\r\v\f")
		i := 0
		if len(s) > 0 && (s[0] == '+' || s[0] == '-') {
			i++
		}
		for i < len(s) && s[i] >= '0' && s[i] <= '9' {
			i++
		}
		n, _ := strconv.ParseInt(s[:i], 10, 64)
		*dest = int(int32(n))
		return nil
	}
}

func runBedcov(args []string) int {
	fs := flag.NewFlagSet("samtools bedcov", flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	o := samtools.BedcovOptions{Exclude: 0x704, Threshold: -1, MaxDepth: 1<<31 - 1}
	flags := reportFlags{verbosity: 3}
	for _, name := range []string{"Q", "min-MQ", "min-mq"} {
		fs.Func(name, "Minimum mapping quality", bedcovNumber(&o.MinMQ))
	}
	fs.BoolVar(&o.CustomIndex, "X", false, "Supply index filenames")
	fs.BoolVar(&o.SkipGaps, "j", false, "Exclude deletions and skipped regions")
	fs.BoolVar(&o.Count, "c", false, "Report read counts")
	fs.BoolVar(&o.Header, "H", false, "Print header")
	fs.Func("max-depth", "Maximum pileup depth", bedcovNumber(&o.MaxDepth))
	fs.Func("d", "Report bases reaching depth", bedcovNumber(&o.Threshold))
	var badMask bool
	for _, name := range []string{"g", "G"} {
		fs.Func(name, "Change excluded flags", func(s string) error {
			err := o.ChangeFlags(s, name == "G")
			if err != nil {
				badMask = true
				fmt.Fprintf(os.Stderr, "samtools bedcov: Flag value \"%s\" is not supported\n", s)
			}
			return err
		})
	}
	fs.StringVar(&o.Reference, "reference", "", "Reference FASTA")
	fs.Func("verbosity", "Diagnostic level", flags.integer(&flags.verbosity, "verbosity"))
	fs.Bool("write-index", false, "Accepted global option")
	fs.Func("input-fmt-option", "Input format option", func(s string) error {
		key, value, err := parseCountFormat(s)
		if err != nil {
			flags.diagnostic = err.Error()
			return err
		}
		switch key {
		case "reference":
			o.Reference = value
		case "filter":
			o.Filter = &value
		case "required_fields":
			n, _ := strconv.Atoi(value)
			o.RequiredFields = &n
		case "ignore_md5":
			o.IgnoreMD5 = value == "1"
		case "decode_md":
			enabled := value == "1"
			o.DecodeMD = &enabled
		}
		return nil
	})
	ver := fs.Bool("version", false, "Show version")
	err := flags.parseOptions(fs, args)
	if badMask {
		return 1
	}
	if *ver {
		fmt.Println(version)
		return 0
	}
	if err != nil || fs.NArg() < 2 {
		if err != nil && flags.diagnostic == "" {
			flags.diagnostic = reportDiagnostic(err)
		}
		if flags.diagnostic != "" {
			fmt.Fprintln(os.Stderr, flags.diagnostic)
		}
		fmt.Fprint(os.Stderr, bedcovUsage)
		return 1
	}
	if o.CustomIndex && fs.NArg()%2 == 0 {
		fmt.Fprintln(os.Stderr, "ERROR: odd number of filenames detected! Each BAM file should have an index file")
		return 1
	}
	o.SuppressHTSErrors = flags.verbosity == 0
	if err := samtools.Bedcov(fs.Arg(0), fs.Args()[1:], os.Stdout, os.Stderr, o); err != nil {
		if errors.Is(err, samtools.ErrBedcovFilter) {
			fmt.Fprintln(os.Stderr, "samtools bedcov: error reading from input file")
		} else if !errors.Is(err, samtools.ErrBedcovReported) {
			fmt.Fprintln(os.Stderr, "samtools bedcov:", err)
		}
		return 2
	}
	return 0
}
