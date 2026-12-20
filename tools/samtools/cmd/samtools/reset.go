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

func alignmentOutputFlags(fs *flag.FlagSet, o *samtools.AlignmentOutput) {
	cliflag.StringVar(fs, &o.Format, "O", "output-fmt", "", "Output format")
	cliflag.StringVar(fs, &o.Reference, "T", "reference", "", "Reference FASTA")
	cliflag.IntVar(fs, &o.Threads, "@", "threads", 0, "Worker threads")
	fs.Func("output-fmt-option", "Output option", func(s string) error { o.FormatOptions = append(o.FormatOptions, s); return nil })
}

func alignmentFlags(fs *flag.FlagSet, o *samtools.AlignmentOutput) {
	alignmentOutputFlags(fs, o)
	fs.Func("input-fmt-option", "Input option", func(s string) error {
		if strings.HasPrefix(s, "reference=") {
			o.Reference = strings.TrimPrefix(s, "reference=")
			return nil
		}
		return fmt.Errorf("unsupported input option %q", s)
	})
}
func alignmentInputFlags(fs *flag.FlagSet, flags *reportFlags, o *samtools.AlignmentInput, out *samtools.AlignmentOutput) {
	fs.Func("input-fmt-option", "Input option", func(arg string) error {
		key, value, err := parseCountFormat(arg)
		if err != nil {
			flags.diagnostic = err.Error()
			return err
		}
		switch key {
		case "reference":
			out.Reference = value
		case "filter":
			o.Filter = &value
		case "nthreads":
			if out.Threads == 0 {
				out.Threads, _ = strconv.Atoi(value)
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
}

const resetUsage = `Usage: samtools reset [options]
  -o FILE      Output file
  -x, --remove-tag STR
               Aux tags to be removed
      --keep-tag STR
               Aux tags to be retained. Equivalent to -x ^STR
      --reject-PG ID
               Removes PG line with ID matching to input and succeeding PG lines
      --no-RG  To have RG lines or not
      --no-PG  To have PG entry or not for reset operation
      --dupflag
               Keeps the duplicate flag as it is
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
  -T, --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
`

func runReset(args []string) int {
	fs := flag.NewFlagSet("samtools reset", flag.ContinueOnError)
	var o samtools.ResetOptions
	fs.SetOutput(io.Discard)
	flags := reportFlags{verbosity: 3}
	fs.Func("verbosity", "Diagnostic level", flags.integer(&flags.verbosity, "verbosity"))
	alignmentOutputFlags(fs, &o.AlignmentOutput)
	alignmentInputFlags(fs, &flags, &o.AlignmentInput, &o.AlignmentOutput)
	var help, ver bool
	cliflag.BoolVar(fs, &help, "h", "help", false, "")
	fs.BoolVar(&ver, "version", false, "")
	fs.Func("o", "Output file", func(s string) error {
		if o.Path != "" {
			return fmt.Errorf("duplicate output file")
		}
		o.Path = s
		return nil
	})
	var noPG bool
	once := func(dest *bool) func(string) error {
		return func(string) error {
			if *dest {
				return fmt.Errorf("repeated switch")
			}
			*dest = true
			return nil
		}
	}
	fs.BoolFunc("no-PG", "Omit new program record", once(&noPG))
	fs.BoolFunc("no-RG", "Remove read groups", once(&o.NoRG))
	fs.BoolVar(&o.KeepDuplicate, "dupflag", false, "Keep duplicate flag")
	var rejected bool
	fs.Func("reject-PG", "Remove this program and all successors", func(id string) error {
		if rejected {
			return fmt.Errorf("duplicate --reject-PG")
		}
		rejected = true
		o.RejectPG = id
		return nil
	})
	filter := func(s string, keep bool) error {
		if keep && o.Keep == nil {
			o.Keep = []string{}
		}
		if s == "" {
			return nil
		}
		for _, tag := range strings.Split(strings.TrimSuffix(s, ","), ",") {
			if len(tag) != 2 {
				flags.diagnostic = "main_reset: Error parsing option, auxiliary tags should be exactly two characters long."
				return fmt.Errorf("invalid tag %q", tag)
			}
			if keep {
				o.Keep = append(o.Keep, tag)
			} else {
				o.Remove = append(o.Remove, tag)
			}
		}
		return nil
	}
	for _, k := range []string{"x", "remove-tag"} {
		fs.Func(k, "Remove tags", func(s string) error { return filter(strings.TrimPrefix(s, "^"), strings.HasPrefix(s, "^")) })
	}
	fs.Func("keep-tag", "Retain only these tags", func(s string) error { return filter(s, true) })
	if err := flags.parseOptions(fs, args); err != nil {
		if flags.diagnostic == "" {
			flags.diagnostic = reportDiagnostic(err)
		}
		if flags.diagnostic != "" {
			fmt.Fprintln(os.Stderr, flags.diagnostic)
		}
		fmt.Fprint(os.Stderr, resetUsage)
		return 1
	}
	if help || len(args) == 0 && stdinIsTerminal() {
		fmt.Print(resetUsage)
		return 0
	}
	if ver {
		fmt.Println(version)
		return 0
	}
	if fs.NArg() > 1 {
		fmt.Fprint(os.Stderr, resetUsage)
		return 1
	}
	format := strings.Split(o.Format, ",")
	switch strings.ToLower(format[0]) {
	case "", "sam", "sam.gz", "bam", "cram":
	default:
		fmt.Fprint(os.Stderr, resetUsage)
		return 1
	}
	o.Format = format[0]
	o.FormatOptions = append(format[1:], o.FormatOptions...)
	for i, opt := range o.FormatOptions {
		key, value, err := parseCountFormat(opt)
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			fmt.Fprint(os.Stderr, resetUsage)
			return 1
		}
		o.FormatOptions[i] = key + "=" + value
	}
	if !noPG {
		o.Command = strings.Join(append([]string{os.Args[0], "reset"}, args...), " ")
		o.Version = version
	}
	if err := samtools.Reset(fs.Arg(0), o); err != nil {
		if errors.Is(err, samtools.ErrAlignmentFilter) {
			if flags.verbosity > 0 {
				fmt.Fprintln(os.Stderr, "[E::sam_passes_filter] Couldn't process filter expression")
			}
			fmt.Fprintln(os.Stderr, "Error during read!")
		} else {
			fmt.Fprintln(os.Stderr, "samtools reset:", err)
		}
		return 1
	}
	return 0
}
