package main

// cmds_tview.go wires the `samtools tview` subcommand across all three display
// modes: -d T (text) and -d H (html) render the alignment-viewer frame to
// stdout, while -d C (and the bare default on a TTY, which upstream treats as
// curses) runs the interactive viewer. The interactive mode is a pure-Go
// raw-mode terminal loop (no ncurses dependency); it requires a TTY and prints
// a clear message — pointing at -d T / -d H — when stdin/stdout is a pipe.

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

const tviewUsage = `Usage: samtools tview [options] <aln.bam> [ref.fasta]
Options:
   -d display      output as (H)tml or (C)urses or (T)ext` + " " + `
   -X              include customized index file
   -p chr:pos      go directly to this position
   -s STR          display only reads from this sample or group
   -w INT          display width (with -d T only)
   -i              hide inserts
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

func runTview(args []string) int {
	fs := flag.NewFlagSet("samtools tview", flag.ContinueOnError)
	fs.SetOutput(io.Discard)

	var (
		display     string
		position    string
		width       int
		sample      string
		refFasta    string
		hideInserts bool
		showHelp    bool
		showVer     bool
	)
	cliflag.StringVar(fs, &display, "d", "display", "", "Display mode: T (text) or H (html)")
	cliflag.StringVar(fs, &position, "p", "position", "", "Start region (chr or chr:pos)")
	flags := reportFlags{verbosity: 3}
	var opts samtools.TviewOptions
	var input samtools.AlignmentOutput
	alignmentInputFlags(fs, &flags, &opts.AlignmentInput, &input)
	fs.Func("verbosity", "Diagnostic level", flags.integer(&flags.verbosity, "verbosity"))
	// Accepted by htslib even though tview writes no alignment file.
	fs.Bool("write-index", false, "")
	var widthError error
	for _, name := range []string{"w", "width"} {
		fs.Func(name, "Display width in columns", func(value string) error {
			n, err := strconv.ParseInt(strings.TrimLeft(value, " \t"), 10, 32)
			if err != nil || n < 1 {
				widthError = fmt.Errorf("Could not parse: -w %s", value)
				return widthError
			}
			width = int(n)
			return nil
		})
	}
	for _, name := range []string{"threads", "input-fmt"} {
		fs.Func(name, "", func(string) error { return errors.New("unsupported tview option") })
	}
	cliflag.StringVar(fs, &sample, "s", "sample", "", "Show only reads from this sample/read group")
	cliflag.StringVar(fs, &refFasta, "T", "reference", "", "Reference FASTA")
	cliflag.BoolVar(fs, &hideInserts, "i", "hide-inserts", false, "Hide insertion columns")
	fs.BoolVar(&showHelp, "h", false, "")
	fs.BoolVar(&showHelp, "help", false, "")
	fs.BoolVar(&showVer, "v", false, "")
	fs.BoolVar(&showVer, "version", false, "")
	customIdx := fs.Bool("X", false, "Read an explicit index path after the alignment")
	if err := flags.parseOptions(fs, args); err != nil {
		if widthError != nil {
			fmt.Fprintln(os.Stderr, widthError)
			return 1
		}
		if flags.diagnostic == "" {
			flags.diagnostic = reportDiagnostic(err)
		}
		if flags.diagnostic != "" {
			fmt.Fprintln(os.Stderr, flags.diagnostic)
		}
		fmt.Fprint(os.Stderr, tviewUsage)
		return 1
	}
	if showHelp {
		fmt.Print(tviewUsage)
		return 0
	}
	if showVer {
		fmt.Println(version)
		return 0
	}
	if fs.NArg() == 0 {

		fmt.Fprint(os.Stderr, tviewUsage)
		return 1
	}

	// Resolve the display mode. Upstream maps the first char of -d:
	// H/h -> html, T/t -> text, C/c (and the bare default) -> curses. This port
	// supports all three: the curses-equivalent is an interactive pure-Go
	// raw-mode loop.
	interactive := false
	var mode samtools.TviewMode
	switch {
	case len(display) > 0 && (display[0] == 'H' || display[0] == 'h'):
		mode = samtools.TviewHTML
	case len(display) > 0 && (display[0] == 'T' || display[0] == 't'):
		mode = samtools.TviewText
	default:
		// -d C, or the bare default: the interactive viewer.
		interactive = true
	}

	if interactive && width != 0 {
		fmt.Fprintln(os.Stderr, "The -w option is currently supported only with -d T and -d H")
		return 1
	}
	if width == 0 && !interactive {
		if n, err := strconv.ParseInt(os.Getenv("COLUMNS"), 10, 32); err == nil && n >= 10 {
			width = int(n)
		}
	}
	refArg := 1
	if *customIdx {
		if fs.NArg() < 2 {
			fmt.Fprintln(os.Stderr, "Incorrect number of arguments provided! Aborting...")
			return 1
		}
		opts.Index = fs.Arg(1)
		refArg++
	}
	if fs.NArg() > refArg {
		refFasta = fs.Arg(refArg)
	}
	opts.Reference = refFasta
	opts.DecodeReference = input.Reference
	opts.Input = fs.Arg(0)
	opts.Position = position
	opts.Width = width
	opts.Sample = sample
	opts.Mode = mode
	opts.HideInserts = hideInserts
	if flags.verbosity != 0 {
		opts.Diagnostics = os.Stderr
	}
	var err error
	if interactive {
		err = samtools.RunTviewInteractiveStdio(opts)
	} else {
		err = samtools.Tview(opts, os.Stdout)
	}
	if err != nil {
		if errors.Is(err, samtools.ErrAlignmentFilter) {
			if flags.verbosity != 0 {
				fmt.Fprintln(os.Stderr, "[E::sam_passes_filter] Couldn't process filter expression")
			}
			fmt.Fprintln(os.Stderr, "samtools tview: could not read from input file")
		} else {
			fmt.Fprintln(os.Stderr, err)
		}
		return 1
	}
	return 0
}
