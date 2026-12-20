package main

import (
	"flag"
	"fmt"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runBedcov(args []string) int {
	fs := flag.NewFlagSet("samtools bedcov", flag.ContinueOnError)
	o := samtools.BedcovOptions{Exclude: 0x704}
	cliflag.IntVar(fs, &o.MinMQ, "Q", "min-MQ", 0, "Minimum mapping quality")
	fs.BoolVar(&o.CustomIndex, "X", false, "Supply index filenames")
	fs.BoolVar(&o.SkipGaps, "j", false, "Exclude deletions and skipped regions")
	fs.BoolVar(&o.Count, "c", false, "Report read counts")
	fs.BoolVar(&o.Header, "H", false, "Print header")
	fs.IntVar(&o.MaxDepth, "max-depth", 1<<31-1, "Maximum pileup depth")
	fs.IntVar(&o.Threshold, "d", -1, "Report bases reaching depth")
	fs.Func("g", "Remove excluded flags", func(s string) error { return o.ChangeFlags(s, false) })
	fs.Func("G", "Add excluded flags", func(s string) error { return o.ChangeFlags(s, true) })
	fs.StringVar(&o.Reference, "reference", "", "Reference FASTA")
	fs.Int("verbosity", 3, "Diagnostic level")
	fs.Func("input-fmt-option", "Input format option", func(s string) error {
		if strings.HasPrefix(s, "reference=") {
			o.Reference = strings.TrimPrefix(s, "reference=")
			return nil
		}
		return fmt.Errorf("unsupported input option %q", s)
	})
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	if fs.NArg() < 2 || o.CustomIndex && fs.NArg()%2 == 0 {
		fs.Usage()
		return 1
	}
	if err := samtools.Bedcov(fs.Arg(0), fs.Args()[1:], os.Stdout, os.Stderr, o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools bedcov:", err)
		return 2
	}
	return 0
}
