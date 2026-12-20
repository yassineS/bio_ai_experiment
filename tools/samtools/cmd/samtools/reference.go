package main

import (
	"flag"
	"fmt"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runReference(args []string) int {
	fs := flag.NewFlagSet("samtools reference", flag.ContinueOnError)
	var o samtools.ReferenceOptions
	var dest string
	cliflag.StringVar(fs, &dest, "o", "output", "", "FASTA output")
	cliflag.StringVar(fs, &o.Region, "r", "region", "", "Region")
	cliflag.BoolVar(fs, &o.Quiet, "q", "quiet", false, "Suppress coverage summary")
	cliflag.BoolVar(fs, &o.Embedded, "e", "embedded", false, "Extract embedded reference")
	cliflag.IntVar(fs, &o.Threads, "@", "threads", 0, "Decode workers")
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	if fs.NArg() > 1 {
		fs.Usage()
		return 1
	}
	path := "-"
	if fs.NArg() != 0 {
		path = fs.Arg(0)
	}
	out := os.Stdout
	if dest != "" {
		f, err := os.Create(dest)
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			return 1
		}
		out = f
	}
	err := samtools.Reference(path, out, os.Stderr, o)
	if out != os.Stdout {
		if e := out.Close(); err == nil {
			err = e
		}
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "samtools reference:", err)
		return 1
	}
	return 0
}
