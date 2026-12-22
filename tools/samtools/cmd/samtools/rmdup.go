package main

import (
	"flag"
	"fmt"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runRmdup(args []string) int {
	fs := flag.NewFlagSet("samtools rmdup", flag.ContinueOnError)
	fs.Usage = func() {
		fmt.Fprintln(fs.Output(), "Usage: samtools rmdup [-sS] [options] <input.srt.bam> <output.bam>")
		fs.PrintDefaults()
	}
	o := samtools.RmdupOptions{Log: os.Stderr}
	fs.BoolVar(&o.Single, "s", false, "Remove single-end duplicates only")
	fs.BoolVar(&o.Force, "S", false, "Treat paired reads as single-end")
	noPG := fs.Bool("no-PG", false, "Suppress the program header")
	fs.Int("verbosity", 3, "Diagnostic level")
	alignmentOutputFlags(fs, &o.Output)
	alignmentInputFlags(fs, &reportFlags{}, &o.Input, &o.Output)
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	if fs.NArg() != 2 {
		fs.Usage()
		return 1
	}
	o.Output.Path = fs.Arg(1)
	if fs.Arg(0) != "-" && o.Output.Path != "-" {
		in, err := os.Stat(fs.Arg(0))
		if err == nil {
			if dst, err := os.Stat(o.Output.Path); err == nil && os.SameFile(in, dst) {
				fmt.Fprintln(os.Stderr, "samtools rmdup: input and output must be different files")
				return 1
			}
		}
	}
	if o.Output.Format == "" {
		path := strings.ToLower(o.Output.Path)
		if !strings.HasSuffix(path, ".sam") && !strings.HasSuffix(path, ".cram") && !strings.HasSuffix(path, ".sam.gz") {
			o.Output.Format = "bam"
		}
	}
	if !*noPG {
		o.Output.Command = strings.Join(append([]string{os.Args[0], "rmdup"}, args...), " ")
		o.Output.Version = version
	}
	if err := samtools.Rmdup(fs.Arg(0), o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools rmdup:", err)
		return 1
	}
	return 0
}
