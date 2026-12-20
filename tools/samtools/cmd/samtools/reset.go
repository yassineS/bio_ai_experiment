package main

import (
	"flag"
	"fmt"
	"os"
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
func runReset(args []string) int {
	fs := flag.NewFlagSet("samtools reset", flag.ContinueOnError)
	var o samtools.ResetOptions
	alignmentFlags(fs, &o.AlignmentOutput)
	fs.Func("o", "Output file", func(s string) error {
		if o.Path != "" {
			return fmt.Errorf("duplicate output file")
		}
		o.Path = s
		return nil
	})
	noPG := fs.Bool("no-PG", false, "Omit new program record")
	fs.BoolVar(&o.NoRG, "no-RG", false, "Remove read groups")
	fs.BoolVar(&o.KeepDuplicate, "dupflag", false, "Keep duplicate flag")
	fs.StringVar(&o.RejectPG, "reject-PG", "", "Remove this program and all successors")
	filter := func(s string, keep bool) error {
		for _, tag := range strings.Split(s, ",") {
			if len(tag) != 2 {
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
	if !*noPG {
		o.Command = "samtools reset " + strings.Join(args, " ")
		o.Version = version
	}
	if err := samtools.Reset(fs.Arg(0), o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools reset:", err)
		return 1
	}
	return 0
}
