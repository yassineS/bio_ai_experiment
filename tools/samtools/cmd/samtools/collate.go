package main

import (
	"flag"
	"fmt"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runCollate(args []string) int {
	fs := flag.NewFlagSet("samtools collate", flag.ContinueOnError)
	var o samtools.CollateOptions
	stdout := fs.Bool("O", false, "Output to stdout")
	fs.StringVar(&o.Path, "o", "", "Output file")
	fs.BoolVar(&o.Fast, "f", false, "Collate primary mate reads only")
	fs.IntVar(&o.Capacity, "r", 10000, "Fast-mode buffer size")
	fs.IntVar(&o.Buckets, "n", 64, "Temporary partitions")
	fs.StringVar(&o.Prefix, "T", "", "Temporary prefix")
	level := fs.Int("l", 1, "Compression level")
	plain := fs.Bool("u", false, "Uncompressed BAM")
	noPG := fs.Bool("no-PG", false, "Omit program entry")
	fs.StringVar(&o.Format, "output-fmt", "", "Output format")
	fs.StringVar(&o.Reference, "reference", "", "Reference FASTA")
	fs.Int("verbosity", 3, "Diagnostic level")
	cliflag.IntVar(fs, &o.Threads, "@", "threads", 0, "Worker threads")
	fs.Func("output-fmt-option", "Output option", func(s string) error { o.FormatOptions = append(o.FormatOptions, s); return nil })
	fs.Func("input-fmt-option", "Input option", func(s string) error {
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
	if fs.NArg() == 2 {
		o.Prefix = fs.Arg(1)
	}
	if fs.NArg() < 1 || fs.NArg() > 2 || *stdout && o.Path != "" || !*stdout && o.Path == "" && o.Prefix == "" {
		fs.Usage()
		return 1
	}
	if o.Path == "" {
		if o.Format == "" {
			o.Format = "bam"
		}
		if !*stdout {
			o.Path = o.Prefix + "." + strings.Split(o.Format, ",")[0]
		}
	}
	if *plain {
		*level = 0
	}
	o.FormatOptions = append([]string{fmt.Sprintf("level=%d", *level)}, o.FormatOptions...)
	if !*noPG {
		o.Command = "samtools collate " + strings.Join(args, " ")
		o.Version = version
	}
	if err := samtools.Collate(fs.Arg(0), o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools collate:", err)
		return 1
	}
	return 0
}
