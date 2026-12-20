package main

import (
	"flag"
	"fmt"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runFasta(args []string) int {
	fs := flag.NewFlagSet("samtools fasta", flag.ContinueOnError)
	var o samtools.FastaOptions
	for i := range o.Paths {
		fs.StringVar(&o.Paths[i], fmt.Sprint(i), "", "Destination for read category")
	}
	fs.StringVar(&o.Singleton, "s", "", "Singleton output")
	fs.Func("o", "Combined mate output", func(p string) error { o.Paths[1], o.Paths[2] = p, p; return nil })
	fs.StringVar(&o.Reference, "reference", "", "Reference FASTA")
	fs.Func("input-fmt-option", "Input format option", func(s string) error {
		if strings.HasPrefix(s, "reference=") {
			o.Reference = strings.TrimPrefix(s, "reference=")
			return nil
		}
		return fmt.Errorf("unsupported input option %q", s)
	})
	fs.Int("verbosity", 3, "Diagnostic level")
	cliflag.IntVar(fs, &o.Threads, "@", "threads", 0, "Decode workers")
	fs.IntVar(&o.Level, "c", 1, "BGZF compression level")
	fs.BoolVar(&o.NoSuffix, "n", false, "Omit mate suffix")
	fs.BoolVar(&o.AlwaysSuffix, "N", false, "Force mate suffix")
	fs.BoolVar(&o.NoClip, "no-sc", false, "Remove soft clips")
	fs.BoolVar(&o.NoBackup, "no-sc-bkp", false, "Omit clip backup tag")
	fs.StringVar(&o.ClipTag, "sc-aux", "s0", "Soft clip tag")
	fs.BoolVar(&o.Illumina, "i", false, "Add CASAVA fields")
	cliflag.BoolVar(fs, &o.UMI, "U", "UMI", false, "Append UMI")
	umi := fs.String("UMI-tag", "OX,RX", "UMI tags")
	fs.StringVar(&o.IndexPaths[0], "i1", "", "First index output")
	fs.StringVar(&o.IndexPaths[1], "i2", "", "Second index output")
	fs.StringVar(&o.IndexFormat, "index-format", "", "Barcode extraction format")
	fs.StringVar(&o.Barcode, "barcode-tag", "BC", "Barcode tag")
	fs.StringVar(&o.Quality, "quality-tag", "QT", "Barcode quality tag")
	for _, k := range []string{"f", "require-flags"} {
		fs.UintVar(&o.Require, k, 0, "Require all bits")
	}
	for _, k := range []string{"F", "excl-flags", "exclude-flags"} {
		fs.UintVar(&o.Exclude, k, 0x900, "Exclude any bit")
	}
	for _, k := range []string{"rf", "incl-flags", "include-flags"} {
		fs.UintVar(&o.Any, k, 0, "Require any bit")
	}
	fs.UintVar(&o.ExcludeAll, "G", 0, "Exclude all bits")
	for k, parse := range map[string]func(string) (samtools.TagFilter, error){"d": samtools.ParseTagFilterSpec, "tag": samtools.ParseTagFilterSpec, "D": samtools.ParseTagFileSpec, "tag-file": samtools.ParseTagFileSpec} {
		fs.Func(k, "Auxiliary tag filter", func(s string) error {
			f, err := parse(s)
			if err != nil {
				return err
			}
			o.Filters, err = samtools.MergeTagFilter(o.Filters, f)
			return err
		})
	}
	copyTags := fs.Bool("t", false, "Copy RG, BC and QT")
	fs.Func("T", "Tags to copy", func(s string) error {
		if s == "" {
			s = "*"
		}
		o.Tags = samtools.ParseAddTags(s)
		return nil
	})
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	if fs.NArg() != 1 || o.Level < 0 || o.Level > 9 || len(o.ClipTag) != 2 || len(o.Barcode) != 2 {
		fs.Usage()
		return 1
	}
	if *copyTags {
		o.Tags = append(o.Tags, "RG", "BC", "QT")
	}
	o.UMITags = samtools.ParseAddTags(*umi)
	if err := samtools.Fasta(fs.Arg(0), o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools fasta:", err)
		return 1
	}
	return 0
}
