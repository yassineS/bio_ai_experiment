package main

import (
	"flag"
	"fmt"
	"os"
	"strconv"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runFasta(args []string) int {
	return runReadExport(args, false)
}

func runReadExport(args []string, fastq bool) int {
	name := "samtools fasta"
	if fastq {
		name = "samtools fastq"
	}
	if len(args) == 1 && (args[0] == "-v" || args[0] == "--version") {
		fmt.Println(version)
		return 0
	}
	fs := flag.NewFlagSet(name, flag.ContinueOnError)
	var o samtools.FastaOptions
	o.Fastq = fastq
	fs.BoolVar(&o.UseOQ, "O", false, "Prefer original qualities")
	fs.IntVar(&o.IndexQuality, "v", 1, "Default index quality (0-93)")
	fs.Bool("no-CO", false, "Suppress comments")
	for i := range o.Paths {
		fs.StringVar(&o.Paths[i], fmt.Sprint(i), "", "Destination for read category")
	}
	fs.StringVar(&o.Singleton, "s", "", "Singleton output")
	fs.Func("o", "Combined mate output", func(p string) error { o.Paths[1], o.Paths[2] = p, p; return nil })
	var ioOpts samtools.AlignmentOutput
	flags := reportFlags{verbosity: 3}
	fs.StringVar(&ioOpts.Reference, "reference", "", "Reference FASTA")
	alignmentInputFlags(fs, &flags, &o.Input, &ioOpts)
	fs.Func("verbosity", "Diagnostic level", flags.integer(&flags.verbosity, "verbosity"))
	cliflag.IntVar(fs, &ioOpts.Threads, "@", "threads", 0, "Decode workers")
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
	mask := func(dst *uint) func(string) error {
		return func(s string) error { v, err := strconv.ParseUint(s, 0, 32); *dst |= uint(v); return err }
	}
	for _, k := range []string{"f", "require-flags"} {
		fs.Func(k, "Require all bits", mask(&o.Require))
	}
	for _, k := range []string{"F", "excl-flags", "exclude-flags"} {
		fs.UintVar(&o.Exclude, k, 0x900, "Exclude any bit")
	}
	for _, k := range []string{"rf", "incl-flags", "include-flags"} {
		fs.Func(k, "Require any bit", mask(&o.Any))
	}
	fs.Func("G", "Exclude all bits", mask(&o.ExcludeAll))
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
	for alias, k := range map[string]string{"I1": "i1", "I2": "i2", "if": "index-format", "IF": "index-format", "read1": "1", "read2": "2", "read-orphan": "0", "singleton": "s", "output": "o", "output-name": "N", "no-suffix": "n", "exclude-flags-all": "G", "add-tags": "T", "compress-level": "c", "use-qq": "O"} {
		if v := fs.Lookup(k); v != nil {
			fs.Var(v.Value, alias, v.Usage)
		}
	}
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	o.Reference, o.Threads = ioOpts.Reference, ioOpts.Threads
	if flags.verbosity >= 3 {
		o.Log = os.Stderr
	}
	if fs.NArg() != 1 || o.Level < 0 || o.Level > 9 || len(o.ClipTag) != 2 || len(o.Barcode) != 2 || len(o.Quality) != 2 || o.IndexQuality < 0 || o.IndexQuality > 93 {
		fs.Usage()
		return 1
	}
	if *copyTags {
		o.Tags = append(o.Tags, "RG", "BC", "QT")
	}
	o.UMITags = samtools.ParseAddTags(*umi)
	if err := samtools.Fasta(fs.Arg(0), o); err != nil {
		fmt.Fprintln(os.Stderr, name+":", err)
		return 1
	}
	return 0
}
