package main

import (
	"flag"
	"fmt"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runChecksum(args []string) int {
	fs := flag.NewFlagSet("samtools checksum", flag.ContinueOnError)
	o := samtools.ChecksumOptions{Mask: 0xc1, Exclude: 0x900}
	for name, p := range map[string]*int{"f": &o.Require, "require-flags": &o.Require, "F": &o.Exclude, "exclude-flags": &o.Exclude, "b": &o.Mask, "flag-mask": &o.Mask} {
		fs.Func(name, "SAM flags", func(s string) error { var err error; *p, err = samtools.ChecksumFlag(s); return err })
	}
	for _, k := range []string{"O", "in-order"} {
		fs.BoolFunc(k, "Order-sensitive checksum", func(string) error { o.Order++; return nil })
	}
	for _, k := range []string{"a", "all"} {
		fs.BoolFunc(k, "All alignment fields", func(string) error {
			o.Require, o.Exclude, o.Mask = 0, 0, 0xfff
			o.NoRev, o.Pos, o.Cigar, o.Mate = true, true, true, true
			o.Order = 1
			o.Sanitize = "all,cigarx"
			o.Tags = "*,cF,MD,NM"
			return nil
		})
	}
	cliflag.StringVar(fs, &o.Tags, "t", "tags", "BC,FI,QT,RT,TC", "Auxiliary tags to include")
	cliflag.StringVar(fs, &o.Sanitize, "z", "sanitize", "", "Sanitization operations")
	cliflag.BoolVar(fs, &o.NoRev, "c", "no-rev-comp", false, "Use alignment orientation")
	cliflag.BoolVar(fs, &o.Pos, "P", "check-pos", false, "Include reference positions")
	cliflag.BoolVar(fs, &o.Cigar, "C", "check-cigar", false, "Include mapping quality and CIGAR")
	cliflag.BoolVar(fs, &o.Mate, "M", "check-mate", false, "Include mate fields")
	cliflag.BoolVar(fs, &o.QC, "q", "show-qc", false, "Show QC groups")
	cliflag.BoolVar(fs, &o.Verbose, "v", "verbose", false, "Include empty groups")
	cliflag.BoolVar(fs, &o.Tabs, "T", "tabs", false, "Tab-delimited output")
	cliflag.BoolVar(fs, &o.Compat, "B", "bamseqchksum", false, "Use bamseqchksum report layout")
	cliflag.BoolVar(fs, &o.Merge, "m", "merge", false, "Merge checksum reports")
	cliflag.BoolVar(fs, &o.Version1, "V", "version-1", false, "Use version 1 mate checksums")
	cliflag.IntVar(fs, &o.Threads, "@", "threads", 0, "Decode workers")
	for _, k := range []string{"N", "count"} {
		fs.Uint64Var(&o.Count, k, 0, "Limit matching records")
	}
	fs.Func("input-fmt-option", "Input option", func(s string) error {
		if strings.HasPrefix(s, "reference=") {
			o.Reference = strings.TrimPrefix(s, "reference=")
			return nil
		}
		return fmt.Errorf("unsupported input option %q", s)
	})
	var dest string
	cliflag.StringVar(fs, &dest, "o", "output", "", "Report path")
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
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
	err := samtools.Checksum(fs.Args(), out, o)
	if out != os.Stdout {
		if e := out.Close(); err == nil {
			err = e
		}
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "samtools checksum:", err)
		return 1
	}
	return 0
}
