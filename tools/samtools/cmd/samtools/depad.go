package main

import (
	"flag"
	"fmt"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runDepad(args []string) int {
	fs := flag.NewFlagSet("samtools depad", flag.ContinueOnError)
	var o samtools.DepadOptions
	alignmentFlags(fs, &o.AlignmentOutput)
	fs.Bool("S", false, "SAM input (auto-detected)")
	text := fs.Bool("s", false, "SAM output")
	cram := fs.Bool("C", false, "CRAM output")
	raw := fs.Bool("u", false, "Uncompressed BAM output")
	fast := fs.Bool("1", false, "Fast BAM output")
	fs.StringVar(&o.Path, "o", "", "Output file")
	fs.BoolVar(&o.WriteIndex, "write-index", false, "Build output index")
	noPG := fs.Bool("no-PG", false, "Omit new program line")
	help := fs.Bool("?", false, "Show usage")
	fs.Int("verbosity", 3, "Diagnostic level")
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	if *help {
		fs.Usage()
		return 0
	}
	if fs.NArg() != 1 || *text && (*fast || *raw) {
		fs.Usage()
		return 1
	}
	switch {
	case *text:
		o.Format = "sam"
	case *cram:
		o.Format = "cram"
	case o.Format == "":
		o.Format = "bam"
		if !*raw && !*fast {
			switch strings.ToLower(filepath.Ext(o.Path)) {
			case ".sam":
				o.Format = "sam"
			case ".cram":
				o.Format = "cram"
			}
		}
	}
	if *raw {
		o.FormatOptions = append(o.FormatOptions, "level=0")
	} else if *fast {
		o.FormatOptions = append(o.FormatOptions, "level=1")
	}
	if !*noPG {
		o.Command = "samtools depad " + strings.Join(args, " ")
		o.Version = version
	}
	if err := samtools.Depad(fs.Arg(0), o, os.Stderr); err != nil {
		fmt.Fprintln(os.Stderr, "samtools depad:", err)
		return 1
	}
	return 0
}
