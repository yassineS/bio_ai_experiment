package main

import (
	"flag"
	"fmt"
	"io"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/hfile"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runCRAMSize(args []string) int {
	fs := flag.NewFlagSet("samtools cram-size", flag.ContinueOnError)
	var verbose, enc bool
	var path string
	cliflag.BoolVar(fs, &verbose, "v", "verbose", false, "Break down compression methods")
	cliflag.BoolVar(fs, &enc, "e", "encodings", false, "List container encodings")
	cliflag.StringVar(fs, &path, "o", "output", "", "Report file")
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
	var src io.Reader = os.Stdin
	if s := fs.Arg(0); s != "" && s != "-" {
		f, err := hfile.OpenSeekable(s)
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			return 1
		}
		defer f.Close()
		src = f
	}
	out := os.Stdout
	if path != "" {
		f, err := os.Create(path)
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			return 1
		}
		out = f
	}
	err := samtools.CRAMSize(src, out, verbose, enc)
	if out != os.Stdout {
		if e := out.Close(); err == nil {
			err = e
		}
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "samtools cram-size:", err)
		return 1
	}
	return 0
}
