package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const referenceUsage = "Usage: samtools reference [-@ N] [-r region] [-e] [-q] [-o out.fa] [in.cram]"

func runReference(args []string) int {
	fs := flag.NewFlagSet("samtools reference", flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	var o samtools.ReferenceOptions
	var flags reportFlags
	cliflag.StringVar(fs, &o.Region, "r", "region", "", "Region")
	cliflag.BoolVar(fs, &o.Quiet, "q", "quiet", false, "Suppress coverage summary")
	cliflag.BoolVar(fs, &o.Embedded, "e", "embedded", false, "Extract embedded reference")
	for _, name := range []string{"@", "threads"} {
		fs.Func(name, "Decode workers", flags.integer(&o.Threads, "threads"))
	}
	path, out, code := flags.parse(fs, args, "reference", referenceUsage)
	if out == nil {
		return code
	}
	fs.Visit(func(f *flag.Flag) {
		if f.Name == "r" || f.Name == "region" {
			o.RegionSet = true
		}
	})
	o.SuppressHTSErrors = flags.verbosity == 0
	err := samtools.Reference(path, out, os.Stderr, o)
	if out != os.Stdout {
		if e := out.Close(); err == nil {
			err = e
		}
	}
	if err == nil {
		return 0
	}
	var pe *os.PathError
	switch {
	case errors.Is(err, samtools.ErrReferenceFormat):
		return 1
	case errors.Is(err, samtools.ErrReferenceAlignment):
		return 255
	case errors.Is(err, samtools.ErrReferenceNoEmbedded):
		fmt.Fprintln(os.Stderr, err)
		return 255
	case errors.Is(err, samtools.ErrReferenceRegion):
		fmt.Fprintln(os.Stderr, "samtools reference:", err)
		return 255
	case errors.Is(err, samtools.ErrReferenceIndex):
		fmt.Fprintln(os.Stderr, "samtools reference:", err)
	case errors.As(err, &pe) && pe.Op == "open":
		msg := reportOpenError(err)
		if !o.SuppressHTSErrors {
			fmt.Fprintf(os.Stderr, "[E::hts_open_format] Failed to open file \"%s\" : %s\n", path, msg)
		}
		fmt.Fprintf(os.Stderr, "samtools reference: failed to open file '%s': %s\n", path, msg)
	default:
		fmt.Fprintln(os.Stderr, "samtools reference:", err)
	}
	return 1
}
