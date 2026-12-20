package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const cramSizeUsage = "Usage: samtools cram_size [-ve] [-o out.size] [in.cram]"

func runCRAMSize(args []string) int {
	fs := flag.NewFlagSet("samtools cram-size", flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	opts := samtools.CRAMSizeOptions{Verbosity: 3, Diagnostics: os.Stderr}
	var flags reportFlags
	cliflag.BoolVar(fs, &opts.Verbose, "v", "verbose", false, "Break down compression methods")
	cliflag.BoolVar(fs, &opts.Encodings, "e", "encodings", false, "List container encodings")
	// cram-size reads container metadata directly. Upstream parses these
	// options but never applies record-level filters to the size report.
	fs.Func("input-fmt-option", "Input format option", func(arg string) error {
		_, _, err := parseCountFormat(arg)
		if err != nil {
			flags.diagnostic = err.Error()
		}
		return err
	})
	path, out, code := flags.parse(fs, args, "cram_size", cramSizeUsage)
	if out == nil {
		return code
	}
	opts.Verbosity = flags.verbosity
	src, err := iohelper.OpenRaw(path)
	if err != nil {
		if out != os.Stdout {
			out.Close()
		}
		fmt.Fprintf(os.Stderr, "samtools cram_size: failed to open file '%s': %s\n", path, reportOpenError(err))
		return 1
	}
	defer src.Close()
	err = samtools.CRAMSizeWithOptions(src, out, opts)
	if out != os.Stdout {
		if e := out.Close(); err == nil {
			err = e
		}
	}
	switch {
	case err == nil:
		return 0
	case errors.Is(err, samtools.ErrCRAMSizeUnrecognized):
		return 1
	case errors.Is(err, samtools.ErrCRAMSizeNotCRAM):
		fmt.Fprintln(os.Stderr, "samtools cram_size: Input is not a CRAM file")
	case errors.Is(err, samtools.ErrCRAMSizeHeader):
		if opts.Verbosity != 0 {
			fmt.Fprintf(os.Stderr, "[E::hts_hopen] Failed to open file %s\n", path)
		}
		fmt.Fprintf(os.Stderr, "samtools cram_size: failed to open file '%s': %v\n", path, err)
		return 1
	}
	fmt.Fprintln(os.Stderr, "samtools cram_size: Failed in decoding CRAM file")
	return 1
}
