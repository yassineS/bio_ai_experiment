package main

import (
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const cramSizeUsage = "Usage: samtools cram_size [-ve] [-o out.size] [in.cram]"

func cramSizeDiagnostic(err error) string {
	if name, ok := strings.CutPrefix(err.Error(), "flag needs an argument: -"); ok {
		if len(name) == 1 {
			return "samtools: option requires an argument -- " + name
		}
		return "samtools: option \x60--" + name + "' requires an argument"
	}
	if name, ok := strings.CutPrefix(err.Error(), "flag provided but not defined: -"); ok {
		switch name {
		case "input-fmt", "output-fmt", "output-fmt-option", "reference", "threads":
			return ""
		}
		if len(name) == 1 {
			return "samtools: invalid option -- " + name
		}
		return "samtools: unrecognized option \x60--" + name + "'"
	}
	return ""
}

func cramSizeOpenError(err error) string {
	var pe *os.PathError
	if errors.As(err, &pe) {
		err = pe.Err
	}
	msg := err.Error()
	if msg != "" {
		msg = strings.ToUpper(msg[:1]) + msg[1:]
	}
	return msg
}

func runCRAMSize(args []string) int {
	fs := flag.NewFlagSet("samtools cram-size", flag.ContinueOnError)
	fs.SetOutput(io.Discard)
	opts := samtools.CRAMSizeOptions{Verbosity: 3, Diagnostics: os.Stderr}
	var diagnostic string
	var outputs []string
	cliflag.BoolVar(fs, &opts.Verbose, "v", "verbose", false, "Break down compression methods")
	cliflag.BoolVar(fs, &opts.Encodings, "e", "encodings", false, "List container encodings")
	for _, name := range []string{"o", "output"} {
		fs.Func(name, "Report file", func(path string) error { outputs = append(outputs, path); return nil })
	}
	fs.Bool("write-index", false, "Accepted for compatibility with global options")
	fs.Func("verbosity", "HTS diagnostic level", func(value string) error {
		n, err := strconv.ParseInt(value, 10, 32)
		if err != nil {
			diagnostic = "Invalid verbosity value."
			return err
		}
		opts.Verbosity = int(n)
		return nil
	})
	// cram-size reads container metadata directly. Upstream parses these
	// options but never applies record-level filters to the size report.
	fs.Func("input-fmt-option", "Input format option", func(arg string) error {
		_, _, err := parseCountFormat(arg)
		if err != nil {
			diagnostic = err.Error()
		}
		return err
	})
	var versionFlag bool
	fs.BoolVar(&versionFlag, "version", false, "Show version")
	parseErr := cliflag.Parse(fs, args)
	if versionFlag {
		fmt.Println(version)
		return 0
	}
	path := "-"
	if fs.NArg() > 0 {
		path = fs.Arg(0)
	}
	out := os.Stdout
	var in os.FileInfo
	if path == "-" {
		in, _ = os.Stdin.Stat()
	} else {
		in, _ = os.Stat(path)
	}
	for i, target := range outputs {
		if in != nil && in.Mode().IsRegular() {
			if dst, e := os.Stat(target); e == nil && os.SameFile(in, dst) {
				fmt.Fprintln(os.Stderr, "samtools cram_size: refusing to overwrite input file")
				return 1
			}
		}
		f, err := os.Create(target)
		if err != nil {
			fmt.Fprintf(os.Stderr, "%s: %s\n", target, cramSizeOpenError(err))
			return 1
		}
		if i == len(outputs)-1 {
			out = f
		} else if err := f.Close(); err != nil {
			fmt.Fprintln(os.Stderr, err)
			return 1
		}
	}
	if parseErr != nil || fs.NArg() == 0 && stdinIsTerminal() {
		if out != os.Stdout {
			out.Close()
		}
		if parseErr != nil && diagnostic == "" {
			diagnostic = cramSizeDiagnostic(parseErr)
		}
		if diagnostic != "" {
			fmt.Fprintln(os.Stderr, diagnostic)
		}
		fmt.Println(cramSizeUsage)
		return 0
	}
	src, err := iohelper.OpenRaw(path)
	if err != nil {
		if out != os.Stdout {
			out.Close()
		}
		fmt.Fprintf(os.Stderr, "samtools cram_size: failed to open file '%s': %s\n", path, cramSizeOpenError(err))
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
