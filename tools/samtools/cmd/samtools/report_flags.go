package main

import (
	"errors"
	"flag"
	"fmt"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
)

func reportDiagnostic(err error) string {
	if name, ok := strings.CutPrefix(err.Error(), "flag needs an argument: -"); ok {
		if len(name) == 1 {
			return "samtools: option requires an argument -- " + name
		}
		return "samtools: option \x60--" + name + "' requires an argument"
	}
	if name, ok := strings.CutPrefix(err.Error(), "flag provided but not defined: -"); ok {
		switch name {
		case "input-fmt-option", "input-fmt", "output-fmt", "output-fmt-option", "reference", "threads":
			return ""
		}
		if len(name) == 1 {
			return "samtools: invalid option -- " + name
		}
		return "samtools: unrecognized option \x60--" + name + "'"
	}
	return ""
}

func reportOpenError(err error) string {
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

// Both reference and cram-size use literal output paths, even for "-",
// and open each requested output in order before reading the input.
type reportFlags struct {
	verbosity  int
	diagnostic string
}

func (f *reportFlags) integer(dest *int, name string) func(string) error {
	return func(value string) error {
		n, err := strconv.ParseInt(value, 10, 32)
		if err != nil {
			f.diagnostic = "Invalid " + name + " value."
			return err
		}
		*dest = int(n)
		return nil
	}
}

// A nil output means parsing handled the request and code is the exit status.
func (flags *reportFlags) parse(fs *flag.FlagSet, args []string, command, usage string) (path string, out *os.File, code int) {
	var outputs []string
	for _, name := range []string{"o", "output"} {
		fs.Func(name, "Report file", func(path string) error { outputs = append(outputs, path); return nil })
	}
	fs.Bool("write-index", false, "Accepted for compatibility with global options")
	flags.verbosity = 3
	fs.Func("verbosity", "HTS diagnostic level", flags.integer(&flags.verbosity, "verbosity"))
	var versionFlag bool
	fs.BoolVar(&versionFlag, "version", false, "Show version")
	parseErr := flags.parseOptions(fs, args)
	if versionFlag {
		fmt.Println(version)
		return "", nil, 0
	}
	if parseErr != nil || fs.NArg() == 0 && stdinIsTerminal() {
		if parseErr != nil && flags.diagnostic == "" {
			flags.diagnostic = reportDiagnostic(parseErr)
		}
		if flags.diagnostic != "" {
			fmt.Fprintln(os.Stderr, flags.diagnostic)
		}
		fmt.Println(usage)
		return "", nil, 0
	}
	path = "-"
	if fs.NArg() > 0 {
		path = fs.Arg(0)
	}
	out = os.Stdout
	var in os.FileInfo
	if path == "-" {
		in, _ = os.Stdin.Stat()
	} else {
		in, _ = os.Stat(strings.SplitN(path, "##idx##", 2)[0])
	}
	for i, target := range outputs {
		if in != nil && in.Mode().IsRegular() {
			if dst, e := os.Stat(target); e == nil && os.SameFile(in, dst) {
				fmt.Fprintln(os.Stderr, "samtools", command+": refusing to overwrite input file")
				return "", nil, 1
			}
		}
		f, err := os.Create(target)
		if err != nil {
			fmt.Fprintf(os.Stderr, "%s: %s\n", target, reportOpenError(err))
			return "", nil, 1
		}
		if i == len(outputs)-1 {
			out = f
		} else if err := f.Close(); err != nil {
			fmt.Fprintln(os.Stderr, err)
			return "", nil, 1
		}
	}
	return path, out, 0
}

func (flags *reportFlags) parseOptions(fs *flag.FlagSet, args []string) error {
	normalized, parseErr := cliflag.Normalize(fs, args)
	if parseErr == nil {
		// Go accepts --quiet=false. getopt_long rejects any value on a
		// switch. Inspect only option tokens, never a literal filename.
		for i := 0; i < len(normalized); i++ {
			arg := normalized[i]
			if arg == "--" {
				break
			}
			name, _, inline := strings.Cut(strings.TrimLeft(arg, "-"), "=")
			opt := fs.Lookup(name)
			if !strings.HasPrefix(arg, "-") || opt == nil {
				continue
			}
			if b, ok := opt.Value.(interface{ IsBoolFlag() bool }); ok && b.IsBoolFlag() {
				if inline {
					flags.diagnostic = "samtools: option `--" + name + "' doesn't allow an argument"
					parseErr = flag.ErrHelp
					break
				}
			} else if !inline {
				i++
			}
		}
	}
	if parseErr == nil {
		parseErr = fs.Parse(cliflag.Permute(fs, normalized))
		if parseErr == flag.ErrHelp {
			flags.diagnostic = "samtools: unrecognized option `--help'"
		}
	}
	return parseErr
}

// Some samtools options use atoi. Parse the
// signed decimal prefix regardless of any base prefix or trailing text.
func decimalPrefixOption(dest *int) func(string) error {
	return func(s string) error {
		s = strings.TrimLeft(s, " \t\n\r\v\f")
		i := 0
		if len(s) > 0 && (s[0] == '+' || s[0] == '-') {
			i++
		}
		for i < len(s) && s[i] >= '0' && s[i] <= '9' {
			i++
		}
		n, _ := strconv.ParseInt(s[:i], 10, 64)
		*dest = int(int32(n))
		return nil
	}
}
