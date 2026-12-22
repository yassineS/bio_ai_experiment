package main

import (
	"flag"
	"fmt"
	"os"
	"regexp"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

// samtools uses strtoull with base zero for -h and -n. A negative
// value wraps in unsigned arithmetic, so -1 requests the entire input.
var headNumber = regexp.MustCompile(`^[[:space:]]*([+-]?)(0[xX][[:xdigit:]]+|0[0-7]*|[1-9][0-9]*)`)

func headLimit(dst *uint64) func(string) error {
	return func(s string) error {
		match := headNumber.FindStringSubmatch(s)
		if match == nil {
			*dst = 0
			return nil
		}
		n, err := strconv.ParseUint(match[2], 0, 64)
		if err != nil {
			// strtoull saturates on overflow, even for negative input.
			*dst = ^uint64(0)
			return nil
		}
		if match[1] == "-" {
			n = -n
		}
		*dst = n
		return nil
	}
}

// Long options may be abbreviated to an unambiguous prefix. Keep each
// option and its argument together, including negative numeric values.
func headArgs(fs *flag.FlagSet, args []string) []string {
	out := make([]string, 0, len(args))
	for i := 0; i < len(args); i++ {
		a := args[i]
		if a == "--" {
			return append(out, args[i:]...)
		}
		if strings.HasPrefix(a, "--") {
			name, _, inline := strings.Cut(a[2:], "=")
			if fs.Lookup(name) == nil {
				var matches []string
				fs.VisitAll(func(f *flag.Flag) {
					if len(f.Name) > 1 && strings.HasPrefix(f.Name, name) {
						matches = append(matches, f.Name)
					}
				})
				if len(matches) == 1 {
					a = "--" + matches[0] + a[2+len(name):]
					name = matches[0]
				}
			}
			if !inline && fs.Lookup(name) != nil && i+1 < len(args) {
				i++
				a += "=" + args[i]
			}
		} else if len(a) == 2 && a[0] == '-' && i+1 < len(args) {
			out = append(out, a)
			i++
			a = args[i]
		}
		out = append(out, a)
	}
	return out
}

func headCommand(args []string, help bool) int {
	fs := flag.NewFlagSet("samtools head", flag.ContinueOnError)
	opts := samtools.HeadOptions{Headers: ^uint64(0)}
	for _, name := range []string{"h", "headers"} {
		fs.Func(name, "Number of header lines (default all)", headLimit(&opts.Headers))
	}
	for _, name := range []string{"n", "records"} {
		fs.Func(name, "Number of alignment lines", headLimit(&opts.Records))
	}
	cliflag.StringVar(fs, &opts.Reference, "T", "reference", "", "Reference FASTA")
	for _, name := range []string{"@", "threads", "verbosity"} {
		fs.Func(name, "Decimal integer", func(s string) error {
			v, err := strconv.ParseInt(s, 10, 32)
			if err == nil && name != "verbosity" {
				opts.Threads = int(v)
			}
			return err
		})
	}
	fs.Func("input-fmt-option", "Input format option", func(s string) error {
		key, value, err := parseCountFormat(s)
		if err != nil {
			return err
		}
		switch key {
		case "decode_md":
			opts.SkipMDNM = value == "0"
		case "reference":
			opts.Reference = value
		case "filter":
			opts.Filter = &value
		case "required_fields":
			mask, _ := strconv.Atoi(value)
			opts.RequiredFields = &mask
		case "ignore_md5":
			opts.IgnoreMD5 = value == "1"
		case "nthreads":
			opts.Threads, _ = strconv.Atoi(value)
		}
		return nil
	})
	fs.Usage = func() { fmt.Fprintln(fs.Output(), "Usage: samtools head [options] [FILE]"); fs.PrintDefaults() }
	if help {
		fs.SetOutput(os.Stdout)
		fs.Usage()
		return 0
	}
	if err := cliflag.Parse(fs, headArgs(fs, args)); err != nil {
		return 1
	}
	if fs.NArg() > 1 {
		fs.Usage()
		return 1
	}
	path := "-"
	if fs.NArg() == 1 {
		path = fs.Arg(0)
	} else if st, err := os.Stdin.Stat(); err == nil && st.Mode()&os.ModeCharDevice != 0 {
		// A redirected /dev/null is also a character device.
		if null, err := os.Stat(os.DevNull); err == nil && !os.SameFile(st, null) {
			fs.SetOutput(os.Stdout)
			fs.Usage()
			return 0
		}
	}
	if err := samtools.Head(path, os.Stdout, opts); err != nil {
		fmt.Fprintln(os.Stderr, "samtools head:", err)
		return 1
	}
	return 0
}
