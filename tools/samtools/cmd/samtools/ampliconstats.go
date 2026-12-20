package main

import (
	"errors"
	"flag"
	"fmt"
	"math"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runAmpliconStats(args []string) int {
	fs := flag.NewFlagSet("samtools ampliconstats", flag.ContinueOnError)
	fs.Usage = func() {
		fmt.Fprintln(fs.Output(), "Usage: samtools ampliconstats [options] primers.bed <input> [<input> ...]")
		fs.PrintDefaults()
	}

	o := samtools.AmpliconStatsOptions{Filter: 0xb04, MaxAmp: 1000, MaxLen: 1000}
	var filterSet bool
	for _, name := range []string{"f", "flag-require", "required-flag"} {
		fs.Func(name, "Require all of these SAM flags", func(value string) error {
			mask, err := samtools.ChecksumFlag(value)
			if err == nil {
				o.Require = mask
			}
			return err
		})
	}
	for _, name := range []string{"F", "flag-filter", "filter-flag"} {
		fs.Func(name, "Exclude reads with any of these SAM flags", func(value string) error {
			mask, err := samtools.ChecksumFlag(value)
			if err != nil {
				return err
			}
			if !filterSet {
				o.Filter, filterSet = 0, true
			}
			o.Filter |= mask
			return nil
		})
	}

	setLimit := func(limit *int) func(string) error {
		return func(value string) error {
			n, err := strconv.Atoi(value)
			if err != nil || n < 1 || n == math.MaxInt {
				return fmt.Errorf("invalid limit %q", value)
			}
			// Upstream compares against an exclusive bound for explicit limits.
			*limit = n + 1
			return nil
		}
	}
	for _, name := range []string{"a", "max-amplicons"} {
		fs.Func(name, "Maximum amplicons (default 1000)", setLimit(&o.MaxAmp))
	}
	for _, name := range []string{"l", "max-amplicon-length"} {
		fs.Func(name, "Maximum amplicon length (default 1000)", setLimit(&o.MaxLen))
	}
	depths := [5]int{1}
	setDepths := func(value string) error {
		for i, field := range strings.Split(value, ",") {
			if i == len(depths) {
				break
			}
			depth, err := strconv.Atoi(field)
			if err != nil {
				return fmt.Errorf("invalid minimum depth %q", field)
			}
			depths[i] = depth
		}
		return nil
	}
	for _, name := range []string{"d", "min-depth"} {
		fs.Func(name, "Comma-delimited minimum depths (default 1)", setDepths)
	}

	var output string
	cliflag.StringVar(fs, &output, "o", "output", "", "Write report to this file (default stdout)")
	cliflag.IntVar(fs, &o.Margin, "m", "pos-margin", 30, "Distance allowed when matching primer positions")
	cliflag.IntVar(fs, &o.TLENAdjust, "t", "tlen-adjust", 0, "Adjustment for the template length")
	cliflag.IntVar(fs, &o.Bin, "b", "tcoord-bin", 1, "Template coordinate bin size")
	cliflag.IntVar(fs, &o.MinCount, "c", "tcoord-min-count", 10, "Minimum frequency for reporting template coordinates")
	cliflag.Float64Var(fs, &o.DepthBin, "D", "depth-bin", 0.01, "Fractional tolerance for merging depth values")
	cliflag.BoolVar(fs, &o.SampleName, "s", "use-sample-name", false, "Get sample name from the first read group")
	cliflag.BoolVar(fs, &o.SingleRef, "S", "single-ref", false, "Use the single-reference report format")
	cliflag.IntVar(fs, &o.Threads, "@", "threads", 0, "Additional input threads")
	fs.StringVar(&o.Reference, "reference", "", "Reference FASTA")
	inputOption := func(value string) error {
		if name, path, ok := strings.Cut(value, "="); ok && name == "reference" {
			o.Reference = path
			return nil
		}
		return fmt.Errorf("unsupported input option %q", value)
	}
	fs.Func("input-fmt-option", "Input format option", inputOption)
	inputFormat := func(value string) error {
		parts := strings.Split(value, ",")
		switch strings.ToLower(parts[0]) {
		case "sam", "bam", "cram":
		default:
			return fmt.Errorf("unknown input format %q", parts[0])
		}
		for _, option := range parts[1:] {
			if err := inputOption(option); err != nil {
				return err
			}
		}
		return nil
	}
	fs.Func("I", "Input format", inputFormat)
	fs.Func("input-fmt", "Input format with optional comma-delimited settings", inputFormat)
	var help, showVersion bool
	cliflag.BoolVar(fs, &help, "h", "help", false, "Show usage")
	cliflag.BoolVar(fs, &showVersion, "v", "version", false, "Show version")
	if err := cliflag.Parse(fs, args); err != nil {
		return 1
	}
	if showVersion {
		fmt.Println(version)
		return 0
	}
	if help || fs.NArg() == 0 {
		fs.SetOutput(os.Stdout)
		fs.Usage()
		return 0
	}
	numDepths := 1
	for numDepths < len(depths) && depths[numDepths] != 0 {
		numDepths++
	}
	o.Depths = depths[:numDepths]
	o.Bin = max(1, o.Bin)
	o.Invocation = strings.ReplaceAll(strings.Join(append([]string{"ampliconstats"}, args...), " "), "\t", " ")
	o.Version = version

	inputs := fs.Args()[1:]
	if len(inputs) == 0 {
		inputs = []string{"-"}
	}
	out, err := openOut(output)
	if err != nil {
		fmt.Fprintln(os.Stderr, "samtools ampliconstats:", err)
		return 1
	}
	err = errors.Join(samtools.AmpliconStats(fs.Arg(0), inputs, o, out), out.Close())
	if err != nil {
		fmt.Fprintln(os.Stderr, "samtools ampliconstats:", err)
		return 1
	}
	return 0
}
