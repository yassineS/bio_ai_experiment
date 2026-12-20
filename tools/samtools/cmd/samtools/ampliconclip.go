package main

import (
	"flag"
	"fmt"
	"os"
	"path/filepath"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

func runAmpliconClip(args []string) int {
	fs := flag.NewFlagSet("samtools ampliconclip", flag.ContinueOnError)
	fs.Usage = func() {
		fmt.Fprintln(fs.Output(), "Usage: samtools ampliconclip -b BED [options] <input>")
		fs.PrintDefaults()
	}

	var o samtools.AmpliconClipOptions
	alignmentFlags(fs, &o.AlignmentOutput)
	cliflag.StringVar(fs, &o.BED, "b", "bed", "", "BED intervals used for clipping")
	cliflag.StringVar(fs, &o.Path, "o", "output", "", "Alignment output file (default stdout)")
	cliflag.StringVar(fs, &o.Stats, "f", "stats", "", "Statistics output file (default stderr)")
	fs.StringVar(&o.Rejects, "rejects-file", "", "Write filtered reads to this file")
	fs.StringVar(&o.Counts, "primer-counts", "", "Write the number of reads clipped at each BED interval")

	clipMode := func(hard bool) func(string) error {
		return func(value string) error {
			enabled, err := strconv.ParseBool(value)
			if err == nil {
				o.Hard = hard == enabled
			}
			return err
		}
	}
	fs.BoolFunc("hard-clip", "Hard clip matching alignments", clipMode(true))
	fs.BoolFunc("soft-clip", "Soft clip matching alignments (default)", clipMode(false))
	fs.BoolVar(&o.Both, "both-ends", false, "Clip both ends of each alignment")
	fs.BoolVar(&o.Strand, "strand", false, "Match intervals on the same strand")
	fs.BoolVar(&o.Clipped, "clipped", false, "Write only clipped reads")
	fs.BoolVar(&o.Fail, "fail", false, "Mark unclipped mapped reads as QCFAIL")
	fs.BoolVar(&o.NoExcluded, "no-excluded", false, "Filter excluded reads")
	fs.BoolVar(&o.Original, "original", false, "Record the original alignment in OA")
	fs.BoolVar(&o.KeepTag, "keep-tag", false, "Keep NM and MD after clipping")

	const defaultTolerance = 5
	fs.IntVar(&o.Tolerance, "tolerance", defaultTolerance, "Maximum distance from a BED interval")
	fs.IntVar(&o.FilterLen, "filter-len", -1, "Filter reads with this many aligned bases or fewer")
	fs.IntVar(&o.FailLen, "fail-len", -1, "Mark reads with this many aligned bases or fewer as QCFAIL")
	fs.IntVar(&o.UnmapLen, "unmap-len", 0, "Unmap reads with this many aligned bases or fewer")
	fs.Int("verbosity", 3, "Diagnostic level")

	var uncompressed, noPG, help, showVersion, writeIndex bool
	cliflag.BoolVar(fs, &uncompressed, "u", "uncompressed", false, "Write uncompressed output")
	fs.BoolVar(&noPG, "no-PG", false, "Omit the program header record")
	fs.BoolVar(&writeIndex, "write-index", false, "Index a BAM or CRAM output file")
	cliflag.BoolVar(fs, &help, "h", "help", false, "Show usage")
	cliflag.BoolVar(fs, &showVersion, "v", "version", false, "Show version")
	if err := cliflag.Parse(fs, args); err != nil {
		return 1
	}
	if help {
		fs.Usage()
		return 0
	}
	if showVersion {
		fmt.Println(version)
		return 0
	}
	if o.BED == "" || fs.NArg() != 1 {
		fs.Usage()
		return 1
	}
	if o.Tolerance < 0 {
		fmt.Fprintf(os.Stderr, "[ampliconclip] warning: invalid tolerance of %d, resetting tolerance to default of %d.\n", o.Tolerance, defaultTolerance)
		o.Tolerance = defaultTolerance
	}
	if uncompressed {
		o.FormatOptions = append(o.FormatOptions, "level=0")
	}
	o.Invocation = strings.ReplaceAll(strings.Join(append([]string{os.Args[0], "ampliconclip"}, args...), " "), "\t", " ")
	if !noPG {
		o.Command = o.Invocation
		o.Version = version
	}
	if err := samtools.AmpliconClip(fs.Arg(0), o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools ampliconclip:", err)
		return 1
	}
	format, _, _ := strings.Cut(o.Format, ",")
	format = strings.ToLower(format)
	hasIndexableFormat := format == "bam" || format == "cram" ||
		(format == "" && !strings.EqualFold(filepath.Ext(o.Path), ".sam"))
	if writeIndex && o.Path != "" && o.Path != "-" && hasIndexableFormat {
		if err := samtools.IndexFile(o.Path, "", samtools.IndexOptions{SelectCSI: true, Threads: o.Threads}); err != nil {
			fmt.Fprintln(os.Stderr, "samtools ampliconclip:", err)
			return 1
		}
	}
	return 0
}
