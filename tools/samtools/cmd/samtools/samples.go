package main

import (
	"bufio"
	"flag"
	"fmt"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/tools/samtools/pkg/samtools"
)

const samplesUsage = "Usage: samtools samples [options] <input> [...]\n" +
	"       samtools samples [options] -X f1.bam f2.bam f1.bam.bai f2.bai \n" +
	"       find dir1 dir2 -type f \\(-name \"*.bam\" -o -name \"*.cram\" \\) | samtools samples [options]\n" +
	"       find dir1 dir2 -type f \\(-name \"*.bam\" -o -name \"*.bai\" \\) | sort | paste - - | samtools samples -X [options]\n" +
	"\n" +
	"Options:\n" +
	"  -?              print help and exit\n" +
	"  -h              add the columns header before printing the results\n" +
	"  -i              test if the file is indexed.\n" +
	"  -T <tag>        provide the sample tag name from the @RG line [SM].\n" +
	"  -o <file>       output file [stdout].\n" +
	"  -f <file.fa>    load an indexed fasta file in the collection of references. Can be used multiple times.\n" +
	"  -F <file.txt>   read a file containing the paths to indexed fasta files. One path per line.\n" +
	"  -X              use a custom index file.\n" +
	"\n" +
	" Using -f or -F will add a column containing the path to the reference or \".\" if the reference was not found.\n" +
	"\n"

func runSamples(args []string) int {
	fs := flag.NewFlagSet("samtools samples", flag.ContinueOnError)
	fs.Usage = func() { fmt.Fprint(fs.Output(), samplesUsage) }
	var o samtools.SamplesOptions
	fs.BoolVar(&o.Header, "h", false, "Print column headings")
	fs.BoolVar(&o.Index, "i", false, "Check indexes")
	fs.BoolVar(&o.CustomIndex, "X", false, "Supply index paths after alignment paths")
	fs.StringVar(&o.Tag, "T", "SM", "Read group tag")
	fs.StringVar(&o.OutputPath, "o", "", "Output path")
	help := fs.Bool("?", false, "Show help")
	fs.Func("f", "Reference FASTA", func(s string) error { o.References = append(o.References, s); return nil })
	fs.Func("F", "List of reference FASTAs", func(s string) error {
		f, err := iohelper.OpenReader(s)
		if err != nil {
			return err
		}
		defer f.Close()
		sc := bufio.NewScanner(f)
		for sc.Scan() {
			o.References = append(o.References, sc.Text())
		}
		return sc.Err()
	})
	if err := cliflag.Parse(fs, args); err != nil {
		if err == flag.ErrHelp {
			return 0
		}
		return 1
	}
	if *help {
		fs.SetOutput(os.Stdout)
		fs.Usage()
		return 0
	}
	if err := samtools.Samples(fs.Args(), os.Stdin, os.Stdout, o); err != nil {
		fmt.Fprintln(os.Stderr, "samtools samples:", err)
		return 1
	}
	return 0
}
