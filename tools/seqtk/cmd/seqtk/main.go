// seqtk: A fast FASTA/Q processor implemented in Go
//
// This is a Go reimplementation of the popular seqtk tool with enhanced performance
// and better error handling. It provides common operations on FASTA and FASTQ files.
//
// Usage:
//
//	seqtk <command> [options] <input>
//
// Commands:
//
//	seq        Transform sequences (reverse complement, etc.)
//	subseq     Extract subsequences
//	sample     Subsample sequences
//	trimfq     Trim FASTQ sequences based on quality
//	fq2fa      Convert FASTQ to FASTA
//	comp       Get sequence composition statistics
//	mergepe    Interleave two paired-end FASTA/FASTQ files
//	cutN       Cut sequences at runs of N
//	mutfa      Apply point mutations to a FASTA file
//	randbase   Randomly resolve IUPAC ambiguity codes
//	hpc        Homopolymer-compress sequences
//	hrun       Find homopolymer runs in FASTA, emit BED4
//	listhet    List heterozygous IUPAC sites in FASTA
//	gap        Find gap (non-ACGT) regions in FASTA
//	gc         Find GC-rich (or AT-rich) regions in FASTA
//	dropse     Drop unpaired reads from an interleaved FASTA/Q
//	rename     Rename records (renumber, optional prefix)
//	split      Split a FASTA/Q into N round-robin output files
//	size       Print total record count and total sequence length
//	famask     Apply a FASTA mask to a source FASTA (X = keep, x =
//	           soft-mask, other = overwrite)
//	mergefa    Merge two FASTA/FASTQ files base-by-base via IUPAC
//	fqchk      FASTQ per-position base/quality summary
//	hety       Per-window heterozygosity scan over a FASTA
//	kfreq      Per-record k-mer (and neighbour) frequency
//	telo       Locate telomeric repeats at the ends of FASTA records
package main

import (
	"flag"
	"fmt"
	"io"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fastq"
	"github.com/yassineS/bio_ai_experiment/tools/seqtk/pkg/seqtk"
)

const version = "1.0.0"

func main() {
	if len(os.Args) < 2 {
		printUsage()
		os.Exit(1)
	}

	command := os.Args[1]

	switch command {
	case "seq":
		seqCommand()
	case "subseq":
		subseqCommand()
	case "sample":
		sampleCommand()
	case "trimfq":
		trimfqCommand()
	case "fq2fa":
		fq2faCommand()
	case "comp":
		compCommand()
	case "mergepe":
		mergePECommand()
	case "cutN":
		cutNCommand()
	case "mutfa":
		mutfaCommand()
	case "randbase":
		randbaseCommand()
	case "hpc":
		hpcCommand()
	case "hrun":
		hrunCommand()
	case "listhet":
		listhetCommand()
	case "gap":
		gapCommand()
	case "gc":
		gcCommand()
	case "dropse":
		dropseCommand()
	case "rename":
		renameCommand()
	case "split":
		splitCommand()
	case "size":
		sizeCommand()
	case "famask":
		famaskCommand()
	case "mergefa":
		mergefaCommand()
	case "fqchk":
		fqchkCommand()
	case "hety":
		hetyCommand()
	case "kfreq":
		kfreqCommand()
	case "telo":
		teloCommand()
	case "version", "-v", "--version":
		fmt.Printf("seqtk version %s\n", version)
	case "help", "-h", "--help":
		printUsage()
	default:
		fmt.Fprintf(os.Stderr, "Unknown command: %s\n", command)
		printUsage()
		os.Exit(1)
	}
}

func printUsage() {
	fmt.Fprintf(os.Stderr, `seqtk - A fast FASTA/Q processor (Go implementation)

Usage: seqtk <command> [options] <input>

Commands:
  seq        Transform sequences (reverse complement, filtering)
  subseq     Extract subsequences
  sample     Subsample sequences
  trimfq     Trim FASTQ sequences based on quality
  fq2fa      Convert FASTQ to FASTA
  comp       Get sequence composition statistics
  mergepe    Interleave two paired-end FASTA/FASTQ files
  cutN       Cut sequences at runs of N (>= -n bases)
  mutfa      Apply point mutations to a FASTA file from a TSV mutation list
  randbase   Replace IUPAC ambiguity bases with a random expansion
  hpc        Homopolymer-compress sequences (collapse runs of identical bases)
  hrun       Find homopolymer runs of length >= -l in FASTA, emit BED4
  listhet    List 2-base IUPAC heterozygous sites in FASTA (name, pos, base)
  gap        Find gap (non-ACGT) regions in FASTA, emit BED3
  gc         Find GC-rich (or AT-rich) regions in FASTA, emit BED4
  dropse     Drop unpaired reads from an interleaved FASTA/Q stream
  rename     Rename records as <prefix><N>; pairs share N
  split      Split input into N round-robin output files <prefix>.NNNNN.fa
  size       Print '<num_records>\t<total_bases>' (upstream summary form)
  famask     Apply a FASTA mask file to a source FASTA
  mergefa    Merge two FASTA/FASTQ inputs base-by-base via IUPAC codes
  fqchk      Per-position FASTQ base/quality summary
  hety       Per-window heterozygosity scan over a FASTA
  kfreq      Per-record k-mer (and Hamming-1 neighbour) frequency
  telo       Locate telomeric repeats at the ends of FASTA records
  version    Show version information
  help       Show this help message

Use 'seqtk <command> -h' for help on a specific command.

Examples:
  seqtk comp sequences.fasta
  seqtk fq2fa reads.fastq > reads.fasta
  seqtk seq -r sequences.fasta > rev_comp.fasta
  seqtk seq -l 100 -L 500 reads.fastq > filtered.fastq
  seqtk subseq genome.fa regions.bed > regions.fa
  seqtk subseq genome.fa names.txt > selected.fa
  seqtk sample reads.fastq 0.1 > sample.fastq
  seqtk trimfq -q 20 reads.fastq > trimmed.fastq
  seqtk mergepe r1.fq r2.fq > interleaved.fq
  seqtk cutN -n 10 genome.fa > fragments.fa
  seqtk mutfa ref.fa muts.tsv > mutated.fa
  seqtk randbase -s 42 ambig.fa > resolved.fa
  seqtk hpc reads.fa > collapsed.fa
  seqtk hrun -l 7 genome.fa > runs.bed
  seqtk listhet ambig.fa > hets.tsv
  seqtk gap -l 10 genome.fa > gaps.bed
  seqtk gc -f 0.7 -l 50 genome.fa > gc_rich.bed
  seqtk dropse interleaved.fq > paired.fq
  seqtk rename reads.fq SAMPLE_ > renamed.fq
  seqtk split  -n 4 part reads.fq      # writes part.00001.fa .. part.00004.fa
  seqtk size   genome.fa               # "<num_records>\t<total_bases>"
  seqtk famask src.fa mask.fa > out.fa # X=keep, x=soft-mask, else=overwrite
  seqtk mergefa a.fa b.fa > merged.fa  # IUPAC merge; -i / -m / -h / -r / -q
                                       # select the merge mode
  seqtk fqchk reads.fq                 # per-position base/quality TSV
  seqtk fqchk -q 30 reads.fq           # use Q30 split for %%low/%%high cols
  seqtk hety -w 10000 genome.fa        # 10 kb non-overlapping heterozygosity
  seqtk kfreq AC genome.fa             # AC k-mer + neighbour count per record
  seqtk telo asm.fa > telo.bed         # CCCTAA telomere ends (BED, summary on stderr)

`)
}

func seqCommand() {
	fs := flag.NewFlagSet("seq", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var revComp, forceFASTA, dropComment, upper, dropAmbig, shiftQual, maskComplement bool
	var bothStrands, oddOnly, evenOnly, squeeze, lowerToMask bool
	var output, maskFile, maskCharStr, fakeQualStr string
	var lineLen, minLen, qualThres, maxQual, qualShift int
	var seed int64
	var frac float64

	cliflag.BoolVar(fs, &revComp, "r", "reverse", false, "Reverse complement sequences")
	cliflag.BoolVar(fs, &forceFASTA, "A", "fasta", false, "Force FASTA output (discard quality)")
	// -a is an upstream synonym for -A (force FASTA); register it directly.
	fs.BoolVar(&forceFASTA, "a", false, "")
	cliflag.BoolVar(fs, &dropComment, "C", "drop-comment", false, "Drop the comment at header lines")
	cliflag.BoolVar(fs, &upper, "U", "upper", false, "Convert all bases to uppercase")
	cliflag.BoolVar(fs, &dropAmbig, "N", "drop-ambig", false, "Drop sequences containing ambiguous bases")
	cliflag.BoolVar(fs, &shiftQual, "V", "shift-quality", false, "Shift quality by '(-Q) - 33'")
	cliflag.BoolVar(fs, &maskComplement, "c", "mask-complement", false, "Mask the complement of -M regions")
	cliflag.BoolVar(fs, &bothStrands, "R", "both-strands", false, "Output both forward and reverse-complement copies")
	// -1 / -2 are numeric short flags; Go's flag package accepts digit names, so
	// register them on the raw FlagSet, with GNU-style long aliases via cliflag.
	fs.BoolVar(&oddOnly, "1", false, "")
	fs.BoolVar(&evenOnly, "2", false, "")
	cliflag.BoolVar(fs, &oddOnly, "", "odd", false, "Output the 2n-1 (odd) records only")
	cliflag.BoolVar(fs, &evenOnly, "", "even", false, "Output the 2n (even) records only")
	cliflag.BoolVar(fs, &squeeze, "S", "squeeze", false, "Strip white spaces out of sequences")
	cliflag.BoolVar(fs, &lowerToMask, "x", "lower-to-mask", false, "Convert lowercase bases to the -n mask char")
	cliflag.IntVar(fs, &lineLen, "l", "line-len", 0, "Number of residues per line (0 = no wrapping)")
	cliflag.IntVar(fs, &minLen, "L", "min-len", 0, "Drop sequences shorter than INT")
	cliflag.IntVar(fs, &qualThres, "q", "min-qual", 0, "Mask bases with quality lower than INT")
	cliflag.IntVar(fs, &maxQual, "X", "max-qual", 255, "Mask bases with quality higher than INT")
	cliflag.IntVar(fs, &qualShift, "Q", "qual-shift", 33, "Quality shift: ASCII-INT gives base quality")
	cliflag.Int64Var(fs, &seed, "s", "seed", 11, "Random seed (effective with -f) [11]")
	cliflag.Float64Var(fs, &frac, "f", "frac", 1, "Sample FLOAT fraction of sequences [1]")
	cliflag.StringVar(fs, &maskCharStr, "n", "mask-char", "", "Masked bases converted to CHAR (default: lowercase)")
	cliflag.StringVar(fs, &fakeQualStr, "F", "fake-qual", "", "Fake FASTQ quality with CHAR")
	cliflag.StringVar(fs, &maskFile, "M", "mask-file", "", "Mask regions in a BED or name-list FILE")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk seq [options] <input>

Common transformation of FASTA/Q (a faithful port of upstream "seqtk seq").

Arguments:
  <input>    Input file (use '-' for stdin, supports .gz and .bz2)

Options:
  -q, --min-qual INT     Mask bases with quality lower than INT [0]
  -X, --max-qual INT     Mask bases with quality higher than INT [255]
  -n, --mask-char CHAR   Masked bases converted to CHAR (default: lowercase)
  -l, --line-len INT     Number of residues per line; 0 = no wrapping [0]
  -Q, --qual-shift INT   Quality shift: ASCII-INT gives base quality [33]
  -s, --seed INT         Random seed (effective with -f) [11]
  -f, --frac FLOAT       Sample FLOAT fraction of sequences [1]
  -M, --mask-file FILE   Mask regions in a BED or name-list FILE
  -L, --min-len INT      Drop sequences shorter than INT [0]
  -F, --fake-qual CHAR   Fake FASTQ quality with CHAR
  -c, --mask-complement  Mask the complement region (effective with -M)
  -r, --reverse          Reverse complement
  -R, --both-strands     Output both forward and reverse-complement copies
  -A, --fasta            Force FASTA output (discard quality)
  -C, --drop-comment     Drop the comment at header lines
  -N, --drop-ambig       Drop sequences containing ambiguous bases
  -1, --odd              Output the 2n-1 (odd) records only
  -2, --even             Output the 2n (even) records only
  -V, --shift-quality    Shift quality by '(-Q) - 33'
  -U, --upper            Convert all bases to uppercase
  -x, --lower-to-mask    Convert lowercase bases to the -n mask char
  -S, --squeeze          Strip white spaces out of sequences
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk seq -A reads.fastq > reads.fasta
  seqtk seq -C -r genome.fa > rc.fa
  seqtk seq -M mask.bed -n N genome.fa > masked.fa
  seqtk seq -R reads.fq > with_revcomp.fq
  seqtk seq -f 0.5 -s 7 reads.fq > sample.fq

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	// Open input with compression support
	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	// Open output with compression support
	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts := seqtk.DefaultSeqOptions()
	opts.RevComp = revComp
	opts.ForceFASTA = forceFASTA
	opts.DropComment = dropComment
	opts.Uppercase = upper
	opts.DropAmbig = dropAmbig
	opts.ShiftQual = shiftQual
	opts.MaskComplent = maskComplement
	opts.BothStrands = bothStrands
	opts.OddOnly = oddOnly
	opts.EvenOnly = evenOnly
	opts.Squeeze = squeeze
	opts.LowerToMask = lowerToMask
	opts.LineLen = lineLen
	opts.MinLen = minLen
	opts.QualThres = qualThres
	opts.MaxQual = maxQual
	opts.QualShift = qualShift
	opts.MaskFile = maskFile
	opts.Seed = seed
	opts.Frac = frac
	fs.Visit(func(f *flag.Flag) {
		if f.Name == "f" || f.Name == "frac" {
			opts.FracSet = true
		}
	})
	if maskCharStr != "" {
		opts.MaskChar = maskCharStr[0]
	}
	// -F CHAR: upstream takes the first byte of the argument (fake_qual = *optarg).
	if fakeQualStr != "" {
		opts.FakeQual = int(fakeQualStr[0])
	}

	if err := seqtk.SeqRun(input, out, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func subseqCommand() {
	fs := flag.NewFlagSet("subseq", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string
	var lineLen int
	var tab, strand bool
	fs.BoolVar(&tab, "t", false, "Tabular output")
	fs.BoolVar(&strand, "s", false, "Respect BED strand")

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout)")
	cliflag.IntVar(fs, &lineLen, "l", "line-length", 0, "Wrap output sequence lines at INT characters (0 = no wrap)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk subseq [options] <in.fa> <name.list | reg.bed>

Extract subsequences from a FASTA/FASTQ file given a list of sequence names or a
BED file of regions. The second argument's format is auto-detected: if its first
non-comment line splits into at least three whitespace/tab fields whose second
and third fields are integers it is treated as BED, otherwise as a name list.
Output is always FASTA.

Arguments:
  <in.fa>    Input FASTA/FASTQ file (use '-' for stdin, supports .gz and .bz2)
  <name.list | reg.bed>
             Either one sequence name per line, or a BED file
             (chrom<TAB>start<TAB>end; 0-based half-open; extra columns ignored).
             For each BED region a record named "chrom:start+1-end" is emitted.

Options:
  -l, --line-length INT  Wrap output sequence lines at INT characters (0 = no wrap)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk subseq genome.fa names.txt > selected.fa
  seqtk subseq genome.fa regions.bed > regions.fa
  cat reads.fq.gz | seqtk subseq - names.txt > selected.fa

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)
	specFile := fs.Arg(1)

	// Open input with compression support.
	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	// Open the name list / BED file with compression support.
	spec, err := seqtk.OpenInput(specFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening region/name file: %v\n", err)
		os.Exit(1)
	}
	defer spec.Close()

	// Open output with compression support.
	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.SubseqOptions(input, spec, out, lineLen, tab, strand); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func sampleCommand() {
	fs := flag.NewFlagSet("sample", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string
	var seed int64
	var twoPass bool

	cliflag.Int64Var(fs, &seed, "s", "seed", 11, "RNG seed [11]")
	cliflag.BoolVar(fs, &twoPass, "2", "two-pass", false, "2-pass mode: slower but much lower memory")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk sample [-2] [-s seed=11] <input> <frac>|<number>

Subsample sequences with upstream seqtk's seeded reservoir sampler. A
<frac> below 1 samples each record with that probability; a value of 1 or
greater is rounded to a record count and that many records are drawn.

Arguments:
  <input>           Input FASTA/FASTQ file (use '-' for stdin, supports .gz)
  <frac>|<number>   Fraction in [0,1) or an integer record count

Options:
  -s, --seed INT         RNG seed [11]
  -2, --two-pass         2-pass mode: slower but much lower memory (count only)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Example:
  seqtk sample -s100 reads.fastq 0.1 > sample.fastq
  seqtk sample -s100 reads.fastq 1000 > sample.fastq
  seqtk sample -2 -s100 reads.fastq 1000 > sample.fastq

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)
	var frac float64
	if _, err := fmt.Sscanf(fs.Arg(1), "%f", &frac); err != nil {
		fmt.Fprintf(os.Stderr, "Invalid fraction/number: %v\n", err)
		os.Exit(1)
	}

	// Open output with compression support
	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	// Match upstream: frac >= 1.0 means "draw this many records"; otherwise
	// it is a per-record sampling fraction.
	if frac >= 1.0 {
		num := uint64(frac + 0.499)
		if twoPass && inputFile == "-" {
			fmt.Fprintln(os.Stderr, seqtk.ErrTwoPassStdin)
			os.Exit(1)
		}
		input, err := seqtk.OpenInput(inputFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
			os.Exit(1)
		}
		defer input.Close()
		reopen := func() (io.ReadCloser, error) { return seqtk.OpenInput(inputFile) }
		if err := seqtk.SampleN(input, out, num, seed, twoPass, reopen); err != nil {
			fmt.Fprintf(os.Stderr, "Error: %v\n", err)
			os.Exit(1)
		}
		return
	}

	if twoPass {
		fmt.Fprintf(os.Stderr, "[W::sample] when sampling a fraction, option -2 is ignored.\n")
	}
	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()
	if err := seqtk.SampleFraction(input, out, frac, seed); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func trimfqCommand() {
	fs := flag.NewFlagSet("trimfq", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var errorRate float64
	var minLen, left, right, fixedLen int
	var output string

	opts := seqtk.DefaultTrimFQOptions()
	cliflag.Float64Var(fs, &errorRate, "q", "error-rate", opts.ErrorRate, "Error-rate threshold (disabled by -b/-e/-L)")
	cliflag.IntVar(fs, &minLen, "l", "min-len", opts.MinLen, "Maximally trim down to INT bp (Mott path)")
	cliflag.IntVar(fs, &left, "b", "trim-left", 0, "Trim INT bp from the left (non-zero disables -q/-l)")
	cliflag.IntVar(fs, &right, "e", "trim-right", 0, "Trim INT bp from the right (non-zero disables -q/-l)")
	cliflag.IntVar(fs, &fixedLen, "L", "fixed-len", 0, "Retain at most INT bp from the 5'-end (non-zero disables -q/-l)")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk trimfq [options] <input>

Trim FASTQ using the modified Mott algorithm (a faithful port of upstream
"seqtk trimfq"). With -b/-e/-L the Mott path is disabled and reads are
trimmed by fixed offsets instead.

Arguments:
  <input>    Input FASTQ file (use '-' for stdin, supports .gz and .bz2)

Options:
  -q, --error-rate FLOAT Error-rate threshold (disabled by -b/-e/-L) [%.2f]
  -l, --min-len INT      Maximally trim down to INT bp (disabled by -b/-e) [%d]
  -b, --trim-left INT    Trim INT bp from the left (non-zero disables -q/-l) [0]
  -e, --trim-right INT   Trim INT bp from the right (non-zero disables -q/-l) [0]
  -L, --fixed-len INT    Retain at most INT bp from the 5'-end (non-zero disables -q/-l) [0]
  -o, --output FILE      Output file (default: stdout, supports .gz)

`, opts.ErrorRate, opts.MinLen)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	// Open input with compression support
	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	// Open output with compression support
	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts.ErrorRate = errorRate
	opts.MinLen = minLen
	opts.Left = left
	opts.Right = right
	// Upstream's -L default is -1 (off); the CLI uses 0 as "not set".
	if fixedLen > 0 {
		opts.FixedLen = fixedLen
	} else {
		opts.FixedLen = -1
	}

	if err := seqtk.TrimFQ(input, out, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func fq2faCommand() {
	fs := flag.NewFlagSet("fq2fa", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var phred64 bool
	var output string

	cliflag.BoolVar(fs, &phred64, "6", "phred64", false, "Use Phred+64 quality encoding (default: Phred+33)")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk fq2fa [options] <input>

Convert FASTQ to FASTA.

Arguments:
  <input>    Input FASTQ file (use '-' for stdin, supports .gz and .bz2)

Options:
  -6, --phred64          Use Phred+64 quality encoding (default: Phred+33)
  -o, --output FILE      Output file (default: stdout, supports .gz)

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	// Open input with compression support
	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	// Open output with compression support
	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	encoding := fastq.Phred33
	if phred64 {
		encoding = fastq.Phred64
	}

	if err := seqtk.ConvertFastqToFasta(input, out, encoding); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func mergePECommand() {
	fs := flag.NewFlagSet("mergepe", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk mergepe [options] <in1> <in2>

Interleave two paired-end FASTA/FASTQ files, writing
read1[0], read2[0], read1[1], read2[1], ... to the output stream.

Both inputs must have the same format and the same number of records;
if the counts differ, an error identifying the shorter input and the
pair index where the mismatch was detected is returned.

Arguments:
  <in1>      First mate file (use '-' for stdin, supports .gz)
  <in2>      Second mate file (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk mergepe r1.fq r2.fq > interleaved.fq
  seqtk mergepe r1.fa.gz r2.fa.gz -o pairs.fa.gz
  zcat r1.fq.gz | seqtk mergepe - r2.fq > interleaved.fq

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	in1Name := fs.Arg(0)
	in2Name := fs.Arg(1)

	if in1Name == "-" && in2Name == "-" {
		fmt.Fprintf(os.Stderr, "Error: both inputs cannot be stdin ('-')\n")
		os.Exit(1)
	}

	in1, err := seqtk.OpenInput(in1Name)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening %s: %v\n", in1Name, err)
		os.Exit(1)
	}
	defer in1.Close()

	in2, err := seqtk.OpenInput(in2Name)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening %s: %v\n", in2Name, err)
		os.Exit(1)
	}
	defer in2.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.MergePE(in1, in2, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func cutNCommand() {
	fs := flag.NewFlagSet("cutN", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var minN int
	var penalty int
	var gaps bool
	var output string

	// -1 sentinel so we can detect "not provided" — required flag with no default.
	cliflag.IntVar(fs, &minN, "n", "min-n", -1, "Minimum N-run length to cut at (required)")
	cliflag.IntVar(fs, &penalty, "p", "penalty", 10, "Penalty for a non-N base when bridging an N tract")
	cliflag.BoolVar(fs, &gaps, "g", "gaps", false, "Print gaps only (no sequence): name<TAB>start0<TAB>end")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk cutN -n INT [options] <input>

Cut sequences at runs of 'N' or 'n' of length >= -n, writing the
resulting fragments as new FASTA records named "<orig-name>:<start>-<end>"
where coordinates are 1-based inclusive (start = position of first
retained base, end = position of last retained base).

Records with no qualifying N-run are emitted unchanged with their
original name. All-N sequences (or those with only leading/trailing
N-runs) produce no output for that record.

Output is always FASTA. Input may be FASTA or FASTQ (auto-detected).

Arguments:
  <input>    Input FASTA/FASTQ file (use '-' for stdin, supports .gz)

Options:
  -n, --min-n INT        Minimum N tract length to cut at (required)
  -p, --penalty INT      Penalty for a non-N base when bridging an N tract [10]
  -g, --gaps             Print gaps only, no sequence
                         (name<TAB>start0<TAB>end; 0-based half-open)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk cutN -n 10 genome.fa > fragments.fa
  seqtk cutN -n 1 -g genome.fa > gaps.bed

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if minN < 1 {
		fmt.Fprintf(os.Stderr, "Error: -n/--min-n is required and must be >= 1\n")
		fs.Usage()
		os.Exit(1)
	}

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts := seqtk.CutNOptions{MinN: minN, Penalty: penalty, GapOnly: gaps}

	if err := seqtk.CutN(input, out, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func compCommand() {
	fs := flag.NewFlagSet("comp", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var phred64, summary bool
	var regionFile string
	var upperOnly bool
	fs.BoolVar(&upperOnly, "u", false, "Count uppercase bases only")

	cliflag.BoolVar(fs, &phred64, "6", "phred64", false, "Use Phred+64 quality encoding for FASTQ (default: Phred+33)")
	cliflag.BoolVar(fs, &summary, "", "summary", false, "Emit summary statistics (legacy) instead of upstream per-record output")
	cliflag.StringVar(fs, &regionFile, "r", "region", "", "Restrict composition to regions in a BED or name-list FILE")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk comp [options] <input>

Get per-record nucleotide composition (upstream "seqtk comp" output):
one tab-separated row per input record with the columns:

    name\tlen\t#A\t#C\t#G\t#T\t#2\t#3\t#4\t#CpG\t#tv\t#ts\t#CpG-ts

With -r, only records named in FILE are reported and each listed region
yields one row whose leading columns are "name\tbeg\tend" (the region
bounds) rather than "name\tlen", matching upstream "seqtk comp -r".

Arguments:
  <input>    Input file (use '-' for stdin, supports .gz and .bz2)

Options:
  -6, --phred64          Use Phred+64 quality encoding for FASTQ (default: Phred+33)
  -r, --region FILE      Restrict composition to regions in a BED or name-list FILE
      --summary          Emit summary statistics instead of upstream-format
                         per-record rows (legacy behaviour from before the
                         2026-05-14 parity audit).

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	// Detect file type
	var isFastq bool
	var err error
	if inputFile != "-" {
		isFastq, err = seqtk.GetFileType(inputFile)
		if err != nil {
			fmt.Fprintf(os.Stderr, "Error detecting file type: %v\n", err)
			os.Exit(1)
		}
	} else {
		isFastq = true // Default to FASTQ for stdin
	}

	// Open input with compression support
	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	if !summary {
		// Upstream-compatible per-record output (the default).
		var regions *seqtk.RegionSet
		if regionFile != "" {
			regions, err = seqtk.ReadRegionFile(regionFile)
			if err != nil {
				fmt.Fprintf(os.Stderr, "Error reading region file: %v\n", err)
				os.Exit(1)
			}
		}
		if err := seqtk.CompFiltered(input, os.Stdout, regions, upperOnly); err != nil {
			fmt.Fprintf(os.Stderr, "Error: %v\n", err)
			os.Exit(1)
		}
		return
	}

	// --summary: legacy aggregate stats; still useful for quick eyeballing.
	var stats *seqtk.Stats
	if isFastq {
		encoding := fastq.Phred33
		if phred64 {
			encoding = fastq.Phred64
		}
		stats, err = seqtk.CalculateFastqStats(input, encoding)
	} else {
		stats, err = seqtk.CalculateFastaStats(input)
	}

	if err != nil {
		fmt.Fprintf(os.Stderr, "Error calculating statistics: %v\n", err)
		os.Exit(1)
	}

	fmt.Printf("Number of sequences: %d\n", stats.NumSequences)
	fmt.Printf("Total bases: %d\n", stats.TotalBases)
	fmt.Printf("Min length: %d\n", stats.MinLength)
	fmt.Printf("Max length: %d\n", stats.MaxLength)
	fmt.Printf("Average length: %.2f\n", stats.AvgLength)
	fmt.Printf("GC content: %.2f%%\n", stats.GCContent)
	if isFastq {
		fmt.Printf("Average quality: %.2f\n", stats.AvgQuality)
	}
}

func mutfaCommand() {
	fs := flag.NewFlagSet("mutfa", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk mutfa [options] <in.fa> <mutfile>

Apply point mutations to a FASTA file. <mutfile> is a TSV with at least
three whitespace/tab-separated columns per line:

  chrom    pos(1-based)    base

For compatibility with upstream seqtk's four-column format
  chrom    pos    ref    alt
the new base is taken from column 4 when there are four or more columns.
Lines starting with '#' and blank lines are ignored.

Output is FASTA written to stdout, preserving the line-width layout of the
input. Mutations are applied on the forward strand. Names from the mutation
file that are not present in the input, and positions past the end of their
sequence, produce a warning on stderr and are skipped.

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)
  <mutfile>  TSV mutation list (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk mutfa ref.fa muts.tsv > mutated.fa
  seqtk mutfa ref.fa.gz muts.tsv -o mutated.fa.gz

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)
	mutFile := fs.Arg(1)

	if inputFile == "-" && mutFile == "-" {
		fmt.Fprintf(os.Stderr, "Error: both inputs cannot be stdin ('-')\n")
		os.Exit(1)
	}

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	mut, err := seqtk.OpenInput(mutFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening mutation file: %v\n", err)
		os.Exit(1)
	}
	defer mut.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Mutfa(input, mut, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func randbaseCommand() {
	fs := flag.NewFlagSet("randbase", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string
	var seed int64

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")
	// Negative sentinel means "no -s provided"; without -s we use the
	// upstream-faithful drand48 path (default seed), matching `seqtk randbase`
	// byte-for-byte. A non-negative -s selects the seeded math/rand extension.
	cliflag.Int64Var(fs, &seed, "s", "seed", -1, "Random seed (extension; default: upstream drand48, no seed)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk randbase [options] <in.fa>

Replace every two-base IUPAC ambiguity code (R/Y/S/W/K/M) in the input
FASTA with one of the two bases it represents, chosen at random. Case is
preserved (e.g. 'r' becomes 'a' or 'g'). Three- and four-base codes
(B/D/H/V/N) are left unchanged, exactly as upstream seqtk does. The
two-base IUPAC table used is:

  R -> A,G    Y -> C,T    S -> G,C    W -> A,T    K -> G,T    M -> A,C

By default (no -s) the output is byte-for-byte identical to upstream
`+"`seqtk randbase`"+`: it uses the same drand48 generator (the comment is
dropped and the sequence is wrapped at 60 columns). Passing -s INT is a
non-upstream extension that uses a seedable generator instead.

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -s, --seed INT         Seedable RNG (extension; default: upstream drand48)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk randbase ambig.fa > resolved.fa          # upstream-identical
  seqtk randbase -s 42 ambig.fa > resolved.fa    # reproducible (extension)
  seqtk randbase ambig.fa.gz -o resolved.fa.gz

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if seed < 0 {
		// No -s: use the upstream-faithful drand48 path for byte parity.
		if err := seqtk.RandbaseUpstream(input, out); err != nil {
			fmt.Fprintf(os.Stderr, "Error: %v\n", err)
			os.Exit(1)
		}
		return
	}

	if err := seqtk.Randbase(input, out, seed); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func hpcCommand() {
	fs := flag.NewFlagSet("hpc", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk hpc [options] <in.fa>

Homopolymer-compress sequences: collapse every maximal run of identical
bases to a single base. Sequence names are preserved; the compressed
sequence is written on a single line with no wrapping, matching upstream
seqtk hpc.

Input may be FASTA or FASTQ (auto-detected via the first non-whitespace
byte: '>' => FASTA, '@' => FASTQ). Output is always FASTA.

Arguments:
  <in.fa>    Input FASTA/FASTQ file (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk hpc reads.fa > collapsed.fa
  seqtk hpc reads.fq.gz -o collapsed.fa.gz

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.HPC(input, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

// hrunCommand wires `seqtk hrun`. Upstream surface (seqtk.c:1174-1204) is
// positional only: `<in.fa> [minLen]`. We expose the minimum-run knob as
// `-l/--min-len` for project-wide consistency AND still accept the
// upstream positional form (a second non-flag argument overrides -l).
func hrunCommand() {
	fs := flag.NewFlagSet("hrun", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var minLen int
	var output string

	cliflag.IntVar(fs, &minLen, "l", "min-len", seqtk.DefaultHrunMinLen, "Minimum homopolymer-run length to report")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk hrun [options] <in.fa> [minLen]

Find homopolymer runs in a FASTA file. A "run" is a maximal stretch of
byte-identical characters (upstream does not case-fold). For every run of
length >= -l a BED4 record is written to stdout:

  chrom\tstart\tend\tbase (0-based half-open).

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)
  [minLen]   Optional positional override of --min-len (upstream form;
             when present, takes precedence over -l)

Options:
  -l, --min-len INT      Minimum run length to report (default: %d)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk hrun genome.fa > runs.bed
  seqtk hrun -l 10 genome.fa > long_runs.bed
  seqtk hrun genome.fa 4               # upstream positional form
  zcat genome.fa.gz | seqtk hrun - 6

`, seqtk.DefaultHrunMinLen)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)
	// Upstream's positional form: `seqtk hrun <in.fa> <minLen>`. When a
	// second positional argument is supplied it overrides -l. We accept
	// it for parity with the upstream command line.
	if fs.NArg() >= 2 {
		var parsed int
		if _, err := fmt.Sscanf(fs.Arg(1), "%d", &parsed); err != nil {
			fmt.Fprintf(os.Stderr, "Error: invalid positional minLen %q: %v\n", fs.Arg(1), err)
			os.Exit(1)
		}
		minLen = parsed
	}

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Hrun(input, out, seqtk.HrunOptions{MinLen: minLen}); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

// listhetCommand wires `seqtk listhet`. Upstream surface
// (seqtk.c:1004-1029) is positional only: `<in.fa>`. The only flag here
// is the project-wide `-o/--output` convenience.
func listhetCommand() {
	fs := flag.NewFlagSet("listhet", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk listhet [options] <in.fa>

List heterozygous IUPAC sites from a FASTA file. For every byte whose
IUPAC popcount is exactly 2 (R, Y, S, W, K, M and their lowercase
counterparts) one TSV row is written to stdout:

  name\tpos1based\tbyte

The byte is emitted in its original case. 3-/4-base ambiguity codes
(B, D, H, V, N, X) and unambiguous bases (A, C, G, T) are skipped.

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk listhet genome.fa > hets.tsv
  zcat genome.fa.gz | seqtk listhet - > hets.tsv

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.ListHet(input, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func gapCommand() {
	fs := flag.NewFlagSet("gap", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var minSize int
	var output string

	cliflag.IntVar(fs, &minSize, "l", "min-size", seqtk.DefaultGapMinSize, "Minimum gap-run length to report")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk gap [options] <in.fa>

Find gap regions in a FASTA file. A "gap" is a maximal run of bytes that are
not A, C, G or T (case-insensitive) — i.e. N's, IUPAC ambiguity codes and any
other non-ACGT byte all count. For every gap of length >= -l a BED3 record is
written to stdout: chrom\tstart\tend (0-based half-open).

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -l, --min-size INT     Minimum gap-run length to report (default: %d)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk gap genome.fa > gaps.bed
  seqtk gap -l 10 genome.fa > short_gaps.bed
  zcat genome.fa.gz | seqtk gap - > gaps.bed

`, seqtk.DefaultGapMinSize)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Gap(input, out, seqtk.GapOptions{MinSize: minSize}); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func gcCommand() {
	fs := flag.NewFlagSet("gc", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var minLen int
	var minFrac, xDropoff float64
	var isAT bool
	var output string

	cliflag.IntVar(fs, &minLen, "l", "min-length", seqtk.DefaultGCMinLength, "Minimum region length to report")
	cliflag.Float64Var(fs, &minFrac, "f", "min-frac", seqtk.DefaultGCMinFrac, "Min GC fraction (or AT fraction with -w)")
	cliflag.Float64Var(fs, &xDropoff, "x", "x-dropoff", seqtk.DefaultGCXDropoff, "X-dropoff threshold")
	cliflag.BoolVar(fs, &isAT, "w", "at", false, "Identify high-AT regions instead of high-GC")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk gc [options] <in.fa>

Find GC-rich (or, with -w, AT-rich) regions in a FASTA file using upstream
seqtk's X-dropoff scoring algorithm. Every "hit" base contributes
+(1-f)/f to a running score, every non-hit contributes -1, and a region is
emitted whenever the score drops below zero or X below its running maximum,
provided the region is at least -l bases long.

Output is BED4 (0-based half-open): chrom\tstart\tend\thits, where hits is
the number of GC (or AT) positions in [start, end).

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -w, --at               Identify high-AT regions instead of high-GC
  -f, --min-frac FLOAT   Min GC fraction (or AT fraction with -w) [%.2f]
  -l, --min-length INT   Min region length to output [%d]
  -x, --x-dropoff FLOAT  X-dropoff threshold [%.1f]
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk gc genome.fa > gc_rich.bed
  seqtk gc -f 0.75 -l 100 genome.fa > strong_gc.bed
  seqtk gc -w -f 0.7 genome.fa > at_rich.bed

`, seqtk.DefaultGCMinFrac, seqtk.DefaultGCMinLength, seqtk.DefaultGCXDropoff)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts := seqtk.GCOptions{
		MinLength: minLen,
		MinFrac:   minFrac,
		XDropoff:  xDropoff,
		IsAT:      isAT,
	}
	if err := seqtk.GC(input, out, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func dropseCommand() {
	fs := flag.NewFlagSet("dropse", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk dropse [options] <in.fq>

Drop unpaired (singleton) reads from an interleaved FASTA/FASTQ stream.
Two adjacent records are considered mates if their names are identical
after stripping a trailing "/<digit>" (e.g. "/1" or "/2"); any record
whose immediate neighbour does not match this rule is silently dropped,
matching upstream "seqtk dropse" byte-for-byte.

Upstream surface (verified against reference_code/seqtk v1.5-r133):
the subcommand takes no flags, only a single positional input. The
"-o/--output FILE" option here is a Go-port convenience covered by
the project's CLI conventions (it does not alter parity).

Arguments:
  <in.fq>    Interleaved input (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk dropse interleaved.fq > paired.fq
  cat reads.fq.gz | seqtk dropse - > paired.fq

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Dropse(input, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func renameCommand() {
	fs := flag.NewFlagSet("rename", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk rename <in.fq> [prefix]

Rename FASTA/FASTQ records to "<prefix><N>" where N is a 1-based counter
that advances per "fragment". Two adjacent records sharing a name modulo
a trailing "/<digit>" suffix are treated as a pair and share the same N
(mirroring upstream "seqtk rename" byte-for-byte). The prefix is
optional; when omitted, names are bare integers ("1", "2", ...).

Comments in the original header (anything past the first whitespace
following the name) are preserved verbatim after the new name.

Output format mirrors the input (FASTA -> FASTA, FASTQ -> FASTQ);
sequence and quality are emitted on a single un-wrapped line, matching
upstream stk_printseq_renamed(..., line_len=0).

Upstream surface (verified against reference_code/seqtk v1.5-r133): the
subcommand takes no flags and accepts only the positional arguments
<in.fa> and an optional <prefix>. The "-o/--output FILE" option here is
the project-wide Go-port convenience; it does not affect parity.

Arguments:
  <in.fq>    Input FASTA/FASTQ (use '-' for stdin, supports .gz)
  [prefix]   Optional name prefix (default: empty, so names are
             bare integers)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk rename reads.fq SAMPLE_ > renamed.fq
  seqtk rename contigs.fa > numbered.fa

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)
	prefix := ""
	if fs.NArg() > 1 {
		prefix = fs.Arg(1)
	}

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Rename(input, out, prefix); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func splitCommand() {
	fs := flag.NewFlagSet("split", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var n, lineLen int

	cliflag.IntVar(fs, &n, "n", "num", seqtk.DefaultSplitN, "Number of output files")
	cliflag.IntVar(fs, &lineLen, "l", "line-length", 0, "Sequence/quality line length (0 = no wrap)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk split [options] <prefix> <in.fa>

Round-robin every record from <in.fa> across N output files named
"<prefix>.<5-digit 1-based>.fa" (note the literal ".fa" suffix --
upstream uses it even for FASTQ input). The first record goes to
<prefix>.00001.fa, the second to <prefix>.00002.fa, ..., the (N+1)-th
wraps to <prefix>.00001.fa, and so on.

Within each output file the input format is preserved (FASTA stays
FASTA, FASTQ stays FASTQ). With "-l INT" sequence (and FASTQ quality)
lines are wrapped at INT characters; the upstream default of 0 keeps
each sequence/quality on a single line.

Output files are written uncompressed even when their name ends in
".fa", matching upstream byte-for-byte.

Upstream surface (verified against reference_code/seqtk v1.5-r133):
flags -n INT (default %d) and -l INT (default 0). Positional arguments
are <prefix> followed by <in.fa>.

Arguments:
  <prefix>   Output file-name prefix (e.g. "part")
  <in.fa>    Input FASTA/FASTQ file (use '-' for stdin, supports .gz)

Options:
  -n, --num INT          Number of output files [%d]
  -l, --line-length INT  Sequence/quality line length (0 = no wrap)

Examples:
  seqtk split -n 4 part reads.fq      # writes part.00001.fa .. part.00004.fa
  seqtk split -n 8 -l 60 chunk genome.fa

`, seqtk.DefaultSplitN, seqtk.DefaultSplitN)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	prefix := fs.Arg(0)
	inputFile := fs.Arg(1)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	opts := seqtk.SplitOptions{N: n, LineLen: lineLen, Prefix: prefix}
	if err := seqtk.Split(input, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func sizeCommand() {
	fs := flag.NewFlagSet("size", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk size <in.fq>

Print one tab-separated line on stdout with the total number of records
and the total number of bases across the input:

    <num_records>\t<total_bases>\n

Matches upstream "seqtk size" byte-for-byte (verified against
reference_code/seqtk v1.5-r133).

Upstream surface: the subcommand takes no flags. The "-o/--output FILE"
option here is the project-wide Go-port convenience.

Arguments:
  <in.fq>    Input FASTA/FASTQ file (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk size genome.fa
  seqtk size reads.fq.gz

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Size(input, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func famaskCommand() {
	fs := flag.NewFlagSet("famask", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk famask <src.fa> <mask.fa>

Apply a FASTA-format mask to a source FASTA, byte-for-byte:

  mask byte == 'X'   keep the source base unchanged
  mask byte == 'x'   lowercase the source base (soft-mask)
  any other byte     overwrite the source base with the mask byte

Records are paired by stream order; name mismatches and length
mismatches print a warning to stderr (matching upstream) and the
shorter length is used. Output is FASTA wrapped at 60 bases per line,
matching upstream "seqtk famask" byte-for-byte.

Upstream surface (verified against reference_code/seqtk/seqtk.c v1.5-r133
line 872, getopt("")) — the subcommand takes NO flags whatsoever, only
the two positional inputs. The "-o/--output FILE" option here is the
project-wide Go-port convenience and does not affect parity.

Arguments:
  <src.fa>   Source FASTA (use '-' for stdin, supports .gz)
  <mask.fa>  Mask FASTA  (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk famask genome.fa repeats.fa > masked.fa
  seqtk famask src.fa.gz mask.fa.gz -o out.fa.gz

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	srcFile := fs.Arg(0)
	maskFile := fs.Arg(1)

	if srcFile == "-" && maskFile == "-" {
		fmt.Fprintf(os.Stderr, "Error: both inputs cannot be stdin ('-')\n")
		os.Exit(1)
	}

	src, err := seqtk.OpenInput(srcFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening source FASTA: %v\n", err)
		os.Exit(1)
	}
	defer src.Close()

	mask, err := seqtk.OpenInput(maskFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening mask FASTA: %v\n", err)
		os.Exit(1)
	}
	defer mask.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Famask(src, mask, out); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func mergefaCommand() {
	fs := flag.NewFlagSet("mergefa", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, false)
	var quality int
	var intersect, haploid, mask, randhet bool
	var output string

	cliflag.IntVar(fs, &quality, "q", "quality", 0, "Quality threshold (PHRED+33; lowercase below this)")
	cliflag.BoolVar(fs, &intersect, "i", "intersect", false, "Take intersection (c0 & c1)")
	cliflag.BoolVar(fs, &haploid, "h", "haploid", false, "Suppress hets in the input")
	cliflag.BoolVar(fs, &mask, "m", "mask", false, "Lowercase when one input is N")
	cliflag.BoolVar(fs, &randhet, "r", "rand-het", false, "Pick a random allele from het")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk mergefa [options] <in1.fa> <in2.fa>

Merge two FASTA (or FASTQ) inputs base-by-base. For every paired
position the two bases are looked up in upstream's seq_nt16 table and
combined into a single IUPAC code:

  default     OR the two codes (c0 | c1). Het pairs collapse to the
              matching IUPAC ambiguity code (e.g. A+G -> R, C+T -> Y).
  -i          intersect: c0 & c1 (no overlap -> 'x').
  -m          mask: like -i but lowercase whenever either side is N.
  -r          pick a random allele on hets (uses Go math/rand).
  -h          haploid: heterozygous merges are lowercased.

Output case encodes confidence: a base is uppercase only when both
inputs are uppercase (or in the OR-modes when either is). With FASTQ
input, bases whose PHRED+33 quality is below -q are lowercased before
merging.

A "[mergefa] (same,diff,hom-het,het-hom,het-het)=(...)" summary is
written to stderr after the last record, matching upstream
byte-for-byte.

Upstream surface (verified against reference_code/seqtk/seqtk.c v1.5-r133
line 767, getopt("himrq:")):
  -q INT   quality threshold [0]
  -i       take intersection
  -m       lowercase when one of the inputs is N
  -r       pick a random allele from het
  -h       suppress hets in the input

The "-o/--output FILE" option here is the project-wide Go-port
convenience and does not affect parity.

Arguments:
  <in1.fa>   First FASTA/FASTQ  (use '-' for stdin, supports .gz)
  <in2.fa>   Second FASTA/FASTQ (use '-' for stdin, supports .gz)

Examples:
  seqtk mergefa a.fa b.fa > merged.fa
  seqtk mergefa -i a.fa b.fa > intersect.fa
  seqtk mergefa -q 20 a.fq b.fq > merged.fa

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	if intersect && mask {
		fmt.Fprintf(os.Stderr, "Error: -i and -m cannot be applied at the same time\n")
		os.Exit(1)
	}

	in1Name := fs.Arg(0)
	in2Name := fs.Arg(1)

	if in1Name == "-" && in2Name == "-" {
		fmt.Fprintf(os.Stderr, "Error: both inputs cannot be stdin ('-')\n")
		os.Exit(1)
	}

	in1, err := seqtk.OpenInput(in1Name)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening %s: %v\n", in1Name, err)
		os.Exit(1)
	}
	defer in1.Close()

	in2, err := seqtk.OpenInput(in2Name)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening %s: %v\n", in2Name, err)
		os.Exit(1)
	}
	defer in2.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts := seqtk.MergefaOptions{
		Quality:   quality,
		Intersect: intersect,
		Haploid:   haploid,
		Mask:      mask,
		RandHet:   randhet,
	}
	if err := seqtk.Mergefa(in1, in2, out, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func fqchkCommand() {
	fs := flag.NewFlagSet("fqchk", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var qthres int
	var output string

	cliflag.IntVar(fs, &qthres, "q", "quality", seqtk.DefaultFqchkQThres, "Quality threshold for the %low/%high split (use 0 to dump full per-quality distribution)")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk fqchk [-q INT] <in.fq>

Per-position FASTQ base / quality summary, matching upstream
"seqtk fqchk" byte-for-byte. The output is a TSV:

  min_len: <min>; max_len: <max>; avg_len: <avg>; <K> distinct quality values
  POS\t#bases\t%%A\t%%C\t%%G\t%%T\t%%N\tavgQ\terrQ\t...
  ALL\t...
  1\t...
  2\t...
  ...

When -q is > 0 the per-row trailing columns are exactly two: %%low (quality
< qthres) and %%high. When -q is 0 the trailing columns are one %%Qk per
distinct observed quality value k. Quality is decoded as PHRED+33; values
outside [0, 93] are clamped.

Upstream surface (verified against reference_code/seqtk/seqtk.c v1.5-r133,
line 1879, getopt("q:")):

  -q INT   quality threshold [%d]; 0 prints the full per-quality distribution

The "-o/--output FILE" option here is the project-wide Go-port convenience
and does not affect parity.

Arguments:
  <in.fq>    Input FASTQ file (use '-' for stdin, supports .gz)

Options:
  -q, --quality INT      Quality threshold for the %%low/%%high split [%d]
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk fqchk reads.fq
  seqtk fqchk -q 30 reads.fq > qc.tsv
  zcat reads.fq.gz | seqtk fqchk -

`, seqtk.DefaultFqchkQThres, seqtk.DefaultFqchkQThres)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Fqchk(input, out, seqtk.FqchkOptions{QThres: qthres}); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func hetyCommand() {
	fs := flag.NewFlagSet("hety", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var winSize, nStart int
	var lowerMask bool
	var output string

	cliflag.IntVar(fs, &winSize, "w", "window", seqtk.DefaultHetyWinSize, "Window size (bp)")
	cliflag.IntVar(fs, &nStart, "t", "n-start", seqtk.DefaultHetyNStart, "Number of start positions in a window")
	cliflag.BoolVar(fs, &lowerMask, "m", "lower-mask", false, "Treat lowercase bases as masked (count as N)")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk hety [options] <in.fa>

Per-window heterozygosity scan over a FASTA file. For every non-overlapping
window (or window-step of size win_size / n_start) upstream emits one TSV
line on stdout:

  name\tstart\tend\t<het*win>\t<n_hom+n_het>\t<n_het>

where n_hom counts unambiguous ACGT bases and n_het counts the 2-base
IUPAC ambiguity codes R, Y, S, W, K, M. 3- and 4-base IUPAC codes
(B, D, H, V, N, X) are NOT counted. Windows whose hom+het total is zero
are silently dropped (matching upstream).

Upstream surface (verified against reference_code/seqtk/seqtk.c v1.5-r133,
line 584, getopt("w:t:m")):

  -w INT   window size [%d]
  -t INT   number of start positions in a window [%d]
  -m       treat lowercases as masked

The "-o/--output FILE" option here is the project-wide Go-port convenience
and does not affect parity.

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -w, --window INT       Window size in bp [%d]
  -t, --n-start INT      Number of start positions in a window [%d]
  -m, --lower-mask       Treat lowercase bases as masked (count as N)
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk hety -w 10000 genome.fa > het.bed
  seqtk hety -w 50000 -t 5 -m masked.fa
  zcat genome.fa.gz | seqtk hety -w 1000 -

`, seqtk.DefaultHetyWinSize, seqtk.DefaultHetyNStart, seqtk.DefaultHetyWinSize, seqtk.DefaultHetyNStart)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts := seqtk.HetyOptions{
		WinSize:     winSize,
		NStart:      nStart,
		IsLowerMask: lowerMask,
	}
	if err := seqtk.Hety(input, out, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func kfreqCommand() {
	fs := flag.NewFlagSet("kfreq", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var output string

	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk kfreq <kmer> <in.fa>

Per-record k-mer frequency scan. For every FASTA record, count
occurrences of <kmer> (and its reverse complement) plus all
Hamming-1 neighbours. One TSV row is emitted per record:

  name\tlen\t<strand>\t<neighbour-count>\t<exact-count>

where <strand> is '+' when the forward neighbour count strictly
exceeds the reverse neighbour count and '-' otherwise (matching
upstream: ties pick '-'). Matches "seqtk kfreq" byte-for-byte
(verified against reference_code/seqtk v1.5-r133, seqtk.c:1777).

Upstream surface: no flags — only the two positional arguments
<kmer> and <in.fa>. The k-mer must be non-empty and contain only
ACGT (upstream aborts via assert() on a non-ACGT byte; we return
a clean error). The "-o/--output FILE" option here is the
project-wide Go-port convenience and does not affect parity.

Arguments:
  <kmer>     Target k-mer (ACGT, case-insensitive; length 1..15)
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk kfreq AAGG genome.fa
  seqtk kfreq CCCTAA telomeres.fa
  zcat genome.fa.gz | seqtk kfreq ACGT -

`)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 2 {
		fs.Usage()
		os.Exit(1)
	}

	kmer := fs.Arg(0)
	inputFile := fs.Arg(1)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	if err := seqtk.Kfreq(input, out, seqtk.KfreqOptions{Kmer: kmer}); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}

func teloCommand() {
	fs := flag.NewFlagSet("telo", flag.ExitOnError)
	var hv subFlags
	hv.register(fs, true)
	var motif string
	var penalty, maxDrop, minScore int
	var showProfile bool
	var output string

	cliflag.StringVar(fs, &motif, "m", "motif", seqtk.DefaultTeloMotif, "Telomeric motif (ACGT; default CCCTAA)")
	cliflag.IntVar(fs, &penalty, "p", "penalty", seqtk.DefaultTeloPenalty, "Per-position penalty for a non-hit base")
	cliflag.IntVar(fs, &maxDrop, "d", "max-drop", seqtk.DefaultTeloMaxDrop, "Max score drop before the end-scan aborts")
	cliflag.IntVar(fs, &minScore, "s", "min-score", seqtk.DefaultTeloMinScore, "Min running max-score to emit an interval")
	cliflag.BoolVar(fs, &showProfile, "P", "profile", false, "Emit per-position scoring profile instead of BED intervals")
	cliflag.StringVar(fs, &output, "o", "output", "", "Output file (default: stdout, supports .gz)")

	fs.Usage = func() {
		fmt.Fprintf(os.Stderr, `Usage: seqtk telo [options] <in.fa>

Locate telomeric repeats at the 5' and 3' ends of every FASTA record
via the upstream X-dropoff banded scan. By default the motif is
CCCTAA (vertebrate telomere); the 3' scan checks the same motif on
the reverse strand. For each record the 5' scan walks left-to-right
scoring +1 per motif-rotation hit and -p per miss; the maximum
running score in [0, max_drop] is tracked, and if it reaches
-s min_score a BED row is emitted:

  <name>\t0\t<5' end pos>\t<seq len>            (5' hit)
  <name>\t<3' start pos>\t<seq len>\t<seq len>  (3' hit)

With -P, instead of BED rows the per-position profile is printed
(one P-row per i for the 5' scan, one Q-row per i for the 3' scan).

After processing all records a summary <sum_telo>\t<sum_input> line
is written to stderr (NOT stdout) — same split as upstream.

Matches "seqtk telo" byte-for-byte (verified against
reference_code/seqtk v1.5-r133, seqtk.c:1969).

Upstream surface (verified against reference_code/seqtk/seqtk.c v1.5,
line 1978, getopt("m:p:d:s:P")):

  -m STR   motif [%s]
  -p INT   per-position penalty [%d]
  -d INT   max score drop [%d]
  -s INT   min score [%d]
  -P       print per-position scoring profile

The "-o/--output FILE" option here is the project-wide Go-port
convenience and does not affect parity.

Arguments:
  <in.fa>    Input FASTA file (use '-' for stdin, supports .gz)

Options:
  -m, --motif STR        Telomeric motif (ACGT) [%s]
  -p, --penalty INT      Per-position penalty for a miss [%d]
  -d, --max-drop INT     Max score drop before abort [%d]
  -s, --min-score INT    Min score to emit an interval [%d]
  -P, --profile          Print per-position scoring profile instead of BED
  -o, --output FILE      Output file (default: stdout, supports .gz)

Examples:
  seqtk telo genome.fa > telo.bed
  seqtk telo -m TTAGGG -s 200 chromosomes.fa
  seqtk telo -P -s 0 small.fa | head

`,
			seqtk.DefaultTeloMotif, seqtk.DefaultTeloPenalty, seqtk.DefaultTeloMaxDrop, seqtk.DefaultTeloMinScore,
			seqtk.DefaultTeloMotif, seqtk.DefaultTeloPenalty, seqtk.DefaultTeloMaxDrop, seqtk.DefaultTeloMinScore)
	}

	if err := cliflag.Parse(fs, os.Args[2:]); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}

	hv.handle(fs)

	if fs.NArg() < 1 {
		fs.Usage()
		os.Exit(1)
	}

	inputFile := fs.Arg(0)

	input, err := seqtk.OpenInput(inputFile)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error opening input file: %v\n", err)
		os.Exit(1)
	}
	defer input.Close()

	out, err := seqtk.OpenOutput(output)
	if err != nil {
		fmt.Fprintf(os.Stderr, "Error creating output file: %v\n", err)
		os.Exit(1)
	}
	defer out.Close()

	opts := seqtk.TeloOptions{
		Motif:       motif,
		Penalty:     penalty,
		MaxDrop:     maxDrop,
		MinScore:    minScore,
		ShowProfile: showProfile,
	}
	if err := seqtk.Telo(input, out, os.Stderr, opts); err != nil {
		fmt.Fprintf(os.Stderr, "Error: %v\n", err)
		os.Exit(1)
	}
}
