package matrix

import "strings"

// Register related switches together where one enables or changes another.
// Each line describes a single argv with no shell quoting or evaluation.
func init() {
	for _, spec := range []struct {
		tool  string
		input InputKind
		mode  CompareMode
		lines string
	}{
		{"samtools", InputBAM, ByteExact, `
flagstat tsv -O tsv {bam}
flagstat threaded --output-fmt json --threads 2 {bam}
view tag_filter -c -d RG:rg1 -q 20 {bam}
view tags_long --remove-tag RG,NM --min-qlen 50 --min-MQ 25 {bam} chr3:1-2000
flagstat json -O json {bam}
idxstats threads -@ 2 {bam}
quickcheck quiet -q -v {bam}
coverage thresholds -H -q 30 -Q 20 -r chr2:50-5000 {bam}
stats filter -F 16 {bam}
calmd equal -e {bam} {fasta}
phase quality -Q 20 -q 20 {bam}
depth deletion -H -J -s -q 15 -Q 25 -r chr1:1-5000 {bam}
depth flags -G 16 -l 30 -r chr2:1-2000 {bam}
view tags -h -x RG -q 25 {bam} chr1:1-3000
view length -c -m 100 -r rg1 {bam}
view exclude -c --exclude-flags 16 --min-MQ 30 {bam}
mpileup region -B -q 25 -Q 15 -d 100 -r chr2:10-5000 {bam}
mpileup extra -A -s -O -r chr3:100-900 {bam}
consensus simple -m simple -q -d 2 -l 50 -r chr3:10-5000 {bam}
consensus depth -a -f fasta -r chr4:20-1000 {bam}
targetcut quality -Q 15 -f {fasta} {bam}
fastq tags -t -T NM -F 16 {bam_namesorted}
fastq original -O -N -f 16 {bam_namesorted}
tview position -d T -p chr2:200 -w 65 {bam} {fasta}
`},
		{"samtools", InputBAM, BAMDecoded, `
fixmate mate -m -p {bam_namesorted} -
markdup remove -r -c {bam} -
`},
		{"samtools", InputFASTA, ByteExact, `
dict species -s human -a assembly -H {fasta}
faidx reverse -i -n 20 {fasta} chr2:21-150 chr3:30-111
`},
		{"samtools", InputFASTQ, BAMDecoded, `
import names -N -R rg1 {fastq}
`},
		{"bcftools", InputVCFMulti, ByteExact, `
view alleles -H -m 2 -M 2 -v snps -f PASS {vcf_multi}
view subset -H -I -s sample2,sample1 -r chr1:1-5000 {vcf_multi}
view phased -H -p -v snps {vcf_phased_plain}
view exclude_phased --no-header --exclude-phased --min-alleles 2 --max-alleles 2 {vcf_multi}
view negative_gt --no-header --genotype ^miss --apply-filters PASS {vcf_multi}
query sample_subset --samples sample1,sample10 --format %CHROM:%POS[\t%GT]\n --regions chr1:10-7000 {vcf_multi}
view genotype -H -g het -f PASS {vcf_multi}
view long --no-header --drop-genotypes --regions chr2:100-6000 {vcf_multi}
query sites -s sample2,sample3 -r chr2:1000-6000 -f %CHROM:%POS[\t%GT]\n {vcf_multi}
query header -H -t chr1 -f %CHROM\t%POS\n {vcf_multi}
query undefined -u -f %CHROM\t%INFO/ABSENT\n {vcf_multi}
stats sample -s sample1 {vcf_multi}
stats region -r chr3 {vcf_multi}
head records -n 5 {vcf_multi}
gtcheck samples -s qry:sample1,sample2 {vcf_multi}
roh sample -G 30 --AF-dflt 0.4 -s sample1 {vcf_multi}
`},
		{"bcftools", InputVCF, VCFRecords, `
filter regions -r chr3 -e INFO/DP<20 {vcf}
filter targets -t chr4 -i QUAL>20 {vcf}
filter mask -S . -e QUAL<40 {vcf}
norm region -r chr1:20-6000 -f {fasta} {vcf}
csq local --force -l -f {fasta} -g {gff} -p a {vcf}
`},
		{"seqtk", InputFASTA, ByteExact, `
comp upper -u {fasta}
comp regions -r {bed} {fasta}
subseq tab -t {fasta} {bed}
subseq strand -s -l 60 {fasta} {bed}
gap length -l 2 {fasta}
hety windows -w 500 -t 10 {fasta}
gc length -l 50 -f 0.55 {fasta}
mergefa lower -m {fasta} {fasta}
mergefa quality -q 10 -h {fasta} {fasta}
telo motif -m TTAGGG -p 2 -d 10 -s 50 {fasta}
cutN gaps -g -n 3 {fasta}
`},
		{"seqtk", InputFASTQ, ByteExact, `
seq masking -q 20 -Q 33 -n N -A -l 70 {fastq}
seq comments -C -r -U {fastq}
seq zero_fraction -f 0 -s 3 {fastq}
seq first -1 -A {fastq}
seq second -2 -r {fastq}
seq filter -N -L 100 {fastq}
seq random -s 7 -f 0.2 {fastq}
sample two_pass -2 -s 11 {fastq} 100
trimfq length -l 80 {fastq}
`},
	} {
		for _, line := range strings.Split(strings.TrimSpace(spec.lines), "\n") {
			f := strings.Fields(line)
			Register(Entry{Tool: spec.tool, Subcommand: f[0], UsesSubcommand: true, Name: "interaction_" + f[0] + "_" + f[1], Args: f[2:], Input: spec.input, Compare: spec.mode})
		}
	}
	for _, line := range strings.Split(strings.TrimSpace(`
bed12tobed6 bed12tobed6 names -n -i {bed12}
bedannotate annotate opposite -S -both -i {bed} -files {bed}
bedbamtobed bamtobed split -bed12 -splitD -i {bam}
bedclosest closest direction -D ref -id -t first -a {bed} -b {bed}
bedcoverage coverage fractions -counts -f 0.5 -r -a {bed} -b {bed}
bedfisher fisher forward -S + -a {bed} -b {bed} -g {genome}
bedflank flank header -header -b 75 -i {bed} -g {genome}
bedgenomecov genomecov scale -bg -scale 2 -i {bed} -g {genome}
bedgenomecov genomecov five -5 -bg -i {bed} -g {genome}
bedgetfasta getfasta split -split -nameOnly -s -fi {fasta} -bed {bed12}
bedgetfasta getfasta rna -rna -s -tab -fi {fasta} -bed {bed}
bedgroupby groupby precision -i {bed} -g 1 -c 5 -o mean -prec 4
bedigv igv session -i {bed} -path shots -img png -slop 20
bedintersect intersect fractions -a {bed} -b {bed} -wao -f 0.5 -r
bedintersect intersect opposite -a {bed} -b {bed} -S -loj
bedintersect intersect sorted -a {bed} -b {bed} -sorted -g {genome} -wo
bedjaccard jaccard reciprocal -a {bed} -b {bed} -f 0.5 -r
bedlinks links organism -org mouse -db mm10 -i {bed}
bedmakewindows makewindows reverse -g {genome} -w 1000 -i winnum -reverse
bedmap map null -a {bed} -b {bed} -S -null NA -c 5 -o max
bedmerge merge delimiter -i {bed} -c 4 -o collapse -delim |
bedmulticov multicov strand -bed {bed} -bams {bam} -s -f 0.5
bedmultiinter multiinter empty -header -empty -g {genome} -i {bed} {bed}
bednuc nuc pattern -fi {fasta} -bed {bed} -pattern CG -C
bedpairtobed pairtobed strand -a {bedpe} -b {bed} -s -f 0.5
bedpairtopair pairtopair slop -a {bedpe} -b {bedpe} -slop 10 -ss
bedshift shift header -i {bed} -g {genome} -header -s 25
bedslop slop header -i {bed} -g {genome} -header -b 15
bedsort sort genome -i {bed} -g {genome}
bedsubtract subtract fraction -a {bed} -b {bed} -F 0.5 -f 0.25 -e
`), "\n") {
		f := strings.Fields(line)
		input := InputBED
		for _, a := range f[3:] {
			switch a {
			case "{bed12}":
				input = InputBED12
			case "{bam}":
				input = InputBAM
			case "{fasta}":
				input = InputFASTA
			}
		}
		Register(bt(f[0], f[1], "interaction_"+f[2], input, f[3:]...))
	}
}

func init() {
	for _, opts := range []struct {
		name  string
		flags []string
	}{
		{"trim", []string{"-f", "3", "-t", "5", "-l", "100", "-Q"}},
		{"quality", []string{"-q", "18", "-u", "45", "-n", "4", "-l", "60"}},
		{"length", []string{"-L", "-Q", "-G", "-w", "2"}},
	} {
		args := []string{"-A", "-i", "{fastq}", "-o", "{out}.fastq", "-j", "{out}.json", "-h", "{out}.html"}
		Register(Entry{Tool: "fastp", Input: InputFASTQ, Name: "interaction_" + opts.name, Compare: ByteExact, Args: append(args, opts.flags...), OutputFiles: []string{".fastq"}})
	}
	Register(
		Entry{Tool: "bgzip", Name: "interaction_threads", Input: InputVCFPlain, Compare: BGZFDecoded, Args: []string{"-@", "2", "-l", "1", "-c", "{vcf_plain}"}},
		Entry{Tool: "bgzip", Name: "interaction_range", Input: InputVCF, Compare: ByteExact, Args: []string{"-d", "-c", "-s", "4096", "{vcf}"}},
		Entry{Tool: "tabix", Name: "interaction_header", Input: InputVCF, Compare: ByteExact, Args: []string{"-H", "{vcf}"}},
		Entry{Tool: "tabix", Name: "interaction_threads", Input: InputVCF, Compare: ByteExact, Args: []string{"-@", "2", "-h", "{vcf}", "chr2:1-5000", "chr4:1-5000"}},
		Entry{Tool: "htsfile", Name: "interaction_header", Input: InputVCF, Compare: ByteExact, Args: []string{"-c", "-H", "{vcf}"}},
	)
}
