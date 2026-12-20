package matrix

// Supplemental cases exercise indexed queries, alternate output files and
// option interactions on the multi-contig fixtures.
func init() {
	seq := func(sub, name string, input InputKind, args ...string) Entry {
		return Entry{Tool: "seqtk", Subcommand: sub, UsesSubcommand: true, Name: "seqtk_extra_" + name, Input: input, Compare: ByteExact, Args: args}
	}
	split := seq("split", "split", InputFASTA, "-n", "2", "-l", "60", "{out}", "{fasta}")
	split.OutputFiles = []string{".00001.fa", ".00002.fa"}
	fq := mkSam("fqidx", "extra_fqidx", InputFASTQ, ByteExact, "{out}.fq", "read000000/1")
	fq.CopyToOut = map[string]string{"fastq": ".fq"}
	const trio = "sample1,sample2,sample3"
	Register(split, fq,
		Entry{Tool: "bcftools", Name: "bcftools_extra_mendelian", Compare: VCFRecords, Input: InputVCFMulti, OurArgs: []string{"mendelian", "-t", trio, "-d", "{vcf_multi}"}, UpstreamArgs: []string{"+mendelian2", "-p", trio, "-m", "E", "{vcf_multi}"}},
		Entry{Tool: "bcftools", Name: "bcftools_extra_mendelian2", Compare: VCFRecords, Input: InputVCFMulti, OurArgs: []string{"mendelian2", "-p", trio, "-m", "e", "{vcf_multi}"}, UpstreamArgs: []string{"+mendelian2", "-p", trio, "-m", "e", "{vcf_multi}"}},
		Entry{Tool: "bcftools", Name: "bcftools_extra_som", Compare: ByteExact, Input: InputVCFPlain, OurArgs: []string{"som", "-c", "-p", "{somgo}", "{somvcf}"}, UpstreamArgs: []string{"som", "-c", "-p", "{somup}", "{somtable}"}},
		mkBcf("cnv", "extra_cnv", InputVCFPlain, CNVRegions, "-s", "S", "-o", "{out}", "{array}"),
		mkBcf("polysomy", "extra_polysomy", InputVCFPlain, PolysomyCalls, "-s", "S", "-o", "{out}", "{array}"),
		mkBcf("index", "extra_index_all", InputVCF, ByteExact, "--stats", "--all", "{vcf}"),
		seq("famask", "famask", InputFASTA, "{fasta}", "{fasta}"),
		seq("mergefa", "mergefa", InputFASTA, "-i", "{fasta}", "{fasta}"),
		seq("hrun", "hrun", InputFASTA, "{fasta}", "5"),
		seq("kfreq", "kfreq", InputFASTA, "ACGT", "{fasta}"),
		seq("gc", "gc_at", InputFASTA, "-w", "-f", "0.55", "{fasta}"),
		seq("rename", "rename", InputFASTQ, "{fastq}", "prefix"),
		seq("mutfa", "mutfa", InputFASTA, "{fasta}", "{snps}"),
		Entry{Tool: "seqtk", Name: "seqtk_extra_fq2fa", Input: InputFASTQ, Compare: ByteExact, OurArgs: []string{"fq2fa", "{fastq}"}, UpstreamArgs: []string{"seq", "-A", "-l", "80", "{fastq}"}},

		mkSam("targetcut", "extra_targetcut", InputBAM, ByteExact, "-f", "{fasta}", "{bam}"),
		mkSam("consensus", "extra_consensus_fastq", InputBAM, ByteExact, "-r", "chr1:35-2000", "-f", "fastq", "{bam}"),
		mkBcf("index", "extra_index_stats", InputVCF, ByteExact, "-s", "{vcf}"),
		mkBcf("index", "extra_index_n", InputVCF, ByteExact, "-n", "{vcf}"),
		mkBcf("plugin", "extra_plugin", InputVCFMulti, ByteExact, "fill-tags", "{vcf_multi}", "--", "-t", "AC,AN,AF"),
		bt("bedcomplement", "complement", "extra_limit", InputBED, "-i", "{bed}", "-g", "{genome}", "-L"),
		bt("bednuc", "nuc", "extra_strand_seq", InputFASTA, "-fi", "{fasta}", "-bed", "{bed}", "-s", "-seq"),
		bt("bedunionbedg", "unionbedg", "extra_empty", InputBED, "-i", "{bedgraph1}", "{bedgraph2}", "-g", "{genome}", "-empty", "-filler", "NA", "-header"),
		bt("bedannotate", "annotate", "extra_strand_counts", InputBED, "-i", "{bed}", "-files", "{bed}", "-s", "-counts"),
		bt("bedpairtobed", "pairtobed", "extra_neither", InputBED, "-a", "{bedpe}", "-b", "{bed}", "-type", "neither"),
		bt("bedpairtopair", "pairtopair", "extra_both", InputBED, "-a", "{bedpe}", "-b", "{bedpe}", "-type", "both", "-is", "-f", "0.5"),
		bt("bedigv", "igv", "extra_slop", InputBED, "-i", "{bed}", "-slop", "25", "-name"),
		bt("bedlinks", "links", "extra_db", InputBED, "-i", "{bed}", "-db", "hg38", "-base", "https://example.org"),
		bt("bedfisher", "fisher", "extra_strand", InputBED, "-a", "{bed}", "-b", "{bed}", "-g", "{genome}", "-s", "-f", "0.5"),
	)
}
