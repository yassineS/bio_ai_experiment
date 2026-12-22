package realbench

// This file defines the full real-data benchmark+parity matrix: a
// selection of commands across the ported tools and input formats.
// Each cell maps to the real inputs for the active tier via
// the {bam}/{cram}/{ref}/{vcf}/{fastq1}/{fastq2}/{bed}/{gff} placeholders.
//
// The matrix is tier-aware only in that the SAME cells run against
// progressively larger inputs (chr20 < exome < wgs); the cell set itself is
// tier-independent, so Matrix(tier) returns the union and the runner SKIPs any
// cell whose input is absent for the chosen tier.

// Matrix returns the ordered cell battery for a tier. The tier is recorded on
// each cell; the cell set is the same across tiers (the inputs differ in size).
func Matrix(tier string) []CellSpec {
	var cells []CellSpec
	cells = append(cells, samtoolsCells()...)
	cells = append(cells, bcftoolsCells()...)
	cells = append(cells, bedCells()...)
	cells = append(cells, seqtkCells()...)
	cells = append(cells, fastpCells()...)
	cells = append(cells, trimmerCells()...)
	cells = append(cells, vcftoolsCells()...)
	cells = append(cells, mosdepthCells()...)
	cells = append(cells, htslibCells()...)
	return cells
}

// stdout is a convenience constructor for a stdout-comparison cell.
func stdout(tool, name, sub string, need InputKind, args ...string) CellSpec {
	return CellSpec{Tool: tool, Name: name, Subcommand: sub, Need: need, Post: PostStdout, OurArgs: args}
}

// samtoolsCells covers the samtools subcommand surface (BAM/CRAM, ref for CRAM).
func samtoolsCells() []CellSpec {
	const t = "samtools"
	// Keep the edit observable even when the digest drops @CO provenance.
	const editHeader = `cat; printf '@RG\tID:realbench-reheader\n@CO\trealbench\n'`
	return []CellSpec{
		// view: the main decode/filter/convert surface.
		stdout(t, "samtools_view_sam", "view", NeedBAM, "view", phBAM),
		stdout(t, "samtools_view_sam_header", "view -h", NeedBAM, "view", "--no-PG", "-h", phBAM),
		stdout(t, "samtools_view_count", "view -c", NeedBAM, "view", "-c", phBAM),
		stdout(t, "samtools_view_any", "view any mask and expression", NeedBAM, "view", "-c", "--rf", "READ1,READ2", "-e", "mapq>=30 && flag.paired", phBAM),
		stdout(t, "samtools_view_selected", "view selected tags and flags", NeedBAM, "view", "--subsample-seed", "17", "--subsample", "0.02", "--keep-tag", "NM,MD", "--add-flags", "QCFAIL", "--remove-flags", "DUP", phBAM),
		stdout(t, "samtools_view_sanitize", "view CRAM sanitize", NeedCRAM|NeedRef, "view", "-T", phRef, "--input-fmt-option", "decode_md=0", "-z", "all", "-B", "-c", "-q", "30", phCRAM),
		stdout(t, "samtools_view_f", "view -f", NeedBAM, "view", "-f", "0x2", phBAM),
		stdout(t, "samtools_view_F", "view -F", NeedBAM, "view", "-F", "0x100", phBAM),
		stdout(t, "samtools_view_combined", "view -@ -f -F -q -L", NeedBAM|NeedBED, "view", "-@", "4", "-f", "2", "-F", "256", "-q", "20", "-L", phBED, phBAM),
		stdout(t, "samtools_view_q", "view -q", NeedBAM, "view", "-q", "20", phBAM),
		stdout(t, "samtools_view_L", "view -L bed", NeedBAM|NeedBED, "view", "-L", phBED, phBAM),
		{Tool: t, Name: "samtools_view_bam", Subcommand: "view -b", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"view", "-b", "-o", phOut, phBAM}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_view_cram", Subcommand: "view -C -T", Need: NeedBAM | NeedRef, Post: PostViewSAM,
			OurArgs: []string{"view", "-C", "-T", phRef, "-o", phOut, phBAM}, WriteOut: ".cram", NeedsCRAMEnv: true},

		// sort.
		{Tool: t, Name: "samtools_sort", Subcommand: "sort", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"sort", "--no-PG", "-o", phOut, phBAM}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_sort_n", Subcommand: "sort -n", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"sort", "--no-PG", "-n", "-o", phOut, phBAM}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_sort_cram_tag", Subcommand: "sort CRAM by NM and name", Need: NeedCRAM | NeedRef, Post: PostViewSAM,
			OurArgs: []string{"sort", "--no-PG", "--reference", phRef, "-@2", "-t", "NM", "-N", "-m128M", "-o", phOut, phCRAM}, WriteOut: ".bam"},

		// Alignment metadata, checksums and record transformations.
		stdout(t, "samtools_head", "head -h -n", NeedBAM, "head", "-h", "3", "-n", "100", phBAM),
		stdout(t, "samtools_head_filter", "head filtered records", NeedBAM, "head", "--headers=1", "--records=100", "--threads", "2", "--verbosity", "1", "--input-fmt-option", "filter=mapq>=30 && flag.read1", phBAM),
		stdout(t, "samtools_head_fields", "head CRAM field mask", NeedCRAM|NeedRef, "head", "--reference", phRef, "-@2", "-h0", "-n100", "--input-fmt-option", "required_fields=1", "--input-fmt-option", "decode_md=0", phCRAM),
		stdout(t, "samtools_head_cram", "head -T", NeedCRAM|NeedRef, "head", "-T", phRef, "-h", "0", "-n", "100", phCRAM),
		stdout(t, "samtools_samples", "samples -h -i", NeedBAM, "samples", "-h", "-i", phBAM),
		stdout(t, "samtools_samples_refs", "samples indexed BAM and CRAM", NeedBAM|NeedCRAM|NeedRef, "samples", "-hi", "-T", "ID", "-f", phRef, phBAM, phCRAM),
		stdout(t, "samtools_checksum", "checksum -a", NeedBAM, "checksum", "-a", phBAM),
		stdout(t, "samtools_checksum_filtered", "checksum filtered alignment and mate fields", NeedBAM, "checksum", "-PCMOcqTv", "-f", "PAIRED", "-F", "0x904", "-b", "0xfff", "-t", "NM,MD", "-z", "all,cigarx", "--input-fmt-option", "filter=mapq>=50", phBAM),
		stdout(t, "samtools_cram_size_default", "cram-size", NeedCRAM, "cram-size", phCRAM),
		stdout(t, "samtools_cram_size_encodings", "cram-size -e", NeedCRAM, "cram-size", "-e", phCRAM),
		{Tool: t, Name: "samtools_cram_size_file", Subcommand: "cram-size -ve --output", Need: NeedCRAM, Post: PostFile, WriteOut: ".size",
			OurArgs: []string{"cram-size", "-ve", "--output", phOut, phCRAM}},
		stdout(t, "samtools_cram_size", "cram-size -v", NeedCRAM, "cram-size", "-v", phCRAM),
		stdout(t, "samtools_fasta", "fasta -n", NeedBAM, "fasta", "-n", phBAM),
		stdout(t, "samtools_fasta_filtered", "fasta clipped paired reads", NeedNameSortBAM, "fasta", "-@2", "-N", "--no-sc", "-T", "NM,MD", "--rf", "192", "-F", "2304", "-G", "12", phNameBAM),
		stdout(t, "samtools_fasta_cram", "fasta CRAM tags", NeedCRAM|NeedRef, "fasta", "--reference", phRef, "-@2", "-n", "-t", "-d", "PG:novoalign", phCRAM),
		{Tool: t, Name: "samtools_reset_cram", Subcommand: "reset filtered CRAM", Need: NeedCRAM | NeedRef, NeedsCRAMEnv: true, OurArgs: []string{"reset", "--no-PG", "--reference", phRef, "--threads", "3", "--input-fmt-option", "filter=mapq>=30 && !flag.dup", "--keep-tag", "RG,MD,NM", "--reject-PG", "samtools", phCRAM}},
		{Tool: t, Name: "samtools_reset_bam", Subcommand: "reset BAM output", Need: NeedBAM, Post: PostViewSAM, WriteOut: ".bam", OurArgs: []string{"reset", "--no-PG", "--dupflag", "--no-RG", "--remove-tag", "BC,", "-@", "2", "--output-fmt", "bam,level=1", "-o", phOut, phBAM}},
		stdout(t, "samtools_reset", "reset --no-PG", NeedBAM, "reset", "--no-PG", phBAM),
		stdout(t, "samtools_ampliconclip_bam", "ampliconclip retained soft clips", NeedBAM|NeedBED, "ampliconclip", "--no-PG", "-b", phBED, "--clipped", "--no-excluded", "--both-ends", "--filter-len", "100", "--original", "-O", "sam", phBAM),
		stdout(t, "samtools_ampliconclip_cram", "ampliconclip filtered hard clips", NeedCRAM|NeedBED, "ampliconclip", "--no-PG", "-b", phBED, "--hard-clip", "--clipped", "--no-excluded", "--filter-len", "80", "--input-fmt-option", "filter=mapq>30", "-O", "sam", phCRAM),
		stdout(t, "samtools_bedcov", "bedcov -c -j", NeedBAM|NeedBED, "bedcov", "-c", "-j", phBED, phBAM),
		stdout(t, "samtools_bedcov_depth", "bedcov filtered depth", NeedBAM|NeedBED, "bedcov", "-H", "-d", "4", "--max-depth", "2", "--min-mq", "20", "-c", "-g", "DUP", "-G", "SECONDARY", phBED, phBAM),
		stdout(t, "samtools_bedcov_filter", "bedcov alignment filter", NeedBAM|NeedBED, "bedcov", "--input-fmt-option", "filter=mapq>=20 && !flag.dup", "-j", "-c", phBED, phBAM),
		stdout(t, "samtools_tview_text", "tview text at first variant", NeedBAM|NeedVCF|NeedRef, "tview", "-d", "T", "-p", phVCFRegion, "-w", "160", phBAM, phRef),
		stdout(t, "samtools_tview_html", "tview filtered HTML", NeedBAM|NeedVCF, "tview", "-d", "H", "-p", phVCFRegion, "-w", "97", "-i", "--input-fmt-option", "filter=mapq>=20 && !flag.dup", phBAM),
		{Tool: t, Name: "samtools_tview_cram", Subcommand: "tview CRAM at first variant", Need: NeedCRAM | NeedVCF | NeedRef, NeedsCRAMEnv: true, OurArgs: []string{"tview", "-d", "H", "-p", phVCFRegion, "-w", "120", "--reference", phRef, "--verbosity", "0", phCRAM}},
		stdout(t, "samtools_collate", "collate -O", NeedBAM, "collate", "-O", "--no-PG", "--output-fmt", "sam", "-n", "16", phBAM),
		stdout(t, "samtools_collate_fast", "collate fast with small buffer", NeedBAM, "collate", "-Of", "-r", "1", "--no-PG", "--output-fmt", "sam", "-n", "7", phBAM),
		stdout(t, "samtools_collate_filtered", "collate CRAM filtered", NeedCRAM|NeedRef, "collate", "-O", "--no-PG", "--reference", phRef, "--input-fmt-option", "decode_md=0", "--input-fmt-option", "filter=mapq>=50", "--output-fmt", "sam", "-@2", "-n", "16", phCRAM),
		stdout(t, "samtools_reference", "reference -q", NeedBAM, "reference", "-q", phBAM),
		stdout(t, "samtools_reference_cram", "reference -@2", NeedCRAM, "reference", "-@2", phCRAM),
		{Tool: t, Name: "samtools_reference_site", Subcommand: "reference -r at first variant", Need: NeedBAM | NeedVCF, Post: PostFile, WriteOut: ".fa",
			OurArgs: []string{"reference", "-r", phVCFRegion, "-o", phOut, phBAM}},

		// reporting / streaming-text.
		stdout(t, "samtools_flagstat_json", "flagstat JSON", NeedBAM, "flagstat", "-@", "3", "-O", "json", phBAM),
		stdout(t, "samtools_flagstat_cram", "flagstat CRAM", NeedCRAM, "flagstat", "--threads", "3", "--output-fmt", "TSV", phCRAM),
		stdout(t, "samtools_flagstat_cram_filter", "flagstat CRAM filtered", NeedCRAM, "flagstat", "-@", "3", "--input-fmt-option", "filter=flag.paired && mapq>=20", "-O", "JSON", phCRAM),
		stdout(t, "samtools_flagstat", "flagstat", NeedBAM, "flagstat", phBAM),
		stdout(t, "samtools_idxstats_cram_filter", "idxstats CRAM filter", NeedCRAM, "idxstats", "--threads", "3", "--input-fmt-option", "filter=flag.unmap || mapq>40", phCRAM),
		stdout(t, "samtools_idxstats_cram", "idxstats CRAM", NeedCRAM, "idxstats", "-@", "3", "--input-fmt-option", "required_fields=6", phCRAM),
		stdout(t, "samtools_idxstats", "idxstats", NeedBAM, "idxstats", phBAM),
		stdout(t, "samtools_stats", "stats", NeedBAM, "stats", phBAM),
		stdout(t, "samtools_stats_filtered", "stats filtered mates", NeedBAM, "stats", "-dp", "-f", "PAIRED", "-F", "SUPPLEMENTARY", "-q20", "-x", "-c", "1,100,5", "-i1000", "-m0.95", phBAM),
		stdout(t, "samtools_stats_cram", "stats CRAM reference", NeedCRAM|NeedRef, "stats", "-@2", "--reference", phRef, "-r", phRef, phCRAM),
		stdout(t, "samtools_depth_a", "depth -a", NeedBAM, "depth", "-a", phBAM),
		stdout(t, "samtools_depth_b", "depth -b bed", NeedBAM|NeedBED, "depth", "-b", phBED, phBAM),
		stdout(t, "samtools_depth_overlap", "depth paired overlap", NeedBAM, "depth", "-sJ", "-Q30", "-q20", "-l100", "--incl-flags", "PAIRED", "-G", "SUPPLEMENTARY", phBAM),
		stdout(t, "samtools_depth_mixed", "depth mixed input", NeedBAM|NeedCRAM|NeedRef|NeedBED, "depth", "--reference", phRef, "-@2", "-a", "-b", phBED, phBAM, phCRAM),
		stdout(t, "samtools_coverage", "coverage", NeedBAM, "coverage", phBAM),
		stdout(t, "samtools_coverage_filtered", "coverage filtered depth", NeedBAM, "coverage", "-H", "-q30", "-Q20", "-l100", "--rf", "PAIRED", "--ff", "UNMAP,SECONDARY,QCFAIL,DUP", "-d200", "--min-depth", "2", phBAM),
		stdout(t, "samtools_coverage_mixed", "coverage mixed depth plot", NeedBAM|NeedCRAM|NeedRef, "coverage", "--reference", phRef, "-D", "-A", "-w60", phBAM, phCRAM),
		stdout(t, "samtools_mpileup", "mpileup -f", NeedBAM|NeedRef, "mpileup", "-f", phRef, phBAM),
		stdout(t, "samtools_mpileup_filtered", "mpileup filtered read names", NeedBAM|NeedVCF, "mpileup", "-B", "-A", "-x", "-q20", "-Q15", "--ff", "2304", "--rf", "1", "-s", "-O", "--output-QNAME", "-r", phVCFRegion, phBAM),
		stdout(t, "samtools_mpileup_mixed", "mpileup BAM and CRAM tags", NeedBAM|NeedCRAM|NeedRef|NeedVCF, "mpileup", "-f", phRef, "-r", phVCFRegion, "-aa", "-d100", "--output-extra", "FLAG,NM", phBAM, phCRAM),
		stdout(t, "samtools_fastq_threaded", "fastq -@ 4 -n", NeedNameSortBAM, "fastq", "-@", "4", "-n", phNameBAM),
		stdout(t, "samtools_fastq", "fastq", NeedBAM, "fastq", phBAM),
		stdout(t, "samtools_fastq_filtered", "fastq clipped paired reads", NeedNameSortBAM, "fastq", "-@2", "-N", "-O", "--no-sc", "-T", "NM,MD", "--rf", "192", "-F", "2304", "-G", "12", phNameBAM),
		stdout(t, "samtools_fastq_cram", "fastq CRAM tags", NeedCRAM|NeedRef, "fastq", "--reference", phRef, "-@2", "-n", "-t", "-d", "PG:novoalign", phCRAM),

		// Keep the staged index intact and validate each generated BAI independently.
		{Tool: t, Name: "samtools_index_bai", Subcommand: "index -b", Need: NeedBAM, Post: PostAlignmentIndex, OurArgs: []string{"index", "-b", phBAM, phOut}, WriteOut: ".bai"},
		{Tool: t, Name: "samtools_index_csi", Subcommand: "index -c -@", Need: NeedBAM, Post: PostAlignmentIndex, OurArgs: []string{"index", "-c", "-@", "3", "-o", phOut, phBAM}, WriteOut: ".csi"},
		{Tool: t, Name: "samtools_index_shift", Subcommand: "index --min-shift", Need: NeedBAM, Post: PostAlignmentIndex, OurArgs: []string{"index", "--min-shift", "12", "--threads", "2", "--output", phOut, phBAM}, WriteOut: ".csi"},
		{Tool: t, Name: "samtools_index_crai", Subcommand: "index CRAM", Need: NeedCRAM, Post: PostAlignmentIndex, OurArgs: []string{"index", "-o", phOut, phCRAM}, WriteOut: ".crai"},
		{Tool: t, Name: "samtools_index", Subcommand: "index", Need: NeedBAM, Post: PostBAI, OurArgs: []string{"index", "-o", phOut, phBAM}, WriteOut: ".bai"},

		// markdup / fixmate / calmd — record-rewriting filters (re-decoded).
		{Tool: t, Name: "samtools_rmdup", Subcommand: "rmdup", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"rmdup", "--no-PG", phBAM, phOut}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_rmdup_force", Subcommand: "rmdup forced single-end", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"rmdup", "-S", "--no-PG", phBAM, phOut}, WriteOut: ".bam"},
		// fixmate requires name-collated input (upstream errors on coord-sorted);
		// feed the derived name-collated BAM to both sides.
		{Tool: t, Name: "samtools_fixmate", Subcommand: "fixmate", Need: NeedNameSortBAM, Post: PostViewSAM,
			OurArgs: []string{"fixmate", phNameBAM, phOut}, WriteOut: ".bam"},
		stdout(t, "samtools_fixmate_tags", "fixmate template tags", NeedNameSortBAM, "fixmate", "--no-PG", "-mrcM", "-O", "sam", phNameBAM, "-"),
		stdout(t, "samtools_fixmate_filter", "fixmate selected alignments", NeedNameSortBAM, "fixmate", "--no-PG", "-p", "-z", "off", "--input-fmt-option", "filter=mapq>=30", "-@2", "-O", "sam", phNameBAM, "-"),
		// markdup requires input that was name-sorted, fixmate -m'd, then coord
		// re-sorted; feed the derived markdup-ready BAM to both sides.
		{Tool: t, Name: "samtools_markdup", Subcommand: "markdup", Need: NeedFixmateBAM, Post: PostViewSAM,
			OurArgs: []string{"markdup", "--no-PG", phFixmateBAM, phOut}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_markdup_remove", Subcommand: "markdup remove", Need: NeedFixmateBAM, Post: PostViewSAM,
			OurArgs: []string{"markdup", "--no-PG", "-rcS", "-m", "s", phFixmateBAM, phOut}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_markdup_optical", Subcommand: "markdup optical", Need: NeedFixmateBAM, Post: PostViewSAM,
			OurArgs: []string{"markdup", "--no-PG", "-t", "-d100", "--duplicate-count", "--include-fails", "-@2", phFixmateBAM, phOut}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_calmd", Subcommand: "calmd", Need: NeedBAM | NeedRef, Post: PostStdout,
			OurArgs: []string{"calmd", "--no-PG", phBAM, phRef}},
		stdout(t, "samtools_calmd_mask", "calmd masking", NeedBAM|NeedRef, "calmd", "--no-PG", "-edq", "-n2", phBAM, phRef),
		stdout(t, "samtools_calmd_cram", "calmd CRAM", NeedCRAM|NeedRef, "calmd", "--no-PG", "--reference", phRef, "-@2", "-NQ", "-C50", phCRAM, phRef),

		// Reconstruct the same gapped alignment from external and embedded references.
		{Tool: t, Name: "samtools_depad_cram", Subcommand: "depad filtered CRAM output", Need: NeedPadded, Post: PostViewSAM, WriteOut: ".cram", NeedsCRAMEnv: true,
			OurArgs: []string{"depad", "--no-PG", "--reference", phPaddedRef, "--verbosity", "0", "--input-fmt-option", "filter=mapq>=20", "-C", "--output-fmt-option", "version=3.1", "--write-index", "-o", phOut, phPaddedBAM}},
		stdout(t, "samtools_depad_fastq", "depad FASTQ output", NeedPadded, "depad", "--no-PG", "-T", phPaddedRef, "--output-fmt", "fastq", phPaddedBAM),
		stdout(t, "samtools_depad", "depad -T -s", NeedPadded, "depad", "--no-PG", "-T", phPaddedRef, "-s", phPaddedBAM),
		{Tool: t, Name: "samtools_depad_embedded", Subcommand: "depad embedded reference", Need: NeedPadded, Post: PostViewSAM, WriteOut: ".bam",
			OurArgs: []string{"depad", "--no-PG", "-S", "-1", "-o", phOut, phPaddedSAM}},

		stdout(t, "samtools_phase", "phase default", NeedBAM, "phase", phBAM),
		stdout(t, "samtools_phase_filtered", "phase filtered", NeedBAM, "phase", "-k9", "-q25", "-Q20", "-D100", "-FA", "--no-PG", phBAM),
		stdout(t, "samtools_phase_cram", "phase CRAM", NeedCRAM|NeedRef, "phase", "--reference", phRef, "--min-BQ", "15", "-k10", "-q30", "-D200", phCRAM),
		stdout(t, "samtools_targetcut", "targetcut default", NeedBAM, "targetcut", phBAM),
		stdout(t, "samtools_targetcut_filtered", "targetcut filtered", NeedBAM, "targetcut", "-Q0", "-i500", "-0", "-6", "-1", "2", "-2", "8", "--input-fmt-option", "filter=mapq>=20", phBAM),
		stdout(t, "samtools_targetcut_cram", "targetcut CRAM with BAQ", NeedCRAM|NeedRef, "targetcut", "--reference", phRef, "-Q20", "-i8000", "-0", "-5", "-1", "0", "-2", "7", phCRAM),

		// consensus.
		stdout(t, "samtools_consensus_fa", "consensus -f fasta", NeedBAM, "consensus", "-f", "fasta", phBAM),
		stdout(t, "samtools_consensus_simple", "consensus filtered FASTQ", NeedBAM|NeedVCF, "consensus", "-m", "simple", "-f", "fastq", "-q", "-A", "-d3", "--min-MQ", "20", "--min-BQ", "10", "--rf", "PAIRED", "--ff", "2304", "--show-del", "yes", "--mark-ins", "-r", phVCFRegion, phBAM),
		stdout(t, "samtools_consensus_cram", "consensus HiSeq calibration", NeedCRAM|NeedRef|NeedVCF, "consensus", "--reference", phRef, "-@2", "-X", "hiseq", "-C5", "-p", "-f", "pileup", "-r", phVCFRegion, phCRAM),
		stdout(t, "samtools_consensus_pileup", "consensus -f pileup", NeedBAM, "consensus", "-f", "pileup", phBAM),

		stdout(t, "samtools_import_single", "import unpaired", NeedFastq1, "import", "--no-PG", "-0", phFastq1),
		stdout(t, "samtools_import_paired", "import paired and annotated", NeedFastq1|NeedFastq2, "import", "--no-PG", "-R", "chr20", "-T", "NM,MD", "--order", "XI", "-1", phFastq1, "-2", phFastq2),
		// metadata / index-like commands.
		// The first tab-delimited column supplies the set of names for AH.
		stdout(t, "samtools_dict_tags", "dict aliases and alternate loci", NeedRef|NeedBED, "dict", "--alternative-name", "--no-header", "--alt", phBED, "--assembly", "GRCh38", "--species", "Homo sapiens", "--uri", "urn:reference", phRef),
		stdout(t, "samtools_dict", "dict", NeedRef, "dict", phRef),
		{Tool: t, Name: "samtools_faidx", Subcommand: "faidx", Need: NeedRef, Post: PostFile, WriteOut: ".fai",
			OurArgs: []string{"faidx", "--fai-idx", phOut, phRef}},
		{Tool: t, Name: "samtools_quickcheck_batch", Subcommand: "quickcheck batch", Need: NeedBAM | NeedCRAM, Post: PostNone, OurArgs: []string{"quickcheck", "-vvv", phBAM, phCRAM}},
		{Tool: t, Name: "samtools_quickcheck_unmapped", Subcommand: "quickcheck -u", Need: NeedFastq1 | NeedRef, Post: PostNone, OurArgs: []string{"quickcheck", "-qvu", phFastq1, phRef}},
		{Tool: t, Name: "samtools_quickcheck", Subcommand: "quickcheck", Need: NeedBAM, Post: PostNone,
			OurArgs: []string{"quickcheck", phBAM}},

		// addreplacerg / reheader / cat / merge / split — alignment-rewriting.
		{Tool: t, Name: "samtools_addreplacerg", Subcommand: "addreplacerg", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"addreplacerg", "--no-PG", "-r", "ID:rb", "-r", "SM:sample", "-o", phOut, phBAM}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_addreplacerg_orphans", Subcommand: "addreplacerg filtered CRAM", Need: NeedCRAM | NeedRef, Post: PostViewSAM,
			OurArgs: []string{"addreplacerg", "--reference", phRef, "--no-PG", "-m", "orphan_only", "-r", "ID:rb", "-@2", "-u", "--input-fmt-option", "filter=mapq>=40", "-o", phOut, phCRAM}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_reheader_bam", Subcommand: "reheader -c (bam)", Need: NeedBAM, Post: PostViewSAM, StdoutView: true,
			OurArgs: []string{"reheader", "-P", "-c", editHeader, phBAM}},
		{Tool: t, Name: "samtools_reheader_cram", Subcommand: "reheader --command (cram)", Need: NeedCRAM | NeedRef, Post: PostViewSAM, StdoutView: true, NeedsCRAMEnv: true,
			OurArgs: []string{"reheader", "--no-PG", "--command", editHeader, phCRAM}},
		{Tool: t, Name: "samtools_cat", Subcommand: "cat", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"cat", "-o", phOut, phBAM}, WriteOut: ".bam"},
		stdout(t, "samtools_cat_counts", "cat CRAM containers", NeedCRAM, "cat", "-q", phCRAM),
		{Tool: t, Name: "samtools_cat_range", Subcommand: "cat CRAM first container", Need: NeedCRAM | NeedRef, Post: PostViewSAM, NeedsCRAMEnv: true, OurArgs: []string{"cat", "--no-PG", "-r", "#:0", "-o", phOut, phCRAM}, WriteOut: ".cram"},
		{Tool: t, Name: "samtools_merge", Subcommand: "merge", Need: NeedBAM, Post: PostViewSAM,
			OurArgs: []string{"merge", "--no-PG", "-f", "-s", "17", "-o", phOut, phBAM, phBAM}, WriteOut: ".bam"},
		{Tool: t, Name: "samtools_merge_mixed", Subcommand: "merge BAM and CRAM", Need: NeedBAM | NeedCRAM | NeedRef, Post: PostViewSAM,
			OurArgs: []string{"merge", "--no-PG", "-cp", "-@2", "-f", "--reference", phRef, phOut, phBAM, phCRAM}, WriteOut: ".bam"},

		// CRAM-input cells (require the tier CRAM + ref).
		stdout(t, "samtools_view_cram_in", "view (cram in)", NeedCRAM|NeedRef, "view", "-T", phRef, phCRAM),
		{Tool: t, Name: "samtools_cram_to_bam", Subcommand: "view -b (cram in)", Need: NeedCRAM | NeedRef, Post: PostViewSAM,
			OurArgs: []string{"view", "-b", "-T", phRef, "-o", phOut, phCRAM}, WriteOut: ".bam", NeedsCRAMEnv: true},
	}
}

// bcftoolsCells covers the bcftools subcommand surface (VCF.gz; some need ref).
func bcftoolsCells() []CellSpec {
	const t = "bcftools"
	return []CellSpec{
		stdout(t, "bcftools_view", "view", NeedVCF, "view", phVCF),
		stdout(t, "bcftools_view_body", "view -H", NeedVCF, "view", "-H", phVCF),
		stdout(t, "bcftools_view_region", "view -r", NeedVCF, "view", "-H", "-r", phVCFRegion, phVCF),
		stdout(t, "bcftools_view_include", "view -i", NeedVCF, "view", "-H", "-i", "QUAL>20", phVCF),
		stdout(t, "bcftools_view_exclude", "view -e", NeedVCF, "view", "-H", "-e", "QUAL<=20", phVCF),
		{Tool: t, Name: "bcftools_view_bcf", Subcommand: "view -Ob", Need: NeedVCF, Post: PostViewSAM,
			OurArgs: []string{"view", "-O", "b", "-o", phOut, phVCF}, WriteOut: ".bcf"},

		stdout(t, "bcftools_query_filtered", "query -i -f", NeedVCF, "query", "-i", `GT="het" && QUAL>=20`, "-f", `%CHROM\t%POS[\t%SAMPLE=%GT]\n`, phVCF),
		stdout(t, "bcftools_query", "query -f", NeedVCF, "query", "-f", `%CHROM\t%POS\t%REF\t%ALT\n`, phVCF),
		stdout(t, "bcftools_stats", "stats", NeedVCF, "stats", phVCF),
		stdout(t, "bcftools_norm", "norm -f -m", NeedVCF|NeedRef, "norm", "-f", phRef, "-m", "-", "-O", "v", phVCF),

		{Tool: t, Name: "bcftools_filter", Subcommand: "filter", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"filter", "-e", "QUAL<20", "-O", "v", phVCF}},
		{Tool: t, Name: "bcftools_sort", Subcommand: "sort", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"sort", "-O", "v", phVCF}},
		{Tool: t, Name: "bcftools_concat", Subcommand: "concat", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"concat", "-O", "v", phVCF}},
		{Tool: t, Name: "bcftools_annotate", Subcommand: "annotate", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"annotate", "-x", "INFO", "-O", "v", phVCF}},
		{Tool: t, Name: "bcftools_head", Subcommand: "head", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"head", phVCF}},
		// reheader needs a modification directive; a bare `reheader -o` errors on
		// upstream with usage. Feed a deterministic one-line sample-rename map (-s)
		// so both sides perform the same rename.
		{Tool: t, Name: "bcftools_reheader", Subcommand: "reheader", Need: NeedVCF | NeedSampleRename, Post: PostBgzipD,
			OurArgs: []string{"reheader", "-s", phSampleRename, "-o", phOut, phVCF}, WriteOut: ".vcf.gz"},
		{Tool: t, Name: "bcftools_convert", Subcommand: "convert", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"convert", "-O", "v", phVCF}},
		{Tool: t, Name: "bcftools_consensus", Subcommand: "consensus -f", Need: NeedVCF | NeedRef, Post: PostStdout,
			OurArgs: []string{"consensus", "-f", phRef, phVCF}},
		// csq compares ours vs upstream on the csq-NORMALISED GFF (NormGFF,
		// derived at run start — it injects the `biotype=` attribute upstream
		// requires, mirroring misc/gff2gff). Upstream exits 255 on a bare
		// GENCODE GFF3 without it; feeding the SAME normalised GFF to both
		// sides makes this a real byte-exact parity cell (the biotype-coding
		// classification and NMD_transcript labelling now match upstream).
		{Tool: t, Name: "bcftools_csq", Subcommand: "csq -g", Need: NeedVCF | NeedRef | NeedGFF | NeedNormGFF, Post: PostStdout,
			OurArgs: []string{"csq", "-p", "a", "-f", phRef, "-g", phNormGFF, "-O", "v", phVCF}},
		{Tool: t, Name: "bcftools_roh", Subcommand: "roh", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"roh", "-G30", phVCF}},
		{Tool: t, Name: "bcftools_gtcheck", Subcommand: "gtcheck", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"gtcheck", phVCF}},
	}
}

// bedCells covers the ~41 bed* tools. Each maps to our per-bed binary and to
// `bedtools <sub>` upstream (the runner derives the upstream subcommand). The
// .fai is used as the genome file for genomecov/slop/makewindows/complement;
// the BAM for bamtobed/multicov/coverage; the GFF where relevant.
func bedCells() []CellSpec {
	type bc struct {
		tool, sub  string
		need       InputKind
		args       []string // our argv (also upstream, sans the bedtools subcommand prefix)
		ourOnly    bool     // ran ours-only as a perf cell (parity SKIP)
		workDirOut bool     // run in a per-side work dir (needed by cells with an -p prefix)
		postView   bool     // compare via `samtools view -h` on a stdout-captured BAM (bedtag/bedtobam)
		compare    string   // when workDirOut is set, the work-dir shard file compared byte-for-byte (bedsplit)
	}
	specs := []bc{
		{"bedintersect", "intersect", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		{"bedmerge", "merge", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		{"bedsort", "sort", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		{"bedsubtract", "subtract", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		{"bedwindow", "window", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		{"bedclosest", "closest", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		// BED3 has no col 4; map over col 3 (end) so this is a real BED3 comparison.
		{"bedmap", "map", NeedBED, []string{"-a", phBED, "-b", phBED, "-c", "3", "-o", "count"}, false, false, false, ""},
		{"bedcoverage", "coverage", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		{"bedjaccard", "jaccard", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		{"bedfisher", "fisher", NeedBED | NeedRef, []string{"-a", phBED, "-b", phBED, "-g", phFai}, false, false, false, ""},
		{"bedreldist", "reldist", NeedBED, []string{"-a", phBED, "-b", phBED}, false, false, false, ""},
		{"bedspacing", "spacing", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		{"bedslop", "slop", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai, "-b", "10"}, false, false, false, ""},
		{"bedflank", "flank", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai, "-b", "10"}, false, false, false, ""},
		{"bedshift", "shift", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai, "-s", "5"}, false, false, false, ""},
		{"bedcomplement", "complement", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai}, false, false, false, ""},
		{"bedgenomecov", "genomecov", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai}, false, false, false, ""},
		{"bedmakewindows", "makewindows", NeedRef, []string{"-g", phFai, "-w", "100000"}, false, false, false, ""},
		{"bedmulticov", "multicov", NeedBED | NeedBAM, []string{"-bams", phBAM, "-bed", phBED}, false, false, false, ""},
		{"bedmultiinter", "multiinter", NeedBED, []string{"-i", phBED, phBED}, false, false, false, ""},
		{"bednuc", "nuc", NeedBED | NeedRef, []string{"-fi", phRef, "-bed", phBED}, false, false, false, ""},
		{"bedgetfasta", "getfasta", NeedBED | NeedRef, []string{"-fi", phRef, "-bed", phBED}, false, false, false, ""},
		{"bed12tobed6", "bed12tobed6", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		{"bedbamtobed", "bamtobed", NeedBAM, []string{"-i", phBAM}, false, false, false, ""},
		// BED3 has no col 4; expand col 3 (a real, valid BED3 invocation).
		{"bedexpand", "expand", NeedBED, []string{"-i", phBED, "-c", "3"}, false, false, false, ""},
		{"bedgroupby", "groupby", NeedBED, []string{"-i", phBED, "-g", "1", "-c", "2", "-o", "min"}, false, false, false, ""},
		{"bedannotate", "annotate", NeedBED, []string{"-i", phBED, "-files", phBED}, false, false, false, ""},
		// overlap needs four position columns on a paired/windowed file; feed the
		// derived 8-field window BED with -cols 2,3,6,7 (a real ours-vs-upstream cell).
		{"bedoverlap", "overlap", NeedBED | NeedWindow, []string{"-i", phWindow, "-cols", "2,3,6,7"}, false, false, false, ""},
		{"bedsummary", "summary", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai}, false, false, false, ""},
		// unionbedg needs 4-col BedGraph, not BED3 (upstream SIGABRTs on BED3);
		// feed the derived 4-col bedgraph.
		{"bedunionbedg", "unionbedg", NeedBED | NeedBedGraph, []string{"-i", phBedGraph, phBedGraph}, false, false, false, ""},
		{"bedcluster", "cluster", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		{"bedlinks", "links", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		{"bedigv", "igv", NeedBED, []string{"-i", phBED}, false, false, false, ""},
		// -labels and -names are mutually exclusive upstream; pass only -labels.
		{"bedtag", "tag", NeedBED | NeedBAM, []string{"-i", phBAM, "-files", phBED, "-labels", "x"}, false, false, true, ""},
		// pairtopair needs BEDPE (>=10 fields) on both sides; feed the derived BEDPE.
		// A self-join of the derived BEDPE is byte-identical to `bedtools pairtopair`.
		{"bedpairtopair", "pairtopair", NeedBED | NeedBEDPE, []string{"-a", phBEDPE, "-b", phBEDPE}, false, false, false, ""},
		// pairtobed needs a BEDPE -a and a BED -b; feed the derived BEDPE + the BED3.
		// Byte-identical to `bedtools pairtobed`.
		{"bedpairtobed", "pairtobed", NeedBED | NeedBEDPE, []string{"-a", phBEDPE, "-b", phBED}, false, false, false, ""},
		// -p is a required output PREFIX; it must live inside a real work dir, so
		// run in a per-side work dir and write the shards under {outdir}/split.
		// The DEFAULT `-a size` mode is NOT portably byte-comparable: `bedtools
		// split -a size` orders shards with an unstable std::sort whose tie-break
		// is STL-implementation-defined, so shard assignment is not reproducible
		// across implementations. The deterministic round-robin `-a simple` mode
		// IS byte-exact vs upstream, so this cell uses it and compares both shards.
		{"bedsplit", "split", NeedBED, []string{"-i", phBED, "-n", "2", "-a", "simple", "-p", phOutdir + "/split"}, false, true, false, "split.00001.bed"},
		// tobam requires a name column (BED4+) to fill QNAME; feed the derived BED4.
		// tobam writes its BAM to stdout, so compare it framing-independently via
		// `samtools view -h` (PostViewSAM + StdoutView), like bedtag.
		{"bedtobam", "bedtobam", NeedBED | NeedBED4 | NeedRef, []string{"-i", phBED4, "-g", phFai}, false, false, true, ""},
		// RNG-driven tools ARE deterministic under a fixed -seed: bedtools
		// random/shuffle/sample use C++11 std::mt19937_64 (the default non-USE_RAND
		// build), which our ports replicate byte-exactly (tools/<tool>/pkg/<tool>/
		// mt19937.go), so with a matching -seed they compare byte-for-byte vs
		// upstream. The -g genome file is read from the .fai's first two columns.
		{"bedrandom", "random", NeedRef, []string{"-g", phFai, "-n", "100", "-seed", "1"}, false, false, false, ""},
		{"bedshuffle", "shuffle", NeedBED | NeedRef, []string{"-i", phBED, "-g", phFai, "-seed", "1"}, false, false, false, ""},
		{"bedsample", "sample", NeedBED, []string{"-i", phBED, "-n", "10", "-seed", "1"}, false, false, false, ""},
	}
	cells := make([]CellSpec, 0, len(specs))
	for _, s := range specs {
		post := PostStdout
		if s.ourOnly {
			post = PostOursOnly
		}
		// A postView cell writes its comparable BAM to stdout; compare it
		// framing-independently via `samtools view -h` (PostViewSAM+StdoutView)
		// instead of digesting the raw BGZF bytes through the text filter.
		if s.postView {
			post = PostViewSAM
		}
		// A work-dir cell that names a compare file (bedsplit shards) writes plain
		// text files into a per-side work dir; compare the named shard's bytes
		// directly (PostFile) rather than treating stdout as the stream.
		if s.compare != "" {
			post = PostFile
		}
		var additional []string
		if s.tool == "bedsplit" {
			additional = []string{"split.00002.bed"}
		}
		cells = append(cells, CellSpec{
			Additional: additional,
			Tool:       s.tool,
			Name:       s.tool,
			Subcommand: "bedtools " + s.sub,
			Need:       s.need,
			Post:       post,
			OurArgs:    s.args,
			WorkDirOut: s.workDirOut,
			StdoutView: s.postView,
			Compare:    s.compare,
			// Upstream needs the bedtools subcommand prepended; the runner does
			// that via UpStub. Same trailing args, so UpArgs == OurArgs.
		})
	}
	return cells
}

// seqtkCells covers the seqtk subcommand surface (FASTA/FASTQ).
func seqtkCells() []CellSpec {
	const t = "seqtk"
	return []CellSpec{
		stdout(t, "seqtk_seq", "seq", NeedFastq1, "seq", phFastq1),
		stdout(t, "seqtk_seq_A", "seq -A", NeedFastq1, "seq", "-A", phFastq1),
		stdout(t, "seqtk_seq_r", "seq -r", NeedFastq1, "seq", "-r", phFastq1),
		stdout(t, "seqtk_seq_mask", "seq -q -n", NeedFastq1, "seq", "-q", "20", "-n", "N", phFastq1),
		stdout(t, "seqtk_comp", "comp", NeedFastq1, "comp", phFastq1),
		stdout(t, "seqtk_sample", "sample -s", NeedFastq1, "sample", "-s", "11", phFastq1, "0.1"),
		stdout(t, "seqtk_trimfq", "trimfq", NeedFastq1, "trimfq", phFastq1),
		// BED coordinates are reference loci, not FASTQ read names.
		stdout(t, "seqtk_subseq", "subseq bed", NeedRef|NeedBED, "subseq", phRef, phBED),
		stdout(t, "seqtk_size", "size", NeedRef, "size", phRef),
		stdout(t, "seqtk_gap", "gap", NeedRef, "gap", phRef),
		stdout(t, "seqtk_hety", "hety", NeedRef, "hety", phRef),
		stdout(t, "seqtk_telo", "telo", NeedRef, "telo", phRef),
		stdout(t, "seqtk_seq_zero", "seq -f 0", NeedFastq1, "seq", "-f", "0", phFastq1),
		stdout(t, "seqtk_cutN", "cutN", NeedFastq1, "cutN", "-n", "1", phFastq1),
		stdout(t, "seqtk_mergepe", "mergepe", NeedFastq1|NeedFastq2, "mergepe", phFastq1, phFastq2),
		stdout(t, "seqtk_fqchk", "fqchk", NeedFastq1, "fqchk", phFastq1),
		stdout(t, "seqtk_hpc", "hpc", NeedFastq1, "hpc", phFastq1),
	}
}

// fastpCells covers fastp: a default PE run. The filtered FASTQ is the
// comparison stream (the JSON/HTML embed time/version, so they are not
// compared). fastp writes to -o/-O paths, so a per-side temp out is used.
func fastpCells() []CellSpec {
	const t = "fastp"
	return []CellSpec{
		{Tool: t, Name: "fastp_pe", Subcommand: "fastp (PE)", Need: NeedFastq1 | NeedFastq2, Post: PostBgzipD, Additional: []string{phOut + ".R2.fq.gz"},
			OurArgs: []string{
				"-i", phFastq1, "-I", phFastq2,
				"-o", phOut, "-O", phOut + ".R2.fq.gz",
				"--json", phOut + ".json", "--html", phOut + ".html",
			}, WriteOut: ".fq.gz"},
		{Tool: t, Name: "fastp_se", Subcommand: "fastp (SE)", Need: NeedFastq1, Post: PostBgzipD,
			OurArgs: []string{
				"-i", phFastq1, "-o", phOut,
				"--json", phOut + ".json", "--html", phOut + ".html",
			}, WriteOut: ".fq.gz"},
	}
}

// trimmerCells covers sickle, skewer, and prinseq (FASTQ quality trimming/QC).
func trimmerCells() []CellSpec {
	return []CellSpec{
		// sickle pe writes -o (R1) / -p (R2) / -s (singles); compare all three.
		{Tool: "sickle", Name: "sickle_pe", Subcommand: "sickle pe", Need: NeedFastq1 | NeedFastq2, Post: PostFile,
			OurArgs: []string{"pe", "-t", "sanger", "-f", phFastq1, "-r", phFastq2,
				"-o", phOut, "-p", phOut + ".R2.fq", "-s", phOut + ".s.fq"}, WriteOut: ".fq", Additional: []string{phOut + ".R2.fq", phOut + ".s.fq"}},
		{Tool: "sickle", Name: "sickle_se", Subcommand: "sickle se", Need: NeedFastq1, Post: PostFile,
			OurArgs: []string{"se", "-t", "sanger", "-f", phFastq1, "-o", phOut}, WriteOut: ".fq"},

		// skewer writes <prefix>-trimmed*.fastq into a work dir.
		{Tool: "skewer", Name: "skewer_pe", Subcommand: "skewer (PE)", Need: NeedFastq1 | NeedFastq2,
			Post: PostFile, WorkDirOut: true, Compare: "rb-trimmed-pair1.fastq", Additional: []string{"rb-trimmed-pair2.fastq"},
			OurArgs: []string{"-o", phOutdir + "/rb", phFastq1, phFastq2}},

		// prinseq-lite: stats (stdout-ish) and a filter pass. Both cells read
		// the DECOMPRESSED plain FASTQ ({fastqplain}, derived at run start),
		// because prinseq-lite.pl 0.20.4 cannot read gzip — feeding it the
		// bgzipped R1 yields empty output on both sides.
		//
		// The stats cell uses the DETERMINISTIC subset of -stats_* groups
		// (everything except -stats_tag). Upstream's stats_tag "midseq" value
		// is a `join(',', keys %MIDS)` over an unsorted Perl hash
		// (prinseq-lite.pl:1970), so its token order varies run-to-run whenever
		// two or more predefined 454 MIDs each clear the 3% threshold — a
		// nondeterministic byte-exact comparison. Excluding -stats_tag matches
		// what the tool's own upstream-parity unit test drops.
		{Tool: "prinseq", Name: "prinseq_stats", Subcommand: "prinseq -stats", Need: NeedFastqPlain, Post: PostStdout,
			OurArgs: []string{"-fastq", phFastqPlain,
				"-stats_info", "-stats_len", "-stats_dinuc", "-stats_dupl", "-stats_ns", "-stats_assembly"}},
		{Tool: "prinseq", Name: "prinseq_filter", Subcommand: "prinseq filter", Need: NeedFastqPlain,
			Post: PostFile, WorkDirOut: true, Compare: "rb_good.fastq",
			OurArgs: []string{"-fastq", phFastqPlain, "-min_len", "30", "-out_good", phOutdir + "/rb_good",
				"-out_bad", "null"}},
	}
}

// vcftoolsCells covers a representative vcftools flag battery (VCF.gz). vcftools
// writes <prefix>.<ext> files into cwd, so a work dir is used and the named
// output file is compared.
func vcftoolsCells() []CellSpec {
	const t = "vcftools"
	mk := func(name, sub, outFile string, extra ...string) CellSpec {
		args := append([]string{"--gzvcf", phVCF, "--out", phOutdir + "/rb"}, extra...)
		return CellSpec{Tool: t, Name: name, Subcommand: sub, Need: NeedVCF, Post: PostFile,
			WorkDirOut: true, Compare: outFile, OurArgs: args}
	}
	return []CellSpec{
		mk("vcftools_freq", "--freq", "rb.frq", "--freq"),
		mk("vcftools_counts", "--counts", "rb.frq.count", "--counts"),
		mk("vcftools_depth", "--depth", "rb.idepth", "--depth"),
		mk("vcftools_site_mean_depth", "--site-mean-depth", "rb.ldepth.mean", "--site-mean-depth"),
		mk("vcftools_missing_indv", "--missing-indv", "rb.imiss", "--missing-indv"),
		mk("vcftools_het", "--het", "rb.het", "--het"),
		mk("vcftools_hardy", "--hardy", "rb.hwe", "--hardy"),
		mk("vcftools_relatedness2", "--relatedness2", "rb.relatedness2", "--relatedness2"),
		mk("vcftools_snpdensity", "--SNPdensity", "rb.snpden", "--SNPdensity", "100000"),
		mk("vcftools_window_pi", "--window-pi", "rb.windowed.pi", "--window-pi", "100000"),
	}
}

// mosdepthCells covers mosdepth (BAM/CRAM + ref). mosdepth writes
// <prefix>.mosdepth.* files into cwd; the summary file is compared. Upstream
// mosdepth is linux/amd64-only and resolved via MOSDEPTH_BIN; absent it, these
// degrade to ours-only perf cells.
func mosdepthCells() []CellSpec {
	const t = "mosdepth"
	return []CellSpec{
		{Tool: t, Name: "mosdepth_default", Subcommand: "mosdepth", Need: NeedBAM, Post: PostFile,
			WorkDirOut: true, Compare: "rb.mosdepth.summary.txt",
			OurArgs: []string{"rb", phBAM}},
		{Tool: t, Name: "mosdepth_by_bed", Subcommand: "mosdepth --by", Need: NeedBAM | NeedBED, Post: PostFile,
			WorkDirOut: true, Compare: "rb.mosdepth.summary.txt",
			OurArgs: []string{"--by", phBED, "rb", phBAM}},
		{Tool: t, Name: "mosdepth_fast", Subcommand: "mosdepth --fast-mode", Need: NeedBAM, Post: PostFile,
			WorkDirOut: true, Compare: "rb.mosdepth.summary.txt",
			OurArgs: []string{"--fast-mode", "rb", phBAM}},
	}
}

// htslibCells covers bgzip, tabix, and htsfile.
func htslibCells() []CellSpec {
	return []CellSpec{
		// bgzip: compress a BED (stdout gzip stream), then -d round-trip, then --test.
		{Tool: "bgzip", Name: "bgzip_compress", Subcommand: "bgzip", Need: NeedBED, Post: PostStdoutGzip,
			OurArgs: []string{"-c", phBED}},
		{Tool: "bgzip", Name: "bgzip_decompress", Subcommand: "bgzip -d", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{"-d", "-c", phVCF}},
		{Tool: "bgzip", Name: "bgzip_test", Subcommand: "bgzip --test", Need: NeedVCF, Post: PostNone,
			OurArgs: []string{"--test", phVCF}},

		// tabix: region query over the indexed VCF.
		{Tool: "tabix", Name: "tabix_query", Subcommand: "tabix region", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{phVCF, phVCFRegion}},

		// htsfile: file type identification.
		{Tool: "htsfile", Name: "htsfile_bam", Subcommand: "htsfile", Need: NeedBAM, Post: PostStdout,
			OurArgs: []string{phBAM}},
		{Tool: "htsfile", Name: "htsfile_vcf", Subcommand: "htsfile", Need: NeedVCF, Post: PostStdout,
			OurArgs: []string{phVCF}},
	}
}
