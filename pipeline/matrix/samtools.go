package matrix

// The matrix covers the 40 functional commands in samtools 1.25.
// Compare text directly after provenance filtering and use the upstream
// decoder for BAM output so compression choices do not affect the result.

func init() {
	for _, tc := range []struct{ name, option string }{{"help", "--help"}, {"short_help", "-h"}, {"usage", "-?"}} {
		e := mkSam("dict", "dict_"+tc.name, InputFASTA, ByteExact, tc.option)
		e.ExpectedExit = 1
		Register(e)
	}
	// The 1.25 parser mistakes the documented --UMI for a prefix of
	// --UMI-tag. Use the unambiguous short flag on the oracle side.
	importUMI := mkSam("import", "import_uppercase_umi", InputFASTQ, ByteExact, "--no-PG", "--UMI", "{fastq}")
	importUMI.UpstreamArgs = []string{"--no-PG", "-U", "{fastq}"}
	Register(importUMI)

	Register(mkSam("dict", "dict_alias", InputFASTA, ByteExact, "--alias", "--assembly", "sample", "--species", "human", "--uri", "urn:sample", "--alt", "{dict_alt}", "{fasta}"))
	Register(mkSam("dict", "dict_fastq", InputFASTQ, ByteExact, "--alternative-name", "--no-header", "{fastq}"))
	for _, tc := range []struct{ name, option string }{{"short", "-o"}, {"long", "--output"}} {
		e := mkSam("dict", "dict_output_"+tc.name, InputFASTA, DirContents, "-A", "-H", "-l", "{dict_alt}", "-u", "urn:alt", tc.option, "{out}.dict", "{fasta}")
		e.OutputFiles = []string{".dict"}
		Register(e)
	}

	Register(mkSam("tview", "tview_html", InputBAM, ByteExact, "-d", "H", "-s", "sample1", "-p", "chr1:1,000", "-w", "117", "--reference", "{fasta}", "--verbosity", "0", "{bam}"))
	Register(mkSam("tview", "tview_filtered", InputCRAM, ByteExact, "-d", "T", "-i", "-w", "97", "-p", "chr2:1000-1200", "-s", "rg1", "--input-fmt-option", "filter=mapq>=20 && !flag.dup", "--input-fmt-option", "nthreads=2", "{cram}", "{fasta}"))
	Register(mkSam("tview", "tview_cram_mask", InputCRAM, ByteExact, "-d", "h", "--input-fmt-option", "required_fields=8191", "--input-fmt-option", "decode_md=0", "--input-fmt-option", "reference={fasta}", "-p", "chr1:1500", "{cram}"))
	Register(mkSam("tview", "tview_no_reference", InputBAM, ByteExact, "-d", "t", "--write-index", "-w", "73", "-p", "chr2", "{bam}"))
	// 1.25 passes the index as both arguments with -X. Use its explicit
	// ##idx## syntax to query the identical file pair on the oracle side.
	for _, tc := range []struct {
		name, aln, idx string
		kind           InputKind
	}{{"bai", "{bam}", "{bai}", InputBAM}, {"csi", "{bam}", "{csi}", InputBAM}, {"crai", "{cram}", "{cram_crai}", InputCRAM}} {
		e := mkSam("tview", "tview_"+tc.name, tc.kind, ByteExact, "-d", "T", "-p", "chr1:1400", "-X", tc.aln, tc.idx, "{fasta}")
		e.UpstreamArgs = []string{"-d", "T", "-p", "chr1:1400", tc.aln + "##idx##" + tc.idx, "{fasta}"}
		Register(e)
	}
	// Global option names in the inventory are not all enabled by tview.
	for _, tc := range []struct {
		name string
		args []string
	}{
		{"threads", []string{"--threads", "2"}}, {"input_fmt", []string{"--input-fmt", "bam"}}, {"bad_width", []string{"-d", "T", "-w", "0"}}, {"curses_width", []string{"-d", "C", "-w", "20"}}, {"missing_index", []string{"-d", "T", "-X"}}, {"bad_sample", []string{"-d", "H", "-s", "absent"}}, {"bad_region", []string{"-d", "T", "-p", "chr1:20-1"}}, {"bad_filter", []string{"-d", "T", "-p", "chr1:1000", "--input-fmt-option", "filter=foo"}},
	} {
		e := mkSam("tview", "tview_"+tc.name, InputBAM, ByteExact, append(tc.args, "{bam}")...)
		e.ExpectedExit = 1
		Register(e)
	}

	Register(mkSam("reheader", "reheader_help", InputNone, ByteExact, "--help"))
	Register(mkSam("reheader", "reheader_short_help", InputNone, ByteExact, "-h"))
	usage := mkSam("reheader", "reheader_usage", InputNone, ByteExact, "-?")
	usage.ExpectedExit = 1
	Register(usage)
	// Change a field retained by the decoded comparison, which strips @PG and @CO.
	const editSample = "sed 's/SM:sample1/SM:sample2/'"
	Register(mkSam("reheader", "reheader_command", InputBAM, BAMDecoded, "--no-PG", "--command", editSample, "{bam}"))
	Register(mkSam("reheader", "reheader_bam_header", InputBAM, BAMDecoded, "-P", "{bam_namesorted}", "{bam}"))
	Register(mkSam("reheader", "reheader_cram", InputCRAM, BAMDecoded, "-c", editSample, "{cram}"))
	for _, tc := range []struct{ name, option string }{{"short", "-i"}, {"long", "--in-place"}} {
		e := mkSam("reheader", "reheader_in_place_"+tc.name, InputCRAM, BAMDecoded, tc.option, "-P", "-c", editSample, "{out}.cram")
		e.CopyToOut = map[string]string{"cram": ".cram"}
		e.OutputFiles = []string{".cram"}
		Register(e)
	}

	Register(mkSam("quickcheck", "quickcheck_batch", InputBAM, ByteExact, "-vvv", "{sam}", "{bam}", "{cram}"))
	Register(mkSam("quickcheck", "quickcheck_unmapped", InputFASTQ, ByteExact, "-q", "-v", "-u", "{fastq}", "{fasta}"))

	Register(mkSam("flagstat", "flagstat_json", InputBAM, ByteExact, "-@", "3", "-O", "json", "--write-index", "{bam}"))
	Register(mkSam("flagstat", "flagstat_tsv", InputCRAM, ByteExact, "--threads", "2", "--output-fmt", "TSV", "--verbosity", "0", "{cram}"))
	Register(mkSam("flagstat", "flagstat_filter", InputBAM, ByteExact, "--input-fmt-option", "filter=flag.paired && mapq>=20", "-O", "JSON", "{bam}"))
	Register(mkSam("flagstat", "flagstat_sam", InputSAM, ByteExact, "-O", "tsv", "{sam}"))

	Register(mkSam("idxstats", "idxstats_custom", InputBAM, ByteExact, "-X", "--verbosity", "1", "--write-index", "{bam}", "{bam}.bai"))
	Register(mkSam("idxstats", "idxstats_cram", InputCRAM, ByteExact, "--threads", "2", "--input-fmt-option", "reference={fasta}", "--input-fmt-option", "required_fields=6", "{cram}"))
	scan := mkSam("idxstats", "idxstats_scan", InputBAM, ByteExact, "-@", "3", "{out}.bam")
	scan.CopyToOut = map[string]string{"bam": ".bam"}
	Register(scan)
	filtered := mkSam("idxstats", "idxstats_filter", InputBAM, ByteExact, "--input-fmt-option", "nthreads=2", "--input-fmt-option", "filter=mapq>=30 && !flag.unmap", "{out}.bam")
	filtered.CopyToOut = map[string]string{"bam": ".bam"}
	Register(filtered)

	for _, tc := range []struct {
		name, suffix string
		args         []string
	}{
		{"default", ".bam.bai", nil},
		{"shift", ".bam.csi", []string{"--bai", "-m", "10", "-@", "2"}},
		{"root", ".bam.csi", []string{"--min-shift", "20"}},
		{"last_bai", ".bam.bai", []string{"--csi", "-b"}},
		{"zero", ".bam.bai", []string{"-c", "-m0"}},
	} {
		e := mkSam("index", "index_"+tc.name, InputBAM, AlignmentIndex, append(tc.args, "{out}.bam")...)
		e.CopyToOut = map[string]string{"bam": ".bam"}
		e.OutputFiles = []string{tc.suffix}
		Register(e)
	}
	batch := mkSam("index", "index_multi", InputBAM, AlignmentIndex, "-M", "-c", "--threads", "3", "{out}.bam", "{out}.cram")
	batch.CopyToOut = map[string]string{"bam": ".bam", "cram": ".cram"}
	batch.OutputFiles = []string{".bam.csi", ".cram.crai"}
	Register(batch)
	explicit := mkSam("index", "index_custom", InputBAM, AlignmentIndex, "--output", "{out}.custom.csi", "--csi", "{bam}")
	explicit.OutputFiles = []string{".custom.csi"}
	Register(explicit)

	// Check compressed payloads after decoding and their uncompressed
	// sequence offsets. The CLI tests also seek via each .gzi sidecar.
	extracted := mkSam("faidx", "faidx_compressed", InputFASTA, ByteExact, "--output", "{out}.fa.gz", "--write-index", "--output-fmt-option", "level=1", "--threads", "2", "--length", "41", "--region-file", "{fa_regions}", "--reverse-complement", "--mark-strand", "sign", "--continue", "{fasta}", "chr3:12-90001")
	extracted.OutputFiles = []string{".fa.gz", ".fa.gz.fai"}
	Register(extracted)
	custom := mkSam("faidx", "faidx_index", InputFASTA, ByteExact, "-o", "{out}.custom.fai", "{fasta}")
	custom.OutputFiles = []string{".custom.fai"}
	Register(custom)
	fastq := mkSam("faidx", "faidx_fastq", InputFASTQ, ByteExact, "-f", "-c", "-r", "{fq_regions}", "-@", "2", "-o", "{out}.fastq", "--write-index", "{out}.fq", "read000002/1")
	fastq.CopyToOut = map[string]string{"fastq": ".fq"}
	fastq.OutputFiles = []string{".fastq", ".fastq.fai"}
	Register(fastq)
	fqOut := mkSam("fqidx", "fqidx_indexed", InputFASTQ, ByteExact, "-o", "{out}.fq.gz", "--write-index", "--output-fmt-option", "level=3", "-@", "2", "-c", "-i", "--mark-strand", "sign", "-n", "13", "-r", "{fq_regions}", "--fai-idx", "{out}.input.fai", "{out}.input.fq", "read000002/1")
	fqOut.CopyToOut = map[string]string{"fastq": ".input.fq"}
	fqOut.OutputFiles = []string{".fq.gz", ".fq.gz.fai", ".input.fai"}
	Register(fqOut)
	fqRecords := mkSam("fqidx", "fqidx_regions", InputFASTQ, ByteExact, "--region-file", "{fq_regions}", "--reverse-complement", "--mark-strand", "custom,F,R", "--continue", "--threads", "2", "--output", "{out}.extracted", "--length", "0", "{out}.fq", "missing", "read000010/1")
	fqRecords.CopyToOut = map[string]string{"fastq": ".fq"}
	fqRecords.OutputFiles = []string{".extracted"}
	Register(fqRecords)
	for _, cmd := range []string{"faidx", "fqidx"} {
		args := []string{"--fai-idx", "{out}.custom.fai", "--gzi-idx", "{out}.custom.gzi", "-o", "{out}.extracted", "{out}.fq.gz", "longread:64800-66400"}
		if cmd == "faidx" {
			args = append([]string{"--fastq"}, args...)
		}
		e := mkSam(cmd, cmd+"_bgzf_sidecars", InputFASTQ, ByteExact, args...)
		e.CopyToOut = map[string]string{"long_fastq_bgzf": ".fq.gz"}
		e.OutputFiles = []string{".custom.fai", ".custom.gzi", ".extracted"}
		Register(e)
	}

	Register(mkSam("ampliconstats", "ampliconstats_default", InputBAM, ByteExact, "{primers}", "{bam}"))
	Register(mkSam("ampliconstats", "ampliconstats_combined", InputCRAM, ByteExact, "--min-depth", "1,2,10", "--pos-margin", "18", "--depth-bin", "0.1", "--tcoord-bin", "5", "--tcoord-min-count", "1", "--threads", "2", "--reference", "{fasta}", "--use-sample-name", "{primers}", "{bam}", "{cram}"))
	report := mkSam("ampliconstats", "ampliconstats_single", InputCRAM, ByteExact, "--input-fmt", "cram", "--input-fmt-option", "reference={fasta}", "--single-ref", "--flag-filter", "UNMAP", "--flag-require", "0", "--max-amplicons", "2", "--max-amplicon-length", "500", "--tlen-adjust", "1", "-c", "1", "-o", "{out}.tsv", "{single_primers}", "{cram}")
	report.OutputFiles = []string{".tsv"}
	Register(report)

	Register(mkSam("ampliconclip", "ampliconclip_default", InputBAM, BAMDecoded,
		"-b", "{primers}", "--no-PG", "--output-fmt-option", "level=1", "{bam}"))
	Register(mkSam("ampliconclip", "ampliconclip_both", InputCRAM, ByteExact,
		"-b", "{primers}", "--no-PG", "--output-fmt", "sam", "--soft-clip", "--strand", "--both-ends",
		"--original", "--keep-tag", "--tolerance", "8", "--clipped", "--no-excluded",
		"--input-fmt-option", "reference={fasta}", "-@", "2", "{cram}"))
	Register(mkSam("ampliconclip", "ampliconclip_hard", InputBAM, BAMDecoded,
		"-b", "{primers}", "--no-PG", "--hard-clip", "--fail", "--fail-len", "136",
		"--unmap-len", "125", "--threads", "2", "-u", "{bam}"))
	// The CLI parity test compares -f statistics after stripping the
	// invocation line, which contains per-run output paths.
	clip := mkSam("ampliconclip", "ampliconclip_filtered", InputCRAM, ByteExact,
		"-b", "{primers}", "--no-PG", "--strand", "--both-ends", "--filter-len", "115",
		"-O", "sam", "-o", "{out}.sam", "--rejects-file", "{out}.reject.sam",
		"--primer-counts", "{out}.counts", "-f", "{out}.stats", "--reference", "{fasta}", "--verbosity", "2", "{cram}")
	clip.OutputFiles = []string{".sam", ".reject.sam", ".counts"}
	Register(clip)
	clipFilter := mkSam("ampliconclip", "ampliconclip_input_filter", InputBAM, ByteExact,
		"--no-PG", "-b", "{primers}", "--write-index", "--hard-clip", "--soft-clip", "-O", "sam", "-o", "{out}.sam",
		"--input-fmt-option", "filter=mapq>=30 && !flag.dup", "--input-fmt-option", "nthreads=2", "--primer-counts", "{out}.counts", "{bam}")
	clipFilter.OutputFiles = []string{".sam", ".counts"}
	Register(clipFilter)
	Register(mkSam("ampliconclip", "ampliconclip_cram_fields", InputCRAM, ByteExact,
		"--no-PG", "-b", "{primers}", "--input-fmt-option", "required_fields=255", "-@", "2", "-O", "sam", "{cram}"))
	Register(mkSam("ampliconclip", "ampliconclip_cram_tags", InputCRAM, ByteExact,
		"--no-PG", "-b", "{primers}", "--input-fmt-option", "decode_md=0", "--input-fmt-option", "filter=mapq>30", "--both-ends", "--clipped", "--keep-tag", "-O", "sam", "{embedded_cram}"))

	Register(mkSam("checksum", "checksum_default", InputBAM, ByteExact, "{bam}"))
	Register(mkSam("checksum", "checksum_fields", InputBAM, ByteExact, "-PCMOqvT", "-N", "1000", "-t", "*", "-F", "SUPPLEMENTARY", "{bam}"))
	Register(mkSam("checksum", "checksum_all", InputCRAM, ByteExact, "--all", "--threads", "2", "--input-fmt-option", "reference={fasta}", "{cram}"))
	Register(mkSam("checksum", "checksum_legacy", InputBAM, ByteExact, "-VB", "-M", "--flag-mask", "0xfff", "{bam}"))
	depadHelp := mkSam("depad", "depad_help", InputNone, ByteExact, "-?")
	depadHelp.ExpectedExit = 1
	Register(depadHelp)
	Register(mkSam("depad", "depad_uncompressed", InputSAM, BAMDecoded, "-S", "-u", "--no-PG", "-T", "{fasta}", "{sam}"))
	Register(mkSam("depad", "depad_cram", InputBAM, BAMDecoded, "-C", "--no-PG", "--reference", "{fasta}", "--verbosity", "0", "{bam}"))
	Register(mkSam("depad", "depad_filtered", InputCRAM, ByteExact, "--input-fmt-option", "filter=mapq>=20 && !flag.dup", "--input-fmt-option", "decode_md=0", "--input-fmt-option", "nthreads=2", "--output-fmt", "sam", "--no-PG", "-T", "{fasta}", "{cram}"))
	Register(mkSam("depad", "depad_bgzf_sam", InputBAM, BGZFDecoded, "--no-PG", "-T", "{fasta}", "--output-fmt", "sam,level=1", "{bam}"))
	Register(mkSam("depad", "depad_fastq", InputBAM, ByteExact, "--no-PG", "-T", "{fasta}", "--output-fmt", "fastq,fastq_rnum", "--output-fmt-option", "fastq_aux=RG", "{bam}"))
	Register(mkSam("depad", "depad_fasta", InputBAM, ByteExact, "--no-PG", "--reference", "{fasta}", "--output-fmt", "fasta", "{bam}"))
	depadFile := mkSam("depad", "depad_indexed", InputBAM, BAMDecoded, "--no-PG", "--write-index", "-o", "{out}.bam", "--output-fmt", "bam", "--output-fmt-option", "level=2", "-T", "{fasta}", "{bam}")
	depadFile.OutputFiles = []string{".bam"}
	Register(depadFile)
	Register(mkSam("depad", "depad_bam", InputBAM, BAMDecoded, "--no-PG", "-1", "-T", "{fasta}", "{bam}"))
	Register(mkSam("depad", "depad_text", InputBAM, ByteExact, "--no-PG", "-s", "--reference", "{fasta}", "{bam}"))
	Register(mkSam("cram-size", "cram_size", InputCRAM, ByteExact, "{cram}"))
	Register(mkSam("cram-size", "cram_size_detail", InputCRAM, ByteExact, "--verbose", "--encodings", "{cram}"))
	Register(mkSam("cram-size", "cram_size_encodings", InputCRAM, ByteExact, "-e", "--input-fmt-option", "required_fields=6", "{cram}"))
	for _, tc := range []struct{ name, option string }{{"short", "-o"}, {"long", "--output"}} {
		e := mkSam("cram-size", "cram_size_output_"+tc.name, InputCRAM, DirContents, "-v", "-e", "--verbosity", "0", "--write-index", tc.option, "{out}.txt", "{cram}")
		e.OutputFiles = []string{".txt"}
		Register(e)
	}
	Register(mkSam("reference", "reference_md", InputCRAM, ByteExact, "-q", "-@2", "{cram}"))
	Register(mkSam("reference", "reference_region", InputCRAM, ByteExact, "--quiet", "--region", "chr1:10-850", "{cram}"))
	Register(mkSam("reference", "reference_embedded", InputCRAM, ByteExact, "--embedded", "--threads", "2", "{embedded_cram}"))
	Register(mkSam("reference", "reference_embedded_region", InputCRAM, ByteExact, "-e", "-q", "-r", "chr2:1500-100500", "{embedded_cram}"))
	refOut := mkSam("reference", "reference_file", InputBAM, DirContents, "-@", "2", "-o", "{out}.fa", "-r", "chr1:1-1000", "--verbosity", "0", "--write-index", "{bam}")
	refOut.OutputFiles = []string{".fa"}
	Register(refOut)
	embedOut := mkSam("reference", "reference_embedded_file", InputCRAM, DirContents, "-eq", "--output", "{out}.fa", "{embedded_cram}")
	embedOut.OutputFiles = []string{".fa"}
	Register(embedOut)
	missingEmbed := mkSam("reference", "reference_missing_embedded", InputCRAM, ByteExact, "-e", "{cram}")
	missingEmbed.ExpectedExit = 255
	Register(missingEmbed)
	unknownRegion := mkSam("reference", "reference_unknown_contig", InputBAM, ByteExact, "-r", "missing_contig", "{bam}")
	unknownRegion.ExpectedExit = 255
	Register(unknownRegion)
	Register(mkSam("reference", "reference_all_targets", InputBAM, ByteExact, "-r", ".", "{bam}"))
	Register(mkSam("reference", "reference_unplaced_bam", InputBAM, ByteExact, "-r", "*", "{bam}"))
	Register(mkSam("reference", "reference_unplaced_cram", InputCRAM, ByteExact, "-r", "*", "{cram}"))
	Register(mkSam("reference", "reference_embedded_all", InputCRAM, ByteExact, "-e", "-r", ".", "{embedded_cram}"))
	Register(mkSam("collate", "collate_standard", InputBAM, BAMDecoded, "-O", "--no-PG", "-n", "4", "-@2", "{bam}"))
	Register(mkSam("collate", "collate_text", InputCRAM, ByteExact, "-O", "--no-PG", "--output-fmt", "sam", "--reference", "{fasta}", "-n", "7", "{cram}"))
	Register(mkSam("reset", "reset_bgzf_sam", InputSAM, BGZFDecoded, "-O", "sam.gz", "--no-PG", "--threads", "2", "--keep-tag", "RG", "{sam}"))
	resetFile := mkSam("reset", "reset_filtered_file", InputCRAM, BAMDecoded, "--no-PG", "--input-fmt-option", "filter=mapq>=20 && !flag.unmap", "--reference", "{fasta}", "--threads", "2", "--remove-tag", "BC,", "--output-fmt", "bam,level=1", "-o", "{out}.bam", "{cram}")
	resetFile.OutputFiles = []string{".bam"}
	Register(resetFile)
	Register(mkSam("reset", "reset_mask", InputCRAM, ByteExact, "--no-PG", "--input-fmt-option", "required_fields=1539", "--input-fmt-option", "nthreads=2", "--input-fmt-option", "reference={fasta}", "-x", "^", "{cram}"))
	Register(mkSam("reset", "reset_no_md", InputCRAM, ByteExact, "--no-PG", "--input-fmt-option", "decode_md=0", "--reference", "{fasta}", "--keep-tag", "NM,MD,RG", "{cram}"))
	Register(mkSam("reset", "reset_cram", InputBAM, BAMDecoded, "--no-PG", "--output-fmt", "cram", "--output-fmt-option", "no_ref=1", "--dupflag", "--no-RG", "{bam}"))
	for _, tc := range []struct {
		name string
		args []string
	}{{"duplicate", []string{"--no-PG", "--no-PG"}}, {"invalid_tag", []string{"-x", "XYZ"}}} {
		e := mkSam("reset", "reset_"+tc.name, InputBAM, ByteExact, append(tc.args, "{bam}")...)
		e.ExpectedExit = 1
		Register(e)
	}
	Register(mkSam("reset", "reset_plain", InputBAM, ByteExact, "--no-PG", "{bam}"))
	Register(mkSam("reset", "reset_tags", InputCRAM, ByteExact, "--no-PG", "--reject-PG", "samtools", "--keep-tag", "RG,NM", "--dupflag", "-T", "{fasta}", "-@2", "{cram}"))
	Register(mkSam("reset", "reset_bam", InputBAM, BAMDecoded, "--no-PG", "--no-RG", "-x", "BC", "-O", "bam", "--output-fmt-option", "level=1", "{bam}"))
	Register(mkSam("bedcov", "bedcov_header", InputBAM, ByteExact, "-H", "-c", "-d", "0", "-Q", "20", "--write-index", "{bed}", "{bam}"))
	Register(mkSam("bedcov", "bedcov_joint", InputCRAM, ByteExact, "--input-fmt-option", "reference={fasta}", "--verbosity", "0", "-X", "-H", "-c", "-d", "0", "--min-mq", "20", "{bedcov_regions}", "{bam}", "{cram}", "{bam}.bai", "{cram}.crai"))
	Register(mkSam("bedcov", "bedcov_filter", InputBAM, ByteExact, "--input-fmt-option", "filter=mapq>=20 && !flag.dup", "-g", "DUP", "-G", "SECONDARY", "-c", "-d", "4", "--max-depth", "2", "{bedcov_regions}", "{bam}"))
	Register(mkSam("bedcov", "bedcov_filter_cram", InputCRAM, ByteExact, "--input-fmt-option", "filter=mapq>30", "--reference", "{fasta}", "-j", "-c", "{bedcov_regions}", "{cram}"))
	Register(mkSam("bedcov", "bedcov_fields", InputCRAM, ByteExact, "--input-fmt-option", "required_fields=6", "-c", "{bedcov_regions}", "{cram}"))
	Register(mkSam("bedcov", "bedcov_aux", InputCRAM, ByteExact, "--input-fmt-option", "required_fields=2080", "--input-fmt-option", "filter=[NM]>0", "--reference", "{fasta}", "-c", "{bedcov_regions}", "{cram}"))
	Register(mkSam("bedcov", "bedcov_tags_only", InputCRAM, ByteExact, "--input-fmt-option", "required_fields=2048", "--input-fmt-option", "filter=exists([NM])", "-c", "{bedcov_regions}", "{cram}", "{embedded_cram}"))
	unsupportedMask := mkSam("bedcov", "bedcov_bad_mask", InputBAM, ByteExact, "-G", "4096", "{bed}", "{bam}")
	unsupportedMask.ExpectedExit = 1
	Register(unsupportedMask)
	Register(mkSam("bedcov", "bedcov_counts", InputBAM, ByteExact, "-cd2", "-Q20", "{bed}", "{bam}"))
	Register(mkSam("bedcov", "bedcov_multi", InputCRAM, ByteExact, "--reference", "{fasta}", "-j", "-c", "-g", "DUP", "-G", "SECONDARY", "{bed}", "{bam}", "{cram}"))
	Register(mkSam("bedcov", "bedcov_custom", InputBAM, ByteExact, "-X", "--max-depth", "5", "--min-MQ", "10", "{bed}", "{bam}", "{bam}.bai"))
	Register(mkSam("fasta", "fasta_bam", InputBAM, ByteExact, "{bam}"))
	Register(mkSam("fasta", "fasta_tags", InputBAM, ByteExact, "-@2", "-T", "*", "-n", "-F0", "{bam}"))
	Register(mkSam("fasta", "fasta_cram", InputCRAM, ByteExact, "-t", "-N", "--reference", "{fasta}", "{cram}"))
	Register(mkSam("samples", "samples_help", InputBAM, ByteExact, "-?"))
	references := mkSam("samples", "samples_file", InputBAM, ByteExact, "-h", "-i", "-F", "{sample_references}", "-X", "-o", "{out}.tsv", "{bam}", "{cram}", "{bam}.bai", "{cram}.crai")
	references.OutputFiles = []string{".tsv"}
	Register(references)
	Register(mkSam("samples", "samples_refs", InputBAM, ByteExact, "-hi", "-f", "{fasta}", "{bam}", "{cram}"))
	Register(mkSam("samples", "samples_tag", InputBAM, ByteExact, "-h", "-T", "PL", "-Xi", "{bam}", "{bam}.bai"))
	Register(mkSam("head", "head_decode_md", InputCRAM, ByteExact, "-T", "{fasta}", "--input-fmt-option", "decode_md=0", "--verbosity", "2", "-@2", "-n4", "{cram}"))
	Register(mkSam("head", "head_header_reference", InputCRAM, ByteExact, "-h0", "-n4", "{cram}"))
	Register(mkSam("head", "head_default", InputBAM, ByteExact, "{bam}"))
	Register(mkSam("head", "head_records", InputBAM, ByteExact, "-h0", "-n3", "-@", "2", "{bam}"))
	Register(mkSam("head", "head_cram", InputCRAM, ByteExact, "--headers", "2", "--records", "5", "--reference", "{fasta}", "--threads", "2", "{cram}"))
	Register(mkSam("flags", "flags_table", InputNone, ByteExact))
	Register(mkSam("flags", "flags_numbers", InputNone, ByteExact, "0", "012", "0xfff", "65535"))
	Register(mkSam("flags", "flags_names", InputNone, ByteExact, "read2,PAIRED,read2", "QCFAIL,dup"))
	Register(samtoolsViewMatrix()...)
	Register(samtoolsSortMatrix()...)
	Register(samtoolsStatsFamily()...)
	Register(samtoolsDepthFamily()...)
	Register(samtoolsDecodeText()...)
	Register(samtoolsBinaryOutputSkips()...)
}

// samtoolsViewMatrix is the big `view` flag sweep over BAM and CRAM, all decoded
// to SAM/count text. -s (subsample) is a documented Skip because our RNG read
// selection differs from htslib's even at a fixed seed.
func samtoolsViewMatrix() []Entry {
	bam := ExpandSpec{
		Tool:           "samtools",
		Subcommand:     "view",
		UsesSubcommand: true,
		Input:          InputBAM,
		Compare:        ByteExact,
		BaseArgs:       []string{"{bam}"},
		Flags: []Flag{
			{Name: "-h", Bool: true},                        // SAM with header (decoded text)
			{Name: "-H", Bool: true},                        // header only
			{Name: "-c", Bool: true},                        // count
			{Name: "-q", Values: []string{"20", "30"}},      // MAPQ filter
			{Name: "-f", Values: []string{"0x2", "0x10"}},   // require flag bits
			{Name: "-F", Values: []string{"0x100", "0x10"}}, // exclude flag bits
			{Name: "-L", Values: []string{"{bed}"}},         // overlap a BED region set
		},
		Combos: []Combo{
			{Name: "count_q30", Flags: []string{"-c", "-q", "30"}},
			{Name: "count_L", Flags: []string{"-c", "-L", "{bed}"}},
			{Name: "f2_F256_q20_count", Flags: []string{"-f", "0x2", "-F", "0x100", "-q", "20", "-c"}},
			{Name: "header_plus_body", Flags: []string{"-h", "-q", "20"}},
		},
	}.Expand()
	for i := range bam {
		bam[i].Name = "view_bam_" + bam[i].Name
	}

	// Region queries (require the index): a contig and a sub-range.
	region := []Entry{
		mkSam("view", "view_region_contig", InputBAM, ByteExact, "{bam}", "chr1"),
		mkSam("view", "view_region_range", InputBAM, ByteExact, "{bam}", "chr1:1-5000"),
		mkSam("view", "view_region_count", InputBAM, ByteExact, "-c", "{bam}", "chr2"),
	}

	// CRAM: same flag ideas, plus the reference (-T). Decoded to SAM text.
	cram := []Entry{
		mkSam("view", "view_cram_body", InputCRAM, ByteExact, "-T", "{fasta}", "{cram}"),
		mkSam("view", "view_cram_header", InputCRAM, ByteExact, "-H", "-T", "{fasta}", "{cram}"),
		mkSam("view", "view_cram_count", InputCRAM, ByteExact, "-c", "-T", "{fasta}", "{cram}"),
		mkSam("view", "view_cram_q30", InputCRAM, ByteExact, "-q", "30", "-T", "{fasta}", "{cram}"),
		func() Entry {
			e := mkSam("view", "view_cram_decode_sam_heavy", InputCRAM, ByteExact, "-T", "{fasta}", "{cram}")
			e.Heavy = true
			return e
		}(),
	}

	// Subsample with a fixed seed: our subsample now ports htslib's exact
	// name-hash RNG (Wang/X31 hash + glibc rand), so at a fixed seed the
	// selected read SET — and the headerless-SAM stdout — is byte-identical to
	// upstream (fixed by the samtools agent; previously a documented Skip).
	subsample := []Entry{{
		Tool: "samtools", Subcommand: "view", UsesSubcommand: true,
		Name: "view_subsample_seed", Input: InputBAM, Compare: ByteExact,
		Args: []string{"-s", "11.5", "{bam}"},
	}}

	out := append(bam, region...)
	out = append(out, cram...)
	out = append(out, subsample...)
	return out
}

// samtoolsSortMatrix exercises sort. Name sort fully orders records so the
// decoded SAM is byte-exact. Coordinate sort is verified order-insensitively via
// `view -c` on the result is not expressible in one command, so the coord-decode
// entry is a documented Skip recording the equal-coordinate tie-break difference
// (our sort orders records at an identical (rname,pos) differently from htslib).
func samtoolsSortMatrix() []Entry {
	return []Entry{
		mkSam("sort", "sort_name_sam", InputBAM, ByteExact, "-n", "-O", "sam", "{bam}"),
		mkSam("sort", "sort_byname_tag", InputBAM, ByteExact, "-N", "-O", "sam", "{bam}"),
		func() Entry {
			e := mkSam("sort", "sort_name_sam_heavy", InputBAM, ByteExact, "-n", "-O", "sam", "{bam}")
			e.Heavy = true
			return e
		}(),
		// Coordinate sort: our coordCmp now matches htslib's tie-break exactly
		// (refID, pos, then reverse-flag), so records at an identical (rname,pos)
		// are emitted in upstream order and the decoded SAM is byte-exact (fixed
		// by the samtools agent; previously a documented Skip).
		mkSam("sort", "sort_coord_sam", InputBAM, ByteExact, "-O", "sam", "{bam}"),
	}
}

// samtoolsStatsFamily covers the report subcommands whose output is plain text
// and byte-exact after provenance stripping: flagstat, idxstats, stats,
// quickcheck, dict.
func samtoolsStatsFamily() []Entry {
	return []Entry{
		mkSam("flagstat", "flagstat", InputBAM, ByteExact, "{bam}"),
		mkSam("idxstats", "idxstats", InputBAM, ByteExact, "{bam}"),
		mkSam("stats", "stats", InputBAM, ByteExact, "{bam}"),
		mkSam("quickcheck", "quickcheck", InputBAM, ByteExact, "{bam}"),
		mkSam("dict", "dict", InputFASTA, ByteExact, "{fasta}"),
		func() Entry {
			e := mkSam("stats", "stats_heavy", InputBAM, ByteExact, "{bam}")
			e.Heavy = true
			return e
		}(),
	}
}

// samtoolsDepthFamily covers depth and coverage, both tab-text output.
func samtoolsDepthFamily() []Entry {
	depth := ExpandSpec{
		Tool: "samtools", Subcommand: "depth", UsesSubcommand: true,
		Input: InputBAM, Compare: ByteExact, BaseArgs: []string{"{bam}"},
		Flags: []Flag{
			{Name: "-a", Bool: true},                // all positions
			{Name: "-r", Values: []string{"chr1"}},  // region
			{Name: "-b", Values: []string{"{bed}"}}, // BED-restricted
		},
		Combos: []Combo{
			{Name: "all_region", Flags: []string{"-a", "-r", "chr1:1-4000"}},
			{Name: "all_bed", Flags: []string{"-a", "-b", "{bed}"}},
		},
	}.Expand()
	for i := range depth {
		depth[i].Name = "depth_" + depth[i].Name
	}
	depth = append(depth,
		mkSam("coverage", "coverage", InputBAM, ByteExact, "{bam}"),
		mkSam("coverage", "coverage_region", InputBAM, ByteExact, "-r", "chr1", "{bam}"),
		// depth -Q (min mapping quality) now matches upstream's letter assignment
		// and filtering exactly and is byte-exact (the old -q/-Q swap is fixed).
		mkSam("depth", "depth_mapq_filter", InputBAM, ByteExact, "-Q", "20", "{bam}"),
		// depth -q (min BASE quality): now byte-exact. When a covered interior
		// position's only base is filtered out by -q, upstream emits that
		// position with depth 0 (e.g. `chr1 8 0`); our port now does the same
		// (the read still spans the position even when every base there fails
		// the base-quality filter). The interior-zero-depth gap is fixed.
		mkSam("depth", "depth_baseq_filter", InputBAM, ByteExact, "-q", "10", "{bam}"),
	)
	return depth
}

// samtoolsDecodeText covers the remaining subcommands whose parity is observable
// as text in one command: mpileup, calmd, consensus, fastq/fasta, cat, tview.
func samtoolsDecodeText() []Entry {
	return []Entry{
		// calmd writes SAM to stdout (NM/MD recomputed against the reference).
		mkSam("calmd", "calmd", InputBAM, ByteExact, "{bam}", "{fasta}"),
		// consensus emits a FASTA/FASTQ consensus; default FASTA matches.
		mkSam("consensus", "consensus", InputBAM, ByteExact, "{bam}"),
		mkSam("consensus", "consensus_region", InputBAM, ByteExact, "-r", "chr1:1-2000", "{bam}"),
		// fastq / fasta: BAM -> FASTQ/FASTA text.
		mkSam("fastq", "fastq", InputBAM, ByteExact, "{bam}"),
		mkSam("fastq", "fastq_n", InputBAM, ByteExact, "-n", "{bam}"),
		func() Entry {
			e := mkSam("fastq", "fastq_heavy", InputBAM, ByteExact, "{bam}")
			e.Heavy = true
			return e
		}(),
		// tview in text mode (-d T) renders an ASCII alignment view; byte-exact.
		mkSam("tview", "tview_text", InputBAM, ByteExact, "-d", "T", "{bam}", "{fasta}"),

		// mpileup: now byte-exact. Upstream emits a row for every position any
		// read physically spans (the pileup iterator yields it regardless of
		// the -Q base-quality filter), including interior zero-depth positions
		// whose only base is filtered out, e.g. `chr1 8 A 0 * *`. Our port now
		// emits those rows too. The interior-zero-depth gap is fixed.
		mkSam("mpileup", "mpileup_pileup", InputBAM, ByteExact, "-f", "{fasta}", "{bam}"),

		// cat: concatenates BAMs into a BAM. The decoded record stream is
		// compared (BAMDecoded) since the BGZF framing is not byte-comparable.
		{
			Tool: "samtools", Subcommand: "cat", UsesSubcommand: true,
			Name: "cat_concat", Input: InputBAM, Compare: BAMDecoded,
			Args: []string{"-o", "-", "{bam}", "{bam}"},
		},
	}
}

// samtoolsBinaryOutputSkips records the subcommands that emit BGZF BAM/CRAM and
// — unlike view/sort/calmd/consensus — do NOT honour `-O sam` to produce a
// decodable text stream, so their parity cannot be expressed byte-exact in the
// single-command runner. Each Skip spells out the concrete reason; where the
// decoded DATA was verified correct out-of-band it is noted, and where the data
// itself diverges that is flagged for the samtools agent.
func samtoolsBinaryOutputSkips() []Entry {
	// bamOut builds an entry whose stdout is BGZF BAM; the runner decodes both
	// sides through `samtools view -h` (BAMDecoded) and compares the SAM, so the
	// klauspost-vs-htslib framing difference is bypassed and only the records
	// are compared. Both sides emit BAM to stdout (no -O sam, which our port
	// ignored anyway), so the decode is symmetric.
	bamOut := func(name string, argv ...string) Entry {
		return Entry{
			Tool: "samtools", Subcommand: name, UsesSubcommand: true,
			Name: "samtools_" + name, Input: InputBAM, Compare: BAMDecoded, Args: argv,
		}
	}
	return []Entry{
		// markdup: duplicate marking is byte-identical once decoded.
		bamOut("markdup", "{bam}", "-"),
		bamOut("rmdup", "--no-PG", "{bam}", "-"),
		mkSam("rmdup", "rmdup_single", InputBAM, BAMDecoded, "-s", "--no-PG", "--output-fmt", "bam", "--output-fmt-option", "level=0", "--verbosity", "1", "{bam}", "-"),
		mkSam("rmdup", "rmdup_force", InputCRAM, BAMDecoded, "-S", "--no-PG", "--reference", "{fasta}", "--input-fmt-option", "filter=mapq>=20", "{cram}", "-"),
		// fixmate needs name-collated input; the {bam_namesorted} fixture is a
		// `samtools sort -n` of the reads. Output BAM is decoded and compared.
		bamOut("fixmate", "{bam_namesorted}", "-"),
		bamOut("addreplacerg", "-r", `ID:x\tSM:y`, "{bam}", "-"),
		// merge of the fixture with itself collides on read-group ID 'rg1';
		// upstream disambiguates by renaming the duplicate (rg1 -> rg1-<8 hex>)
		// via a seeded drand48 draw and retagging that input's records. With a
		// fixed -s seed our port reproduces the suffix byte-for-byte (the @PG
		// provenance, which upstream also renumbers, is dropped by BAMDecoded).
		bamOut("merge", "-s", "1", "-f", "-", "{bam}", "{bam}"),
		bamOut("reheader", "-c", "cat", "{bam}"),
		// split writes one BGZF BAM per read group. The fixture carries a single
		// read group (rg1), so split emits out_rg1.bam under each side's out dir;
		// the runner decodes both through samtools view (BAMDecoded) and compares
		// the records, bypassing BGZF framing and the @PG provenance line.
		{
			Tool: "samtools", Subcommand: "split", UsesSubcommand: true,
			Name: "samtools_split", Input: InputBAM, Compare: BAMDecoded,
			Args:        []string{"-f", "{out}_%!.bam", "{bam}"},
			OutputFiles: []string{"_rg1.bam"},
		},
		// Plain import writes SAM to stdout. Only decode explicit binary outputs.
		mkSam("import", "import", InputFASTQ, ByteExact, "--no-PG", "{fastq}"),
		mkSam("import", "import_indices", InputFASTQPaired, ByteExact, "--no-PG", "--r1", "{fastq1}", "--r2", "{fastq2}", "--i1", "{fastq1}", "--i2", "{fastq2}", "-b", "--barcode-tag", "XB", "--quality-tag", "XQ", "--rg-line", "ID:run", "-r", "SM:test", "--order", "XI:8"),
		mkSam("import", "import_casava", InputFASTQ, ByteExact, "--no-PG", "-s", "{fastq}", "-i", "-U", "--UMI-tag", "ZU", "-E", "-T", "*", "--rg", "test", "-o", "-"),
		mkSam("import", "import_bam", InputFASTQPaired, BAMDecoded, "--no-PG", "--allow-empty", "--umi", "-1", "{fastq1}", "-2", "{fastq2}", "-R", "sample", "-O", "bam", "-u", "-@", "2", "--write-index"),
		mkSam("import", "import_name2", InputFASTQ, BAMDecoded, "--no-PG", "--name2", "--umi", "--verbosity", "1", "--threads", "2", "--input-fmt-option", "fastq_aux", "--output-fmt", "bam", "--output-fmt-option", "level=1", "-0", "{fastq}"),
		mkSam("import", "import_sra", InputFASTQ, ByteExact, "--no-PG", "-N", "-T", "RG,NM", "{fastq}"),
		// phase: the default (no -b) text report — the entire PS/M/FL/// phasing
		// result AND the EV supporting-read lines — is byte-exact against upstream.
		// Matching the EV-line order required reproducing two khash details that
		// drive the unstable ks_introsort_rseq permutation of equal-vpos frags:
		// (1) the KHASH_MAP_INIT_INT64 hash kh_int64_hash_func (key>>33 ^ key ^
		// key<<11), not the raw low 32 bits, so the initial bucket of each key
		// matches; and (2) carrying ONE fragment table across all references with
		// update_vpos(0x7fffffff) at each chromosome boundary (phase.c uses a single
		// continuous pileup), so n_buckets grows identically instead of resetting
		// per chromosome. With both in place the report is byte-identical end to end.
		{
			Tool: "samtools", Subcommand: "phase", UsesSubcommand: true,
			Name: "samtools_phase", Input: InputBAM, Compare: ByteExact,
			Args: []string{"{bam}"},
		},
	}
}

// mkSam builds a samtools entry (UsesSubcommand=true) with the shared Args used
// for both sides. name is the unique-within-tool label (it is prefixed with
// "samtools_" for the report).
func mkSam(sub, name string, input InputKind, cmp CompareMode, args ...string) Entry {
	return Entry{
		Tool: "samtools", Subcommand: sub, UsesSubcommand: true,
		Name: "samtools_" + name, Input: input, Compare: cmp, Args: args,
	}
}
