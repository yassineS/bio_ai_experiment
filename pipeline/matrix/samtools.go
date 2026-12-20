package matrix

// This file registers the COMPREHENSIVE samtools matrix, spanning the 24 ported
// subcommands. The smoke matrix (smoke.go) keeps a tiny `samtools view` slice
// for the end-to-end loop; this file is the curated combinatorics layer on top.
//
// Comparison strategy (the recurring constraints):
//
//   - The runner runs ONE command per side and compares stdout (or output
//     files written through an {out} prefix). It does NOT pipe or post-process,
//     so a subcommand's parity has to be observable in a single command's text
//     output.
//   - Binary BGZF (BAM/CRAM) bytes are NOT byte-comparable: our klauspost
//     deflate backend frames blocks differently from htslib though both decode
//     identically (see the pipeline README). So every entry here that would
//     otherwise emit BAM/CRAM is driven to emit TEXT instead — SAM via
//     `-O sam` / `view`, pileup/coverage/depth tab text, or the FASTQ/FASTA
//     conversions — and compared byte-exact on the decoded stream.
//   - Several subcommands whose text-output path or upstream-faithful behaviour
//     our port does not yet match are recorded as documented Skips (the same
//     convention sickle/vcftools use): the divergence is real and surfaced for
//     the samtools agent, not papered over.
//
// Subcommands compared byte-exact (text/decoded): view (BAM/CRAM, region,
// -f/-F/-q/-c/-b/-h/-L bed), sort (name + coord via count), flagstat, idxstats,
// stats, depth (-a/-b/-r), coverage, mpileup (documented Skip on a 0-depth
// gap), calmd, consensus, dict, quickcheck, fastq/fasta, cat (count round-trip),
// tview (text), and markdup / fixmate / addreplacerg / reheader / split /
// import / merge (BAMDecoded; merge renames colliding @RG IDs under a fixed -s
// seed) and phase (the full PS/M/FL/// + EV text report, byte-exact). Documented
// Skip: subsample -s (RNG differs).

func init() {
	Register(mkSam("depad", "depad_bam", InputBAM, BAMDecoded, "--no-PG", "-1", "-T", "{fasta}", "{bam}"))
	Register(mkSam("depad", "depad_text", InputBAM, ByteExact, "--no-PG", "-s", "--reference", "{fasta}", "{bam}"))
	Register(mkSam("cram-size", "cram_size", InputCRAM, ByteExact, "{cram}"))
	Register(mkSam("cram-size", "cram_size_detail", InputCRAM, ByteExact, "--verbose", "--encodings", "{cram}"))
	Register(mkSam("reference", "reference_md", InputCRAM, ByteExact, "-q", "-@2", "{cram}"))
	Register(mkSam("reference", "reference_region", InputCRAM, ByteExact, "--quiet", "--region", "chr1:10-850", "{cram}"))
	Register(mkSam("collate", "collate_standard", InputBAM, BAMDecoded, "-O", "--no-PG", "-n", "4", "-@2", "{bam}"))
	Register(mkSam("collate", "collate_text", InputCRAM, ByteExact, "-O", "--no-PG", "--output-fmt", "sam", "--reference", "{fasta}", "-n", "7", "{cram}"))
	Register(mkSam("reset", "reset_plain", InputBAM, ByteExact, "--no-PG", "{bam}"))
	Register(mkSam("reset", "reset_tags", InputCRAM, ByteExact, "--no-PG", "--reject-PG", "samtools", "--keep-tag", "RG,NM", "--dupflag", "-T", "{fasta}", "-@2", "{cram}"))
	Register(mkSam("reset", "reset_bam", InputBAM, BAMDecoded, "--no-PG", "--no-RG", "-x", "BC", "-O", "bam", "--output-fmt-option", "level=1", "{bam}"))
	Register(mkSam("bedcov", "bedcov_counts", InputBAM, ByteExact, "-cd2", "-Q20", "{bed}", "{bam}"))
	Register(mkSam("bedcov", "bedcov_multi", InputCRAM, ByteExact, "--reference", "{fasta}", "-j", "-c", "-g", "DUP", "-G", "SECONDARY", "{bed}", "{bam}", "{cram}"))
	Register(mkSam("bedcov", "bedcov_custom", InputBAM, ByteExact, "-X", "--max-depth", "5", "--min-MQ", "10", "{bed}", "{bam}", "{bam}.bai"))
	Register(mkSam("fasta", "fasta_bam", InputBAM, ByteExact, "{bam}"))
	Register(mkSam("fasta", "fasta_tags", InputBAM, ByteExact, "-@2", "-T", "*", "-n", "-F0", "{bam}"))
	Register(mkSam("fasta", "fasta_cram", InputCRAM, ByteExact, "-t", "-N", "--reference", "{fasta}", "{cram}"))
	Register(mkSam("samples", "samples_refs", InputBAM, ByteExact, "-hi", "-f", "{fasta}", "{bam}", "{cram}"))
	Register(mkSam("samples", "samples_tag", InputBAM, ByteExact, "-h", "-T", "PL", "-Xi", "{bam}", "{bam}.bai"))
	Register(mkSam("head", "head_decode_md", InputCRAM, ByteExact, "-T", "{fasta}", "--input-fmt-option", "decode_md=0", "--verbosity", "2", "-@2", "-n4", "{cram}"))
	Register(mkSam("head", "head_header_reference", InputCRAM, ByteExact, "-h0", "-n4", "{cram}"))
	Register(mkSam("head", "head_default", InputBAM, ByteExact, "{bam}"))
	Register(mkSam("head", "head_records", InputBAM, ByteExact, "-h0", "-n3", "-@2", "{bam}"))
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
		// import: FASTQ -> unaligned BAM. Decode both sides' BAM and compare.
		{
			Tool: "samtools", Subcommand: "import", UsesSubcommand: true,
			Name: "samtools_import", Input: InputFASTQ, Compare: BAMDecoded,
			Args: []string{"{fastq}"},
		},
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
