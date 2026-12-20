package matrix

import "fmt"

// Keep the products bounded and vary one dimension at a time so a failed
// case has a direct control in the same run.
func init() {
	for _, format := range []InputKind{InputBAM, InputCRAM} {
		for _, workers := range []string{"1", "3"} {
			for _, mapq := range []string{"0", "40"} {
				for _, region := range []string{"", "chr2:15000-36000"} {
					for _, exclude := range []string{"0", "16"} {
						name := fmt.Sprintf("cross_%s_threads%s_q%s_F%s", format, workers, mapq, exclude)
						args := []string{"--count", "--threads", workers, "--min-MQ", mapq, "-F", exclude}
						if format == InputCRAM {
							args = append(args, "--reference", "{fasta}")
						}
						args = append(args, "{"+string(format)+"}")
						if region != "" {
							name += "_indexed"
							args = append(args, region)
						}
						Register(mkSam("view", name, format, ByteExact, args...))
					}
				}
			}
		}
	}
	// Include both orders of a noncontiguous subset. The indexed reader must
	// parse all columns before projecting or recalculating allele counts.
	for _, samples := range []string{"sample1,sample10", "sample10,sample1"} {
		for _, selector := range []string{"regions", "targets"} {
			for _, typ := range []string{"snps", "indels"} {
				for _, update := range []bool{true, false} {
					args := []string{"--no-header", "--samples", samples, "--" + selector, "chr2:200-50000", "--types", typ}
					if !update {
						args = append(args, "--no-update")
					}
					name := fmt.Sprintf("cross_%s_%s_%s_update%t", samples, selector, typ, update)
					Register(mkBcf("view", name, InputVCFMulti, ByteExact, append(args, "{vcf_multi}")...))
				}
			}
		}
	}
	// Explicit zero must differ from an omitted fraction. Cross seeded sampling
	// with compression and reverse complement, including the all-reads endpoint.
	for _, file := range []string{"fastq", "fastq_gz"} {
		for _, fraction := range []string{"0", "0.35", "1"} {
			for _, reverse := range []bool{false, true} {
				args := []string{"-A", "-s", "17", "-f", fraction, "-l", "70"}
				if reverse {
					args = append(args, "-r")
				}
				name := fmt.Sprintf("cross_%s_f%s_rev%t", file, fraction, reverse)
				Register(Entry{Tool: "seqtk", Subcommand: "seq", UsesSubcommand: true, Name: name, Compare: ByteExact, Input: InputFASTQ, Args: append(args, "{"+file+"}")})
			}
		}
	}
}
