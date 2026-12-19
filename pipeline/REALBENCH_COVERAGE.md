# What a passing chr20 run covers

The real-data matrix exercises 140 invocations across all 53 shipped CLIs.
The chr20, exome and WGS tiers use the same commands with different inputs.
Increasing the tier size or repetition count does not add flag combinations.

## Command inventory

Counts use the first command name in each CLI dispatch case, excluding help,
version and aliases. The plugin dispatcher counts as one command here. Each
plugin also needs its own tests.

| CLI | Cases | Commands exercised | Commands outside this matrix |
| --- | ---: | ---: | --- |
| samtools | 35 | 20 of 27 | fqidx, import, phase, reheader, split, targetcut, tview |
| bcftools | 21 | 15 of 26 | call, cnv, index, isec, mendelian, mendelian2, merge, mpileup, plugin, polysomy, som |
| seqtk | 17 | 13 of 25 | dropse, famask, fq2fa, gc, hrun, kfreq, listhet, mergefa, mutfa, randbase, rename, split |

Each of the 41 bed tools, skewer and tabix has a single case. VCFtools
has ten cases. Single cases cannot establish option interaction coverage.
The matrix checks paired FASTQ mates, sickle singletons and both bedsplit
shards. It compares mosdepth summaries and omits fastp HTML/JSON. A BAI
is read with upstream idxstats, which checks counts but cannot prove every
random seek. Quickcheck and bgzip test require successful exits.

## Before a larger run

1. Check every expected cell is present once and has PASS status. Nextflow
   collects reports with `-report-only`, so workflow completion alone cannot
   certify parity. Inspect stderr for failed prerequisites.
2. Run `go test -race -count=1 -v ./pipeline/realbench ./pipeline/conformance ./pipeline/edgecases ./pipeline/roundtrip`
   with built upstream binaries and the small fixtures. Review skips.
3. Run the live per-tool parity tests and the separate realparity comparison.
   Use `go run ./pipeline/cmd/flagcompat` for spelling inventory only. It pools
   subcommands and cannot verify parsing, defaults or output semantics.
4. Exercise multiple contigs and samples separately. A single chromosome
   cannot test reference ordering. A single sample cannot validate pedigree,
   cohort, mixed-ploidy or cross-sample calculations.
5. Validate the production image on native Linux before interpreting timings
   or sizing WGS jobs. Concurrent comparisons measure correctness under load.
   Use serial runs with repetitions for benchmarking.

## Highest-priority additions

- Compare an upstream-generated mpileup through both callers, including
  multiallelic, missing and haploid genotypes. Compare resulting GT, PL,
  INFO and sample order. Include normalized split and rejoined records.
- Exercise two independently indexed files with differing contig order,
  duplicate sites and overlapping sample IDs through merge and isec.
- Cross BAM and CRAM input, reference availability, region slicing and
  thread counts. Check random seeks with each side's indexes and the other
  reader. Include truncation and unwritable destinations.
- Compare all region and threshold outputs for mosdepth, orphan handling
  for paired reads and deterministic fields in QC reports.
- Combine strand, split intervals, sorting and overlap fractions for the BED
  tools. Include empty, touching, nested and duplicate intervals.

The retired synthetic registry under `pipeline/matrix` is separate from
`pipeline/realbench`. Its entries do not run as part of the Nextflow workflow.
