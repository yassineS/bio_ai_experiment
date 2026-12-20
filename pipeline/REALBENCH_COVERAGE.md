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

## Local option comparisons

Run the deterministic multi-contig cases alongside the real-data tier.
They use a fresh directory for each run and need the built Go binaries and
a complete oracle directory. The latter must contain the executable names
used by the registry, including `prinseq`, `mosdepth` and `bedtools`.
Use a GSL-enabled bcftools and its matching plugin directory for polysomy
and the Mendelian checks. The option suite runs locally outside Nextflow.

```sh
make ours
go run ./pipeline/cmd/flagcompat -matrix > planned-flags.tsv
go run ./pipeline/cmd/optionparity -our-bin bin/ours -upstream-bin bin/upstream > options.jsonl
```

Use `-work DIR` to put temporary data under an existing directory. Use
`-run 'samtools/.*consensus'` to select cases by tool and case name.
The driver writes one JSON object per case with argument templates and the
comparison method. It attempts documented skips. Empty selections, failed
commands on either side and differences all cause a nonzero exit. A pair
of failing commands cannot count as a successful output comparison.

- `ByteExact` compares output after the runner's provenance filtering.
  Binary modes compare decoded data. `SIMILAR` uses numeric tolerances.
- `VCFRecords` compares all data columns without the header. The Mendelian
  commands use matching selection modes of the upstream `+mendelian2` plugin.
- `CNVRegions` compares all RG columns in the sample summary. `PolysomyCalls`
  compares the chromosome and copy number, including unknown calls.
  These checks exclude plots and ancillary files. SOM compares classification
  scores on equivalent fixed maps in the respective native formats.
- The synthetic haplotype case can expose the
  [recycled csq position](../docs/UPSTREAM_BUGS.md#bcftools-csq-prnup-recycled-pos).
  It remains a reported difference. The Linux and macOS bedtools builds can
  also emit different orders for tied sort keys.

`TestMatrixInventory` checks all Go CLI directories and the canonical commands
dispatched by samtools, bcftools and seqtk across the two matrices. Help,
version, aliases and individual plugins are outside that command count.
The TSV is a conservative inventory of literal argument tokens in Go CLI
templates, grouped by command. Aliases count separately. Combined short
flags and attached values can be missed. A spelling in the inventory does
not imply a successful comparison or prove that a switch affected output.
