# samtools — pure-Go reimplementation

`samtools` is a pure-Go reimplementation of the canonical
[samtools](https://github.com/samtools/samtools) command. The CLI exposes all 40 functional commands in samtools 1.25. See the
[parity roadmap](../../docs/PARITY_ROADMAP.md#samtools) for remaining gaps.
Selected features include the following.

- a shared SAM/BAM I/O library at
  `pkg/htsgo/sam` (text SAM reader/writer plus a binary BAM
  reader/writer on top of the in-tree
  `pkg/htsgo/bgzf`);
- `samtools view` — print, filter, convert SAM↔BAM records, **with region
  queries (`chr:start-end`) backed by a sibling `.bai` index when one
  exists**;
- `samtools sort` — external-merge sort by coordinate, name, natural name,
  or aux tag;
- `samtools index` — build a `.bai` (default) or `.csi` (`-c`) index for
  a coordinate-sorted BAM;
- `samtools flagstat` — the classic 16-line alignment summary;
- `samtools depth` — per-position depth across one or more BAMs; and
- `samtools fastq` (and the `bam2fq` alias) — convert SAM/BAM/CRAM to FASTQ.

`samtools` was a top early priority — the most widely-used CLI in genomics, with
~6.5M bioconda downloads over its lifetime.

The implementation has **no third-party dependencies** — pure Go standard
library plus our existing in-tree libraries (`pkg/htsgo/{sam,iohelper}`,
`pkg/htsgo/bgzf`, `pkg/htsgo/tabix`, `pkg/cliflag`).

## Build

```bash
go build ./tools/samtools/cmd/samtools
```

## Usage

```text
samtools view     [options] <in.bam|in.sam> [region ...]
samtools sort     [options] <in.bam|in.sam>
samtools index    [options] <input> [output.index]
samtools index    -M [options] <input> [...]
samtools dict     [options] <ref.fa|ref.fa.gz>
samtools idxstats [-@ threads] [-X] <input> [index]
samtools quickcheck [-qvu] <input> [...]
samtools flagstat [-@ threads] [-O json|tsv] <in.bam|in.sam|in.cram>
samtools depth    [options] <in1.bam> [<in2.bam> ...]
samtools fastq    [options] <in.bam|in.sam|in.cram>
samtools bam2fq   [options] <in.bam|in.sam|in.cram>   # alias for fastq
samtools markdup  [options] <in.bam> <out.bam>
samtools rmdup    [-sS] [options] <in.bam> <out.bam>
samtools stats    [options] <in.bam|in.sam> [region ...]
samtools depad    [options] <in.sam|in.bam|in.cram>
samtools tview    [options] <in.bam|in.cram> [ref.fasta]
samtools head      [options] [in.sam|in.bam|in.cram]
samtools samples   [options] <input> [...]
samtools fasta     [options] <in.sam|in.bam|in.cram>
samtools bedcov    [options] <bed> <in1.bam|in1.cram> [...]
samtools reheader  [-P] [-i] <header.sam> <in.bam|in.cram>
samtools reheader  [-P] [-i] -c CMD <in.bam|in.cram>
samtools reset     [options] <in.sam|in.bam|in.cram>
samtools checksum  [options] <input> [...]
samtools ampliconclip -b intervals.bed [options] <input>
samtools ampliconstats [options] intervals.bed <input> [...]
samtools help
samtools version
```

`in.bam`, `in.sam` and `in.sam.gz`/`in.bam` (BGZF-wrapped) are all auto-
detected; pass `-` to read from stdin.

### `samtools reheader`

Replace a BAM or CRAM header from a SAM, BAM or CRAM file, or use
`-c/--command` to filter the current SAM header through a shell command.
The output goes to stdout. Use `-P/--no-PG` to suppress the new program
record. With `-i/--in-place`, only the CRAM header container changes.
An oversized header leaves the file untouched and returns status 2.

Record bodies retain numeric reference and read group IDs. Renaming a
contig preserves its slot. The port accepts additional references but
rejects a shorter dictionary because it could leave invalid record IDs.
Upstream permits shrinking the dictionary without inspecting the records.

### `samtools cat`

Concatenate BAM files or CRAM files without sorting. Paths from `-b FILE`
precede positional paths. Use `-h FILE` to supply a replacement header.
For indexed CRAM, `-q` prints the path, count and inclusive container bounds.
Use `-r '#:0-2'` for the first three containers, or `-r chr20:61000-62000`
for exact overlaps. Add `-f` to copy complete overlapping containers.
Parts (`-p N/M`) are one-based and split on container boundaries, including
when no region is provided (see [upstream bugs](../../docs/UPSTREAM_BUGS.md)).

### `samtools coverage`

Combine coordinate-sorted alignments from positional inputs or `-b FILE`.
The pileup limit (`-d`) applies separately to each input. The minimum
depth (`--min-depth`) applies after combining them. Use `--rf` to require
any listed flag and `--ff 0` to clear the default exclusions.

```sh
samtools coverage --reference chr20.fa -Q 1 -r chr20:70000-80000 a.bam b.cram
samtools coverage -D -A -w 60 --min-depth 2 -b inputs.list
```

Regional queries need indexes. As in upstream 1.25, CRAM input skips
quality decoding at `-Q 0` and reports missing quality as 255. Use `-Q 1`
to include stored qualities above zero. Depth plots show the depth before
the minimum-depth threshold, while summary totals honour that threshold.

### `samtools merge`

Merge already-sorted SAM, BAM or CRAM files. Use coordinate order by default,
`-n` for natural query names, `-N` for ASCII names or `-t TAG` for a primary
tag key. For `--template-coordinate`, mapped mates need the MC tag. The
command does not sort the input files for you.

```sh
samtools merge -cp --reference chr20.fa --write-index -o merged.bam a.bam b.cram
samtools merge -R chr20:70000-80000 -X region.bam a.bam b.bam a.bai b.bai
```

Use `-c` and `-p` to combine matching read group and program IDs, or
`-s SEED` for reproducible collision suffixes. Use `-r` for filename-based
read groups. The header supplied with `-h FILE` comes before input headers.
Both `-R REGION` and `-L BED` require indexes. Choose one, not both.

### `samtools split`

By default, each header read group gets a numbered BAM file. Use
`-d RG` to include groups seen only in records, or `-d TAG` to split by
another string or integer tag. Missing or excess values require a fallback
file (`-u FILE`). Use `-h FILE` to replace just its header.

```sh
samtools split --reference chr20.fa -d PG -M 8 -p 3 -f 'part_%#.%.' -u other.bam chr20.cram
```

The pattern accepts `%*` (input stem), `%#` (zero-based index), `%!` (value),
`%.` (output extension) and `%%`. Use `--output-fmt` to select a format.
Tag values cannot introduce directories. For inputs marked as sorted by
the selected tag, the previous file closes before the next group opens,
so the open-file limit does not cap the total number of groups.

### `samtools fixmate`

Use `samtools fixmate -m names.bam fixed.bam` on name-grouped input.
Coordinate-sorted headers are rejected. The command synchronises mate
coordinates and tags, including supplementary alignments. Use `-c` for
the template CIGAR, `-M` to check or trim modification tags, `-p` to
disable the FR check and `-r` to omit unmapped and secondary reads.
Use `-z off` to disable sanitisation. The port also accepts the documented
`--sanitize` spelling, which upstream 1.25 advertises but rejects.

### `samtools collate`

Group alignments by read name with `samtools collate -O input.bam`.
The default mode partitions reads into temporary BAM files. Use `-n` to
set the number of files and `-T` for a temporary prefix. Fast mode (`-f`)
keeps primary mate reads and uses a circular buffer sized by `-r` (minimum
two slots). Input filters run before grouping, for example
`--input-fmt-option 'filter=mapq>=50'`. For CRAM input, use `--reference`
and repeat `--input-fmt-option` to select fields or set `decode_md=0`.
The default BAM compression level is 1. Use `-u` for uncompressed output.

### `samtools reference`

Reconstruct FASTA from aligned sequences and MD tags. Use `-e` for
embedded CRAM reference slices. An indexed `-r` query restricts output
to a region, with `N` for uncovered positions. Use `-q` to suppress
coverage summaries. Use `-o FILE` to save FASTA, or omit it to write
to stdout. As in samtools 1.25, `-o -` creates a file named `-`.

### `samtools cram-size`

Report CRAM block sizes and compression methods. Use `-v` to separate
methods, `-e` to include each container's encodings, and `-o` to save
the report. A missing EOF marker produces a warning. If a data block
is truncated, the command reports completed blocks, omits file totals
and exits with status 1.

### `samtools depad`

Convert padded alignments to ungapped coordinates. Use `-T padded.fa`
to update dictionary lengths and translate mates on other contigs.
Embedded reference records also work, but leave dictionary lengths
unchanged. When SAM has no sequence dictionary, the padded FASTA supplies it.
Missing FASTA entries generate diagnostics. Conversion fails if a read or
its mate needs a missing entry.

Output defaults to BAM on stdout. Use `-s` for SAM, `-1` for fast BAM
compression, `-u` for uncompressed BAM or `-C` for self-contained CRAM.
The CRAM writer defaults to 3.1 and accepts `version=3.0` and
`seqs_per_slice=N` through `--output-fmt-option`. The padded reference
cannot serve as the reference for the ungapped output. `--write-index`
creates a CSI for BAM or BGZF SAM, or a CRAI for CRAM. A custom BAI path
can be supplied as `-o reads.bam##idx##reads.bai`.

The real-data comparisons build a 100 kb window starting at the first
mapped read. They place gaps at observed insertions and treat primary
first segments and unpaired reads as single-end alignments. The tests
compare external and embedded references, filtered CRAM and FASTQ output.

### `samtools checksum`

Compute checksums by read group. Use `-a` to include all fields, `-O` to
check read order and `-m` to merge compatible reports. The checksum
algorithm preserves upstream serialization for interoperability.

### `samtools ampliconclip`

Clip alignment ends at BED intervals. Output defaults to BAM on stdout.
Use `--both-ends` for both ends, `--strand` for BED6 strand matching and
`--hard-clip` to trim the sequence and qualities. The `-f` option saves
the summary. Use `--primer-counts` and `--rejects-file` for per-interval
counts and filtered records. An input filter supplied through
`--input-fmt-option` runs before the clipping statistics are counted.
Clipping can change coordinate order. Like samtools 1.25, this command
accepts `--write-index` without creating an index.

### `samtools ampliconstats`

Report per-file and combined statistics from strand-aware BED6 intervals
and SAM, BAM or CRAM inputs. Group alternate forward entries before their
reverse entries. Use `-d 1,10` to report multiple depth thresholds and
`-s` to use read-group sample names.

Use `--input-fmt cram,decode_md=0` for inline decoder settings or
`--input-fmt-option 'filter=mapq>=50'` to filter before counting.
For compatibility with samtools 1.25, use `--input-fmt`, `--flag-require`
and `--flag-filter`. The Go CLI also accepts the advertised aliases
`-I`, `--required-flag` and `--filter-flag` that 1.25 rejects.

### `samtools faidx` and `samtools fqidx`

With no regions, `-o` names the input index. With regions, `-o` names
the extracted sequence file. The suffixes `.gz`, `.bgz` and `.bgzf`
select BGZF compression. Use `--output-fmt-option level=4` to set the
compression level and `--write-index` to create a matching `.fai` and,
for BGZF output, a `.gzi`. The `--fai-idx` and `--gzi-idx` options
select the input indexes.

### `samtools head`

Print a limited number of header lines and alignment records. Input defaults to
standard input. `-h/--headers` sets the header line limit and
`-n/--records` sets the record limit. Both accept unsigned values with base
prefixes and `-1` means unlimited. `-T/--reference` supplies a reference for
CRAM input.

```bash
samtools head -n 10 in.bam
```

### `samtools samples`

Report sample and reference dictionary information for alignment inputs.
Inputs can be listed as arguments or read from standard input. `-h` adds column
headings, `-i` checks indexes, and `-T` selects the read group sample tag
(default `SM`). `-o` writes to a file. Supply indexed FASTA references with
repeatable `-f` options or a newline separated list with `-F`. With `-X`,
provide index paths after the alignment paths.

### `samtools fasta`

Convert alignments to FASTA, with mate, singleton, and index read destinations.
The positional input is the alignment file. Numeric `-0`, `-1`, and `-2`
options select destinations for read categories, `-s` selects singleton output,
and `-o` combines mate outputs. Supported options include mate suffix control
with `-n` and `-N`, soft clip removal with `--no-sc`, read filters, tag filters,
UMI output, and index extraction with `--index-format`, `--i1`, and `--i2`.

### `samtools bedcov`

Append coverage summaries for each alignment input to each valid BED interval,
preserving BED row order and original fields. `-d` adds covered base counts at
the requested depth threshold, `-c` adds alignment counts, `-j` excludes
deletions and skipped regions, and `-Q` sets the minimum mapping quality.
`-H` emits a column header. With `-X`, supply one index path per alignment
after all alignment paths. Use `--input-fmt-option 'filter=mapq>=20'`
to filter alignments before counting. Indexed BGZF SAM, BAM and CRAM
can be combined. The port matches contigs by name across inputs and
counts zero reads for empty BED intervals in every format.

### `samtools reset`

Restore primary reads to unaligned sequencing orientation and emit them as
unaligned records. Secondary and supplementary records are skipped. By default
read groups are retained, common alignment-derived tags are removed, duplicates
are cleared, and a program record is added. `-o` selects output, `--no-RG`
removes read groups, `--dupflag` retains duplicate flags, `--keep-tag` retains
only named tags, and `-x/--remove-tag` removes named tags. An empty keep list
(`-x ^`) drops every tag. `--reject-PG ID` drops the named program and all
following programs. `--input-fmt-option filter=EXPR` selects records before
resetting flags or removing tags. Use `-O sam.gz` for BGZF-compressed SAM.

### `samtools view`

| Short | Long                      | Description                                   |
|-------|---------------------------|-----------------------------------------------|
| `-b`  | `--bam`                   | Output BAM (default text SAM).                |
| `-h`  | `--with-header`           | Include the header alongside records.         |
| `-H`  | `--header-only`           | Print only the header.                        |
| `-c`  | `--count`                 | Print just the count of matching records.     |
| `-f`  | `--require-flags N`       | Require all bits in a numeric or named mask. |
|       | `--rf`, `--include-flags N` | Require any bit in the mask. |
| `-1` | `--fast` | Write level-1 BAM. Use `-O bam,level=N` for other levels. |
| `-P` | `--fetch-pairs` | Fetch mates outside the query in a second pass. Not compatible with `-c`. |
| `-p` | `--unmap` | Clear CIGAR, MAPQ and template length on rejected records and mark them unmapped. |
| `-U` | `--output-unselected FILE` | Write rejected records to a separate output. Ignored in count mode. |
|       | `--save-counts FILE` | Report processed, accepted and rejected counts as JSON. |
|       | `--write-index` | Create an index after closing the BAM or CRAM output. |
| `-e` | `--expr EXPR` | Filter by record expression. |
| `-l` | `--library NAME` | Match the library recorded on the read group. |
| `-B` | `--remove-B` | Collapse backward CIGAR operations. |
| `-z` | `--sanitize FLAGS` | Sanitise alignments before selection. |
|       | `--add-flags`, `--remove-flags` | Change flags after selection. |
|       | `--keep-tag TAGS` | Retain a comma-separated list of auxiliary fields. |
| `-F`  | `--exclude-flags N`       | Drop records where ANY bit in N is set.       |
| `-G`  | `--exclude-flags-all N`   | Drop only when ALL bits in N are set.         |
| `-q`  | `--min-mapq N`            | Minimum MAPQ.                                 |
| `-r`  | `--read-group ID`         | Keep the specified group and untagged records. |
| `-n`  | `--exclude-no-read_group` | Exclude untagged records. |
| `-R`  | `--read-group-file F`     | File of RG IDs. Prefix the path with `^` to exclude. |
| `-L`  | `--regions-file F`        | Keep records overlapping any BED interval.    |
| `-M`  | `--use-index` | Merge overlapping indexed queries. |
| `-s`  | `--subsample F`           | Keep fraction `F`, or `<seed>.<frac>`. Selects the same reads as upstream (per-read-name hash; mates stay paired). |
| `-o`  | `--output PATH`           | Output file (default stdout).                 |
| `-T`  | `--reference FASTA`       | Reference FASTA (used for CRAM resolution).   |
| `-@`  | `--threads N`             | Parallel BGZF compression of the BAM output.  |
|       | `--no-PG`                 | Suppress `@PG` line emission.                 |
|       | `--help`                  | Show help.                                    |
|       | `--version`               | Show version.                                 |

Examples:

```bash
# Count primary mapped reads.
samtools view -c -F 0x900 -f 0x000 in.bam

# Pull a read group out and re-emit as BAM.
samtools view -b -r rg1 -o out.bam in.bam

# Print just the header.
samtools view -H in.bam
```

### `samtools sort`

Sort SAM, BAM or CRAM by coordinate by default. Omit the input path or
use `-` for stdin. The stable external sort spills temporary BAM runs
when the memory budget is reached, then merges them in input order for ties.

- `-n` compares numeric runs naturally (`r2` before `r10`). `-N` compares
  names lexicographically. With `-t TAG`, either order breaks ties instead
  of the default coordinate order.
- `--template-coordinate` sorts by unclipped template endpoints. Supply
  mate CIGAR tags for mapped mates, for example with `samtools fixmate`.
- `-M` clusters unplaced reads by minimiser. `-K` selects the k-mer size
  (default 20), `-H` squashes homopolymers and `-R` disables reverse
  orientation. `-I FASTA` enables reference-based minimisers with window
  size `-w` (default 100).
- `-m SIZE` sets the spill budget (default 768M, minimum 1M), `-T PREFIX`
  sets the temporary file prefix and `-@ INT` adds I/O workers.
- `-o FILE` selects the destination (default stdout). Use `-O` for SAM,
  BAM or CRAM, `--reference FASTA` for CRAM and `--input-fmt-option` or
  `--output-fmt-option` for format settings. BAM is the default on stdout.
  `-l` selects compression level and `-u` requests uncompressed BAM.
- `--no-PG` suppresses program metadata. `--write-index` indexes a named
  coordinate or minimiser output. Other sort orders are not indexable.

```bash
samtools sort --write-index -o out.bam in.bam
samtools sort -n -o by-name.bam in.bam
samtools sort --reference ref.fa -t NM -N -o by-nm.bam in.cram
```

### `samtools idxstats`

Count mapped and unmapped records by reference. BAM input uses a CSI or
BAI index when available. Use `-X reads.bam custom.bai` to select an index.
If the index cannot be loaded, the command warns and scans the BAM.
SAM and CRAM inputs are scanned directly. Scans require contiguous records
for each reference and accept `-@` for threaded decompression.
An input filter such as `--input-fmt-option 'filter=flag.unmap'` applies
during scans. Indexed BAM counts come directly from the index. For CRAM
scans, upstream requests only reference names and flags, so a filter sees
MAPQ 40 for mapped reads and 0 for unmapped reads.

### `samtools index`

Index a sorted BAM, BGZF-compressed SAM or CRAM file. Each reference
must occupy a contiguous block with nondecreasing positions, followed by
unplaced records. CRAM always produces a CRAI.

| Short | Long | Description |
|---|---|---|
| `-b` | `--bai` | Select BAI for BAM or compressed SAM (default). |
| `-c` | `--csi` | Select CSI, including for positions beyond the BAI limit. |
| `-m` | `--min-shift N` | Select CSI with interval size 2^N (default 14). Nonpositive N selects BAI. |
| `-M` | | Index multiple inputs, stopping on the first failure. |
| `-o` | `--output PATH` | Choose a destination for one input. A second positional path is also accepted for a new or recognized index. |
| `-@` | `--threads N` | Use parallel BGZF decoding. |

The last format selector wins. Without an explicit destination, the
command appends `.bai`, `.csi` or `.crai` to each input path.

```bash
samtools sort -o sorted.bam in.bam
samtools index sorted.bam       # writes sorted.bam.bai
samtools view sorted.bam chr1:1000-2000
```

When `samtools view` sees a region argument and finds a sibling `.bai` it
uses the BAI bins and linear index to seek directly to the relevant BGZF
chunks; otherwise it falls back to a full linear scan with a stderr
warning.

### `samtools depth`

Prints per-position depth (1-based coordinates) across one or more BAM/SAM/CRAM
inputs. The output is `chrom\tpos\tdepth1[\tdepth2 ...]\n`, with the
depths of each input file in positional order. All inputs must share the
same `@SQ` ordering.

| Short | Long                 | Description                                  |
|-------|----------------------|----------------------------------------------|
| `-a`  | `--all`              | Emit every position (1..LN) of every read-bearing reference. |
| `-aa` | `--all-trans`        | Include unused references within the requested intervals. |
| `-r`  | `--region chr[:S-E]` | Query an indexed region, intersected with BED if present. |
| `-b`  | `--bed FILE`         | Limit to BED regions.                        |
| `-q`  | `--min-BQ N`         | Skip bases with base quality below N. (Upstream `-q`/`--min-BQ`.) |
| `-Q`  | `--min-MQ N`         | Skip reads with mapping quality below N. (Upstream `-Q`/`--min-MQ`.) |
| `-l`  | `--min-readlen N`    | Require N aligned query bases, including insertions. |
| `-f`  | `--file-list FILE`   | Read paths from FILE instead of positional inputs. |
| `-X`  |                      | Supply index paths after all inputs in matching order. |
| `-H`  |                      | Print column labels (index paths under `-X`, as in 1.25). |
| `-g`  |                      | Remove bits from the exclusion mask. |
| `-G`  | `--excl-flags`       | Add bits to the exclusion mask. |
|       | `--incl-flags`       | Require any listed bit. |
|       | `--require-flags`    | Require all listed bits. |
| `-s`  |                      | Count overlapping mates once per input. |
| `-J`  |                      | Count deletions using the next query quality if present. |
|       | `--reference FILE`   | Supply the CRAM reference FASTA. |
|       | `--input-fmt-option` | Apply input options such as `filter=mapq>20`. |
| `-o`  | `--output PATH`      | Output path (default stdout).                |
| `-@`  | `--threads N`        | Set workers for sequential input decoding. |

Depth is incremented for every reference base covered by a `M`, `=`, or
`X` CIGAR operation; `I`/`S`/`H`/`N`/`P` ops do not contribute. The
default mask excludes unmapped, secondary, QC-failed and duplicate reads.
Upstream 1.25 accepts but ignores the old depth limits `-d` and `-m`.

Note the upstream flag convention (matched here): `-q`/`--min-BQ` is the
per-**base** quality floor (applied per base) and `-Q`/`--min-MQ` is the
read **mapping**-quality floor (drops whole reads). `-a` emits every
position from 1 to the contig length for each reference that carries at
least one read (read-free references are emitted only under `-aa`/`-A`).

```bash
samtools depth -a -r chr1:1000-2000 sorted.bam
samtools depth -b regions.bed sample1.bam sample2.bam
```

### `samtools import`

Convert FASTQ to unmapped alignments. Standard output defaults to SAM.
Use `-O bam` for a BAM stream or `-o reads.cram` for a CRAM file.
Use `-U` or `--umi` for portable UMI extraction. The Go CLI also accepts
the advertised `--UMI`, which 1.25 mistakes for a prefix of `--UMI-tag`.

```bash
samtools import -1 r1.fq.gz -2 r2.fq.gz -r ID:run1 -r SM:sample -o reads.bam
samtools import -iU --order XI:8 -s pairs.fq.gz --no-PG
```

Use `-0` for unpaired reads, `-N` for SRA names and `-T '*'` to copy SAM tags.
Index reads (`--i1`, `--i2`) must stay in step with the corresponding reads.
They populate BC and QT on read 1 by default. Add `-b` for both mates.
Override the tags with `--barcode-tag`, `--quality-tag` and `--UMI-tag`.
Use `-E` to allow empty inputs.

### `samtools fastq` (alias `bam2fq`)

Converts SAM, BAM or CRAM to FASTQ. Collate by query name first for paired output.
Each consecutive name group contributes one record per category, preferring
the first record with qualities. Unspecified categories go to stdout.

| Short | Long                   | Description                                |
|-------|------------------------|--------------------------------------------|
| `-1`  | `--read1 FILE`         | Output for first-in-pair reads.            |
| `-2`  | `--read2 FILE`         | Output for second-in-pair reads.           |
| `-0`  | `--read-orphan FILE`   | Reads where 0x40/0x80 are both set or both unset. |
| `-s`  | `--singleton FILE`     | Reads missing their mate after filtering. |
| `-o`  | `--output FILE`        | Interleave categories 1 and 2. |
| `-N`  | `--output-name`        | Always append `/1` or `/2` to read names.  |
| `-n`  | `--no-suffix`          | Never append `/1` `/2`.                    |
| `-f`  | `--require-flags N`    | Require all bits. |
|       | `--rf`, `--incl-flags`, `--include-flags N` | Require any bit. |
| `-F`  | `--exclude-flags N`    | Excluded flag bits (default `0x900`).      |
| `-G`  | `--exclude-flags-all N`| Drop only when ALL bits match.             |
| `-T`  | `--add-tags TAGS`      | Comma-separated aux tags to append to the read description. |
| `-t`  |                        | Copy RG, BC and QT. |
| `-c`  | `--compress-level N`   | BGZF level for .gz, .bgz and .bgzf outputs. |
| `-O`  | `--use-qq`             | Use `OQ` aux tag for quality when present. |
| `-@` | `--threads N` | Decode workers. |
| `-d`, `-D` | `--tag`, `--tag-file` | Filter by TAG[:VALUE] or TAG:FILE. |
| `-U` | `--UMI`, `--UMI-tag LIST` | Append a UMI from OX,RX by default. |
| `-i` | `--index-format STR` | Add CASAVA fields using the barcode. |
| `-v N` | `--i1 FILE`, `--i2 FILE` | Default index quality and index outputs. |
| | `--barcode-tag`, `--quality-tag` | Override BC and QT. |
| | `--no-sc`, `--sc-aux TAG`, `--no-sc-bkp` | Remove soft clips, naming or suppressing the backup tag. |
| | `--reference FILE`, `--input-fmt-option OPT` | Reference and decoder options. |

Reverse-strand reads return to original orientation. Mate suffixes are omitted
with `-n`, `-1`, `-2` or `-o` unless forced with `-N`. Unlike upstream 1.25,
replacing a missing-quality representative does not lose the next distinct
name when the filter selects only one mate.

```bash
# Split paired data into two files (name-sorted input):
samtools fastq -1 r1.fq -2 r2.fq -s singleton.fq -0 orphan.fq paired.bam

# Interleaved FASTQ on stdout:
samtools fastq paired.bam | bgzip > paired.fq.gz

# Compressed split outputs:
samtools fastq -1 r1.fq.gz -2 r2.fq.gz -c 6 paired.bam

# Append the NM tag to each read description:
samtools fastq -T NM paired.bam > tagged.fq
```

### `samtools flags`

Run `samtools flags` for the bit table. Pass decimal, octal, hexadecimal or
comma-separated names to print the mask in each representation.
For example, `samtools flags 65 0x41 PAIRED,READ1` prints three equivalent rows.

### `samtools dict`

Build a sequence dictionary with `samtools dict -A -l ref.alt -o ref.dict ref.fa`.
The first column of the tab-delimited alternate-locus file identifies sequences
that receive `AH:*`. The `-A` option adds aliases independently. Use `-H` to
suppress the header and `-a`, `-s` and `-u` to set assembly, species and URI.
The default URI resolves local symlinks. Standard input has no default URI.

The dictionary streams long sequences in bounded chunks. Sequence lengths and
M5 values use uppercase printable ASCII after removing whitespace. A malformed
FASTQ quality section produces a nonzero exit and leaves completed entries intact.

### `samtools quickcheck`

Check sequence headers and seekable BGZF or CRAM end markers. This command
does not verify records in the middle of a file. Use `-u` to allow inputs
without reference targets, including FASTA and FASTQ. Use `-qv` to list
only failed paths on stdout. Repeating `-v` adds diagnostics on stderr.

The exit status combines all failures across the batch using bitwise OR.
The bits are 2 for open failure, 4 for non-sequence input, 8 for a bad
header or missing targets, 16 for an end marker failure and 32 for a
close failure. Zero means all inputs passed.

### `samtools flagstat`

Use `-O json` or `-O tsv` for a machine-readable report. Pairing counts
include primary records only. An unmapped record cannot contribute to
the properly paired count. Input filters such as
`--input-fmt-option 'filter=mapq>=30 && !flag.unmap'` apply before counting.

The default 16-line summary for a sample with no QC failures looks like this.

```text
N + 0 in total (QC-passed reads + QC-failed reads)
N + 0 primary
N + 0 secondary
N + 0 supplementary
N + 0 duplicates
N + 0 primary duplicates
N + 0 mapped (XX.XX% : N/A)
N + 0 primary mapped (XX.XX% : N/A)
N + 0 paired in sequencing
N + 0 read1
N + 0 read2
N + 0 properly paired (XX.XX% : N/A)
N + 0 with itself and mate mapped
N + 0 singletons (XX.XX% : N/A)
N + 0 with mate mapped to a different chr
N + 0 with mate mapped to a different chr (mapQ>=5)
```

Each counter is split QC-passed + QC-failed via the 0x200 flag bit.

### `samtools rmdup`

Use this legacy command to reproduce older duplicate-removal results on
coordinate-sorted data. For new analyses prefer `markdup`. By default,
`rmdup` compares paired templates within each library by start and positive
template length. It retains the first read with the highest summed base
quality and drops the other templates and their mates.

Use `-s` to deduplicate only unpaired reads or `-S` to treat every mapped
read independently. Forward reads compete by start and reverse reads by end.
Standard output defaults to BAM. Use `--output-fmt sam` for plain text.

### `samtools markdup`

Mark duplicate alignments with flag 0x400 or remove them with `-r`. Use
coordinate-sorted input prepared with `samtools fixmate -m`. Named input
is read twice. Stdin is spooled to a temporary file (`-T PREFIX`).

- `-m t` (template) or `-m s` (sequence) selects how endpoints are compared.
  `-l` sets the maximum read length (default 300). `-c` clears existing
  duplicate flags and associated `do` and `dt` tags. `--include-fails`
  includes QC-failed reads. `-S` extends marking to linked non-primary reads.
- `-t` writes the original name to `do`. `--duplicate-count` adds `dc` to
  originals. `-d INT` enables optical detection (`dt:Z:SQ` or `dt:Z:LB`).
  Use `--read-coords REGEX` with `--coords-order` to parse nonstandard
  names. `--no-multi-dup` disables duplicate chain checks.
- `--use-read-groups` separates groups. Match barcodes with `--barcode-tag`,
  `--barcode-name` or `--barcode-rgx`. For name barcodes, `--move-umi-to-tag`
  moves the matched substring into `RX` and removes an adjacent separator
  (`--umi-separator`, default colon).
- `-s` prints statistics, `-f FILE` writes them to a file and `--json`
  selects JSON. With `-rS`, upstream counts records written before the
  second pass removes newly marked non-primary records.
- Use `-O` for SAM, BAM or CRAM, `-u` for uncompressed BAM, `--reference`
  for CRAM, `-@` for I/O threads and `--write-index` for indexed output.
  `--no-PG` suppresses program metadata.

```bash
samtools markdup -cSt -d 100 --duplicate-count -f stats.json --json in.bam out.bam
```

### `samtools stats`

Report checksums, summary counts, read lengths, insert sizes, per-cycle
quality and base composition, indels, coverage, GC depth and barcode
statistics. Use SAM, BAM or CRAM input, or `-` for stdin.

- `-f/--required-flag` requires all mask bits. `-F/--filtering-flag` excludes
  any matching bit. Both accept numbers and comma-separated flag names.
  `-d` excludes duplicates, `-l` selects an exact read length and `-I`
  selects a read group ID or sample name.
- `-p` counts overlapping mate bases once in coverage and the mapped
  CIGAR base count. `-q` sets the trimming threshold for reported trim counts.
- `-c MIN,MAX,STEP` sets coverage bins. `--GC-depth` sets the GC bin size.
  `-i` caps insert sizes (0 for unlimited), `-m` selects the main fraction
  of the distribution and `-x` omits empty insert-size rows.
- `-r FASTA` enables reference-based GC and mismatches per cycle.
  `--ref-stats` adds reference summaries. `--ref-stats-chunk` sets the
  reference retrieval chunk size in megabytes.
- Positional regions use the alignment index. With `-X`, put the index
  path between the input and the regions. `-t FILE` limits statistics to
  1-based inclusive target intervals. `-g` sets the target coverage threshold.
- `-S TAG` also writes one report per string tag value. `-P PREFIX` sets
  the output prefix (default: input name). Files are named
  `PREFIX_VALUE.bamstat`. Values containing path separators are rejected.
- `--reference` sets the CRAM decoding reference, `--input-fmt-option`
  configures the reader and `-@` sets I/O threads. `-o` selects the main
  report destination.

**Split report difference:** on the chr20 test slice all 3,632 reads
have `PG:Z:novoalign`. Samtools 1.25 reports 119 in its `-S PG` file.
This port retains all 3,632. Its split report matches upstream statistics
on reads selected explicitly with `samtools view -d PG:novoalign`.

```bash
samtools stats -dp -f PAIRED -F SUPPLEMENTARY -x in.bam
samtools stats --reference ref.fa -r ref.fa in.cram chr20:70000-90000
```

### `samtools tview`

An alignment viewer with three display modes. `-d T` (plain text) and `-d H`
(HTML) are pipeline-friendly; `-d C` (and the bare default on a terminal) is the
**interactive** viewer. All three render the same character grid upstream's
`bam_tview.c` builds for a region — a ruler line, the reference bases, a
per-position consensus, then one row per read with non-overlapping reads packed
greedily onto shared rows. The text mode emits the grid as plain characters (no
ANSI escapes — upstream only colourises a TTY); the HTML mode wraps each cell in
a coloured `<span>`, a direct port of `bam_tview_html.c`. Both non-interactive
modes are verified **byte-for-byte** against the vendored upstream binary
(`TestTviewLiveParity`).

```bash
samtools tview -d T -p chr1:10000 -w 160 aln.bam ref.fa   # text grid
samtools tview -d H -p chr1:10000 aln.bam ref.fa > view.html
samtools tview aln.bam ref.fa                             # interactive (TTY)
```

| Short | Long              | Description                                                      |
|-------|-------------------|-----------------------------------------------------------------|
| `-d`  | `--display T\|H\|C` | Text / HTML / interactive (curses) output. Default: interactive on a TTY. |
| `-p`  | `--position REG`  | Start at this region (`chr` or `chr:pos`).                       |
| `-w`  | `--width INT`     | Display width in columns (default: terminal width, or `COLUMNS` with fallback 80 for T/H).|
| `-s`  | `--sample STR`    | Show only reads from this `@RG` sample (`SM:`) or read-group ID. |
| `-T`  | `--reference FA`  | Reference FASTA (also accepted positionally as `ref.fasta`).     |
| `-i`  | `--hide-inserts`  | Hide insertion columns (default expands them).                  |
| `-X` | | Supply the index after the alignment and before the optional FASTA. |
| | `--input-fmt-option` | Apply input filters or CRAM decoder settings. |
| | `--verbosity` | Control HTS diagnostics. |
| | `--write-index` | Accepted by upstream. The display produces no indexable alignment. |

An index is required for BAM, CRAM and BGZF-compressed SAM. Each redraw
queries only the displayed window. The positional FASTA takes precedence
over `--reference`. The input option `reference=FILE` supplies a CRAM
decode reference without adding a reference track.

Rendering conventions follow upstream. A base equal to the reference shows `.`
(forward) / `,` (reverse); a mismatch shows the read base (UPPER forward / lower
reverse); deletions show `*`; reference skips `>` (forward) / `<` (reverse).
The consensus line uses the same bam2bcf `bcf_call_glfgen` + MAQ error-model
call upstream uses, and the read-row packing reproduces the `bam_lpileup.c`
level-pool algorithm (a freed row is reusable after the upstream two-column gap,
lowest free row first). BAM and CRAM inputs are accepted; CRAM uses `-T` as the
decode reference.

**Interactive mode (`-d C`)** is implemented in **pure Go on Linux and macOS**. It puts the terminal into raw (cbreak/no-echo) mode via the
platform termios ioctls, queries the window size with `TIOCGWINSZ`
(falling back to 80×40), and reuses the exact same frame renderer as `-d T`,
redrawing with ANSI escapes after each keystroke. The original termios is
restored on exit (and on panic, via `defer`). Key bindings (ported from
`bam_tview_curses.c`):

| Key | Action |
|-----|--------|
| `←`/`h`, `→`/`l` | scroll one column |
| `↑`/`j`, `↓`/`k` | scroll up or down one row |
| `J` / `K` | scroll up or down 20 rows |
| `H` / `L` | page 20 columns left / right |
| space / backspace | page one screen right / left |
| `Ctrl-H` / `Ctrl-L` | jump 1000 columns left / right |
| `0` / Home | jump to the start of the contig |
| `g` (or `/`) | prompt for a `chr:pos` region and jump |
| `m` / `b` / `n` | colour by mapping quality, base quality or nucleotide |
| `c` / `z` | colour by colour-space calls or their quality |
| `C` / `N` | display colour-space calls or nucleotides |
| `v` | toggle inverse video |
| `s` | toggle reference skips as deletions |
| `.` | toggle base-vs-dot |
| `i` | toggle insertion columns |
| `r` | toggle read names in place of bases |
| `?` | help screen (any key returns) |
| `q` / `Esc` / `Ctrl-C` | quit |

The OS-specific termios/ioctl code is isolated in `tview_tty_unix.go`; the
key→action map and action→state machine are pure functions (`tview_interactive.go`)
unit-tested without a TTY. **Piped `-d C` exits with a clear message** (use
`-d T` / `-d H` in pipelines) rather than garbling the stream. Other platforms support text and HTML output.

### `samtools targetcut`

Reads coordinate-sorted SAM, BAM or CRAM and writes one headerless SAM alignment per inferred target. The caller processes pileup columns in tiles and retains the packed consensus track for one reference at a time.

Use `-Q` for minimum base quality, `-i` for the entry penalty and `-0`, `-1`, `-2` for emission scores. Explicit zeros are honoured. Supply `-f` or `--reference` to apply BAQ. To decode CRAM without enabling BAQ, use `--input-fmt-option reference=ref.fa`.

```bash
samtools targetcut --reference ref.fa -Q20 -i8000 -0 -5 -1 0 -2 7 reads.cram
```

### `samtools phase`

Phases heterozygous SNPs from coordinate-sorted SAM, BAM or CRAM and emits the upstream
`phase.c` text stream (CC banner + `PS`/`FL`/`M`/`EV`/`//` records) to stdout
(or `-o`). With `-b PREFIX` it **additionally splits the input reads into three
alignment files** (BAM by default), following upstream `phase.c::dump_aln`:

```bash
samtools phase -b out aln.bam          # writes out.0.bam, out.1.bam, out.chimera.bam
samtools phase -b out -A aln.bam       # drop ambiguous reads into the chimera bucket
samtools phase -b out -F aln.bam       # do not attempt to fix chimeras
samtools phase --reference ref.fa --output-fmt sam -b out aln.cram
```

| Short | Long              | Description                                                  |
|-------|-------------------|-------------------------------------------------------------|
| `-b`  | —                 | Prefix of per-haplotype BAMs to write (`PREFIX.{0,1,chimera}.bam`). |
| `-A`  | —                 | Drop reads with ambiguous phase into the chimera bucket.    |
| `-F`  | `--no-fix-chimera`| Do not attempt to fix chimeras (disables the flip repair).  |
| `-k`  | —                 | Block length (default 13).                                  |
| `-q`  | —                 | Min het phred-LOD (default 37).                             |
| `-Q`  | `--min-BQ`        | Min base quality in het calling (default 13).               |
| `-D`  | —                 | Max read depth (default 256).                               |
| `-l`  | —                 | List of sites to phase.                                     |
| `-e`  | —                 | Restrict phasing to the `-l` site list.                     |
|       | `--no-PG`         | Do not add a program record to the split outputs. |
|       | `--reference FILE` | Reference sequence for CRAM. |
|       | `--input-fmt-option OPT` | Decoder option or input filter. |
|       | `--output-fmt FMT` | Select SAM, BAM or CRAM and the corresponding filename extension. |
|       | `--output-fmt-option OPT` | Encoder option, e.g. `level=1`. |

**Read routing (`-b`).** Each read is classified by the per-read phase flags
that the dynamic-programming + `fragphase` pass computes, mirroring
`dump_aln` (phase.c:374-388) bucket-for-bucket:

- A confidently phased read goes to `PREFIX.0.bam` or `PREFIX.1.bam` by its
  haplotype, and is annotated with `ZP:A:Y`.
- A read that the chimera-repair pass both flips **and** still finds
  haplotype-consistent (`phased && flip`) goes to `PREFIX.chimera.bam`.
- An ambiguous read (`f.ambig`) goes to `PREFIX.chimera.bam` when `-A` is set,
  otherwise it is routed 50/50 between the two haplotype buckets.
- A read with no usable phase evidence is routed 50/50.

The 50/50 routing and the per-call `is_flip` shuffle consume upstream's
`drand48()`. Because upstream never calls `srand48()`, that stream runs from
glibc's default seed (`Xi = 0`) and is fully deterministic; the port reproduces
it **bit-for-bit** with an in-tree `drand48` (`phase_drand48.go`), so the split
agrees with upstream **record-for-record** — not merely up to a 0↔1 relabelling.
The three split BAMs are validated byte-for-byte against the vendored upstream
binary in `TestLivePhaseBamSplit` (clean, symmetric/repaired chimera, and the
`-A`/`-F` cases). The split BAMs carry a verbatim copy of the input header (no
`@PG`).

`-F` **does** change the `-b` output: with chimera repair off, the `phased &&
flip` chimera bucket can never fire, so a read that the default routes to
`PREFIX.chimera.bam` instead lands in a haplotype bucket.

**Phasing is deterministic (no MCMC).** Upstream `phase.c` has no
Markov-chain-Monte-Carlo step. The per-site haplotype assignment comes
from a Viterbi-style dynamic program (`dynaprog`, phase.c:163) over `k`-bit
local-haplotype states, followed by the deterministic `fragphase`
chimera-repair scan. The Go port replicates that DP, `fragphase`, `genmask`
(the `FL` masked regions) and the khash/ksort emit order — including the
in-place Cuckoo-style khash kick-out rehash that keeps the `EV` tie order
over equal-`vpos` fragments byte-identical to upstream after the fragment
table grows. The full stream (`PS`/`FL`/`M`/`EV`) is verified byte-for-byte
against the upstream binary on simple (`TestLivePhase`) and complex
chimera+`FL`+table-grow (`TestLivePhaseComplex`) fixtures, and the khash
rehash has binary-free unit tests (`TestUnitFragKhash*`).

**Low-`-q` het discovery is byte-parity.** `-q` is the minimum het
Phred-LOD (`g.min_varLOD`, default 37) — a pileup column is treated as a
variant only when its `gl2cns` LOD reaches it. Lowering `-q` admits
lower-confidence (e.g. marginal-base-quality) het sites; the het *set* and
the whole `PS`/`FL`/`M`/`EV` stream match upstream byte-for-byte across a
`-Q`×`-q` sweep that straddles the LOD boundary (`TestLivePhaseLowQ`,
`TestLivePhaseMarginalQ`), and the base-admission / variant-column rule has
binary-free unit tests (`TestUnitAdmitPhaseBase`,
`TestUnitIsPhaseVariantColumn`).
>
> A former divergence here — a missing het block at low `-q` with
> marginal-quality bases — was a **CLI flag-wiring bug**: `-q` had been
> bound to an unused min-MAPQ field while the het-LOD threshold was
> hardcoded at 37, so it dropped every below-37-LOD het regardless of `-q`.
> `samtools phase` has **no** MAPQ CLI flag (MAPQ only enters via
> `min(baseQ, mapQ)` in het detection and the per-read `core.qual==0` skip
> in fragment build). Fixed by routing `-q` to `PhaseOptions.MinVarLOD`.

## Deviations from upstream samtools

The following are intentionally out of scope or deferred and will land in
follow-up PRs.

- **`-L regions.bed`.** `samtools view -L` is supported: a per-chromosome
  interval tree is built from the BED and records are kept only when their
  `[Pos, Pos+refLen)` half-open range overlaps at least one BED interval
  on the record's reference. The walk is always a linear scan (no
  `.bai` shortcut yet); `-M`/`--use-multi-region-iterator` is accepted but
  produces an identical record set, so we always run the full intersection.
- **CRAM** read and write are supported throughout (rANS 4x8/4x16 in-tree
  pure Go; `ulikunitz/xz` confined to the LZMA block codec; X_EXT bzip2
  encode in-tree). The `-T/--reference` FASTA is consumed for CRAM
  reference resolution. v2.1 decode and v3.0/v3.1 read+write are validated
  byte-for-byte against live `samtools`; the only residuals are the network
  REF_PATH/EBI fetch and CRAM v4.0 (spec not final).
- **Multi-threading.** `-@/--threads` drives a genuine parallel BGZF
  compressor for the BAM-writing subcommands (`view`, `sort`, `markdup`)
  **and a parallel BGZF decompressor on the input path** for `view`,
  `flagstat`, `idxstats` (no-index scan), `stats`, and `depth`: a
  BGZF-wrapped BAM input is inflated block-by-block across `-@` worker
  goroutines via `bgzf.MultiReader`, which reorders the decoded blocks so the
  byte stream — and every record and output line — is byte-identical for any
  thread count; only decode throughput changes. The remaining deferral is
  parallel *input* **CRAM** slice decode (CRAM uses its own container framing,
  not BGZF blocks, so it is decoded single-threaded) — perf-only, not a
  feature gap.
- **`--no-PG`** is accepted but has no observable effect — none of our
  subcommands inject a `@PG` line into the header.
- `samtools sort` produces deterministic output (stable sort + QName
  tie-break) which differs subtly from upstream samtools, which uses an
  unstable parallel sort and may permute records that share their primary
  key.
- `samtools depth` requires identical `@SQ` ordering across all inputs and
  reports an error when they differ to avoid mislabelling columns.
- `samtools fastq` warns on coordinate-sorted input. Non-adjacent mates
  are not joined. Use `samtools collate` before splitting paired output.

## What this unblocks

With `view`, `sort`, `index`, `flagstat`, `depth`, and `fastq` landed,
the natural next slices are:

- `samtools mpileup` and `bcftools mpileup` (depth's per-position scan is
  most of the iteration scaffold).
- `mosdepth` (pick #9 of the 2026 ranking — coverage-summary tool that
  builds on top of indexed BAM iteration).
- A coordinate-sorted code-path for `fastq -1/-2` that pairs records on
  disk (currently this configuration falls back to interleaved output).
- Multi-threaded sort, index, depth, and fastq once a profiling pass
  shows where the single-threaded baselines bottleneck.

## References

- [SAM/BAM specification](https://samtools.github.io/hts-specs/SAMv1.pdf).
- `reference_code/samtools/sam.c`, `bam.c` (vendored upstream — read-only).
