package realbench

import (
	"compress/gzip"
	"crypto/sha256"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"regexp"
	"slices"
	"strings"
	"time"

	"github.com/yassineS/bio_ai_experiment/pipeline/runner"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/vcf"
)

// Config is the fully-resolved run configuration for one tier.
type Config struct {
	Tier     string
	Inputs   Inputs
	Reps     int
	OutDir   string
	TmpDir   string
	Verbose  bool
	resolver *BinResolver
	cells    []CellSpec
}

// ResolveInputs builds an Inputs from the raw CLI paths, absolutising each.
func ResolveInputs(ref, bam, cram, vcf, fastq1, fastq2, bed, gff string) Inputs {
	return Inputs{
		Ref:    abs(ref),
		BAM:    abs(bam),
		CRAM:   abs(cram),
		VCF:    abs(vcf),
		Fastq1: abs(fastq1),
		Fastq2: abs(fastq2),
		BED:    abs(bed),
		GFF:    abs(gff),
	}
}

// WithResolver returns cfg with the binary resolver attached (the resolver is an
// unexported field so the CLI sets it through this helper).
func WithResolver(cfg Config, r *BinResolver) Config {
	cfg.resolver = r
	return cfg
}

// WithFilter selects the matrix cells whose tool/name matches pattern. An
// empty pattern selects the full matrix. Invalid or unmatched patterns error.
func WithFilter(cfg Config, pattern string) (Config, error) {
	cfg.cells = nil
	if pattern == "" {
		return cfg, nil
	}
	filter, err := regexp.Compile(pattern)
	if err != nil {
		return cfg, fmt.Errorf("invalid -run expression: %w", err)
	}
	for _, spec := range Matrix(cfg.Tier) {
		if filter.MatchString(spec.Tool + "/" + spec.Name) {
			cfg.cells = append(cfg.cells, spec)
		}
	}
	if len(cfg.cells) == 0 {
		return cfg, fmt.Errorf("-run %q matched no cells", pattern)
	}
	return cfg, nil
}

// deriveSamtools resolves the samtools binary used for the prerequisite BAM
// transforms (name-collate / fixmate-ready) in deriveInputs. It prefers the
// UPSTREAM samtools (the oracle the derived inputs feed) so the transform can't
// smuggle an ours-only quirk into both sides, and falls back to our samtools
// when upstream is unavailable. Returns "" when neither resolves (or no resolver
// is attached), in which case the BAM-dependent cells SKIP.
func (cfg Config) deriveSamtools() string {
	if cfg.resolver == nil {
		return ""
	}
	if up := cfg.resolver.upstreamBinary("samtools"); up.Path != "" {
		return up.Path
	}
	return cfg.resolver.ourBinary("samtools")
}

// Run executes the selected matrix cells for the configured tier and returns the report.
// It never returns an error for an individual cell (those become
// PASS/DIFF/SKIP/ERROR rows); it only errors on a setup problem that prevents
// producing a report at all.
func Run(cfg Config) (*Report, error) {
	rep := &Report{
		Tier:      cfg.Tier,
		Generated: time.Now().UTC(),
		Reps:      cfg.Reps,
		Machine:   machineInfo(),
	}
	// Derive the synthetic bed* inputs (BED4/BEDPE/window/bedgraph), the
	// prerequisite BAM transforms (name-collated / fixmate'd) and the
	// sample-rename map from the real inputs so the cells that need more than
	// the raw input run against an honest one. The BAM transforms are produced
	// ONCE with a resolved samtools (upstream preferred, else ours) and fed to
	// BOTH sides identically, keeping the comparison fair.
	cells := cfg.cells
	var derived Inputs
	var err error
	if cells == nil {
		cells = Matrix(cfg.Tier)
		derived, err = deriveInputs(cfg.Inputs, cfg.TmpDir, cfg.deriveSamtools())
	} else {
		var needs InputKind
		for _, spec := range cells {
			needs |= spec.Need
		}
		var samtoolsBin string
		if cfg.Inputs.BAM != "" && needs&bamDerivations != 0 {
			samtoolsBin = cfg.deriveSamtools()
		}
		derived, err = deriveInputsForNeeds(cfg.Inputs, cfg.TmpDir, samtoolsBin, needs)
	}
	if err != nil {
		return nil, fmt.Errorf("deriving matrix inputs: %w", err)
	}
	cfg.Inputs = derived
	for _, spec := range cells {
		rep.Cells = append(rep.Cells, runCell(cfg, spec))
	}
	rep.finalize()
	return rep, nil
}

// runCell runs one cell: SKIP when its required input or binary is absent,
// otherwise time and compare both sides. The returned CellRecord is fully
// populated (parity, measurements, note); finalize() derives the ratios.
func runCell(cfg Config, spec CellSpec) CellRecord {
	res := CellRecord{
		Tool:       spec.Tool,
		Name:       spec.Name,
		Subcommand: spec.Subcommand,
		Tier:       cfg.Tier,
	}

	if miss := cfg.Inputs.missing(spec.Need); miss != "" {
		res.Parity = "SKIP"
		res.Note = "missing required input " + miss
		return res
	}

	ourBin := cfg.resolver.ourBinary(spec.Tool)
	if ourBin == "" {
		res.Parity = "SKIP"
		res.Note = "our " + spec.Tool + " binary not resolved"
		return res
	}

	// Ours always runs (perf cell at minimum).
	ourSum, ourMeas, ourErr := runSide(cfg, spec, ourBin, nil, false, false)
	if ourMeas != nil {
		res.Ours = measToSide(*ourMeas)
	}

	// Ours-only cells (no upstream pair) are perf cells: record SKIP parity.
	if spec.Post == PostOursOnly {
		res.Parity = "SKIP"
		if ourErr != nil {
			res.Parity = "ERROR"
			res.Note = "ours-only run failed: " + ourErr.Error()
		} else {
			res.Note = "ours-only perf cell (no upstream pair)"
		}
		return res
	}

	up := cfg.resolver.upstreamBinary(spec.Tool)
	if up.Path == "" {
		// No upstream binary available — degrade to an ours-only perf cell.
		res.Parity = "SKIP"
		note := up.NoteWhen
		if note == "" {
			note = "upstream " + spec.Tool + " not resolved"
		}
		res.Note = note + " (ran ours only)"
		if ourErr != nil {
			res.Parity = "ERROR"
			res.Note = "ours run failed: " + ourErr.Error()
		}
		return res
	}

	upSum, upMeas, upErr := runSide(cfg, spec, up.Path, up.UpStub, up.IsPerl, true)
	if upMeas != nil {
		res.Up = measToSide(*upMeas)
	}

	// The matrix uses valid inputs. A shared failure is not a successful check.
	if spec.Post == PostNone && (ourErr == nil) != (upErr == nil) {
		res.Parity = "DIFF"
		res.Note = fmt.Sprintf("exit verdict differs: ours_err=%v upstream_err=%v", ourErr, upErr)
		return res
	}
	if ourErr != nil || upErr != nil {
		res.Parity = "ERROR"
		res.Note = fmt.Sprintf("execution failed: ours_err=%v upstream_err=%v", ourErr, upErr)
		return res
	}

	if ourSum == upSum {
		res.Parity = "PASS"
		return res
	}
	res.Parity = "DIFF"
	res.Note = fmt.Sprintf("provenance-stripped outputs differ (digests %x vs %x)", ourSum, upSum)
	return res
}

// runSide builds the argv for one binary, runs it reps times streaming stdout
// through a provenance-filtering digester, and returns the digest of the
// comparable stream, the reduced measurement, and any execution error. No rep
// ever holds the full output in memory.
//
// upStub is the leading upstream argv (e.g. the bedtools subcommand) prepended
// before the cell's args; it is nil/empty for our binary and for upstream tools
// that take no sub. perl=true runs the binary through `perl` (prinseq).
// isUpstream selects which side's samtools decodes a StdoutView cell's captured
// BAM (ours for the ours side, upstream for the other).
func runSide(cfg Config, spec CellSpec, bin string, upStub []string, perl, isUpstream bool) (sum [16]byte, meas *Measurement, err error) {
	args, runBin, outPath, workDir, cleanup, berr := buildSide(cfg, spec, bin, upStub, perl)
	if cleanup != nil {
		defer cleanup()
	}
	if berr != nil {
		return sum, nil, berr
	}

	var env []string
	if spec.NeedsCRAMEnv {
		env = cramEnv(os.Environ())
	}

	switch spec.Post {
	case PostStdout:
		dig := runner.NewStreamDigester()
		m, rerr := repeatRun(cfg.Reps, runBin, args, "", workDir, env, dig)
		if rerr != nil {
			return sum, &m, rerr
		}
		if cerr := dig.Close(); cerr != nil {
			return sum, &m, cerr
		}
		return dig.Sum(), &m, nil

	case PostStdoutGzip:
		// The command's stdout is a gzip/BGZF stream. The timed reps discard it;
		// one extra, untimed rep streams stdout through a gzip reader into the
		// digester so the decompressed payload is compared (framing-independent).
		m, rerr := repeatRun(cfg.Reps, runBin, args, "", workDir, env, nil)
		if rerr != nil {
			return sum, &m, rerr
		}
		s, derr := digestGzipStdout(runBin, args, workDir, env)
		if derr != nil {
			return sum, &m, derr
		}
		return s, &m, nil

	case PostNone, PostOursOnly:
		// Exit status is the signal; output discarded. PostNone (e.g. quickcheck)
		// compares the two sides' exit verdicts; PostOursOnly has no upstream pair
		// to compare against, so it is a pure perf/exit measurement. Either way we
		// only need to run the command reps times and surface any execution error.
		m, rerr := repeatRun(cfg.Reps, runBin, args, "", workDir, env, nil)
		return sum, &m, rerr

	case PostViewSAM, PostBgzipD, PostFile, PostBAI, PostAlignmentIndex:
		// A StdoutView PostViewSAM cell (e.g. bedtag) writes its comparable BAM to
		// STDOUT, not a file: the timed reps discard stdout, then one extra untimed
		// rep captures stdout into a temp .bam that a resolved samtools re-decodes
		// via `view -h`, so two BAMs with different BGZF framing compare by records.
		if spec.Post == PostViewSAM && spec.StdoutView {
			m, rerr := repeatRun(cfg.Reps, runBin, args, "", workDir, env, nil)
			if rerr != nil {
				return sum, &m, rerr
			}
			s, derr := decodeStdoutAlignment(cfg, spec, runBin, args, workDir, env, isUpstream)
			if derr != nil {
				return sum, &m, fmt.Errorf("post-processing %s stdout: %w", spec.Name, derr)
			}
			return s, &m, nil
		}
		// The command writes a file; stdout is not the comparison stream, so the
		// timed reps discard it. The comparison stream is the re-decoded file
		// (not timed).
		m, rerr := repeatRun(cfg.Reps, runBin, args, "", workDir, env, nil)
		if rerr != nil {
			return sum, &m, rerr
		}
		cmpPath := outPath
		if spec.WorkDirOut {
			cmpPath = filepath.Join(workDir, spec.Compare)
		}
		s, derr := decodeOutput(cfg, spec, bin, cmpPath)
		if derr != nil {
			return sum, &m, fmt.Errorf("post-processing %s output: %w", spec.Name, derr)
		}
		if len(spec.Additional) > 0 {
			// Hash fixed-size file digests in order, preserving mate and shard boundaries.
			h := sha256.New()
			h.Write(s[:])
			for _, name := range spec.Additional {
				path := strings.ReplaceAll(name, phOut, outPath)
				if spec.WorkDirOut {
					path = filepath.Join(workDir, name)
				}
				part, err := decodeOutput(cfg, spec, bin, path)
				if err != nil {
					return sum, &m, fmt.Errorf("reading %s companion %s: %w", spec.Name, name, err)
				}
				h.Write(part[:])
			}
			copy(s[:], h.Sum(nil))
		}
		return s, &m, nil
	}
	return sum, nil, fmt.Errorf("unhandled post kind for %s", spec.Name)
}

// buildSide assembles the argv (with placeholders substituted), the binary to
// exec (handling the `perl <script>` case), the {out} path, the per-side work
// dir, and a cleanup func. For file-producing cells a unique temp output path
// (or work dir) is allocated per side so ours and upstream never clobber each
// other.
func buildSide(cfg Config, spec CellSpec, bin string, upStub []string, perl bool) (args []string, runBin, outPath, workDir string, cleanup func(), err error) {
	cleanup = func() {}
	// Isolate every file-producing invocation, including unmeasured sidecars
	// (e.g. fastp HTML and JSON), without creating a placeholder output file.
	if spec.WorkDirOut || spec.WriteOut != "" {
		d, e := os.MkdirTemp(cfg.TmpDir, "rb-out-*")
		if e != nil {
			return nil, "", "", "", cleanup, e
		}
		cleanup = func() { os.RemoveAll(d) }
		if spec.WorkDirOut {
			workDir = d
		} else {
			outPath = filepath.Join(d, "output"+spec.WriteOut)
		}
	}

	// Choose the cell's argv for this side.
	cellArgs := spec.OurArgs
	if len(upStub) > 0 && spec.UpArgs != nil {
		cellArgs = spec.UpArgs
	}
	subst := substituteArgs(cellArgs, cfg.Inputs, outPath, workDir)
	if i := slices.Index(subst, phVCFRegion); i >= 0 {
		region, e := firstVariantRegion(cfg.Inputs.VCF)
		if e != nil {
			return nil, "", "", "", cleanup, fmt.Errorf("choosing indexed VCF region: %w", e)
		}
		subst[i] = region
	}
	args = append(append([]string{}, upStub...), subst...)

	runBin = bin
	if perl {
		args = append([]string{bin}, args...)
		runBin = "perl"
	}
	return args, runBin, outPath, workDir, cleanup, nil
}

// decodeOutput turns a file-producing cell's written output into the comparable
// digest, per PostKind. For PostViewSAM it re-decodes through `<bin> view -h`
// (so a BAM/CRAM/BCF is compared by decoded records, framing-independent — bin
// is the side's own samtools/bcftools); for PostBgzipD it gzip-decompresses;
// for PostFile it reads the bytes directly. The decode streams through a
// provenance-filtering digester so a multi-GB decode never buffers.
func decodeOutput(cfg Config, spec CellSpec, bin, file string) ([16]byte, error) {
	switch spec.Post {
	case PostViewSAM:
		return decodeAlignment(cfg, spec, bin, file)
	case PostBgzipD:
		return decodeGzip(file)
	case PostAlignmentIndex:
		data, err := runner.ReadAlignmentIndex(file)
		if err != nil {
			return [16]byte{}, err
		}
		hash := sha256.Sum256(data)
		return [16]byte(hash[:16]), nil
	case PostBAI:
		up := cfg.resolver.upstreamBinary("samtools")
		if up.Path == "" {
			return [16]byte{}, fmt.Errorf("upstream samtools required for BAI validation")
		}
		info, err := os.Stat(file)
		if err != nil {
			return [16]byte{}, err
		}
		if info.Size() == 0 {
			return [16]byte{}, fmt.Errorf("empty BAI %s", file)
		}
		return digestCommand(up.Path, []string{"idxstats", "-X", cfg.Inputs.BAM, file}, nil)
	case PostFile:
		return digestFile(file)
	}
	return [16]byte{}, fmt.Errorf("decodeOutput: unhandled post kind for %s", spec.Name)
}

// decodeAlignment compares full records, using upstream bcftools for both BCF
// files and the producing samtools for BAM and CRAM.
func decodeAlignment(cfg Config, spec CellSpec, bin, file string) ([16]byte, error) {
	args := []string{"view", "-h"}
	if spec.Tool == "bcftools" {
		// bcftools view -h emits only the header. Decode all records with the oracle.
		bin = cfg.resolver.upstreamBinary("bcftools").Path
		args = []string{"view"}
	}
	var env []string
	if strings.HasSuffix(file, ".cram") || spec.NeedsCRAMEnv {
		args = append(args, "-T", cfg.Inputs.Ref)
		env = cramEnv(os.Environ())
	}
	args = append(args, file)
	return digestCommand(bin, args, env)
}

func digestCommand(bin string, args, env []string) ([16]byte, error) {
	dig := runner.NewStreamDigester()
	if _, err := runOnce(bin, args, "", "", env, dig); err != nil {
		return [16]byte{}, err
	}
	if cerr := dig.Close(); cerr != nil {
		return [16]byte{}, cerr
	}
	return dig.Sum(), nil
}

// decodeStdoutAlignment handles a StdoutView PostViewSAM cell: it runs the
// command once (untimed), captures its BAM stdout into a temp .bam in cfg.TmpDir,
// then re-decodes that file with the side's own samtools via `view -h` so the
// comparison is by decoded records (framing-independent). The producing binary
// (bedtag / bedtools) has no `view` subcommand of its own, so the decode samtools
// is resolved per side: our samtools for the ours side, upstream's for the other.
// The temp .bam is removed on return.
func decodeStdoutAlignment(cfg Config, spec CellSpec, runBin string, args []string, workDir string, env []string, isUpstream bool) ([16]byte, error) {
	sam := cfg.decodeSamtools(isUpstream)
	if sam == "" {
		return [16]byte{}, fmt.Errorf("no samtools binary to decode %s stdout BAM", spec.Name)
	}
	tmp, err := os.CreateTemp(cfg.TmpDir, "rb-stdout-*.bam")
	if err != nil {
		return [16]byte{}, err
	}
	tmpPath := tmp.Name()
	defer os.Remove(tmpPath)
	// Capture the command's BAM stdout into the temp file (untimed).
	if _, rerr := runOnce(runBin, args, "", workDir, env, tmp); rerr != nil {
		tmp.Close()
		return [16]byte{}, rerr
	}
	if cerr := tmp.Close(); cerr != nil {
		return [16]byte{}, cerr
	}
	return decodeAlignment(cfg, spec, sam, tmpPath)
}

// decodeSamtools resolves the samtools binary that decodes a StdoutView cell's
// captured BAM. It picks the same side as the cell run (upstream samtools for the
// upstream side, our samtools for the ours side) so neither side's decode can mask
// a real difference. Returns "" when the resolver or the chosen samtools is
// unavailable.
func (cfg Config) decodeSamtools(isUpstream bool) string {
	if cfg.resolver == nil {
		return ""
	}
	if isUpstream {
		return cfg.resolver.upstreamBinary("samtools").Path
	}
	return cfg.resolver.ourBinary("samtools")
}

// digestGzipStdout runs the command once (untimed), streaming its gzip/BGZF
// stdout through a multistream gzip reader into a provenance-filtering digester
// via an io.Pipe, so the decompressed payload is digested without buffering the
// (potentially multi-GB) stream.
func digestGzipStdout(bin string, args []string, workDir string, env []string) ([16]byte, error) {
	pr, pw := io.Pipe()
	type result struct {
		sum [16]byte
		err error
	}
	done := make(chan result, 1)
	go func() {
		gr, err := gzip.NewReader(pr)
		if err != nil {
			pr.CloseWithError(err)
			done <- result{err: err}
			return
		}
		gr.Multistream(true)
		sum, derr := digestReader(gr)
		gr.Close()
		// Drain any remaining bytes so the writer never blocks on a full pipe.
		io.Copy(io.Discard, pr)
		done <- result{sum: sum, err: derr}
	}()
	_, runErr := runOnce(bin, args, "", workDir, env, pw)
	pw.Close()
	res := <-done
	if runErr != nil {
		return [16]byte{}, runErr
	}
	return res.sum, res.err
}

// decodeGzip gzip-decompresses file (BGZF is gzip-compatible, multistream) and
// digests its provenance-stripped payload.
func decodeGzip(file string) ([16]byte, error) {
	f, err := os.Open(file)
	if err != nil {
		return [16]byte{}, err
	}
	defer f.Close()
	gr, err := gzip.NewReader(f)
	if err != nil {
		return [16]byte{}, err
	}
	defer gr.Close()
	gr.Multistream(true)
	return digestReader(gr)
}

// digestFile digests a plain file's provenance-stripped bytes.
func digestFile(file string) ([16]byte, error) {
	f, err := os.Open(file)
	if err != nil {
		return [16]byte{}, err
	}
	defer f.Close()
	return digestReader(f)
}

// digestReader streams r through a provenance-filtering digester.
func digestReader(r io.Reader) ([16]byte, error) {
	dig := runner.NewStreamDigester()
	if _, err := io.Copy(dig, r); err != nil {
		return [16]byte{}, err
	}
	if err := dig.Close(); err != nil {
		return [16]byte{}, err
	}
	return dig.Sum(), nil
}

// firstVariantRegion chooses an occupied locus even on contigs with nonnumeric names.
func firstVariantRegion(path string) (string, error) {
	f, err := iohelper.OpenReader(path)
	if err != nil {
		return "", err
	}
	defer f.Close()
	r := vcf.NewReader(f)
	if _, err := r.ReadHeader(); err != nil {
		return "", err
	}
	v, err := r.Read()
	if err != nil {
		return "", err
	}
	return fmt.Sprintf("%s:%d-%d", v.Chrom, v.Pos, v.Pos), nil
}

// cramEnv returns the child environment used for CRAM operations so a missing
// MD5 in the local cache never triggers a network fetch. Pointing REF_PATH at a
// non-existent path plus passing -T <ref> on the command line makes CRAM fully
// local and offline (mirrors realparity).
func cramEnv(base []string) []string {
	out := make([]string, 0, len(base)+2)
	for _, e := range base {
		if strings.HasPrefix(e, "REF_PATH=") || strings.HasPrefix(e, "REF_CACHE=") {
			continue
		}
		out = append(out, e)
	}
	return append(out, "REF_PATH=/dev/null", "REF_CACHE=")
}
