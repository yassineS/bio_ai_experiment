// Package runner executes the parity matrix: for each Entry it resolves our
// freshly built tool binary and the vendored upstream binary, runs both on the
// generated fixtures, compares their output per the entry's compare mode, and
// records timing. Results aggregate into a Report.
package runner

import (
	"bytes"
	"compress/gzip"
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"strings"
	"time"

	"github.com/yassineS/bio_ai_experiment/pipeline/fixtures"
	"github.com/yassineS/bio_ai_experiment/pipeline/internal/upstream"
	"github.com/yassineS/bio_ai_experiment/pipeline/matrix"
)

// Status is the outcome category for one entry.
type Status string

const (
	StatusPass    Status = "PASS"    // byte-exact (or within tolerance) match
	StatusSimilar Status = "SIMILAR" // similarity mode matched within tolerance
	StatusDiverge Status = "DIVERGE" // outputs differ (a real failure)
	StatusSkip    Status = "SKIP"    // entry was skipped (Entry.Skip set)
	StatusError   Status = "ERROR"   // a binary failed to run / setup error
)

// Result is the outcome of one matrix entry.
type Result struct {
	Tool            string        `json:"tool"`
	Name            string        `json:"name"`
	Args            []string      `json:"args"`
	PortArgs        []string      `json:"port_args,omitempty"`
	OracleArgs      []string      `json:"oracle_args,omitempty"`
	Input           string        `json:"input"`
	Compare         string        `json:"compare"`
	Heavy           bool          `json:"heavy"`
	Status          Status        `json:"status"`
	Detail          string        `json:"detail,omitempty"`
	MaxDeviation    float64       `json:"max_deviation,omitempty"`
	MaxAbsDeviation float64       `json:"max_abs_deviation,omitempty"`
	OursMillis      int64         `json:"ours_ms"`
	UpstreamMs      int64         `json:"upstream_ms"`
	TimingRatio     float64       `json:"timing_ratio,omitempty"` // ours/upstream
	oursDur         time.Duration `json:"-"`
	upDur           time.Duration `json:"-"`
}

// Config controls a run.
type Config struct {
	OurDir, UpstreamDir string
	Manifest            *fixtures.Manifest
	CacheDir            string // where to build our binaries
	Logf                func(format string, args ...any)
}

func (c Config) log(format string, args ...any) {
	if c.Logf != nil {
		c.Logf(format, args...)
	}
}

// RunEntry executes one entry and returns its result.
func RunEntry(cfg Config, e matrix.Entry) Result {
	res := Result{
		Tool:    e.Tool,
		Name:    e.Name,
		Args:    e.Args,
		Input:   string(e.Input),
		Compare: string(e.CompareModeOrDefault()),
		Heavy:   e.Heavy,
	}
	// PIPELINE_NO_SKIP=1 force-runs entries that carry a documented Skip, so a
	// maintainer can re-triage whether a skip is still warranted (e.g. after a
	// tool fix lands) without editing the matrix. Off by default.
	if e.Skip != "" && os.Getenv("PIPELINE_NO_SKIP") == "" {
		res.Status = StatusSkip
		res.Detail = e.Skip
		return res
	}
	if e.ExpectedExit < 0 || e.ExpectedExit > 255 {
		res.Status = StatusError
		res.Detail = fmt.Sprintf("invalid ExpectedExit %d", e.ExpectedExit)
		return res
	}
	if e.ExpectedExit != 0 && (e.CompareModeOrDefault() != matrix.ByteExact || len(e.OutputFiles) > 0) {
		res.Status = StatusError
		res.Detail = "nonzero ExpectedExit requires ByteExact with no output files"
		return res
	}

	var oursBin string
	var err error
	if cfg.OurDir != "" {
		oursBin = filepath.Join(cfg.OurDir, e.Tool)
	} else {
		oursBin, err = upstream.OurBinary(e.Tool, cfg.CacheDir)
	}
	if err != nil {
		res.Status = StatusError
		res.Detail = err.Error()
		return res
	}
	upBin, err := cfg.oracle(e.UpstreamKey())
	if err != nil {
		res.Status = StatusError
		res.Detail = err.Error()
		return res
	}
	if e.ExpectedExit != 0 {
		for _, bin := range []string{oursBin, upBin} {
			if err := checkExpectedExitScript(bin); err != nil {
				res.Status = StatusError
				res.Detail = err.Error()
				return res
			}
		}
	}

	// When the entry writes to an output prefix (vcftools/mosdepth), each side
	// gets its own temp dir and {out} resolves to "<dir>/out". Otherwise both
	// sides share the resolved args and the runner compares stdout.
	usesOutPrefix := len(e.OutputFiles) > 0 || len(e.CopyToOut) > 0 || e.Compare == matrix.CNVRegions || e.Compare == matrix.PolysomyCalls
	var ourDir, upDir string
	if usesOutPrefix {
		ourDir, upDir, err = mkOutDirs(cfg.CacheDir)
		if err != nil {
			res.Status = StatusError
			res.Detail = err.Error()
			return res
		}
		defer os.RemoveAll(ourDir)
		defer os.RemoveAll(upDir)
	}

	// Per-side argument templates: OurArgs / UpstreamArgs override the shared
	// Args for tools whose CLI shape differs from upstream's.
	ourTemplate := e.Args
	if e.OurArgs != nil {
		ourTemplate = e.OurArgs
	}
	upTemplate := e.Args
	if e.UpstreamArgs != nil {
		upTemplate = e.UpstreamArgs
	}

	ourPrefix, upPrefix := "", ""
	if usesOutPrefix {
		ourPrefix = filepath.Join(ourDir, "out")
		upPrefix = filepath.Join(upDir, "out")
	}
	ourArgs, err := resolvePlaceholders(ourTemplate, cfg.Manifest, ourPrefix)
	if err != nil {
		res.Status = StatusError
		res.Detail = err.Error()
		return res
	}
	upArgs, err := resolvePlaceholders(upTemplate, cfg.Manifest, upPrefix)
	if err != nil {
		res.Status = StatusError
		res.Detail = err.Error()
		return res
	}

	// CopyToOut: stage fixture copies into each side's output dir so tools that
	// write alongside their input (e.g. bgzip -r → <file>.gzi) operate on an
	// isolated per-side copy.
	if len(e.CopyToOut) > 0 {
		for tok, suffix := range e.CopyToOut {
			src := cfg.Manifest.Path(tok)
			if src == "" {
				res.Status = StatusError
				res.Detail = fmt.Sprintf("CopyToOut: fixture %q not in manifest", tok)
				return res
			}
			for _, dir := range []string{ourDir, upDir} {
				if err := copyFile(src, filepath.Join(dir, "out"+suffix)); err != nil {
					res.Status = StatusError
					res.Detail = fmt.Sprintf("CopyToOut %s: %v", tok, err)
					return res
				}
			}
		}
	}

	// Our invocation: prepend subcommand only when our binary uses it.
	if e.UsesSubcommand && e.Subcommand != "" {
		ourArgs = append([]string{e.Subcommand}, ourArgs...)
	}
	// Upstream invocation: prepend the subcommand if present.
	if e.Subcommand != "" {
		upArgs = append([]string{e.Subcommand}, upArgs...)
	}

	// Record templates rather than deleted temporary paths for reproducibility.
	res.PortArgs, res.OracleArgs = ourTemplate, upTemplate
	if e.Subcommand != "" {
		res.OracleArgs = append([]string{e.Subcommand}, upTemplate...)
		if e.UsesSubcommand {
			res.PortArgs = append([]string{e.Subcommand}, ourTemplate...)
		}
	}

	// The plain ByteExact-stdout compare (no output-prefix files, no BGZF/BAM
	// re-decode, not Similarity) is the only path whose comparison is genuinely
	// bounded-memory-able end to end: both children's stdout can be streamed
	// straight through a StreamDigester (provenance-strip + md5 + 64 KiB head) and
	// compared by digest, never buffering the whole output. This is the path the
	// ~17 GB heavy cells (mpileup/call/isec) take, so it is the one that would
	// OOM if both stdouts were held in RAM — hence it streams. The remaining
	// modes (BGZFDecoded/BAMDecoded need the full bytes to feed a decoder;
	// Similarity needs field-by-field line comparison; OutputFiles reads files
	// off disk) keep the buffered timedRun path below.
	if e.ExpectedExit == 0 && !usesOutPrefix && e.CompareModeOrDefault() == matrix.ByteExact {
		return runByteExactStreaming(res, oursBin, ourArgs, upBin, upArgs)
	}

	ourOut, ourErr, ourDur, ourRunErr := timedRun(oursBin, ourArgs)
	upOut, upErr, upDur, upRunErr := timedRun(upBin, upArgs)

	res.oursDur, res.upDur = ourDur, upDur
	res.OursMillis = ourDur.Milliseconds()
	res.UpstreamMs = upDur.Milliseconds()
	if upDur > 0 {
		res.TimingRatio = float64(ourDur) / float64(upDur)
	}

	if e.ExpectedExit != 0 {
		ourStatus, ourExited := numericExitStatus(ourRunErr)
		upStatus, upExited := numericExitStatus(upRunErr)
		switch {
		case !ourExited || !upExited:
			res.Status = StatusError
			res.Detail = fmt.Sprintf("expected exit %d but a command could not exit normally: ours=%v upstream=%v",
				e.ExpectedExit, ourRunErr, upRunErr)
		case ourStatus != e.ExpectedExit || upStatus != e.ExpectedExit:
			res.Status = StatusDiverge
			res.Detail = fmt.Sprintf("expected exit %d: ours=%d upstream=%d\nours stderr: %s\nupstream stderr: %s",
				e.ExpectedExit, ourStatus, upStatus, trunc(string(ourErr)), trunc(string(upErr)))
		case !bytes.Equal(ourOut, upOut):
			res.Status = StatusDiverge
			res.Detail = "stdout differs: " + firstDiff(ourOut, upOut)
		case !bytes.Equal(ourErr, upErr):
			res.Status = StatusDiverge
			res.Detail = "stderr differs: " + firstDiff(ourErr, upErr)
		case len(bytes.TrimSpace(ourErr)) == 0:
			res.Status = StatusDiverge
			res.Detail = "expected a nonblank stderr diagnostic"
		default:
			res.Status = StatusPass
		}
		return res
	}

	if ourRunErr != nil && upRunErr != nil {
		res.Status = StatusError
		res.Detail = fmt.Sprintf("both commands failed: ours=%v %s upstream=%v %s", ourRunErr, trunc(string(ourErr)), upRunErr, trunc(string(upErr)))
		return res
	}
	if (ourRunErr == nil) != (upRunErr == nil) {
		res.Status = StatusDiverge
		res.Detail = fmt.Sprintf("exit mismatch: ours_err=%v upstream_err=%v\nours stderr: %s\nupstream stderr: %s",
			ourRunErr, upRunErr, trunc(string(ourErr)), trunc(string(upErr)))
		return res
	}

	// Decode binary stdout before comparing, for tools that emit BGZF/BAM whose
	// framing is not byte-comparable but whose decoded content must match.
	switch e.CompareModeOrDefault() {
	case matrix.BGZFDecoded:
		o, oerr := gunzipAll(ourOut)
		u, uerr := gunzipAll(upOut)
		if oerr != nil || uerr != nil {
			res.Status = StatusError
			res.Detail = fmt.Sprintf("BGZF decode failed: ours=%v upstream=%v", oerr, uerr)
			return res
		}
		ourOut, upOut = o, u
	case matrix.BAMDecoded:
		// Decode BOTH sides with the upstream samtools (the canonical decoder),
		// regardless of which tool produced the BAM (e.g. bedtobam's upstream is
		// bedtools), so only the record content is compared.
		samBin, serr := cfg.oracle("samtools")
		if serr != nil {
			res.Status = StatusError
			res.Detail = "BAM decode needs the upstream samtools binary: " + serr.Error()
			return res
		}
		o, oerr := decodeBAM(samBin, ourOut)
		u, uerr := decodeBAM(samBin, upOut)
		if oerr != nil || uerr != nil {
			res.Status = StatusError
			res.Detail = fmt.Sprintf("BAM decode failed: ours=%v upstream=%v", oerr, uerr)
			return res
		}
		ourOut, upOut = o, u
	}

	var cmp CompareResult
	switch {
	case e.Compare == matrix.CNVRegions || e.Compare == matrix.PolysomyCalls || e.Compare == matrix.VCFRecords:
		cmp, err = compareRecords(e.Compare, ourOut, upOut, filepath.Join(upDir, "out"))
		if err != nil {
			res.Status = StatusError
			res.Detail = err.Error()
			return res
		}
		if cmp.Equal {
			res.Status = StatusPass
		} else {
			res.Status = StatusDiverge
		}
	case len(e.OutputFiles) > 0:
		// Compare the named output files between the two prefixes (decompressing
		// .gz, stripping provenance). The compare mode still selects byte-exact
		// vs similarity for the file contents.
		cmp = CompareOutputFiles(filepath.Join(ourDir, "out"), filepath.Join(upDir, "out"),
			e.OutputFiles, e.CompareModeOrDefault(), resolveEpsilon(e.Tolerance))
		if cmp.Equal {
			if e.CompareModeOrDefault() == matrix.Similarity {
				res.Status = StatusSimilar
			} else {
				res.Status = StatusPass
			}
		} else {
			res.Status = StatusDiverge
		}
	case e.CompareModeOrDefault() == matrix.Similarity:
		cmp = CompareSimilarity(ourOut, upOut, resolveEpsilon(e.Tolerance))
		if cmp.Equal {
			res.Status = StatusSimilar
		} else {
			res.Status = StatusDiverge
		}
	default: // ByteExact on stdout
		cmp = CompareByteExact(ourOut, upOut)
		if cmp.Equal {
			res.Status = StatusPass
		} else {
			res.Status = StatusDiverge
		}
	}
	res.MaxDeviation = cmp.MaxDeviation
	res.MaxAbsDeviation = cmp.MaxAbsDeviation
	if !cmp.Equal {
		res.Detail = cmp.Detail
	}
	return res
}

// checkExpectedExitScript rejects missing or unreadable Perl script paths
// before the interpreter can report their launch failure as its own exit code.
func checkExpectedExitScript(bin string) error {
	if !strings.HasSuffix(bin, ".pl") {
		return nil
	}
	info, err := os.Stat(bin)
	if err != nil {
		return err
	}
	if !info.Mode().IsRegular() {
		return fmt.Errorf("cannot run %q: expected a regular script file", bin)
	}
	f, err := os.Open(bin)
	if err != nil {
		return err
	}
	return f.Close()
}

func numericExitStatus(err error) (int, bool) {
	if err == nil {
		return 0, true
	}
	var exit *exec.ExitError
	if errors.As(err, &exit) && exit.Exited() {
		return exit.ExitCode(), true
	}
	return 0, false
}

// runByteExactStreaming runs both binaries with their stdout streamed through a
// StreamDigester and compares the two digests, so a byte-exact stdout compare
// never buffers either full output in RAM (the bounded-memory path for the heavy
// mpileup/call/isec cells). It fills the timing fields and returns the final
// Result. Its PASS/DIVERGE verdict is identical to the buffered
// CompareByteExact(ourOut, upOut) path — digest equality over the
// provenance-stripped streams is equality of the streams (see CompareDigests).
func runByteExactStreaming(res Result, oursBin string, ourArgs []string, upBin string, upArgs []string) Result {
	ourSum, ourHead, ourErr, ourDur, ourRunErr := timedRunStreaming(oursBin, ourArgs)
	upSum, upHead, upErr, upDur, upRunErr := timedRunStreaming(upBin, upArgs)

	res.oursDur, res.upDur = ourDur, upDur
	res.OursMillis = ourDur.Milliseconds()
	res.UpstreamMs = upDur.Milliseconds()
	if upDur > 0 {
		res.TimingRatio = float64(ourDur) / float64(upDur)
	}

	if ourRunErr != nil && upRunErr != nil {
		res.Status = StatusError
		res.Detail = fmt.Sprintf("both commands failed: ours=%v %s upstream=%v %s", ourRunErr, trunc(string(ourErr)), upRunErr, trunc(string(upErr)))
		return res
	}
	if (ourRunErr == nil) != (upRunErr == nil) {
		res.Status = StatusDiverge
		res.Detail = fmt.Sprintf("exit mismatch: ours_err=%v upstream_err=%v\nours stderr: %s\nupstream stderr: %s",
			ourRunErr, upRunErr, trunc(string(ourErr)), trunc(string(upErr)))
		return res
	}

	cmp := CompareDigests(ourSum, ourHead, upSum, upHead)
	if cmp.Equal {
		res.Status = StatusPass
	} else {
		res.Status = StatusDiverge
		res.Detail = cmp.Detail
	}
	return res
}

// mkOutDirs creates a fresh pair of per-entry output directories (one for our
// tool, one for upstream) under the cache dir and returns their absolute paths.
func mkOutDirs(cacheDir string) (ourDir, upDir string, err error) {
	base, err := os.MkdirTemp(cacheDir, "out-")
	if err != nil {
		return "", "", err
	}
	ourDir = filepath.Join(base, "ours")
	upDir = filepath.Join(base, "up")
	if err := os.MkdirAll(ourDir, 0o755); err != nil {
		return "", "", err
	}
	if err := os.MkdirAll(upDir, 0o755); err != nil {
		return "", "", err
	}
	return ourDir, upDir, nil
}

// timedRun runs a binary with args, returning stdout, stderr, wall-clock, and a
// run error (non-zero exit). A binary path ending in ".pl" is invoked through
// `perl` (prinseq ships as a Perl script, not a compiled binary).
func timedRun(bin string, args []string) (stdout, stderr []byte, dur time.Duration, err error) {
	var cmd *exec.Cmd
	if strings.HasSuffix(bin, ".pl") {
		cmd = exec.Command("perl", append([]string{bin}, args...)...)
	} else {
		cmd = exec.Command(bin, args...)
	}
	var out, errb bytes.Buffer
	cmd.Stdout = &out
	cmd.Stderr = &errb
	start := time.Now()
	err = cmd.Run()
	dur = time.Since(start)
	return out.Bytes(), errb.Bytes(), dur, err
}

// timedRunStreaming runs a binary with args like timedRun, but pipes its stdout
// straight into a StreamDigester instead of a bytes.Buffer, so the child's
// (potentially multi-GB) stdout is provenance-stripped and hashed on the fly
// without ever being held whole in RAM. It returns the digest, the ~64 KiB head
// snippet, stderr (kept whole — it is small tool diagnostics), wall-clock, and a
// run error. This is the bounded-memory core of the ByteExact stdout compare
// (the same StreamDigester the realparity/realbench harnesses use for the heavy
// genome-scale cells). Memory is O(64 KiB) plus one partial line, not O(stdout).
func timedRunStreaming(bin string, args []string) (sum [16]byte, head, stderr []byte, dur time.Duration, err error) {
	var cmd *exec.Cmd
	if strings.HasSuffix(bin, ".pl") {
		cmd = exec.Command("perl", append([]string{bin}, args...)...)
	} else {
		cmd = exec.Command(bin, args...)
	}
	dig := NewStreamDigester()
	var errb bytes.Buffer
	cmd.Stdout = dig
	cmd.Stderr = &errb
	start := time.Now()
	runErr := cmd.Run()
	dur = time.Since(start)
	// Close the digester to flush the final partial line before reading Sum/Head,
	// even on a run error (the head still aids diagnosis).
	if cerr := dig.Close(); cerr != nil && runErr == nil {
		runErr = cerr
	}
	return dig.Sum(), dig.Head(), errb.Bytes(), dur, runErr
}

// copyFile copies src to dst, creating dst's parent directory if needed.
func copyFile(src, dst string) error {
	if err := os.MkdirAll(filepath.Dir(dst), 0o755); err != nil {
		return err
	}
	in, err := os.Open(src)
	if err != nil {
		return err
	}
	defer in.Close()
	out, err := os.Create(dst)
	if err != nil {
		return err
	}
	if _, err := io.Copy(out, in); err != nil {
		out.Close()
		return err
	}
	return out.Close()
}

// gunzipAll decompresses a (possibly multi-member, e.g. BGZF) gzip stream in
// full. BGZF is a series of concatenated gzip members, which compress/gzip
// reads transparently via Reader.Multistream.
func gunzipAll(b []byte) ([]byte, error) {
	if len(b) == 0 {
		return b, nil
	}
	zr, err := gzip.NewReader(bytes.NewReader(b))
	if err != nil {
		return nil, err
	}
	defer zr.Close()
	return io.ReadAll(zr)
}

// decodeBAM pipes BAM bytes through `samtools view -h -` and returns the SAM
// text, so two BAMs with different BGZF framing can be compared by their
// decoded records (the @PG/@CO provenance is stripped by CompareByteExact).
func decodeBAM(samtoolsBin string, bam []byte) ([]byte, error) {
	if len(bam) == 0 {
		return bam, nil
	}
	cmd := exec.Command(samtoolsBin, "view", "-h", "-")
	cmd.Stdin = bytes.NewReader(bam)
	var out, errb bytes.Buffer
	cmd.Stdout = &out
	cmd.Stderr = &errb
	if err := cmd.Run(); err != nil {
		return nil, fmt.Errorf("%v: %s", err, trunc(errb.String()))
	}
	return out.Bytes(), nil
}

// Match fixture names without interpreting numeric bcftools subscripts
// such as %ALT{0}. Never pass a misspelled fixture through to both CLIs.
var fixtureToken = regexp.MustCompile(`\{[a-z][a-z0-9_]*\}`)

func resolvePlaceholders(args []string, m *fixtures.Manifest, outPrefix string) ([]string, error) {
	out := make([]string, len(args))
	for i, arg := range args {
		var err error
		out[i] = fixtureToken.ReplaceAllStringFunc(arg, func(token string) string {
			key := token[1 : len(token)-1]
			if key == "out" {
				if outPrefix == "" {
					err = fmt.Errorf("arg %q uses {out} without an output directory", arg)
				}
				return outPrefix
			}
			path := m.Path(key)
			if path == "" {
				err = fmt.Errorf("fixture %q not in manifest (needed by arg %q)", key, arg)
			}
			return path
		})
		if err != nil {
			return nil, err
		}
	}
	return out, nil
}

func (c Config) oracle(tool string) (string, error) {
	if c.UpstreamDir != "" {
		return filepath.Join(c.UpstreamDir, tool), nil
	}
	return upstream.Binary(tool)
}
