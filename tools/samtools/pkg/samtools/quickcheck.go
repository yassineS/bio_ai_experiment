package samtools

import (
	"bufio"
	"bytes"
	"compress/gzip"
	"encoding/binary"
	"errors"
	"fmt"
	"io"
	"os"
	"strings"
	"syscall"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// QuickcheckOptions configures header and end marker checks.
type QuickcheckOptions struct {
	Verbose          bool // Equivalent to one -v.
	Verbosity        int
	Quiet            bool
	UnmappedExpected bool
	Diagnostics      io.Writer
}

// QuickcheckResult records all failure bits for a single file.
type QuickcheckResult struct {
	Path   string
	OK     bool
	Reason string
	Status int
}

const (
	qcOpen        = 2
	qcNotSequence = 4
	qcHeader      = 8
	qcEOF         = 16
	qcClose       = 32
)

func (o QuickcheckOptions) level() int {
	if o.Verbose {
		return max(o.Verbosity, 1)
	}
	return o.Verbosity
}

func (o QuickcheckOptions) log(level int, format string, args ...any) {
	if o.Diagnostics != nil && o.level() >= level {
		fmt.Fprintf(o.Diagnostics, format+"\n", args...)
	}
}

func (r *QuickcheckResult) fail(o QuickcheckOptions, bit int, message string) {
	r.Status |= bit
	r.OK = false
	if r.Reason != "" {
		r.Reason += "; "
	}
	r.Reason += message
	if !o.Quiet || o.level() >= 2 {
		o.log(0, "%s %s", r.Path, message)
	}
}

// QuickcheckOne examines the header and, for seekable BGZF and CRAM
// streams, the end marker. It does not scan intervening alignment records.
func QuickcheckOne(path string, o QuickcheckOptions) (res QuickcheckResult) {
	res.Path = path
	o.log(3, "checking %s", path)
	f, err := iohelper.OpenRaw(path)
	if err != nil {
		var pe *os.PathError
		if errors.As(err, &pe) {
			err = pe.Err
		}
		msg := err.Error()
		if msg != "" {
			msg = strings.ToUpper(msg[:1]) + msg[1:]
		}
		o.log(4, "[E::hts_open_format] Failed to open file %q : %s", path, msg)
		res.fail(o, qcOpen, "could not be opened for reading.")
		return
	}
	defer func() {
		if err := f.Close(); err != nil {
			res.fail(o, qcClose, "did not close cleanly.")
		}
	}()
	var seeker io.ReadSeeker
	if path == "-" {
		seeker = os.Stdin
	} else {
		seeker, _ = f.(io.ReadSeeker)
	}
	if seeker != nil {
		if _, err := seeker.Seek(0, io.SeekCurrent); errors.Is(err, syscall.ESPIPE) {
			seeker = nil
		}
	}
	raw := bufio.NewReaderSize(f, 65536)
	head, err := raw.Peek(18)
	if err != nil && err != io.EOF {
		res.fail(o, qcOpen, "could not be opened for reading.")
		return
	}
	compressed := bytes.HasPrefix(head, []byte{31, 139})
	blocked := len(head) >= 18 && compressed && head[3]&4 != 0 && string(head[12:16]) == "BC\x02\x00"
	var expected, got int
	if blocked {
		expected = int(binary.LittleEndian.Uint16(head[16:18])) + 1
		block, _ := raw.Peek(expected)
		got = len(block)
	}
	src := raw
	var blockErr error
	var available int
	if compressed {
		z, e := gzip.NewReader(raw)
		switch {
		case e == io.ErrUnexpectedEOF:
			// A partial gzip header has no identifiable sequence content.
			src = bufio.NewReader(bytes.NewReader(nil))
		case e != nil:
			res.fail(o, qcOpen, "could not be opened for reading.")
			return
		case blocked:
			// Classify even an incomplete first block by the bytes it yielded.
			// Do not inspect a later block unless the header extends into it.
			z.Multistream(false)
			first, e := io.ReadAll(io.LimitReader(z, 65537))
			z.Close()
			blockErr = e
			if len(first) > 65536 {
				blockErr = bgzf.ErrTruncated
			}
			rest, e := bgzf.NewReader(raw)
			if e != nil {
				res.fail(o, qcOpen, "could not be opened for reading.")
				return
			}
			defer rest.Close()
			src = bufio.NewReader(io.MultiReader(bytes.NewReader(first), countBGZF{Reader: rest}))
			available = len(first)
		default:
			defer z.Close()
			src = bufio.NewReader(z)
		}
	}
	// Match the bounded sniff used by hts_detect_format2.
	sniff := 1024
	if blocked {
		sniff = min(sniff, available)
	}
	prefix, _ := src.Peek(sniff)
	kind := quickcheckTextKind(prefix)
	var major, minor byte
	var targets int
	switch {
	case len(prefix) >= 6 && string(prefix[:4]) == "CRAM" && prefix[4] >= 1 && prefix[4] <= 7 && prefix[5] <= 7:
		major, minor = prefix[4], prefix[5]
		kind = "cram"
		rr, e := cram.NewRecordReader(src)
		if e != nil {
			o.log(4, "[E::hts_hopen] Failed to open file %s", path)
			o.log(4, "[E::hts_open_format] Failed to open file %q : %v", path, e)
			res.fail(o, qcOpen, "could not be opened for reading.")
			return
		}
		targets = len(rr.Header().Refs)
		rr.Close()
	case bytes.HasPrefix(prefix, []byte("BAM\x01")):
		kind = "bam"
	case bytes.HasPrefix(prefix, []byte("BCF\x02")), bytes.HasPrefix(prefix, []byte("BCF\x04")):
		kind = ""
	case kind == "" && bytes.IndexFunc(prefix, func(c rune) bool { return c < ' ' && c != '\t' && c != '\n' && c != '\r' }) >= 0:
		o.log(4, "[E::hts_hopen] Failed to open file %s", path)
		o.log(4, "[E::hts_open_format] Failed to open file %q : Exec format error", path)
		res.fail(o, qcOpen, "could not be opened for reading.")
		return
	}
	res.OK = true
	o.log(3, "opened %s", path)
	eofSupported := blocked || major > 2 || major == 2 && minor >= 1
	var missing bool
	var endErr error
	if eofSupported && seeker != nil {
		if major != 0 {
			var present bool
			present, endErr = cram.CheckEOF(seeker, major, minor)
			missing = !present
		} else {
			missing, endErr = missingBGZFEnd(seeker)
		}
	}
	if kind == "" {
		res.fail(o, qcNotSequence, "was not identified as sequence data.")
		if len(prefix) == 0 {
			res.Reason = "empty file"
		}
	} else {
		o.log(3, "%s is sequence data", path)
		var headerErr error
		if kind == "bam" || kind == "sam" {
			targets, headerErr = o.alignmentTargets(src, kind, blockErr, got, expected, seeker != nil && (!blocked || missing))
		}
		switch {
		case headerErr != nil:
			res.fail(o, qcHeader, "caused an error whilst reading its header.")
		case targets == 0 && !o.UnmappedExpected:
			res.fail(o, qcHeader, "had no targets in header.")
		default:
			o.log(3, "%s has %d targets in header.", path, targets)
		}
	}
	switch {
	case !eofSupported:
		o.log(3, "%s cannot be checked for EOF block because its filetype does not contain one.", path)
	case seeker == nil:
		o.log(3, "%s cannot be checked for EOF block as it is not seekable.", path)
	case endErr != nil:
		res.fail(o, qcEOF, "caused an error whilst checking for EOF block.")
	case missing:
		res.fail(o, qcEOF, "was missing EOF block when one should be present.")
	default:
		o.log(3, "%s has good EOF block.", path)
	}
	if blockErr != nil && kind != "" {
		res.fail(o, qcClose, "did not close cleanly.")
	}
	return
}

// alignmentTargets reads the SAM or BAM header without consuming records.
func (o QuickcheckOptions) alignmentTargets(src *bufio.Reader, kind string, blockErr error, got, expected int, warnBAM bool) (targets int, headerErr error) {

	if blockErr != nil && got < expected {
		if kind == "bam" && warnBAM {
			o.log(4, "[W::bam_hdr_read] EOF marker is absent. The input is probably truncated")
		}
		o.log(4, "[E::bgzf_read_block] Failed to read BGZF block data at offset 0 expected %d bytes; hread returned %d", expected-18, got-18)
		if kind == "bam" {
			o.log(4, "[E::bgzf_read] Read block operation failed with error 4 after 0 of 4 bytes")
			o.log(4, "[E::bam_hdr_read] Invalid BAM binary header")
		}
		return 0, blockErr
	}
	switch kind {
	case "bam":
		if warnBAM {
			o.log(4, "[W::bam_hdr_read] EOF marker is absent. The input is probably truncated")
		}
		var rd sam.Reader
		rd, headerErr = sam.NewReader(src)
		if headerErr == nil {
			targets = len(rd.Header().Refs)
		} else {
			o.log(4, "[E::bam_hdr_read] Truncated BAM header")
		}
	case "sam":
		var h *sam.Header
		h, _, headerErr = sam.ParseHeader(src)
		if headerErr == nil {
			_, _, headerErr = samIndexReferences(h)
			if headerErr != nil {
				o.log(4, "[E::sam_hrecs_update_hashes] %v", headerErr)
			}
			targets = len(h.Refs)
		}
	}
	if blockErr != nil {
		headerErr = blockErr
	}
	return targets, headerErr
}

func missingBGZFEnd(r io.ReadSeeker) (bool, error) {
	pos, err := r.Seek(0, io.SeekCurrent)
	if err != nil {
		return false, err
	}
	if _, err := r.Seek(-int64(len(bgzf.EOFBlock)), io.SeekEnd); err != nil {
		if errors.Is(err, syscall.EINVAL) {
			return true, nil
		}
		return false, err
	}
	tail := make([]byte, len(bgzf.EOFBlock))
	_, err = io.ReadFull(r, tail)
	if _, e := r.Seek(pos, io.SeekStart); err == nil {
		err = e
	}
	return !bytes.Equal(tail, bgzf.EOFBlock), err
}

// ErrQuickcheck is returned when one or more files fail the sanity check.
var ErrQuickcheck = errors.New("samtools quickcheck: one or more files failed")

// Quickcheck checks all paths and, when verbose, lists failed paths on w.
func Quickcheck(paths []string, o QuickcheckOptions, w io.Writer) ([]QuickcheckResult, error) {
	o.log(2, "verbosity set to %d", o.level())
	results := make([]QuickcheckResult, len(paths))
	var err error
	for i, path := range paths {
		results[i] = QuickcheckOne(path, o)
		if !results[i].OK {
			if err == nil {
				err = ErrQuickcheck
			}
			if o.level() > 0 && w != nil {
				if _, e := fmt.Fprintln(w, path); e != nil {
					err = e
				}
			}
		}
	}
	return results, err
}
