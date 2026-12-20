package samtools

import (
	"bufio"
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/tabix"
)

var (
	// ErrReferenceRegion indicates that a query did not resolve against the header.
	ErrReferenceRegion = errors.New("failed to parse region")
	// ErrReferenceIndex indicates a missing or unreadable alignment index.
	ErrReferenceIndex = errors.New("Failed to load the index")
	// ErrReferenceNoEmbedded indicates a CRAM slice without reference bases.
	ErrReferenceNoEmbedded = errors.New("CRAM file has slice without embedded reference")
	// ErrReferenceFormat indicates an unrecognized alignment stream.
	ErrReferenceFormat = errors.New("unrecognized alignment input")
	// ErrReferenceAlignment indicates an alignment that cannot be reconstructed.
	ErrReferenceAlignment = errors.New("invalid alignment")
)

// ReferenceOptions selects the reconstruction source and optional interval.
type ReferenceOptions struct {
	Region            string
	RegionSet         bool // Distinguishes an explicitly empty query from no query.
	SuppressHTSErrors bool
	Embedded, Quiet   bool
	Threads           int
}

// reconstructMD walks the alignment and MD string together. Insertions and
// clips consume query only. Reference skips leave uncovered positions intact.
func reconstructMD(rec *sam.Record, bases []byte, offset int) error {
	md := fastaTag(rec, "MD")
	if md == "" || len(rec.Seq) == 0 {
		return nil
	}
	q, pos := 0, int(rec.Pos)-1-offset
	matches := 0
	deleting := false
	invalid := func() error { return fmt.Errorf("%s: MD and CIGAR are incompatible", rec.QName) }
	for _, op := range rec.Cigar {
		n := int(op.Length())
		switch op.Op() {
		case sam.CigarInsertion, sam.CigarSoftClip:
			q += n
			continue
		case sam.CigarSkipped:
			pos += n
			continue
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch, sam.CigarDeletion:
		default:
			continue
		}
		for j := 0; j < n; j++ {
			if matches == 0 {
				if len(md) == 0 {
					return nil
				}
				if md[0] >= '0' && md[0] <= '9' {
					i := 0
					for i < len(md) && md[i] >= '0' && md[i] <= '9' {
						i++
					}
					var err error
					matches, err = strconv.Atoi(md[:i])
					if err != nil {
						return invalid()
					}
					md = md[i:]
					deleting = false
				}
				if matches == 0 && strings.HasPrefix(md, "^") {
					md = md[1:]
					deleting = true
				}
			}
			var b byte
			if matches > 0 {
				if q >= len(rec.Seq) || op.Op() != sam.CigarMatch && op.Op() != sam.CigarEqual {
					return invalid()
				}
				b = rec.Seq[q]
				q++
				matches--
			} else {
				if len(md) == 0 || deleting != (op.Op() == sam.CigarDeletion) || op.Op() == sam.CigarEqual {
					return invalid()
				}
				b = md[0]
				md = md[1:]
				if !deleting {
					q++
				}
			}
			if pos >= 0 && pos < len(bases) {
				bases[pos] = b
			}
			pos++
		}
	}
	if matches != 0 {
		return invalid()
	}
	return nil
}

// Reference writes FASTA reconstructed from MD tags or embedded CRAM slices.
func Reference(path string, out, diag io.Writer, o ReferenceOptions) error {
	w := bufio.NewWriter(out)
	emit := func(tid int, name string, bases []byte) error {
		if _, err := fmt.Fprintln(w, ">"+name); err != nil {
			return err
		}
		for i := 0; i < len(bases); i += 60 {
			if _, err := w.Write(bases[i:min(i+60, len(bases))]); err != nil {
				return err
			}
			if err := w.WriteByte('\n'); err != nil {
				return err
			}
		}
		if !o.Quiet && len(bases) == 0 {
			fmt.Fprintf(diag, "Dump ref %d len 0, coverage nan%%\n", tid)
		} else if !o.Quiet {
			coverage := 100 - 100*float64(bytes.Count(bases, []byte{'N'}))/float64(len(bases))
			fmt.Fprintf(diag, "Dump ref %d len %d, coverage %.2f%%\n", tid, len(bases), coverage)
		}

		return w.Flush()
	}
	htsDiag := diag
	if o.SuppressHTSErrors {
		htsDiag = io.Discard
	}
	if o.Embedded {
		return embeddedReference(path, o, htsDiag, emit)
	}
	input, _, _ := strings.Cut(path, "##idx##")
	query := o.Region != "" || o.RegionSet
	var r sam.Reader
	var err error
	if query {
		// Read only the header here. The regional reader owns the seeks
		// and must not compete with speculative threaded BGZF reads.
		src, err := iohelper.OpenReaderAuto(input)
		if err != nil {
			return err
		}
		defer src.Close()
		r, err = alnio.NewReaderWithReference(src, "")
		if err != nil {
			return referenceInputError(err)
		}
	} else {
		r, err = alnio.OpenReaderThreaded(input, "", o.Threads)
		if err != nil {
			return referenceInputError(err)
		}
	}
	if rc, ok := r.(alnio.Reader); ok {
		defer rc.Close()
		if !query {
			if err := attachLocalReference(rc); err != nil {
				return err
			}
		}
	}
	h := r.Header()
	reconstruct := func(rec *sam.Record, bases []byte, start int) error {
		if err := reconstructMD(rec, bases, start); err != nil {
			fmt.Fprintln(diag, "samtools MD2ref: MD:Z and CIGAR are incompatible")
			return fmt.Errorf("%w: %w", ErrReferenceAlignment, err)
		}
		return nil
	}
	if query {
		_, isCRAM := r.(*cram.RecordReader)
		index, err := loadReferenceIndex(path, isCRAM, htsDiag)
		if err != nil {
			return err
		}
		if o.Region == "." || o.Region == "*" {
			return index.emitSpecial(h, o, emit)
		}
		reg, err := referenceRegion(h, o.Region, htsDiag)
		if err != nil {
			return err
		}
		bases := bytes.Repeat([]byte{'N'}, reg.End0-reg.Beg0)
		found := false
		err = index.scan(input, r, reg, func(rec *sam.Record) error {
			found = true
			return reconstruct(rec, bases, reg.Beg0)
		})
		if err != nil {
			return err
		}
		return emit(reg.RefID, referenceName(h, reg, found), bases)
	}

	current := -1
	var bases []byte
	flush := func() error {
		if current < 0 {
			return nil
		}
		return emit(current, h.Refs[current].Name, bases)
	}
	for {
		rec, err := r.Read()
		if err == io.EOF {
			return flush()
		}
		if err != nil {
			return err
		}
		id := h.RefIndex(rec.RName)
		if len(h.Refs) == 0 && rec.RName != "*" && rec.RName != "" {
			fmt.Fprintln(htsDiag, "[E::sam_parse1] no SQ lines present in the header")
			return ErrReferenceAlignment
		}
		if id != current {
			if err := flush(); err != nil {
				return err
			}
			current = id
			if id >= 0 {
				bases = bytes.Repeat([]byte{'N'}, int(h.Refs[id].Length))
			}
		}
		if id >= 0 {
			if err := reconstruct(rec, bases, 0); err != nil {
				return err
			}
		}
	}
}

func referenceInputError(err error) error {
	if errors.Is(err, sam.ErrNoSAMHeader) || errors.Is(err, sam.ErrInvalidHeader) {
		return fmt.Errorf("%w: %w", ErrReferenceFormat, err)
	}
	return err
}

// Preserve requested bounds for FASTA headers, but clip both ends of the
// buffer to LN. In particular, a query past LN must never underflow its size.
func referenceRegion(h *sam.Header, spec string, diag io.Writer) (region.ResolvedRegion, error) {
	invalid := func() (region.ResolvedRegion, error) {
		return region.ResolvedRegion{}, fmt.Errorf("%w '%s'", ErrReferenceRegion, spec)
	}
	lookup := func(name string) int {
		if id := h.RefIndex(name); id >= 0 {
			return id
		}
		for i, ref := range h.Refs {
			for _, field := range ref.Extra {
				if field.Tag == "AN" {
					for alias := range strings.SplitSeq(field.Value, ",") {
						if alias == name {
							return i
						}
					}
				}
			}
		}
		return -1
	}

	name, coords := spec, ""
	if strings.HasPrefix(spec, "{") {
		quoted, rest, closed := strings.Cut(spec[1:], "}")
		if !closed {
			fmt.Fprintf(diag, "[E::hts_parse_region] Mismatching braces in \"%s\"\n", spec)
			return invalid()
		}
		if rest != "" && !strings.HasPrefix(rest, ":") {
			return invalid()
		}
		name, coords = quoted, strings.TrimPrefix(rest, ":")
	} else if i := strings.LastIndexByte(spec, ':'); i >= 0 {
		if lookup(spec) < 0 {
			name, coords = spec[:i], spec[i+1:]
		} else if lookup(spec[:i]) >= 0 {
			fmt.Fprintf(diag, "[E::hts_parse_region] Range is ambiguous. Use {%s} or {%s}%s instead\n", spec, spec[:i], spec[i:])
			return invalid()
		}
	}
	id := lookup(name)
	if id < 0 || name == "" {
		return invalid()
	}
	beg, end, bad := parseCoords(coords)
	if bad {
		start, tail, _ := parseDecimal(coords)
		if start < 0 && strings.HasPrefix(tail, "-") {
			fmt.Fprintln(diag, "[E::hts_parse_region] Coordinates must be > 0")
		} else {
			if strings.HasPrefix(tail, "-") {
				_, tail, _ = parseDecimal(tail[1:])
			}
			if tail != "" {
				fmt.Fprintf(diag, "[E::hts_parse_region] Unexpected string \"%s\" after region\n", tail)
			}
		}
		return invalid()
	}
	ref := h.Refs[id]
	length := int(ref.Length)
	if length < 0 {
		return region.ResolvedRegion{}, fmt.Errorf("invalid length %d for reference %q", length, ref.Name)
	}
	if end == htsPosMax {
		end = int64(length)
	}
	start := max(0, int(beg))
	return region.ResolvedRegion{
		RefID: id, Beg0: min(length, start), End0: min(length, int(end)),
		Region: region.Region{Chrom: ref.Name, Beg: start + 1, End: int(end)},
	}, nil
}

// When no record overlaps a prefix, upstream constructs only that prefix
// and therefore labels it like a complete reference.
func referenceName(h *sam.Header, reg region.ResolvedRegion, found bool) string {
	r := reg.Region
	if r.Beg > 1 || found && r.End < int(h.Refs[reg.RefID].Length) {
		return fmt.Sprintf("%s:%d-%d", r.Chrom, r.Beg, r.End)
	}
	return r.Chrom
}

type referenceIndex struct {
	bam interface {
		RegionChunks(refID, beg, end int) []bam.BAIChunk
		MetaCounts(refID int) (mapped, unmapped uint64, ok bool)
	}
	unplaced bool
	crai     *cram.CRAIIndex
}

// The htslib iterators for "." (all records) and "*" (unplaced records)
// have an end coordinate of zero. No bases are emitted, so the index alone
// determines which references to report, including a trailing unplaced group.
func (idx referenceIndex) emitSpecial(h *sam.Header, o ReferenceOptions, emit func(int, string, []byte) error) error {
	present := make([]bool, len(h.Refs))
	fallbackID, fallbackName := 0, "(null)"
	if idx.crai != nil {
		// CRAM preserves HTS_IDX_START and HTS_IDX_NOCOOR as iterator IDs.
		fallbackID = -3
		if o.Region == "*" {
			fallbackID = -2
		}
		for _, e := range idx.crai.Entries {
			if e.RefID == -1 {
				idx.unplaced = true
			} else if e.RefID >= 0 && int(e.RefID) < len(present) {
				present[e.RefID] = true
			}
		}
	} else {
		// BAM leaves the iterator ID at zero. An empty index cannot seek
		// to either the first record or the start of the unmapped tail.
		if len(h.Refs) > 0 {
			fallbackName = h.Refs[0].Name
		}
		any := idx.unplaced
		for id := range present {
			mapped, unmapped, _ := idx.bam.MetaCounts(id)
			present[id] = mapped != 0 || unmapped != 0
			any = any || present[id]
		}
		if !any {
			return fmt.Errorf("%w '%s'", ErrReferenceRegion, o.Region)
		}
	}
	if o.Region == "." && !o.Embedded {
		for id, ok := range present {
			if ok {
				if err := emit(id, h.Refs[id].Name+":1-0", nil); err != nil {
					return err
				}
			}
		}
		if !idx.unplaced {
			return nil
		}
	}
	return emit(fallbackID, fallbackName, nil)
}

func loadReferenceIndex(path string, isCRAM bool, diag io.Writer) (referenceIndex, error) {
	input, filename, explicit := strings.Cut(path, "##idx##")
	candidates := []string{filename}
	if !explicit {
		suffixes := []string{".csi", ".bai"}
		if isCRAM {
			suffixes = []string{".crai"}
		}
		base := strings.TrimSuffix(input, filepath.Ext(input))
		candidates = nil
		for _, ext := range suffixes {
			candidates = append(candidates, input+ext)
			if base != input {
				candidates = append(candidates, base+ext)
			}
		}
	}
	var f io.ReadCloser
	var err error
	for _, filename = range candidates {
		if filename == "" {
			err = os.ErrNotExist
			break
		}
		f, err = iohelper.OpenReader(filename)
		if !errors.Is(err, os.ErrNotExist) {
			break
		}
	}
	if err == nil {
		defer f.Close()
		if isCRAM {
			idx, err := cram.ReadCRAIText(f)
			if err != nil {
				return referenceIndex{}, fmt.Errorf("%w: Result too large", ErrReferenceIndex)
			}
			if len(idx.Entries) == 0 {
				return referenceIndex{}, fmt.Errorf("%w: No such file or directory", ErrReferenceIndex)
			}
			return referenceIndex{crai: idx}, nil
		}
		reader := bufio.NewReader(f)
		var magic []byte
		magic, err = reader.Peek(4)
		switch string(magic) {
		case "BAI\x01":
			var idx *bam.BAIIndex
			idx, err = bam.ReadBAI(reader)
			if err == nil {
				return referenceIndex{bam: idx, unplaced: idx.NoCoor != 0}, nil
			}
		case "CSI\x01":
			var idx *tabix.CSI
			idx, err = tabix.ReadCSI(reader)
			if err == nil {
				return referenceIndex{bam: &bam.CSIIndex{CSI: idx}, unplaced: idx.NoCoor != 0}, nil
			}
		}
	}
	msg := "Invalid argument"
	if errors.Is(err, os.ErrNotExist) || errors.Is(err, io.EOF) {
		msg = "No such file or directory"
	} else if errors.Is(err, os.ErrPermission) {
		msg = "Permission denied"
	}
	switch {
	case !explicit && errors.Is(err, os.ErrNotExist):
		source := "idx_find_and_load"
		if isCRAM {
			source = "cram_index_load"
		}
		fmt.Fprintf(diag, "[E::%s] Could not retrieve index file for '%s'\n", source, input)
	case isCRAM:
		fmt.Fprintf(diag, "[E::cram_index_load] Could not open index file '%s'\n", filename)
	default:
		fmt.Fprintf(diag, "[E::hts_idx_load3] Could not load local index file '%s' : %s\n", filename, msg)
	}
	return referenceIndex{}, fmt.Errorf("%w: %s", ErrReferenceIndex, msg)
}

func (idx referenceIndex) scan(path string, r sam.Reader, reg region.ResolvedRegion, visit func(*sam.Record) error) error {
	if reg.Beg0 >= reg.End0 {
		return nil
	}
	h := r.Header()
	keep := buildRegionFilter([]region.ResolvedRegion{reg}, h)
	if _, ok := r.(*sam.SAMReader); !ok {
		f, err := openSeekable(path)
		if err != nil {
			return err
		}
		if idx.crai != nil {
			defer f.Close()
			rr, err := cram.NewRegionReader(f, idx.crai)
			if err != nil {
				return err
			}
			defer rr.Close()
			rr.UseRefCacheFromEnv()
			rr.UseRefPathFromEnv()
			if ref := localHeaderReference(h); ref != "" {
				if err := rr.SetReferenceFASTA(ref); err != nil {
					return err
				}
			}
			return rr.ForEach(reg, visit)
		}
		br := &bamRegionReader{f: f, hdr: h, chunks: idx.bam.RegionChunks(reg.RefID, reg.Beg0, reg.End0)}
		defer br.Close()
		r = br
	}
	for {
		rec, err := r.Read()
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		if keep(rec) {
			if err := visit(rec); err != nil {
				return err
			}
		}
	}
}
