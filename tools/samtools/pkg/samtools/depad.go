package samtools

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"sort"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// ErrDepadIndexStdout indicates that --write-index has no named destination.
var ErrDepadIndexStdout = errors.New("depad: cannot index standard output")

// DepadOptions selects the padded reference and unpadded output.
type DepadOptions struct {
	AlignmentOutput
	AlignmentInput
	InputReference  string
	CRAMVersion     string
	RecordsPerSlice int
	Verbosity       int
	WriteIndex      bool
}

// Keep gap positions rather than an integer map for every reference base.
type paddedContig struct {
	name  string
	bases []byte
	gaps  []int
}

func (c *paddedContig) set(name string, b []byte) {
	c.name = name
	c.bases = b
	c.gaps = nil
	for i, v := range b {
		if v == '-' || v == '*' {
			b[i] = '-'
			c.gaps = append(c.gaps, i)
		}
	}
}
func (c *paddedContig) position(pos int64) (int64, error) {
	if pos < 1 || pos > int64(len(c.bases)) {
		return 0, fmt.Errorf("%s:%d outside reference", c.name, pos)
	}
	return pos - int64(sort.SearchInts(c.gaps, int(pos)-1)), nil
}

// loadPadded normalizes FASTA bases to the same alphabet as SAM SEQ.
// A missing unused contig leaves its original header length in place.
// A record that needs that contig must fail rather than use stale coordinates.
func (o DepadOptions) loadPadded(ra *fasta.RandomAccess, ref sam.Reference, header bool, diag io.Writer) ([]byte, error) {
	name := ref.Name
	if ra == nil {
		return nil, fmt.Errorf("[depad] ERROR: Missing %s embedded reference sequence (and no FASTA file)", name)
	}
	length := ra.Length(name)
	if length < 0 {
		if o.Verbosity >= 3 {
			fmt.Fprintf(diag, "[W::fai_get_val] Reference %s not found in FASTA file, returning empty sequence\n", name)
		}
		length = -2
	}
	label := name
	if header {
		label = "'" + name + "'"
	}
	if length != int64(ref.Length) {
		return nil, fmt.Errorf("[depad] ERROR: FASTA sequence %s length %d, expected %d", label, length, ref.Length)
	}
	b, err := ra.Fetch(name, 0, length)
	if err != nil {
		return nil, err
	}
	for i, x := range b {
		switch x {
		case '*', '-':
			b[i] = '-'
		case '=':
			return nil, fmt.Errorf("[depad] ERROR: Invalid character %c (ASCII %d) in FASTA sequence %s", x, x, label)
		default:
			b[i] = samSequenceBase(x)
		}
	}
	return b, nil
}

// depadState owns the original padded dictionary and the coordinate maps.
// current and mate can refer to any contig, including uncached large ones.
type depadState struct {
	DepadOptions
	h             *sam.Header
	ra            *fasta.RandomAccess
	diag          io.Writer
	small         map[string]paddedContig
	current, mate paddedContig
}

func (o *depadState) header() (*sam.Header, error) {
	h, ra, diag := o.h, o.ra, o.diag
	// htslib uses the FASTA index as the dictionary for headerless SAM.
	if ra != nil && len(h.Refs) == 0 {
		for _, entry := range ra.Index().Entries() {
			if entry.Length > 1<<31-1 {
				return nil, fmt.Errorf("reference %s exceeds supported length", entry.Name)
			}
			h.Refs = append(h.Refs, sam.Reference{Name: entry.Name, Length: int32(entry.Length)})
			h.Lines = append(h.Lines, sam.HeaderLine{Tag: "SQ", Fields: []sam.HeaderField{{Tag: "SN", Value: entry.Name}, {Tag: "LN", Value: strconv.FormatInt(entry.Length, 10)}}})
		}
	}
	out, err := sam.ParseHeaderText(h.TextCanonical())
	if err != nil || ra == nil {
		return out, err
	}
	// The header scan already visits every FASTA entry. Retain small
	// reference maps for unsorted or cross-contig reads. Always reuse the
	// sole contig, which is also the active map for a single-contig input.
	budget := 16 << 20
	o.small = make(map[string]paddedContig)
	id := 0
	for _, line := range out.Lines {
		if line.Tag != "SQ" {
			continue
		}
		ref := &out.Refs[id]
		id++
		seq, e := o.loadPadded(ra, *ref, true, diag)
		if e != nil {
			fmt.Fprintln(diag, e)
			fmt.Fprintf(diag, "[depad] ERROR getting unpadded length of '%s', padded length %d\n", ref.Name, ref.Length)
			continue
		}
		gaps := bytes.Count(seq, []byte{'-'})
		n := len(seq) - gaps
		if len(out.Refs) == 1 {
			o.current.set(ref.Name, seq)
		} else if len(seq)+8*gaps <= budget {
			var c paddedContig
			c.set(ref.Name, seq)
			if size := cap(c.bases) + 8*cap(c.gaps); size <= budget {
				budget -= size
				o.small[ref.Name] = c
			}
		}
		if o.Format == "cram" && o.Verbosity >= 3 && ref.Length != int32(n) {
			fmt.Fprintf(diag, "[W::sanitise_SQ_lines] Header @SQ length mismatch for ref %s, %d vs %d\n", ref.Name, n, ref.Length)
		}
		ref.Length = int32(n)
		for i, f := range line.Fields {
			if f.Tag == "LN" {
				line.Fields[i].Value = strconv.Itoa(n)
			}
		}
	}
	return out, nil
}

func (o DepadOptions) openError(err error, action string, diag io.Writer) error {
	var pe *os.PathError
	if !errors.As(err, &pe) || pe.Op != "open" {
		return err
	}
	msg := pe.Err.Error()
	if len(msg) > 0 {
		msg = strings.ToUpper(msg[:1]) + msg[1:]
	}
	if o.Verbosity > 0 {
		fmt.Fprintf(diag, "[E::hts_open_format] Failed to open file %q : %s\n", pe.Path, msg)
	}
	return fmt.Errorf("samtools depad: failed to open %q for %s: %s", pe.Path, action, msg)
}

// Depad translates padded CIGARs and coordinates to the ungapped reference.
func Depad(path string, o DepadOptions, diag io.Writer) error {
	var version cram.Version
	if o.Format == "cram" {
		switch o.CRAMVersion {
		case "", "3.1":
			version = cram.VersionV31
		case "3.0":
			version = cram.VersionV30
		default:
			return fmt.Errorf("samtools depad: unsupported CRAM version %q", o.CRAMVersion)
		}
	}
	reference := o.InputReference
	if reference == "" {
		reference = o.Reference
	}
	r, err := o.AlignmentInput.open(path, reference, o.Threads)
	if err != nil {
		return o.openError(err, "reading", diag)
	}
	defer r.Close()
	var ra *fasta.RandomAccess
	if o.Reference != "" {
		if _, e := os.Stat(o.Reference + ".fai"); os.IsNotExist(e) {
			if e = FaidxBuild(o.Reference, FaidxOptions{}); e != nil {
				return e
			}
		}
		ra, err = fasta.OpenRandomAccess(o.Reference)
		if err != nil {
			return err
		}
		defer ra.Close()
	} else {
		fmt.Fprintln(diag, "[depad] Warning - reference lengths will not be corrected without FASTA reference")
	}
	h := r.Header()
	state := depadState{DepadOptions: o, h: h, ra: ra, diag: diag}
	dst, err := state.header()
	if err != nil {
		return err
	}
	o.addProgram(dst)
	// CRAM output cannot use the original padded reference.
	o.Reference = ""
	outPath, indexPath, explicit := strings.Cut(o.Path, "##idx##")
	o.Path = outPath
	if o.WriteIndex && explicit && (indexPath == "" || indexPath == outPath) {
		return fmt.Errorf("invalid index destination %q", indexPath)
	}
	var compressedSAM bool
	emit := func(w sam.Writer) error {
		if o.WriteIndex {
			if o.Path == "" || o.Path == "-" {
				return ErrDepadIndexStdout
			}
			if o.Format == "fastq" || o.Format == "fasta" {
				return fmt.Errorf("samtools depad: cannot index %s output", o.Format)
			}
			if _, text := w.(*sam.SAMWriter); text && !compressedSAM {
				if indexPath == "" {
					indexPath = outPath + ".csi"
				}
				return fmt.Errorf("samtools auto_index: failed to open index %q for writing: No such file or directory", indexPath)
			}
		}
		for {
			rec, e := r.Read()
			if e == io.EOF {
				return nil
			}
			if e != nil {
				if errors.Is(e, ErrAlignmentFilter) {
					if o.Verbosity > 0 {
						fmt.Fprintln(diag, "[E::sam_passes_filter] Couldn't process filter expression")
					}
					return errors.New("[depad] truncated file.")
				}
				return e
			}
			if e = state.convert(rec); e != nil {
				return e
			}
			if e = w.Write(rec); e != nil {
				return e
			}
		}
	}
	if o.Format == "fastq" || o.Format == "fasta" {
		err = o.writeFastx(emit)
	} else {
		err = o.withDestination(func(d alignmentDestination) error {
			if d.format == "cram" {
				// The padded reference cannot reconstruct unpadded alignments.
				w := alnio.NewCRAMWriterOpts(d.dst, alnio.CRAMWriteOptions{Version: version, RecordsPerSlice: o.RecordsPerSlice, EncodeThreads: d.threads})
				if err := w.WriteHeader(dst); err != nil {
					return errors.Join(err, w.Close())
				}
				return errors.Join(emit(w), w.Close())
			}
			compressedSAM = d.compressedSAM
			return d.write(dst, emit)
		})
	}
	if err != nil {
		return o.openError(err, "writing", diag)
	}
	if o.WriteIndex {
		return IndexFile(o.Path, indexPath, IndexOptions{SelectCSI: !strings.HasSuffix(indexPath, ".bai")})
	}
	return nil
}

func (o *depadState) load(c *paddedContig, name string) error {
	if c.name == name {
		return nil
	}
	if cached, ok := o.small[name]; ok {
		*c = cached
		return nil
	}
	id := o.h.RefIndex(name)
	if id < 0 {
		return fmt.Errorf("unknown reference %q", name)
	}
	bases, e := o.loadPadded(o.ra, o.h.Refs[id], false, o.diag)
	if e != nil {
		if o.ra == nil {
			return e
		}
		fmt.Fprintln(o.diag, e)
		return fmt.Errorf("[depad] ERROR: Failed to load '%s' from reference FASTA", name)
	}
	c.set(name, bases)
	return nil
}

func (o *depadState) convert(rec *sam.Record) error {
	current, mate := &o.current, &o.mate
	h, diag := o.h, o.diag
	rec.MaterialiseSeq()
	rec.Seq = orientedSAMSequence(rec.Seq, false)
	if rec.Flag&sam.FlagUnmapped != 0 {
		return nil
	}
	for _, op := range rec.Cigar {
		if op.Op() == sam.CigarSkipped {
			fmt.Fprintf(diag, "[depad] WARNING: CIGAR op N treated as op D in read %s\n", rec.QName)
		}
		if op.Op() == sam.CigarInsertion || op.Op() == sam.CigarPadding {
			fmt.Fprintf(diag, "[depad] ERROR: Didn't expect CIGAR op %c in read %s\n", op.Char(), rec.QName)
			kind := "read"
			if rec.Pos == 1 && rec.QName == rec.RName {
				kind = "reference"
			}
			return fmt.Errorf("[depad] ERROR: Problem parsing SEQ and/or CIGAR in %s %s", kind, rec.QName)
		}
	}
	if rec.Pos == 1 && rec.QName == rec.RName {
		b, e := paddedSequence(rec)
		if e != nil {
			return e
		}
		id := h.RefIndex(rec.RName)
		if id < 0 {
			return fmt.Errorf("unknown reference %q", rec.RName)
		}
		if len(b) != int(h.Refs[id].Length) {
			return fmt.Errorf("[depad] ERROR: (Padded) length of '%s' is %d in BAM header, but %d in embedded reference", rec.RName, h.Refs[id].Length, len(b))
		}
		if o.ra != nil {
			if e = o.load(current, rec.RName); e != nil {
				return e
			}
			for i, x := range b {
				if x != current.bases[i] {
					return fmt.Errorf("[depad] ERROR: Embedded sequence and reference FASTA don't match for %s base %d, '%c' vs '%c'", rec.RName, i+1, x, current.bases[i])
				}
			}
		} else {
			current.set(rec.RName, b)
		}
		rec.Cigar = sam.Cigar{sam.CigarOp(len(rec.Seq) << 4)}
	} else {
		if e := o.load(current, rec.RName); e != nil {
			return e
		}
		var e error
		rec.Cigar, e = depadCigar(rec, current.bases)
		if e != nil {
			return e
		}
	}
	pos, e := current.position(rec.Pos)
	if e != nil {
		return e
	}
	rec.Pos = pos
	if rec.PNext <= 0 || rec.RNext == "" || rec.RNext == "*" {
		rec.PNext = 0
		rec.RNext = "*"
		return nil
	}
	target := current
	if rec.RNext != "=" && rec.RNext != rec.RName {
		if e = o.load(mate, rec.RNext); e != nil {
			return e
		}
		target = mate
	}
	rec.PNext, e = target.position(rec.PNext)
	return e
}
