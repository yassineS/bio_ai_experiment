package realbench

import (
	"bytes"
	"fmt"
	"io"
	"os"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// derivePadded projects one coordinate-sorted window onto a shared set of
// insertion columns. The BAM uses an external FASTA. The SAM carries the same
// reference as its first alignment, with deletions at the insertion columns.
func derivePadded(in Inputs) error {
	f, err := os.Open(in.BAM)
	if err != nil {
		return err
	}
	defer f.Close()
	bam, err := sam.NewBAMReader(f)
	if err != nil {
		return err
	}
	defer bam.Close()
	ref, err := fasta.OpenRandomAccess(in.Ref)
	if err != nil {
		return err
	}
	defer ref.Close()

	// Only the contig actually sampled must be present in the tier FASTA.
	// The chr20 slice retains the whole-genome BAM dictionary.
	const window = 100_000
	var chrom string
	var start, end, prev int64
	var reads []*sam.Record
	var bases int
	for range 100_000 { // Bound work even at extreme coverage.
		r, err := bam.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return err
		}
		if r.Flag&sam.FlagUnmapped != 0 {
			continue
		}
		if chrom == "" {
			chrom, start = r.RName, r.Pos
			id := bam.Header().RefIndex(chrom)
			if id < 0 || ref.Length(chrom) != int64(bam.Header().Refs[id].Length) {
				return fmt.Errorf("BAM and FASTA dictionaries disagree on %q", chrom)
			}
			end = min(start+window-1, ref.Length(chrom))
		}
		if r.RName != chrom || r.Pos > end {
			break
		}
		if r.Pos < 1 || r.Pos < prev {
			return fmt.Errorf("expected coordinate-sorted BAM at %s:%d", chrom, r.Pos)
		}
		prev = r.Pos
		// Sample one primary segment per template as a single-end alignment.
		// Mates can lie outside the slice and tags like MD and MC would be stale.
		span := r.Cigar.ReferenceLength()
		if r.Flag&(sam.FlagSecondary|sam.FlagSupplementary|sam.FlagRead2) != 0 ||
			r.Pos+int64(span)-1 > end {
			continue
		}
		if span == 0 || r.Cigar.QueryLength() != len(r.Seq) || len(r.Seq) == 0 {
			return fmt.Errorf("inconsistent CIGAR or sequence for %q", r.QName)
		}
		r.Flag &= sam.FlagReverse | sam.FlagDuplicate | sam.FlagQCFail
		r.RNext, r.PNext, r.TLen = "*", 0, 0
		r.Aux, r.RawAux = nil, nil
		r.Pos -= start - 1
		// Bound the buffered sequences and derived outputs on long-read data.
		bases += len(r.Seq)
		if bases > 10_000_000 {
			break
		}
		reads = append(reads, r)
	}
	if len(reads) == 0 {
		return fmt.Errorf("no eligible reads in first mapped window")
	}
	seq, err := ref.Fetch(chrom, start-1, end)
	if err != nil {
		return err
	}
	name := fmt.Sprintf("%s_%d_%d", chrom, start, end)
	return writePadded(in, name, seq, reads)
}

func writePadded(in Inputs, name string, seq []byte, reads []*sam.Record) error {
	// gaps[i] is the longest insertion immediately before reference base i.
	gaps := make([]int, len(seq))
	for _, r := range reads {
		pos := int(r.Pos - 1)
		stop := pos + r.Cigar.ReferenceLength()
		for i, op := range r.Cigar {
			n := int(op.Length())
			if n == 0 || i > 0 && r.Cigar[i-1].Op() == op.Op() {
				return fmt.Errorf("invalid CIGAR %s in %q", r.Cigar, r.QName)
			}
			switch op.Op() {
			case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch, sam.CigarDeletion:
				pos += n
			case sam.CigarInsertion:
				if pos == int(r.Pos-1) || pos == stop {
					return fmt.Errorf("unanchored insertion in %q", r.QName)
				}
				gaps[pos] = max(gaps[pos], n)
			case sam.CigarHardClip, sam.CigarSoftClip:
			default:
				return fmt.Errorf("unsupported CIGAR %s in %q", r.Cigar, r.QName)
			}
		}
	}
	cols := make([]int, len(seq))
	var padded bytes.Buffer
	for i, base := range seq {
		if base == '-' || base == '*' || base == '=' {
			return fmt.Errorf("expected an unpadded reference for %s", name)
		}
		for range gaps[i] {
			padded.WriteByte('-')
		}
		cols[i] = padded.Len()
		padded.WriteByte(base)
	}
	if padded.Len() == len(seq) {
		return fmt.Errorf("no insertions in sampled window %s", name)
	}
	data := fmt.Appendf(nil, ">%s\n%s\n", name, padded.Bytes())
	if err := os.WriteFile(in.PaddedRef, data, 0600); err != nil {
		return err
	}
	idx, err := fasta.BuildIndexBytes(data)
	if err != nil {
		return err
	}
	if err := idx.Save(in.PaddedRef + ".fai"); err != nil {
		return err
	}

	h, err := sam.ParseHeaderText(fmt.Sprintf("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:%s\tLN:%d\n", name, padded.Len()))
	if err != nil {
		return err
	}
	var text, binary bytes.Buffer
	sw, bw := sam.NewSAMWriter(&text), sam.NewBAMWriter(&binary)
	for _, w := range []sam.Writer{sw, bw} {
		if err := w.WriteHeader(h); err != nil {
			return err
		}
	}
	ref := &sam.Record{QName: name, RName: name, Pos: 1, Seq: string(seq), Cigar: sam.Cigar{sam.CigarOp(len(seq) << 4)}}
	projectPadded(ref, cols)
	if err := sw.Write(ref); err != nil {
		return err
	}
	for _, r := range reads {
		r.RName = name
		projectPadded(r, cols)
		if err := sw.Write(r); err != nil {
			return err
		}
		if err := bw.Write(r); err != nil {
			return err
		}
	}
	if err := sw.Close(); err != nil {
		return err
	}
	if err := bw.Close(); err != nil {
		return err
	}
	if err := os.WriteFile(in.PaddedSAM, text.Bytes(), 0600); err != nil {
		return err
	}
	return os.WriteFile(in.PaddedBAM, binary.Bytes(), 0600)
}

// projectPadded consumes inserted bases as matches, then fills any unused
// columns with deletions before aligning the next reference base.
func projectPadded(r *sam.Record, cols []int) {
	var cigar sam.Cigar
	emit := func(op uint32, n int) {
		if n == 0 {
			return
		}
		if last := len(cigar) - 1; last >= 0 && cigar[last].Op() == op {
			cigar[last] += sam.CigarOp(n << 4)
		} else {
			cigar = append(cigar, sam.CigarOp(uint32(n)<<4|op))
		}
	}
	pos := int(r.Pos - 1)
	col := cols[pos]
	r.Pos = int64(col + 1)
	for _, op := range r.Cigar {
		n := int(op.Length())
		switch op.Op() {
		case sam.CigarSoftClip, sam.CigarHardClip:
			emit(op.Op(), n)
		case sam.CigarInsertion:
			emit(sam.CigarMatch, n)
			col += n
		default:
			for range n {
				emit(sam.CigarDeletion, cols[pos]-col)
				emit(op.Op(), 1)
				col = cols[pos] + 1
				pos++
			}
		}
	}
	r.Cigar = cigar
}
