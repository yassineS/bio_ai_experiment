package samtools

import (
	"bufio"
	"fmt"
	"io"
	"slices"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func indexBGZFSAM(in io.Reader, out io.Writer, opts IndexOptions) error {
	var compressed samIndexBGZFReader
	var err error
	if threads := ReadDecodeThreads(opts.Threads); threads > 1 {
		compressed, err = bgzf.NewMultiReader(in, threads)
	} else {
		compressed, err = bgzf.NewReader(in)
	}
	if err != nil {
		return err
	}
	defer compressed.Close()

	offsets := &samIndexOffsets{source: compressed}
	offsets.text = bufio.NewReader(offsets)
	sr, err := sam.NewSAMReader(offsets.text)
	if err != nil {
		return err
	}
	refIDs, lengths, err := samIndexReferences(sr.Header())
	if err != nil {
		return err
	}
	if opts.SelectCSI {
		var longest int64
		for _, n := range lengths {
			longest = max(longest, n)
		}
		if longest > (1<<62)-256 {
			return fmt.Errorf("samtools index: reference length %d exceeds CSI capacity", longest)
		}
		minShift, depth := indexCSIForLength(longest, opts)
		builder := bam.NewCSIBuilder(len(sr.Header().Refs), minShift, depth)
		if err := addSAMIndexRecords(sr, offsets, refIDs, builder.AddRecord); err != nil {
			return err
		}
		return bam.WriteCSI(out, builder.Finish())
	}
	builder := bam.NewBAIBuilder(len(sr.Header().Refs))
	add := func(refID int, beg, end int64, vBeg, vEnd uint64, mapped bool) error {
		return builder.AddRecord(refID, int(beg), int(end), vBeg, vEnd, mapped)
	}
	if err := addSAMIndexRecords(sr, offsets, refIDs, add); err != nil {
		return err
	}
	return bam.WriteBAI(out, builder.Finish())
}

func samIndexReferences(header *sam.Header) (map[string]int, []int64, error) {
	refIDs := make(map[string]int, len(header.Refs))
	for i, ref := range header.Refs {
		if _, duplicate := refIDs[ref.Name]; duplicate {
			return nil, nil, fmt.Errorf("Duplicate entry %q in sam header", ref.Name)
		}
		refIDs[ref.Name] = i
	}

	// SAM can store reference lengths above the signed 32-bit BAM field.
	// Read the original LN value when selecting the CSI hierarchy.
	lengths := make([]int64, len(header.Refs))
	for _, line := range header.Lines {
		switch line.Tag {
		case "HD", "RG", "PG", "CO":
			continue
		case "SQ":
		default:
			return nil, nil, fmt.Errorf("invalid SAM header type @%s", line.Tag)
		}
		name, ok := line.Get("SN")
		if !ok {
			return nil, nil, fmt.Errorf("Header includes @SQ line with no SN: tag")
		}
		var length int64
		for _, field := range line.Fields {
			if field.Tag != "LN" {
				continue
			}
			n, err := strconv.ParseInt(field.Value, 10, 64)
			if err != nil || n <= 0 {
				return nil, nil, fmt.Errorf("Header includes @SQ line %q with invalid or no LN: tag", name)
			}
			if length != 0 && length != n {
				return nil, nil, fmt.Errorf("Header includes @SQ line %q with multiple LN: tag with different values.", name)
			}
			length = n
		}
		if length == 0 {
			return nil, nil, fmt.Errorf("Header includes @SQ line %q with invalid or no LN: tag", name)
		}
		id, ok := refIDs[name]
		if !ok {
			return nil, nil, fmt.Errorf("missing reference for @SQ %q", name)
		}
		lengths[id] = length
	}

	// Primary reference names take precedence over aliases in @SQ AN tags.
	for i, ref := range header.Refs {
		var names string
		for _, field := range ref.Extra {
			if field.Tag == "AN" {
				names = field.Value
			}
		}
		if names == "" {
			continue
		}
		for alias := range strings.SplitSeq(names, ",") {
			if _, exists := refIDs[alias]; !exists {
				refIDs[alias] = i
			}
		}
	}
	return refIDs, lengths, nil
}

func addSAMIndexRecords(sr *sam.SAMReader, offsets *samIndexOffsets, refIDs map[string]int, add func(int, int64, int64, uint64, uint64, bool) error) error {
	for {
		first, err := offsets.text.Peek(1)
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		// Indexing treats a blank SAM record as malformed. SAMReader skips
		// blank lines for its ordinary streaming callers.
		if first[0] == '\n' || first[0] == '\r' {
			return fmt.Errorf("samtools index: blank SAM record")
		}
		vBeg := offsets.virtualOffset()
		rec, err := sr.Read()
		if err != nil {
			return err
		}
		vEnd := offsets.virtualOffset()
		refID, mapped, err := samMapping(rec, refIDs)
		if err != nil {
			return fmt.Errorf("samtools index: %w", err)
		}
		beg := max(int64(0), rec.Pos-1)
		end := beg + 1
		if mapped {
			end = beg + int64(max(1, rec.Cigar.ReferenceLength()))
		}
		if err := add(refID, beg, end, vBeg, vEnd, mapped); err != nil {
			return fmt.Errorf("samtools index: read %q: %w", rec.QName, err)
		}
	}
}

// samMapping applies SAM text conversion rules before counting or indexing.
func samMapping(rec *sam.Record, refIDs map[string]int) (int, bool, error) {
	if len(rec.Seq) > 0 && len(rec.Cigar) > 0 {
		if queryLength := rec.Cigar.QueryLength(); queryLength != len(rec.Seq) {
			return -1, false, fmt.Errorf("read %q has CIGAR query length %d and SEQ length %d", rec.QName, queryLength, len(rec.Seq))
		}
	}

	refID := -1
	if rec.RName != "" {
		if len(refIDs) == 0 {
			return -1, false, fmt.Errorf("no @SQ lines for reference %q", rec.RName)
		}
		if id, found := refIDs[rec.RName]; found && rec.Pos > 0 {
			refID = id
		}
	}
	if rec.Pos < 0 || rec.Pos >= 1<<62 {
		return -1, false, fmt.Errorf("invalid POS %d for read %q", rec.Pos, rec.QName)
	}
	mapped := refID >= 0 && !rec.IsUnmapped() && len(rec.Cigar) != 0
	return refID, mapped, nil
}

type samIndexBGZFReader interface {
	io.ReadCloser
	VirtualOffset() uint64
	DecompressedRemainder() []byte
}

// samIndexOffsets associates decompressed positions in the SAM parser's
// read-ahead buffer with their BGZF blocks. The underlying reader can be
// several blocks ahead of the next SAM record.
type samIndexOffsets struct {
	source samIndexBGZFReader
	text   *bufio.Reader
	read   int64
	end    uint64
	blocks []samIndexBlock
}

type samIndexBlock struct {
	position int64
	offset   uint64
}

func (r *samIndexOffsets) Read(p []byte) (int, error) {
	if len(p) == 0 {
		return 0, nil
	}
	start := r.source.VirtualOffset()
	var n int
	// Read at most one block per call. If we are at a block boundary,
	// reading one byte opens the next block and reveals its remaining size.
	if len(r.source.DecompressedRemainder()) == 0 {
		var err error
		n, err = r.source.Read(p[:1])
		if err == bgzf.ErrTruncated {
			// htslib accepts a clean block boundary without the BGZF EOF
			// marker. Partial blocks still fail with a decoding error.
			return 0, io.EOF
		}
		if err != nil {
			return n, err
		}
		if len(r.source.DecompressedRemainder()) > 0 {
			// Empty BGZF blocks can precede the payload returned here.
			start = r.source.VirtualOffset() - 1
		}
	}
	if size := min(len(p)-n, len(r.source.DecompressedRemainder())); size > 0 {
		m, err := r.source.Read(p[n : n+size])
		n += m
		if err != nil {
			return n, err
		}
	}
	if len(r.blocks) == 0 || r.blocks[len(r.blocks)-1].offset>>16 != start>>16 {
		r.blocks = append(r.blocks, samIndexBlock{position: r.read, offset: start})
	}
	// bufio may preserve unconsumed bytes across a fill. Keep the block
	// containing the first of those bytes and every later block.
	first := r.read - int64(r.text.Buffered())
	drop := 0
	for drop+1 < len(r.blocks) && r.blocks[drop+1].position <= first {
		drop++
	}
	r.blocks = slices.Delete(r.blocks, 0, drop)
	r.read += int64(n)
	r.end = r.source.VirtualOffset()
	return n, nil
}

func (r *samIndexOffsets) virtualOffset() uint64 {
	buffered := r.text.Buffered()
	if buffered == 0 {
		return r.end
	}
	position := r.read - int64(buffered)
	for i := len(r.blocks) - 1; i >= 0; i-- {
		block := r.blocks[i]
		if block.position <= position {
			return block.offset + uint64(position-block.position)
		}
	}
	panic("samtools index: buffered SAM position has no BGZF block")
}
