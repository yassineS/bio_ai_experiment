package samtools

import (
	"bufio"
	"fmt"
	"io"
	"sort"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func bedcovHeaderFromPath(path string) (*sam.Header, bool, error) {
	f, err := openSeekable(path)
	if err != nil {
		return nil, false, err
	}
	defer f.Close()
	r, closeReader, err := newCountReader(f, CountOptions{}, byReference)
	if err != nil {
		return nil, false, err
	}
	defer closeReader()
	_, isCRAM := r.(*cram.RecordReader)
	return r.Header(), isCRAM, nil
}

// scanBedBAM visits the union of BGZF chunks once. Adjacent BED rows may
// use the same blocks, and overlapping rows must see each record only once.
func scanBedBAM(path string, idx referenceIndex, rows map[string][]*covRow, o BedcovOptions, add func(*sam.Record)) error {
	f, err := openSeekable(path)
	if err != nil {
		return err
	}
	defer f.Close()
	// The same BAI/CSI layout indexes both BGZF SAM and BAM. Detect
	// the alignment format after inflating the header block.
	z, err := bgzf.NewReader(f)
	if err != nil {
		return err
	}
	defer z.Close()
	reader, err := sam.NewReader(z)
	if err != nil {
		return err
	}
	hdr := reader.Header()
	visit, err := bedcovVisitor(hdr, o.Filter, add)
	if err != nil {
		return err
	}
	var regions []region.ResolvedRegion
	for chrom, group := range rows {
		id := hdr.RefIndex(chrom)
		if id < 0 {
			continue
		}
		for _, row := range group {
			lo, hi := max(0, row.ChromStart), row.ChromEnd
			if hi <= lo {
				continue
			}
			if len(regions) > 0 {
				prev := &regions[len(regions)-1]
				if prev.RefID == id && lo <= prev.End0 {
					prev.End0 = max(prev.End0, hi)
					continue
				}
			}
			regions = append(regions, region.ResolvedRegion{RefID: id, Beg0: lo, End0: hi})
		}
	}
	var union []bam.BAIChunk
	switch index := idx.bam.(type) {
	case *bam.BAIIndex:
		union = bam.UnionChunks(index, regions)
	case *bam.CSIIndex:
		union = bam.UnionChunksCSI(index, regions)
	default:
		return fmt.Errorf("unsupported alignment index for %s", path)
	}
	if _, text := reader.(*sam.SAMReader); text {
		ids, _, err := samIndexReferences(hdr)
		if err != nil {
			return err
		}
		for _, chunk := range union {
			if err := scanBedSAMChunk(f, chunk, hdr, ids, visit); err != nil {
				return err
			}
		}
		return nil
	}
	scan := chunkScanReader{f: f, hdr: hdr, chunks: union, idx: -1}
	defer scan.closeChunk()
	var rec sam.Record
	for {
		if o.Filter == nil {
			err = scan.ReadDepthInto(&rec, false)
		} else {
			// Filters can inspect names, sequence, qualities and aux fields.
			err = scan.ReadInto(&rec)
		}
		if err == io.EOF {
			if scan.idx < len(scan.chunks) {
				return fmt.Errorf("could not seek to index chunk in %s", path)
			}
			return nil
		}
		if err != nil {
			return err
		}
		if err := visit(&rec); err != nil {
			return err
		}
	}
}

// The SAM parser reads ahead, so compare the next record's virtual offset
// with the end of the chunk, not the offset of the underlying BGZF reader.
func scanBedSAMChunk(f io.ReadSeeker, chunk bam.BAIChunk, hdr *sam.Header, ids map[string]int, visit func(*sam.Record) error) error {
	block := int64(chunk.Beg >> 16)
	if _, err := f.Seek(block, io.SeekStart); err != nil {
		return err
	}
	z, err := bgzf.NewReaderAt(f, block)
	if err != nil {
		return err
	}
	defer z.Close()
	if _, err := io.CopyN(io.Discard, z, int64(chunk.Beg&0xffff)); err != nil {
		return err
	}
	offsets := samIndexOffsets{source: z, end: chunk.Beg}
	offsets.text = bufio.NewReader(&offsets)
	r, err := sam.NewSAMReader(offsets.text)
	if err != nil {
		return err
	}
	for offsets.virtualOffset() < chunk.End {
		rec, err := r.Read()
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		if err := normalizeCountSAM(rec, hdr, ids, CountOptions{}); err != nil {
			return err
		}
		if err := visit(rec); err != nil {
			return err
		}
	}
	return nil
}

// Skip containers between disjoint BED intervals and decode each selected
// container only once per contig, even if several CRAI entries overlap.
func scanBedCRAM(path string, index *cram.CRAIIndex, rows map[string][]*covRow, o BedcovOptions, add func(*sam.Record)) error {
	f, err := openSeekable(path)
	if err != nil {
		return err
	}
	defer f.Close()
	var current cram.CRAIIndex
	rr, err := cram.NewRegionReader(f, &current)
	if err != nil {
		return err
	}
	defer rr.Close()
	if err := configureBedcovCRAM(rr, o); err != nil {
		return err
	}
	// htslib evaluates a CRAM filter only after the indexed iterator
	// returns a record. An empty query must not evaluate the expression.
	var apply func(*sam.Record) error
	visit := func(rec *sam.Record) error {
		if apply == nil {
			fn, err := bedcovVisitor(rr.Header(), o.Filter, add)
			if err != nil {
				return err
			}
			apply = fn
		}
		return apply(rec)
	}
	for chrom, group := range rows {
		id := rr.Header().RefIndex(chrom)
		if id < 0 {
			continue
		}
		reg := region.ResolvedRegion{RefID: id, Beg0: max(0, group[0].ChromStart), End0: group[len(group)-1].prefixEnd}
		if reg.End0 <= reg.Beg0 {
			continue
		}
		last := int64(-1)
		hits := index.QueryRegion(reg)
		for i, e := range hits {
			if e.ContainerOffset == last {
				continue
			}
			start := int(e.AlignmentStart) - 1
			end := start + max(1, int(e.AlignmentSpan))
			j := sort.Search(len(group), func(j int) bool { return group[j].prefixEnd > start })
			if j == len(group) || group[j].ChromStart >= end {
				continue
			}
			last = e.ContainerOffset
			current.Entries = hits[i : i+1]
			if err := rr.ForEach(reg, visit); err != nil {
				return err
			}
		}
	}
	return nil
}
