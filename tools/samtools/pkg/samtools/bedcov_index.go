package samtools

import (
	"bufio"
	"fmt"
	"io"
	"sort"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/tabix"
)

// scanBedBAM visits the union of BGZF chunks once. Adjacent BED rows may
// use the same blocks, and overlapping rows must see each record only once.
func scanBedBAM(path string, idx io.Reader, rows map[string][]*covRow, add func(*sam.Record)) error {
	br := bufio.NewReader(idx)
	magic, err := br.Peek(4)
	if err != nil {
		return err
	}
	var chunks func([]region.ResolvedRegion) []bam.BAIChunk
	switch string(magic) {
	case "BAI\x01":
		bai, err := bam.ReadBAI(br)
		if err != nil {
			return err
		}
		chunks = func(regions []region.ResolvedRegion) []bam.BAIChunk { return bam.UnionChunks(bai, regions) }
	case "CSI\x01":
		csi, err := tabix.ReadCSI(br)
		if err != nil {
			return err
		}
		chunks = func(regions []region.ResolvedRegion) []bam.BAIChunk {
			return bam.UnionChunksCSI(&bam.CSIIndex{CSI: csi}, regions)
		}
	default:
		return fmt.Errorf("unsupported alignment index for %s", path)
	}
	f, err := openSeekable(path)
	if err != nil {
		return err
	}
	defer f.Close()
	reader, err := sam.NewBAMReader(f)
	if err != nil {
		return err
	}
	hdr := reader.Header()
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
	scan := chunkScanReader{f: f, hdr: hdr, chunks: chunks(regions), idx: -1}
	defer scan.closeChunk()
	var rec sam.Record
	for {
		err := scan.ReadDepthInto(&rec, false)
		if err == io.EOF {
			if scan.idx < len(scan.chunks) {
				return fmt.Errorf("could not seek to index chunk in %s", path)
			}
			return nil
		}
		if err != nil {
			return err
		}
		add(&rec)
	}
}

// scanBedCRAM limits the region reader's working set to one container at a
// time. Querying a whole contig in one call would retain every decoded read.
func scanBedCRAM(path, ref string, idx io.Reader, rows map[string][]*covRow, add func(*sam.Record)) error {
	index, err := cram.ReadCRAIText(idx)
	if err != nil {
		return err
	}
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
	if ref != "" {
		if err := rr.SetReferenceFASTA(ref); err != nil {
			return err
		}
	}
	rr.UseRefCacheFromEnv()
	rr.UseRefPathFromEnv()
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
			recs, err := rr.Query(reg)
			if err != nil {
				return err
			}
			for _, rec := range recs {
				add(rec)
			}
		}
	}
	return nil
}
