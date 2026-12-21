package samtools

import (
	"fmt"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bed"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"io"
)

func (o ConsensusOptions) consensusFilter() PileupFormat {
	mask := o.ExcludeFlags
	if mask == nil {
		v := uint16(sam.FlagSecondary | sam.FlagQCFail | sam.FlagDuplicate)
		mask = &v
	}
	return PileupFormat{Require: o.RequireFlags, Exclude: mask}
}

func consensusBED(o ConsensusOptions, out io.Writer) error {
	f, err := iohelper.OpenReader(o.RegionsFile)
	if err != nil {
		return err
	}
	defer f.Close()
	rd := bed.NewReader(f)
	for {
		r, err := rd.Read()
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		o.Regions = []string{fmt.Sprintf("%s:%d-%d", r.Chrom, r.ChromStart+1, r.ChromEnd)}
		if err := consensusInput(o, out); err != nil {
			return err
		}
	}
}

func consensusInput(o ConsensusOptions, out io.Writer) error {
	if len(o.Regions) > 0 && o.RequireIndex {
		rd, c, err := o.Alignment.openIndexed(o.Input, o.Reference, "", o.Regions)
		if err != nil {
			return err
		}
		defer c.Close()
		if o.AllPositions || o.AllContigs {
			return consensusFromReader(rd, rd.Header(), out, o)
		}
		return consensusFromSortedReader(rd, rd.Header(), out, o)
	}
	if len(o.Regions) > 0 && !o.AllPositions && !o.AllContigs && o.Input != "-" && o.Alignment == (AlignmentInput{}) {
		rd, err := openBAMRegionReader(o.Input, o.Regions)
		if err != nil {
			return err
		}
		if rd != nil {
			defer rd.Close()
			return consensusFromSortedReader(rd, rd.Header(), out, o)
		}
	}
	rd, err := o.Alignment.open(o.Input, o.Reference, ReadDecodeThreads(o.Threads))
	if err != nil {
		return err
	}
	defer rd.Close()
	if len(o.Regions) == 0 && !o.AllPositions && !o.AllContigs && headerConsensusCanStream(rd.Header()) {
		return consensusFromSortedReader(rd, rd.Header(), out, o)
	}
	return consensusFromReader(rd, rd.Header(), out, o)
}
