package samtools

import (
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/baq"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// pileupAdmission applies per-file transformations before overlap removal.
// A depth rejection drops an entire read, not just the displayed count.
type pileupAdmission struct {
	sam.Reader
	opts  MpileupOptions
	hdr   *sam.Header
	ref   *fasta.RandomAccess
	chrom string
	seq   []byte
	last  int64
	ends  []int64
}

func (p *pileupAdmission) Read() (*sam.Record, error) {
	for {
		r, err := p.Reader.Read()
		if err != nil {
			return nil, err
		}
		if !keepMpileupRecord(r, p.opts, p.hdr) {
			continue
		}
		if len(r.Qual) == 0 && r.Seq != "*" && len(r.Seq) > 0 {
			r.Qual = make([]byte, len(r.Seq))
			for i := range r.Qual {
				r.Qual[i] = 255
			}
		}
		if p.opts.Illumina {
			for i, q := range r.Qual {
				r.Qual[i] = max(q, 31) - 31
			}
		}
		if r.RName != p.chrom {
			p.chrom = r.RName
			p.last = 0
			p.ends = p.ends[:0]
			if p.opts.Cap > 10 && p.ref != nil {
				p.seq, err = p.ref.Fetch(p.chrom, 0, p.ref.Length(p.chrom))
				if err != nil {
					return nil, err
				}
			}
		}
		if p.seq != nil {
			if !p.opts.NoBAQ {
				baq.SamProbRealn(r, p.seq, textMpileupBAQFlag(p.opts))
			}
			q := baq.SamCapMapq(r, p.seq, p.opts.Cap)
			if q < int(p.opts.MinMAPQ) {
				continue
			}
			r.MapQ = uint8(min(int(r.MapQ), q))
		}
		if p.opts.MaxDepth > 0 {
			if r.Pos != p.last {
				live := p.ends[:0]
				for _, end := range p.ends {
					if end >= r.Pos {
						live = append(live, end)
					}
				}
				p.ends = live
			} else if len(p.ends) >= p.opts.MaxDepth {
				continue
			}
			p.last = r.Pos
			p.ends = append(p.ends, r.EndPosition())
		}
		return r, nil
	}
}
