package samtools

import (
	"io"
	"slices"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// A reference minimiser can occur more than once. Prefer unique anchors,
// then repeated anchors, then unanchored k-mers on each strand.
type sortAnchor struct {
	offset   uint64
	repeated bool
}
type sortMinimiser struct {
	hash      uint64
	end, rank int
}

func (m *sortMinimiser) consider(hash uint64, end int, index map[uint64]sortAnchor) {
	rank := 0
	if a, ok := index[hash]; ok {
		rank = 2
		if a.repeated {
			rank = 1
		}
	}
	// Until a unique hit is found samtools keeps the last repeated hit,
	// not the smallest one. Unique hits use the minimum hash instead.
	if rank > m.rank || rank == m.rank && (rank == 1 || hash < m.hash) {
		*m = sortMinimiser{hash, end, rank}
	}
}

func (o SortOptions) minimiser(seq string, index map[uint64]sortAnchor) (sortMinimiser, bool) {
	const scramble uint64 = 0xdead7878beef7878
	mask := uint64(1)<<(2*o.Kmer) - 1
	f := sortMinimiser{hash: ^uint64(0)}
	r := f
	var forward, reverse uint64
	count := 0
	for i := 0; i < len(seq); i++ {
		if o.Squash && i > 0 && seq[i] == seq[i-1] {
			continue
		}
		var x, y uint64
		switch seq[i] {
		case 'A', 'a':
			y = 3
		case 'C', 'c':
			x, y = 1, 2
		case 'G', 'g':
			x, y = 2, 1
		case 'T', 't':
			x = 3
		}
		forward = forward<<2 | x
		reverse = reverse>>2 | y<<(2*(o.Kmer-1))
		count++
		if count < o.Kmer {
			continue
		}
		f.consider((forward^scramble)&mask, i, index)
		if !o.ForwardOnly {
			r.consider((reverse^scramble)&mask, i, index)
		}
	}
	if r.rank > 0 && f.rank == 0 || (f.rank == 0 || r.rank > 0) && r.hash < f.hash {
		r.end = len(seq) - r.end + o.Kmer - 2
		return r, true
	}
	return f, false
}

func (o SortOptions) buildMinIndex() (map[uint64]sortAnchor, error) {
	if o.MinRef == "" {
		return nil, nil
	}
	file, err := iohelper.OpenReader(o.MinRef)
	if err != nil {
		return nil, err
	}
	defer file.Close()
	reader := fasta.NewReader(file)
	index := make(map[uint64]sortAnchor)
	o.ForwardOnly = true
	var offset uint64
	for {
		contig, err := reader.Read()
		if err == io.EOF {
			return index, nil
		}
		if err != nil {
			return nil, err
		}
		seq := string(contig.Sequence)
		if len(seq) < o.Window {
			continue
		}
		for start := 0; start < len(seq); {
			end := start + min(o.Window, len(seq)-start)
			m, _ := o.minimiser(seq[start:end], nil)
			pos := start + m.end - o.Kmer + 1
			_, seen := index[m.hash]
			index[m.hash] = sortAnchor{offset + uint64(pos), seen}
			if end == len(seq) {
				break
			}
			start = max(start+o.Kmer, pos+1)
		}
		offset += uint64(len(seq))
	}
}

func unplaced(r *sam.Record) bool { return r.RName == "*" || r.RName == "" }

// Save the 62-bit sort key and tie-breaker in unused unplaced coordinates
// so external BAM runs retain them without consuming an auxiliary tag.
func (o SortOptions) prepareMinHash(r *sam.Record, index map[uint64]sortAnchor) {
	seq := r.Seq
	if seq == "*" {
		seq = ""
	}
	m, reverse := o.minimiser(seq, index)
	if reverse {
		r.Seq = orientedSAMSequence(seq, true)
		slices.Reverse(r.Qual)
		r.Flag ^= sam.FlagReverse
	}
	key := m.hash
	if index == nil {
		key += 1 << 30
		r.TLen = int64(max(0, 65535-(m.end-o.Kmer+1)))
	} else {
		if anchor, ok := index[key]; ok {
			key = anchor.offset
		} else if key == ^uint64(0) {
			key = 0
		}
		key -= uint64(m.end)
		r.TLen = 0
	}
	const mask = (1 << 31) - 1
	r.Pos = int64((key>>31)&mask) + 1
	r.PNext = int64(key&mask) + 1
}

func minHashLess(refs map[string]int) func(*sam.Record, *sam.Record) bool {
	return func(a, b *sam.Record) bool {
		if unplaced(a) && unplaced(b) {
			if a.Pos != b.Pos {
				return a.Pos < b.Pos
			}
			if a.PNext != b.PNext {
				return a.PNext < b.PNext
			}
			if a.TLen != b.TLen {
				return a.TLen > b.TLen
			}
		}
		return coordLess(a, b, refs)
	}
}
