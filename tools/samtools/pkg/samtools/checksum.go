package samtools

import (
	"encoding/binary"
	"hash/crc32"
	"io"
	"slices"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func checksumRecord(r *sam.Record, h *sam.Header, tags checksumAuxTags, o ChecksumOptions) ([7]uint32, error) {
	var sums [7]uint32
	flag := []byte{byte(int(r.Flag) & o.Mask)}
	seq := strings.ToUpper(r.Seq)
	if seq == "*" {
		seq = ""
	}
	quality := make([]byte, len(seq))
	for i := range quality {
		quality[i] = 32 // Missing BAM quality (255) plus 33, modulo 256.
		if i < len(r.Qual) {
			quality[i] = r.Qual[i] + 33
		}
	}
	if !o.NoRev && r.Flag&sam.FlagReverse != 0 {
		seq = reverseComplement(seq)
		slices.Reverse(quality)
	}
	update := func(start uint32, b []byte) uint32 { return crc32.Update(start, crc32.IEEETable, b) }
	base := update(crc32.ChecksumIEEE(flag), []byte(seq))
	sums[0] = base
	sums[1] = update(update(crc32.ChecksumIEEE([]byte(r.QName+"\x00")), flag), []byte(seq))
	sums[2] = update(base, quality)
	var err error
	sums[3], err = tags.sum(r, base)
	if err != nil {
		return sums, err
	}
	le := binary.LittleEndian
	if o.Pos {
		var p [12]byte
		le.PutUint32(p[:], uint32(h.RefIndex(r.RName)))
		le.PutUint64(p[4:], uint64(r.Pos-1))
		sums[4] = update(base, p[:])
	}
	if o.Cigar {
		buf := make([]byte, 4, 4+len(r.Cigar)*4)
		le.PutUint32(buf, uint32(r.MapQ))
		for _, op := range r.Cigar {
			buf = le.AppendUint32(buf, uint32(op))
		}
		sums[5] = update(base, buf)
	}
	if o.Mate {
		mate := r.RNext
		if mate == "=" {
			mate = r.RName
		}
		var p [20]byte
		le.PutUint32(p[:], uint32(h.RefIndex(mate)))
		le.PutUint64(p[4:], uint64(r.PNext-1))
		le.PutUint64(p[12:], uint64(r.TLen))
		if o.Version1 {
			sums[6] = update(base, p[:12])
		} else {
			sums[6] = update(base, p[:])
		}
	}
	return sums, nil
}

func checksumFile(path string, out io.Writer, o ChecksumOptions, selection checksumAuxTags) error {
	rd, err := alnio.OpenReaderThreaded(path, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer rd.Close()
	if o.Reference == "" {
		if err := attachLocalReference(rd); err != nil {
			return err
		}
	}
	sanitize, err := checksumSanitizer(o.Sanitize, rd.Header())
	if err != nil {
		return err
	}
	all := newChecksumGroup()
	groups := map[string]*checksumGroup{checksumAll: all, "": newChecksumGroup()}
	for o.Count == 0 || all[0].Count < o.Count {
		rec, e := rd.Read()
		if e == io.EOF {
			break
		}
		if e != nil {
			return e
		}
		if int(rec.Flag)&o.Exclude != 0 || int(rec.Flag)&o.Require != o.Require {
			continue
		}
		if sanitize != nil {
			if err := sanitize(rec); err != nil {
				return err
			}
		}
		sums, err := checksumRecord(rec, rd.Header(), selection, o)
		if err != nil {
			return err
		}
		key := fastaTag(rec, "RG")
		group := groups[key]
		if group == nil {
			group = newChecksumGroup()
			groups[key] = group
		}
		count := group[0].Count
		group.add(sums, !rec.IsQCFail(), count, o)
		all.add(sums, !rec.IsQCFail(), count, o)
	}
	return reportChecksums(out, path, o, groups)
}

// Checksum reports sequence and alignment checksums or merges saved reports.
func Checksum(paths []string, out io.Writer, o ChecksumOptions) error {
	selection, err := parseChecksumAuxTags(o.Tags)
	if err != nil {
		return err
	}
	if o.Merge {
		return mergeChecksums(out, paths, o)
	}
	if len(paths) == 0 {
		paths = []string{"-"}
	}
	for _, path := range paths {
		if err := checksumFile(path, out, o, selection); err != nil {
			return err
		}
	}
	return nil
}
