package samtools

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// CollateOptions controls name grouping and the fast-mode mate buffer.
type CollateOptions struct {
	AlignmentOutput
	Prefix            string
	Fast              bool
	Buckets, Capacity int
}

func collateHeader(h *sam.Header) {
	if len(h.Lines) == 0 || h.Lines[0].Tag != "HD" {
		h.Lines = append([]sam.HeaderLine{{Tag: "HD", Fields: []sam.HeaderField{{Tag: "VN", Value: "1.6"}}}}, h.Lines...)
	}
	hd := &h.Lines[0]
	for _, field := range []sam.HeaderField{{Tag: "SO", Value: "unsorted"}, {Tag: "GO", Value: "query"}} {
		found := false
		for i, f := range hd.Fields {
			if f.Tag == field.Tag {
				hd.Fields[i] = field
				found = true
				break
			}
		}
		if !found {
			hd.Fields = append(hd.Fields, field)
		}
	}
}

type collateBucket struct {
	file *os.File
	w    *sam.BAMWriter
}

func (b *collateBucket) close() error {
	if b.file == nil {
		return nil
	}
	err := errors.Join(b.w.Close(), b.file.Close())
	b.file = nil
	b.w = nil
	return err
}

func writeCollatedBucket(path string, w sam.Writer) error {
	rd, err := alnio.OpenReader(path, "")
	if err != nil {
		return err
	}
	defer rd.Close()
	var records []*sam.Record
	for {
		rec, e := rd.Read()
		if e == io.EOF {
			break
		}
		if e != nil {
			return e
		}
		records = append(records, rec)
	}
	sortCollate(records)
	for _, rec := range records {
		if err := w.Write(rec); err != nil {
			return err
		}
	}
	return nil
}

// Collate partitions alignments by name and sorts one partition at a time.
// Fast mode emits pairs matched within its circular buffer before spilling
// unmatched reads to the same partitioning path.
func Collate(path string, o CollateOptions) error {
	if o.Buckets < 1 || o.Fast && o.Capacity < 1 {
		return fmt.Errorf("invalid bucket count or mate buffer size")
	}
	r, err := alnio.OpenReaderThreaded(path, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	if o.Reference == "" {
		if err := attachLocalReference(r); err != nil {
			return err
		}
	}
	h := r.Header()
	collateHeader(h)
	o.addProgram(h)
	parent, base := filepath.Split(o.Prefix)
	dir, err := os.MkdirTemp(parent, base+".collate-")
	if err != nil {
		return err
	}
	defer os.RemoveAll(dir)
	buckets := make(map[int]*collateBucket)
	defer func() {
		for _, b := range buckets {
			b.close()
		}
	}()
	spill := func(rec *sam.Record) error {
		id := int(wangHash(x31Hash(rec.QName))) % o.Buckets
		b := buckets[id]
		if b == nil {
			f, err := os.Create(filepath.Join(dir, fmt.Sprintf("%d.bam", id)))
			if err != nil {
				return err
			}
			writer, err := sam.NewBAMWriterLevel(f, 1)
			if err != nil {
				f.Close()
				return err
			}
			b = &collateBucket{f, writer}
			buckets[id] = b
			if err := b.w.WriteHeader(h); err != nil {
				return err
			}
		}
		return b.w.Write(rec)
	}
	return o.write(h, func(w sam.Writer) error {
		var ring []*sam.Record
		names := make(map[string]int)
		next := 0
		for {
			rec, e := r.Read()
			if e == io.EOF {
				break
			}
			if e != nil {
				return e
			}
			if !o.Fast {
				if err := spill(rec); err != nil {
					return err
				}
				continue
			}
			if rec.Flag&(sam.FlagSecondary|sam.FlagSupplementary) != 0 || fastqReadpart(rec) == 0 {
				continue
			}
			if i, ok := names[rec.QName]; ok {
				mate := ring[i]
				ring[i] = nil
				delete(names, rec.QName)
				if rec.IsRead1() {
					mate, rec = rec, mate
				}
				if err := w.Write(mate); err != nil {
					return err
				}
				if err := w.Write(rec); err != nil {
					return err
				}
				continue
			}
			names[rec.QName] = next
			if next == len(ring) {
				ring = append(ring, rec)
			} else {
				ring[next] = rec
			}
			next = (next + 1) % o.Capacity
			if next < len(ring) && ring[next] != nil {
				if err := spill(ring[next]); err != nil {
					return err
				}
				delete(names, ring[next].QName)
				ring[next] = nil
			}
		}
		for _, rec := range ring {
			if rec != nil {
				if err := spill(rec); err != nil {
					return err
				}
			}
		}
		for i := 0; i < o.Buckets; i++ {
			b := buckets[i]
			if b == nil {
				continue
			}
			name := b.file.Name()
			if err := b.close(); err != nil {
				return err
			}
			if err := writeCollatedBucket(name, w); err != nil {
				return err
			}
		}
		return nil
	})
}
