package samtools

import (
	"errors"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// catRange selects a half-open range of unique file offsets. Several CRAI
// entries may describe different slices in a single physical container.
type catRange struct {
	offsets []int64
	lo, hi  int
	reg     *region.ResolvedRegion
	index   *cram.CRAIIndex
}

func indexedCatRange(path string, h *sam.Header, o CatOptions) (catRange, error) {
	var c catRange
	f, err := openAlignmentIndex(path, "", true)
	if err != nil {
		return c, err
	}
	defer f.Close()
	idx, err := cram.ReadCRAIText(f)
	if err != nil {
		return c, err
	}
	c.index = idx
	for _, s := range idx.Entries {
		if s.ContainerOffset < 0 {
			return c, fmt.Errorf("invalid negative CRAI offset")
		}
		if len(c.offsets) == 0 || s.ContainerOffset != c.offsets[len(c.offsets)-1] {
			c.offsets = append(c.offsets, s.ContainerOffset)
		}
	}
	c.hi = len(c.offsets)
	switch {
	case strings.HasPrefix(o.Region, "#:") && !o.Query:
		a, b, pair := strings.Cut(o.Region[2:], "-")
		if !pair {
			b = a
		}
		start, e1 := strconv.Atoi(a)
		end, e2 := strconv.Atoi(b)
		if e1 != nil || e2 != nil || start < 0 || end < 0 || end >= c.hi {
			return c, fmt.Errorf("invalid container interval %q", o.Region)
		}
		c.lo, c.hi = start, end+1
	case o.Region != "":
		regs, _, e := region.ResolveRegions([]string{o.Region}, h.RefIndex)
		if e != nil || len(regs) != 1 {
			return c, fmt.Errorf("unable to parse region %q", o.Region)
		}
		c.reg = &regs[0]
		c.lo, c.hi = -1, 0
		id := -1
		for _, s := range idx.Entries {
			if id < 0 || s.ContainerOffset != c.offsets[id] {
				id++
			}
			if s.RefID != int32(c.reg.RefID) && s.RefID != -2 {
				continue
			}
			start := int(s.AlignmentStart) - 1
			end := start + max(1, int(s.AlignmentSpan))
			if s.RefID == -2 || start < c.reg.End0 && end > c.reg.Beg0 {
				if c.lo < 0 {
					c.lo = id
				}
				c.hi = id + 1
			}
		}
		if c.lo < 0 {
			// An index extent in a gap uses the nearest preceding container.
			for _, s := range idx.Entries {
				if s.RefID != int32(c.reg.RefID) {
					continue
				}
				if c.lo >= 0 && int(s.AlignmentStart) > c.reg.Beg0+1 {
					break
				}
				for c.hi < len(c.offsets) && c.offsets[c.hi] < s.ContainerOffset {
					c.hi++
				}
				c.lo = c.hi
			}
			if c.lo < 0 {
				return c, fmt.Errorf("failed to query index for %q", o.Region)
			}
			c.hi = c.lo + 1
			if !o.Query {
				c.hi = c.lo
			}
		}
	}
	if o.Part != "" && !o.Query {
		a, b, _ := strings.Cut(o.Part, "/")
		part, e1 := strconv.Atoi(a)
		total, e2 := strconv.Atoi(b)
		if e1 != nil || e2 != nil || part < 1 || total < 1 {
			return c, fmt.Errorf("invalid part %q", o.Part)
		}
		n := c.hi - c.lo
		total = min(total, n)
		if part > total {
			c.hi = c.lo
			return c, nil
		}
		c.lo, c.hi = c.lo+(part-1)*n/total, c.lo+part*n/total
	}
	return c, nil
}

type catCRAMStream struct {
	opts   CatOptions
	out    io.Writer
	header *sam.Header
	def    cram.FileDefinition
	exact  *cram.RecordWriter
}

func catCRAMFiles(paths []string, out io.Writer, o CatOptions) error {
	s := catCRAMStream{opts: o, out: out}
	if !o.Query {
		if err := s.plan(paths); err != nil {
			return err
		}
	}
	for _, path := range paths {
		if err := s.append(path); err != nil {
			if s.exact != nil {
				s.exact.Close()
			}
			return err
		}
	}
	if o.Query {
		return nil
	}
	if s.exact != nil {
		return s.exact.Close()
	}
	return s.def.WriteStreamEOF(out)
}

// plan checks the read group numbering in every header before any data
// is written. Only inputs that need remapping lose the raw copy fast path.
func (s *catCRAMStream) plan(paths []string) error {
	if s.opts.HeaderOverride != "" {
		f, err := os.Open(s.opts.HeaderOverride)
		if err != nil {
			return err
		}
		s.header, err = readReplacement(f)
		f.Close()
		if err != nil {
			return err
		}
	}
	remap := false
	for i, path := range paths {
		rd, err := cram.Open(path)
		if err != nil {
			return err
		}
		h, err := rd.ReadSAMHeader()
		rd.Close()
		if err != nil {
			return err
		}
		def := rd.FileDefinition()
		if i == 0 {
			s.def = def
		}
		if s.header == nil {
			s.header = h
			continue
		}
		if !sameRefTable(s.header.Refs, h.Refs) || s.def.Major != def.Major || s.def.Minor != def.Minor {
			return errors.New("incompatible CRAM reference dictionary or version")
		}
		if mergeCatGroups(s.header, h) {
			remap = true
		}
	}
	if s.opts.Command != "" {
		addAlignmentProgram(s.header, s.opts.Command, s.opts.Version)
	}
	if remap && (s.opts.Region != "" || s.opts.Part != "") {
		return errors.New("cannot select containers while remapping read groups")
	}
	if remap || s.opts.Region != "" && !strings.HasPrefix(s.opts.Region, "#:") && !s.opts.Fast {
		var err error
		s.exact, err = cram.NewRecordWriter(s.out, s.header)
		return err
	}
	return s.def.WriteStreamHeader(s.out, s.header)
}

func (s *catCRAMStream) transcode(path string) error {
	r, err := (AlignmentInput{}).open(path, s.opts.Reference, s.opts.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	for {
		rec, err := r.Read()
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		if err := s.exact.Write(rec); err != nil {
			return err
		}
	}
}

func (s *catCRAMStream) append(path string) error {
	f, err := os.Open(path)
	if err != nil {
		return err
	}
	defer f.Close()
	rd, err := cram.NewReader(f)
	if err != nil {
		return err
	}
	h, err := rd.ReadSAMHeader()
	if err != nil {
		return err
	}
	o := s.opts
	selected := o.Query || o.Region != "" || o.Part != ""
	var c catRange
	if selected {
		c, err = indexedCatRange(path, h, o)
		if err != nil {
			return err
		}
		if o.Query {
			_, err = fmt.Fprintf(s.out, "%s\t%d\t%d\t%d\n", path, c.hi-c.lo, c.lo, c.hi-1)
			return err
		}
	}
	if !selected && s.exact != nil {
		return s.transcode(path)
	}
	if !selected {
		return rd.CopyContainers(s.out, -1)
	}
	if c.lo >= c.hi {
		return nil
	}
	if s.exact == nil {
		if err := rd.SeekContainer(c.offsets[c.lo]); err != nil {
			return err
		}
		return rd.CopyContainers(s.out, c.hi-c.lo)
	}
	// Exact coordinate queries must discard records outside the requested
	// interval. Restrict the index before decoding so -p also bounds work.
	var subset cram.CRAIIndex
	for _, e := range c.index.Entries {
		if e.ContainerOffset >= c.offsets[c.lo] && e.ContainerOffset <= c.offsets[c.hi-1] {
			subset.Entries = append(subset.Entries, e)
		}
	}
	rr, err := cram.NewRegionReader(f, &subset)
	if err != nil {
		return err
	}
	defer rr.Close()
	ref := o.Reference
	if ref == "" {
		ref = localHeaderReference(h)
	}
	if ref != "" {
		if err := rr.SetReferenceFASTA(ref); err != nil {
			return err
		}
	}
	return rr.ForEach(*c.reg, s.exact.Write)
}
