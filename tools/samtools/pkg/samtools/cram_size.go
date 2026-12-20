package samtools

import (
	"bufio"
	"cmp"
	"fmt"
	"io"
	"maps"
	"slices"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
)

type cramByteCounter struct{ n int64 }

func (c *cramByteCounter) Write(p []byte) (int, error) { c.n += int64(len(p)); return len(p), nil }

type methodSize struct {
	order           int
	code            byte
	name            string
	compressed, raw int64
}

type cramStats struct {
	methods                            map[int]map[int]*methodSize
	series                             map[int][]string
	embedded                           int
	containers, slices, records, bases int64
}

func (s *cramStats) add(c *cram.Container, enc io.Writer) error {
	if err := c.DescribeEncodings(enc, s.series); err != nil {
		return err
	}
	parts, err := c.ParseSlices()
	if err != nil {
		return err
	}
	s.containers++
	s.slices += int64(len(parts))
	s.records += int64(c.Header.NumRecords)
	s.bases += c.Header.NumBases
	for _, sl := range parts {
		if sl.HasEmbeddedReference() && s.embedded < 0 {
			s.embedded = int(sl.Header.EmbeddedRefID)
		}
	}
	for i := range c.Blocks {
		b := &c.Blocks[i]
		id := int(b.ContentID)
		switch b.ContentType {
		case cram.ContentCoreData:
			id = -1
		case cram.ContentExternal:
		default:
			continue
		}
		order, code, name := cramSizeMethod(b)
		if s.methods[id] == nil {
			s.methods[id] = map[int]*methodSize{}
		}
		m := s.methods[id][order]
		if m == nil {
			m = &methodSize{order: order, code: code, name: name}
			s.methods[id][order] = m
		}
		m.compressed += int64(b.CompressedSize)
		m.raw += int64(b.UncompressedSize)
	}
	return nil
}

func (s *cramStats) report(w io.Writer, verbose bool) int64 {
	width := 7
	if verbose {
		width = 11
	}
	fmt.Fprintf(w, "#   Content_ID  Uncomp.size    Comp.size   Ratio %-*s  Data_series\n", width-1, "Method")
	var total int64
	for _, id := range slices.Sorted(maps.Keys(s.methods)) {
		sizes := slices.Collect(maps.Values(s.methods[id]))
		slices.SortFunc(sizes, func(a, b *methodSize) int {
			if n := cmp.Compare(b.compressed, a.compressed); n != 0 {
				return n
			}
			return cmp.Compare(a.order, b.order)
		})
		var aggregate methodSize
		for _, m := range sizes {
			aggregate.compressed += m.compressed
			aggregate.raw += m.raw
			if m.compressed > 0 {
				aggregate.name += string(m.code)
			}
		}
		total += aggregate.compressed
		if aggregate.name == "" {
			aggregate.name = "."
		}
		if !verbose {
			sizes = []*methodSize{&aggregate}
		} else if aggregate.compressed == 0 {
			sizes = []*methodSize{{name: "raw"}}
		}
		label := strconv.Itoa(id)
		if id < 0 {
			label = "CORE"
		}
		for i, m := range sizes {
			if i != 0 && m.compressed == 0 {
				break
			}
			if i != 0 {
				fmt.Fprintln(w)
			}
			fmt.Fprintf(w, "BLOCK %8s %12d %12d", label, m.raw, m.compressed)
			ratio := 100 * (float64(m.compressed) + 0.0001) / (float64(m.raw) + 0.0001)
			if ratio > 999 {
				fmt.Fprint(w, "   >999% ")
			} else {
				fmt.Fprintf(w, " %6.2f%% ", ratio)
			}
			fmt.Fprintf(w, "%-*s", width, m.name)
			if names := s.series[id]; len(names) > 0 {
				fmt.Fprint(w, " ", strings.Join(names, " "))
			}
		}
		if id >= 0 && id == s.embedded {
			fmt.Fprint(w, " embedded_ref")
		}
		fmt.Fprintln(w)
	}
	return total
}

// CRAMSize summarizes on-disk block sizes without decoding individual reads.
func CRAMSize(src io.Reader, out io.Writer, verbose, encodings bool) error {
	var count cramByteCounter
	r, err := cram.NewReader(io.TeeReader(src, &count))
	if err != nil {
		return err
	}
	if _, err = r.ReadSAMHeader(); err != nil {
		return err
	}
	s := cramStats{methods: make(map[int]map[int]*methodSize), series: make(map[int][]string), embedded: -1}
	w := bufio.NewWriter(out)
	var enc io.Writer
	if encodings {
		enc = w
	}
	for {
		c, e := r.Next()
		if e == io.EOF {
			break
		}
		if e == nil {
			e = s.add(c, enc)
		}
		if e != nil {
			if s.containers > 0 {
				s.report(w, verbose)
				w.Flush()
			}
			return e
		}
	}
	total := s.report(w, verbose)
	fmt.Fprintln(w)
	for _, row := range []struct {
		label string
		value int64
	}{
		{"Number of containers", s.containers}, {"Number of slices", s.slices}, {"Number of sequences", s.records}, {"Number of bases", s.bases}, {"Total file size", count.n}, {"Format overhead size", count.n - total},
	} {
		fmt.Fprintf(w, "%-22s%18d\n", row.label, row.value)
	}
	return w.Flush()
}
