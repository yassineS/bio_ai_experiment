package samtools

import (
	"bufio"
	"bytes"
	"cmp"
	"compress/gzip"
	"errors"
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

func (s *cramStats) add(c *cram.Container, enc, diagnostics io.Writer) error {
	if err := c.DescribeEncodings(enc, s.series); err != nil {
		return err
	}
	parts := c.SizeSliceHeaders()
	s.containers++
	s.slices += int64(len(parts))
	s.records += int64(c.Header.NumRecords)
	s.bases += c.Header.NumBases
	for _, sl := range parts {
		id := int(sl.EmbeddedRefID)
		if id < 0 {
			continue
		}
		if s.embedded < 0 {
			s.embedded = id
		} else if id != s.embedded && diagnostics != nil {
			fmt.Fprintln(diagnostics, "Embedded reference is not consistently using the same Content-Id.\nReported figures for reference will be invalid.")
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
	return CRAMSizeWithOptions(src, out, CRAMSizeOptions{Verbose: verbose, Encodings: encodings})
}

// CRAMSizeOptions selects the report layout and HTS diagnostics.
type CRAMSizeOptions struct {
	Verbose, Encodings bool
	Verbosity          int
	Diagnostics        io.Writer
}

var (
	// ErrCRAMSizeUnrecognized indicates there is no sequence header to report.
	ErrCRAMSizeUnrecognized = errors.New("unrecognized input")
	// ErrCRAMSizeNotCRAM indicates sequence input in a different format.
	ErrCRAMSizeNotCRAM = errors.New("input is not a CRAM file")
	// ErrCRAMSizeHeader indicates a CRAM file with a corrupt initial header.
	ErrCRAMSizeHeader = errors.New("invalid CRAM header")
)

// CRAMSizeWithOptions includes completed blocks in a partial report when a
// subsequent block fails. A missing end marker alone is a warning.
func CRAMSizeWithOptions(src io.Reader, out io.Writer, opts CRAMSizeOptions) error {
	br := bufio.NewReader(src)
	head, _ := br.Peek(6)
	if !bytes.HasPrefix(head, []byte("CRAM")) {
		if bytes.HasPrefix(head, []byte{31, 139}) {
			z, err := gzip.NewReader(br)
			if err != nil {
				return ErrCRAMSizeUnrecognized
			}
			defer z.Close()
			br = bufio.NewReader(z)
		}
		prefix, _ := br.Peek(1024)
		if bytes.HasPrefix(prefix, []byte("BAM\x01")) || quickcheckTextKind(prefix) != "" {
			return ErrCRAMSizeNotCRAM
		}
		return ErrCRAMSizeUnrecognized
	}
	var count cramByteCounter
	r, err := cram.NewReader(io.TeeReader(br, &count))
	if err != nil {
		return fmt.Errorf("%w: %w", ErrCRAMSizeHeader, err)
	}
	defer r.Close()
	if _, err = r.ReadSAMHeader(); err != nil {
		return fmt.Errorf("%w: %w", ErrCRAMSizeHeader, err)
	}
	s := cramStats{methods: make(map[int]map[int]*methodSize), series: make(map[int][]string), embedded: -1}
	w := bufio.NewWriter(out)
	var enc io.Writer
	if opts.Encodings {
		enc = w
	}
	for {
		c, e := r.NextForSize()
		if e == io.EOF {
			break
		}
		if c != nil && len(c.Blocks) > 0 {
			if addErr := s.add(c, enc, opts.Diagnostics); e == nil {
				e = addErr
			}
		}
		if e != nil {
			if s.containers > 0 {
				s.report(w, opts.Verbose)
			}
			return errors.Join(e, w.Flush())
		}
	}
	if r.MissingEOF() && opts.Diagnostics != nil && (opts.Verbosity >= 3 || opts.Verbosity < 0) {
		fmt.Fprintln(opts.Diagnostics, "[W::hts_close] EOF marker is absent. The input is probably truncated")
	}
	if s.containers == 0 {
		return errors.New("cram-size: no data containers")
	}
	total := s.report(w, opts.Verbose)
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
