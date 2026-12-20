package samtools

import (
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"slices"
	"sort"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// AmpliconClipOptions selects clipping, filtering and report destinations.
type AmpliconClipOptions struct {
	AlignmentOutput
	Filter                                                           *string
	RequiredFields                                                   *int
	DisableMDNM, IgnoreMD5                                           bool
	BED, Stats, Rejects, Counts, Invocation                          string
	Hard, Both, Strand, Clipped, Fail, NoExcluded, Original, KeepTag bool
	Tolerance, FilterLen, FailLen, UnmapLen                          int
}

type clipReport struct{ total, left, right, both, missed, excluded, filtered, failed int }

// Search by end coordinate. The longest possible interval bounds the scan
// even when many primers are on the same reference.
func (o AmpliconClipOptions) match(s []primerSite, pos, longest int, right bool) int {
	size, idx := 0, -1
	i := sort.Search(len(s), func(i int) bool { return s[i].end >= pos-o.Tolerance })
	for ; i < len(s) && s[i].end <= pos+longest+o.Tolerance; i++ {
		p := s[i]
		if o.Strand && p.reverse != right {
			continue
		}
		n := p.end - pos
		if right {
			n = pos - p.start
			if pos > p.end+o.Tolerance {
				continue
			}
		} else if pos < p.start-o.Tolerance {
			continue
		}
		if n > size {
			size, idx = n, i
		}
	}
	if idx >= 0 {
		s[idx].count++
	}
	return size
}

func clipOriginal(r *sam.Record) string {
	a, _ := r.GetAux("OA")
	old, _ := a.String()
	strand := "+"
	if r.Flag&sam.FlagReverse != 0 {
		strand = "-"
	}
	// Preserve the 1.25 OA representation, including the missing NM separator.
	prefix := fmt.Sprintf("%s%s,%d,%s,%s", old, r.QName, r.Pos, strand, r.Cigar.String())
	if nm, ok := r.GetAux("NM"); ok {
		n, _ := nm.Int()
		return fmt.Sprintf("%s,%d,%d;", prefix, r.MapQ, n)
	}
	return fmt.Sprintf("%s%d,;", prefix, r.MapQ)
}

func (o AmpliconClipOptions) clipRecord(r *sam.Record, sites []primerSite, longest int, c *clipReport) (bool, error) {
	c.total++
	if len(sites) == 0 || r.Flag&(sam.FlagQCFail|sam.FlagUnmapped) != 0 {
		c.excluded++
		return o.NoExcluded, nil
	}
	var oa string
	reverse := r.Flag&sam.FlagReverse != 0
	left, right := 0, 0
	if o.Both || !reverse {
		left = o.match(sites, int(r.Pos)-1, longest, false)
		if left > 0 {
			if o.Original {
				oa = clipOriginal(r)
			}
			if err := trimAmplicon(r, left, true, o.Hard); err != nil {
				return false, err
			}
			c.left++
		}
	}
	if o.Both || reverse {
		right = o.match(sites, int(r.Pos)-1+max(1, r.Cigar.ReferenceLength()), longest, true)
		if right > 0 {
			if o.Original && left == 0 {
				oa = clipOriginal(r)
			}
			if err := trimAmplicon(r, right, false, o.Hard); err != nil {
				return false, err
			}
			c.right++
		}
	}
	missed := left+right == 0
	if missed {
		c.missed++
		if o.Fail {
			r.Flag |= sam.FlagQCFail
		}
	} else {
		if left > 0 && right > 0 {
			c.both++
		}
		r.MaterialiseAux()
		if o.Original {
			setAuxString(r, "OA", oa)
		}
		if !o.KeepTag {
			r.Aux = slices.DeleteFunc(r.Aux, func(a sam.Aux) bool { return a.Tag == "NM" || a.Tag == "MD" })
		}
		r.InvalidateAuxIndex()
	}
	active := 0
	for _, op := range r.Cigar {
		switch op.Op() {
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch, sam.CigarInsertion:
			active += int(op.Length())
		}
	}
	if active <= o.FailLen {
		r.Flag |= sam.FlagQCFail
	}
	if active <= o.UnmapLen {
		r.Flag |= sam.FlagUnmapped
		r.MapQ = 0
		r.Cigar = nil
	}
	if r.IsQCFail() {
		c.failed++
	}
	return active <= o.FilterLen || o.Clipped && missed, nil
}

func (o AmpliconClipOptions) report(c clipReport, bed primerBED) error {
	stats := fmt.Sprintf("COMMAND: %s\nTOTAL READS: %d\nTOTAL CLIPPED: %d\nFORWARD CLIPPED: %d\nREVERSE CLIPPED: %d\nBOTH CLIPPED: %d\nNOT CLIPPED: %d\nEXCLUDED: %d\nFILTERED: %d\nFAILED: %d\nWRITTEN: %d\n", o.Invocation, c.total, c.left+c.right, c.left, c.right, c.both, c.missed, c.excluded, c.filtered, c.failed, c.total-c.filtered)
	if o.Stats == "" {
		if _, err := io.WriteString(os.Stderr, stats); err != nil {
			return err
		}
	} else if err := os.WriteFile(o.Stats, []byte(stats), 0666); err != nil {
		return err
	}
	if o.Counts == "" {
		return nil
	}
	var b strings.Builder
	b.WriteString("#CHR\tLEFT\tRIGHT\tNAME\tSCORE\tSTRAND\tNUM_CLIPPED\n")
	for _, name := range bed.names {
		for _, p := range bed.sites[name] {
			if p.name == "" {
				p.name = "(null)"
			}
			if p.score == "" {
				p.score = "(null)"
			}
			strand := "."
			if o.Strand {
				strand = "+"
				if p.reverse {
					strand = "-"
				}
			}
			fmt.Fprintf(&b, "%s\t%d\t%d\t%s\t%s\t%s\t%d\n", name, p.start, p.end, p.name, p.score, strand, p.count)
		}
	}
	return os.WriteFile(o.Counts, []byte(b.String()), 0666)
}

// ErrAmpliconClipBED identifies a failure to load the clipping intervals.
var ErrAmpliconClipBED = errors.New("unable to load bed file")

// ErrAmpliconClipFilter identifies an invalid alignment filter.
var ErrAmpliconClipFilter = errors.New("ampliconclip: invalid filter")

// AmpliconClip trims alignments at BED intervals and counts affected reads.
func AmpliconClip(input string, o AmpliconClipOptions) error {
	bed, err := readPrimerBED(o.BED, o.Strand)
	if err != nil {
		return fmt.Errorf("%w: %w", ErrAmpliconClipBED, err)
	}
	longest := make(map[string]int)
	for name, sites := range bed.sites {
		sort.SliceStable(sites, func(i, j int) bool { return sites[i].end < sites[j].end })
		for _, p := range sites {
			longest[name] = max(longest[name], p.end-p.start)
		}
	}
	rd, err := alnio.OpenReaderThreaded(input, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer rd.Close()
	if o.Reference == "" {
		if err := attachLocalReference(rd); err != nil {
			return err
		}
	}
	if cr, ok := rd.(interface {
		SetRequiredFields(int) error
		SetIgnoreMD5(bool)
		DisableMDNM()
	}); ok {
		if o.RequiredFields != nil {
			if err := cr.SetRequiredFields(*o.RequiredFields); err != nil {
				return err
			}
		}
		if o.DisableMDNM {
			cr.DisableMDNM()
		}
		if o.IgnoreMD5 {
			cr.SetIgnoreMD5(true)
		}
	}
	h := rd.Header()
	for _, line := range h.Lines {
		if line.Tag == "HD" {
			for i, f := range line.Fields {
				if f.Tag == "SO" && f.Value == "coordinate" {
					line.Fields[i].Value = "unknown"
				}
			}
		}
	}
	o.addProgram(h)
	var c clipReport
	process := func(w, reject sam.Writer) error {
		var keep func(*sam.Record) (bool, error)
		for {
			r, err := rd.Read()
			if err == io.EOF {
				return nil
			}
			if err != nil {
				return err
			}
			// The input filter runs before clipping, including before totals
			// and routing to the rejected-read output.
			if o.Filter != nil {
				if keep == nil {
					keep, err = compileRecordFilter(*o.Filter, h)
					if err != nil {
						return fmt.Errorf("%w: %w", ErrAmpliconClipFilter, err)
					}
				}
				pass, err := keep(r)
				if err != nil {
					return fmt.Errorf("%w: %w", ErrAmpliconClipFilter, err)
				}
				if !pass {
					continue
				}
			}
			drop, err := o.clipRecord(r, bed.sites[r.RName], longest[r.RName], &c)
			if err != nil {
				return err
			}
			dst := w
			if drop {
				c.filtered++
				dst = reject
			}
			if dst != nil {
				if err := dst.Write(r); err != nil {
					return err
				}
			}
		}
	}
	destination := func(path string) AlignmentOutput {
		out := o.AlignmentOutput
		out.Path = path
		if out.Format == "" {
			switch strings.ToLower(filepath.Ext(path)) {
			case ".sam", ".cram", ".bam":
			default:
				out.Format = "bam"
			}
		}
		return out
	}
	err = destination(o.Path).withDestination(func(main alignmentDestination) error {
		if o.Rejects == "" {
			return main.write(h, func(w sam.Writer) error { return process(w, nil) })
		}
		return destination(o.Rejects).withDestination(func(other alignmentDestination) error {
			return main.write(h, func(w sam.Writer) error {
				return other.write(h, func(reject sam.Writer) error { return process(w, reject) })
			})
		})
	})
	if err != nil {
		return err
	}
	return o.report(c, bed)
}
