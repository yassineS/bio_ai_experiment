package samtools

import (
	"bufio"
	"fmt"
	"io"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// Consecutive sites on the same strand are alternate boundaries. As in
// samtools, the statistics use 1-based inner coordinates, while the
// endpoint lookup is keyed by 0-based read coordinates.
func (ref *ampRef) group(sites []primerSite, o AmpliconStatsOptions) error {
	ref.starts = make(map[int]int)
	ref.ends = make(map[int]int)
	for i, s := range sites {
		if i == 0 && s.reverse {
			return fmt.Errorf("%s: expected a forward primer first", ref.name)
		}
		if !s.reverse && (i == 0 || sites[i-1].reverse) {
			ref.regions = append(ref.regions, ampRegion{minLeft: s.end + 1})
			if len(ref.regions) >= o.MaxAmp {
				return fmt.Errorf("%s: too many amplicons", ref.name)
			}
		}
		n := len(ref.regions) - 1
		a := &ref.regions[n]
		endpoint, lookup := s.end, ref.starts
		if s.reverse {
			endpoint, lookup = s.start, ref.ends
			if len(a.right) == 0 {
				a.minRight = s.start - 1
			}
			a.right = append(a.right, s)
			a.minRight = min(a.minRight, s.start-1)
			a.maxRight = max(a.maxRight, s.start-1)
			if a.maxRight-a.minLeft+1 >= o.MaxLen {
				return fmt.Errorf("%s: amplicon %d exceeds maximum length", ref.name, n+1)
			}
		} else {
			a.left = append(a.left, s)
			a.minLeft = min(a.minLeft, s.end+1)
			a.maxLeft = max(a.maxLeft, s.end+1)
		}
		if len(a.left) > 4 || len(a.right) > 4 {
			return fmt.Errorf("%s: too many primers per amplicon", ref.name)
		}
		for p := max(1, endpoint-o.Margin); p <= min(ref.length, endpoint+o.Margin); p++ {
			lookup[p-1] = n
		}
	}
	for i, a := range ref.regions {
		if len(a.right) == 0 || a.minRight < a.maxLeft {
			return fmt.Errorf("%s: missing or invalid reverse boundary for amplicon %d", ref.name, i+1)
		}
	}
	return nil
}

func statsReferences(h *sam.Header, bed primerBED, o AmpliconStatsOptions) ([]*ampRef, error) {
	var refs []*ampRef
	offset := 0
	for i, sq := range h.Refs {
		sites := bed.sites[sq.Name]
		if len(sites) == 0 {
			continue
		}
		ref := &ampRef{tid: i, nref: len(h.Refs), name: sq.Name, length: int(sq.Length), first: offset}
		if err := ref.group(sites, o); err != nil {
			return nil, err
		}
		refs = append(refs, ref)
		offset += len(ref.regions)
	}
	if len(refs) == 0 {
		return nil, fmt.Errorf("no BED references found in alignment header")
	}
	return refs, nil
}

func statsPreamble(w io.Writer, o AmpliconStatsOptions, refs []*ampRef, n int) {
	fmt.Fprintf(w, "# Summary statistics, used for scaling the plots.\nSS\tSamtools version: %s\nSS\tCommand line: %s\nSS\tNumber of files:\t%d\n", o.Version, o.Invocation, n)
	for _, r := range refs {
		id := ""
		if !o.SingleRef {
			id = r.name + "\t"
		}
		fmt.Fprintf(w, "SS\tNumber of amplicons:\t%s%d\nSS\tReference length:\t%s%d\n", id, len(r.regions), id, r.length)
	}
	fmt.Fprintln(w, "SS\tEnd of summary")
	if refs[0].tid == 0 {
		fmt.Fprint(w, "# Amplicon locations from BED file.\n# LEFT/RIGHT are <start>-<end> format and comma-separated for alt-primers.\n#\n# AMPLICON\t")
		if !o.SingleRef {
			fmt.Fprint(w, "REF\t")
		}
		fmt.Fprintln(w, "NUMBER\tLEFT\tRIGHT")
	}
	for _, r := range refs {
		for i, a := range r.regions {
			fmt.Fprint(w, "AMPLICON\t")
			if !o.SingleRef {
				fmt.Fprintf(w, "%s\t", r.name)
			}
			fmt.Fprint(w, r.first+i+1)
			for _, sites := range [][]primerSite{a.left, a.right} {
				sep := "\t"
				for _, p := range sites {
					fmt.Fprintf(w, "%s%d-%d", sep, p.start+1, p.end)
					sep = ","
				}
			}
			fmt.Fprintln(w)
		}
	}
}

func ampSampleName(h *sam.Header, path string, useSM bool) string {
	if useSM {
		for _, l := range h.Lines {
			if l.Tag == "RG" {
				if s, ok := l.Get("SM"); ok {
					return s
				}
				break
			}
		}
	}
	base := filepath.Base(path)
	switch ext := filepath.Ext(base); ext {
	case ".sam", ".bam", ".cram":
		return strings.TrimSuffix(base, ext)
	}
	return base
}

func readAmpSample(rd alnio.Reader, stats []*ampStats, o AmpliconStatsOptions) error {
	h := rd.Header()
	byName := make(map[string]*ampStats)
	for _, s := range stats {
		r := s.ref
		if len(h.Refs) != r.nref || h.Refs[r.tid].Name != r.name || int(h.Refs[r.tid].Length) != r.length {
			return fmt.Errorf("inconsistent SAM headers across input files")
		}
		byName[r.name] = s
	}
	for {
		rec, err := rd.Read()
		if err == io.EOF {
			return nil
		}
		if err != nil {
			return err
		}
		if s := byName[rec.RName]; s != nil {
			s.addRecord(rec, o)
		}
	}
}

// AmpliconStats writes per-file and combined statistics for the supplied intervals.
func AmpliconStats(bed string, inputs []string, o AmpliconStatsOptions, w io.Writer) error {
	if len(inputs) == 0 {
		return fmt.Errorf("missing alignment input")
	}
	b, err := readPrimerBED(bed, true)
	if err != nil {
		return err
	}
	if o.SingleRef && len(b.names) > 1 {
		return fmt.Errorf("single-ref mode requires one BED reference")
	}
	out := bufio.NewWriter(w)
	var refs []*ampRef
	var local, combined []*ampStats
	for i, path := range inputs {
		rd, err := alnio.OpenReaderThreaded(path, o.Reference, o.Threads)
		if err != nil {
			return err
		}
		if o.Reference == "" {
			if err := attachLocalReference(rd); err != nil {
				rd.Close()
				return err
			}
		}
		if i == 0 {
			refs, err = statsReferences(rd.Header(), b, o)
			if err != nil {
				rd.Close()
				return err
			}
			statsPreamble(out, o, refs, len(inputs))
			local = make([]*ampStats, len(refs))
			for _, ref := range refs {
				combined = append(combined, newAmpStats(ref, o))
			}
		}
		for j, ref := range refs {
			s := newAmpStats(ref, o)
			s.reuseAmpCoordOrder(local[j])
			local[j] = s
		}
		name := ampSampleName(rd.Header(), path, o.SampleName)
		err = readAmpSample(rd, local, o)
		closeErr := rd.Close()
		if err != nil {
			return err
		}
		if closeErr != nil {
			return closeErr
		}
		if err := reportAmpStats(out, o, name, false, len(inputs), local); err != nil {
			return err
		}
		matched := 0
		for _, s := range local {
			matched += s.total - s.filtered - s.failed
		}
		for j, s := range local {
			combined[j].merge(s, matched)
		}
	}
	if err := reportAmpStats(out, o, "COMBINED", true, len(inputs), combined); err != nil {
		return err
	}
	return out.Flush()
}
