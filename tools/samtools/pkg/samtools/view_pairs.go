package samtools

import (
	"fmt"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"io"
)

type viewPairs struct {
	collecting bool
	targets    []string
	names      map[string]struct{}
	original   func(*sam.Record) bool
	bed        func(*sam.Record) bool
}

// viewFetchPairs first collects names passing selection in the original
// intervals. The second pass visits each alignment once in file order.
func viewFetchPairs(path string, out io.Writer, o ViewOptions, warn io.Writer) (int, error) {
	if path == "" || path == "-" || len(o.Regions) == 0 && o.BedPath == "" {
		return 0, fmt.Errorf("fetch-pairs requires a file and regions or BED targets")
	}
	p := &viewPairs{collecting: true, targets: o.Regions, names: make(map[string]struct{})}
	o.FetchPairs = false
	o.MultiRegion = true
	o.pairs = p
	first := o
	first.Count = true
	first.RejectPath, first.CountsPath = "", ""
	first.Unmap = false
	if _, err := ViewFile(path, io.Discard, first, warn); err != nil {
		return 0, err
	}
	p.collecting = false
	o.Regions = nil
	o.BedPath = ""
	return ViewFile(path, out, o, warn)
}

func (p *viewPairs) prepare(h *sam.Header, bedPath string) error {
	resolved, _, err := region.ResolveRegions(p.targets, h.RefIndex)
	if err != nil {
		return err
	}
	p.original = buildRegionFilter(resolved, h)
	p.bed, err = loadBedFilter(bedPath)
	return err
}

func (p *viewPairs) includes(r *sam.Record) bool {
	if (p.original != nil && p.original(r)) || (p.bed != nil && p.bed(r)) {
		return true
	}
	_, ok := p.names[r.QName]
	return ok
}
