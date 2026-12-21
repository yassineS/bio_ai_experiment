package samtools

import (
	"fmt"
	"regexp"
	"strconv"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

type markdupRules struct {
	MarkdupOptions
	umi, coords *regexp.Regexp
}

func newMarkdupRules(o MarkdupOptions) (markdupRules, error) {
	r := markdupRules{MarkdupOptions: o}
	if o.BarcodeName && o.BarcodeRegex == "" {
		o.BarcodeRegex = "[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)"
	}
	if o.BarcodeTag != "" && (o.BarcodeRegex != "" || len(o.BarcodeTag) != 2) {
		return r, fmt.Errorf("specify one two-letter barcode tag or a name pattern")
	}
	if o.MoveUMI && o.BarcodeRegex == "" {
		return r, fmt.Errorf("--move-umi-to-tag requires --barcode-name or --barcode-rgx")
	}
	if r.UMISeparator == "" {
		r.UMISeparator = ":"
	}
	if r.CoordsOrder == "" {
		r.CoordsOrder = "txy"
	}
	var err error
	if o.BarcodeRegex != "" {
		r.umi, err = regexp.CompilePOSIX(o.BarcodeRegex)
		if err != nil {
			return r, err
		}
	}
	if o.ReadCoords != "" {
		switch r.CoordsOrder {
		case "xy", "yx", "xyt", "yxt", "txy", "tyx", "xty", "ytx":
		default:
			return r, fmt.Errorf("invalid coordinate order %q", r.CoordsOrder)
		}
		r.coords, err = regexp.CompilePOSIX(o.ReadCoords)
	}
	return r, err
}

func (r markdupRules) barcode(rec *sam.Record) string {
	if r.BarcodeTag != "" {
		if a, ok := rec.GetAux(r.BarcodeTag); ok {
			v, _ := a.String()
			return v
		}
	}
	if r.umi != nil {
		if match := r.umi.FindStringSubmatch(rec.QName); len(match) > 1 {
			return match[1]
		}
	}
	return ""
}

func (r markdupRules) move(rec *sam.Record) {
	name := rec.QName
	m := r.umi.FindStringSubmatchIndex(name)
	if len(m) < 4 || m[2] < 0 {
		return
	}
	a, b := m[2], m[3]
	setAuxStringMD(rec, "RX", name[a:b])
	if a > 0 && name[a-1] == r.UMISeparator[0] {
		a--
	} else if b < len(name) && name[b] == r.UMISeparator[0] {
		b++
	}
	rec.QName = name[:a] + name[b:]
}

func (r markdupRules) optical(a, b string) bool {
	if r.MaxDist <= 0 {
		return false
	}
	if r.coords == nil {
		return opticalDuplicate(a, b, r.MaxDist)
	}
	x, y := r.coords.FindStringSubmatch(a), r.coords.FindStringSubmatch(b)
	if len(x) <= len(r.CoordsOrder) || len(y) <= len(r.CoordsOrder) {
		return false
	}
	for i, key := range r.CoordsOrder {
		if key == 't' {
			if x[i+1] != y[i+1] {
				return false
			}
			continue
		}
		u, e := strconv.Atoi(x[i+1])
		v, f := strconv.Atoi(y[i+1])
		if e != nil || f != nil || u-v > r.MaxDist || v-u > r.MaxDist {
			return false
		}
	}
	return true
}

// resolve follows displaced winners to their final representative, then
// checks neighbouring duplicates that are far from the original tile point.
func (r markdupRules) resolve(losses map[int]*markdupEntry) {
	clusters := map[int][]*markdupEntry{}
	for _, e := range losses {
		if !r.NoMultiDup && (r.AddTag || r.MaxDist > 0) {
			for e.parent.parent != nil {
				e.parent = e.parent.parent
			}
		}
		if r.MaxDist <= 0 {
			continue
		}
		e.optical = r.optical(e.parent.qname, e.qname)
		if r.NoMultiDup {
			continue
		}
		id := e.parent.id
		for _, other := range clusters[id] {
			if !r.optical(other.qname, e.qname) {
				continue
			}
			if (e.paired && !other.paired) || (e.paired == other.paired && betterPair(e, other)) {
				other.optical = true
			} else {
				e.optical = true
			}
		}
		clusters[id] = append(clusters[id], e)
	}
}

type markdupGroups struct {
	ids     map[string]int32
	names   []string
	results []MarkdupResult
}

func newMarkdupGroups(h *sam.Header, enabled bool) markdupGroups {
	var g markdupGroups
	if !enabled {
		return g
	}
	g.ids = map[string]int32{}
	g.names = []string{"ungrouped"}
	for _, rg := range h.ReadGroups {
		g.ids[rg.ID] = int32(len(g.names))
		g.names = append(g.names, rg.ID)
	}
	g.results = make([]MarkdupResult, len(g.names))
	return g
}
func (g markdupGroups) id(rec *sam.Record) int32 {
	if len(g.ids) > 0 {
		if a, ok := rec.GetAux("RG"); ok {
			v, _ := a.String()
			return g.ids[v]
		}
	}
	return 0
}
func (g markdupGroups) record(rec *sam.Record, e *markdupEntry, np, drop bool, o MarkdupOptions) {
	s := &g.results[g.id(rec)]
	s.Reading++
	if !drop {
		s.Writing++
	}
	if primaryEligible(rec, o) {
		s.Examined++
		if hasMate(rec) {
			s.Paired++
		} else {
			s.Single++
		}
	} else {
		s.Excluded++
	}
	if e != nil {
		s.addLoss(e, np)
	}
}
