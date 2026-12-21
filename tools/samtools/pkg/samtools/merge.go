package samtools

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"slices"
	"strings"
	"time"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bed"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// MergeOptions configures Merge. Defaults to coordinate-sorted input
// (the upstream default); set ByName to merge name-sorted inputs.
type MergeOptions struct {
	Input                                           AlignmentInput
	Output                                          AlignmentOutput
	AttachRG, TemplateCoordinate, WriteIndex, Force bool
	Tag, Bed                                        string
	Indexes                                         []string
	// ByName selects query-name order, lexicographic by default (-N).
	ByName bool
	// ByNameNatural selects numeric-aware query-name order (-n).
	ByNameNatural bool
	// HeaderOverride is a path to a SAM header text file; mirrors `-h FILE`.
	HeaderOverride string
	// ForceRGLine, when non-empty, is added to the merged @RG table and
	// applied to every record. The CLI uses AttachRG for filename-based IDs.
	ForceRGLine string
	// CompressLevel picks the BGZF deflate level for the output. -1 keeps
	// the bgzip default.
	CompressLevel int
	// CombineRG (-c) combines @RG records with colliding IDs into one. When
	// false (the upstream default) a colliding @RG ID is renamed to a distinct
	// "<id>-<8 hex>" form and the records carrying it are retagged. Mirrors
	// samtools merge -c.
	CombineRG bool
	// CombinePG (-p) combines @PG records with colliding IDs. When false (the
	// upstream default) colliding @PG IDs are kept distinct. Mirrors -p.
	CombinePG bool
	// RandomSeed seeds the drand48-compatible PRNG used to disambiguate
	// colliding @RG IDs (samtools merge -s SEED). Used only when SeedSet is
	// true; otherwise the PRNG is seeded from the wall clock, matching
	// upstream's time(NULL) default (and so non-reproducible by design).
	RandomSeed int64
	// SeedSet reports whether RandomSeed was given explicitly (-s).
	SeedSet bool
	// Region (-R STR) restricts the merge to reads overlapping the given
	// region specifier (e.g. "chr20:1-2000000"). When non-empty, every input
	// is region-queried through its sibling index (.bai/.csi) and only the
	// overlapping reads are fed into the merge; when empty the whole files are
	// merged. Honoured only on the file-path entry point (MergeFiles), which
	// can locate each input's index; the in-memory Merge entry point ignores it.
	Region string
	// Threads controls parallel input decoding.
	Threads int
}

// rand48 is a drand48-compatible 48-bit linear congruential generator,
// byte-identical to glibc's lrand48 (and thus htslib's hts_lrand48). samtools
// merge uses it to append a random suffix to colliding @RG IDs, so reproducing
// its stream lets the renamed IDs match upstream exactly under a fixed -s seed.
type rand48 struct{ state uint64 }

const (
	rand48Mult = 0x5DEECE66D
	rand48Add  = 0xB
	rand48Mask = (uint64(1) << 48) - 1
)

// newRand48 seeds the generator as POSIX srand48 does: the 48-bit state is
// (seed<<16) | 0x330E.
func newRand48(seed int64) *rand48 {
	return &rand48{state: ((uint64(seed) << 16) | 0x330E) & rand48Mask}
}

// lrand48 returns the next non-negative 31-bit value, mirroring lrand48().
func (r *rand48) lrand48() uint64 {
	r.state = (rand48Mult*r.state + rand48Add) & rand48Mask
	return r.state >> 17
}

// genUniqueID appends a random "-%08X" suffix to prefix until the result is not
// already in existing, mirroring samtools' gen_unique_id with
// always_add_suffix=true (the colliding-ID path).
func genUniqueID(prefix string, existing map[string]bool, rng *rand48) string {
	for {
		id := fmt.Sprintf("%s-%08X", prefix, rng.lrand48())
		if !existing[id] {
			return id
		}
	}
}

// Merge does a streaming k-way merge of inputs into out. Inputs must
// already be sorted in the same order (coordinate by default, by-name
// when ByName is set). The output header is built from the union of
// every input's @SQ table (in first-input order; subsequent inputs must
// match) and every input's @RG and @PG records.
func Merge(inputs []io.Reader, out io.Writer, opts MergeOptions) error {
	if len(inputs) == 0 {
		return errors.New("samtools merge: no input files")
	}

	readers := make([]sam.Reader, len(inputs))
	for i, in := range inputs {
		rd, err := sam.NewBAMReader(in)
		if err != nil {
			return err
		}
		readers[i] = rd
	}
	return mergeAlignments(readers, nil, opts, alignmentDestination{format: "bam", dst: out, level: -1, threads: opts.Threads}.write)
}

type mergeSource struct {
	sam.Reader
	rg, pg     map[string]string
	filenameRG string
	template   bool
}

func (s *mergeSource) Read() (*sam.Record, error) {
	r, e := s.Reader.Read()
	if e != nil {
		return nil, e
	}
	if s.template {
		for _, key := range []string{"MC", "MI", "CB"} {
			a, found := r.GetAux(key)
			if key == "MC" && r.Flag&(sam.FlagPaired|sam.FlagMateUnmapped) != sam.FlagPaired {
				continue
			}
			if !found && key != "MC" {
				continue
			}
			if _, ok := a.String(); !ok {
				return nil, fmt.Errorf("missing or invalid %s tag on %s", key, r.QName)
			}
		}
	}
	bamTranslateAux(r, s.rg, s.pg)
	return r, nil
}

func mergeAlignments(readers []sam.Reader, paths []string, opts MergeOptions, write func(*sam.Header, func(sam.Writer) error) error) error {
	hdr, sources, err := mergedHeader(readers, paths, opts)
	if err != nil {
		return err
	}
	forcedRGID := ""
	if opts.ForceRGLine != "" {
		rg, e := parseRGLine(opts.ForceRGLine)
		if e != nil {
			return e
		}
		forcedRGID = rg.ID
		if findRG(hdr, rg.ID) < 0 {
			hdr.ReadGroups = append(hdr.ReadGroups, rg)
			hdr.Lines = append(hdr.Lines, sam.HeaderLine{Tag: "RG", Fields: append([]sam.HeaderField{{Tag: "ID", Value: rg.ID}}, rg.Extra...)})
			hdr.Lines = regroupMergedHeaderLines(hdr.Lines)
		}
	}
	opts.Output.addProgram(hdr)
	refs := make(map[string]int, len(hdr.Refs))
	for i, r := range hdr.Refs {
		refs[r.Name] = i
	}
	less := func(a, b *sam.Record) bool {
		if opts.Tag != "" {
			if c := auxTagCmp(a, b, opts.Tag); c != 0 {
				return c < 0
			}
		}
		if opts.ByName || opts.ByNameNatural {
			return nameLess(a, b, opts.ByNameNatural)
		}
		return coordLess(a, b, refs)
	}
	if opts.TemplateCoordinate {
		less = mergeTemplateLess(hdr, refs)
	}
	it := newMergeIterator(sources, less)
	mi, ok := it.(*mergeIterator)
	if !ok {
		_, e := it.Next()
		return e
	}
	return write(hdr, func(w sam.Writer) error {
		for {
			rec, src, e := mi.nextWithSrc()
			if e == io.EOF {
				return nil
			}
			if e != nil {
				return e
			}
			id := sources[src].filenameRG
			if forcedRGID != "" {
				id = forcedRGID
			}
			if id != "" {
				setRecordRG(rec, id, AddReplaceRGOverwriteAll)
			}
			if e = w.Write(rec); e != nil {
				return e
			}
		}
	})
}

// mergedHeader allocates collision suffixes in input order, RG before PG.
// A supplied header participates in the union before all alignment files.
func mergedHeader(readers []sam.Reader, paths []string, o MergeOptions) (*sam.Header, []*mergeSource, error) {
	if o.AttachRG && len(paths) != len(readers) {
		return nil, nil, errors.New("filename read groups require path inputs")
	}
	seed := o.RandomSeed
	if !o.SeedSet {
		seed = time.Now().Unix()
	}
	rng := newRand48(seed)
	seen := map[string]map[string]bool{"RG": {}, "PG": {}}
	refs := map[string]int{}
	var merged sam.Header
	haveHD, unsorted := false, false
	var sources []*mergeSource
	for i := -1; i < len(readers); i++ {
		s := &mergeSource{rg: map[string]string{}, pg: map[string]string{}, template: o.TemplateCoordinate}
		var h *sam.Header
		if i < 0 {
			if o.HeaderOverride == "" {
				continue
			}
			rd, err := (AlignmentInput{}).open(o.HeaderOverride, o.Output.Reference, 0)
			if err != nil {
				return nil, nil, err
			}
			h = rd.Header()
			rd.Close()
		} else {
			s.Reader = readers[i]
			h = s.Header()
			sources = append(sources, s)
			if o.AttachRG {
				name := filepath.Base(paths[i])
				for _, ext := range []string{".bam", ".sam", ".cram"} {
					name = strings.TrimSuffix(name, ext)
				}
				s.filenameRG = name
			}
		}
		last := -1
		for _, l := range h.Lines {
			switch l.Tag {
			case "HD":
				if haveHD {
					continue
				}
				haveHD = true
			case "SQ":
				name, _ := l.Get("SN")
				if pos, ok := refs[name]; ok {
					if pos <= last {
						unsorted = true
					}
					last = pos
					continue
				}
				last = len(refs)
				refs[name] = last
			case "CO":
			default:
				continue
			}
			merged.Lines = append(merged.Lines, l)
		}
		var extra []sam.HeaderLine
		for _, kind := range []string{"RG", "PG"} {
			tr, combine := s.rg, o.CombineRG
			if kind == "PG" {
				tr, combine = s.pg, o.CombinePG
			}
			lines := h.Lines
			if kind == "RG" && s.filenameRG != "" && len(h.ReadGroups) == 0 {
				lines = []sam.HeaderLine{{Tag: "RG", Fields: []sam.HeaderField{{Tag: "ID", Value: s.filenameRG}}}}
			}
			for _, l := range lines {
				if l.Tag != kind {
					continue
				}
				old, _ := l.Get("ID")
				id := old
				if kind == "RG" && s.filenameRG != "" {
					id = s.filenameRG
					if len(tr) > 0 {
						tr[old] = id
						continue
					}
				}
				if seen[kind][id] {
					if kind == "RG" && s.filenameRG != "" {
						// A repeated filename gets a synthetic ID-only header line.
						l.Fields = []sam.HeaderField{{Tag: "ID", Value: id}}
					} else if combine {
						tr[old] = id
						continue
					}
					id = genUniqueID(id, seen[kind], rng)
				}
				tr[old] = id
				seen[kind][id] = true
				l.Fields = slices.Clone(l.Fields)
				for j, f := range l.Fields {
					if f.Tag == "ID" {
						l.Fields[j].Value = id
					}
				}
				extra = append(extra, l)
			}
		}
		for _, l := range extra {
			for j, f := range l.Fields {
				if f.Tag == "PP" || f.Tag == "PG" {
					if id, ok := s.pg[f.Value]; ok {
						l.Fields[j].Value = id
					}
				}
			}
			merged.Lines = append(merged.Lines, l)
		}
	}
	merged.Lines = regroupMergedHeaderLines(merged.Lines)
	if unsorted && haveHD && !o.ByName && !o.ByNameNatural && !o.TemplateCoordinate && o.Tag == "" {
		l := &merged.Lines[0]
		l.Fields = slices.DeleteFunc(slices.Clone(l.Fields), func(f sam.HeaderField) bool { return f.Tag == "SS" || f.Tag == "GO" })
		found := false
		for j, f := range l.Fields {
			if f.Tag == "SO" {
				found = true
				l.Fields[j].Value = "unsorted"
			}
		}
		if !found {
			l.Fields = append(l.Fields, sam.HeaderField{Tag: "SO", Value: "unsorted"})
		}
	}
	hdr, err := sam.ParseHeaderText(merged.Text())
	if err == nil && o.Region != "" {
		resolved, _, e := region.ResolveRegions([]string{o.Region}, hdr.RefIndex)
		if e != nil || len(resolved) == 0 {
			return nil, nil, fmt.Errorf("badly formatted region or unknown reference name: %q", o.Region)
		}
	}
	return hdr, sources, err
}

// regroupMergedHeaderLines reorders a merged header's lines into upstream
// samtools' emission order: @HD, then every @SQ, then every @RG, then every
// @PG, then every @CO, with any other line types kept after those groups.
// Upstream's finish_merged_header (bam_sort.c) always appends the accumulated
// @RG block (out_rg), then the @PG block (out_pg), then the @CO block (out_co)
// after the @HD/@SQ skeleton; our union path appended later inputs' renamed @RG
// and @PG lines to input 0's already-interleaved header, so a renamed @RG could
// follow input 0's @PG. This regroup restores the grouped order. The relative
// order within each group is preserved (a stable partition), so an
// already-grouped header is left byte-identical.
func regroupMergedHeaderLines(lines []sam.HeaderLine) []sam.HeaderLine {
	// Order buckets the way upstream emits them. Any tag not listed (e.g. a
	// user-defined record) sorts after the known groups, in first-seen order.
	rank := map[string]int{"HD": 0, "SQ": 1, "RG": 2, "PG": 3, "CO": 4}
	const otherRank = 5
	rankOf := func(tag string) int {
		if r, ok := rank[tag]; ok {
			return r
		}
		return otherRank
	}
	out := make([]sam.HeaderLine, 0, len(lines))
	// Emit buckets 0..5 in order; a stable pass per bucket preserves the
	// original within-group sequence.
	for bucket := 0; bucket <= otherRank; bucket++ {
		for _, ln := range lines {
			if rankOf(ln.Tag) == bucket {
				out = append(out, ln)
			}
		}
	}
	return out
}

// recordRGID returns the record's RG:Z aux value, or "" when absent.
func recordRGID(rec *sam.Record) string {
	for _, a := range rec.Aux {
		if a.Tag == "RG" {
			if s, ok := a.Value.(string); ok {
				return s
			}
		}
	}
	return ""
}

// bamTranslateAux mirrors upstream's bam_translate (bam_sort.c): it relocates
// the RG aux tag, then the PG aux tag, to the END of the record's aux list,
// translating the value through the per-input rename map when present. Upstream
// removes and re-appends these tags for every record (even identity
// translations), so reproducing the move is required for byte-exact merge
// output. RG is processed before PG, matching upstream's order.
func bamTranslateAux(rec *sam.Record, rgTrans, pgTrans map[string]string) {
	repositionAuxTag(rec, "RG", rgTrans)
	repositionAuxTag(rec, "PG", pgTrans)
	rec.InvalidateAuxIndex()
}

// repositionAuxTag finds the first aux field with the given tag, removes it, and
// re-appends it (with its value translated through trans, if present) at the end
// of the aux list. It is a no-op when the tag is absent.
func repositionAuxTag(rec *sam.Record, tag string, trans map[string]string) {
	idx := -1
	for i, a := range rec.Aux {
		if a.Tag == tag {
			idx = i
			break
		}
	}
	if idx < 0 {
		return
	}
	moved := rec.Aux[idx]
	rec.Aux = append(rec.Aux[:idx], rec.Aux[idx+1:]...)
	if s, ok := moved.Value.(string); ok && trans != nil {
		nv, known := trans[s]
		if !known {
			fmt.Fprintf(os.Stderr, "[bam_translate] %s tag %q on read %q encountered with no corresponding entry in header, tag lost. Unknown tags are only reported once per input file for each tag ID.\n", tag, s, rec.QName)
			trans[s] = ""
		}
		if nv == "" {
			return
		}
		moved.Value = nv
	}
	rec.Aux = append(rec.Aux, moved)
}

// MergeFiles merges alignment files to a caller-owned BAM stream.
func MergeFiles(paths []string, out io.Writer, opts MergeOptions) error {
	return mergePaths(paths, opts, alignmentDestination{format: "bam", dst: out, level: -1, threads: opts.Threads}.write)
}

// MergeAlignmentFiles writes a merged alignment file and optional index.
func MergeAlignmentFiles(paths []string, o MergeOptions) error {
	path, index, explicit := strings.Cut(o.Output.Path, "##idx##")
	if o.WriteIndex && explicit && (index == "" || index == path || slices.Contains(paths, index)) {
		return errors.New("invalid index path")
	}
	if path != "" && path != "-" {
		info, err := os.Stat(path)
		if err == nil {
			if !o.Force {
				return fmt.Errorf("file %q exists, use -f to overwrite", path)
			}
			for _, p := range paths {
				if src, e := os.Stat(p); e == nil && os.SameFile(src, info) {
					return errors.New("output would overwrite input")
				}
			}
		} else if !os.IsNotExist(err) {
			return err
		}
	}
	o.Output.Path = path
	if o.Output.Format == "" && !strings.HasSuffix(path, ".sam") && !strings.HasSuffix(path, ".sam.gz") && !strings.HasSuffix(path, ".cram") {
		o.Output.Format = "bam"
	}
	if err := mergePaths(paths, o, o.Output.write); err != nil {
		return err
	}
	if o.WriteIndex && path != "-" && path != "" {
		return IndexFile(path, index, IndexOptions{SelectCSI: !strings.HasSuffix(index, ".bai")})
	}
	return nil
}

func mergePaths(paths []string, o MergeOptions, write func(*sam.Header, func(sam.Writer) error) error) error {
	if len(paths) == 0 {
		return errors.New("no input files")
	}
	if len(o.Indexes) > 0 && len(o.Indexes) != len(paths) {
		return errors.New("expected one index per input")
	}
	var regions []string
	if o.Region != "" {
		regions = []string{o.Region}
	}
	if o.Bed != "" {
		if o.Region != "" {
			return errors.New("-R and -L cannot be combined")
		}
		f, e := iohelper.OpenReader(o.Bed)
		if e != nil {
			return e
		}
		defer f.Close()
		rd := bed.NewReader(f)
		for {
			b, e := rd.Read()
			if e == io.EOF {
				break
			}
			if e != nil {
				return e
			}
			regions = append(regions, fmt.Sprintf("%s:%d-%d", b.Chrom, b.ChromStart+1, b.ChromEnd))
		}
		if len(regions) == 0 {
			return errors.New("empty BED file")
		}
	}
	readers := make([]sam.Reader, len(paths))
	for i, p := range paths {
		if len(regions) == 0 {
			r, e := o.Input.open(p, o.Output.Reference, o.Threads)
			if e != nil {
				return e
			}
			defer r.Close()
			readers[i] = r
			continue
		}
		// Stream the indexed view through a bounded pipe, so a chromosome-sized
		// query does not materialise an entire BAM in memory for each input.
		if p == "-" {
			return errors.New("indexed merge needs seekable inputs")
		}
		v := ViewOptions{requireIndex: true, Regions: regions, RegionsEnabled: true, MultiRegion: true, NoPG: true, OutputBAM: true, Uncompressed: true, WithHeader: true, Reference: o.Output.Reference}
		v.SkipMDNM = o.Input.DisableMDNM
		v.IgnoreMD5 = o.Input.IgnoreMD5
		v.RequiredFields = o.Input.RequiredFields
		if o.Input.Filter != nil {
			v.Expression = *o.Input.Filter
		}
		if len(o.Indexes) != 0 {
			v.IndexPath = o.Indexes[i]
		}
		pr, pw := io.Pipe()
		defer pr.Close()
		go func() { _, e := ViewFile(p, pw, v, io.Discard); pw.CloseWithError(e) }()
		r, e := sam.NewBAMReader(pr)
		if e != nil {
			return e
		}
		readers[i] = r
	}
	return mergeAlignments(readers, paths, o, write)
}

// LoadFOFN reads a "file of file names" — one BAM path per line, with
// '#' comments and blank lines ignored. Used by `samtools merge -b
// FILE-LIST`.
func LoadFOFN(path string) ([]string, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	var out []string
	scan := bufio.NewScanner(f)
	for scan.Scan() {
		line := strings.TrimSpace(scan.Text())
		if line == "" || line[0] == '#' {
			continue
		}
		out = append(out, line)
	}
	return out, scan.Err()
}
