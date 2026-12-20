package samtools

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"os"
	"slices"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// FastaOptions selects records, output destinations and FASTA header fields.
type FastaOptions struct {
	Paths                                                   [3]string
	Singleton, Paired, Reference                            string
	IndexPaths                                              [2]string
	IndexFormat, Barcode, Quality, ClipTag                  string
	UMITags, Tags                                           []string
	Filters                                                 []TagFilter
	Require, Exclude, Any, ExcludeAll                       uint
	Threads, Level                                          int
	NoSuffix, AlwaysSuffix, Illumina, UMI, NoClip, NoBackup bool
}

type fastaFiles struct {
	writers map[string]*bufio.Writer
	closers []io.Closer
}

func (f *fastaFiles) open(path string, level int) (*bufio.Writer, error) {
	if path == "" {
		path = "-"
	}
	if w := f.writers[path]; w != nil {
		return w, nil
	}
	var out io.Writer = os.Stdout
	if path != "-" {
		file, err := os.Create(path)
		if err != nil {
			return nil, err
		}
		f.closers = append(f.closers, file)
		out = file
		if strings.HasSuffix(path, ".gz") || strings.HasSuffix(path, ".bgzf") || strings.HasSuffix(path, ".bgz") {
			z, err := bgzf.NewWriterLevel(file, level)
			if err != nil {
				return nil, err
			}
			f.closers = append(f.closers, z)
			out = z
		}
	}
	w := bufio.NewWriter(out)
	f.writers[path] = w
	return w, nil
}

func (f *fastaFiles) close() error {
	var err error
	for _, w := range f.writers {
		err = errors.Join(err, w.Flush())
	}
	for i := len(f.closers) - 1; i >= 0; i-- {
		err = errors.Join(err, f.closers[i].Close())
	}
	return err
}

func (o *FastaOptions) keep(rec *sam.Record) bool {
	flag := uint(rec.Flag)
	if flag&o.Require != o.Require || flag&o.Exclude != 0 || o.Any != 0 && flag&o.Any == 0 || o.ExcludeAll != 0 && flag&o.ExcludeAll == o.ExcludeAll {
		return false
	}
	for i := range o.Filters {
		if !matchTagFilter(rec, &o.Filters[i]) {
			return false
		}
	}
	return true
}

func fastaTag(r *sam.Record, tag string) string {
	if r == nil {
		return ""
	}
	a, ok := r.GetAux(tag)
	if !ok {
		return ""
	}
	s, _ := a.String()
	return s
}

// HTSlib uppercases bases and writes '+' for delimiters in CASAVA and UMI fields.
func fastaBarcode(s string) string {
	return strings.Map(func(c rune) rune {
		switch {
		case c >= 'A' && c <= 'Z':
			return c
		case c >= 'a' && c <= 'z':
			return c - 'a' + 'A'
		}
		return '+'
	}, s)
}

// Remove clips before mate selection so a fully clipped record cannot
// displace another read or prevent singleton routing.
func (o *FastaOptions) clip(rec *sam.Record) error {
	if !slices.ContainsFunc(rec.Cigar, func(op sam.CigarOp) bool { return op.Op() == sam.CigarSoftClip }) {
		return nil
	}
	var keep, backup strings.Builder
	var quals, removed []byte
	pos := 0
	for _, op := range rec.Cigar {
		switch op.Op() {
		case sam.CigarMatch, sam.CigarEqual, sam.CigarMismatch, sam.CigarInsertion, sam.CigarSoftClip:
		default:
			continue
		}
		end := pos + int(op.Length())
		if end > len(rec.Seq) || len(rec.Qual) > 0 && end > len(rec.Qual) {
			return fmt.Errorf("invalid clipping for %s", rec.QName)
		}
		if op.Op() == sam.CigarSoftClip {
			backup.WriteString(rec.Seq[pos:end])
			for i := pos; i < end; i++ {
				q := byte(255)
				if len(rec.Qual) != 0 {
					q = rec.Qual[i]
				}
				removed = append(removed, q+33)
			}
		} else {
			keep.WriteString(rec.Seq[pos:end])
			if len(rec.Qual) != 0 {
				quals = append(quals, rec.Qual[pos:end]...)
			}
		}
		pos = end
	}
	rec.Seq, rec.Qual = keep.String(), quals
	if !o.NoBackup {
		cigar := rec.Cigar
		bases := backup.String()
		if rec.Flag&sam.FlagReverse != 0 {
			cigar = slices.Clone(cigar)
			slices.Reverse(cigar)
			bases = reverseComplement(bases)
			slices.Reverse(removed)
		}
		rec.Aux = append(stripAuxTags(rec.Aux, o.ClipTag), sam.Aux{Tag: o.ClipTag, Type: 'Z', Value: cigar.String() + ":" + bases + ":" + string(removed)})
		rec.InvalidateAuxIndex()
	}
	return nil
}

func (o *FastaOptions) format(rec *sam.Record) (string, string) {
	seq := rec.Seq
	if rec.Flag&sam.FlagReverse != 0 {
		seq = reverseComplement(seq)
	}
	var b strings.Builder
	b.WriteByte('>')
	name := rec.QName
	if o.UMI {
		for _, tag := range o.UMITags {
			if a, ok := rec.GetAux(tag); ok {
				if a.Type == 'Z' {
					umi, _ := a.String()
					i := strings.LastIndexAny(name, ":#")
					if i < 0 || name[i] != '#' {
						i = len(name)
					}
					name = name[:i] + ":" + fastaBarcode(umi) + name[i:]
				}
				break
			}
		}
	}
	b.WriteString(name)
	part := fastqReadpart(rec)
	if part != 0 && rec.IsPaired() && (!o.NoSuffix || o.AlwaysSuffix) {
		b.WriteByte('/')
		b.WriteByte(byte('0' + part))
	}
	if o.Illumina {
		if rec.IsRead1() {
			part = 1
		}
		bc := fastaBarcode(fastaTag(rec, o.Barcode))
		if bc == "" || bc[0] == '+' {
			bc = "0"
		}
		qc := "N"
		if rec.IsQCFail() {
			qc = "Y"
		}
		fmt.Fprintf(&b, " %d:%s:0:%s", part, qc, bc)
	}
	all := slices.Contains(o.Tags, "*")
	for _, a := range rec.Aux {
		if all || slices.Contains(o.Tags, a.Tag) {
			b.WriteByte('\t')
			b.WriteString(a.FormatSAM())
		}
	}
	return b.String(), seq
}

type fastaDest struct {
	reads     [3]*bufio.Writer
	singleton *bufio.Writer
	indexes   [2]*bufio.Writer
}

func (d *fastaDest) emit(group [3]*sam.Record, o *FastaOptions) error {
	if o.Illumina && group[1] != nil && group[2] != nil {
		for _, tag := range []string{o.Barcode, o.Quality} {
			if a, ok := group[1].GetAux(tag); ok {
				mate := group[2]
				i := slices.IndexFunc(mate.Aux, func(v sam.Aux) bool { return v.Tag == tag })
				if i < 0 {
					mate.Aux = append(mate.Aux, a)
					mate.InvalidateAuxIndex()
				} else {
					mate.Aux[i] = a
				}
			}
		}
	}
	for _, i := range []int{1, 2, 0} {
		rec := group[i]
		if rec == nil {
			continue
		}
		out := d.reads[i]
		if i != 0 && group[3-i] == nil && d.singleton != nil {
			out = d.singleton
		}
		name, seq := o.format(rec)
		if _, err := fmt.Fprintf(out, "%s\n%s\n", name, seq); err != nil {
			return err
		}
		if d.indexes[0] == nil || i == 2 && group[1] != nil {
			continue
		}
		bc := fastaTag(rec, o.Barcode)
		if bc == "" && i == 1 {
			bc = fastaTag(group[2], o.Barcode)
		}
		if bc == "" {
			continue
		}
		format := o.IndexFormat
		idx := 0
		for len(format) > 1 && idx < 2 {
			op := format[0]
			format = format[1:]
			n := 0
			star := format[0] == '*'
			if star {
				format = format[1:]
				for n < len(bc) && (bc[n] >= 'A' && bc[n] <= 'Z' || bc[n] >= 'a' && bc[n] <= 'z') {
					n++
				}
			} else {
				for len(format) > 0 && format[0] >= '0' && format[0] <= '9' {
					n = min(len(bc), n*10+int(format[0]-'0'))
					format = format[1:]
				}
			}
			if op == 'i' {
				if w := d.indexes[idx]; w != nil && n > 0 {
					if _, err := fmt.Fprintf(w, "%s\n%s\n", name, sam.UnpackSeq(sam.PackSeqInto(nil, bc[:n]), n)); err != nil {
						return err
					}
				}
				idx++
			}
			bc = bc[n:]
			if star && len(bc) > 0 {
				bc = bc[1:]
			}
		}
	}
	return nil
}

// Fasta emits the highest-quality representative of each read part in
// consecutive name groups, preferring records with qualities over missing ones.
func Fasta(path string, o FastaOptions) (err error) {
	n := strings.Count(o.IndexFormat, "i")
	if n > 2 || n == 0 && (o.Illumina || o.IndexPaths[0] != "") || o.IndexPaths[1] != "" && o.IndexPaths[0] == "" {
		return fmt.Errorf("invalid or missing index format or output")
	}
	r, err := alnio.OpenReaderThreaded(path, o.Reference, o.Threads)
	if err != nil {
		return err
	}
	defer r.Close()
	if o.Reference == "" {
		if cr, ok := r.(interface{ SetReferenceFASTA(string) error }); ok {
			if ref := localHeaderReference(r.Header()); ref != "" {
				if err := cr.SetReferenceFASTA(ref); err != nil {
					return err
				}
			}
		}
	}
	var d fastaDest
	files := fastaFiles{writers: make(map[string]*bufio.Writer)}
	defer func() { err = errors.Join(err, files.close()) }()
	for i, p := range o.Paths {
		if i > 0 && o.Paired != "" {
			p = o.Paired
		}
		if i > 0 && p != "" {
			o.NoSuffix = true
		}
		if d.reads[i], err = files.open(p, o.Level); err != nil {
			return err
		}
	}
	if o.Singleton != "" {
		if d.singleton, err = files.open(o.Singleton, o.Level); err != nil {
			return err
		}
	}
	for i, p := range o.IndexPaths {
		if p != "" {
			if d.indexes[i], err = files.open(p, o.Level); err != nil {
				return err
			}
		}
	}
	var group [3]*sam.Record
	var name string
	for {
		rec, e := r.Read()
		if e == io.EOF {
			return d.emit(group, &o)
		}
		if e != nil {
			return e
		}
		if !o.keep(rec) {
			continue
		}
		if rec.Seq == "*" {
			rec.Seq = ""
		}
		rec.Seq = strings.ToUpper(rec.Seq)
		if o.NoClip {
			if len(rec.Seq) == 0 {
				continue
			}
			if err := o.clip(rec); err != nil {
				return err
			}
			if len(rec.Seq) == 0 {
				continue
			}
		}
		if rec.QName != name {
			if err := d.emit(group, &o); err != nil {
				return err
			}
			group = [3]*sam.Record{}
			name = rec.QName
		}
		part := fastqReadpart(rec)
		if old := group[part]; old == nil || len(old.Qual) == 0 && len(rec.Qual) > 0 {
			group[part] = rec
		}
	}
}
