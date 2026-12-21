package samtools

import (
	"errors"
	"fmt"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"os"
	"strings"
)

// ViewSelection controls per-record operations shared by streamed and indexed reads.
type ViewSelection struct {
	RemoveBack, FetchPairs             bool
	pairs                              *viewPairs
	Library, Expression, Sanitize, FAI string
	RejectPath, CountsPath             string
	Unmap, RemoveUR                    bool
	Level                              int
	SkipMDNM, IgnoreMD5                bool
	RequiredFields                     *int
}

type viewState struct {
	sanitize            func(*sam.Record) error
	expr                func(*sam.Record) (bool, error)
	library             map[string]bool
	rejected            sam.Writer
	file                *os.File
	processed, accepted int
}

func (o *ViewOptions) setup(h *sam.Header, reader any) error {
	if cr, ok := reader.(interface {
		DisableMDNM()
		SetIgnoreMD5(bool)
		SetRequiredFields(int) error
	}); ok {
		if o.SkipMDNM {
			cr.DisableMDNM()
		}
		cr.SetIgnoreMD5(o.IgnoreMD5)
		if o.RequiredFields != nil {
			if err := cr.SetRequiredFields(*o.RequiredFields); err != nil {
				return err
			}
		}
	}
	if o.FAI != "" && len(h.Refs) == 0 {
		idx, err := fasta.LoadIndex(o.FAI)
		if err != nil {
			return err
		}
		var text strings.Builder
		text.WriteString(h.Text())
		for _, e := range idx.Entries() {
			fmt.Fprintf(&text, "@SQ\tSN:%s\tLN:%d\n", e.Name, e.Length)
		}
		parsed, err := sam.ParseHeaderText(text.String())
		if err != nil {
			return err
		}
		*h = *parsed
	}
	if o.RemoveUR || o.ReadGroup != "" || o.ReadGroupSet != nil {
		var text strings.Builder
		for _, line := range strings.Split(strings.TrimSuffix(h.Text(), "\n"), "\n") {
			if line == "" {
				continue
			}
			fields := strings.Split(line, "\t")
			if fields[0] == "@RG" && (o.ReadGroup != "" || o.ReadGroupSet != nil) {
				keep := false
				for _, v := range fields[1:] {
					if id, ok := strings.CutPrefix(v, "ID:"); ok {
						_, found := o.ReadGroupSet[id]
						// samtools 1.25 applies inversion to records only.
						// sam_hdr_remove_lines always retains the listed IDs.
						keep = found || id == o.ReadGroup
					}
				}
				if !keep {
					continue
				}
			}
			text.WriteString(fields[0])
			for _, v := range fields[1:] {
				if fields[0] == "@SQ" && o.RemoveUR && strings.HasPrefix(v, "UR:") {
					continue
				}
				text.WriteByte('\t')
				text.WriteString(v)
			}
			text.WriteByte('\n')
		}
		parsed, err := sam.ParseHeaderText(text.String())
		if err != nil {
			return err
		}
		*h = *parsed
	}
	if !o.NoPG && o.Command != "" && !o.Count && (o.WithHeader || o.HeaderOnly || o.OutputBAM || o.OutputCRAM) {
		addAlignmentProgram(h, o.Command, o.Version)
	}
	if o.pairs != nil && o.pairs.collecting {
		if err := o.pairs.prepare(h, o.BedPath); err != nil {
			return err
		}
	}
	if o.Library == "" && o.Expression == "" && o.Sanitize == "" && o.RejectPath == "" && o.CountsPath == "" && !o.Unmap && !o.RemoveBack && o.pairs == nil {
		return nil
	}
	s := &viewState{}
	o.state = s
	if o.Library != "" {
		s.library = map[string]bool{}
		for _, line := range h.Lines {
			if line.Tag == "RG" {
				id, _ := line.Get("ID")
				lb, _ := line.Get("LB")
				s.library[id] = lb == o.Library
			}
		}
	}
	var err error
	if o.Expression != "" {
		s.expr, err = compileRecordFilter(o.Expression, h)
		if err != nil {
			return err
		}
	}
	if o.Sanitize != "" {
		s.sanitize, err = checksumSanitizer(o.Sanitize, h)
		if err != nil {
			return err
		}
	}
	if o.RejectPath != "" {
		f, err := os.Create(o.RejectPath)
		if err != nil {
			return err
		}
		other := *o
		other.Count = false
		s.rejected, err = openViewWriter(f, h, other)
		if err != nil {
			f.Close()
			return err
		}
		s.file = f
	}
	return nil
}

func (o *ViewOptions) finish(result *error) {
	s := o.state
	if s == nil {
		return
	}
	if s.file != nil {
		*result = errors.Join(*result, closeViewWriter(s.rejected), s.file.Close())
	}
	if *result == nil && o.CountsPath != "" {
		data := fmt.Sprintf("{\n    \"records_processed\" : %d,\n    \"records_filter_accepted\" : %d,\n    \"records_filter_rejected\" : %d\n}\n", s.processed, s.accepted, s.processed-s.accepted)
		*result = os.WriteFile(o.CountsPath, []byte(data), 0666)
	}
}

func (o *ViewOptions) selectRecord(r *sam.Record, sub *subsampler, bed func(*sam.Record) bool, w sam.Writer) (bool, error) {
	if p := o.pairs; p != nil && !p.collecting && !p.includes(r) {
		return false, nil
	}
	s := o.state
	if s != nil {
		s.processed++
		if s.sanitize != nil {
			if err := s.sanitize(r); err != nil {
				return false, err
			}
		}
	}
	if o.RemoveBack {
		collapseBack(r)
	}
	pass := keepRecord(r, o, sub) && (bed == nil || bed(r))
	if s == nil {
		return pass, nil
	}
	if pass && s.library != nil {
		tag, ok := r.GetAux("RG")
		id, _ := tag.String()
		pass = ok && s.library[id]
	}
	if pass && s.expr != nil {
		var err error
		pass, err = s.expr(r)
		if err != nil {
			return false, err
		}
	}
	if pass {
		if p := o.pairs; p != nil && p.collecting && r.Flag&1 != 0 {
			p.names[r.QName] = struct{}{}
		}
		s.accepted++
		return true, nil
	}
	dst := s.rejected
	if o.Unmap {
		r.Flag |= 4
		r.MapQ, r.TLen, r.Cigar = 0, 0, nil
		if dst == nil {
			dst = w
		}
	}
	if dst != nil {
		return false, dst.Write(r)
	}
	return false, nil
}
