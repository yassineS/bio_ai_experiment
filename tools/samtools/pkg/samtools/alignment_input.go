package samtools

import (
	"errors"
	"fmt"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// AlignmentInput controls record selection and CRAM decoding before a transformation.
type AlignmentInput struct {
	Filter                 *string
	RequiredFields         *int
	DisableMDNM, IgnoreMD5 bool
}

// ErrAlignmentFilter indicates an input expression could not be evaluated.
var ErrAlignmentFilter = errors.New("invalid alignment filter")

func (o AlignmentInput) open(input, reference string, threads int) (reader alnio.Reader, err error) {
	rd, err := alnio.OpenReaderThreaded(input, reference, threads)
	if err != nil {
		return nil, err
	}
	defer func() {
		if err != nil {
			rd.Close()
		}
	}()
	if reference == "" {
		if err := attachLocalReference(rd); err != nil {
			return nil, err
		}
	}
	if cr, ok := rd.(cramInput); ok {
		if err := o.configure(cr); err != nil {
			return nil, err
		}
	}
	if o.Filter == nil {
		return rd, nil
	}
	return &filteredAlignmentReader{Reader: rd, expr: *o.Filter}, nil
}

type filteredAlignmentReader struct {
	alnio.Reader
	expr string
	keep func(*sam.Record) (bool, error)
}

// Read evaluates filters on the original records, before output flags,
// orientation, clipping statistics or tag selection can change them.
func (r *filteredAlignmentReader) Read() (*sam.Record, error) {
	for {
		rec, err := r.Reader.Read()
		if err != nil {
			return nil, err
		}
		if r.keep == nil {
			r.keep, err = compileRecordFilter(r.expr, r.Header())
			if err != nil {
				return nil, fmt.Errorf("%w: %w", ErrAlignmentFilter, err)
			}
		}
		pass, err := r.keep(rec)
		if err != nil {
			return nil, fmt.Errorf("%w: %w", ErrAlignmentFilter, err)
		}
		if pass {
			return rec, nil
		}
	}
}

type cramInput interface {
	SetRequiredFields(int) error
	SetIgnoreMD5(bool)
	DisableMDNM()
}

func (o AlignmentInput) configure(cr cramInput) error {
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
	return nil
}
