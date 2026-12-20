package samtools

import (
	"errors"
	"fmt"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// ErrBedcovFilter identifies a malformed or unevaluable input expression.
var ErrBedcovFilter = errors.New("Couldn't process filter expression")

// Compile once per input because filters can resolve names through its header.
func bedcovVisitor(h *sam.Header, expr *string, add func(*sam.Record)) (func(*sam.Record) error, error) {
	if expr == nil {
		return func(rec *sam.Record) error { add(rec); return nil }, nil
	}
	keep, err := compileRecordFilter(*expr, h)
	if err != nil {
		return nil, fmt.Errorf("%w: %w", ErrBedcovFilter, err)
	}
	return func(rec *sam.Record) error {
		ok, err := keep(rec)
		if err != nil {
			return fmt.Errorf("%w: %w", ErrBedcovFilter, err)
		}
		if ok {
			add(rec)
		}
		return nil
	}, nil
}

func configureBedcovCRAM(rr *cram.RegionReader, o BedcovOptions) error {
	if o.RequiredFields != nil {
		if err := rr.SetRequiredFields(*o.RequiredFields); err != nil {
			return err
		}
	}
	ref := o.Reference
	if ref == "" && o.Filter != nil {
		ref = localHeaderReference(rr.Header())
	}
	if ref != "" {
		if err := rr.SetReferenceFASTA(ref); err != nil {
			return err
		}
	}
	rr.UseRefCacheFromEnv()
	rr.UseRefPathFromEnv()
	if o.IgnoreMD5 {
		rr.SetIgnoreMD5(true)
	}
	if o.DecodeMD != nil && !*o.DecodeMD {
		rr.DisableMDNM()
	}
	return nil
}
