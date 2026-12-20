package cram

import (
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// htslib's sam_fields mask used by CRAM's required_fields option.
const (
	cramQName       = 0x001
	cramFlag        = 0x002
	cramRName       = 0x004
	cramPos         = 0x008
	cramMapQ        = 0x010
	cramCigar       = 0x020
	cramRNext       = 0x040
	cramPNext       = 0x080
	cramTLen        = 0x100
	cramSeq         = 0x200
	cramQual        = 0x400
	cramAux         = 0x800
	cramRGAux       = 0x1000
	cramCigarFields = cramCigar | cramTLen | cramSeq | cramQual
)

// SetRequiredFields applies the htslib SAM field mask before the first
// read. Without this option all fields are decoded. An explicit zero
// decodes all series, but omits names, mate coordinates, SEQ and QUAL
// when constructing SAM records.
func (rr *RecordReader) SetRequiredFields(mask int) error {
	if mask < 0 || mask > 0x1fff {
		return errFormat("invalid required_fields mask %d", mask)
	}
	if rr.next > 0 || rr.done || rr.par != nil {
		return errFormat("cannot change required_fields after reading records")
	}
	if mask == 0 {
		mask = cramFlag | cramRName | cramPos | cramMapQ | cramCigar | cramAux
	}
	rr.requiredFields = &mask
	return nil
}

// SetIgnoreMD5 selects whether to skip slice reference MD5 checks. Call
// it before reading records. The default is to verify reference spans.
func (rr *RecordReader) SetIgnoreMD5(ignore bool) {
	if rr.refResolver == nil {
		rr.refResolver = &referenceResolver{}
	}
	rr.refResolver.ignoreMD5 = ignore
}

func (rr *RecordReader) needSequence() bool {
	return rr.requiredFields == nil || *rr.requiredFields&cramSeq != 0
}

// Some data series are dependencies of multiple SAM fields. A skipped
// alignment position defaults to the container start before mate spans
// are resolved. Indexed queries always request position and reference.
func (rd *recordDecoder) prepareRequiredFields(dr *decodedRecord) {
	fields := *rd.requiredFields
	r := dr.rec
	if fields&(cramPos|cramPNext|cramTLen|cramSeq|cramQual) == 0 {
		r.Pos = rd.containerStart
	}
	if fields&(cramFlag|cramRName|cramPos|cramMapQ|cramCigarFields|cramRNext|cramPNext|cramRGAux) == 0 {
		r.Flag, r.MapQ = sam.FlagUnmapped, 0
		dr.mateDownstream = false
	}
	if rd.slice.RefSeqID == -2 && fields&(cramRName|cramRNext|cramTLen|cramSeq) == 0 {
		r.RName = ""
	}
	if fields&cramCigarFields == 0 {
		r.Cigar = nil
	}
}

// Apply remaining column selections after mate reconstruction.
func projectRequiredFields(dr *decodedRecord, fields int) {
	r := dr.rec
	if fields&cramQName == 0 {
		r.QName = "?"
	}
	if fields&cramMapQ == 0 && !r.IsUnmapped() {
		r.MapQ = 40
	}
	// Mates linked within a slice share all three reconstructed fields
	// whenever one is requested. Detached mates store each independently.
	if dr.mateIndex < 0 || fields&(cramRNext|cramPNext|cramTLen) == 0 {
		if fields&cramRNext == 0 {
			r.RNext = ""
		}
		if fields&cramPNext == 0 {
			r.PNext = 0
		}
		if fields&cramTLen == 0 {
			r.TLen = 0
		}
	}
	if fields&cramQual == 0 {
		r.Qual = nil
	}
	if fields&cramAux == 0 {
		var aux []sam.Aux
		if fields&cramRGAux != 0 {
			if rg, ok := r.GetAux("RG"); ok {
				aux = []sam.Aux{rg}
			}
		}
		r.Aux, r.RawAux = aux, nil
		r.InvalidateAuxIndex()
	}
}

// Hiding SEQ must follow MD/NM synthesis. A quality-only request retains
// the read length. For reference-dependent data without a fetched reference,
// htslib represents the missing bases with BAM code zero ('=').
func projectSequence(recs []*sam.Record, fields int, missingRef bool) {
	for _, r := range recs {
		if fields&cramQual == 0 {
			r.Seq = ""
		} else if missingRef {
			r.Seq = strings.Repeat("=", len(r.Seq))
		}
	}
}
