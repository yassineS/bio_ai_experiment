package cram

import "github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"

// SetFlagstatOnly selects samtools flagstat's CRAM record projection. It
// retains flags, mapping quality, and reference names, including mate
// information resolved within each slice. It must be called before the
// first Read. Reads in this mode do not use a reference.
func (rr *RecordReader) SetFlagstatOnly(on bool) {
	if rr.next > 0 || rr.done || rr.par != nil {
		return
	}
	rr.flagstatOnly = on
	if on {
		rr.mappingOnly = false
	}
}

// flagstatProjection tracks the fields that htslib also decodes when they
// share a block with FLAG, MAPQ, or RNEXT. The regular traversal consumes
// the whole slice so it handles interleaved codecs, but fields that would
// be skipped by htslib must carry their projected values in the output.
type flagstatProjection struct {
	series         map[string]bool
	aux            bool
	containerStart int64
}

var flagstatRequiredSeries = [...]string{"BF", "MQ", "CF", "NF", "RI", "NS"}

// CRAM consumes several feature series only inside the feature loop, and
// mate series only when CF signals their presence.
var flagstatDependencies = map[string][]string{
	"RS": {"FC", "FP"}, "PD": {"FC", "FP"}, "HC": {"FC", "FP"},
	"QS": {"FC", "FP", "BF", "CF", "RL"}, "IN": {"FC", "FP"},
	"SC": {"FC", "FP"}, "BS": {"FC", "FP", "RI"}, "DL": {"FC", "FP"},
	"BA": {"FC", "FP", "BF", "CF", "RL"}, "BB": {"FC", "FP", "BF", "CF", "RL"},
	"QQ": {"FC", "FP", "BF", "CF", "RL"}, "FP": {"FC"},
	"FC": {"FN"}, "FN": {"SC", "IN", "BB"}, "MF": {"CF"}, "NP": {"CF"}, "TS": {"CF"},
}

func newFlagstatProjection(h *CompressionHeader, sl *Slice) *flagstatProjection {
	p := &flagstatProjection{
		series:         make(map[string]bool, len(flagstatRequiredSeries)),
		containerStart: sl.containerStart,
	}
	for _, series := range flagstatRequiredSeries {
		p.series[series] = true
	}
	blocks := make(map[mappingInput]bool)
	for {
		before, auxBefore := len(p.series), p.aux
		for series, deps := range flagstatDependencies {
			if p.series[series] {
				for _, dep := range deps {
					p.series[dep] = true
				}
			}
		}
		if !h.Preservation.ReadNamesIncluded && p.series["RN"] {
			p.series["CF"] = true
			p.series["NF"] = true
		}
		if p.aux {
			p.series["TL"] = true
		}
		markUsed := func(in mappingInput) {
			if in.kind == mappingCore || sl.external[in.id] != nil {
				blocks[in] = true
			}
		}
		for series := range p.series {
			visitFlagstatBlocks(h.Encoding(series), markUsed)
		}
		if p.aux {
			for _, enc := range h.Tags {
				visitFlagstatBlocks(enc, markUsed)
			}
		}
		for key, enc := range h.DataSeries {
			visitFlagstatBlocks(enc, func(in mappingInput) {
				if blocks[in] {
					p.series[string(key[:])] = true
				}
			})
		}
		for _, enc := range h.Tags {
			visitFlagstatBlocks(enc, func(in mappingInput) {
				if blocks[in] {
					p.aux = true
				}
			})
		}
		if len(p.series) == before && p.aux == auxBefore {
			return p
		}
	}
}

// independentInputs selects the codec cursors that can be read without
// traversing skipped fields. For the record-count bound, BF or CF must
// consume input for each record.
func (p *flagstatProjection) independentInputs(h *CompressionHeader, sl *Slice) ([]mappingInput, bool) {
	if p.aux || len(p.series) != len(flagstatRequiredSeries) {
		return nil, false
	}
	inputs := make([]mappingInput, 0, len(flagstatRequiredSeries))
	bounded := false
	for _, series := range flagstatRequiredSeries {
		if series == "RI" && sl.Header.RefSeqID != -2 {
			continue
		}
		enc := h.Encoding(series)
		if enc == nil {
			continue
		}
		in, ok := mappingInputFor(enc)
		if !ok {
			return nil, false
		}
		if in.kind != mappingConstant {
			inputs = append(inputs, in)
			bounded = bounded || series == "BF" || series == "CF"
		}
	}
	if !bounded {
		return nil, false
	}
	for _, in := range inputs {
		for key, enc := range h.DataSeries {
			if !p.series[string(key[:])] && in.sharesBlock(enc) {
				return nil, false
			}
		}
		for _, enc := range h.Tags {
			if in.sharesBlock(enc) {
				return nil, false
			}
		}
	}
	return inputs, true
}

// decodeFlagstatSlice reads just the required fields, in their wire order.
// It delegates mate cross-references to the same logic as full decoding.
func (rr *RecordReader) decodeFlagstatSlice(h *CompressionHeader, sl *Slice, p *flagstatProjection) ([]*sam.Record, bool, error) {
	inputs, ok := p.independentInputs(h, sl)
	if !ok {
		return nil, false, nil
	}
	src, err := newProjectedSeriesSource(sl, inputs)
	if err != nil {
		return nil, true, err
	}
	n := int(sl.Header.NumRecords)
	if limit := projectedRecordLimit(src); int64(n) > limit {
		return nil, true, errFormat("slice declares %d records but its flagstat data can encode at most %d", n, limit)
	}
	rd := &recordDecoder{h: h, src: &SeriesSource{s: src}, slice: sl.Header, refNames: rr.refNames}
	recordSlab := make([]sam.Record, n)
	decodedSlab := make([]decodedRecord, n)
	decoded := make([]*decodedRecord, n)
	for i := range decoded {
		dr := &decodedSlab[i]
		dr.rec = &recordSlab[i]
		dr.mateIndex = -1
		if err := rd.decodeFlagstatRecord(dr, p.containerStart); err != nil {
			return nil, true, wrapf(err, "record %d", i)
		}
		decoded[i] = dr
	}
	if err := resolveMates(decoded); err != nil {
		return nil, true, err
	}
	recs := make([]*sam.Record, n)
	for i, dr := range decoded {
		finishFlagstatRecord(dr)
		recs[i] = dr.rec
	}
	return recs, true, nil
}

func (rd *recordDecoder) decodeFlagstatRecord(dr *decodedRecord, containerStart int64) error {
	bf, err := rd.intSeries("BF")
	if err != nil {
		return err
	}
	if bf < 0 || bf >= 1<<12 {
		return errFormat("invalid BF flags %d", bf)
	}
	cf, err := rd.intSeries("CF")
	if err != nil {
		return err
	}
	refID := rd.slice.RefSeqID
	if refID == -2 {
		refID, err = rd.intSeries("RI")
		if err != nil {
			return err
		}
	}
	refName, err := rd.refName(refID)
	if err != nil {
		return err
	}
	rec := dr.rec
	*rec = sam.Record{QName: "?", Flag: uint16(bf), RName: refName, Pos: containerStart}
	if cf&cfDetached != 0 {
		mateID, err := rd.intSeries("NS")
		if err != nil {
			return err
		}
		mate, err := rd.refName(mateID)
		if err != nil {
			return err
		}
		rec.RNext = mate
		if mate != "" && mate == refName {
			rec.RNext = "="
		}
	} else if cf&cfHasMateDownstream != 0 {
		distance, err := rd.intSeries("NF")
		if err != nil {
			return err
		}
		if distance < 0 {
			return errFormat("negative next-fragment distance %d", distance)
		}
		dr.mateDownstream, dr.nextFragment = true, distance
	}
	if rec.IsMapped() {
		mq, err := rd.intSeries("MQ")
		if err != nil {
			return err
		}
		rec.MapQ = uint8(mq)
	}
	return nil
}

func visitFlagstatBlocks(enc *Encoding, visit func(mappingInput)) {
	if enc == nil || enc.ID == EncodingNull || (enc.ID == EncodingHuffman && len(enc.Symbols) == 1) {
		return
	}
	switch enc.ID {
	case EncodingExternal, EncodingByteArrayStop:
		visit(mappingInput{kind: mappingExternal, id: enc.ExternalID})
	case EncodingByteArrayLen:
		visitFlagstatBlocks(enc.LenEnc, visit)
		visitFlagstatBlocks(enc.ValEnc, visit)
	default:
		// htslib's codec-to-block lookup treats codecs without an external
		// ID mapping, including unrecognised codecs, as CORE users.
		visit(mappingInput{kind: mappingCore})
	}
}

func (p *flagstatProjection) prepare(dr *decodedRecord) {
	rec := dr.rec
	rec.QName = "?"
	rec.Seq, rec.Qual, rec.RawSeq, rec.SeqLen = "", nil, nil, 0
	if !p.series["AP"] {
		rec.Pos = p.containerStart
	}
	if !p.series["NP"] {
		rec.PNext = 0
	}
	if !p.series["TS"] {
		rec.TLen = 0
	}
	if !p.series["MF"] {
		rec.Flag = dr.rawFlags
		dr.detachedMateReverse = false
	}
	if !p.series["FC"] || !p.series["FP"] {
		rec.Cigar = nil
	}
	if !p.aux {
		var aux []sam.Aux
		if p.series["RG"] {
			for _, tag := range rec.Aux {
				if tag.Tag == "RG" {
					aux = append(aux, tag)
					break
				}
			}
		}
		rec.Aux = aux
	} else if !p.series["RG"] && !dr.rgFromTag {
		// A final RG reconstructed from the separate RG series is only
		// visible when that series is part of the projection.
		if n := len(rec.Aux); n > 0 && rec.Aux[n-1].Tag == "RG" {
			rec.Aux = rec.Aux[:n-1]
		}
	}
}

func finishFlagstatRecord(dr *decodedRecord) {
	if dr.mateIndex >= 0 || dr.detachedMateReverse {
		dr.rec.Flag |= sam.FlagPaired
	}
	if dr.rec.Flag&sam.FlagPaired == 0 {
		dr.rec.RNext = ""
	}
}
