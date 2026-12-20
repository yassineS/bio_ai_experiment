package cram

import "github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"

// SetMappingOnly selects reads that provide RName, the stored BF flags and
// the container start as Pos. Mate bits are not reconstructed. Call it
// before the first Read. This mode needs no reference and only decompresses
// mapping data when its bitstreams are independent of skipped fields.
// Slices with shared bitstreams use the regular record decoder.
func (rr *RecordReader) SetMappingOnly(on bool) {
	if rr.next > 0 || rr.done || rr.par != nil {
		return
	}
	rr.mappingOnly = on
	if on {
		rr.flagstatOnly = false
	}
}

type mappingInputKind uint8

const (
	mappingConstant mappingInputKind = iota
	mappingCore
	mappingExternal
)

type mappingInput struct {
	kind mappingInputKind
	id   int32
}

// mappingInputFor recognises the integer codecs whose inputs are one
// stream or none. Transforms have additional decoding state and fall back
// to the full reader.
func mappingInputFor(enc *Encoding) (mappingInput, bool) {
	if enc == nil {
		return mappingInput{}, false
	}
	switch enc.ID {
	case EncodingExternal, EncodingVarintUnsigned, EncodingVarintSigned:
		return mappingInput{kind: mappingExternal, id: enc.ExternalID}, true
	case EncodingHuffman:
		if len(enc.Symbols) == 1 && len(enc.BitLengths) == 1 && enc.BitLengths[0] == 0 {
			return mappingInput{kind: mappingConstant}, true
		}
		return mappingInput{kind: mappingCore}, true
	case EncodingBeta:
		if enc.NumBits == 0 {
			return mappingInput{kind: mappingConstant}, true
		}
		return mappingInput{kind: mappingCore}, true
	case EncodingGolomb, EncodingSubexp, EncodingGolombRice, EncodingGamma:
		return mappingInput{kind: mappingCore}, true
	case EncodingConstByte, EncodingConstInt:
		return mappingInput{kind: mappingConstant}, true
	default:
		return mappingInput{}, false
	}
}

// sharesBlock checks a skipped series, including the leaf codecs of any
// nested encoding, for use of the selected input cursor.
func (in mappingInput) sharesBlock(enc *Encoding) bool {
	if in.kind == mappingConstant || enc == nil || enc.ID == EncodingNull {
		return false
	}
	switch enc.ID {
	case EncodingByteArrayStop:
		return in.kind == mappingExternal && in.id == enc.ExternalID
	case EncodingByteArrayLen:
		return in.sharesBlock(enc.LenEnc) || in.sharesBlock(enc.ValEnc)
	case EncodingXPack, EncodingXDelta:
		return in.sharesBlock(enc.SubEnc)
	case EncodingXRLE:
		return in.sharesBlock(enc.LenSubEnc) || in.sharesBlock(enc.LitSubEnc)
	default:
		other, ok := mappingInputFor(enc)
		return !ok || other == in
	}
}

// newProjectedSeriesSource decompresses the selected blocks through the
// usual series source. An absent optional block is left absent so a codec
// only reports an error if the record traversal needs a value from it.
func newProjectedSeriesSource(sl *Slice, inputs []mappingInput) (*seriesSource, error) {
	projected := Slice{major: sl.major, external: make(map[int32]*Block, len(inputs))}
	for _, in := range inputs {
		switch in.kind {
		case mappingCore:
			projected.core = sl.core
		case mappingExternal:
			if block := sl.external[in.id]; block != nil {
				projected.external[in.id] = block
			}
		}
	}
	return projected.newSeriesSource()
}

// projectedRecordLimit bounds the record count when at least one codec
// consumes input per record. An external value needs at least one byte
// and a nonconstant CORE value needs at least one bit.
func projectedRecordLimit(src *seriesSource) int64 {
	limit := int64(len(src.core.data)) * 8
	for _, data := range src.blocks {
		limit += int64(len(data))
	}
	return limit
}

// decodeMappingSlice returns used=false when a skipped field shares an
// input cursor with BF or RI. The caller then decodes those interleaved
// fields through the regular record traversal.
func (rr *RecordReader) decodeMappingSlice(h *CompressionHeader, sl *Slice) ([]*sam.Record, bool, error) {
	bf := h.Encoding("BF")
	bfInput, ok := mappingInputFor(bf)
	if !ok {
		return nil, false, nil
	}
	var ri *Encoding
	var riInput mappingInput
	if sl.Header.RefSeqID == -2 {
		ri = h.Encoding("RI")
		riInput, ok = mappingInputFor(ri)
		if !ok {
			return nil, false, nil
		}
	}
	if bfInput.kind == mappingConstant && riInput.kind == mappingConstant {
		// Neither projection field consumes input. Decode the other
		// series to validate the slice's declared record count.
		return nil, false, nil
	}
	for key, enc := range h.DataSeries {
		if key == (dataSeriesKey{'B', 'F'}) || key == (dataSeriesKey{'R', 'I'}) {
			// RI is read after BF in a multi-reference slice and never
			// read in a single-reference slice.
			continue
		}
		if bfInput.sharesBlock(enc) || riInput.sharesBlock(enc) {
			return nil, false, nil
		}
	}
	for _, enc := range h.Tags {
		if bfInput.sharesBlock(enc) || riInput.sharesBlock(enc) {
			return nil, false, nil
		}
	}

	// Reuse the regular decoder's block decompression on just the inputs
	// whose independence was established above.
	inputs := []mappingInput{bfInput, riInput}
	for _, in := range inputs {
		if in.kind == mappingExternal && sl.external[in.id] == nil {
			return nil, true, errFormat("no external block with content id %d", in.id)
		}
	}
	src, err := newProjectedSeriesSource(sl, inputs)
	if err != nil {
		return nil, true, err
	}
	// At least one selected codec consumes input on every record. The
	// decoded sizes bound the record count before allocating its slab.
	limit := projectedRecordLimit(src)
	n := int(sl.Header.NumRecords)
	if int64(n) > limit {
		return nil, true, errFormat("slice declares %d records but its mapping data can encode at most %d", n, limit)
	}
	refID := sl.Header.RefSeqID
	var refName string
	if ri == nil && n > 0 && refID >= 0 {
		refName, err = rr.refNameByID(refID)
		if err != nil {
			return nil, true, err
		}
	}
	slab := make([]sam.Record, n)
	recs := make([]*sam.Record, n)
	for i := range slab {
		flag, err := bf.decodeInt(src)
		if err != nil {
			return nil, true, wrapf(err, "record %d bit flags", i)
		}
		if flag < 0 || flag >= 1<<12 {
			return nil, true, errFormat("record %d has invalid BF flags %d", i, flag)
		}
		if ri != nil {
			refID, err = ri.decodeInt(src)
			if err != nil {
				return nil, true, wrapf(err, "record %d reference id", i)
			}
			refName = ""
			if refID >= 0 {
				refName, err = rr.refNameByID(refID)
				if err != nil {
					return nil, true, wrapf(err, "record %d", i)
				}
			}
		}
		slab[i].RName = refName
		slab[i].Flag = uint16(flag)
		slab[i].Pos = sl.containerStart
		recs[i] = &slab[i]
	}
	return recs, true, nil
}

// retainMappingFields applies the same output contract to a slice decoded
// with the regular reader because its mapping series were interleaved.
func retainMappingFields(recs []*sam.Record, containerStart int64) {
	for _, rec := range recs {
		*rec = sam.Record{RName: rec.RName, Flag: rec.Flag, Pos: containerStart}
	}
}
