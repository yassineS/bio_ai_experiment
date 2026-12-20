package cram

import (
	"bytes"
	"fmt"
	"io"
	"slices"
)

// DescribeEncodings adds this container's data series to ids, keyed by
// external content ID or -1 for CORE. Shared IDs list the most recently
// discovered series first. A non-nil w also receives samtools cram-size -e
// descriptions. Only the compression header is decompressed.
func (c *Container) DescribeEncodings(w io.Writer, ids map[int][]string) error {
	if ids == nil {
		return fmt.Errorf("cram: missing content ID map")
	}
	if c == nil || len(c.Blocks) == 0 || c.Blocks[0].ContentType != ContentCompressionHeader {
		return fmt.Errorf("cram: missing compression header")
	}
	payload, err := c.Blocks[0].Decompress()
	if err != nil {
		return fmt.Errorf("cram: container %d compression header: %w", c.Index, err)
	}
	major := c.Major
	if major == 0 {
		major = 3
	}

	// htslib's cram_codec_iter_next visits tags by CRAM_MAP bucket,
	// following each collision chain in reverse insertion order.
	type tagEntry struct {
		key tagKey
		enc *Encoding
	}
	var buckets [32][]tagEntry
	h, err := parseCompressionHeaderWithTags(payload, major, func(key tagKey, enc *Encoding) {
		b := (key[0]*3 + key[1]) & 31
		buckets[b] = append(buckets[b], tagEntry{key, enc})
	})
	if err != nil {
		return fmt.Errorf("cram: container %d compression header: %w", c.Index, err)
	}

	var buf bytes.Buffer
	if w != nil {
		buf.WriteString("Container encodings\n")
	}
	visit := func(name string, enc *Encoding) error {
		if enc == nil || enc.ID == EncodingNull {
			return nil
		}
		enc.addSeries(ids, name)
		if w != nil {
			fmt.Fprintf(&buf, "\t%s\t", name)
			if err := enc.describe(&buf); err != nil {
				return fmt.Errorf("cram: series %s: %w", name, err)
			}
			buf.WriteByte('\n')
		}
		return nil
	}

	// Record series use htslib's cram_DS_ID order, independent of wire order.
	for _, name := range [...]string{
		"RN", "QS", "IN", "SC", "BF", "CF", "AP", "RG", "MQ", "NS",
		"MF", "TS", "NP", "NF", "RL", "FN", "FC", "FP", "DL", "BA",
		"BS", "TL", "RI", "RS", "PD", "HC", "BB", "QQ", "TN", "TC",
	} {
		if err := visit(name, h.Encoding(name)); err != nil {
			return err
		}
	}
	for _, bucket := range buckets {
		for _, entry := range slices.Backward(bucket) {
			if err := visit(entry.key.String(), entry.enc); err != nil {
				return err
			}
		}
	}
	if w != nil {
		buf.WriteByte('\n')
		_, err = buf.WriteTo(w)
	}
	return err
}

func (enc *Encoding) addSeries(ids map[int][]string, name string) {
	id := -1 // Bitstream encodings share the CORE block.
	switch enc.ID {
	case EncodingNull, EncodingConstByte, EncodingConstInt:
		return
	case EncodingHuffman:
		if len(enc.Symbols) == 1 {
			return // Constant value stored in the header.
		}
	case EncodingExternal, EncodingByteArrayStop, EncodingVarintUnsigned, EncodingVarintSigned:
		id = int(enc.ExternalID)
	case EncodingByteArrayLen:
		enc.LenEnc.addSeries(ids, name)
		enc.ValEnc.addSeries(ids, name)
		return
	case EncodingXPack, EncodingXDelta:
		enc.SubEnc.addSeries(ids, name)
		return
	case EncodingXRLE:
		enc.LenSubEnc.addSeries(ids, name)
		enc.LitSubEnc.addSeries(ids, name)
		return
	}
	if id >= -1 && !slices.Contains(ids[id], name) {
		ids[id] = slices.Insert(ids[id], 0, name)
	}
}

func (enc *Encoding) describe(b *bytes.Buffer) error {
	switch enc.ID {
	case EncodingExternal:
		fmt.Fprintf(b, "EXTERNAL(id=%d)", enc.ExternalID)
	case EncodingByteArrayStop:
		fmt.Fprintf(b, "BYTE_ARRAY_STOP(stop=%d,id=%d)", enc.StopByte, enc.ExternalID)
	case EncodingByteArrayLen:
		b.WriteString("BYTE_ARRAY_LEN(len_codec={")
		if err := enc.LenEnc.describe(b); err != nil {
			return err
		}
		b.WriteString("},val_codec={")
		if err := enc.ValEnc.describe(b); err != nil {
			return err
		}
		b.WriteByte('}') // htslib omits the final parenthesis.
	case EncodingBeta:
		fmt.Fprintf(b, "BETA(offset=%d, nbits=%d)", enc.Offset, enc.NumBits)
	case EncodingSubexp:
		fmt.Fprintf(b, "SUBEXP(offset=%d,k=%d)", enc.Offset, enc.K)
	case EncodingGamma:
		fmt.Fprintf(b, "GAMMA(offset=%d)", enc.Offset)
	case EncodingHuffman:
		// The decoder orders codes canonically by length, then symbol.
		if len(enc.Symbols) == 1 {
			fmt.Fprintf(b, "HUFFMAN(codes={%d},lengths={%d})", enc.Symbols[0], enc.BitLengths[0])
			return nil
		}
		if len(enc.Symbols) == 0 {
			b.WriteByte('?') // Empty Huffman streams have no describe function.
			return nil
		}
		table, err := enc.huffmanDecoder()
		if err != nil {
			return err
		}
		b.WriteString("HUFFMAN(codes={")
		for i, code := range table.codes {
			if i > 0 {
				b.WriteByte(',')
			}
			fmt.Fprint(b, code.symbol)
		}
		b.WriteString("},lengths={")
		for i, code := range table.codes {
			if i > 0 {
				b.WriteByte(',')
			}
			fmt.Fprint(b, code.length)
		}
		b.WriteString("})")
	default:
		b.WriteByte('?') // htslib codecs without a describe function.
	}
	return nil
}
