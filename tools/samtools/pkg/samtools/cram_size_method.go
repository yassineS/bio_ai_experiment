package samtools

import "github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"

// These indexes follow samtools' comp_expanded enum. The report uses them to
// break ties between methods with the same compressed byte count.
const (
	cramSizeGzipMin        = 9
	cramSizeGzipMax        = 10
	cramSizeBzip2Level1    = 11
	cramSizeRANS4x8O0      = 20
	cramSizeRANS4x8O1      = 21
	cramSizeRANS4x16O0     = 22
	cramSizeRANSNx16Stripe = 38
	cramSizeRANSNx16Cat    = 39
	cramSizeArithO0        = 40
	cramSizeArithStripe    = 48
	cramSizeArithCat       = 49
	cramSizeArithExt       = 50
	cramSizeTok3RANS       = 51
	cramSizeTok3Arith      = 52
)

var cramSizeMethods = [...]struct {
	code byte
	name string
}{
	{'.', "raw"}, {'g', "gzip"}, {'b', "bzip2"}, {'l', "lzma"},
	{'r', "r4x8"}, {'0', "rNx16"}, {'a', "arith"}, {'f', "fqzcomp"}, {'n', "tok3"},
	cramSizeGzipMin:     {'_', "gzip-min"},
	cramSizeGzipMax:     {'G', "gzip-max"},
	cramSizeBzip2Level1: {'b', "bzip2-1"},
	{'b', "bzip2-2"}, {'b', "bzip2-3"}, {'b', "bzip2-4"}, {'b', "bzip2-5"},
	{'b', "bzip2-6"}, {'b', "bzip2-7"}, {'b', "bzip2-8"}, {'B', "bzip2-9"},
	cramSizeRANS4x8O0:  {'r', "r4x8-o0"},
	cramSizeRANS4x8O1:  {'R', "r4x8-o1"},
	cramSizeRANS4x16O0: {'0', "r4x16-o0"},
	{'1', "r4x16-o1"}, {'0', "r4x16-o0R"}, {'1', "r4x16-o1R"},
	{'0', "r4x16-o0P"}, {'1', "r4x16-o1P"}, {'0', "r4x16-o0PR"}, {'1', "r4x16-o1PR"},
	{'4', "r32x16-o0"}, {'5', "r32x16-o1"}, {'4', "r32x16-o0R"}, {'5', "r32x16-o1R"},
	{'4', "r32x16-o0P"}, {'5', "r32x16-o1P"}, {'4', "r32x16-o0PR"}, {'5', "r32x16-o1PR"},
	cramSizeRANSNx16Stripe: {'8', "rNx16-xo0"},
	cramSizeRANSNx16Cat:    {'2', "rNx16-cat"},
	cramSizeArithO0:        {'a', "arith-o0"},
	{'A', "arith-o1"}, {'a', "arith-o0R"}, {'A', "arith-o1R"},
	{'a', "arith-o0P"}, {'A', "arith-o1P"}, {'a', "arith-o0PR"}, {'A', "arith-o1PR"},
	cramSizeArithStripe: {'a', "arith-stripe"},
	cramSizeArithCat:    {'a', "arith-cat"},
	cramSizeArithExt:    {'a', "arith-ext"},
	cramSizeTok3RANS:    {'n', "tok3-rans"},
	cramSizeTok3Arith:   {'N', "tok3-arith"},
}

// cramSizeMethod classifies the compressed payload by the fields sampled by
// htslib's cram_expand_method, without decompressing it.
func cramSizeMethod(b *cram.Block) (order int, code byte, name string) {
	const (
		coder32OrExternal = 0x04
		stripe            = 0x08
		cat               = 0x20
		rle               = 0x40
		pack              = 0x80
	)

	order = int(b.Method)
	var format byte
	if len(b.Data) > 0 {
		format = b.Data[0]
	}
	// The RLE and PACK flags become bits 1 and 2 in the report index.
	transforms := int(format&(rle|pack)) >> 5
	switch b.Method {
	case cram.CompRaw, cram.CompLZMA, cram.CompFQZComp:
	case cram.CompGzip:
		if len(b.Data) > 8 {
			switch b.Data[8] {
			case 4:
				order = cramSizeGzipMin
			case 2:
				order = cramSizeGzipMax
			}
		}
	case cram.CompBzip2:
		if len(b.Data) > 3 && b.Data[3] >= '1' && b.Data[3] <= '9' {
			order = cramSizeBzip2Level1 + int(b.Data[3]-'1')
		}
	case cram.CompRANS4x8:
		order = cramSizeRANS4x8O0
		if format == 1 {
			order = cramSizeRANS4x8O1
		}
	case cram.CompRANS4x16:
		switch {
		case format&stripe != 0:
			order = cramSizeRANSNx16Stripe
		case format&cat != 0:
			order = cramSizeRANSNx16Cat
		default:
			order = cramSizeRANS4x16O0 + int(format&1) + transforms
			if format&coder32OrExternal != 0 {
				order += 8
			}
		}
	case cram.CompArith:
		switch {
		case format&stripe != 0:
			order = cramSizeArithStripe
		case format&cat != 0:
			order = cramSizeArithCat
		case format&coder32OrExternal != 0:
			order = cramSizeArithExt
		default:
			order = cramSizeArithO0 + int(format&3) + transforms
		}
	case cram.CompNameTok:
		order = cramSizeTok3RANS
		if len(b.Data) > 8 && b.Data[8] == 1 {
			order = cramSizeTok3Arith
		}
	default:
		return len(cramSizeMethods) + int(b.Method), '?', b.Method.String()
	}

	method := cramSizeMethods[order]
	return order, method.code, method.name
}
