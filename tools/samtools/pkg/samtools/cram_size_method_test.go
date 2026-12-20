package samtools

import (
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
)

func TestCramSizeMethod(t *testing.T) {
	tests := []struct {
		method cram.CompressionMethod
		data   []byte
		order  int
		code   byte
		name   string
	}{
		{cram.CompRaw, nil, 0, '.', "raw"},
		{cram.CompGzip, []byte{0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0}, 1, 'g', "gzip"},
		{cram.CompGzip, []byte{0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 4}, 9, '_', "gzip-min"},
		{cram.CompGzip, []byte{0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 2}, 10, 'G', "gzip-max"},
		{cram.CompBzip2, []byte("BZh"), 2, 'b', "bzip2"},
		{cram.CompBzip2, []byte("BZh1"), 11, 'b', "bzip2-1"},
		{cram.CompBzip2, []byte("BZh6"), 16, 'b', "bzip2-6"},
		{cram.CompBzip2, []byte("BZh9"), 19, 'B', "bzip2-9"},
		{cram.CompLZMA, nil, 3, 'l', "lzma"},
		{cram.CompFQZComp, nil, 7, 'f', "fqzcomp"},
		{cram.CompRANS4x8, []byte{0}, 20, 'r', "r4x8-o0"},
		{cram.CompRANS4x8, []byte{1}, 21, 'R', "r4x8-o1"},
		{cram.CompRANS4x16, []byte{0x00}, 22, '0', "r4x16-o0"},
		{cram.CompRANS4x16, []byte{0x01}, 23, '1', "r4x16-o1"},
		{cram.CompRANS4x16, []byte{0x40}, 24, '0', "r4x16-o0R"},
		{cram.CompRANS4x16, []byte{0x51}, 25, '1', "r4x16-o1R"},
		{cram.CompRANS4x16, []byte{0x80}, 26, '0', "r4x16-o0P"},
		{cram.CompRANS4x16, []byte{0xc1}, 29, '1', "r4x16-o1PR"},
		{cram.CompRANS4x16, []byte{0x04}, 30, '4', "r32x16-o0"},
		{cram.CompRANS4x16, []byte{0xc5}, 37, '5', "r32x16-o1PR"},
		{cram.CompRANS4x16, []byte{0x28}, 38, '8', "rNx16-xo0"},
		{cram.CompRANS4x16, []byte{0xa0}, 39, '2', "rNx16-cat"},
		{cram.CompArith, []byte{0x00}, 40, 'a', "arith-o0"},
		{cram.CompArith, []byte{0x81}, 45, 'A', "arith-o1P"},
		{cram.CompArith, []byte{0xc0}, 46, 'a', "arith-o0PR"},
		{cram.CompArith, []byte{0x2c}, 48, 'a', "arith-stripe"},
		{cram.CompArith, []byte{0x24}, 49, 'a', "arith-cat"},
		{cram.CompArith, []byte{0x04}, 50, 'a', "arith-ext"},
		{cram.CompNameTok, []byte{0, 0, 0, 0, 0, 0, 0, 0, 0}, 51, 'n', "tok3-rans"},
		{cram.CompNameTok, []byte{0, 0, 0, 0, 0, 0, 0, 0, 1}, 52, 'N', "tok3-arith"},
		{cram.CompressionMethod(9), nil, 62, '?', "unknown(9)"},
	}
	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			block := cram.Block{Method: tt.method, Data: tt.data}
			order, code, name := cramSizeMethod(&block)
			if order != tt.order || code != tt.code || name != tt.name {
				t.Errorf("method %v, data %x: got (%d, %q, %q), want (%d, %q, %q)",
					tt.method, tt.data, order, code, name, tt.order, tt.code, tt.name)
			}
		})
	}
}
