// Checksum record sanitization is adapted from samtools bam_mate.c.
// Copyright (C) 2009, 2011-2017, 2019, 2022, 2024, 2026 Genome Research Ltd.
// Portions copyright (C) 2011 Broad Institute.
// Portions copyright (C) 2012 Peter Cock, The James Hutton Institute.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

package samtools

import (
	"fmt"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

type checksumSanitizeFlags uint8

const (
	sanitizePos checksumSanitizeFlags = 1 << iota
	sanitizeMapQ
	sanitizeUnmap
	sanitizeCigar
	sanitizeAux
	sanitizeCigarDuplicates
	sanitizeCigarMatch
)

func checksumSanitizer(spec string, h *sam.Header) (func(*sam.Record) error, error) {
	flags, err := parseChecksumSanitize(spec)
	if err != nil || flags == 0 {
		return nil, err
	}
	var lengths map[string]int64
	if flags&(sanitizePos|sanitizeCigar) != 0 {
		if h == nil {
			return nil, fmt.Errorf("checksum sanitization requires a SAM header")
		}
		lengths = make(map[string]int64, len(h.Refs))
		for _, ref := range h.Refs {
			lengths[ref.Name] = int64(ref.Length)
		}
	}
	return func(rec *sam.Record) error {
		refLength, hasRef := lengths[rec.RName]
		if flags&sanitizePos != 0 && !hasRef {
			rec.Pos = 0
			rec.RName = ""
			if rec.RNext == "=" {
				rec.RNext = ""
			}
			if flags&sanitizeUnmap != 0 {
				rec.Flag |= sam.FlagUnmapped
			}
		}
		if flags&sanitizeCigar != 0 && rec.IsMapped() {
			switch {
			case rec.Pos <= 0 && flags&sanitizeUnmap != 0:
				rec.Flag |= sam.FlagUnmapped
			case rec.Pos-1 >= refLength && flags&sanitizeUnmap != 0:
				rec.Flag |= sam.FlagUnmapped
				if flags&sanitizePos != 0 {
					if rec.RNext == "=" {
						rec.RNext = rec.RName
					}
					rec.RName, rec.Pos = "", 0
				}
			case bamEndposExcl0(rec) > refLength:
				trimChecksumCigar(rec, refLength)
			}
		}
		if rec.IsUnmapped() {
			if flags&sanitizeCigar != 0 {
				rec.Cigar = nil
			}
			if flags&sanitizeMapQ != 0 {
				rec.MapQ = 0
			}
			if flags&sanitizeAux != 0 {
				if rec.RawAux != nil {
					aux, err := sam.DecodeBAMAux(rec.RawAux)
					if err != nil {
						return fmt.Errorf("sanitize auxiliary tags of read %q: %w", rec.QName, err)
					}
					rec.RawAux, rec.Aux = nil, aux
				}
				rec.Aux = stripAuxTags(rec.Aux, "NM", "MD", "CG", "SM")
				rec.InvalidateAuxIndex()
			}
		} else if flags&sanitizeCigarDuplicates != 0 {
			compactChecksumCigar(rec, flags&sanitizeCigarMatch != 0)
		}
		return nil
	}, nil
}

func parseChecksumSanitize(spec string) (checksumSanitizeFlags, error) {
	if spec == "" {
		return 0, nil
	}
	const on = sanitizeMapQ | sanitizeUnmap | sanitizeCigar | sanitizeAux
	const all = sanitizePos | on | sanitizeCigarDuplicates
	var flags checksumSanitizeFlags
	options := strings.Split(spec, ",")
	for i, option := range options {
		switch {
		case option == "" && i < len(options)-1:
			continue
		case strings.HasPrefix(option, "all"), strings.HasPrefix(option, "*"):
			flags = all
		case strings.HasPrefix(option, "none"), strings.HasPrefix(option, "off"):
			flags = 0
		case strings.HasPrefix(option, "on"):
			flags = on
		case strings.HasPrefix(option, "pos"):
			flags |= sanitizePos
		case strings.HasPrefix(option, "mqual"):
			flags |= sanitizeMapQ
		case strings.HasPrefix(option, "unmap"):
			flags |= sanitizeUnmap
		case strings.HasPrefix(option, "cigdup"):
			flags |= sanitizeCigarDuplicates
		case strings.HasPrefix(option, "cigarx"):
			flags |= sanitizeCigarMatch | sanitizeCigarDuplicates
		case strings.HasPrefix(option, "cigar"):
			flags |= sanitizeCigar
		case strings.HasPrefix(option, "aux"):
			flags |= sanitizeAux
		default:
			return 0, fmt.Errorf("sanitize: unrecognised keyword %q", option)
		}
	}
	return flags, nil
}

func trimChecksumCigar(rec *sam.Record, referenceLength int64) {
	remaining := referenceLength - (rec.Pos - 1)
	for i, run := range rec.Cigar {
		switch run.Op() {
		case sam.CigarMatch, sam.CigarDeletion, sam.CigarSkipped, sam.CigarEqual, sam.CigarMismatch:
		default:
			continue
		}
		length := int64(run.Length())
		if length <= remaining {
			remaining -= length
			continue
		}
		if remaining <= 0 {
			rec.Flag |= sam.FlagUnmapped
			rec.Flag &^= sam.FlagProperPair
			rec.Cigar = rec.Cigar[:i]
			return
		}
		cigar := append(rec.Cigar[:i:i],
			sam.CigarOp(uint32(remaining)<<4|run.Op()),
			sam.CigarOp(uint32(length-remaining)<<4|sam.CigarSoftClip),
		)
		for _, tail := range rec.Cigar[i+1:] {
			if tail.Op() == sam.CigarHardClip {
				cigar = append(cigar, tail)
			} else {
				last := len(cigar) - 1
				cigar[last] = sam.CigarOp((cigar[last].Length()+tail.Length())<<4 | sam.CigarSoftClip)
			}
		}
		rec.Cigar = cigar
		return
	}
}

func compactChecksumCigar(rec *sam.Record, normalizeMatch bool) {
	const maxRun = (1 << 28) - 1
	var lastOp uint32
	lastLength := 0
	cigar := rec.Cigar[:0]
	for _, run := range rec.Cigar {
		op, length := run.Op(), int(run.Length())
		if length == 0 {
			continue
		}
		if normalizeMatch && (op == sam.CigarEqual || op == sam.CigarMismatch) {
			op = sam.CigarMatch
		}
		if len(cigar) == 0 || op != lastOp {
			cigar = append(cigar, sam.CigarOp(uint32(length)<<4|op))
		} else if lastLength+length > maxRun {
			cigar[len(cigar)-1] = sam.CigarOp(maxRun<<4 | op)
			// The checksum must see the same 28-bit packed remainder as
			// samtools 1.25, including its overflow behavior.
			length -= maxRun
			cigar = append(cigar, sam.CigarOp(uint32(length)<<4|op))
		} else {
			length += lastLength
			cigar[len(cigar)-1] = sam.CigarOp(uint32(length)<<4 | op)
		}
		if length > 0 {
			lastOp, lastLength = op, length
		}
	}
	rec.Cigar = cigar
}
