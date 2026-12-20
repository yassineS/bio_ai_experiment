package samtools

import (
	"fmt"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

var recordFilterFlags = map[string]uint16{
	"flag.paired":        sam.FlagPaired,
	"flag.proper_pair":   sam.FlagProperPair,
	"flag.unmap":         sam.FlagUnmapped,
	"flag.munmap":        sam.FlagMateUnmapped,
	"flag.reverse":       sam.FlagReverse,
	"flag.mreverse":      sam.FlagMateReverse,
	"flag.read1":         sam.FlagRead1,
	"flag.read2":         sam.FlagRead2,
	"flag.secondary":     sam.FlagSecondary,
	"flag.qcfail":        sam.FlagQCFail,
	"flag.dup":           sam.FlagDuplicate,
	"flag.supplementary": sam.FlagSupplementary,
}

var filterNumericFields = map[string]func(*sam.Record) int64{
	"endpos": func(r *sam.Record) int64 {
		if r.IsUnmapped() {
			return r.Pos
		}
		return r.Pos - 1 + int64(max(1, r.Cigar.ReferenceLength()))
	},
	"flag":   func(r *sam.Record) int64 { return int64(r.Flag) },
	"hclen":  func(r *sam.Record) int64 { return filterClipLength(r.Cigar, sam.CigarHardClip) },
	"mapq":   func(r *sam.Record) int64 { return int64(r.MapQ) },
	"mpos":   func(r *sam.Record) int64 { return r.PNext },
	"ncigar": func(r *sam.Record) int64 { return int64(len(r.Cigar)) },
	"pnext":  func(r *sam.Record) int64 { return r.PNext },
	"pos":    func(r *sam.Record) int64 { return r.Pos },
	"qlen":   func(r *sam.Record) int64 { return int64(r.Cigar.QueryLength()) },
	"rlen":   func(r *sam.Record) int64 { return int64(r.Cigar.ReferenceLength()) },
	"sclen":  func(r *sam.Record) int64 { return filterClipLength(r.Cigar, sam.CigarSoftClip) },
	"tlen":   func(r *sam.Record) int64 { return r.TLen },
}

var filterStringFields = map[string]func(*sam.Record) string{
	"cigar": func(r *sam.Record) string { return r.Cigar.String() },
	"qname": func(r *sam.Record) string { return r.QName },
	"qual": func(r *sam.Record) string {
		if len(r.Qual) == 0 && r.Seq != "*" {
			return strings.Repeat("\xff", r.SeqLength())
		}
		return string(r.Qual)
	},
	"seq": func(r *sam.Record) string {
		r.MaterialiseSeq()
		if r.Seq == "*" {
			return ""
		}
		return strings.ToUpper(r.Seq)
	},
}

func filterField(name string, h *sam.Header) (filterTerm, error) {
	if mask, ok := recordFilterFlags[name]; ok {
		return filterTerm{run: func(r *sam.Record) (filterValue, error) {
			return filterNumber(float64(r.Flag & mask)), nil
		}}, nil
	}
	if lookup, ok := filterNumericFields[name]; ok {
		return filterTerm{run: func(r *sam.Record) (filterValue, error) {
			return filterNumber(float64(lookup(r))), nil
		}}, nil
	}
	if lookup, ok := filterStringFields[name]; ok {
		return filterTerm{run: func(r *sam.Record) (filterValue, error) {
			return filterText(lookup(r)), nil
		}}, nil
	}
	switch name {
	case "rname", "mrname", "rnext", "refid", "mrefid":
		return filterReferenceField(name, h), nil
	case "library":
		libraries := make(map[string]string)
		if h != nil {
			for _, group := range h.ReadGroups {
				for _, field := range group.Extra {
					if field.Tag == "LB" {
						libraries[group.ID] = field.Value
						break
					}
				}
			}
		}
		return filterTerm{run: func(r *sam.Record) (filterValue, error) {
			group, _ := r.GetAux("RG")
			id, _ := group.String()
			return filterText(libraries[id]), nil
		}}, nil
	default:
		return filterTerm{}, fmt.Errorf("unknown field %q", name)
	}
}

func filterReferenceField(name string, h *sam.Header) filterTerm {
	refs := make(map[string]int)
	if h != nil {
		for i, ref := range h.Refs {
			refs[ref.Name] = i
		}
		for i, ref := range h.Refs {
			for _, field := range ref.Extra {
				if field.Tag == "AN" {
					for alias := range strings.SplitSeq(field.Value, ",") {
						if _, exists := refs[alias]; !exists {
							refs[alias] = i
						}
					}
				}
			}
		}
	}
	mate := name == "mrname" || name == "rnext" || name == "mrefid"
	numeric := name == "refid" || name == "mrefid"
	return filterTerm{run: func(r *sam.Record) (filterValue, error) {
		ref := r.RName
		if mate && r.RNext != "=" {
			ref = r.RNext
		}
		id, ok := refs[ref]
		if numeric {
			if !ok {
				id = -1
			}
			return filterNumber(float64(id)), nil
		}
		if !ok {
			return filterText("*"), nil
		}
		return filterText(h.Refs[id].Name), nil
	}}
}

func filterClipLength(cigar sam.Cigar, op uint32) int64 {
	if len(cigar) == 0 {
		return 0
	}
	left, right := 0, len(cigar)-1
	if op == sam.CigarSoftClip {
		if right > 0 && cigar[0].Op() == sam.CigarHardClip && cigar[1].Op() == op {
			left++
		}
		if right > 0 && cigar[right].Op() == sam.CigarHardClip {
			right--
		}
	}
	var n int64
	if cigar[left].Op() == op {
		n = int64(cigar[left].Length())
	}
	if right > left && cigar[right].Op() == op {
		n += int64(cigar[right].Length())
	}
	return n
}

func filterTag(r *sam.Record, tag string) (filterValue, error) {
	aux, ok := r.GetAux(tag)
	if !ok {
		return filterValue{kind: filterNullString}, nil
	}
	var value filterValue
	if n, ok := aux.Int(); ok {
		value = filterNumber(float64(n))
	} else {
		switch aux.Type {
		case 'A', 'Z', 'H':
			s, ok := aux.Value.(string)
			if !ok {
				return filterValue{}, fmt.Errorf("invalid value for auxiliary tag %s", tag)
			}
			value = filterText(s)
		case 'f', 'd':
			n, ok := aux.Value.(float64)
			if !ok {
				return filterValue{}, fmt.Errorf("invalid value for auxiliary tag %s", tag)
			}
			value = filterNumber(n)
		default:
			return filterValue{}, fmt.Errorf("auxiliary tag %s has unsupported type %q", tag, aux.Type)
		}
	}
	value.present = true
	return value, nil
}
