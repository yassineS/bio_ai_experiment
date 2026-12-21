package samtools

import (
	"bufio"
	"fmt"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"io"
	"slices"
	"strconv"
	"strings"
)

// PileupFormat controls text pileup selection, annotations and decoding.
type PileupFormat struct {
	Input                                                                AlignmentInput
	Reference, ExcludeFile, Sep, Empty                                   string
	Require, Exclude                                                     *uint16
	CustomIndex, IgnoreRG, Illumina, Mods, NoInsMods, NoEnds, ReverseDel bool
	Cap, NoIns, NoDel                                                    int
	Log                                                                  io.Writer
	fields                                                               []string
	excludedRG                                                           map[string]bool
	admitted                                                             bool
}

// Decode MM deltas on the original strand, then project to stored query offsets.
func pileupMods(r *sam.Record) map[int]string {
	mm := fastaTag(r, "MM")
	if mm == "" {
		mm = fastaTag(r, "Mm")
	}
	if mm == "" {
		return nil
	}
	ml, ok := r.GetAux("ML")
	if !ok {
		ml, ok = r.GetAux("Ml")
	}
	seq := r.Seq
	rev := r.Flag&sam.FlagReverse != 0
	if rev {
		seq = reverseComplement(seq)
	}
	out := map[int]string{}
	k := 0
	for group := range strings.SplitSeq(mm, ";") {
		head, steps, has := strings.Cut(group, ",")
		if !has || len(head) < 3 {
			continue
		}
		base := head[0]
		if base == 'U' {
			base = 'T'
		}
		codes := strings.Split(strings.TrimRight(head[2:], ".?"), "")
		if head[2] >= '0' && head[2] <= '9' {
			codes = []string{"(" + strings.TrimRight(head[2:], ".?") + ")"}
		}
		p := -1
		for raw := range strings.SplitSeq(steps, ",") {
			delta, err := strconv.Atoi(raw)
			if err != nil || delta < 0 {
				return nil
			}
			for p++; p < len(seq); p++ {
				if base == 'N' || upper(seq[p]) == base {
					if delta == 0 {
						break
					}
					delta--
				}
			}
			if p >= len(seq) {
				return nil
			}
			i := p
			if rev {
				i = len(seq) - 1 - p
			}
			for _, code := range codes {
				out[i] += head[1:2] + code
				if ok {
					if k >= len(ml.ArrayValues) {
						return nil
					}
					out[i] += fmt.Sprint(ml.ArrayValues[k])
					k++
				}
			}
		}
	}
	for p, v := range out {
		out[p] = "[" + v + "]"
	}
	return out
}

// SelectFields emits standard columns in SAM order, then tags in request order.
func (o *PileupFormat) SelectFields(fields []string) {
	o.fields = nil
	for _, key := range []string{"QNAME", "FLAG", "RNAME", "POS", "MAPQ", "RNEXT", "PNEXT", "RLEN", "ENDPOS", "BP-5"} {
		if slices.Contains(fields, key) {
			o.fields = append(o.fields, key)
		}
	}
	for _, key := range fields {
		if len(key) == 2 {
			o.fields = append(o.fields, key)
		}
	}
}

func (o *PileupFormat) writeExtra(w *bufio.Writer, events []pileupEvent, minQ uint8) {
	for _, field := range o.fields {
		w.WriteByte('\t')
		first := true
		for i := range events {
			e := &events[i]
			if e.dropped || e.effectiveQual() < minQ || e.qrec == nil {
				continue
			}
			if !first {
				sep := byte(',')
				if len(field) == 2 && o.Sep != "" {
					sep = o.Sep[0]
				}
				w.WriteByte(sep)
			}
			first = false
			r := e.qrec
			var v string
			switch field {
			case "QNAME":
				v = r.QName
			case "FLAG":
				v = strconv.Itoa(int(r.Flag))
			case "RNAME":
				v = r.RName
			case "POS":
				v = strconv.FormatInt(r.Pos, 10)
			case "MAPQ":
				v = strconv.Itoa(int(r.MapQ))
			case "RNEXT":
				v = r.RNext
				if v == "=" {
					v = r.RName
				}
				if v == "" {
					v = "*"
				}
			case "PNEXT":
				v = strconv.FormatInt(r.PNext, 10)
			case "RLEN":
				v = strconv.Itoa(len(r.Seq))
			case "ENDPOS":
				v = strconv.FormatInt(r.EndPosition(), 10)
			case "BP-5":
				pos := int(e.readBP)
				if e.isReverse {
					pos = len(r.Seq) - pos + 1
					if e.kind != pileupEventBase {
						pos++
					}
				}
				v = strconv.Itoa(pos)
			default:
				v = "*"
				if a, ok := r.GetAux(field); ok {
					if a.Type != 'B' {
						if s := a.FormatSAM(); len(s) >= 5 {
							v = s[5:]
						}
					}
				} else if o.Empty != "" {
					v = o.Empty[:1]
				}
			}
			w.WriteString(v)
		}
		if first {
			w.WriteByte('*')
		}
	}
}
