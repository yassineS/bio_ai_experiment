package samtools

import (
	"fmt"
	"hash/crc32"
	"slices"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

type checksumAuxTags struct {
	positions map[string]int
	count     int
	wildcard  bool
}

func parseChecksumAuxTags(tags string) (checksumAuxTags, error) {
	selection := checksumAuxTags{
		positions: make(map[string]int),
		wildcard:  strings.HasPrefix(tags, "*"),
	}
	for tags != "" {
		var tag string
		tag, tags, _ = strings.Cut(tags, ",")
		if tag == "*" {
			continue
		}
		if len(tag) != 2 {
			return checksumAuxTags{}, fmt.Errorf("checksum: bad tag string, expected XX,YY,... syntax")
		}
		if !validChecksumAuxTag(tag) {
			return checksumAuxTags{}, fmt.Errorf("checksum: illegal tag ID %q", tag)
		}
		// A repeated selection specifies the final position of that tag.
		selection.positions[tag] = selection.count
		selection.count++
	}
	return selection, nil
}

func validChecksumAuxTag(tag string) bool {
	return len(tag) == 2 && tag[0] >= '0' && tag[0] <= 'z' && tag[1] >= '0' && tag[1] <= 'z'
}

func (selection checksumAuxTags) sum(rec *sam.Record, seqCRC uint32) (uint32, error) {
	if !selection.wildcard && selection.count == 0 {
		return seqCRC, nil
	}
	aux := rec.Aux
	if rec.RawAux != nil {
		var err error
		aux, err = sam.DecodeBAMAux(rec.RawAux)
		if err != nil {
			return 0, err
		}
	}

	var smallSelection [8]*sam.Aux
	picked := smallSelection[:0]
	if selection.wildcard {
		for i := range aux {
			if _, excluded := selection.positions[aux[i].Tag]; !excluded && validChecksumAuxTag(aux[i].Tag) {
				picked = append(picked, &aux[i])
				if len(picked) == 4000 {
					return 0, fmt.Errorf("checksum: too many auxiliary tags")
				}
			}
		}
		slices.SortStableFunc(picked, func(a, b *sam.Aux) int {
			return strings.Compare(a.Tag, b.Tag)
		})
	} else {
		picked = slices.Grow(picked, selection.count)[:selection.count]
		for i := range aux {
			if pos, ok := selection.positions[aux[i].Tag]; ok {
				picked[pos] = &aux[i]
			}
		}
	}

	var smallPayload [128]byte
	payload := smallPayload[:0]
	for _, tag := range picked {
		if tag == nil {
			continue
		}
		field := *tag
		switch field.Type {
		case 'c', 'C', 's', 'S', 'i', 'I':
			// The BAM writer's generic integer path picks the smallest
			// type and uses unsigned types for all nonnegative values.
			field.Type = 'i'
		}
		var err error
		payload, err = sam.AppendBAMAux(payload, field)
		if err != nil {
			return 0, err
		}
	}
	return crc32.Update(seqCRC, crc32.IEEETable, payload), nil
}
