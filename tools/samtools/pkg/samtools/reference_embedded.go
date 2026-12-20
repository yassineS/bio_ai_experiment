package samtools

import (
	"bytes"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/hfile"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func embeddedReference(path string, o ReferenceOptions, diag io.Writer, emit func(tid int, name string, bases []byte) error) error {
	input, _, _ := strings.Cut(path, "##idx##")
	var stream io.Reader = os.Stdin
	if input != "-" {
		f, err := hfile.OpenSeekable(input)
		if err != nil {
			return err
		}
		defer f.Close()
		stream = f
	}
	reader, err := cram.NewReader(stream)
	if err != nil {
		return fmt.Errorf("%w: %w", ErrReferenceFormat, err)
	}
	header, err := reader.ReadSAMHeader()
	if err != nil {
		return err
	}
	if !o.RegionSet && o.Region == "" {
		return extractEmbeddedReference(reader, header, -1, 0, 0, "", emit)
	}

	index, err := loadReferenceIndex(path, true, diag)
	if err != nil {
		return err
	}
	if o.Region == "." || o.Region == "*" {
		return index.emitSpecial(header, o, emit)
	}
	reg, err := referenceRegion(header, o.Region, diag)
	if err != nil {
		return err
	}
	id := reg.RefID

	// Seek to the container of the first slice reaching the start coordinate.
	// When the query follows all slices, htslib starts at the last slice.
	var offset int64 = -1
	for _, entry := range index.crai.Entries {
		if int(entry.RefID) != id {
			continue
		}
		offset = entry.ContainerOffset
		if int64(entry.AlignmentStart)+int64(max(1, entry.AlignmentSpan))-1 >= int64(reg.Region.Beg) {
			break
		}
	}
	if offset < 0 {
		return emit(id, referenceName(header, reg, false), bytes.Repeat([]byte{'N'}, reg.End0-reg.Beg0))
	}
	if err := reader.SeekContainer(offset); err != nil {
		return err
	}
	return extractEmbeddedReference(reader, header, id, reg.Beg0, reg.End0, referenceName(header, reg, true), emit)
}

func extractEmbeddedReference(reader *cram.Reader, header *sam.Header, target, beg, end int, name string, emit func(int, string, []byte) error) error {
	current := -1
	var bases []byte
	if target >= 0 {
		bases = bytes.Repeat([]byte{'N'}, end-beg)
	}
containers:
	for {
		container, err := reader.Next()
		if err == io.EOF {
			break
		}
		if err != nil {
			return err
		}
		slices, err := container.ParseSlices()
		if err != nil {
			return err
		}
		for _, slice := range slices {
			id := int(slice.Header.RefSeqID)
			start := int(slice.Header.AlignmentStart) - 1
			if target >= 0 && (id != target || start >= end) {
				break containers
			}
			if id != -1 && slice.Header.EmbeddedRefID < 0 {
				return ErrReferenceNoEmbedded
			}
			if id != current {
				if target < 0 && current >= 0 {
					if err := emit(current, header.Refs[current].Name, bases); err != nil {
						return err
					}
				}
				if id < -1 || id >= len(header.Refs) {
					return fmt.Errorf("invalid embedded reference ID %d", id)
				}
				current = id
				if target < 0 && id >= 0 {
					ref := header.Refs[id]
					end = int(ref.Length)
					if end <= 0 {
						return fmt.Errorf("invalid length %d for reference %q", end, ref.Name)
					}
					bases = bytes.Repeat([]byte{'N'}, end)
				}
			}
			if id < 0 {
				continue
			}
			if start < 0 {
				return fmt.Errorf("invalid embedded reference start %d for %s", start+1, header.Refs[id].Name)
			}
			block, err := slice.EmbeddedReference()
			if err != nil {
				return err
			}
			left, right := max(beg, start), min(end, start+len(block))
			if left < right {
				copy(bases[left-beg:right-beg], block[left-start:right-start])
			}
		}
	}
	if target >= 0 {
		if current < 0 && beg == 0 {
			name = header.Refs[target].Name
		}
		return emit(target, name, bases)
	}
	if current >= 0 {
		return emit(current, header.Refs[current].Name, bases)
	}
	return nil
}
