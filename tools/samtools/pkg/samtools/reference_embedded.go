package samtools

import (
	"bytes"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/hfile"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/region"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func embeddedReference(path, spec string, emit func(tid int, name string, bases []byte) error) error {
	input, indexPath, explicitIndex := strings.Cut(path, "##idx##")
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
		return err
	}
	header, err := reader.ReadSAMHeader()
	if err != nil {
		return err
	}
	if spec == "" {
		return extractEmbeddedReference(reader, header, -1, 0, 0, "", emit)
	}

	if !explicitIndex {
		indexPath = input + ".crai"
	}
	index, err := loadEmbeddedReferenceIndex(indexPath)
	if ext := filepath.Ext(input); errors.Is(err, os.ErrNotExist) && !explicitIndex && ext != "" {
		index, err = loadEmbeddedReferenceIndex(strings.TrimSuffix(input, ext) + ".crai")
	}
	if err != nil {
		return fmt.Errorf("failed to load the index: %w", err)
	}
	reg := region.Region{Chrom: spec, Beg: 1}
	id := header.RefIndex(spec)
	if id < 0 {
		reg, err = region.ParseRegion(spec)
		if err != nil {
			return fmt.Errorf("failed to parse region %q: %w", spec, err)
		}
		id = header.RefIndex(reg.Chrom)
		if id < 0 {
			return fmt.Errorf("failed to parse region %q: unknown reference %q", spec, reg.Chrom)
		}
	}
	ref := header.Refs[id]
	length := int(ref.Length)
	if length <= 0 {
		return fmt.Errorf("invalid length %d for reference %q", length, ref.Name)
	}
	end := reg.End
	if end == 0 {
		end = length
	}
	beg := min(reg.Beg-1, length)
	name := ref.Name
	if reg.Beg > 1 || end < length {
		name = fmt.Sprintf("%s:%d-%d", name, reg.Beg, end)
	}

	// Seek to the container of the first slice reaching the start coordinate.
	// When the query follows all slices, htslib starts at the last slice.
	var offset int64 = -1
	for _, entry := range index.Entries {
		if int(entry.RefID) != id {
			continue
		}
		offset = entry.ContainerOffset
		if int64(entry.AlignmentStart)+int64(max(1, entry.AlignmentSpan))-1 >= int64(reg.Beg) {
			break
		}
	}
	if offset < 0 {
		if reg.Beg == 1 {
			name = ref.Name
		}
		return emit(id, name, bytes.Repeat([]byte{'N'}, min(length, end)-beg))
	}
	if err := reader.SeekContainer(offset); err != nil {
		return err
	}
	return extractEmbeddedReference(reader, header, id, beg, min(length, end), name, emit)
}

func loadEmbeddedReferenceIndex(path string) (*cram.CRAIIndex, error) {
	data, err := hfile.ReadFile(path)
	if err != nil {
		return nil, err
	}
	if bytes.HasPrefix(data, []byte{0x1f, 0x8b}) {
		return cram.ReadCRAI(bytes.NewReader(data))
	}
	return cram.ReadCRAIText(bytes.NewReader(data))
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
				return fmt.Errorf("CRAM file has slice without embedded reference")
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
