package bcftools

import (
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/tabix"
)

type indexCount struct {
	records uint64
	known   bool
}

// readIndexCounts reads the second chunk of the metadata pseudo-bin.
// Its virtual offsets are mapped and unmapped counts, not file positions.
func readIndexCounts(path string) ([]string, []indexCount, error) {
	if strings.HasSuffix(path, ".tbi") {
		idx, err := tabix.ReadFile(path)
		if err != nil {
			return nil, nil, err
		}
		counts := make([]indexCount, len(idx.Refs))
		for i, ref := range idx.Refs {
			for _, bin := range ref.Bins {
				if bin.ID == tabix.MetaBinID && len(bin.Chunks) >= 2 {
					counts[i] = indexCount{uint64(bin.Chunks[1].Beg), true}
				}
			}
		}
		return idx.Names, counts, nil
	}
	idx, err := tabix.ReadCSIFile(path)
	if err != nil {
		return nil, nil, err
	}
	counts := make([]indexCount, len(idx.Refs))
	for i, ref := range idx.Refs {
		for _, bin := range ref.Bins {
			if bin.ID == idx.BinLimit()+1 && len(bin.Chunks) >= 2 {
				counts[i] = indexCount{uint64(bin.Chunks[1].Beg), true}
			}
		}
	}
	return idx.Names, counts, nil
}

// IndexStats reports indexed counts for VCF or BCF without scanning the records.
func IndexStats(path string, out io.Writer, total, all bool) error {
	data, index, explicit := strings.Cut(path, "##idx##")
	standalone := !explicit && (strings.HasSuffix(path, ".csi") || strings.HasSuffix(path, ".tbi"))
	if standalone {
		data, index = path[:len(path)-4], path
	} else if !explicit {
		index = data + ".csi"
		if _, err := os.Stat(index); os.IsNotExist(err) {
			index = data + ".tbi"
		}
	}
	names, counts, err := readIndexCounts(index)
	if err != nil {
		return err
	}
	if total {
		var sum uint64
		for _, c := range counts {
			sum += c.records
		}
		_, err = fmt.Fprintln(out, sum)
		return err
	}
	lengths := map[string]int64{}
	in, err := iohelper.OpenReader(data)
	if err != nil && !(standalone && os.IsNotExist(err)) {
		return err
	}
	if err == nil {
		defer in.Close()
		hdr, err := readAnyHeader(in)
		if err != nil {
			return err
		}
		for _, line := range hdr.MetaInfo {
			if !strings.HasPrefix(line, "##contig=") {
				continue
			}
			_, id := structuredID(line)
			lengths[id] = maxContigLenFromMeta([]string{line})
		}
		if len(names) == 0 {
			order := contigOrder(hdr)
			names = make([]string, len(order))
			for name, i := range order {
				names[i] = name
			}
		}
	}
	for i, c := range counts {
		if c.records == 0 && !all {
			continue
		}
		name, length, n := "n/a", ".", "."
		if i < len(names) {
			name = names[i]
		}
		if l := lengths[name]; l > 0 {
			length = strconv.FormatInt(l, 10)
		}
		if c.known {
			n = strconv.FormatUint(c.records, 10)
		}
		if _, err := fmt.Fprintf(out, "%s\t%s\t%s\n", name, length, n); err != nil {
			return err
		}
	}
	return nil
}
