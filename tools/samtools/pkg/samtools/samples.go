package samtools

import (
	"bufio"
	"compress/gzip"
	"errors"
	"fmt"
	"hash/fnv"
	"io"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/fasta"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/tabix"
)

// SamplesOptions selects the read-group field and optional metadata columns.
type SamplesOptions struct {
	Tag                        string
	Header, Index, CustomIndex bool
	References                 []string
	OutputPath                 string
}

// sampleOrder reproduces HTSlib 1.25's string-set iteration order. Bucket
// positions, including displacement during table growth, are visible on stdout.
func sampleOrder(values []string) []string {
	var slots []int
	place := func(id int) int {
		h := fnv.New32a()
		h.Write([]byte(values[id-1]))
		mask := len(slots) - 1
		pos := int(h.Sum32()) & mask
		for step := 1; slots[pos] != 0; step++ {
			pos = (pos + step) & mask
		}
		slots[pos] = id
		return pos
	}
	for i := range values {
		if i >= int(float64(len(slots))*0.77+0.5) {
			old := slots
			slots = make([]int, max(4, len(old)*2))
			for j, id := range old {
				old[j] = 0
				for id != 0 {
					pos := place(id)
					if pos >= len(old) {
						break
					}
					id, old[pos] = old[pos], 0
				}
			}
		}
		place(i + 1)
	}
	var result []string
	for _, id := range slots {
		if id != 0 {
			result = append(result, values[id-1])
		}
	}
	return result
}

func sampleValues(h *sam.Header, tag string) []string {
	seen := make(map[string]bool)
	var values []string
	for _, line := range h.Lines {
		if line.Tag != "RG" {
			continue
		}
		for _, f := range line.Fields {
			if f.Tag == tag {
				if !seen[f.Value] {
					values = append(values, f.Value)
					seen[f.Value] = true
				}
				break
			}
		}
	}
	if len(values) == 0 {
		return []string{"."}
	}
	return sampleOrder(values)
}

// openAlignmentIndex stops at the first existing sidecar, including when
// it is corrupt. The returned stream is decompressed for all formats.
func openAlignmentIndex(path, custom string, isCRAM bool) (io.ReadCloser, error) {
	if custom != "" {
		return iohelper.OpenReader(custom)
	}
	suffixes := []string{".csi", ".bai"}
	if isCRAM {
		suffixes = []string{".crai"}
	}
	base := strings.TrimSuffix(path, filepath.Ext(path))
	for _, suffix := range suffixes {
		f, err := iohelper.OpenReader(path + suffix)
		if err == nil || !os.IsNotExist(err) {
			return f, err
		}
		if base != path {
			f, err = iohelper.OpenReader(base + suffix)
			if err == nil || !os.IsNotExist(err) {
				return f, err
			}
		}
	}
	return nil, fmt.Errorf("cannot load index for %s", path)
}

func sampleIndexed(path, custom string, isCRAM bool) bool {
	f, err := openAlignmentIndex(path, custom, isCRAM)
	if err != nil {
		return false
	}
	defer f.Close()
	br := bufio.NewReader(f)
	if isCRAM {
		_, err := cram.ReadCRAIText(br)
		return err == nil
	}
	magic, err := br.Peek(4)
	if err != nil {
		return false
	}
	switch string(magic) {
	case "BAI\x01":
		_, err = bam.ReadBAI(br)
	case "CSI\x01":
		_, err = tabix.ReadCSI(br)
	case "TBI\x01":
		_, err = tabix.Read(br)
	default:
		return false
	}
	return err == nil
}

type sampleReference struct {
	path    string
	entries []fasta.IndexEntry
}

func (r sampleReference) matches(h *sam.Header) bool {
	if len(r.entries) != len(h.Refs) {
		return false
	}
	for i, e := range r.entries {
		if h.Refs[i].Name != e.Name || int64(h.Refs[i].Length) != e.Length {
			return false
		}
	}
	return true
}

// Samples reads paths from args or a line-oriented list, reporting distinct
// sample values once per alignment file.
func Samples(args []string, list io.Reader, out io.Writer, o SamplesOptions) (err error) {
	if len(o.Tag) != 2 {
		return fmt.Errorf("expected a two-character read group tag")
	}
	var refs []sampleReference
	for _, path := range o.References {
		if _, err := os.Stat(path); err != nil {
			return err
		}
		if _, err := os.Stat(path + ".fai"); os.IsNotExist(err) {
			if err := FaidxBuild(path, FaidxOptions{}); err != nil {
				return err
			}
		}
		idx, err := fasta.LoadIndex(path + ".fai")
		if err != nil {
			return err
		}
		refs = append(refs, sampleReference{path, idx.Entries()})
	}
	// Complete option validation before truncating the output.
	if o.OutputPath != "" {
		var f *os.File
		f, err = os.Create(o.OutputPath)
		if err != nil {
			return err
		}
		out = f
		defer func() { err = errors.Join(err, f.Close()) }()
	}
	if o.Header {
		line := "#" + o.Tag + "\tPATH"
		if o.Index {
			line += "\tINDEX"
		}
		if len(refs) > 0 {
			line += "\tREFERENCE"
		}
		if _, err := fmt.Fprintln(out, line); err != nil {
			return err
		}
	}
	emit := func(path, index string) error {
		if path == "" || o.CustomIndex && index == "" {
			return fmt.Errorf("missing alignment or index path")
		}
		input, inline, _ := strings.Cut(path, "##idx##")
		if input == "" {
			return fmt.Errorf("missing alignment path")
		}
		if !o.CustomIndex {
			index = inline
		}
		rd, err := alnio.OpenReader(input, "")
		if err != nil {
			return err
		}
		defer rd.Close()
		hdr := rd.Header()
		tail := "\t" + path
		if o.Index {
			_, isCRAM := rd.(interface{ SetReferenceFASTA(string) error })
			if sampleIndexed(input, index, isCRAM) {
				tail += "\tY"
			} else {
				tail += "\tN"
			}
		}
		if len(refs) > 0 {
			match := "."
			for i := len(refs) - 1; i >= 0; i-- {
				if refs[i].matches(hdr) {
					match = refs[i].path
					break
				}
			}
			tail += "\t" + match
		}
		for _, s := range sampleValues(hdr, o.Tag) {
			if _, err := fmt.Fprintln(out, s+tail); err != nil {
				return err
			}
		}
		return nil
	}
	if len(args) == 0 {
		br := bufio.NewReader(list)
		list = br
		if magic, _ := br.Peek(2); string(magic) == "\x1f\x8b" {
			gz, err := gzip.NewReader(br)
			if err != nil {
				return err
			}
			defer gz.Close()
			list = gz
		}
		sc := bufio.NewScanner(list)
		for sc.Scan() {
			path, index := sc.Text(), ""
			if o.CustomIndex {
				path, index, _ = strings.Cut(path, "\t")
			}
			if err := emit(path, index); err != nil {
				return err
			}
		}
		return sc.Err()
	}
	n := len(args)
	if o.CustomIndex {
		if n%2 != 0 {
			return fmt.Errorf("expected an index path per alignment")
		}
		n /= 2
	}
	for i, path := range args[:n] {
		idx := ""
		if o.CustomIndex {
			idx = args[n+i]
		}
		if err := emit(path, idx); err != nil {
			return err
		}
	}
	return nil
}
