package samtools

import (
	"bufio"
	"bytes"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/tabix"
)

// IndexOptions configures the index builder. The zero value selects the
// .bai default; setting SelectCSI requests a coordinate-sorted index
// (.csi), which is required for reference sequences longer than the BAI
// 2^29 bp ceiling.
type IndexOptions struct {
	// SelectCSI requests a .csi index (>512Mb chromosomes).
	SelectCSI bool
	// CSIMinShift is the CSI bin-hierarchy min_shift; it is honoured only
	// when SelectCSI is true. Zero (or any non-positive value) selects the
	// htslib default of 14.
	CSIMinShift int
	// Diagnostics receives warnings for recoverable input conditions.
	Diagnostics io.Writer
	// Threads controls parallel BGZF decompression.
	Threads int
}

func indexCSISettings(h *sam.Header, opts IndexOptions) (int32, int32) {
	var longest int64
	for _, ref := range h.Refs {
		longest = max(longest, int64(ref.Length))
	}
	return indexCSIForLength(longest, opts)
}

func indexCSIForLength(longest int64, opts IndexOptions) (int32, int32) {
	shift := int32(opts.CSIMinShift)
	if shift <= 0 {
		shift = bam.DefaultCSIMinShift
	}
	// Avoid overflowing the nine-level capacity calculation for a
	// large minimum shift. Ordinary BAM references fit in the root.
	if shift > 35 {
		var depth int32
		for shift+depth*3 <= 59 && longest > (int64(1)<<(shift+depth*3))-256 {
			depth++
		}
		return shift, depth
	}
	return tabix.AdjustCSISettings(longest, shift)
}

// Index builds a BAI or CSI from a sorted BGZF BAM or SAM stream.
func Index(in io.Reader, out io.Writer, opts IndexOptions) error {
	if opts.SelectCSI && opts.CSIMinShift > 62 {
		return fmt.Errorf("invalid min_shift %d", opts.CSIMinShift)
	}
	// Both BAM and compressed SAM have a BGZF header. Inspect the decoded
	// magic and replay the consumed compressed bytes, including read-ahead.
	var prefix bytes.Buffer
	z, err := bgzf.NewReader(io.TeeReader(in, &prefix))
	if err != nil {
		return err
	}
	var magic [4]byte
	_, err = io.ReadFull(z, magic[:])
	z.Close()
	if err != nil && err != io.ErrUnexpectedEOF {
		return fmt.Errorf("not BGZF compressed: %w", err)
	}
	src := io.MultiReader(&prefix, in)
	if string(magic[:]) != "BAM\x01" {
		return indexBGZFSAM(src, out, opts)
	}
	br, err := sam.NewBAMReaderThreaded(src, opts.Threads)
	if err != nil {
		return err
	}
	defer br.Close()
	hdr := br.Header()
	if opts.SelectCSI {
		minShift, depth := indexCSISettings(hdr, opts)
		idx, err := bam.BuildCSI(br, len(hdr.Refs), minShift, depth)
		if err != nil {
			return err
		}
		return bam.WriteCSI(out, idx)
	}
	idx, err := BuildBAI(br, len(hdr.Refs))
	if err != nil {
		return err
	}
	return bam.WriteBAI(out, idx)
}

// BuildBAI is preserved as a thin delegation to pkg/htsgo/bam.BuildBAI
// for backwards compatibility with any external caller importing the
// samtools package directly. The real implementation moved to the
// htsgo/bam package in PR-D.
func BuildBAI(br *sam.BAMReader, numRefs int) (*bam.BAIIndex, error) {
	return bam.BuildBAI(br, numRefs)
}

// IndexFiles resolves the legacy second positional destination before
// processing a batch. An existing alignment must never become an output.
func IndexFiles(paths []string, output string, multiple bool, opts IndexOptions) error {
	if len(paths) == 2 && output == "" && indexDestination(paths[1]) {
		output = paths[1]
		paths = paths[:1]
	}
	if len(paths) > 1 {
		if !multiple {
			return fmt.Errorf("use -M to enable indexing more than one alignment file")
		}
		if output != "" {
			return fmt.Errorf("can't use -o with multiple input alignment files")
		}
	}
	for _, path := range paths {
		if err := IndexFile(path, output, opts); err != nil {
			return fmt.Errorf("%s: %w", path, err)
		}
	}
	return nil
}

func indexDestination(path string) bool {
	if path == "-" {
		return true
	}
	info, err := os.Stat(path)
	if err != nil {
		return os.IsNotExist(err)
	}
	if !info.Mode().IsRegular() {
		return false
	}
	f, err := iohelper.OpenReader(path)
	if err != nil {
		return false
	}
	defer f.Close()
	r := bufio.NewReader(f)
	head, err := r.Peek(4)
	if err != nil {
		return false
	}
	switch string(head) {
	case "BAI\x01", "CSI\x01", "TBI\x01":
		return true
	}
	line, err := r.ReadSlice('\n')
	if err != nil && err != io.EOF {
		return false
	}
	cols := strings.Split(strings.TrimSpace(string(line)), "\t")
	switch {
	case strings.HasSuffix(path, ".fai") && len(cols) == 5, strings.HasSuffix(path, ".fqi") && len(cols) == 6:
		cols = cols[1:]
	case len(cols) == 6:
	default:
		return false
	}
	for _, s := range cols {
		if _, err := strconv.ParseInt(s, 10, 64); err != nil {
			return false
		}
	}
	return true
}

// IndexFile writes a CRAI for CRAM or a BAI/CSI for BGZF BAM or SAM.
// A dash selects standard input or output. Named indexes are installed
// atomically so a failed build leaves the original index intact.
func IndexFile(inPath, outPath string, opts IndexOptions) error {
	in, err := iohelper.OpenRaw(inPath)
	if err != nil {
		return err
	}
	defer in.Close()
	format, src, err := iohelper.DetectFormat(in)
	if err != nil {
		return err
	}
	if outPath == "" {
		switch {
		case format == iohelper.FormatCRAM:
			outPath = inPath + ".crai"
		case opts.SelectCSI:
			outPath = inPath + ".csi"
		default:
			outPath = inPath + ".bai"
		}
	}
	write := func(w io.Writer) error {
		if format == iohelper.FormatCRAM {
			entries, err := cram.BuildCRAI(src)
			if err != nil {
				return err
			}
			return cram.WriteCRAI(w, entries)
		}
		if f, ok := in.(*os.File); ok && opts.Diagnostics != nil && format == iohelper.FormatBAM {
			if st, err := f.Stat(); err == nil && st.Mode().IsRegular() && st.Size() >= int64(len(bgzf.EOFBlock)) {
				tail := make([]byte, len(bgzf.EOFBlock))
				if _, err := f.ReadAt(tail, st.Size()-int64(len(tail))); err == nil && !bytes.Equal(tail, bgzf.EOFBlock) {
					fmt.Fprintln(opts.Diagnostics, "[W::bam_hdr_read] EOF marker is absent. The input is probably truncated")
				}
			}
		}
		return Index(src, w, opts)
	}
	if outPath == "-" {
		return write(os.Stdout)
	}
	if inPath == outPath {
		return fmt.Errorf("index destination is the input file")
	}
	tmp, err := os.CreateTemp(filepath.Dir(outPath), ".idx.tmp.")
	if err != nil {
		return err
	}
	defer os.Remove(tmp.Name())
	err = write(tmp)
	closeErr := tmp.Close()
	if err != nil {
		return err
	}
	if closeErr != nil {
		return closeErr
	}
	return os.Rename(tmp.Name(), outPath)
}
