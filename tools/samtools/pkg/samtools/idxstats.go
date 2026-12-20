package samtools

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/cram"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/tabix"
)

// IdxstatsRow is one line of `samtools idxstats` output: reference name,
// reference length in bases, number of mapped reads aligned to it, and
// number of unmapped reads anchored on it (plus, for the trailing "*"
// row, the count of fully unplaced unmapped records).
type IdxstatsRow struct {
	Name     string
	Length   int64
	Mapped   uint64
	Unmapped uint64
}

// IdxstatsOptions specifies a custom index, scan settings and diagnostics.
type IdxstatsOptions struct {
	Index, Reference   string
	Filter             *string // nil means no filter, unlike an explicitly empty expression
	Threads, Verbosity int
	Diagnostics        io.Writer
}

// Idxstats counts alignments by reference, using a BAM index when available.
func Idxstats(path string) ([]IdxstatsRow, error) { return IdxstatsThreaded(path, 0) }

// IdxstatsThreaded allows parallel decompression during a fallback scan.
func IdxstatsThreaded(path string, threads int) ([]IdxstatsRow, error) {
	return IdxstatsWithOptions(path, IdxstatsOptions{Threads: threads})
}

// IdxstatsWithOptions opens each alignment stream once so a failed index
// lookup can fall back to counting records even on standard input.
func IdxstatsWithOptions(path string, o IdxstatsOptions) ([]IdxstatsRow, error) {
	if file, idx, ok := strings.Cut(path, "##idx##"); ok && o.Index == "" {
		path, o.Index = file, idx
	}
	f, err := iohelper.OpenRaw(path)
	if err != nil {
		return nil, fmt.Errorf("failed to open %q: %w", path, err)
	}
	defer f.Close()
	format, src, err := iohelper.DetectFormat(f)
	if err != nil {
		return nil, err
	}
	// BGZF may wrap either text SAM or binary BAM. Identify the format
	// from the decoded prefix before deciding whether an index is usable.
	var rd sam.Reader
	raw := bufio.NewReader(src)
	head, _ := raw.Peek(2)
	if format == iohelper.FormatCRAM {
		// Counting requires only reference identifiers and flags. Do not
		// resolve REF_PATH or REF_CACHE for bases that will never be read.
		rr, e := cram.NewRecordReader(raw)
		if e != nil {
			return nil, e
		}
		if o.Reference != "" {
			if err := rr.SetReferenceFASTA(o.Reference); err != nil {
				rr.Close()
				return nil, fmt.Errorf("failed to open %q: %w", path, err)
			}
		}
		rr.SetMappingOnly(true)
		rr.SetThreads(o.Threads)
		rd = rr
	} else if format == iohelper.FormatBAM && len(head) == 2 && head[0] == 0x1f {
		z, e := bgzf.NewMultiReader(raw, o.Threads)
		if e != nil {
			return nil, e
		}
		defer z.Close()
		rd, err = sam.NewReader(idxstatsBGZF{z, o})
	} else {
		rd, err = alnio.NewReaderThreaded(raw, o.Reference, o.Threads)
	}
	if err != nil {
		return nil, err
	}
	if c, ok := rd.(io.Closer); ok {
		defer c.Close()
	}
	h := rd.Header()
	rows := make([]IdxstatsRow, len(h.Refs)+1)
	for i, ref := range h.Refs {
		rows[i].Name = ref.Name
		rows[i].Length = int64(ref.Length)
	}
	rows[len(h.Refs)].Name = "*"
	if _, ok := rd.(*sam.BAMReader); ok {
		if o.Diagnostics != nil && o.Index == "" && o.Verbosity >= 4 {
			fmt.Fprintf(o.Diagnostics, "[I::hts_idx_check_local] Using alignment file '%s'\n", path)
		}
		if err := readIndexCounts(path, o.Index, rows); err == nil {
			return rows, nil
		} else if o.Diagnostics != nil {
			if o.Verbosity > 0 {
				if o.Index == "" {
					fmt.Fprintf(o.Diagnostics, "[E::idx_find_and_load] Could not retrieve index file for '%s'\n", path)
				} else {
					reason := err.Error()
					if os.IsNotExist(err) {
						reason = "No such file or directory"
					}
					fmt.Fprintf(o.Diagnostics, "[E::hts_idx_load3] Could not load local index file '%s' : %s\n", o.Index, reason)
				}
			}
			fmt.Fprintf(o.Diagnostics, "samtools idxstats: fail to load index for %q, reverting to slow method\n", path)
		}
	}
	rows, err = idxstatsFromScan(rd, rows, o)
	if err != nil {
		return nil, fmt.Errorf("failed to process %q: %w", path, err)
	}
	return rows, nil
}

func readIndexCounts(path, custom string, rows []IdxstatsRow) error {
	if path == "-" && custom == "" {
		return fmt.Errorf("no index for stdin")
	}
	f, err := openAlignmentIndex(path, custom, false)
	if err != nil {
		return err
	}
	defer f.Close()
	br := bufio.NewReader(f)
	magic, err := br.Peek(4)
	if err != nil {
		return err
	}
	var counts func(int) (uint64, uint64, bool)
	var unplaced uint64
	switch string(magic) {
	case "BAI\x01":
		idx, err := bam.ReadBAI(br)
		if err != nil {
			return err
		}
		counts, unplaced = idx.MetaCounts, idx.NoCoor
	case "CSI\x01":
		csi, err := tabix.ReadCSI(br)
		if err != nil {
			return err
		}
		idx := &bam.CSIIndex{CSI: csi}
		counts, unplaced = idx.MetaCounts, csi.NoCoor
	default:
		return fmt.Errorf("invalid alignment index")
	}
	for i := 0; i < len(rows)-1; i++ {
		rows[i].Mapped, rows[i].Unmapped, _ = counts(i)
	}
	rows[len(rows)-1].Unmapped = unplaced
	return nil
}

// Report a missing BGZF terminator at the stream boundary. The SAM/BAM
// parser still sees a short read as an error inside a record.
type idxstatsBGZF struct {
	io.Reader
	opts IdxstatsOptions
}

func (r idxstatsBGZF) Read(p []byte) (int, error) {
	n, err := r.Reader.Read(p)
	if err == bgzf.ErrTruncated {
		if r.opts.Diagnostics != nil && r.opts.Verbosity >= 3 {
			fmt.Fprintln(r.opts.Diagnostics, "[W::bam_hdr_read] EOF marker is absent. The input is probably truncated")
		}
		err = io.EOF
	}
	return n, err
}

func idxstatsFromScan(rd sam.Reader, rows []IdxstatsRow, o IdxstatsOptions) ([]IdxstatsRow, error) {
	h := rd.Header()
	var names map[string]int
	if _, ok := rd.(*sam.SAMReader); ok {
		var err error
		var lengths []int64
		names, lengths, err = samIndexReferences(h)
		if err != nil {
			return nil, err
		}
		for i, n := range lengths {
			rows[i].Length = n
		}
	}
	var filter func(*sam.Record) (bool, error)
	if o.Filter != nil {
		var err error
		filter, err = compileRecordFilter(*o.Filter, h)
		if err != nil {
			return nil, err
		}
	}
	_, isCRAM := rd.(*cram.RecordReader)
	bamReader, _ := rd.(*sam.BAMReader)
	var scratch sam.Record
	last := -1
	for {
		var rec *sam.Record
		var err error
		if bamReader != nil && filter == nil {
			rec = &scratch
			err = bamReader.ReadDepthInto(rec, false)
		} else {
			rec, err = rd.Read()
		}
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, err
		}
		id := h.RefIndex(rec.RName)
		mapped := !rec.IsUnmapped()
		if names != nil {
			if !rec.IsUnmapped() && o.Diagnostics != nil && o.Verbosity >= 3 {
				if _, known := names[rec.RName]; known {
					if rec.Pos == 0 {
						fmt.Fprintln(o.Diagnostics, "[W::sam_parse1] mapped query cannot have zero coordinate; treated as unmapped")
					} else if len(rec.Cigar) == 0 {
						fmt.Fprintln(o.Diagnostics, "[W::sam_parse1] mapped query must have a CIGAR; treated as unmapped")
					}
				}
			}
			id, mapped, err = samMapping(rec, names)
			if err != nil {
				return nil, err
			}
		}
		if filter != nil {
			// slow_idxstats requests only SAM_RNAME | SAM_FLAG from CRAM.
			// The HTS decoder supplies a synthetic name and mapping quality.
			if isCRAM {
				rec.QName = "?"
				if mapped {
					rec.MapQ = 40
				}
			} else if names != nil {
				if !mapped {
					rec.Flag |= sam.FlagUnmapped
				}
				if id < 0 {
					rec.RName = ""
				} else {
					rec.RName = rows[id].Name
				}
			}
			keep, err := filter(rec)
			if err != nil {
				return nil, err
			}
			if !keep {
				continue
			}
		}
		if id < 0 {
			id = len(rows) - 1
		}
		row := &rows[id]
		// slow_idxstats requires contiguous reference blocks, but permits
		// positions in either order within a single reference.
		if id != last && row.Mapped+row.Unmapped > 0 {
			return nil, fmt.Errorf("file is not position sorted")
		}
		last = id
		if !mapped || id == len(rows)-1 {
			row.Unmapped++
		} else {
			row.Mapped++
		}
	}
	return rows, nil
}

// WriteIdxstats serialises rows as the canonical text table:
// "name\tlen\tmapped\tunmapped\n" per row.
func WriteIdxstats(w io.Writer, rows []IdxstatsRow) error {
	for _, r := range rows {
		if _, err := fmt.Fprintf(w, "%s\t%d\t%d\t%d\n", r.Name, r.Length, r.Mapped, r.Unmapped); err != nil {
			return err
		}
	}
	return nil
}

// IdxstatsFile is the high-level CLI entry point: reads the BAM at path,
// computes the rows, and writes them to w. threads (`-@/--threads`) parallelises
// the BGZF decode of the no-index fallback scan; the output is identical for any
// thread count.
func IdxstatsFile(path string, w io.Writer, threads int) error {
	rows, err := IdxstatsThreaded(path, threads)
	if err != nil {
		return err
	}
	return WriteIdxstats(w, rows)
}
