// Package bcftools — `bcftools head` subcommand.
//
// `bcftools head` emits the VCF/BCF header (or a slice of it). It is the
// counterpart to `bcftools view -h`, but with finer control: callers can ask
// for the first N header lines, the sample list pulled from `#CHROM`, or
// both. With -n it also streams a bounded number of records.
package bcftools

import (
	"bufio"
	"fmt"
	"io"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bcf"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/vcf"
)

// HeadOptions controls the `bcftools head` subcommand.
//
// All fields are optional; when both NumLines and SamplesOnly are zero/false
// the full header is emitted (matching upstream's default behaviour).
type HeadOptions struct {
	// Records limits the number of variant rows following the header.
	Records int
	// NumLines, when > 0, caps the number of *header* lines (counting both
	// `##` meta lines and the `#CHROM` line). When NumLines == 0 the entire
	// header is emitted.
	NumLines int
	// SamplesOnly causes the command to print one sample-name per line
	// (parsed from the `#CHROM` line) and skip every other meta line.
	SamplesOnly bool
}

// HeadFile is the file-aware entry point for `bcftools head`. It opens path
// through iohelper, parses the header (handling both VCF and BCF), and writes
// the requested slice of it to out.
func HeadFile(path string, out io.Writer, opts HeadOptions) error {
	in, err := iohelper.OpenReader(path)
	if err != nil {
		return err
	}
	defer in.Close()
	return Head(in, out, opts)
}

// Head reads a VCF or BCF stream from in, extracts the header, and emits the
// requested slice. It is the streaming entry point used by HeadFile and by
// callers wanting to avoid opening a file twice.
func Head(in io.Reader, out io.Writer, opts HeadOptions) error {
	br := bufio.NewReader(in)
	magic, err := br.Peek(5)
	if err != nil && err != io.EOF {
		return err
	}
	src, hdr, err := openVariantSource(br, magic)
	if err != nil {
		return err
	}
	bw := bufio.NewWriter(out)

	if opts.SamplesOnly {
		for _, s := range hdr.Samples {
			if _, err := fmt.Fprintln(bw, s); err != nil {
				return err
			}
		}
		return bw.Flush()
	}

	for i, line := range append(hdr.MetaInfo, buildChromLine(hdr)) {
		if opts.NumLines > 0 && i >= opts.NumLines {
			break
		}
		if _, err := fmt.Fprintln(bw, line); err != nil {
			return err
		}
	}
	if opts.Records > 0 {
		w := vcf.NewWriter(bw, hdr)
		for i := 0; i < opts.Records; i++ {
			v, err := src.next()
			if err == io.EOF {
				break
			}
			if err != nil {
				return err
			}
			if err := w.Write(v); err != nil {
				return err
			}
		}
		if err := w.Flush(); err != nil {
			return err
		}
	}
	return bw.Flush()
}

// readAnyHeader reads the header from either a VCF or BCF stream. It peeks at
// the magic bytes and dispatches to the appropriate parser. The returned
// *vcf.Header is the canonical header representation used throughout this
// package.
func readAnyHeader(in io.Reader) (*vcf.Header, error) {
	br := bufio.NewReader(in)
	head, err := br.Peek(5)
	if err != nil && err != io.EOF {
		return nil, err
	}
	if len(head) >= 5 && head[0] == 'B' && head[1] == 'C' && head[2] == 'F' {
		bh, err := bcf.NewReader(br)
		if err != nil {
			return nil, err
		}
		return bh.Header().VCF, nil
	}
	r := vcf.NewReader(br)
	return r.ReadHeader()
}

// buildChromLine reconstructs the `#CHROM\tPOS\tID\t...` line from the
// header, including the FORMAT and sample columns when samples are present.
func buildChromLine(hdr *vcf.Header) string {
	cols := "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
	if len(hdr.Samples) > 0 {
		cols += "\tFORMAT\t" + strings.Join(hdr.Samples, "\t")
	}
	return cols
}
