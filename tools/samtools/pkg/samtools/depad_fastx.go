package samtools

import (
	"bufio"
	"errors"
	"fmt"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// Depad preserves alignment order, including secondary and supplementary
// records. Each alignment becomes one read without pairing or filtering.
type depadFastxWriter struct {
	out    *bufio.Writer
	header FastaOptions
	fastq  bool
	qual   []byte
}

func (w *depadFastxWriter) WriteHeader(*sam.Header) error { return nil }
func (w *depadFastxWriter) Close() error                  { return w.out.Flush() }

func (w *depadFastxWriter) Write(rec *sam.Record) error {
	name, seq := w.header.format(rec)
	if !w.fastq {
		_, err := fmt.Fprintf(w.out, "%s\n%s\n", name, seq)
		return err
	}
	// htslib fills missing qualities with Phred 33 ('B').
	w.qual = w.qual[:0]
	for i := 0; i < len(seq); i++ {
		q := byte('B')
		if len(rec.Qual) > 0 {
			j := i
			if rec.Flag&sam.FlagReverse != 0 {
				j = len(seq) - 1 - i
			}
			if rec.Qual[j] != 0xff {
				q = rec.Qual[j] + 33
			}
		}
		w.qual = append(w.qual, q)
	}
	_, err := fmt.Fprintf(w.out, "@%s\n%s\n+\n%s\n", name[1:], seq, w.qual)
	return err
}

func (o DepadOptions) writeFastx(emit func(sam.Writer) error) (err error) {
	w := depadFastxWriter{fastq: o.Format == "fastq", header: FastaOptions{Barcode: "BC", NoSuffix: true}}
	level := -1
	for _, opt := range o.FormatOptions {
		k, v, _ := strings.Cut(opt, "=")
		switch k {
		case "level":
			level, err = strconv.Atoi(v)
			if err != nil {
				return err
			}
			level = min(level, 9)
		case "fastq_aux":
			if v == "1" {
				v = "*"
			}
			w.header.Tags = append(w.header.Tags, strings.Split(v, ",")...)
		case "fastq_casava":
			w.header.Illumina = true
		case "fastq_rnum":
			w.header.NoSuffix = false
		case "fastq_barcode":
			w.header.Barcode = v
		case "fastq_umi":
			w.header.UMI = v != ""
			if v == "1" {
				v = "RX"
			}
			w.header.UMITags = strings.Split(v, ",")
		}
	}
	files := fastaFiles{writers: make(map[string]*bufio.Writer)}
	defer func() { err = errors.Join(err, files.close()) }()
	w.out, err = files.open(o.Path, level)
	if err != nil {
		return err
	}
	return emit(&w)
}
