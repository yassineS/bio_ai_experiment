package samtools

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
)

// A region can occur more than once in an extraction. Record the output
// offsets as we emit it, retaining the request order and duplicate names.
type faidxOutput struct {
	dst        io.Writer
	file       *os.File
	compressed io.WriteCloser
	offset     int64
	index      *strings.Builder
}

func sameFaidxFile(input, output string) bool {
	if output == "" || output == "-" {
		return false
	}
	if input == output {
		return true
	}
	in, e1 := os.Stat(input)
	out, e2 := os.Stat(output)
	return e1 == nil && e2 == nil && os.SameFile(in, out)
}

func openFaidxOutput(stdout io.Writer, o FaidxOptions) (*faidxOutput, error) {
	w := &faidxOutput{dst: stdout}
	if o.Output == "" || o.Output == "-" {
		return w, nil
	}
	f, err := os.Create(o.Output)
	if err != nil {
		return nil, err
	}
	w.file, w.dst = f, f
	if o.WriteIndex {
		w.index = new(strings.Builder)
	}
	switch filepath.Ext(o.Output) {
	case ".gz", ".bgz", ".bgzf":
		if o.Threads > 1 {
			w.compressed, err = bgzf.NewMultiWriter(f, o.Compression, o.Threads)
		} else {
			w.compressed, err = bgzf.NewWriterLevel(f, o.Compression)
		}
		if err != nil {
			f.Close()
			return nil, err
		}
		w.dst = w.compressed
	}
	return w, nil
}

func (w *faidxOutput) Write(p []byte) (int, error) {
	n, err := w.dst.Write(p)
	w.offset += int64(n)
	return n, err
}

func (w *faidxOutput) record(b *bufio.Writer, name string, length, width int, fastq bool) {
	if w.index == nil {
		return
	}
	line := min(length, width)
	offset := w.offset + int64(b.Buffered())
	fmt.Fprintf(w.index, "%s\t%d\t%d\t%d\t%d", name, length, offset, line, line+1)
	if fastq {
		lines := length / width
		if length%width != 0 {
			lines++
		}
		fmt.Fprintf(w.index, "\t%d", offset+int64(length+lines+2))
	}
	w.index.WriteByte('\n')
}

func (w *faidxOutput) finish(b *bufio.Writer) error {
	err := b.Flush()
	if w.compressed != nil {
		err = errors.Join(err, w.compressed.Close())
	}
	if w.file != nil {
		err = errors.Join(err, w.file.Close())
	}
	if err != nil || w.index == nil {
		return err
	}
	path := w.file.Name()
	if err := os.WriteFile(path+".fai", []byte(w.index.String()), 0666); err != nil {
		return err
	}
	if w.compressed != nil {
		return writeGziSidecar(path, FaidxOptions{})
	}
	return nil
}
