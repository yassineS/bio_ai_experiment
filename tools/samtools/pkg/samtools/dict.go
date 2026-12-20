package samtools

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/hfile"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
)

// DictOptions configures the dict subcommand. The defaults match upstream
// `samtools dict`: emit @HD followed by one @SQ per FASTA record, with
// SN/LN/M5 always populated and AS/SP/UR optional.
type DictOptions struct {
	// Assembly populates the @SQ AS: tag (`-a NAME`).
	Assembly string
	// Species populates the @SQ SP: tag (`-s SPECIES`).
	Species string
	// URI populates the @SQ UR: tag (`-u URI`). When empty and Path is a
	// real file path, upstream uses "file://<absolute-path>".
	URI string
	// AliasFromHeader, when true (-A), emits an AN: alias tag derived by
	// adding or removing a leading "chr" prefix on the sequence name,
	// matching upstream `samtools dict -A` (including the chrM/chrMT
	// mitochondrial synonyms).
	AliasFromHeader bool
	// NoHeader, when true (-H), suppresses the @HD line.
	NoHeader bool
	// AltPath is a SAM-like list of alternate loci. Nil omits the list.
	AltPath *string
	// Set flags distinguish explicitly empty tags from omitted options.
	AssemblySet, SpeciesSet, URISet bool
}

// DictEntry is one @SQ row emitted by `samtools dict`.
type DictEntry struct {
	Name                            string
	Length                          int
	M5                              string
	URI                             string
	Assembly                        string
	Species                         string
	Aliases                         []string
	Alternate                       bool
	AssemblySet, SpeciesSet, URISet bool
}

// FormatSAM returns the textual @SQ line for this entry, terminated by a
// newline.
func (e DictEntry) FormatSAM() string {
	var sb strings.Builder
	sb.WriteString("@SQ\tSN:")
	sb.WriteString(e.Name)
	fmt.Fprintf(&sb, "\tLN:%d", e.Length)
	if e.M5 != "" {
		sb.WriteString("\tM5:")
		sb.WriteString(e.M5)
	}
	if e.Alternate {
		sb.WriteString("\tAH:*")
	}
	for _, al := range e.Aliases {
		sb.WriteString("\tAN:")
		sb.WriteString(al)
	}
	if e.URISet || e.URI != "" {
		sb.WriteString("\tUR:")
		sb.WriteString(e.URI)
	}
	if e.AssemblySet || e.Assembly != "" {
		sb.WriteString("\tAS:")
		sb.WriteString(e.Assembly)
	}
	if e.SpeciesSet || e.Species != "" {
		sb.WriteString("\tSP:")
		sb.WriteString(e.Species)
	}
	sb.WriteByte('\n')
	return sb.String()
}

// aliasName builds the AN: alias value for name, matching upstream
// `samtools dict -A`: a leading "chr" prefix is stripped if present,
// otherwise one is added. Mitochondrial names additionally gain their
// well-known synonyms (M ↔ chrMT/MT and MT ↔ chrM/M) as comma-separated
// values within the single AN tag.
func aliasName(name string) string {
	var an string
	stripped := name
	if strings.HasPrefix(name, "chr") {
		stripped = name[3:]
		an = stripped
	} else {
		an = "chr" + name
	}
	switch stripped {
	case "M":
		an += ",chrMT,MT"
	case "MT":
		an += ",chrM,M"
	}
	return an
}

// Dict streams a FASTA or FASTQ input and writes SAM dictionary records.
func Dict(in io.Reader, w io.Writer, opts DictOptions) error {
	alt, err := readDictAlt(opts.AltPath)
	if err != nil {
		return err
	}
	return writeDict(in, w, opts, alt)
}

func writeDict(in io.Reader, w io.Writer, opts DictOptions, alt map[string]bool) error {
	bw := bufio.NewWriter(w)
	if !opts.NoHeader {
		if _, err := bw.WriteString("@HD\tVN:1.0\tSO:unsorted\n"); err != nil {
			return err
		}
	}
	err := readDictSequences(in, func(name string, length int, m5 string) error {
		e := DictEntry{Name: name, Length: length, M5: m5, Alternate: alt[name],
			Assembly: opts.Assembly, Species: opts.Species, URI: opts.URI,
			AssemblySet: opts.AssemblySet, SpeciesSet: opts.SpeciesSet, URISet: opts.URISet}
		if opts.AliasFromHeader {
			e.Aliases = []string{aliasName(name)}
		}
		_, err := bw.WriteString(e.FormatSAM())
		return err
	})
	// Preserve completed records if the next one has malformed quality.
	flushErr := bw.Flush()
	if err != nil {
		return err
	}
	return flushErr
}

// The alternate-locus file may lack @SQ records. Only its first column
// is significant and a space is not a column separator.
func readDictAlt(path *string) (map[string]bool, error) {
	if path == nil {
		return nil, nil
	}
	if *path == "" {
		return nil, fmt.Errorf("Cannot open empty alternate-locus path")
	}
	r, err := iohelper.OpenReaderAuto(*path)
	if err != nil {
		return nil, fmt.Errorf("Cannot open %s: %w", *path, err)
	}
	defer r.Close()
	names := make(map[string]bool)
	br := bufio.NewReader(r)
	for {
		line, err := br.ReadString('\n')
		if err != nil && err != io.EOF {
			return nil, fmt.Errorf("Error reading %q: %w", *path, err)
		}
		line = strings.TrimSuffix(strings.TrimSuffix(line, "\n"), "\r")
		if line != "" && line[0] != '@' {
			name, _, _ := strings.Cut(line, "\t")
			names[name] = true
		}
		if err == io.EOF {
			return names, nil
		}
	}
}

// DictFile opens path, resolves the default URI and writes the dictionary to w.
func DictFile(path string, w io.Writer, opts DictOptions) error {
	return DictFileOutput(path, nil, w, opts)
}

// DictFileOutput opens both inputs before creating the optional output file.
// A nil output writes to stdout. An explicit output is a literal filename.
func DictFileOutput(path string, output *string, stdout io.Writer, opts DictOptions) error {
	alt, err := readDictAlt(opts.AltPath)
	if err != nil {
		return err
	}
	if path == "" {
		return fmt.Errorf("Cannot open empty input path")
	}
	in, err := iohelper.OpenReaderAuto(path)
	if err != nil {
		return fmt.Errorf("Cannot open %s: %w", path, err)
	}
	defer in.Close()
	if !opts.URISet && opts.URI == "" && path != "-" && !hfile.IsRemote(path) {
		// Preserve ".." until after symlinks in earlier components resolve.
		absolute := path
		if !filepath.IsAbs(path) {
			wd, err := os.Getwd()
			if err != nil {
				return err
			}
			absolute = wd + string(filepath.Separator) + path
		}
		real, err := filepath.EvalSymlinks(absolute)
		if err != nil {
			return err
		}
		opts.URI = "file://" + real
	}
	if output == nil {
		return writeDict(in, stdout, opts, alt)
	}
	// Opening the same inode for writing would truncate the input before
	// reading the first record. Check links as well as identical paths.
	if dst, err := os.Stat(*output); err == nil && dst.Mode().IsRegular() {
		for _, input := range []*string{&path, opts.AltPath} {
			if input == nil || hfile.IsRemote(*input) {
				continue
			}
			var src os.FileInfo
			if *input == "-" {
				src, err = os.Stdin.Stat()
			} else {
				src, err = os.Stat(*input)
			}
			if err != nil {
				return err
			}
			if os.SameFile(src, dst) {
				return fmt.Errorf("Cannot open %s for writing: same file as input %s", *output, *input)
			}
		}
	}
	out, err := os.Create(*output)
	if err != nil {
		return fmt.Errorf("Cannot open %s for writing: %w", *output, err)
	}
	err = writeDict(in, out, opts, alt)
	closeErr := out.Close()
	if err != nil {
		return err
	}
	if closeErr != nil {
		return fmt.Errorf("Error closing %q: %w", *output, closeErr)
	}
	return nil
}
