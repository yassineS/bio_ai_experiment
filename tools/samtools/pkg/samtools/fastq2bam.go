// Package samtools — import subcommand (FASTQ → BAM/SAM).
//
// FastqImport reads one or more FASTQ files and emits BAM (or SAM text)
// alignment records with all reference fields blanked out, mirroring
// upstream's `samtools import`. The implementation follows
// `reference_code/samtools/bam_import.c::import_fastq`:
//
//   - Three positional shapes: a single file (single-ended or
//     interleaved /1 /2 records), a pair "R1 R2", or any combination of
//     `-0 unpaired`, `-1 R1 -2 R2`, and `-s singletons` (via OptionsPath
//     fields). The CLI driver maps short flags to these fields.
//   - Each FASTQ record becomes an unmapped (flag bit 0x4) record. R1 gets
//     0x1|0x40, R2 gets 0x1|0x80. If both R1 and R2 inputs are present, the
//     mate-unmapped bit 0x8 is set on both. Singletons get just 0x4.
//   - The FASTQ description text after the read ID is parsed for SAM aux
//     fields (TAG:TYPE:VALUE separated by whitespace) when AddTags is "*"
//     or a list of specific tags. Empty AddTags means no aux is parsed.
//   - The `/1` / `/2` suffix is stripped from the read name on the way
//     into BAM. With StripPairSuffix=false the suffix is preserved.
//   - When ReadGroup is non-empty an `@RG` header line is emitted and every
//     record gets a `RG:Z:<id>` aux tag.
//   - When OrderTag is non-empty (e.g. "oi"), each record gets a per-tag
//     incrementing counter aux ("oi:i:0", "oi:i:1", ...). The "TAG:LENGTH"
//     form requested by upstream is also recognised (`oi:5` → zero-padded
//     5-char string written as Z).
package samtools

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"regexp"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// FastqImportOptions configures FastqImport.
type FastqImportOptions struct {
	// Index1 and Index2 supply barcode reads for each input cycle.
	Index1, Index2                     string
	IndexBoth, Casava, UMI, AllowEmpty bool
	BarcodeTag, QualityTag, UMITag     string
	InputOptions                       []string
	pattern                            *regexp.Regexp
	// Destination selects file-based alignment output instead of the supplied stream.
	Destination *AlignmentOutput
	// SinglePath is the `-s` positional shape: a single FASTQ that
	// contains both R1 and R2 (interleaved by /1 /2 suffix) or singletons.
	SinglePath string
	// UnpairedPath is the `-0` shape: a single unpaired FASTQ.
	UnpairedPath string
	// Read1Path / Read2Path are the `-1` / `-2` shapes; both must be set
	// to enable paired output.
	Read1Path string
	Read2Path string
	// Positional, when non-nil, is consumed before the named paths: a
	// single positional ends up as SinglePath, a pair "R1 R2" ends up as
	// Read1Path + Read2Path. Other lengths return an error.
	Positional []string
	// ReadGroup is the upstream `-R` shape: just the @RG ID. ReadGroupLine
	// is the `-r` shape: the full "@RG\t..." line. Either causes an @RG
	// header line to be emitted and an RG:Z:<id> aux to be appended to
	// every record.
	ReadGroup     string
	ReadGroupLine string
	// AuxTags governs FASTQ-comment → SAM-aux extraction. "*" means take
	// everything that looks like a TAG:TYPE:VALUE; a non-empty list
	// restricts to those tags. The empty value disables aux extraction.
	AuxTags string
	// OrderTag is the `--order` value. Passing "oi" appends an oi:i:<n>
	// counter to each record. The form "oi:N" (a non-zero N) emits a
	// zero-padded N-character oi:Z:<n> instead.
	OrderTag string
	// StripPairSuffix removes any trailing `/1` or `/2` from QNAME before
	// emission. The CLI default (matching upstream behaviour) is true; set
	// to false to match `-N` semantics, which keep the suffix.
	StripPairSuffix bool
	// Name2 uses the second FASTQ header field as the SRA read name.
	Name2 bool
	// OutputBAM (default) emits BGZF-wrapped BAM. Setting to false emits
	// text SAM.
	OutputBAM bool
	// Uncompressed implies OutputBAM and selects compression level 0 (stored
	// BGZF blocks) on the underlying writer (the -u flag). It takes precedence
	// over the Threads-driven level so -u output is level-0, and — because BGZF
	// blocks are independent gzip members — byte-identical for any worker count.
	Uncompressed bool
	// NoPG suppresses the command line in the output header.
	NoPG bool
	// Threads is upstream's -@/--threads worker count. When > 1 it spreads the
	// compressed-BAM OUTPUT's BGZF deflate across that many goroutines. Only
	// the output BGZF compression is parallelised: the FASTQ input decode
	// (plain-gzip DEFLATE, not block-parallel) and the record building stay
	// single-threaded, so the emitted bytes are identical for any worker count.
	// Ignored for SAM-text output, which has no BGZF framing to parallelise.
	Threads int
}

// FastqImport reads FASTQ records from the configured inputs and writes
// unmapped SAM/BAM records to out. The returned count is the number of
// records emitted.
func FastqImport(out io.Writer, opts FastqImportOptions) (int, error) {
	if opts.BarcodeTag == "" {
		opts.BarcodeTag = "BC"
	}
	if opts.QualityTag == "" {
		opts.QualityTag = "QT"
	}
	if opts.UMITag == "" {
		opts.UMITag = "RX"
	}
	// Resolve positional arguments first.
	switch len(opts.Positional) {
	case 0:
		// nothing positional; named flags carry everything
	case 1:
		if opts.SinglePath == "" && opts.Read1Path == "" && opts.UnpairedPath == "" {
			opts.SinglePath = opts.Positional[0]
		}
	case 2:
		if opts.Read1Path == "" && opts.Read2Path == "" {
			opts.Read1Path = opts.Positional[0]
			opts.Read2Path = opts.Positional[1]
		}
	default:
		return 0, fmt.Errorf("samtools import: too many positional fastq files (%d); expected 0, 1, or 2", len(opts.Positional))
	}

	// Construct header: @HD with SO:unsorted, GO:query plus optional
	// @CO (matching upstream's "Reverse with: samtools fastq ..." line)
	// and optional @RG.
	hdr := &sam.Header{}
	hdr.Lines = append(hdr.Lines, sam.HeaderLine{Tag: "HD", Fields: []sam.HeaderField{
		{Tag: "VN", Value: "1.6"},
		{Tag: "SO", Value: "unsorted"},
		{Tag: "GO", Value: "query"},
	}})
	hdr.HDFields = hdr.Lines[len(hdr.Lines)-1].Fields
	if co := buildReverseComment(opts); co != "" {
		hdr.Lines = append(hdr.Lines, sam.HeaderLine{Tag: "CO", Fields: []sam.HeaderField{{Tag: "", Value: co}}})
		hdr.Comments = append(hdr.Comments, co)
	}
	if opts.Destination != nil && !opts.NoPG {
		opts.Destination.addProgram(hdr)
	}
	if err := opts.configureReader(); err != nil {
		return 0, err
	}
	rgID, rgLineText, rgErr := resolveRG(opts.ReadGroup, opts.ReadGroupLine)
	if rgErr != nil {
		return 0, rgErr
	}
	if rgLineText != "" {
		hl, err := parseRGHeaderLine(rgLineText)
		if err != nil {
			return 0, err
		}
		hdr.Lines = append(hdr.Lines, hl)
		rg := sam.ReadGroup{}
		for _, f := range hl.Fields {
			if f.Tag == "ID" {
				rg.ID = f.Value
			} else {
				rg.Extra = append(rg.Extra, f)
			}
		}
		hdr.ReadGroups = append(hdr.ReadGroups, rg)
	}

	if opts.Destination != nil {
		count := 0
		err := opts.Destination.write(hdr, func(w sam.Writer) error {
			var err error
			count, err = importReads(w, opts, rgID)
			return err
		})
		return count, err
	}
	var w sam.Writer
	if opts.OutputBAM || opts.Uncompressed {
		bw, err := sam.NewBAMWriterOptions(out, sam.BAMWriterOptions{Uncompressed: opts.Uncompressed, Threads: opts.Threads})
		if err != nil {
			return 0, err
		}
		w = bw
	} else {
		w = sam.NewSAMWriter(out)
	}
	if err := w.WriteHeader(hdr); err != nil {
		return 0, err
	}

	count, err := importReads(w, opts, rgID)
	closeErr := w.Close()
	if err != nil {
		return count, err
	}
	return count, closeErr
}

// FastqImportFiles is the path-based entry point used by the CLI driver.
// It accepts opts already populated by the flag parser plus any leftover
// positional args.
func FastqImportFiles(positional []string, out io.Writer, opts FastqImportOptions) (int, error) {
	opts.Positional = positional
	return FastqImport(out, opts)
}

func (o *FastqImportOptions) configureReader() error {
	// Use one capture so a user-provided POSIX expression follows the same rule.
	pattern := "^" + strings.Repeat("[^:]+:", 7) + "([^:#/]+)"
	for _, option := range o.InputOptions {
		key, value, _ := strings.Cut(option, "=")
		switch strings.ToLower(key) {
		case "fastq_aux":
			// HTS takes a literal tag list here, unlike import -T '*'.
			if value == "*" {
				continue
			}
			if value == "" {
				value = "*"
			}
			if o.AuxTags == "" {
				o.AuxTags = value
			}
		case "fastq_name2":
			o.Name2 = true
		case "fastq_casava":
			o.Casava = true
		case "fastq_umi":
			if !o.UMI && value != "" {
				o.UMI = true
				o.UMITag = value
			}
		case "fastq_umi_regex":
			pattern = value
		case "fastq_rnum", "fastq_barcode": // Reader defaults are overridden by import.
		default:
			return fmt.Errorf("unknown input format option %q", key)
		}
	}
	if len(o.BarcodeTag) != 2 || len(o.QualityTag) != 2 || o.UMI && len(o.UMITag) < 2 {
		return fmt.Errorf("expected two-character tags")
	}
	if o.UMI {
		var err error
		o.pattern, err = regexp.CompilePOSIX(pattern)
		return err
	}
	return nil
}

// Read index streams first, then emit a complete cycle of read streams.
// EOF must coincide across all inputs, including both barcode files.
func importReads(w sam.Writer, o FastqImportOptions, rg string) (int, error) {
	const (
		i1 = iota
		i2
		r0
		r1
		r2
		single
	)
	paths := [...]string{o.Index1, o.Index2, o.UnpairedPath, o.Read1Path, o.Read2Path, o.SinglePath}
	var readers [len(paths)]*fastqLineReader
	active := 0
	for i, path := range paths {
		if path == "" {
			continue
		}
		f, err := iohelper.OpenReader(path)
		if err != nil {
			return 0, err
		}
		defer f.Close()
		readers[i] = newFastqLineReader(f)
		active++
	}
	if active == 0 {
		return 0, fmt.Errorf("no input files")
	}
	tag, width := parseOrderTag(o.OrderTag)
	if width > 1024 {
		return 0, fmt.Errorf("order tag width too large")
	}
	all, list := o.AuxTags == "*", parseAuxTagList(o.AuxTags)
	n := 0
	for cycle := 0; ; cycle++ {
		var bc, qt string
		eof := 0
		for i, rd := range readers {
			if rd == nil {
				continue
			}
			rec, err := rd.next()
			if err == io.EOF {
				eof++
				continue
			}
			if err != nil {
				return n, fmt.Errorf("%s: %w", paths[i], err)
			}
			if i == i1 || i == i2 {
				if bc != "" {
					bc += "-"
					qt += " "
				}
				bc += strings.ToUpper(string(rec.seq))
				qt += string(rec.qual)
				continue
			}
			b, err := o.importRecord(rec, all, list)
			if err != nil {
				return n, err
			}
			flag := b.Flag
			add := func(key, value string) { b.Aux = append(b.Aux, sam.Aux{Tag: key, Type: 'Z', Value: value}) }
			if bc != "" && (i != r2 || o.IndexBoth) {
				add(o.BarcodeTag, bc)
				add(o.QualityTag, qt)
			}
			switch i {
			case r1:
				if flag&(sam.FlagRead1|sam.FlagRead2) == 0 {
					flag |= sam.FlagRead1
				}
				flag |= sam.FlagPaired
				if readers[r2] != nil {
					flag |= sam.FlagMateUnmapped
				}
			case r2:
				flag |= sam.FlagPaired | sam.FlagRead2
				if readers[r1] != nil {
					flag |= sam.FlagMateUnmapped
				}
			}
			b.Flag = flag
			if rg != "" {
				add("RG", rg)
			}

			if o.OrderTag != "" {
				setImportOrder(b, tag, width, n)
			}
			if err := w.Write(b); err != nil {
				return n, err
			}
			n++
		}
		if eof == active {
			if cycle == 0 && !o.AllowEmpty {
				return n, fmt.Errorf("empty input (use -E to allow)")
			}
			return n, nil
		}
		if eof != 0 {
			return n, fmt.Errorf("input files with differing number of records: %v", paths)
		}
	}
}

func (o *FastqImportOptions) importRecord(rec *fastqRecord, all bool, list map[string]struct{}) (*sam.Record, error) {
	name, desc := rec.name, strings.TrimSpace(rec.desc)
	if o.Name2 {
		if j := strings.IndexAny(desc, " \t"); j >= 0 {
			name, desc = desc[:j], strings.TrimSpace(desc[j:])
		} else if desc != "" {
			name, desc = desc, ""
		}
	}
	flag := pairSuffixFlag(name)
	if o.StripPairSuffix {
		name = stripPairSuffix(name)
	}
	b := &sam.Record{QName: name, Seq: strings.ToUpper(string(rec.seq)), Qual: rawQualityFromFastq(rec.qual)}
	add := func(key, value string) { b.Aux = append(b.Aux, sam.Aux{Tag: key, Type: 'Z', Value: value}) }
	if o.UMI {
		if m := o.pattern.FindStringSubmatchIndex(name); len(m) >= 4 && m[2] >= 0 && m[3] > m[2] {
			if m[3]-m[2] > 255 {
				return nil, fmt.Errorf("UMI too long")
			}
			add(o.UMITag[:2], strings.Map(func(r rune) rune {
				if r >= 'A' && r <= 'Z' || r >= 'a' && r <= 'z' {
					return r
				}
				return '-'
			}, name[m[2]:m[3]]))
			b.QName = strings.TrimSuffix(name[:m[2]], ":") + name[m[3]:]
		}
	}
	if o.Casava && len(desc) > 6 && desc[1] == ':' && desc[3] == ':' && desc[0] >= '0' && desc[0] <= '9' {
		control, barcode, found := strings.Cut(desc[4:], ":")
		if v, err := strconv.Atoi(control); found && err == nil && v >= 0 {
			flag |= pairSuffixFlag("x/" + desc[:1])
			if desc[2] == 'Y' {
				flag |= sam.FlagQCFail
			}
			if len(barcode) > 0 && (barcode[0] < '0' || barcode[0] > '9') {
				if j := strings.IndexAny(barcode, " \t"); j >= 0 {
					barcode = barcode[:j]
				}
				add(o.BarcodeTag, barcode)
				desc = ""
			}
		}
	}
	if all || len(list) > 0 {
		b.Aux = append(b.Aux, parseFastqAux(desc, all, list)...)
	}

	b.Flag = flag
	return b, nil
}

func setImportOrder(b *sam.Record, tag string, width, n int) {
	a := sam.Aux{Tag: tag, Type: 'i', Value: int64(n)}
	if width > 0 {
		a.Type = 'Z'
		a.Value = fmt.Sprintf("%0*d", width, n)
	}

	for j := range b.Aux {
		if b.Aux[j].Tag == tag {
			b.Aux[j] = a
			return
		}
	}
	b.Aux = append(b.Aux, a)
}

// fastqRecord is a lightweight FASTQ record. We don't use pkg/htsgo/fastq
// because we need access to the raw description tail (everything after the
// first whitespace) for SAM-aux parsing, including embedded tabs.
type fastqRecord struct {
	name string
	desc string
	seq  []byte
	qual []byte
}

// fastqLineReader wraps a bufio.Reader for record-at-a-time consumption.
type fastqLineReader struct {
	br *bufio.Reader
}

// newFastqLineReader wraps an arbitrary reader.
func newFastqLineReader(r io.Reader) *fastqLineReader {
	return &fastqLineReader{br: bufio.NewReaderSize(r, 1<<16)}
}

// next reads one record (4 lines). Trailing CRLF is stripped.
func (fr *fastqLineReader) next() (*fastqRecord, error) {
	hdr, err := fr.readLine()
	if err != nil {
		return nil, err
	}
	if hdr == "" {
		return nil, io.EOF
	}
	if hdr[0] != '@' {
		return nil, fmt.Errorf("expected '@' at start of FASTQ header, got %q", hdr)
	}
	rest := hdr[1:]
	name := rest
	desc := ""
	// Split on the first run of whitespace (space or tab).
	for i := 0; i < len(rest); i++ {
		if rest[i] == ' ' || rest[i] == '\t' {
			name = rest[:i]
			desc = rest[i+1:]
			break
		}
	}
	seqLine, err := fr.readLine()
	if err != nil {
		return nil, fmt.Errorf("samtools import: truncated record (no seq): %w", err)
	}
	sep, err := fr.readLine()
	if err != nil {
		return nil, fmt.Errorf("samtools import: truncated record (no sep): %w", err)
	}
	if len(sep) == 0 || sep[0] != '+' {
		return nil, fmt.Errorf("samtools import: bad separator line %q", sep)
	}
	qualLine, err := fr.readLine()
	if err != nil {
		return nil, fmt.Errorf("samtools import: truncated record (no qual): %w", err)
	}
	if len(seqLine) != len(qualLine) {
		return nil, fmt.Errorf("samtools import: seq/qual length mismatch (%d vs %d)", len(seqLine), len(qualLine))
	}
	return &fastqRecord{
		name: name,
		desc: desc,
		seq:  []byte(seqLine),
		qual: []byte(qualLine),
	}, nil
}

// readLine consumes one newline-terminated line. The trailing '\n' (and
// any '\r' before it) is stripped. An EOF on an empty buffer returns
// io.EOF; otherwise the last line without a trailing newline is returned.
func (fr *fastqLineReader) readLine() (string, error) {
	line, err := fr.br.ReadString('\n')
	if err == io.EOF && line == "" {
		return "", io.EOF
	}
	if err != nil && err != io.EOF {
		return "", err
	}
	line = strings.TrimRight(line, "\r\n")
	return line, nil
}

// stripPairSuffix drops a trailing "/<digit>" from a read name, matching the
// upstream htslib FASTQ reader which strips any `/0`–`/9` mate suffix. The
// name must be longer than two characters (htslib requires name.l > 2) so a
// bare "/1" is left untouched.
func stripPairSuffix(name string) string {
	if len(name) > 2 && name[len(name)-2] == '/' {
		c := name[len(name)-1]
		if c >= '0' && c <= '9' {
			return name[:len(name)-2]
		}
	}
	return name
}

// pairSuffixFlag returns the SAM flag bits the upstream htslib FASTQ reader
// (htslib sam.c fastq_parse1) assigns to a read based solely on its name
// suffix. A name longer than two characters ending in `/<digit>` is treated
// as one mate of a pair: it always gets FUNMAP|FMUNMAP|FPAIRED, plus FREAD1
// for `/1`, FREAD2 for `/2`, or both for any other digit. A name without the
// suffix gets just FUNMAP.
func pairSuffixFlag(name string) uint16 {
	flag := uint16(sam.FlagUnmapped)
	if len(name) > 2 && name[len(name)-2] == '/' {
		c := name[len(name)-1]
		if c >= '0' && c <= '9' {
			flag |= sam.FlagMateUnmapped | sam.FlagPaired
			switch c {
			case '1':
				flag |= sam.FlagRead1
			case '2':
				flag |= sam.FlagRead2
			default:
				flag |= sam.FlagRead1 | sam.FlagRead2
			}
		}
	}
	return flag
}

// rawQualityFromFastq converts an ASCII+33-encoded quality string to raw
// Phred bytes. A nil/empty input produces a nil slice (which the SAM writer
// then represents as "*").
func rawQualityFromFastq(qual []byte) []byte {
	if len(qual) == 0 {
		return nil
	}
	out := make([]byte, len(qual))
	for i, q := range qual {
		if q < 33 {
			out[i] = 0
		} else {
			out[i] = q - 33
		}
	}
	return out
}

// parseAuxTagList parses a comma-separated tag list into a set. The "*"
// (all tags) form is signalled separately by the caller and returns a nil
// map.
func parseAuxTagList(s string) map[string]struct{} {
	if s == "" || s == "*" {
		return nil
	}
	set := make(map[string]struct{})
	for _, t := range strings.Split(s, ",") {
		t = strings.TrimSpace(t)
		if len(t) == 2 {
			set[t] = struct{}{}
		}
	}
	return set
}

// parseFastqAux skips leading comment text, then reads tab-delimited SAM
// fields. Spaces inside string values belong to the value.
func parseFastqAux(desc string, all bool, list map[string]struct{}) []sam.Aux {
	var out []sam.Aux
	for field := range strings.SplitSeq(desc, "\t") {
		for len(field) > 0 {
			if len(field) >= 5 && field[2] == ':' && field[4] == ':' {
				if field[3] != 'Z' && field[3] != 'H' {
					field, _, _ = strings.Cut(field, " ")
				}
				if a, ok := tryParseAuxField(field); ok {
					if _, keep := list[a.Tag]; all || keep {
						out = append(out, a)
					}
				}
				break
			}
			_, field, _ = strings.Cut(field, " ")
		}
	}
	return out
}

// tryParseAuxField parses a single TAG:TYPE:VALUE token, returning false
// silently for malformed tokens (upstream behaviour: skip unknown comment
// junk rather than abort the import).
func tryParseAuxField(token string) (sam.Aux, bool) {
	if len(token) < 5 || token[2] != ':' || token[4] != ':' {
		return sam.Aux{}, false
	}
	a, err := sam.ParseAux(token)
	if err != nil {
		return sam.Aux{}, false
	}
	return a, true
}

// buildReverseComment constructs the "@CO Reverse with: samtools fastq ..."
// hint upstream emits. It is purely diagnostic — callers that want to roun
// d-trip can paste it into a `samtools fastq` command.
func buildReverseComment(opts FastqImportOptions) string {
	parts := []string{}
	index := ""
	if opts.Index1 != "" {
		parts = append(parts, "--i1 I1.fastq")
		index += "i*"
	}
	if opts.Index2 != "" {
		parts = append(parts, "--i2 I2.fastq")
		index += "i*"
	}
	if opts.UnpairedPath != "" {
		parts = append(parts, "-0 unpaired.fastq")
	}
	if opts.Read1Path != "" {
		parts = append(parts, "-1 R1.fastq")
	}
	if opts.Read2Path != "" {
		parts = append(parts, "-2 R2.fastq")
	}
	if opts.SinglePath != "" {
		parts = append(parts, "-n -o paired.fastq")
	}
	if len(opts.Positional) == 2 && opts.Read1Path == "" && opts.Read2Path == "" {
		parts = []string{"-1 R1.fastq", "-2 R2.fastq"}
	}
	if len(opts.Positional) == 1 && opts.SinglePath == "" && opts.Read1Path == "" && opts.UnpairedPath == "" {
		parts = []string{"-n -o paired.fastq"}
	}
	if len(parts) == 0 {
		return ""
	}
	if opts.Casava {
		parts = append(parts, "-i")
		if index == "" {
			parts = append(parts, "--index-format 'i*i*'")
		}
	}
	if opts.UMI {
		parts = append(parts, "-U --UMI-tag "+opts.UMITag)
	}
	if index != "" {
		parts = append(parts, "--index-format=\""+index+"\"")
	}
	return "Reverse with: samtools fastq " + strings.Join(parts, " ")

}

// resolveRG handles the upstream -R / -r flag pair. -R is a bare ID;
// -r is a full @RG line ("ID:foo" or "@RG\tID:foo"). Returns the ID and
// the canonical header line text (already starting with "@RG\t").
func resolveRG(shortID, line string) (string, string, error) {
	if shortID == "" && line == "" {
		return "", "", nil
	}
	if line == "" {
		return shortID, "@RG\tID:" + shortID, nil
	}
	full := line
	if !strings.HasPrefix(full, "@") {
		full = "@RG\t" + full
	}
	// Extract ID.
	idx := strings.Index(full, "\tID:")
	if idx < 0 {
		return "", "", fmt.Errorf("samtools import: -r RG-line missing ID: field: %q", line)
	}
	rest := full[idx+4:]
	end := strings.IndexAny(rest, "\t")
	if end < 0 {
		end = len(rest)
	}
	id := rest[:end]
	return id, full, nil
}

// parseRGHeaderLine parses an @RG line into a HeaderLine, preserving the
// tag order.
func parseRGHeaderLine(line string) (sam.HeaderLine, error) {
	if !strings.HasPrefix(line, "@RG") {
		return sam.HeaderLine{}, fmt.Errorf("samtools import: expected @RG line, got %q", line)
	}
	rest := strings.TrimPrefix(line, "@RG")
	rest = strings.TrimPrefix(rest, "\t")
	hl := sam.HeaderLine{Tag: "RG"}
	for _, part := range strings.Split(rest, "\t") {
		if len(part) < 3 || part[2] != ':' {
			continue
		}
		hl.Fields = append(hl.Fields, sam.HeaderField{Tag: part[:2], Value: part[3:]})
	}
	return hl, nil
}

// parseOrderTag splits an --order spec into the 2-char tag and an optional
// zero-pad width (the upstream "TAG:N" form).
func parseOrderTag(s string) (string, int) {
	if len(s) < 2 {
		return s, 0
	}
	if len(s) == 2 {
		return s, 0
	}
	if s[2] != ':' {
		return s[:2], 0
	}
	n, err := strconv.Atoi(s[3:])
	if err != nil || n <= 0 {
		return s[:2], 0
	}
	return s[:2], n
}

// openImportStdout is a tiny helper used by the CLI driver to pick between
// stdout and a file path. Mirrors `openOut` in the cmd package without
// pulling the package dependency.
func openImportStdout(path string) (io.WriteCloser, error) {
	if path == "" || path == "-" {
		return nopWriteCloser{Writer: os.Stdout}, nil
	}
	return os.Create(path)
}

// nopWriteCloser wraps an io.Writer with a no-op Close.
type nopWriteCloser struct {
	io.Writer
}

// Close is a no-op so stdout isn't accidentally closed.
func (nopWriteCloser) Close() error { return nil }
