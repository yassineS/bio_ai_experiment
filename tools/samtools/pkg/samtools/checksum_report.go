package samtools

import (
	"bufio"
	"fmt"
	"io"
	"slices"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
)

// The NUL byte cannot appear in a SAM read-group ID. A literal "*" can.
const checksumAll = "\x00"

var checksumFields = [...]string{"flag+seq", "+name", "+qual", "+aux", "+chr/pos", "+cigar", "+mate"}
var checksumQC = [...]string{"all", "pass", "fail"}

func checksumVersion(o ChecksumOptions) string {
	if o.Version1 {
		return "1.0"
	}
	return "2.0"
}

func reportChecksums(w io.Writer, filename string, o ChecksumOptions, groups map[string]*checksumGroup) error {
	out := bufio.NewWriter(w)
	enabled := [...]bool{true, true, true, true, o.Pos, o.Cigar, o.Mate}
	if o.Compat {
		o.Tabs, o.Verbose = true, true
		fmt.Fprintln(out, "###\tset\tcount\t\tb_seq\tname_b_seq\tb_seq_qual\tb_seq_tags(BC,FI,QT,RT,TC)")
	} else {
		var flags []string
		for i, bit := range flagBits {
			if o.Mask&(1<<i) != 0 {
				flags = append(flags, bit.name)
			}
		}
		fileSep, tagSep, flagSep := " ", "          ", "         "
		if o.Tabs {
			fileSep, tagSep, flagSep = "\t", "\t", "\t"
		}
		fmt.Fprintf(out, "# Checksum %s for file:%s%s\n# Aux tags:%s%s\n# BAM flags:%s%s\n\n",
			checksumVersion(o), fileSep, filename, tagSep, o.Tags, flagSep, strings.Join(flags, ","))
		if o.Tabs {
			fmt.Fprint(out, "# Group\tQC\tcount")
		} else {
			fmt.Fprint(out, "# Group    QC          count")
		}
		for i, name := range checksumFields {
			if enabled[i] {
				if o.Tabs {
					fmt.Fprintf(out, "\t%s", name)
				} else {
					fmt.Fprintf(out, "  %-8s", name)
				}
			}
		}
		if o.Tabs {
			fmt.Fprintln(out, "\tcombined")
		} else {
			fmt.Fprintln(out, "  combined")
		}
	}

	var names []string
	for name := range groups {
		if name != checksumAll && name != "" {
			names = append(names, name)
		}
	}
	slices.Sort(names)
	valueFormat := "  %08x"
	if o.Tabs {
		valueFormat = "\t%x"
	}
	for _, key := range append([]string{checksumAll, ""}, names...) {
		group := groups[key]
		if group == nil {
			return fmt.Errorf("checksum: missing group %q", key)
		}
		label := key
		if key == checksumAll {
			label = "all"
		} else if key == "" && !o.Compat {
			label = "-"
		}
		for q, row := range group {
			if q != 0 && !o.QC && !(q == 1 && o.Compat) {
				continue
			}
			if row.Count == 0 && !o.Verbose {
				continue
			}
			if o.Tabs {
				fmt.Fprintf(out, "%s\t%s\t%d", label, checksumQC[q], row.Count)
				if o.Compat {
					out.WriteByte('\t')
				}
			} else {
				fmt.Fprintf(out, "%-10s %-4s %12d", label, checksumQC[q], row.Count)
			}
			combined := checksumProduct(1, uint32(row.Count>>32))
			combined = checksumProduct(combined, uint32(row.Count))
			for i, value := range row.Values {
				if enabled[i] {
					fmt.Fprintf(out, valueFormat, value)
					// samtools sums_report folds flag+seq a second time in
					// the +qual position for both checksum versions.
					if i == 2 {
						value = row.Values[0]
					}
					combined = checksumProduct(combined, value)
				}
			}
			if !o.Compat {
				fmt.Fprintf(out, valueFormat, combined)
			}
			out.WriteByte('\n')
		}
	}
	return out.Flush()
}

// mergeChecksums combines the per-group rows. The total and combined
// columns are regenerated so neither is counted as another input.
func mergeChecksums(w io.Writer, paths []string, o ChecksumOptions) error {
	groups := map[string]*checksumGroup{checksumAll: newChecksumGroup(), "": newChecksumGroup()}
	o.Tags = "" // The reports supply their own tag lists.
	for _, path := range paths {
		f, err := iohelper.OpenReader(path)
		if err != nil {
			return err
		}
		err = readChecksumReport(f, &o, groups)
		closeErr := f.Close()
		if err != nil {
			return fmt.Errorf("failed to parse checksum file %q: %w", path, err)
		}
		if closeErr != nil {
			return closeErr
		}
	}
	if o.Tags == "" {
		o.Tags = "(null)" // samtools prints this when no tag list was present.
	}
	return reportChecksums(w, "merge", o, groups)
}

func mergeChecksumTags(o *ChecksumOptions, tags string) error {
	if o.Tags != "" && o.Tags != tags {
		return fmt.Errorf("Aux tag mismatch, %s - %s", o.Tags, tags)
	}
	o.Tags = tags
	return nil
}

// checksumColumns maps header names to field indices, including optional
// columns which may occur in only some of the input reports.
func checksumColumns(line string, compat bool, o *ChecksumOptions) (map[string]int, error) {
	fields := strings.Fields(line)
	if compat {
		if len(fields) != 7 || strings.Join(fields[:6], " ") != "### set count b_seq name_b_seq b_seq_qual" ||
			!strings.HasPrefix(fields[6], "b_seq_tags(") || !strings.HasSuffix(fields[6], ")") {
			return nil, fmt.Errorf("invalid bamseqchksum header %q", line)
		}
		if err := mergeChecksumTags(o, fields[6][len("b_seq_tags("):len(fields[6])-1]); err != nil {
			return nil, err
		}
		fields = []string{"Group", "QC", "count", "flag+seq", "+name", "+qual", "+aux"}
	} else {
		fields = fields[1:] // Skip the leading '#'.
	}
	cols := make(map[string]int, len(fields))
	for i, field := range fields {
		if _, seen := cols[field]; seen {
			return nil, fmt.Errorf("duplicate checksum column %q", field)
		}
		switch field {
		case "+chr/pos":
			o.Pos = true
		case "+cigar":
			o.Cigar = true
		case "+mate":
			o.Mate = true
		case "Group", "QC", "count", "flag+seq", "+name", "+qual", "+aux", "combined":
		default:
			return nil, fmt.Errorf("unrecognised checksum column %q", field)
		}
		cols[field] = i
	}
	for _, field := range []string{"Group", "QC", "count", "flag+seq", "+name", "+qual", "+aux", "combined"} {
		if _, ok := cols[field]; !ok && !(compat && field == "combined") {
			return nil, fmt.Errorf("missing checksum column %q", field)
		}
	}
	return cols, nil
}

func readChecksumReport(r io.Reader, o *ChecksumOptions, groups map[string]*checksumGroup) error {
	scanner := bufio.NewScanner(r)
	var cols map[string]int
	var compat bool
	for scanner.Scan() {
		line := scanner.Text()
		switch {
		case strings.HasPrefix(line, "# Checksum "):
			fields := strings.Fields(line)
			if len(fields) < 3 || fields[2] != checksumVersion(*o) {
				return fmt.Errorf("expected checksum version %s, got %q", checksumVersion(*o), line)
			}
		case strings.HasPrefix(line, "# Aux tags:"):
			if tags := strings.TrimSpace(strings.TrimPrefix(line, "# Aux tags:")); tags != "" {
				if err := mergeChecksumTags(o, tags); err != nil {
					return err
				}
			}
		case strings.HasPrefix(line, "# BAM flags:"):
			if flags := strings.TrimSpace(strings.TrimPrefix(line, "# BAM flags:")); flags != "" {
				mask, ok := parseFlagWord(flags)
				if !ok {
					return fmt.Errorf("invalid BAM flags %q", flags)
				}
				o.Mask = mask
			}
		case strings.HasPrefix(line, "# Group"), strings.HasPrefix(line, "###\t"):
			if cols != nil {
				return fmt.Errorf("repeated checksum header")
			}
			compat = strings.HasPrefix(line, "###\t")
			var err error
			cols, err = checksumColumns(line, compat, o)
			if err != nil {
				return err
			}
		case line == "" || line[0] == '#':
			continue
		default:
			fields := strings.Fields(line)
			if compat && line[0] == '\t' {
				fields = append([]string{""}, fields...)
			}
			if cols == nil || len(fields) != len(cols) {
				return fmt.Errorf("incorrect number of columns in line %q", line)
			}
			key := fields[cols["Group"]]
			if key == "all" {
				continue
			}
			if key == "-" {
				key = ""
			}
			if key == checksumAll {
				return fmt.Errorf("reserved checksum group %q", key)
			}
			qc := slices.Index(checksumQC[:], fields[cols["QC"]])
			if qc < 0 {
				return fmt.Errorf("invalid QC category in line %q", line)
			}
			count, err := strconv.ParseUint(fields[cols["count"]], 10, 64)
			if err != nil {
				return fmt.Errorf("invalid checksum count: %w", err)
			}
			if groups[key] == nil {
				groups[key] = newChecksumGroup()
			}
			total, group := &groups[checksumAll][qc], &groups[key][qc]
			total.Count += count
			group.Count += count
			for i, name := range checksumFields {
				if col, ok := cols[name]; ok {
					value, err := strconv.ParseUint(fields[col], 16, 32)
					if err != nil {
						return fmt.Errorf("invalid %s checksum: %w", name, err)
					}
					total.Values[i] = checksumProduct(total.Values[i], uint32(value))
					group.Values[i] = checksumProduct(group.Values[i], uint32(value))
				}
			}
		}
	}
	if err := scanner.Err(); err != nil {
		return err
	}
	if cols == nil {
		return fmt.Errorf("missing checksum header")
	}
	return nil
}
