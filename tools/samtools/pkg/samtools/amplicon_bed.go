package samtools

import (
	"bufio"
	"fmt"
	"io"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/iohelper"
)

type primerSite struct {
	start, end  int
	name, score string
	reverse     bool
	count       int
}

type primerBED struct {
	names []string
	sites map[string][]primerSite
}

// PrimerBEDFormatError carries the input location and parsed column count.
type PrimerBEDFormatError struct {
	Line, Parsed, Required int
	BadStrand              byte
	cause                  error
}

func (e *PrimerBEDFormatError) Error() string { return e.cause.Error() }

// Unwrap returns the original BED parsing error.
func (e *PrimerBEDFormatError) Unwrap() error { return e.cause }

// readPrimerBED keeps references in first-seen order and sites in input order.
// Absent names and scores are represented by empty strings.
func readPrimerBED(path string, strand bool) (primerBED, error) {
	if path == "" {
		return primerBED{}, fmt.Errorf("amplicon: missing primer BED path")
	}
	file, err := iohelper.OpenRaw(path)
	if err != nil {
		return primerBED{}, fmt.Errorf("amplicon: open primer BED %q: %w", path, err)
	}
	defer file.Close()

	minColumns := 3
	if strand {
		minColumns = 6
	}
	bed := primerBED{sites: make(map[string][]primerSite)}
	reader := bufio.NewReader(file)
	for lineNo := 1; ; lineNo++ {
		line, err := reader.ReadString('\n')
		if err != nil && err != io.EOF {
			return primerBED{}, fmt.Errorf("amplicon: read primer BED %q line %d: %w", path, lineNo, err)
		}
		if len(line) == 0 {
			break
		}
		line = strings.TrimSuffix(strings.TrimSuffix(line, "\n"), "\r")
		if line == "" || line[0] == '#' || strings.HasPrefix(line, "track ") || strings.HasPrefix(line, "browser ") {
			continue
		}
		columns := strings.Fields(line)
		invalid := func(parsed int, strand byte, err error) (primerBED, error) {
			return primerBED{}, &PrimerBEDFormatError{Line: lineNo, Parsed: parsed, Required: minColumns, BadStrand: strand, cause: err}
		}
		if len(columns) < 3 {
			return invalid(len(columns), 0, fmt.Errorf("amplicon: primer BED %q line %d has %d columns, need at least %d", path, lineNo, len(columns), minColumns))
		}
		ref := columns[0]
		if len(ref) > 1023 {
			return invalid(1, 0, fmt.Errorf("amplicon: primer BED %q line %d reference name exceeds 1023 bytes", path, lineNo))
		}
		start, err := strconv.Atoi(columns[1])
		if err != nil {
			return invalid(1, 0, fmt.Errorf("amplicon: primer BED %q line %d invalid start: %w", path, lineNo, err))
		}
		end, err := strconv.Atoi(columns[2])
		if err != nil {
			return invalid(2, 0, fmt.Errorf("amplicon: primer BED %q line %d invalid end: %w", path, lineNo, err))
		}
		if len(columns) < minColumns {
			return invalid(len(columns), 0, fmt.Errorf("amplicon: primer BED %q line %d has %d columns, need at least %d", path, lineNo, len(columns), minColumns))
		}
		site := primerSite{start: start, end: end}
		if len(columns) > 3 {
			site.name = columns[3]
		}
		if len(columns) > 4 {
			site.score = columns[4]
		}
		if strand {
			switch columns[5][0] {
			case '+':
			case '-':
				site.reverse = true
			default:
				return invalid(6, columns[5][0], fmt.Errorf("amplicon: primer BED %q line %d invalid strand %q, expected '+' or '-'",
					path, lineNo, columns[5][0]))
			}
		}
		if _, seen := bed.sites[ref]; !seen {
			bed.names = append(bed.names, ref)
		}
		bed.sites[ref] = append(bed.sites[ref], site)
	}
	if len(bed.names) == 0 {
		return primerBED{}, fmt.Errorf("amplicon: primer BED %q contains no sites", path)
	}
	return bed, nil
}
