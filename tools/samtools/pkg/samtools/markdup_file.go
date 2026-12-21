package samtools

import (
	"bytes"
	"encoding/json"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/alnio"
)

// MarkdupFile makes two passes over the same alignment stream. Stdin must
// be spooled because it cannot be reopened for the marking pass.
func MarkdupFile(path string, o MarkdupOptions, command string, jsonStats bool) error {
	if path == "-" {
		dir, prefix := filepath.Split(o.TmpDir)
		if fi, err := os.Stat(o.TmpDir); err == nil && fi.IsDir() {
			dir, prefix = o.TmpDir, ""
		}
		tmp, err := os.CreateTemp(dir, prefix+"markdup-*")
		if err != nil {
			return err
		}
		path = tmp.Name()
		defer os.Remove(path)
		_, err = io.Copy(tmp, os.Stdin)
		cerr := tmp.Close()
		if err != nil {
			return err
		}
		if cerr != nil {
			return cerr
		}
	}
	dst, index, explicit := strings.Cut(o.Output.Path, "##idx##")
	if o.WriteIndex && explicit && (index == "" || index == path || index == dst) {
		return fmt.Errorf("invalid index path")
	}
	if info, e := os.Stat(path); e == nil {
		if target, e := os.Stat(dst); e == nil && os.SameFile(info, target) {
			return fmt.Errorf("input and output are the same file")
		}
	}
	o.Output.Path = dst
	if o.Output.Format == "" && !strings.HasSuffix(dst, ".sam") && !strings.HasSuffix(dst, ".sam.gz") && !strings.HasSuffix(dst, ".cram") {
		o.Output.Format = "bam"
	}
	o.path = path
	var groups markdupGroups
	o.groups = &groups
	want := o.Stats || o.StatsFile != "" || jsonStats
	statsFile := o.StatsFile
	o.Stats, o.StatsFile = false, ""
	open := func() (alnio.Reader, error) { return o.Input.open(path, o.Output.Reference, o.Output.Threads) }
	res, err := markdupPasses(open, o.Output.write, o)
	if err != nil {
		return err
	}
	if o.WriteIndex && dst != "" && dst != "-" {
		if err := IndexFile(dst, index, IndexOptions{SelectCSI: !strings.HasSuffix(index, ".bai")}); err != nil {
			return err
		}
	}
	if !want {
		return nil
	}
	var report bytes.Buffer
	formatMarkdupReport(&report, command, &res, groups, jsonStats)
	if statsFile != "" {
		return os.WriteFile(statsFile, report.Bytes(), 0644)
	}
	_, err = os.Stderr.Write(report.Bytes())
	return err
}

// Use the same counter ordering and estimates for text and JSON.
func formatMarkdupReport(w io.Writer, command string, total *MarkdupResult, g markdupGroups, asJSON bool) {
	block := func(name, label, indent string, res *MarkdupResult) {
		if !asJSON {
			fmt.Fprintf(w, "%s: %s\n", label, name)
			FormatMarkdupStats(w, res)
			fmt.Fprintln(w)
			return
		}
		encoded, _ := json.Marshal(name)
		fmt.Fprintf(w, "%s%q: %s", indent, label, encoded)
		var counters bytes.Buffer
		FormatMarkdupStats(&counters, res)
		for _, line := range strings.Split(strings.TrimSpace(counters.String()), "\n") {
			key, value, _ := strings.Cut(line, ": ")
			fmt.Fprintf(w, ",\n%s%q: %s", indent, key, value)
		}
	}
	if asJSON {
		fmt.Fprintln(w, "{")
	}
	block(command, "COMMAND", "    ", total)
	if len(g.names) > 0 {
		if asJSON {
			fmt.Fprint(w, ",\n    \"READ GROUPS\": [\n")
		}
		for i, name := range g.names {
			if i == 0 && g.results[i].Reading == 0 {
				continue
			}
			if asJSON {
				fmt.Fprintln(w, "        {")
			}
			block(name, "READ GROUP", "            ", &g.results[i])
			if asJSON {
				fmt.Fprint(w, "\n        }")
				if i < len(g.names)-1 {
					fmt.Fprint(w, ",")
				}
				fmt.Fprintln(w)
			}
		}
		if asJSON {
			fmt.Fprint(w, "    ]")
		}
	}
	if asJSON {
		fmt.Fprintln(w, "\n}")
	}
}
