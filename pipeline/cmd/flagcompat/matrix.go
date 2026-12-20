package main

import (
	"fmt"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pipeline/matrix"
	"github.com/yassineS/bio_ai_experiment/pipeline/realbench"
)

// plannedFlags counts explicit tokens in port argv templates. A planned
// invocation is not evidence of a successful comparison or an active flag.
func plannedFlags() map[string]map[string]bool {
	seen := map[string]map[string]bool{}
	add := func(tool string, args []string) {
		if (tool == "samtools" || tool == "bcftools" || tool == "seqtk") && len(args) > 0 {
			tool += "/" + args[0]
			args = args[1:]
		}
		if seen[tool] == nil {
			seen[tool] = map[string]bool{}
		}
		for _, arg := range args {
			if arg == "--" {
				break
			}
			if !strings.HasPrefix(arg, "-") || arg == "-" {
				continue
			}
			name, _, _ := strings.Cut(strings.TrimLeft(arg, "-"), "=")
			seen[tool][name] = true
		}
	}
	for _, e := range matrix.Default().Entries() {
		args := e.Args
		if e.OurArgs != nil {
			args = e.OurArgs
		}
		if e.UsesSubcommand && e.Subcommand != "" {
			args = append([]string{e.Subcommand}, args...)
		}
		add(e.Tool, args)
	}
	for _, c := range realbench.Matrix("chr20") {
		add(c.Tool, c.OurArgs)
	}
	return seen
}
func reportMatrix(entries []entry) {
	seen := plannedFlags()
	fmt.Println("command\tlisted\tplanned\tmissing_spellings")
	for _, e := range entries {
		key := e.tool
		if e.sub != "" {
			key += "/" + e.sub
		}
		var missing []string
		for _, f := range e.flags {
			if !seen[key][f] {
				missing = append(missing, f)
			}
		}
		fmt.Printf("%s\t%d\t%d\t%s\n", key, len(e.flags), len(e.flags)-len(missing), strings.Join(missing, " "))
	}
}
