// Command optionparity compares CLI combinations on deterministic multi-contig fixtures.
package main

import (
	"encoding/json"
	"flag"
	"fmt"
	"os"
	"path/filepath"
	"regexp"

	"github.com/yassineS/bio_ai_experiment/pipeline/fixtures"
	"github.com/yassineS/bio_ai_experiment/pipeline/matrix"
	"github.com/yassineS/bio_ai_experiment/pipeline/runner"
)

func main() {
	if err := run(); err != nil {
		fmt.Fprintln(os.Stderr, "optionparity:", err)
		os.Exit(1)
	}
}
func run() error {
	var cfg runner.Config
	flag.StringVar(&cfg.OurDir, "our-bin", "", "directory of compiled ports")
	flag.StringVar(&cfg.UpstreamDir, "upstream-bin", "", "directory of upstream CLI binaries")
	dir := flag.String("work", "", "scratch directory")
	filter := flag.String("run", ".", "regular expression matching tool/case")
	flag.Parse()
	re, err := regexp.Compile(*filter)
	if err != nil {
		return err
	}
	if cfg.OurDir == "" || cfg.UpstreamDir == "" || flag.NArg() != 0 {
		return fmt.Errorf("supply -our-bin and -upstream-bin, without positional arguments")
	}
	for _, p := range []*string{&cfg.OurDir, &cfg.UpstreamDir, dir} {
		if *p != "" {
			*p, err = filepath.Abs(*p)
			if err != nil {
				return err
			}
		}
	}
	work, err := os.MkdirTemp(*dir, "options-")
	if err != nil {
		return err
	}
	defer os.RemoveAll(work)
	cfg.CacheDir = work
	cfg.Manifest, err = fixtures.Generate(fixtures.Options{Dir: work, UpstreamDir: cfg.UpstreamDir, Scale: fixtures.Small})
	if err != nil {
		return err
	}
	if err := cfg.Manifest.AddOptionInputs(work); err != nil {
		return err
	}
	encoder := json.NewEncoder(os.Stdout)
	count, bad := 0, 0
	for _, e := range matrix.Default().Entries() {
		if !re.MatchString(e.Tool + "/" + e.Name) {
			continue
		}
		e.Skip = "" // Always attempt every selected case, including documented divergences.
		count++
		r := runner.RunEntry(cfg, e)
		if err := encoder.Encode(r); err != nil {
			return err
		}
		if r.Status != runner.StatusPass && r.Status != runner.StatusSimilar {
			bad++
		}
	}
	fmt.Fprintf(os.Stderr, "%d cases, %d incomplete or differing\n", count, bad)
	if count == 0 || bad != 0 {
		return fmt.Errorf("no matching cases or incomplete parity")
	}
	return nil
}
