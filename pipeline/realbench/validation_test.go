package realbench

import (
	"os"
	"path/filepath"
	"slices"
	"strings"
	"testing"
)

func validationConfig(t *testing.T, tool, ourScript, upScript string) Config {
	t.Helper()
	dirs := []string{t.TempDir(), t.TempDir()}
	for i, script := range []string{ourScript, upScript} {
		if err := os.WriteFile(filepath.Join(dirs[i], tool), []byte("#!/bin/sh\nset -eu\n"+script+"\n"), 0755); err != nil {
			t.Fatal(err)
		}
	}
	var notes []string
	return WithResolver(Config{TmpDir: t.TempDir(), Reps: 1}, NewBinResolver(dirs[0], dirs[1], "", &notes))
}

func TestValidationRejectsTwoFailures(t *testing.T) {
	cfg := validationConfig(t, "samtools", "exit 1", "exit 1")
	if got := runCell(cfg, CellSpec{Tool: "samtools", Post: PostNone}); got.Parity != "ERROR" {
		t.Fatal(got)
	}
}

func TestValidationIndexedRegion(t *testing.T) {
	cfg := Config{Inputs: Inputs{VCF: filepath.Join(t.TempDir(), "data.vcf")}}
	if err := os.WriteFile(cfg.Inputs.VCF, []byte("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr20\t411\t.\tA\tT\t.\tPASS\t.\n"), 0644); err != nil {
		t.Fatal(err)
	}
	for _, s := range Matrix("chr20") {
		if s.Name != "tabix_query" && s.Name != "bcftools_view_region" {
			continue
		}
		args, _, _, _, cleanup, err := buildSide(cfg, s, "tool", nil, false)
		cleanup()
		if err != nil || !slices.Contains(args, "chr20:411-411") || (s.Tool == "bcftools" && !slices.Contains(args, "-r")) {
			t.Errorf("%s: %v %v", s.Name, args, err)
		}
	}
}

func TestValidationBCFBody(t *testing.T) {
	const script = `if [ "$2" = "-h" ]; then echo header; else cat "$2"; fi`
	cfg := validationConfig(t, "bcftools", script, script)
	bin := cfg.resolver.ourBinary("bcftools")
	var previous [16]byte
	for i, line := range []string{"header\nrecord1\n", "header\nrecord2\n"} {
		path := filepath.Join(cfg.TmpDir, "out.bcf")
		if err := os.WriteFile(path, []byte(line), 0644); err != nil {
			t.Fatal(err)
		}
		sum, err := decodeAlignment(cfg, CellSpec{Tool: "bcftools"}, bin, path)
		if err != nil {
			t.Fatal(err)
		}
		if i > 0 && sum == previous {
			t.Fatal("different BCF records compared equal")
		}
		previous = sum
	}
}

func TestValidationSecondMate(t *testing.T) {
	script := func(mate string) string {
		return `test "$1" = "-o"
 echo same > "$2-trimmed-pair1.fastq"
 echo ` + mate + ` > "$2-trimmed-pair2.fastq"`
	}
	cfg := validationConfig(t, "skewer", script("ours"), script("up"))
	cfg.Inputs = Inputs{Fastq1: "one", Fastq2: "two"}
	for _, s := range Matrix("chr20") {
		if s.Name == "skewer_pe" {
			if got := runCell(cfg, s); got.Parity != "DIFF" {
				t.Fatal(got)
			}
			return
		}
	}
	t.Fatal("missing skewer_pe")
}

func TestValidationCoversShippedCommands(t *testing.T) {
	paths, err := filepath.Glob("../../tools/*/cmd/*/main.go")
	if err != nil || len(paths) == 0 {
		t.Fatalf("locating shipped CLIs: %v", err)
	}
	tools := map[string]bool{}
	invocations := map[string]string{}
	for _, s := range Matrix("chr20") {
		tools[s.Tool] = true
		key := s.Tool + "\x00" + strings.Join(s.OurArgs, "\x00")
		if prev, ok := invocations[key]; ok {
			t.Errorf("%s duplicates %s", s.Name, prev)
		}
		invocations[key] = s.Name
	}
	for _, path := range paths {
		name := filepath.Base(filepath.Dir(path))
		if !tools[name] {
			t.Errorf("no realbench case for %s", name)
		}
	}
}

func TestValidationIndexIsolation(t *testing.T) {
	const script = `case "$1" in
 index) test "$2" = "-o"; echo data > "$3";;
 idxstats) test "$2" = "-X"; cat "$4";;
 *) exit 1;;
 esac`
	cfg := validationConfig(t, "samtools", script, script)
	cfg.Inputs.BAM = filepath.Join(cfg.TmpDir, "input.bam")
	for _, spec := range Matrix("chr20") {
		if spec.Name != "samtools_index" {
			continue
		}
		if spec.Post != PostBAI {
			t.Fatal("index needs independent decoding")
		}
		if got := runCell(cfg, spec); got.Parity != "PASS" {
			t.Fatal(got)
		}
		if files, err := os.ReadDir(cfg.TmpDir); err != nil || len(files) != 0 {
			t.Fatalf("temporary outputs left behind: %v, %v", files, err)
		}
		return
	}
	t.Fatal("missing samtools_index")
}
