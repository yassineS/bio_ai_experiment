package main

import (
	"go/ast"
	"go/parser"
	"go/token"
	"path/filepath"
	"slices"
	"strconv"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pipeline/matrix"
)

func TestMatrixInventory(t *testing.T) {
	planned := plannedFlags()
	paths, err := filepath.Glob("../../../tools/*/cmd/*/main.go")
	if err != nil || len(paths) == 0 {
		t.Fatalf("CLI inventory: %v (%d paths)", err, len(paths))
	}
	for _, path := range paths {
		tool := filepath.Base(filepath.Dir(path))
		switch tool {
		case "samtools", "bcftools", "seqtk":
		default:
			if planned[tool] == nil {
				t.Errorf("missing tool %s", tool)
			}
			continue
		}
		file, err := parser.ParseFile(token.NewFileSet(), path, nil, 0)
		if err != nil {
			t.Fatal(err)
		}
		count := 0
		for _, decl := range file.Decls {
			fn, ok := decl.(*ast.FuncDecl)
			if !ok || fn.Name.Name != "main" {
				continue
			}
			for _, stmt := range fn.Body.List {
				sw, ok := stmt.(*ast.SwitchStmt)
				if !ok {
					continue
				}
				for _, c := range sw.Body.List {
					clause := c.(*ast.CaseClause)
					if len(clause.List) == 0 {
						continue
					}
					// The first spelling is canonical. Remaining names are aliases.
					lit, ok := clause.List[0].(*ast.BasicLit)
					if !ok {
						t.Fatalf("unrecognized dispatch in %s", path)
					}
					sub, err := strconv.Unquote(lit.Value)
					if err != nil {
						t.Fatal(err)
					}
					if sub == "version" || sub == "help" || strings.HasPrefix(sub, "-") {
						continue
					}
					count++
					if planned[tool+"/"+sub] == nil {
						t.Errorf("uncovered command %s %s", tool, sub)
					}
				}
			}
		}
		if count == 0 {
			t.Fatalf("unable to inventory %s", path)
		}
	}
	names := map[string]bool{}
	for _, e := range matrix.Default().Entries() {
		key := e.Tool + "/" + e.Name
		if names[key] {
			t.Errorf("duplicate case %s", key)
		}
		names[key] = true
	}
}

// Keep the upstream denominator independent of the Go dispatch switch.
// Source: samtools 1.25 --help, excluding help and version.
func TestSamtools125Inventory(t *testing.T) {
	commands := strings.Fields(`dict faidx fqidx index calmd fixmate
reheader targetcut addreplacerg markdup ampliconclip collate
cat consensus merge mpileup sort split
quickcheck fastq fasta import reference reset
bedcov coverage depth flagstat idxstats cram-size
phase stats ampliconstats checksum flags head
tview view depad samples`)
	pending := strings.Fields(`ampliconclip ampliconstats bedcov checksum collate cram-size depad fasta head reference reset samples`)
	seen := plannedFlags()
	var gaps []string
	for _, cmd := range commands {
		if seen["samtools/"+cmd] == nil {
			gaps = append(gaps, cmd)
		}
	}
	slices.Sort(gaps)
	if !slices.Equal(gaps, pending) {
		t.Errorf("update samtools coverage and roadmap, missing %v", gaps)
	}
}
