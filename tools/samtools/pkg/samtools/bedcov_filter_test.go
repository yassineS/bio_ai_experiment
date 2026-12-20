package samtools

import (
	"bytes"
	"errors"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"strconv"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

func TestBedcovFilterError(t *testing.T) {
	for _, invalid := range []string{"", "mapq%"} {
		if _, err := bedcovVisitor(&sam.Header{}, &invalid, nil); !errors.Is(err, ErrBedcovFilter) {
			t.Errorf("filter %q: got %v, want ErrBedcovFilter", invalid, err)
		}
	}
}

func TestBedcovBGZFSAMChunks(t *testing.T) {
	// Two disjoint chunks, each straddling a BGZF block boundary. The
	// parser may have buffered the last record before the first chunk ends.
	data := indexSAMFixture(t,
		"@SQ\tSN:c\tLN:100000\nr1\t0\tc\t2",
		"\t30\t2M\t*\t0\t0\tAA\tII\nother\t0\tc\t35000\t30\t2M\t*\t0\t0\tAA\tII\nr2\t0\tc\t70000",
		"\t30\t2M\t*\t0\t0\tAA\tII\n")
	dir := t.TempDir()
	path, bed := filepath.Join(dir, "reads.sam.gz"), filepath.Join(dir, "rows.bed")
	if err := os.WriteFile(path, data, 0600); err != nil {
		t.Fatal(err)
	}
	if err := os.WriteFile(bed, []byte("c\t0\t10\nc\t69999\t70001\n"), 0600); err != nil {
		t.Fatal(err)
	}
	for _, csi := range []bool{false, true} {
		var index, out bytes.Buffer
		if err := Index(bytes.NewReader(data), &index, IndexOptions{SelectCSI: csi}); err != nil {
			t.Fatal(err)
		}
		idx := path + ".idx"
		if err := os.WriteFile(idx, index.Bytes(), 0600); err != nil {
			t.Fatal(err)
		}
		o := BedcovOptions{CustomIndex: true, Count: true, MaxDepth: 1<<31 - 1, Threshold: -1}
		if err := Bedcov(bed, []string{path, idx}, &out, io.Discard, o); err != nil {
			t.Fatal(err)
		}
		if got, want := out.String(), "c\t0\t10\t2\t1\nc\t69999\t70001\t2\t1\n"; got != want {
			t.Errorf("CSI %v: got %q, want %q", csi, got, want)
		}
	}
}

func TestBedcovInputOptionsUpstream(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	dir := t.TempDir()
	write := func(name, data string) string {
		t.Helper()
		path := filepath.Join(dir, name)
		if err := os.WriteFile(path, []byte(data), 0600); err != nil {
			t.Fatal(err)
		}
		return path
	}
	run := func(args ...string) []byte {
		t.Helper()
		cmd := exec.Command(bin, args...)
		var diag bytes.Buffer
		cmd.Stderr = &diag
		out, err := cmd.Output()
		if err != nil {
			t.Fatalf("%v: %v: %s", args, err, &diag)
		}
		return out
	}
	in := write("reads.sam", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:20\n"+
		"r1\t0\tc\t1\t55\t5M\t*\t0\t0\tACTGT\tIIIII\tNM:i:1\tZZ:i:9\n"+
		"r2\t16\tc\t7\t5\t5M\t*\t0\t0\tATTTT\t!!!!!\tZZ:i:1\n")
	ref := write("ref.fa", ">c\nACTGTATTTTATTTGCGAGC\n")
	wrong := write("wrong.fa", ">c\nACGTCAGTACGATGAATTAA\n")
	bed := write("rows.bed", "c\t0\t20\nc\t3\t10\n")
	inputs := []string{in + ".gz", in + ".bam", in + ".cram", in + ".embedded.cram"}
	run("view", "-h", "-O", "sam,level=1", "-o", inputs[0], in)
	run("view", "-b", "-o", inputs[1], in)
	run("view", "-C", "-T", ref, "-o", inputs[2], in)
	run("view", "-C", "-T", ref, "--output-fmt-option", "embed_ref=1", "-o", inputs[3], in)
	for _, p := range inputs {
		run("index", p)
	}
	base := BedcovOptions{Count: true, Threshold: 1, MaxDepth: 1<<31 - 1, Exclude: 0x704}
	for _, tc := range []struct {
		name, filter           string
		fields                 int
		noMD, wrongRef, ignore bool
	}{
		{name: "mapping quality and flag", filter: "mapq < 30 && flag.reverse"},
		{name: "name and tag", filter: `qname=="r1" && [ZZ]==9`},
		{name: "bases and qualities", filter: `seq=="ACTGT" && avg(qual)>30`},
		{name: "inferred NM", filter: "exists([NM])"},
		{name: "stored NM only", filter: "exists([NM])", noMD: true},
		{name: "reference and flags only", fields: 6},
		{name: "default mapping quality", fields: 32, filter: "mapq == 40"},
		{name: "stored mapping quality", fields: 48, filter: "mapq > 40"},
		{name: "omitted name and tags", fields: 32, filter: `qname=="?" && !exists([ZZ])`},
		{name: "sequence without tags", fields: 512, filter: `seq=="ACTGT" && !exists([NM])`},
		{name: "quality without sequence", fields: 1024, filter: `seq=="=====" && avg(qual)>30`},
		{name: "embedded reference without CIGAR", fields: 2048, filter: "exists([MD]) && [NM]==0"},
		{name: "embedded reference with CIGAR", fields: 2080, filter: "[NM]>0"},
		{name: "embedded reference with qualities", fields: 3072, filter: "[NM]>0"},
		{name: "no sequence lookup", fields: 32, wrongRef: true},
		{name: "explicitly ignore reference mismatch", wrongRef: true, ignore: true},
	} {
		t.Run(tc.name, func(t *testing.T) {
			args := []string{"bedcov", "-c", "-d", "1"}
			option := func(opt string) { args = append(args, "--input-fmt-option", opt) }
			o := base
			if tc.filter != "" {
				o.Filter = &tc.filter
				option("filter=" + tc.filter)
			}
			if tc.fields != 0 {
				o.RequiredFields = &tc.fields
				option("required_fields=" + strconv.Itoa(tc.fields))
			}
			if tc.noMD {
				o.DecodeMD = new(bool)
				option("decode_md=0")
			}
			if tc.wrongRef {
				o.Reference = wrong
				option("reference=" + wrong)
			}
			if tc.ignore {
				o.IgnoreMD5 = true
				option("ignore_md5=1")
			}
			want := run(append(append(args, bed), inputs...)...)
			var out bytes.Buffer
			if err := Bedcov(bed, inputs, &out, io.Discard, o); err != nil {
				t.Fatal(err)
			}
			if !bytes.Equal(out.Bytes(), want) {
				t.Errorf("got %q, want %q", out.String(), want)
			}
		})
	}
	t.Run("linked and detached mates", func(t *testing.T) {
		pairs := write("pairs.sam", "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:20\n"+
			"p\t99\tc\t1\t55\t5M\t=\t7\t11\tACTGT\tIIIII\n"+
			"p\t147\tc\t7\t5\t5M\t=\t1\t-11\tATTTT\t!!!!!\n")
		files := []string{pairs + ".cram", pairs + ".detached.cram"}
		run("view", "-C", "-T", ref, "-o", files[0], pairs)
		run("view", "-C", "-T", ref, "--output-fmt-option", "seqs_per_slice=1", "-o", files[1], pairs)
		for _, path := range files {
			run("index", path)
		}
		// Without CIGAR, a linked pair spans its start coordinates. A
		// detached mate has no TLEN unless explicitly requested.
		fields, filter := 64, "tlen == -7"
		o := base
		o.Filter, o.RequiredFields = &filter, &fields
		want := run("bedcov", "-c", "-d1", "--input-fmt-option", "required_fields=64", "--input-fmt-option", "filter="+filter, bed, files[0], files[1])
		var out bytes.Buffer
		if err := Bedcov(bed, files, &out, io.Discard, o); err != nil {
			t.Fatal(err)
		}
		if !bytes.Equal(out.Bytes(), want) {
			t.Errorf("got %q, want %q", out.String(), want)
		}
	})
	base.Reference = wrong
	if err := Bedcov(bed, inputs[2:], io.Discard, io.Discard, base); err == nil || !strings.Contains(err.Error(), "MD5 mismatch") {
		t.Fatalf("wrong reference: got %v, want MD5 mismatch", err)
	}
}
