package main

import (
	"flag"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/cliflag"
)

func TestHeadCLIOptionLimits(t *testing.T) {
	for _, tc := range []struct {
		args             []string
		headers, records uint64
	}{
		{[]string{"-h0", "-n03"}, 0, 3},
		{[]string{"-h2junk", "-n3", "-n", "bad"}, 2, 0},
		{[]string{"-h18446744073709551616"}, ^uint64(0), 0},
		{[]string{"--headers", "-1", "--records=0x11"}, ^uint64(0), 17},
		{[]string{"--header=010", "--rec", "-1"}, 8, ^uint64(0)},
		{[]string{"-n", "-1", "-h", "0x10"}, 16, ^uint64(0)},
	} {
		fs := flag.NewFlagSet("head", flag.ContinueOnError)
		var h, n uint64
		fs.Func("h", "", headLimit(&h))
		fs.Func("headers", "", headLimit(&h))
		fs.Func("n", "", headLimit(&n))
		fs.Func("records", "", headLimit(&n))
		args := append([]string{"input.bam"}, tc.args...)
		if err := cliflag.Parse(fs, headArgs(fs, args)); err != nil {
			t.Fatal(err)
		}
		if h != tc.headers || n != tc.records || fs.NArg() != 1 || fs.Arg(0) != "input.bam" {
			t.Errorf("%q: got %d headers, %d records, args %q", args, h, n, fs.Args())
		}
	}
}
