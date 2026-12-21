package samtools

import (
	"os/exec"
	"strconv"
	"strings"
	"testing"
)

func TestFlags(t *testing.T) {
	var out strings.Builder
	err := Flags(&out, []string{"0", "012", "read2,paired,PAIRED", "0x1000", "0x41", "bad"})
	want := "0x0\t0\t\n0xa\t10\tPROPER_PAIR,MUNMAP\n0x81\t129\tPAIRED,READ2\n0x1000\t4096\t\n0x41\t65\tPAIRED,READ1\n"
	if err == nil || out.String() != want {
		t.Fatalf("got %q, err %v", out.String(), err)
	}
	for _, arg := range []string{"-1", "0x80000000", "4294967295", "READ", "PAIRED,", "dup,,read1", "bad"} {
		if _, ok := parseFlagWord(arg); ok {
			t.Errorf("accepted %q", arg)
		}
	}
}

func TestFlagsLongToInt(t *testing.T) {
	for arg, want := range map[string]int{
		"0x100000000": 0, "4294967297": 1, "-4294967295": 1, "-9223372036854775809": 0,
	} {
		if got, ok := parseFlagWord(arg); !ok || got != want {
			t.Errorf("%s: got %d, %t, want %d", arg, got, ok, want)
		}
	}
}

func TestFlagsUpstream(t *testing.T) {
	bin := upstreamSamtoolsBinary(t)
	args := []string{"flags"}
	for mask := 0; mask < 4096; mask++ {
		args = append(args, strconv.Itoa(mask))
	}
	want, err := exec.Command(bin, args...).Output()
	if err != nil {
		t.Fatal(err)
	}
	var got strings.Builder
	if err := Flags(&got, args[1:]); err != nil {
		t.Fatal(err)
	}
	if got.String() != string(want) {
		t.Fatal("flag conversions differ from upstream")
	}
}
