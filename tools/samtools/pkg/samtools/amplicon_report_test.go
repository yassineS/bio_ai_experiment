package samtools

import (
	"bufio"
	"slices"
	"strings"
	"testing"
)

func TestAmpDepthRuns(t *testing.T) {
	for _, tc := range []struct {
		name      string
		length    int
		changes   map[int]int
		tolerance float64
		want      string
	}{
		{"empty", 1000000000, nil, 0, "\t0,1000000000"},
		{"inverted bounds", 6, map[int]int{2: 3, 4: -3}, -.1, "\t0,2\t3,1\t3,1\t0,2"},
		{"gaps", 14, map[int]int{2: 1, 5: 2, 7: -3, 12: 1, 14: -1}, 0, "\t0,2\t1,3\t3,2\t0,5\t1,2"},
		// The first two values (10 and 12) admit 13 after moving
		// the midpoint to 11. The final midpoint 11.5 truncates to 11.
		{"moving midpoint", 10, map[int]int{0: 10, 2: 2, 5: 1, 9: 1}, .2, "\t11,9\t14,1"},
	} {
		t.Run(tc.name, func(t *testing.T) {
			var b strings.Builder
			w := bufio.NewWriter(&b)
			writeAmpDepth(w, tc.changes, tc.length, tc.tolerance)
			if err := w.Flush(); err != nil {
				t.Fatal(err)
			}
			if b.String() != tc.want {
				t.Errorf("got %q, want %q", b.String(), tc.want)
			}
		})
	}
}

func TestBinAmpCoords(t *testing.T) {
	rows := []ampTuple{
		{ampCoord{11, 31}, ampFreq{3, 0}},
		{ampCoord{12, 32}, ampFreq{3, 0}},
		{ampCoord{10, 30}, ampFreq{3, 0}},
		{ampCoord{11, 32}, ampFreq{2, 2}},
		{ampCoord{14, 31}, ampFreq{1, 0}},
	}
	// Equal-frequency coordinates cluster at the median start.
	// Distinct statuses and the half-bin boundary remain separate.
	want := []ampTuple{
		{ampCoord{11, 31}, ampFreq{9, 0}},
		{ampCoord{11, 32}, ampFreq{2, 2}},
		{ampCoord{14, 31}, ampFreq{1, 0}},
	}
	if got := binAmpCoords(rows, 6); !slices.Equal(got, want) {
		t.Fatalf("got %v, want %v", got, want)
	}
}

func TestAmpCoverageAcrossFiles(t *testing.T) {
	o := AmpliconStatsOptions{Depths: []int{1, 2}}
	ref := &ampRef{name: "ref", length: 10, nref: 1, regions: []ampRegion{
		{minLeft: 1, maxLeft: 2, minRight: 5, maxRight: 6},
		{minLeft: 4, maxLeft: 4, minRight: 7, maxRight: 7},
	}}
	s := newAmpStats(ref, o)
	s.total = 4
	s.values[0].reads = 3
	s.values[1].reads = 1
	copy(s.values[0].coverage, []int{9, 0, 1, 2, 3, 9})
	copy(s.values[1].coverage, []int{0, 0, 1, 2})
	var b strings.Builder
	if err := reportAmpStats(&b, o, "sample", false, 2, []*ampStats{s}); err != nil {
		t.Fatal(err)
	}
	// The overlapping bases count once for consensus depth, but are
	// evaluated independently for each amplicon's coverage percentage.
	for _, line := range []string{
		"FSS\tsample\tref\tconsensus depth count < 2 and >= 2:\t3\t3",
		"FPCOV-1\tsample\t75.00\t50.00",
		"FPCOV-2\tsample\t50.00\t25.00",
		"FTCOORD\tsample\t0",
	} {
		if !strings.Contains(b.String(), line+"\n") {
			t.Errorf("missing %q in %q", line, b.String())
		}
	}
	combined := newAmpStats(ref, o)
	combined.merge(s, 4)
	combined.merge(newAmpStats(ref, o), 0)
	b.Reset()
	if err := reportAmpStats(&b, o, "COMBINED", true, 2, []*ampStats{combined}); err != nil {
		t.Fatal(err)
	}
	for _, line := range []string{
		"CREADS\tMEAN\t1.5\t0.5",
		"CRPERC\tSTDDEV\t37.500\t12.500",
		"CPCOV-2\tMEAN\t25.0\t12.5",
		"CPCOV-2\tSTDDEV\t25.0\t12.5",
	} {
		if !strings.Contains(b.String(), line+"\n") {
			t.Errorf("missing %q in %q", line, b.String())
		}
	}
}

func TestAmpCoordOrderAfterResize(t *testing.T) {
	ref := &ampRef{nref: 1}
	s := newAmpStats(ref, AmpliconStatsOptions{})
	var keys []uint64
	for i := 1; i <= 100; i++ {
		key := ampCoord{start: i, end: i + 100}
		keys = append(keys, uint64(i)|uint64(i+100)<<32)
		s.noteAmpCoord(0, key)
		s.coords[0][key] = ampFreq{count: i}
		// Duplicates can trigger a resize at the load threshold.
		s.noteAmpCoord(0, key)
		keys = append(keys, keys[len(keys)-1])
		var want []ampCoord
		for _, k := range refKhashKickout(keys) {
			if k != 0 {
				want = append(want, unpackAmpCoord(k))
			}
		}
		if got := s.ampCoordKeys(0); !slices.Equal(got, want) {
			t.Fatalf("iteration after %d keys: got %v, want %v", i, got, want)
		}
	}

	next := newAmpStats(ref, AmpliconStatsOptions{})
	next.reuseAmpCoordOrder(s)
	if got := next.ampCoordKeys(0); len(got) != 0 {
		t.Fatalf("reset left stale counts: %v", got)
	}
	for i := 1; i <= 100; i++ {
		if _, retained := next.coordOrder[0].get(uint64(i) | uint64(i+100)<<32); retained != (i >= 5) {
			t.Fatalf("key %d retained = %v", i, retained)
		}
	}
}
