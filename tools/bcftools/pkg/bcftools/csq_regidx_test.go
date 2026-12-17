package bcftools

import (
	"container/heap"
	"runtime"
	"slices"
	"strings"
	"testing"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/gff"
)

func TestCSQRegionTies(t *testing.T) {
	// Original feature ranks are deliberately scrambled to simulate Go map iteration.
	starts := []int{4, 4, 3, 1, 1, 4, 4, 3, 3, 3, 2, 1}
	rank := []int{10, 7, 11, 1, 6, 8, 2, 3, 0, 4, 5, 9}
	sortCSQRegions(len(rank), func(i, j int) bool { return rank[i] < rank[j] }, func(i, j int) bool { return starts[rank[i]] < starts[rank[j]] }, func(i, j int) { rank[i], rank[j] = rank[j], rank[i] })
	want := []int{3, 4, 11, 10, 2, 7, 8, 9, 0, 1, 5, 6}
	if runtime.GOOS == "darwin" {
		// qsort of pointers with the vendored bcftools regidx comparator.
		want = []int{4, 3, 11, 10, 7, 9, 2, 8, 6, 1, 5, 0}
	}
	if !slices.Equal(rank, want) {
		t.Fatalf("got %v, want %v", rank, want)
	}
}

func TestCSQTranscriptFlushTies(t *testing.T) {
	var h transcriptHeap
	for _, id := range []string{"a", "b", "c", "d"} {
		heap.Push(&h, &hapTranscript{tr: &CSQTranscript{ID: id}, end0: 9})
	}
	for _, want := range []string{"a", "d", "c", "b"} {
		if got := heap.Pop(&h).(*hapTranscript).tr.ID; got != want {
			t.Fatalf("got %q, want %q", got, want)
		}
	}
}

func TestCSQIncompleteTerminalCodon(t *testing.T) {
	for _, strand := range []gff.Strand{gff.StrandForward, gff.StrandReverse} {
		exons := []CSQExon{{Start: 1, End: 4}, {Start: 8, End: 8}}
		want := CSQExon{Start: 1, End: 3}
		if strand == gff.StrandReverse {
			exons = []CSQExon{{Start: 1, End: 1}, {Start: 5, End: 8}}
			want = CSQExon{Start: 6, End: 8}
		}
		tr := &CSQTranscript{Strand: strand, Biotype: "protein_coding", CDSExons: exons}
		finalizeTranscript(tr, nil)
		if !tr.Trim3 || !slices.Equal(tr.CDSExons, []CSQExon{want}) {
			t.Fatalf("strand %c: trim=%v CDS=%v", strand, tr.Trim3, tr.CDSExons)
		}
	}
}

func TestCSQSpliceSynonymyNeedsCDSContext(t *testing.T) {
	ht := &hapTranscript{tr: &CSQTranscript{Strand: gff.StrandForward}, ref: []byte(strings.Repeat("A", 2*nRefPad+50)), end0: 49}
	for _, coding := range []bool{false, true} {
		s := hapSplice{ht: ht, ref: "A", alt: "AA", pos: 13, checkRegEnd: true, setRefAlt: coding}
		s.run(1, 10)
		if s.csq&csqSpliceRegion == 0 || (s.csq&csqSynonymous != 0) != coding {
			t.Fatalf("coding=%v, unexpected splice flags %x", coding, s.csq)
		}
	}
}
