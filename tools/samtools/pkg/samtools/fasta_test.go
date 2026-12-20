package samtools

import (
	"os"
	"path/filepath"
	"testing"
)

func TestFastaGroups(t *testing.T) {
	dir := t.TempDir()
	path := filepath.Join(dir, "input.sam")
	data := "@HD\tVN:1.6\n@SQ\tSN:r\tLN:100\n" +
		"a\t147\tr\t50\t60\t1S3M2S\t=\t10\t-43\tAGCGTT\tABCDEF\n" +
		"a\t99\tr\t10\t60\t6M\t=\t50\t43\tAAAAAA\t*\n" +
		"a\t99\tr\t10\t60\t6M\t=\t50\t43\tGCTTAT\tIIIIII\tRX:Z:AT\n" +
		"b\t73\tr\t10\t60\t6M\t*\t0\t0\tAAAAAA\tIIIIII\n"
	if err := os.WriteFile(path, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	o := FastaOptions{Paired: path + ".pairs", Singleton: path + ".single", AlwaysSuffix: true, NoClip: true, ClipTag: "s0", Tags: []string{"s0"}, UMI: true, UMITags: []string{"RX"}}
	if err := Fasta(path, o); err != nil {
		t.Fatal(err)
	}
	for file, want := range map[string]string{o.Paired: ">a:AT/1\nGCTTAT\n>a/2\ts0:Z:2S3M1S:AAT:FEA\nCGC\n", o.Singleton: ">b/1\nAAAAAA\n"} {
		got, err := os.ReadFile(file)
		if err != nil || string(got) != want {
			t.Errorf("%s: got %q: %v", file, got, err)
		}
	}
}

func TestFastaBarcodeAndClipSelection(t *testing.T) {
	dir := t.TempDir()
	input := filepath.Join(dir, "in.sam")
	data := "@HD\tVN:1.6\n@SQ\tSN:r\tLN:100\n" +
		"a#12\t99\tr\t10\t60\t6M\t=\t50\t43\taaaatt\tABCDEF\tBC:Z:ag-tt\tRX:Z:GT\tOX:Z:aa-cc\n" +
		"a#12\t147\tr\t50\t60\t1S3M2S\t=\t10\t-43\tAGCGTT\t*\tBC:Z:TA+TC\n" +
		"b\t65\tr\t10\t60\t6S\t=\t50\t43\tAGCGTT\tABCDEF\n" +
		"b\t129\tr\t50\t60\t6M\t=\t10\t-43\tAGCGTT\tABCDEF\tBC:Z:AC\n"
	if err := os.WriteFile(input, []byte(data), 0600); err != nil {
		t.Fatal(err)
	}
	o := FastaOptions{Paired: input + ".paired", Singleton: input + ".single", IndexPaths: [2]string{input + ".i1", input + ".i2"}, IndexFormat: "i*i*", Barcode: "BC", Quality: "QT", AlwaysSuffix: true, Illumina: true, UMI: true, UMITags: []string{"OX", "RX"}, NoClip: true, ClipTag: "s0", Tags: []string{"s0", "BC"}}
	if err := Fasta(input, o); err != nil {
		t.Fatal(err)
	}
	const a1 = ">a:AA+CC#12/1 1:N:0:AG+TT\tBC:Z:ag-tt\n"
	const a2 = ">a#12/2 2:N:0:AG+TT\tBC:Z:ag-tt\ts0:Z:2S3M1S:AAT:   \n"
	const b2 = ">b/2 2:N:0:AC\tBC:Z:AC\n"
	for file, want := range map[string]string{o.Paired: a1 + "AAAATT\n" + a2 + "CGC\n", o.Singleton: b2 + "AGCGTT\n", o.IndexPaths[0]: a1 + "AG\n" + b2 + "AC\n", o.IndexPaths[1]: a1 + "TT\n"} {
		got, err := os.ReadFile(file)
		if err != nil || string(got) != want {
			t.Errorf("%s got %q, want %q, err %v", file, got, want, err)
		}
	}
}
