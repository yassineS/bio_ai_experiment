package fixtures

import (
	"bytes"
	"encoding/binary"
	"fmt"
	"os"
	"path/filepath"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/bgzf"
)

// AddOptionInputs creates synthetic alignment, array and classifier inputs in a private
// run directory. Model arguments are prefixes without the .som suffix.
func (m *Manifest) AddOptionInputs(dir string) error {
	if m.Path("fasta") == "" {
		return fmt.Errorf("option fixtures require an indexed FASTA")
	}
	var array, vcf, table bytes.Buffer
	array.WriteString(`##fileformat=VCFv4.2
##contig=<ID=chr1,length=250000>
##contig=<ID=chr2,length=250000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=BAF,Number=1,Type=Float,Description="B allele frequency">
##FORMAT=<ID=LRR,Number=1,Type=Float,Description="Intensity">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S
`)
	for c := 1; c <= 2; c++ {
		for i := 0; i < 3000; i++ {
			gt := []string{"0/0", "0/1", "1/1"}[i%3]
			b := []float64{.02, .50, .98}[i%3] + float64(i%11-5)*.003
			fmt.Fprintf(&array, "chr%d\t%d\t.\tA\tC\t50\tPASS\t.\tGT:BAF:LRR\t%s:%.3f:0.0\n", c, i*50+1, gt, b)
		}
	}
	vcf.WriteString("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
	for i := 0; i <= 100; i++ {
		fmt.Fprintf(&vcf, "chr1\t%d\t.\tA\tC\t%d\tPASS\t.\n", i+1, i)
		fmt.Fprintf(&table, "2\t%.2f\n", float64(i)/100)
	}
	// One 2x2 map, one feature (QUAL scaled to [0,1]). The two
	// serializers differ but weights and occupancy are identical.
	var ours, up bytes.Buffer
	ours.WriteString("SOMGO1")
	up.WriteString("SOMv1")
	nodes := []float64{0, .25, .75, 1, 1, .5, 1, 1}
	for _, v := range []any{.9, []int32{1, 4}, []byte("QUAL"), []float64{0, 100}, []int32{1, 2, 2, 1, 4}, nodes} {
		if err := binary.Write(&ours, binary.LittleEndian, v); err != nil {
			return err
		}
	}
	for _, v := range []any{[]int32{1, 4, 1}, nodes} {
		if err := binary.Write(&up, binary.NativeEndian, v); err != nil {
			return err
		}
	}
	// Paired BED6 intervals for ampliconclip and ampliconstats. Small
	// contains reads spanning both ends, plus reads on unlisted contigs.
	const primers = `chr1	5	30	amp1_L	0	+
chr1	140	166	amp1_R	0	-
chr1	400	430	amp2_L	0	+
chr1	560	590	amp2_R	0	-
chr2	300	330	amp3_L	0	+
chr2	425	452	amp3_R	0	-
`
	// Both sides index the same compressed bytes. The custom .gzi files
	// are then comparable even if their default compressors differ.
	var compressed bytes.Buffer
	zw := bgzf.NewWriter(&compressed)
	bases := strings.Repeat("ACGT", 20000)
	if _, err := fmt.Fprintf(zw, "@longread\n%s\n+\n%s\n", bases, strings.Repeat("IJKL", 20000)); err != nil {
		return err
	}
	if err := zw.Close(); err != nil {
		return err
	}
	for k, b := range map[string][]byte{
		"bedcov_regions":    []byte("#chrom\tstart\tend\tname\nchr2\t500\t2310\tshort\nchr1\t10\t6000\tlong\nchr1\t200\t700\tnested\nchr3\t1500\t6000\tthird\n"),
		"dict_alt":          []byte("@HD\tVN:1.6\nchr2\t0\tchr1\nchr3\nchr2\n"),
		"sample_references": []byte(m.Path("fasta") + "\n"),
		"long_fastq_bgzf":   compressed.Bytes(),
		"array":             array.Bytes(), "somvcf": vcf.Bytes(), "somtable": table.Bytes(),
		"somgo": ours.Bytes(), "somup": up.Bytes(),
		"snps":           []byte("chr1\t10\t.\tN\nchr2\t57\t.\tT\n"),
		"primers":        []byte(primers),
		"fa_regions":     []byte("chr2:34-56\nchr1:20-167\n"),
		"fq_regions":     []byte("read000000/1:12-81\nread000001/1:1-59\n"),
		"single_primers": []byte(primers[:strings.Index(primers, "chr2")]),
	} {
		path := filepath.Join(dir, k)
		m.Files[k] = path
		if k == "somgo" || k == "somup" {
			path += ".som"
		}
		if err := os.WriteFile(path, b, 0600); err != nil {
			return err
		}
	}
	return nil
}
