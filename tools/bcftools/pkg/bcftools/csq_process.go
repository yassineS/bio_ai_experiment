// Top-level processing loop for the bcftools csq haplotype engine: the
// vbuf / pos2vbuf variant buffer, csqStage, the test_cds / test_utr /
// test_splice / test_tscript dispatch and the transcript-boundary
// flushing. Ports csq.c's process / vbuf_push / vbuf_flush / hap_flush.

package bcftools

import (
	"container/heap"
	"fmt"
	"sort"
	"strconv"
	"strings"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/gff"
	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/vcf"
)

// hapRecord wraps a VCF variant with the engine's working fields: a
// 0-based position and trimmed/uppercased ref/alt allele strings.
type hapRecord struct {
	v    *vcf.Variant
	pos  int      // 0-based
	rlen int      // len(REF)
	ref  string   // REF, uppercased
	alt  []string // index 0 unused; alt[i] is the i-th ALT
}

// newHapRecord builds a hapRecord from a VCF variant.
func newHapRecord(v *vcf.Variant) *hapRecord {
	ref := upperStr(v.Ref)
	alts := make([]string, len(v.Alt)+1)
	for i, a := range v.Alt {
		alts[i+1] = upperStr(a)
	}
	return &hapRecord{
		v:    v,
		pos:  v.Pos - 1,
		rlen: len(ref),
		ref:  ref,
		alt:  alts,
	}
}

// upperStr uppercases an ASCII string.
func upperStr(s string) string {
	b := []byte(s)
	for i := range b {
		b[i] = upper(b[i])
	}
	return string(b)
}

// process is the per-record entry point. It buffers the record, runs
// the consequence dispatch, then flushes any transcripts and buffered
// records that the new position has moved past.
func (e *hapEngine) process(v *vcf.Variant) error {
	rec := newHapRecord(v)

	// gVCF / no-alt records carry no consequence.
	callCsq := len(rec.alt) > 1
	if callCsq && len(rec.alt) == 2 && (rec.alt[1] == "" || rec.alt[1] == "*" || rec.alt[1] == ".") {
		callCsq = false
	}
	for i := 1; i < len(rec.alt); i++ {
		if rec.alt[i] == "" {
			rec.alt[i] = "."
		}
	}

	if !callCsq {
		e.vbufPush(rec)
		e.hapFlush(rec.pos - 1)
		e.vbufFlush(rec.pos - 1)
		return nil
	}

	if e.rid != "" && e.rid != v.Chrom {
		e.hapFlush(maxPos)
		e.vbufFlush(maxPos)
	}
	e.rid = v.Chrom
	vb := e.vbufPush(rec)

	if !hasSymbolicAlt(rec) {
		var hit bool
		if e.opts.LocalCSQ {
			// -l/--local-csq: annotate this record's coding consequence
			// independently (no haplotype tree). test_cds_local does not
			// extend vb.keepUntil, so records flush per-record.
			hit = e.testCDSLocal(rec)
		} else {
			var err error
			hit, err = e.testCDS(rec, vb)
			if err != nil {
				return err
			}
		}
		hit = e.testUTR(rec) || hit
		hit = e.testSplice(rec) || hit
		if !hit {
			e.testTscript(rec)
		}
	}

	if rec.pos > 0 {
		e.hapFlush(rec.pos - 1)
		e.vbufFlush(rec.pos - 1)
	}
	return nil
}

// finish flushes all remaining transcripts and buffered records.
func (e *hapEngine) finish() {
	e.hapFlush(maxPos)
	e.vbufFlush(maxPos)
}

const maxPos = int(^uint(0) >> 1)

// hasSymbolicAlt reports whether the first ALT is a symbolic allele.
func hasSymbolicAlt(rec *hapRecord) bool {
	return len(rec.alt) > 1 && len(rec.alt[1]) > 0 && rec.alt[1][0] == '<'
}

// vbufPush buffers a VCF record, clustering records that share a
// position into one vbuf. Ports vbuf_push.
func (e *hapEngine) vbufPush(rec *hapRecord) *vbuf {
	var vb *vbuf
	if n := len(e.vcfBuf); n > 0 && e.vcfBuf[n-1].vrec[0].rec.Pos == rec.v.Pos {
		vb = e.vcfBuf[n-1]
	} else {
		vb = &vbuf{}
		e.vcfBuf = append(e.vcfBuf, vb)
	}
	vr := &vrecBuf{rec: rec.v}
	vb.vrec = append(vb.vrec, vr)
	e.pos2vbuf[rec.pos] = vb
	return vb
}

// hapFlush finalises transcripts whose end has been passed, running the
// haplotype tree and staging compound consequences. Ports hap_flush.
func (e *hapEngine) hapFlush(pos int) {
	for len(e.activeTr) > 0 && e.activeTr[0].end0 <= pos {
		ht := heap.Pop(&e.activeTr).(*hapTranscript)
		if ht.root != nil && len(ht.root.child) > 0 {
			e.hapFinalize(ht)
			if e.textMode {
				// -O t (FT_TAB_TEXT): stage per-(sample,haplotype)
				// consequence tuples, mirroring upstream hap_flush's
				// FT_TAB_TEXT branch. The no-GT case stages once with
				// ismpl=-1; otherwise per sample × haplotype (ihap=j+1).
				if e.phase == phaseDropGT {
					e.hapStageText(ht.hap[0], -1, 0)
				} else {
					for i, hdrIdx := range e.samples {
						for j := 0; j < 2; j++ {
							e.hapStageText(ht.hap[i*2+j], hdrIdx, j+1)
						}
					}
				}
			} else if e.phase != phaseDropGT {
				for i, hdrIdx := range e.samples {
					for j := 0; j < 2; j++ {
						e.hapStageVCF(ht.hap[i*2+j], hdrIdx, j)
					}
				}
			}
		}
	}
}

// hapStageText walks a leaf hapNode's csqList and stages each consequence
// as a (idx, ismpl, ihap) text tuple, mirroring upstream's
// hap_stage_text. Unlike the VCF path it does not apply the ncsq2 cap
// (text output is not packed into a fixed-width FORMAT field).
func (e *hapEngine) hapStageText(node *hapNode, ismpl, ihap int) {
	if node == nil || len(node.csqList) == 0 {
		return
	}
	for _, csq := range node.csqList {
		e.textStage(csq, ismpl, ihap)
	}
}

// textStage records one (idx, ismpl, ihap) tuple against the
// consequence's buffered record, deduplicating exact repeats. Ports
// upstream text_stage. csq.vrec/csq.idx must already be resolved by
// csqPush.
func (e *hapEngine) textStage(csq *csqEntry, ismpl, ihap int) {
	if csq == nil || csq.vrec == nil {
		return
	}
	vrec := csq.vrec
	if csq.idx < 0 || csq.idx >= len(vrec.vcsq) {
		return
	}
	for _, t := range vrec.txt {
		if t.idx == csq.idx && t.ismpl == ismpl && t.ihap == ihap {
			return
		}
	}
	vrec.txt = append(vrec.txt, txtCsq{idx: csq.idx, ismpl: ismpl, ihap: ihap})
}

// hapStageVCF walks a leaf hapNode's csqList and sets the FORMAT/BCSQ
// bits for the given sample/haplotype, mirroring upstream's
// hap_stage_vcf. The leaf-index encoding is hi = 2*ismpl + ihap, so we
// pass (ismpl, ihap) in directly. When icsq2 (= 2*csq.idx+ihap) hits
// the ncsq2 cap we break the loop, just like upstream.
func (e *hapEngine) hapStageVCF(node *hapNode, ismpl, ihap int) {
	if node == nil || len(node.csqList) == 0 || ismpl < 0 {
		return
	}
	for _, csq := range node.csqList {
		if csq.vrec == nil {
			continue
		}
		icsq2 := 2*csq.idx + ihap
		if icsq2 >= e.ncsq2 {
			break
		}
		e.setFmtBit(csq.vrec, ismpl, icsq2)
	}
}

// setFmtBit allocates vrec.fmtBM lazily and sets one (ismpl,icsq2) bit.
func (e *hapEngine) setFmtBit(vrec *vrecBuf, ismpl, icsq2 int) {
	if e.nfmtBcsq <= 0 || len(e.samples) == 0 {
		return
	}
	if vrec.fmtBM == nil {
		vrec.fmtBM = make([]uint32, len(e.samples)*e.nfmtBcsq)
	}
	ival, ibit := icsq2ToBit(icsq2)
	if 1+ival > vrec.nfmt {
		vrec.nfmt = 1 + ival
	}
	vrec.fmtBM[ismpl*e.nfmtBcsq+ival] |= 1 << uint(ibit)
}

// vbufFlush emits buffered VCF records whose annotations are complete
// (no active transcript still overlaps them). Ports vbuf_flush.
func (e *hapEngine) vbufFlush(pos int) {
	for len(e.vcfBuf) > 0 {
		vb := e.vcfBuf[0]
		if len(e.activeTr) > 0 {
			// Cannot emit a record while a transcript that may still
			// receive variants for it is active.
			if vb.keepUntil > pos {
				break
			}
		}
		e.vcfBuf = e.vcfBuf[1:]
		vbPos := -1
		if len(vb.vrec) > 0 {
			vbPos = vb.vrec[0].rec.Pos - 1
		}
		for _, vr := range vb.vrec {
			if e.textMode {
				// -O t: render the staged text tuples into "CSQ\t..."
				// lines instead of writing a VCF record. Mirrors the
				// FT_TAB_TEXT branch of upstream vbuf_flush.
				for i := range vr.txt {
					if line, ok := e.textPrintVcsq(vr, &vr.txt[i]); ok {
						e.outText = append(e.outText, line)
					}
				}
				continue
			}
			if len(vr.vcsq) > 0 {
				var parts []string
				for i := range vr.vcsq {
					parts = append(parts, kputVcsq(&vr.vcsq[i]))
				}
				setInfoField(vr.rec, e.opts.CustomTag, joinComma(parts))
				e.emitFmtBCSQ(vr)
			}
			e.out = append(e.out, vr.rec)
		}
		if vbPos >= 0 {
			delete(e.pos2vbuf, vbPos)
		}
	}
}

// textPrintVcsq renders one staged text tuple into a complete output
// line, mirroring upstream's text_print_vcsq:
//
//	CSQ\t<sample>\t<haplotype>\t<chrom>\t<pos>\t<consequence>\n
//
// The sample is "-" when ismpl<0 (genotypes dropped); the haplotype is
// the 1-based number, or "-" when ihap<=0. Consequences flagged
// CSQ_PRINTED_UPSTREAM (the @pos back-references) are skipped — tab text
// output is consequence-centric and prints only the canonical record.
// ok is false when the tuple references a flagged or out-of-range entry.
func (e *hapEngine) textPrintVcsq(vr *vrecBuf, txt *txtCsq) (string, bool) {
	if txt.idx < 0 || txt.idx >= len(vr.vcsq) {
		return "", false
	}
	vc := &vr.vcsq[txt.idx]
	if vc.typ&csqPrintedUpstream != 0 {
		return "", false
	}
	smpl := "-"
	if txt.ismpl >= 0 && txt.ismpl < len(e.hdr.Samples) {
		smpl = e.hdr.Samples[txt.ismpl]
	}
	hap := "-"
	if txt.ihap > 0 {
		hap = strconv.Itoa(txt.ihap)
	}
	chrom := vr.rec.Chrom
	pos := vr.rec.Pos // already 1-based in vcf.Variant
	csqStr := kputVcsq(vc)
	var sb strings.Builder
	sb.WriteString("CSQ\t")
	sb.WriteString(smpl)
	sb.WriteByte('\t')
	sb.WriteString(hap)
	sb.WriteByte('\t')
	sb.WriteString(chrom)
	sb.WriteByte('\t')
	sb.WriteString(strconv.Itoa(pos))
	sb.WriteByte('\t')
	sb.WriteString(csqStr)
	sb.WriteByte('\n')
	return sb.String(), true
}

// emitFmtBCSQ serialises the per-record FORMAT/BCSQ bitmask into the
// variant's per-sample FORMAT slot. Mirrors upstream's
// bcf_update_format_int32 in vbuf_flush (csq.c:2833-2839): the per-
// sample stride is trimmed to vrec.nfmt (so common short cases emit a
// single int rather than the full nfmtBcsq width), and rows are
// memmoved down accordingly.
func (e *hapEngine) emitFmtBCSQ(vr *vrecBuf) {
	if e.phase == phaseDropGT || len(e.samples) == 0 || vr.fmtBM == nil || vr.nfmt == 0 {
		return
	}
	stride := vr.nfmt
	rec := vr.rec
	if rec == nil {
		return
	}
	// Build per-sample formatted values. Encoded as the raw int32 in
	// decimal, ',' joined when stride > 1, matching how upstream's
	// bcftools query reads FORMAT/BCSQ as a comma-separated int list.
	if len(rec.Samples) < len(e.hdr.Samples) {
		// Pad missing trailing samples (rare for csq inputs but cheap).
		for i := len(rec.Samples); i < len(e.hdr.Samples); i++ {
			rec.Samples = append(rec.Samples, vcf.Sample{Name: e.hdr.Samples[i], Data: map[string]string{}})
		}
	}
	tag := e.opts.CustomTag
	hasTag := false
	for _, f := range rec.Format {
		if f == tag {
			hasTag = true
			break
		}
	}
	if !hasTag {
		rec.Format = append(rec.Format, tag)
	}
	for _, hdrIdx := range e.samples {
		if hdrIdx >= len(rec.Samples) {
			continue
		}
		if rec.Samples[hdrIdx].Data == nil {
			rec.Samples[hdrIdx].Data = map[string]string{}
		}
		var sb strings.Builder
		for k := 0; k < stride; k++ {
			if k > 0 {
				sb.WriteByte(',')
			}
			val := vr.fmtBM[hdrIdx*e.nfmtBcsq+k]
			sb.WriteString(strconv.FormatUint(uint64(val), 10))
		}
		rec.Samples[hdrIdx].Data[tag] = sb.String()
	}
}

// joinComma joins consequence strings with commas.
func joinComma(parts []string) string {
	out := ""
	for i, p := range parts {
		if i > 0 {
			out += ","
		}
		out += p
	}
	return out
}

// stageOneCsq stages a non-haplotype consequence (UTR / splice /
// intron / non-coding) against a record. Ports the csq_stage path for
// these simple consequences: csqPush deduplicates into vrec.vcsq and
// returns the canonical INFO/BCSQ idx; then for each sample whose GT
// carries this ALT, set the corresponding (ismpl,icsq2) bit in
// vrec.fmtBM (mirroring upstream's per-haplotype loop in csq_stage).
func (e *hapEngine) stageOneCsq(rec *hapRecord, typ uint32, t *CSQTranscript, ial int) {
	entry := &csqEntry{pos: rec.pos}
	entry.typ.typ = typ
	entry.typ.biotype = t.Biotype
	entry.typ.strand = strandCode(t.Strand)
	entry.typ.trid = t.ID
	entry.typ.vcfIal = ial
	entry.typ.gene = t.Gene
	e.pushSimple(entry, rec.v)
}

// pushSimple stages a simple (non-haplotype-tree) consequence: it runs
// csqPush, then dispatches to the FORMAT/BCSQ bit path or, in -O t text
// mode, to text staging. It mirrors upstream csq_stage's branching,
// including the PHASE_DROP_GT skip when the consequence already existed.
// It is the shared entry point for both the haplotype-aware simple
// consequences (stageOneCsq) and the local-csq path (csq_local.go).
func (e *hapEngine) pushSimple(entry *csqEntry, rec *vcf.Variant) {
	existed := e.csqPush(entry, rec)
	if e.textMode {
		if existed && e.phase == phaseDropGT {
			return
		}
		e.stageSimpleText(entry, rec)
		return
	}
	e.stageSimpleFmtBits(entry, rec)
}

// stageSimpleText stages text tuples for a simple (non-haplotype-tree)
// consequence, mirroring the FT_TAB_TEXT path of upstream csq_stage:
// the no-GT case stages once with ismpl=-1, ihap=0; otherwise it stages
// (ismpl, j+1) for every sample/haplotype whose GT carries the ALT.
func (e *hapEngine) stageSimpleText(entry *csqEntry, rec *vcf.Variant) {
	if entry.vrec == nil {
		return
	}
	if e.phase == phaseDropGT || len(e.samples) == 0 || !recordHasGT(rec) {
		// No genotypes to attribute the consequence to (ngt<=0 upstream):
		// stage a single sample-agnostic tuple.
		e.textStage(entry, -1, 0)
		return
	}
	for _, hdrIdx := range e.samples {
		if hdrIdx >= len(rec.Samples) {
			continue
		}
		gt := rec.Samples[hdrIdx].Data["GT"]
		alleles, _ := csqGTAlleles(gt)
		for j, ial := range alleles {
			if j >= 2 {
				break
			}
			if ial <= 0 || ial != entry.typ.vcfIal {
				continue
			}
			e.textStage(entry, hdrIdx, j+1)
		}
	}
}

// recordHasGT reports whether the record declares a GT FORMAT field,
// approximating upstream's bcf_get_genotypes(...) > 0 test used to decide
// whether a consequence can be attributed to specific haplotypes.
func recordHasGT(rec *vcf.Variant) bool {
	for _, f := range rec.Format {
		if f == "GT" {
			return true
		}
	}
	return false
}

// stageSimpleFmtBits sets FORMAT/BCSQ bits for a simple consequence
// (one not produced by the haplotype tree). Mirrors the per-sample
// loop in upstream's csq_stage (csq.c:3382-3419) for VCF output.
func (e *hapEngine) stageSimpleFmtBits(entry *csqEntry, rec *vcf.Variant) {
	if entry.vrec == nil || e.phase == phaseDropGT || len(e.samples) == 0 {
		return
	}
	for _, hdrIdx := range e.samples {
		if hdrIdx >= len(rec.Samples) {
			continue
		}
		gt := rec.Samples[hdrIdx].Data["GT"]
		alleles, _ := csqGTAlleles(gt)
		for j, ial := range alleles {
			if j >= 2 {
				break
			}
			if ial <= 0 || ial != entry.typ.vcfIal {
				continue
			}
			icsq2 := 2*entry.idx + j
			if icsq2 >= e.ncsq2 {
				break
			}
			e.setFmtBit(entry.vrec, hdrIdx, icsq2)
		}
	}
}

// A variant can overlap more than one CDS. Visit them in regidx order
// for both local annotation and the haplotype tree.
type cdsHit struct {
	t     *CSQTranscript
	icds  int
	order int
}

func (e *hapEngine) codingOverlaps(rec *hapRecord) []cdsHit {
	var hits []cdsHit
	for _, t := range e.idx.ByChrom[rec.v.Chrom] {
		if !t.Coding {
			continue
		}
		for icds, cds := range t.CDSExons {
			if !overlapsPad(rec.pos, rec.rlen, cds.Start-1, cds.End-1) {
				continue
			}
			hits = append(hits, cdsHit{t, icds, cds.order})
		}
	}
	// Match idx_cds registration before inserting transcripts into the heap.
	if len(hits) > 1 {
		sort.SliceStable(hits, func(i, j int) bool {
			return hits[i].order < hits[j].order
		})
	}
	return hits
}

// testCDS applies coding variants to the haplotype trees of overlapping
// transcripts. Ports test_cds.
func (e *hapEngine) testCDS(rec *hapRecord, vb *vbuf) (bool, error) {
	hit := false
	for _, h := range e.codingOverlaps(rec) {
		t, icds := h.t, h.icds
		ht := e.getTranscript(t)
		if ht == nil {
			continue
		}
		if ht.end0+1 > vb.keepUntil {
			vb.keepUntil = ht.end0 + 1
		}
		hit = true
		if e.phase == phaseDropGT {
			e.applyCDS(ht, icds, rec)
		} else if err := e.applyCDSSamples(ht, icds, rec); err != nil {
			return hit, err
		}
	}
	return hit, nil
}

// applyCDS extends the haplotype tree for the no-GT (phase drop) case.
func (e *hapEngine) applyCDS(ht *hapTranscript, icds int, rec *hapRecord) {
	if rec.alt[1] == "" || rec.alt[1][0] == '<' || rec.alt[1] == "*" {
		return
	}
	parent := ht.hap[0]
	if parent == nil {
		parent = ht.root
	}
	child := &hapNode{}
	ret := e.hapInit(ht, parent, child, icds, rec, 1)
	if ret != 0 {
		return
	}
	if child.typ == hapSSS {
		entry := &csqEntry{pos: rec.pos}
		entry.typ.typ = child.csq
		entry.typ.biotype = ht.tr.Biotype
		entry.typ.strand = strandCode(ht.tr.Strand)
		entry.typ.trid = ht.tr.ID
		entry.typ.vcfIal = 1
		entry.typ.gene = ht.tr.Gene
		e.csqPush(entry, rec.v)
		return
	}
	parent.nend--
	parent.child = []*hapNode{child}
	ht.hap[0] = child
	child.nend = 1
}

// applyCDSSamples extends the haplotype tree across all samples /
// haplotypes for a record with genotypes. Ports the per-sample loop of
// test_cds. It returns an error for an unphased heterozygous genotype
// under -p require, mirroring upstream csq.c (~line 3274).
func (e *hapEngine) applyCDSSamples(ht *hapTranscript, icds int, rec *hapRecord) error {
	for si, hdrIdx := range e.samples {
		gt := ""
		if hdrIdx < len(rec.v.Samples) {
			gt = rec.v.Samples[hdrIdx].Data["GT"]
		}
		alleles, phased := csqGTAlleles(gt)
		if len(alleles) == 0 || alleles[0] < 0 {
			continue
		}
		ngts := len(alleles)
		if ngts != 1 && ngts != 2 {
			continue
		}
		if ngts > 1 && alleles[1] >= 0 && alleles[0] != alleles[1] {
			if e.phase == phaseMerge {
				if alleles[0] == 0 {
					alleles[0] = alleles[1]
				}
			}
			if !phased {
				switch e.phase {
				case phaseSkip:
					continue
				case phaseNonRef:
					if alleles[0] == 0 {
						alleles[0] = alleles[1]
					} else if alleles[1] == 0 {
						alleles[1] = alleles[0]
					}
				case phaseRequire:
					return fmt.Errorf("Unphased heterozygous genotype at %s:%d, sample %s. See the --phase option.",
						rec.v.Chrom, rec.pos+1, e.hdr.Samples[hdrIdx])
				}
			}
		}
		for ihap := 0; ihap < ngts; ihap++ {
			ial := alleles[ihap]
			if ial < 0 {
				continue
			}
			if ial == 0 {
				continue
			}
			if ial >= len(rec.alt) {
				continue
			}
			if rec.alt[ial] == "" || rec.alt[ial][0] == '<' || rec.alt[ial] == "*" {
				continue
			}
			hi := 2*si + ihap
			parent := ht.hap[hi]
			if parent == nil {
				parent = ht.root
			}
			if parent.curRec == rec.v && ial < len(parent.curChild) && parent.curChild[ial] >= 0 {
				ht.hap[hi] = parent.child[parent.curChild[ial]]
				ht.hap[hi].nend++
				parent.nend--
				continue
			}
			child := &hapNode{}
			ret := e.hapInit(ht, parent, child, icds, rec, ial)
			if ret != 0 {
				continue
			}
			if child.typ == hapSSS {
				entry := &csqEntry{pos: rec.pos}
				entry.typ.typ = child.csq
				entry.typ.biotype = ht.tr.Biotype
				entry.typ.strand = strandCode(ht.tr.Strand)
				entry.typ.trid = ht.tr.ID
				entry.typ.vcfIal = ial
				entry.typ.gene = ht.tr.Gene
				e.csqPush(entry, rec.v)
				e.stageSimpleFmtBits(entry, rec.v)
				continue
			}
			if parent.curRec != rec.v {
				parent.curChild = make([]int, len(rec.alt))
				for j := range parent.curChild {
					parent.curChild[j] = -1
				}
				parent.curRec = rec.v
			}
			j := len(parent.child)
			parent.child = append(parent.child, child)
			parent.curChild[ial] = j
			ht.hap[hi] = child
			child.nend++
			parent.nend--
		}
	}
	return nil
}

// testUTR stages 5'/3' UTR consequences. Ports test_utr. It iterates the
// flattened idx_utr-ordered UTR index (start asc, end desc), not the
// per-transcript UTR lists, so overlapping transcripts contribute their
// UTR consequences in UTR-position order — matching upstream's regidx
// walk and the resulting INFO/BCSQ entry order.
func (e *hapEngine) testUTR(rec *hapRecord) bool {
	hit := false
	for _, u := range e.idx.UTRRegions[rec.v.Chrom] {
		if !overlapsPad(rec.pos, rec.rlen, u.Start-1, u.End-1) {
			continue
		}
		t := u.Tr
		ht := e.getTranscriptForSplice(t)
		for ial := 1; ial < len(rec.alt); ial++ {
			if rec.alt[ial] == "" || rec.alt[ial][0] == '<' || rec.alt[ial] == "*" {
				continue
			}
			s := e.newHapSplice(ht, rec, ial)
			ret := s.run(u.Start-1, u.End-1)
			if ret != spliceInside && ret != spliceOverlap {
				continue
			}
			typ := uint32(csqUTR3)
			if u.Prime5 {
				typ = csqUTR5
			}
			e.stageOneCsq(rec, typ, t, ial)
			hit = true
		}
	}
	return hit
}

// testSplice stages splice consequences for variants near exon edges.
// Ports test_splice.
func (e *hapEngine) testSplice(rec *hapRecord) bool {
	hit := false
	// Iterate exons globally in idx_exon order (start asc, end desc), not nested
	// per transcript: upstream test_splice walks idx_exon, so two overlapping
	// transcripts contribute their splice consequences in exon-position order.
	for _, ref := range e.idx.SpliceExons[rec.v.Chrom] {
		if !overlapsPad(rec.pos, rec.rlen, ref.Start-1-nSpliceRegionIntron, ref.End-1+nSpliceRegionIntron) {
			continue
		}
		t := ref.Tr
		ht := e.getTranscriptForSplice(t)
		for ial := 1; ial < len(rec.alt); ial++ {
			if rec.alt[ial] == "" || rec.alt[ial][0] == '<' || rec.alt[ial] == "*" {
				continue
			}
			s := e.newHapSplice(ht, rec, ial)
			s.checkAcceptor, s.checkDonor = true, true
			s.checkRegBeg = t.Beg != ref.Start
			s.checkRegEnd = t.End != ref.End
			s.run(ref.Start-1, ref.End-1)
			if s.csq != 0 {
				hit = true
			}
		}
	}
	return hit
}

// testTscript stages intron / non_coding consequences. Ports
// test_tscript.
func (e *hapEngine) testTscript(rec *hapRecord) bool {
	hit := false
	for _, t := range e.idx.ByChrom[rec.v.Chrom] {
		if !overlapsPad(rec.pos, rec.rlen, t.Beg-1, t.End-1) {
			continue
		}
		ht := e.getTranscriptForSplice(t)
		for ial := 1; ial < len(rec.alt); ial++ {
			if rec.alt[ial] == "" || rec.alt[ial][0] == '<' || rec.alt[ial] == "*" {
				continue
			}
			s := e.newHapSplice(ht, rec, ial)
			ret := s.run(t.Beg-1, t.End-1)
			if ret != spliceInside && ret != spliceOverlap {
				continue
			}
			typ := uint32(csqNonCoding)
			if t.Coding {
				typ = csqIntron
			}
			// Upstream test_tscript leaves csq.type.vcf_ial = 0 for
			// intron / non_coding consequences (it never assigns the
			// allele index to the staged csq). That zero matters for -O t
			// text output: csq_stage's per-sample loop skips entries
			// whose vcf_ial does not match the carried allele, so these
			// tscript-level consequences are pushed to INFO/BCSQ but
			// never staged as a per-sample text line. Pass ial=0 to
			// reproduce that.
			e.stageOneCsq(rec, typ, t, 0)
			hit = true
		}
	}
	return hit
}

// getTranscriptForSplice only needs coordinates. Registering a non-CDS
// hit in the active heap would change the flush order of tied transcripts.
func (e *hapEngine) getTranscriptForSplice(t *CSQTranscript) *hapTranscript {
	return &hapTranscript{tr: t, beg0: t.Beg - 1, end0: t.End - 1}
}

// newHapSplice builds a hapSplice context for the given allele, wired
// to the engine so its splice arms stage consequences via csq_push.
func (e *hapEngine) newHapSplice(ht *hapTranscript, rec *hapRecord, ial int) *hapSplice {
	return &hapSplice{
		ht:   ht,
		pos:  rec.pos,
		ref:  rec.ref,
		alt:  rec.alt[ial],
		rlen: rec.rlen,
		alen: len(rec.alt[ial]),
		eng:  e,
		recV: rec.v,
		ial:  ial,
	}
}

// overlapsPad reports whether a variant at 0-based pos spanning rlen
// bases (with the upstream off-by-one rlen extension for insertions)
// touches the 0-based inclusive feature [beg,end].
func overlapsPad(pos, rlen, beg, end int) bool {
	vbeg := pos
	vend := pos + rlen // deliberate +1 extension, as in regidx_overlap
	return vbeg <= end && vend >= beg
}

// ensure gff import is used.
var _ = gff.StrandForward
