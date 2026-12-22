package samtools

import (
	"fmt"
	"io"
	"slices"

	"github.com/yassineS/bio_ai_experiment/pkg/htsgo/sam"
)

// RmdupOptions controls legacy duplicate removal on coordinate-sorted records.
type RmdupOptions struct {
	Input         AlignmentInput
	Output        AlignmentOutput
	Single, Force bool
	Log           io.Writer
}

// Rmdup removes duplicate templates or individual reads without requiring fixmate tags.
func Rmdup(path string, opts RmdupOptions) error {
	rd, err := opts.Input.open(path, opts.Output.Reference, opts.Output.Threads)
	if err != nil {
		return err
	}
	defer rd.Close()
	h := rd.Header()
	if len(h.Refs) == 0 {
		return fmt.Errorf("input SAM does not have header. Abort!")
	}
	opts.Output.addProgram(h)
	return opts.Output.write(h, func(w sam.Writer) error {
		d := newRmdup(h, w, opts)
		for {
			rec, err := rd.Read()
			if err == io.EOF {
				break
			}
			if err != nil {
				return err
			}
			if err = d.accept(rec); err != nil {
				return err
			}
		}
		if err := d.flush(0, true); err != nil {
			return err
		}
		d.report()
		return nil
	})
}

type rmKey struct {
	library    string
	coordinate int64
	reverse    bool
}
type rmCandidate struct {
	key    rmKey
	record *sam.Record
	score  int
}
type rmCounts struct{ checked, removed int64 }
type rmState struct {
	single, force bool
	log           io.Writer
	out           sam.Writer
	ref           string
	pos           int64
	libraries     map[string]string
	counts        map[string]*rmCounts
	best          map[rmKey]*rmCandidate
	pending       []*rmCandidate
	mates         map[string]bool
}

func newRmdup(h *sam.Header, w sam.Writer, o RmdupOptions) *rmState {
	d := &rmState{single: o.Single || o.Force, force: o.Force, log: o.Log, out: w, libraries: map[string]string{}, counts: map[string]*rmCounts{}, best: map[rmKey]*rmCandidate{}, mates: map[string]bool{}}
	if d.log == nil {
		d.log = io.Discard
	}
	for _, rg := range h.ReadGroups {
		for _, f := range rg.Extra {
			if f.Tag == "LB" {
				d.libraries[rg.ID] = f.Value
			}
		}
	}
	return d
}

func (d *rmState) report() {
	names := make([]string, 0, len(d.counts))
	for name := range d.counts {
		names = append(names, name)
	}
	slices.Sort(names)
	prefix := "bam_rmdup_core"
	if d.single {
		prefix = "bam_rmdupse_core"
	}
	for _, lib := range names {
		c := d.counts[lib]
		fmt.Fprintf(d.log, "[%s] %d / %d = %.4f in library '%s'\n", prefix, c.removed, c.checked, float64(c.removed)/float64(c.checked), lib)
	}
}

// A reverse read can still lose to one starting later but ending at the
// same base. Keep everything behind that read in input order until safe.
func (d *rmState) flush(pos int64, all bool) error {
	for len(d.pending) > 0 {
		p := d.pending[0]
		if r := p.record; r != nil {
			if !all && d.single && p.key.reverse && r.EndPosition() >= pos {
				break
			}
			if err := d.out.Write(r); err != nil {
				return err
			}
			if d.best[p.key] == p {
				delete(d.best, p.key)
			}
		}
		d.pending[0] = nil
		d.pending = d.pending[1:]
	}
	return nil
}

func (d *rmState) accept(r *sam.Record) error {
	changed := r.RName != d.ref
	if changed || r.Pos != d.pos {
		if err := d.flush(r.Pos, changed); err != nil {
			return err
		}
		if changed && !d.single {
			if len(d.mates) > 0 {
				fmt.Fprintf(d.log, "[bam_rmdup_core] %d unmatched pairs\n", len(d.mates))
				clear(d.mates)
			}
			if r.RName != "" && r.RName != "*" {
				fmt.Fprintf(d.log, "[bam_rmdup_core] processing reference %s...\n", r.RName)
			}
		}
		d.ref, d.pos = r.RName, r.Pos
	}
	key := rmKey{}
	if d.single {
		if r.IsUnmapped() || r.IsPaired() && !d.force {
			if len(d.pending) == 0 {
				return d.out.Write(r)
			}
			d.pending = append(d.pending, &rmCandidate{record: r})
			return nil
		}
		key.reverse = r.Flag&sam.FlagReverse != 0
		key.coordinate = r.Pos
		if key.reverse {
			key.coordinate = r.EndPosition()
		}
	} else {
		if !r.IsPaired() || r.IsUnmapped() || r.IsMateUnmapped() || (r.RNext != "" && r.RNext != "*" && r.RNext != "=" && r.RNext != r.RName) {
			return d.out.Write(r)
		}
		if r.TLen <= 0 {
			if d.mates[r.QName] {
				delete(d.mates, r.QName)
				return nil
			}
			return d.out.Write(r)
		}
		// Positive template lengths compete only within this start position.
		key.coordinate = r.TLen
	}
	key.library = "\t"
	if len(d.libraries) > 0 {
		if lib, ok := d.libraries[fastaTag(r, "RG")]; ok {
			key.library = lib
		}
	}
	d.consider(key, r)
	return nil
}

func (d *rmState) consider(key rmKey, r *sam.Record) {
	c := d.counts[key.library]
	if c == nil {
		c = &rmCounts{}
		d.counts[key.library] = c
	}
	c.checked++
	score := 0
	for _, q := range r.Qual {
		score += int(q)
	}
	if len(r.Qual) == 0 {
		score = 255 * r.SeqLength()
	}
	if old := d.best[key]; old != nil {
		c.removed++
		if !d.single {
			loser := r
			if score > old.score {
				loser = old.record
			}
			if d.mates[loser.QName] {
				fmt.Fprintf(d.log, "[bam_rmdup_core] inconsistent BAM file for pair '%s'. Continue anyway.\n", r.QName)
			}
			d.mates[loser.QName] = true
		}
		if score <= old.score {
			return
		}
		if !key.reverse {
			old.record, old.score = r, score
			return
		}
		// Reverse winners keep their own position, not the loser's slot.
		old.record = nil
	}
	p := &rmCandidate{key: key, record: r, score: score}
	d.best[key] = p
	d.pending = append(d.pending, p)
}
