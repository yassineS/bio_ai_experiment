package bgzf

import (
	"bufio"
	"bytes"
	"encoding/binary"
	"io"
	"sync"

	kflate "github.com/klauspost/compress/flate"
)

// MultiReader decompresses BGZF blocks concurrently and delivers the bytes in
// their original order. It supports virtual offsets based on the bytes already
// consumed by Read. For seeking, use Reader instead.
//
// MultiReader implements io.Reader and io.Closer. A worker count below 2
// falls back to the sequential Reader.
//
// Close stops the workers but cannot interrupt a Read already in progress on
// the underlying source. The caller controls that reader's lifetime.
type MultiReader struct {
	seq *Reader // sequential fallback for threads < 2

	jobs     chan *decodeJob
	results  chan *decodeJob
	inFlight chan struct{}
	done     chan struct{}
	stop     sync.Once
	pool     sync.Pool // *flate.Reader (io.ReadCloser)

	// The consumer holds completed blocks until their turn in the stream.
	pending       map[int64]*decodeJob
	want          int64
	block         []byte
	off           int
	blockCoff     uint64
	nextBlockCoff uint64
	err           error
}

// decodeJob carries one compressed block through the worker pipeline, or
// the terminal framing error. seq fixes its position in the decoded stream.
type decodeJob struct {
	seq            int64
	compressedSize int
	deflated       []byte
	wantCRC        uint32
	wantISZ        uint32
	decoded        []byte
	eof            bool
	err            error
}

// decodeJobBuffer bounds all blocks in flight, including decoded results
// that reached the consumer out of order.
const decodeJobBuffer = 256

// NewMultiReader returns a MultiReader that decodes BGZF bytes from r using up
// to threads concurrent inflate workers. A threads value below 2 uses the
// sequential Reader.
func NewMultiReader(r io.Reader, threads int) (*MultiReader, error) {
	if threads < 2 {
		seq, err := NewReader(r)
		if err != nil {
			return nil, err
		}
		return &MultiReader{seq: seq}, nil
	}
	if !bufferedReadSource(r) {
		r = bufio.NewReaderSize(r, readBufSize)
	}
	mr := &MultiReader{
		jobs:     make(chan *decodeJob, decodeJobBuffer),
		results:  make(chan *decodeJob, decodeJobBuffer),
		inFlight: make(chan struct{}, decodeJobBuffer),
		done:     make(chan struct{}),
		pending:  make(map[int64]*decodeJob),
	}
	mr.pool.New = func() any { return kflate.NewReader(bytes.NewReader(nil)) }

	var workers sync.WaitGroup
	for i := 0; i < threads; i++ {
		workers.Add(1)
		go func() {
			defer workers.Done()
			mr.worker()
		}()
	}
	go func() {
		workers.Wait()
		close(mr.results)
	}()
	go mr.feed(r)
	return mr, nil
}

func (mr *MultiReader) feed(r io.Reader) {
	defer close(mr.jobs)
	for seq := int64(0); ; seq++ {
		select {
		case <-mr.done:
			return
		case mr.inFlight <- struct{}{}:
		}
		job := &decodeJob{seq: seq}
		job.read(r)
		terminal := job.err != nil || job.eof
		select {
		case <-mr.done:
			return
		case mr.jobs <- job:
		}
		if terminal {
			return
		}
	}
}

func (job *decodeJob) read(r io.Reader) {
	hdr, err := readBlockHeader(r)
	if err != nil {
		if err == io.EOF {
			err = ErrTruncated
		}
		job.err = err
		return
	}

	deflatedLen := hdr.compressedSize - hdr.headerLen - 8
	if deflatedLen < 0 {
		job.err = ErrBadBSIZE
		return
	}
	job.deflated = make([]byte, deflatedLen)
	if _, err := io.ReadFull(r, job.deflated); err != nil {
		job.err = ioErrUnexpected(err)
		return
	}

	var footer [8]byte
	if _, err := io.ReadFull(r, footer[:]); err != nil {
		job.err = ioErrUnexpected(err)
		return
	}
	job.compressedSize = hdr.compressedSize
	job.wantCRC = binary.LittleEndian.Uint32(footer[0:4])
	job.wantISZ = binary.LittleEndian.Uint32(footer[4:8])
	job.eof = job.wantISZ == 0 && deflatedLen == 2
}

func (mr *MultiReader) worker() {
	for {
		var job *decodeJob
		select {
		case <-mr.done:
			return
		case next, ok := <-mr.jobs:
			if !ok {
				return
			}
			job = next
		}
		if job.err == nil && !job.eof {
			mr.decode(job)
		}
		select {
		case <-mr.done:
			return
		case mr.results <- job:
		}
	}
}

func (mr *MultiReader) decode(job *decodeJob) {
	fr := mr.pool.Get().(io.ReadCloser)
	if rs, ok := fr.(kflate.Resetter); ok {
		_ = rs.Reset(bytes.NewReader(job.deflated), nil)
	}
	var buf bytes.Buffer
	job.decoded, job.err = inflateBlock(&buf, fr, job.wantISZ, job.wantCRC)
	mr.pool.Put(fr)
	job.deflated = nil
}

func (mr *MultiReader) nextBlock() error {
	job := mr.pending[mr.want]
	delete(mr.pending, mr.want)
	for job == nil {
		select {
		case <-mr.done:
			return io.ErrClosedPipe
		case next, ok := <-mr.results:
			if !ok {
				return ErrTruncated
			}
			if next.seq == mr.want {
				job = next
			} else {
				mr.pending[next.seq] = next
			}
		}
	}
	mr.want++
	<-mr.inFlight
	mr.blockCoff = mr.nextBlockCoff
	mr.nextBlockCoff += uint64(job.compressedSize)
	mr.block = job.decoded
	mr.off = 0
	if job.eof {
		return io.EOF
	}
	return job.err
}

// Read delivers the next decoded bytes in order.
func (mr *MultiReader) Read(p []byte) (int, error) {
	if mr.seq != nil {
		return mr.seq.Read(p)
	}
	if mr.err != nil {
		return 0, mr.err
	}
	select {
	case <-mr.done:
		return 0, io.ErrClosedPipe
	default:
	}

	if len(p) == 0 {
		return 0, nil
	}
	for mr.off >= len(mr.block) {
		if err := mr.nextBlock(); err != nil {
			mr.err = err
			_ = mr.Close()
			return 0, err
		}
	}
	n := copy(p, mr.block[mr.off:])
	mr.off += n
	return n, nil
}

// VirtualOffset returns the BGZF virtual offset of the next byte that Read
// will deliver. At a block boundary it points to byte zero of the next block.
func (mr *MultiReader) VirtualOffset() uint64 {
	if mr.seq != nil {
		return mr.seq.VirtualOffset()
	}
	if mr.off >= len(mr.block) {
		return mr.nextBlockCoff << 16
	}
	return mr.blockCoff<<16 | uint64(mr.off)&0xFFFF
}

// DecompressedRemainder returns the bytes remaining in the current block.
// The slice aliases the reader's block buffer and is valid until the next Read.
func (mr *MultiReader) DecompressedRemainder() []byte {
	if mr.seq != nil {
		return mr.seq.DecompressedRemainder()
	}
	if mr.off >= len(mr.block) {
		return nil
	}
	return mr.block[mr.off:]
}

// Close releases resources and stops parallel decoding. It leaves the
// underlying source reader open.
func (mr *MultiReader) Close() error {
	if mr.seq != nil {
		return mr.seq.Close()
	}
	mr.stop.Do(func() { close(mr.done) })
	return nil
}
