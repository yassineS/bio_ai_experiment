package samtools

import (
	"bytes"
	"os"
	"syscall"
	"testing"
	"unsafe"
)

func TestTviewDarwinTerminal(t *testing.T) {
	master, err := os.OpenFile("/dev/ptmx", os.O_RDWR|syscall.O_NOCTTY, 0)
	if err != nil {
		t.Fatal(err)
	}
	defer master.Close()
	var name [128]byte
	for _, request := range []uintptr{syscall.TIOCPTYGRANT, syscall.TIOCPTYUNLK, syscall.TIOCPTYGNAME} {
		if _, _, errno := syscall.Syscall(syscall.SYS_IOCTL, master.Fd(), request, uintptr(unsafe.Pointer(&name))); errno != 0 {
			t.Fatal(errno)
		}
	}
	slave, err := os.OpenFile(string(bytes.TrimRight(name[:], "\x00")), os.O_RDWR|syscall.O_NOCTTY, 0)
	if err != nil {
		t.Fatal(err)
	}
	defer slave.Close()
	ws := winsize{Row: 27, Col: 91}
	if _, _, errno := syscall.Syscall(syscall.SYS_IOCTL, slave.Fd(), syscall.TIOCSWINSZ, uintptr(unsafe.Pointer(&ws))); errno != 0 {
		t.Fatal(errno)
	}
	before, err := tcGet(slave.Fd())
	if err != nil {
		t.Fatal(err)
	}
	term, err := openInteractiveTerminal(slave, slave)
	if err != nil {
		t.Fatal(err)
	}
	defer term.Close()
	if w, h := term.Size(); w != 91 || h != 27 {
		t.Fatalf("size %dx%d", w, h)
	}
	raw, err := tcGet(slave.Fd())
	if err != nil {
		t.Fatal(err)
	}
	if raw.Lflag&(syscall.ICANON|syscall.ECHO|syscall.ISIG|syscall.IEXTEN) != 0 || raw.Cc[syscall.VMIN] != 1 || raw.Cc[syscall.VTIME] != 0 {
		t.Fatalf("unexpected raw mode %+v", raw)
	}
	if _, err := master.WriteString("\x1b[Cq\n"); err != nil {
		t.Fatal(err)
	}
	for _, want := range []string{"\x1b[C", "q"} {
		got, err := term.ReadKey()
		if err != nil || string(got) != want {
			t.Fatalf("ReadKey() = %q, %v, want %q", got, err, want)
		}
	}
	if err := term.Close(); err != nil {
		t.Fatal(err)
	}
	after, err := tcGet(slave.Fd())
	if err != nil {
		t.Fatal(err)
	}
	// Darwin may mark pending input for reprocessing when canonical mode resumes.
	after.Lflag &^= syscall.PENDIN
	before.Lflag &^= syscall.PENDIN
	if before != after {
		t.Fatalf("terminal settings changed from %+v to %+v", before, after)
	}
}
