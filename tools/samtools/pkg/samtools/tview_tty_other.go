//go:build !linux && !darwin

package samtools

import (
	"errors"
	"os"
)

var errInteractiveUnsupported = errors.New("samtools tview: interactive mode (-d C) requires Linux or macOS; use -d T or -d H")

func openInteractiveTerminal(_, _ *os.File) (tvTerminal, error) {
	return nil, errInteractiveUnsupported
}
