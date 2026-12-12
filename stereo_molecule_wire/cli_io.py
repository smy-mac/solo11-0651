"""Bounded binary input source used by the command-line entry points.

A single ``os.read`` request is never larger than
:data:`stereo_molecule_wire.wire.CHUNK` (64 KiB); short reads are returned to the
caller, which loops until EOF.  Non-regular inputs get a 30 second wait deadline so a
stalled pipe cannot hang the CLI forever.
"""
import os
import select
import stat
import sys
import time

from .model import WireError
from .wire import CHUNK


class Input:
    def __init__(self, fd):
        self.fd = fd
        self.info = os.fstat(fd)
        self.deadline = time.monotonic() + 30

    def read(self, size):
        if not isinstance(size, int) or size <= 0 or size > CHUNK:
            raise ValueError('read request out of bounds')
        if not stat.S_ISREG(self.info.st_mode):
            timeout = max(0, self.deadline - time.monotonic())
            poll = select.poll()
            poll.register(self.fd, select.POLLIN)
            if not timeout or not poll.poll(int(timeout * 1000) + 1):
                raise WireError('input_timeout')
        try:
            return os.read(self.fd, size)
        except BlockingIOError:
            raise WireError('input_unavailable') from None


def open_input(path):
    """Open a CLI input path; ``-`` means stdin.

    Returns ``(source, close)``.  The close callback closes fds opened for real paths
    and is a no-op for stdin, matching the historical CLI lifecycle.
    """
    if path == '-':
        return Input(sys.stdin.fileno()), lambda: None
    fd = os.open(path, os.O_RDONLY | os.O_NONBLOCK)
    return Input(fd), lambda: os.close(fd)
