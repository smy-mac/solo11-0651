"""Atomic local publication with a stable cooperative lock per target."""
import fcntl
import hashlib
import os
import stat
import sys
import unicodedata

from .model import WireError
from .wire import write_all

PREFIX = '.smw1-'


def _stat(directory, name):
    try:
        return os.stat(name, dir_fd=directory, follow_symlinks=False)
    except FileNotFoundError:
        return None


class _FirstWrite:
    def __init__(self, sink, checkpoint):
        self.sink, self.checkpoint = sink, checkpoint

    def write(self, data):
        size = self.sink.write(data)
        if size and self.checkpoint is not None:
            checkpoint, self.checkpoint = self.checkpoint, None
            checkpoint()
        return size


def publish(path, inputs, writer, *, checkpoint=None, preflight=None):
    parent, target = os.path.split(path)
    if not target or target in ('.', '..') or target.casefold().startswith(PREFIX):
        raise WireError('output_path')
    # Normalize common filename aliases on macOS case-insensitive volumes.
    stable_name = unicodedata.normalize('NFD', target.casefold()) if sys.platform == 'darwin' else target
    key = PREFIX + hashlib.sha256(os.fsencode(stable_name)).hexdigest()
    lock, staging = key + '.lock', key + '.stage'
    directory = os.open(parent or '.', os.O_RDONLY | os.O_DIRECTORY)
    try:
        fd = os.open(lock, os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW | os.O_NONBLOCK, 0o600, dir_fd=directory)
        try:
            info = os.fstat(fd)
            if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1 or info.st_uid != os.geteuid():
                raise WireError('output_lock')
            if (info.st_dev, info.st_ino) in inputs:
                raise WireError('output_alias')
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise WireError('output_busy') from None
            _locked_publish(directory, target, staging, inputs, writer, checkpoint, preflight)
        finally:
            os.close(fd)
    finally:
        os.close(directory)


def _locked_publish(directory, target, staging, inputs, writer, checkpoint, preflight=None):
    existing = _stat(directory, target)
    if existing is not None:
        if not stat.S_ISREG(existing.st_mode):
            raise WireError('output_type')
        if (existing.st_dev, existing.st_ino) in inputs:
            raise WireError('output_alias')
    # Callers (e.g. bit repair) compare a start-of-request target snapshot here, while
    # holding the same cooperative lock that guards the rename below.  Raising leaves
    # the target untouched and creates no staging file.
    if preflight is not None:
        preflight(existing)
    stale = _stat(directory, staging)
    if stale is not None:
        if (not stat.S_ISREG(stale.st_mode) or stale.st_nlink != 1 or stale.st_uid != os.geteuid()
                or stat.S_IMODE(stale.st_mode) & ~0o600 or (stale.st_dev, stale.st_ino) in inputs):
            raise WireError('output_stage')
        os.unlink(staging, dir_fd=directory)
    stage = os.open(staging, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600, dir_fd=directory)
    published = False
    try:
        with os.fdopen(stage, 'wb', buffering=0) as sink:
            os.fchmod(sink.fileno(), 0o600)
            writer(_FirstWrite(sink, checkpoint))
            os.fsync(sink.fileno())
        os.replace(staging, target, src_dir_fd=directory, dst_dir_fd=directory)
        published = True
        try:
            os.fsync(directory)
        except OSError as error:
            raise WireError('publication_unconfirmed') from error
    finally:
        if not published:
            os.unlink(staging, dir_fd=directory)


def publish_bytes(path, inputs, data, *, checkpoint=None, preflight=None):
    publish(path, inputs, lambda sink: write_all(sink, data),
            checkpoint=checkpoint, preflight=preflight)
