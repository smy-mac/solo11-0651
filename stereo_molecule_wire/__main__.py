"""Command-line entry point shared with the recovery harness."""
import argparse
from contextlib import ExitStack
from io import BytesIO
import os
import select
import stat
import sys
import time

from .handover import decode_handover, encode_handover, validate_mapping
from .jsonio import graph_json, read_graph, read_mapping
from .model import MAX_ATOM_STEPS, WireError, component, equivalent, renumber
from .publish import publish, publish_bytes
from .wire import decode_stream, encode


class _Input:
    def __init__(self, fd):
        self.fd = fd
        self.info = os.fstat(fd)
        self.deadline = time.monotonic() + 30

    def read(self, size):
        if not stat.S_ISREG(self.info.st_mode):
            timeout = max(0, self.deadline-time.monotonic())
            poll = select.poll()
            poll.register(self.fd, select.POLLIN)
            if not timeout or not poll.poll(int(timeout*1000)+1):
                raise WireError('input_timeout')
        try:
            return os.read(self.fd, size)
        except BlockingIOError:
            raise WireError('input_unavailable') from None


def parser():
    root = argparse.ArgumentParser(prog='stereo_molecule_wire')
    commands = root.add_subparsers(dest='operation', required=True)
    for name, arguments in (
        ('encode', ('graph',)), ('decode', ('pack',)), ('verify', ('pack',)),
        ('renumber', ('pack', 'mapping')), ('component', ('pack', 'atom')),
        ('equivalent', ('left', 'right')),
        ('handover', ('source',)), ('unhandover', ('pack', 'mapping')),
    ):
        command = commands.add_parser(name)
        for argument in arguments:
            command.add_argument(argument)
        if name == 'equivalent':
            command.add_argument('--map', dest='mapping')
        elif name == 'handover':
            command.add_argument('--map', dest='mapping')
            command.add_argument('-o', required=True)
        elif name != 'verify':
            command.add_argument('-o', required=True)
    return root


def _head(source, size=4):
    """Read up to ``size`` leading bytes, tolerating short reads."""
    head = bytearray()
    while len(head) < size:
        chunk = source.read(size-len(head))
        if not chunk:
            break
        head.extend(chunk)
    return bytes(head)


def _read_any(source):
    """Read SMW1 or a delivered SMW2 file, with its mapping when SMW2."""
    head = _head(source)
    source = _Prefixed(head, source)
    if head == b'SMW2':
        return decode_handover(source)
    return decode_stream(source), None


class _Prefixed:
    def __init__(self, head, source):
        self.head, self.source = head, source

    def read(self, size):
        if self.head:
            chunk, self.head = self.head[:size], self.head[size:]
            return chunk
        return self.source.read(size)


def run(args, *, checkpoint=None):
    fields = ('graph', 'pack', 'left', 'right', 'mapping', 'source')
    paths = {key: getattr(args, key) for key in fields if getattr(args, key, None) is not None}
    if list(paths.values()).count('-') > 1:
        raise WireError('multiple_stdin')
    with ExitStack() as stack:
        sources = {}
        for key, path in paths.items():
            if path == '-':
                fd = sys.stdin.fileno()
            else:
                fd = os.open(path, os.O_RDONLY | os.O_NONBLOCK)
                stack.callback(os.close, fd)
            sources[key] = _Input(fd)
        inputs = {(source.info.st_dev, source.info.st_ino) for source in sources.values()}
        operation = args.operation
        if operation == 'equivalent':
            left, _ = _read_any(sources['left'])
            right, _ = _read_any(sources['right'])
            mapping = read_mapping(sources['mapping']) if 'mapping' in sources else None
            print('true' if equivalent(left, right, mapping) else 'false')
            return
        if operation == 'handover':
            return _handover(args, sources, inputs, checkpoint)
        if operation == 'unhandover':
            graph, _ = _read_any(sources['pack'])
            inverse = validate_mapping(read_mapping(sources['mapping']))
            # ``renumber`` checks that the keys are exactly the delivered IDs.
            graph = renumber(graph, inverse, _depth=MAX_ATOM_STEPS)
            publish_handover(args.o, inputs, graph, inverse, checkpoint)
            return
        graph, _ = (read_graph(sources['graph']), None) if operation == 'encode' else _read_any(sources['pack'])
        if operation == 'verify':
            return
        if operation == 'decode':
            publish_bytes(args.o, inputs, graph_json(graph), checkpoint=checkpoint)
            return
        if operation == 'renumber':
            graph = renumber(graph, read_mapping(sources['mapping']))
        if operation == 'component':
            atom = args.atom
            if len(atom) > 10 or not atom.isascii() or not atom.isdecimal():
                raise WireError('atom_id')
            graph = component(graph, int(atom))
        publish(args.o, inputs, lambda sink: encode(graph, sink), checkpoint=checkpoint)


def _handover(args, sources, inputs, checkpoint):
    """Deliver from graph JSON, complete SMW1 or an already delivered file.

    The optional ``--map`` declares the old-to-new mapping.  On a delivered
    file it may either repeat that file's own mapping or renumber the
    delivered graph further; either way the new file keeps a complete
    original-to-final mapping.
    """
    head = _head(sources['source'], 64)
    source = _Prefixed(head, sources['source'])
    stored = None
    if head[:4] == b'SMW2':
        graph, stored = decode_handover(source)
    elif head.lstrip(b' \t\r\n')[:1] == b'{':
        graph = read_graph(source)
    else:
        # Anything else is judged by the ordinary SMW1 reader, so invalid
        # wire input keeps its usual categories (``magic``, ``truncated``...).
        graph = decode_stream(source)
    supplied = read_mapping(sources['mapping']) if 'mapping' in sources else None
    if stored is None:
        if supplied is None:
            raise WireError('mapping')
        pairs = validate_mapping(supplied)
        graph = renumber(graph, pairs, _depth=MAX_ATOM_STEPS)
    else:
        origins = {new: old for old, new in stored.items()}
        rendered = {row[0] for row in graph.atoms}
        if supplied is None:
            raise WireError('mapping')
        candidate = validate_mapping(supplied)
        if len(candidate) == len(rendered) and {old for old, _ in candidate} == rendered:
            # Renumber the delivered graph further; keep original IDs as keys.
            forward = dict(candidate)
            pairs = sorted((origins[old], new) for old, new in forward.items())
            graph = renumber(graph, forward, _depth=MAX_ATOM_STEPS)
        elif dict(candidate) == stored:
            pairs = sorted(stored.items())
        else:
            raise WireError('mapping')
    publish_handover(args.o, inputs, graph, pairs, checkpoint)


def publish_handover(path, inputs, graph, pairs, checkpoint):
    publish(path, inputs, lambda sink: encode_handover(graph, pairs, sink), checkpoint=checkpoint)


def main(argv=None, *, checkpoint=None):
    try:
        run(parser().parse_args(argv), checkpoint=checkpoint)
    except (WireError, OSError) as error:
        print(f'smw: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
