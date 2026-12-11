"""Command-line entry point shared with the recovery harness."""
import argparse
from contextlib import ExitStack
import os
import select
import stat
import sys
import time

from .jsonio import graph_json, read_graph, read_mapping
from .model import WireError, component, equivalent, renumber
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
    ):
        command = commands.add_parser(name)
        for argument in arguments:
            command.add_argument(argument)
        if name == 'equivalent':
            command.add_argument('--map', dest='mapping')
        elif name != 'verify':
            command.add_argument('-o', required=True)
    return root


def run(args, *, checkpoint=None):
    fields = ('graph', 'pack', 'left', 'right', 'mapping')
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
            left = decode_stream(sources['left'])
            right = decode_stream(sources['right'])
            mapping = read_mapping(sources['mapping']) if 'mapping' in sources else None
            print('true' if equivalent(left, right, mapping) else 'false')
            return
        graph = read_graph(sources['graph']) if operation == 'encode' else decode_stream(sources['pack'])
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


def main(argv=None, *, checkpoint=None):
    try:
        run(parser().parse_args(argv), checkpoint=checkpoint)
    except (WireError, OSError) as error:
        print(f'smw: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
