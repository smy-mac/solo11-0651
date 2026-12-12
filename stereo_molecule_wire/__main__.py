"""Command-line entry point shared with the recovery harness."""
import argparse
from contextlib import ExitStack
import os
import sys

from .cli_io import Input as _Input
from .jsonio import graph_json, read_graph, read_mapping
from .model import WireError, component, equivalent, renumber
from .publish import publish, publish_bytes
from .repair import (RepairFailure, repair_command)
from .wire import decode_stream, encode

REPAIR_OPERATIONS = ('repair', 'recover', 'restore')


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
    repair = commands.add_parser(
        'repair', aliases=('recover', 'restore'),
        help='recover the unique one/two-bit damaged SMW1 copy and publish it')
    repair.add_argument('pack')
    repair.add_argument('-o', required=True, help='delivery target path')
    return root


def run(args, *, checkpoint=None):
    operation = args.operation
    if operation in REPAIR_OPERATIONS:
        return repair_command(args.pack, args.o, checkpoint=checkpoint)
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
        parsed = parser().parse_args(argv)
        try:
            run(parsed, checkpoint=checkpoint)
        except RepairFailure as error:
            # Distinguishable outcomes: 2 ambiguous, 3 no candidate, 4 target conflict.
            print(f'smw: {error}', file=sys.stderr)
            return error.exit_code
    except (WireError, OSError) as error:
        print(f'smw: {error}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
