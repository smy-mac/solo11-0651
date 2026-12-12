#!/usr/bin/env python3
"""One measured round of the fixed 64-slot SMW1 receiver memory protocol.

The protocol is the one fixed by the task:

* the 16 seed-43127 baseline structures (448 atoms, 384 bonds, 32 double-bond
  marks each) are prepared as canonical SMW1 bytes plus independent oracle
  expectations *before* tracing starts;
* ``tracemalloc`` starts after preparation and immediately before the 64
  ``Decoder`` instances are created;
* the 16 packs cycle across 64 serial, interleaved slots; every decoder first
  receives its wire with the final byte withheld;
* slots then close in zero-based order: even slots receive the original last
  byte and deliver the graph; odd slots receive the last byte with its lowest
  bit flipped, observe the ``checksum`` rejection, are reset and receive the
  original package;
* every delivered graph is immediately renumbered with that pack's own mapping
  and checked row by row (atoms, bonds, tetrahedral codes and double-bond
  stereo marks) against ``tests/oracle.relabel``.

The process prints exactly one JSON object on stdout (last JSON line) with the
Python allocation peak.  Run one round per fresh process;
``tools/compare_memory.py`` drives warmup plus three measured processes for
the frozen snapshot and the working tree.

``--root DIR`` imports the library, fixture generator and oracle from another
checkout (the frozen baseline snapshot) while this script itself stays shared.
"""
import argparse
import gc
import hashlib
import io
import json
import os
import platform
import sys
import tracemalloc
from pathlib import Path

SCRIPT_PATH = Path(__file__).resolve()
DEFAULT_ROOT = SCRIPT_PATH.parents[1]


def _root_from_argv():
    argv = sys.argv[1:]
    for index, argument in enumerate(argv):
        if argument == '--root' and index + 1 < len(argv):
            return Path(argv[index + 1])
        if argument.startswith('--root='):
            return Path(argument.split('=', 1)[1])
    return DEFAULT_ROOT


ROOT = _root_from_argv().resolve()
# Make the measured tree win over the directory this script lives in.
SCRIPT_DIR = str(SCRIPT_PATH.parent)
sys.path[:] = [path for path in sys.path
               if os.path.abspath(path or os.getcwd()) != SCRIPT_DIR]
sys.path.insert(0, str(ROOT))
sys.path.insert(1, str(ROOT / 'tests'))
sys.path.insert(2, str(ROOT / 'tools'))

from oracle import relabel  # noqa: E402
from verify_baseline import fixtures  # noqa: E402
import stereo_molecule_wire as smw  # noqa: E402
from stereo_molecule_wire import Decoder, WireError, renumber  # noqa: E402

SEED = 43127
SLOTS = 64
PACKS = 16


def prepare():
    """Build canonical input bytes and independent expected renumberings."""
    packs = fixtures()
    wires, expected = [], []
    wire_hash = hashlib.sha256()
    for rows, mapping, _anchor in packs:
        sink = io.BytesIO()
        smw.encode(smw.Graph(*rows), sink)
        wire = sink.getvalue()
        wires.append(wire)
        wire_hash.update(str(len(wire)).encode('ascii'))
        wire_hash.update(wire)
        expected.append(relabel(*rows, mapping))
    fixture_blob = json.dumps(
        [(rows, sorted(mapping.items()), anchor) for rows, mapping, anchor in packs],
        separators=(',', ':'), sort_keys=True).encode('ascii')
    return packs, wires, expected, wire_hash.hexdigest(), hashlib.sha256(fixture_blob).hexdigest()


def check_matches(graph, expected_rows, slot):
    """Item-by-item verification of atoms, bonds and both stereo marker kinds."""
    exp_atoms, exp_bonds, exp_marks = expected_rows
    got_atoms, got_bonds, got_marks = graph.atoms, graph.bonds, graph.stereo
    if len(got_atoms) != len(exp_atoms):
        raise AssertionError(f'slot {slot}: atom count {len(got_atoms)} != {len(exp_atoms)}')
    if len(got_bonds) != len(exp_bonds):
        raise AssertionError(f'slot {slot}: bond count {len(got_bonds)} != {len(exp_bonds)}')
    if len(got_marks) != len(exp_marks):
        raise AssertionError(f'slot {slot}: double-mark count {len(got_marks)} != {len(exp_marks)}')
    for index, (got, want) in enumerate(zip(got_atoms, exp_atoms)):
        if tuple(got) != tuple(want):
            raise AssertionError(f'slot {slot}: atom row {index} mismatch: {got!r} != {want!r}')
    for index, (got, want) in enumerate(zip(got_bonds, exp_bonds)):
        if tuple(got) != tuple(want):
            raise AssertionError(f'slot {slot}: bond row {index} mismatch: {got!r} != {want!r}')
    for index, (got, want) in enumerate(zip(got_marks, exp_marks)):
        if tuple(got) != tuple(want):
            raise AssertionError(f'slot {slot}: stereo mark {index} mismatch: {got!r} != {want!r}')
    tetra = sum(1 for row in got_atoms if row[4] != 0)
    return dict(atoms=len(got_atoms), bonds=len(got_bonds),
                tetra_marks=tetra, double_marks=len(got_marks))


def run_batch(packs, wires, expected, slots=SLOTS):
    """Drive the 64-slot protocol; all decoders stay open until the end."""
    decoders = [Decoder() for _ in range(slots)]
    # Phase 1: every channel withholds exactly the final byte.
    for slot, decoder in enumerate(decoders):
        decoder.feed(wires[slot % len(packs)][:-1])
    evidence = []
    rejections = []
    for slot, decoder in enumerate(decoders):
        pack_index = slot % len(packs)
        wire = wires[pack_index]
        mapping = packs[pack_index][1]
        if slot % 2 == 0:
            decoder.feed(wire[-1:])
            graph = decoder.finish()
            mode = 'complete'
        else:
            flipped = bytes((wire[-1] ^ 1,))
            try:
                decoder.feed(flipped)
            except WireError as error:
                if error.category != 'checksum' or decoder.error is not error:
                    raise AssertionError(f'slot {slot}: wrong rejection {error!r}')
                rejections.append(dict(slot=slot, pack=pack_index,
                                       category=error.category, offset=error.offset,
                                       ids=list(error.ids)))
            else:
                raise AssertionError(f'slot {slot}: flipped final byte was accepted')
            # The failed instance is terminated; only reset() reopens it.
            decoder.reset()
            decoder.feed(wire)
            graph = decoder.finish()
            mode = 'flipped-then-retry'
        counts = check_matches(renumber(graph, mapping), expected[pack_index], slot)
        evidence.append(dict(slot=slot, pack=pack_index, mode=mode, **counts))
    return dict(slots=slots, evidence=evidence, rejections=rejections)


def cgroup_facts():
    facts = {}
    cgroup = Path('/sys/fs/cgroup')
    for name in ('cpu.max', 'memory.max', 'pids.max'):
        path = cgroup / name
        facts[name] = path.read_text().strip() if path.is_file() else 'unknown'
    return facts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', default=str(ROOT), help='checkout to import under test')
    parser.add_argument('--slots', type=int, default=SLOTS)
    parser.add_argument('--seed', type=int, default=SEED)
    parser.add_argument('--quiet', action='store_true')
    args = parser.parse_args(argv)

    packs, wires, expected, wire_sha, fixture_sha = prepare()
    if args.seed != SEED:
        raise SystemExit('this harness is fixed to seed 43127')
    gc.collect()
    # Frame depth only enriches attribution; get_traced_memory() peak is the
    # same scalar at any depth, so keep one frame to bound tracing overhead.
    tracemalloc.start(1)
    batch = run_batch(packs, wires, expected, slots=args.slots)
    _current, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    report = dict(
        kind='smw-receiver-round-v1',
        root=str(ROOT),
        python=platform.python_version(),
        platform=platform.platform(),
        cgroup=cgroup_facts(),
        seed=SEED,
        slots=args.slots,
        packs=len(packs),
        peak_bytes=peak,
        checked=len(batch['evidence']),
        wire_bytes_sha256=wire_sha,
        fixture_sha256=fixture_sha,
        rejections=batch['rejections'],
        evidence=batch['evidence'],
    )
    print(json.dumps(report, separators=(',', ':'), sort_keys=True))
    if not args.quiet:
        print(f"peak={peak} bytes ({peak / 1024 / 1024:.3f} MiB), "
              f"slots checked={report['checked']}, rejections={len(batch['rejections'])}",
              file=sys.stderr)
    return 0 if report['checked'] == args.slots else 1


if __name__ == '__main__':
    raise SystemExit(main())
