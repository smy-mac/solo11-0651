import io
import itertools
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import zlib

from oracle import connected, interpret, relabel
from stereo_molecule_wire import Decoder, Graph, WireError, component, encode, equivalent, renumber
from stereo_molecule_wire.__main__ import _Input
from stereo_molecule_wire.jsonio import graph_json, read_graph
from stereo_molecule_wire.publish import publish_bytes
from stereo_molecule_wire.wire import decode_stream

VECTORS = tuple(bytes.fromhex(text) for text in (
    '534d5731030003000c000000000000000106010206110306100002016bb5d57b',
    '534d5731050004000f000000000000000a06441401101e09102811103223103910eaaf',
    '534d5731050004000f000000000000000a06841401101e091028111032231085a40db2',
))
RING = (((1, 6, 0, 0, 0), (2, 6, 0, 0, 0), (3, 6, 0, 0, 0)),
        ((1, 2, 1), (1, 3, 1), (2, 3, 1)), ())
TETRA = (((10, 6, 0, 0, 1), (20, 1, 0, 0, 0), (30, 9, 0, 0, 0),
          (40, 17, 0, 0, 0), (50, 35, 0, 0, 0)), tuple((10, i, 1) for i in (20, 30, 40, 50)), ())
MIRROR = (((10, 6, 0, 0, 2), *TETRA[0][1:]), TETRA[1], ())


def parts(graph):
    return graph.atoms, graph.bonds, graph.stereo


def packed(graph):
    output = io.BytesIO()
    encode(graph, output)
    return output.getvalue()


def make_wire(payload, n, e, s=0):
    body = struct.pack('<4sHHIHH', b'SMW1', n, e, len(payload), s, 0)+payload
    return body + struct.pack('<I', zlib.crc32(body))


class WireTests(unittest.TestCase):
    def test_golden_and_all_splits(self):
        for wire, expected in zip(VECTORS, (RING, TETRA, MIRROR)):
            self.assertEqual(interpret(wire), expected)
            self.assertEqual(packed(Graph(*expected)), wire)
            for cut in range(len(wire)+1):
                d = Decoder()
                self.assertIsNone(d.feed(wire[:cut]))
                self.assertIsNone(d.feed(wire[cut:]))
                self.assertEqual(parts(d.finish()), expected)
                with self.assertRaisesRegex(WireError, 'decoder_terminated'):
                    d.finish()
                if cut < len(wire):
                    d.reset()
                    d.feed(wire[:cut])
                    with self.assertRaisesRegex(WireError, 'truncated'):
                        d.finish()

    def test_interleaved_short_io(self):
        a, b = Decoder(), Decoder()
        for first, second in itertools.zip_longest(*VECTORS[:2]):
            if first is not None:
                a.feed(bytes([first]))
            b.feed(bytes([second]))
        self.assertEqual(parts(a.finish()), RING)
        self.assertEqual(parts(b.finish()), TETRA)

        class Short(io.BytesIO):
            def read(self, size):
                assert 0 < size <= 65536
                return super().read(min(size, 2))

            def write(self, data):
                assert 0 < len(data) <= 65536
                return super().write(data[:1])

        sink = Short()
        encode(Graph(*RING), sink)
        sink.seek(0)
        self.assertEqual(parts(decode_stream(sink)), RING)
        with self.assertRaises(OSError):
            encode(Graph(), type('Blocked', (), {'write': lambda self, data: 0})())

    def test_malformed_and_reset(self):
        cases = [
            (b'XXXX'+VECTORS[0][4:], 'magic'),
            (VECTORS[0]+b'x', 'trailing_bytes'),
            (VECTORS[0][:-1]+b'\0', 'checksum'),
            (make_wire(bytes.fromhex('81000600'), 1, 0), 'varint'),
            (make_wire(bytes.fromhex('ffffffff1f0600'), 1, 0), 'varint'),
            (make_wire(bytes.fromhex('80808080800600'), 1, 0), 'varint'),
            (make_wire(bytes.fromhex('010608'), 1, 0), 'payload_boundary'),
            (make_wire(bytes.fromhex('010602020610'), 2, 1), 'child_budget'),
            (make_wire(bytes.fromhex('010601020600'), 2, 1), 'parent_slot'),
            (make_wire(bytes.fromhex('010600020600000101'), 2, 1), 'ring_reference'),
            (make_wire(bytes.fromhex('010601020611030610000101'), 3, 3), 'ring_reference'),
            (make_wire(bytes.fromhex('010601020611030610000201000201'), 3, 4), 'count_limit'),
            (make_wire(bytes.fromhex('010601020611030611040610000201000201'), 4, 5), 'pair_order'),
            (make_wire(bytes.fromhex('010101020620'), 2, 1), 'valence'),
            (make_wire(bytes.fromhex('010640'), 1, 0), 'tetra'),
            (make_wire(bytes.fromhex('010601020610000101'), 2, 1, 1), 'stereo'),
            (make_wire(bytes.fromhex('010601020620000101'), 2, 1, 1), 'stereo'),
            (make_wire(bytes.fromhex('020601010610'), 2, 1), 'noncanonical_forest'),
            (make_wire(bytes.fromhex('010601030611020610000201'), 3, 3), 'noncanonical_forest'),
            (make_wire(bytes.fromhex('010601020610000201'), 2, 1, 1), 'field_range'),
            (struct.pack('<4sHHIHH', b'SMW1', 4097, 0, 0, 0, 0), 'count_limit'),
            (struct.pack('<4sHHIHH', b'SMW1', 1, 0, 131073, 0, 0), 'payload_length'),
        ]
        d = Decoder()
        for data, reason in cases:
            with self.subTest(reason=reason, data=data.hex()):
                with self.assertRaises(WireError) as caught:
                    d.feed(data)
                    d.finish()
                self.assertEqual(caught.exception.category, reason)
                self.assertIs(d.error, caught.exception)
                with self.assertRaisesRegex(WireError, 'decoder_terminated'):
                    d.feed(b'')
                d.reset()
                self.assertIsNone(d.error)
                d.feed(VECTORS[0]); self.assertEqual(parts(d.finish()), RING)
                d.reset()

    def test_depth_boundary(self):
        def chain(count):
            def number(i):
                return bytes((i,)) if i < 128 else bytes((128+i % 128, i//128))
            return make_wire(b''.join(number(i)+bytes((6, (16 if i > 1 else 0)+(i < count)))
                                      for i in range(1, count+1)), count, count-1)
        self.assertEqual(len(decode_stream(io.BytesIO(chain(256))).atoms), 256)
        with self.assertRaisesRegex(WireError, 'depth_limit'):
            decode_stream(io.BytesIO(chain(257)))
        # Starting the same tree near its middle shortens its canonical depth.
        ids = [*range(2, 132), 1, *range(132, 258)]
        g = Graph([(i, 6, 0, 0, 0) for i in ids], [(a, b, 1) for a, b in zip(ids, ids[1:])])
        with self.assertRaisesRegex(WireError, 'depth_limit'):
            renumber(g, dict(zip(ids, range(1, 258))))

    def test_many_atoms_and_multibyte_ring_indices(self):
        atoms = [(i, 6, 0, 0, 0) for i in range(1, 4097)]
        edges = []
        for start in range(1, 4094, 4):
            edges.extend((start+a, start+b, 1) for a, b in itertools.combinations(range(4), 2))
        graph = Graph(atoms, edges)
        payload = packed(graph)
        self.assertEqual(interpret(payload), parts(graph))
        d = Decoder()
        for start in range(0, len(payload), 37):
            d.feed(payload[start:start+37])
        self.assertEqual(d.finish(), graph)

    def test_graph_operations(self):
        self.assertFalse(equivalent(Graph(*TETRA), Graph(*MIRROR)))
        g = Graph(*TETRA)
        for permutation in itertools.permutations((20, 30, 40, 50)):
            mapping = dict(zip((10, 20, 30, 40, 50), (10, *permutation)))
            expected = relabel(*TETRA, mapping)
            self.assertEqual(parts(renumber(g, mapping)), expected)
            self.assertTrue(equivalent(g, Graph(*expected), mapping))
        for invalid in ({10: 10}, [(i, 1) for i, *_ in g.atoms], {False: 1}):
            with self.assertRaisesRegex(WireError, 'mapping'):
                renumber(g, invalid)
        dbl = Graph([(i, 6 if i in (1, 2) else 1, 0, 0, 0) for i in range(1, 7)],
                    [(1, 2, 2), (1, 3, 1), (1, 4, 1), (2, 5, 1), (2, 6, 1)], [(2, 1, 1)])
        for values, code in (((1, 2, 4, 3, 5, 6), 2), ((1, 2, 4, 3, 6, 5), 1), ((2, 1, 3, 4, 5, 6), 1)):
            mapping = dict(zip(range(1, 7), values))
            got = renumber(dbl, mapping)
            self.assertEqual(parts(got), relabel(*parts(dbl), mapping))
            self.assertEqual(got.stereo[0][2], code)
            self.assertEqual(interpret(packed(got)), parts(got))
        g = Graph([*RING[0], *TETRA[0], (2147483647, 7, 15, 1, 0), (250, 8, 18, -1, 0)],
                  [*RING[1], *TETRA[1]])
        self.assertEqual(interpret(packed(g)), parts(g))
        self.assertEqual(parts(decode_stream(io.BytesIO(packed(g)))), parts(g))
        for i, *_ in g.atoms:
            self.assertEqual(parts(component(g, i)), connected(*parts(g), i))
        with self.assertRaisesRegex(WireError, 'missing_atom'):
            component(g, 5)
        self.assertEqual(decode_stream(io.BytesIO(packed(Graph()))), Graph())

    def test_graph_rejects_bad_edges_and_attributes(self):
        atoms = [(1, 6, 0, 0, 0), (2, 6, 0, 0, 0)]
        for edges in ([(1, 1, 1)], [(1, 3, 1)], [(1, 2, 4)], [(1, 2, 1), (2, 1, 1)]):
            with self.assertRaises(WireError):
                Graph(atoms, edges)
        for atom in ((0, 1, 0, 0, 0), (1, 9, 0, 1, 0), (1, 8, 7, 0, 0), (True, 1, 0, 0, 0)):
            with self.assertRaises(WireError):
                Graph([atom])


class CliTests(unittest.TestCase):
    def test_json_preflight(self):
        for data, reason in ((b'[[[[[0]]]]]', 'json_depth'), (b'[12345678901]', 'json_integer'),
                             (b'[true]', 'json_token'), (b'[1.0]', 'json_token'), (b'[NaN]', 'json_token'),
                             (b'\xff', 'json_utf8'), (b'{"a":0,"\\u0061":1}', 'json_duplicate_key'),
                             (b' '*1048577, 'json_size'), (b'{"atoms":[],"bonds":[],"stereo":[],"x":[]}', 'json_graph')):
            with self.subTest(reason=reason), self.assertRaisesRegex(WireError, reason):
                read_graph(io.BytesIO(data))
        self.assertEqual(read_graph(io.BytesIO(graph_json(Graph(*RING)))), Graph(*RING))

    def test_non_eof_stream_deadline(self):
        read, write = os.pipe()
        try:
            stream = _Input(read)
            stream.deadline = 0
            with self.assertRaisesRegex(WireError, 'input_timeout'):
                decode_stream(stream)
        finally:
            os.close(read)
            os.close(write)

    def test_publication_order_and_failure(self):
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory, 'target')
            target.write_bytes(b'old')
            with patch('stereo_molecule_wire.publish.os.fsync', side_effect=OSError('file fsync')):
                with self.assertRaises(OSError):
                    publish_bytes(target, set(), b'new')
            self.assertEqual(target.read_bytes(), b'old')
            with patch('stereo_molecule_wire.publish.os.fsync', side_effect=[None, OSError('dir fsync')]):
                with self.assertRaisesRegex(WireError, 'publication_unconfirmed'):
                    publish_bytes(target, set(), b'new')
            self.assertEqual(target.read_bytes(), b'new')
            self.assertFalse(list(Path(directory).glob('*.stage')))

    def test_cli_validation_and_aliases(self):
        with tempfile.TemporaryDirectory() as directory:
            target, bad, alias, valid = (Path(directory, n) for n in ('out', 'bad', 'alias', 'ok'))
            wire = make_wire(bytes.fromhex('010601020600'), 2, 1)
            bad.write_bytes(wire)
            valid.write_bytes(VECTORS[0])
            target.write_bytes(b'old')
            alias.hardlink_to(valid)

            def cli(*args, data=None):
                return subprocess.run([sys.executable or "/proc/self/exe", '-B', '-m', 'stereo_molecule_wire', *args],
                                      input=data, capture_output=True, timeout=10)

            self.assertIn(b'parent_slot', cli('decode', bad, '-o', target).stderr)
            self.assertEqual(target.read_bytes(), b'old')
            self.assertIn(b'output_alias', cli('decode', valid, '-o', alias).stderr)
            alias.unlink(); alias.symlink_to(target)
            self.assertIn(b'output_type', cli('decode', valid, '-o', alias).stderr)
            self.assertIn(b'output_type', cli('decode', valid, '-o', directory).stderr)
            self.assertIn(b'multiple_stdin', cli('equivalent', '-', '-').stderr)
            self.assertEqual(cli('verify', '-', data=VECTORS[0]).returncode, 0)
            self.assertEqual(cli('decode', valid, '-o', target).returncode, 0)
            self.assertEqual(read_graph(io.BytesIO(target.read_bytes())), Graph(*RING))
            mismatch = cli('equivalent', valid, '-', data=VECTORS[1])
            self.assertEqual((mismatch.returncode, mismatch.stdout), (0, b'false\n'))
