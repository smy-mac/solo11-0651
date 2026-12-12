import io
import random
import struct
import unittest
import zlib

from oracle import interpret, relabel
from stereo_molecule_wire import Graph, WireError, encode, renumber
from stereo_molecule_wire.handover import (HEADER, MAX_PAYLOAD, decode_handover,
                                           encode_handover, payload, validate_mapping)
from stereo_molecule_wire.model import MAX_ATOM_STEPS


def smw1(graph):
    out = io.BytesIO()
    encode(graph, out)
    return out.getvalue()


def deliver(graph, mapping):
    out = io.BytesIO()
    kind = encode_handover(graph, mapping, out)
    return kind, out.getvalue()


def remap(graph, mapping):
    return Graph([(mapping[i], z, mass, charge, tetra) for i, z, mass, charge, tetra in graph.atoms],
                 [(mapping[i], mapping[j], order) for i, j, order in graph.bonds],
                 [(mapping[i], mapping[j], code) for i, j, code in graph.stereo],
                 _depth=MAX_ATOM_STEPS)


def chain(count):
    return Graph([(i, 6, 0, 0, 0) for i in range(1, count+1)],
                 [(a, b, 1) for a, b in zip(range(1, count), range(2, count+1))],
                 _depth=MAX_ATOM_STEPS)


def wire(magic, n, e, s, body, length=None, reserved=0):
    length = len(body) if length is None else length
    head = HEADER.pack(magic, n, e, s, reserved, length)
    return head + body + struct.pack('<I', zlib.crc32(body, zlib.crc32(head)))


def deep_graph(count=511):
    return chain(count)


class HandoverTests(unittest.TestCase):
    def test_plain_smw1_limit_is_unchanged(self):
        # Library Graph and renumber keep the 256-atom depth cap by default.
        with self.assertRaisesRegex(WireError, 'depth_limit'):
            Graph([(i, 6, 0, 0, 0) for i in range(1, 512)],
                  [(a, b, 1) for a, b in zip(range(1, 511), range(2, 512))])
        short = chain(256)
        self.assertEqual(len(short.atoms), 256)
        self.assertTrue(smw1(short).startswith(b'SMW1'))
        self.assertGreater(len(smw1(short)), 20)

    def test_handover_prefers_smw1_including_empty(self):
        graph = Graph(*(((1, 6, 0, 0, 0), (2, 6, 0, 0, 0)), ((1, 2, 1),), ()))
        for source, mapping in ((graph, {1: 10, 2: 20}), (Graph(), {})):
            target = remap(source, mapping) if mapping else Graph()
            kind, data = deliver(target, mapping)
            self.assertEqual(kind, 'SMW1')
            self.assertEqual(data, smw1(target))
            self.assertEqual(interpret(data), (target.atoms, target.bonds, target.stereo))

    def test_explicit_stereo_flip_survives_one_pass(self):
        # Two neighbours on each carbon: swapping their IDs flips the parity.
        graph = Graph([(1, 6, 0, 0, 0), (2, 6, 0, 0, 0), (3, 1, 0, 0, 0), (4, 1, 0, 0, 0),
                       (5, 1, 0, 0, 0), (6, 1, 0, 0, 0)],
                      [(1, 2, 2), (1, 3, 1), (1, 4, 1), (2, 5, 1), (2, 6, 1)], [(1, 2, 2)])
        flipped = {1: 2, 2: 1, 3: 4, 4: 3, 5: 6, 6: 5}
        result = renumber(graph, flipped)
        expected = relabel(*((graph.atoms, graph.bonds, graph.stereo)), flipped)
        self.assertEqual((result.atoms, result.bonds, result.stereo), expected)
        self.assertEqual(result.stereo, ((1, 2, 2),))
        # Mirror sample with a labelled double bond exercises the same reversal.
        marks = Graph([(10, 6, 0, 0, 0), (20, 6, 0, 0, 0), (30, 1, 0, 0, 0),
                       (40, 9, 0, 0, 0), (50, 1, 0, 0, 0), (60, 1, 0, 0, 0)],
                      [(10, 20, 2), (10, 30, 1), (10, 40, 1), (20, 50, 1), (20, 60, 1)],
                      [(10, 20, 1)])
        # Swapping one end's neighbour order flips the code in a single pass.
        swapped = {10: 10, 20: 20, 30: 30, 40: 40, 50: 60, 60: 50}
        result = renumber(marks, swapped)
        self.assertEqual(result.stereo, ((10, 20, 2),))
        self.assertEqual((result.atoms, result.bonds, result.stereo),
                         relabel(marks.atoms, marks.bonds, marks.stereo, swapped))

    def test_container_roundtrip_and_inverse(self):
        # Canonical forest roots at the middle, so the original fits SMW1;
        # reversing the order forces a >256-deep SMW2 delivery.
        count = 300
        original = [1000 + 2*abs(position-150) + (position > 150) for position in range(count)]
        graph = Graph([(i, 6, 0, 0, 0) for i in original],
                      [(a, b, 1) for a, b in zip(original, original[1:])])
        mapping = {old: count-k for k, old in enumerate(original)}
        kind, data = deliver(remap(graph, mapping), mapping)
        self.assertEqual(kind, 'SMW2')
        decoded, stored = decode_handover(io.BytesIO(data))
        self.assertEqual(decoded, remap(graph, mapping))
        self.assertEqual(stored, mapping)
        inverse = {new: old for old, new in mapping.items()}
        kind, again = deliver(renumber(decoded, inverse, _depth=MAX_ATOM_STEPS), inverse)
        self.assertEqual((kind, again), ('SMW1', smw1(graph)))
        self.assertLessEqual(len(data), 128*1024)

    def test_mapping_must_be_injective_and_complete(self):
        target = chain(300)
        ids = {i for i, *_ in target.atoms}
        bad = [{1: 2}, {1: 1, 2: 2, 3: 3, 4: 4, 5: 5}, {1: 7, 2: 7, 3: 8, 4: 9},
               {1: 0, 2: 2, 3: 3, 4: 4}, {1: True, 2: 2, 3: 3, 4: 4}]
        for mapping in bad:
            with self.assertRaisesRegex(WireError, 'mapping'):
                validate_mapping(mapping, ids)
        with self.assertRaisesRegex(WireError, 'mapping'):
            encode_handover(target, {i: 1000+i for i in range(1, 300)}, io.BytesIO())

    def test_rejects_malformed_before_replacing_target(self):
        graph = deep_graph(300)
        mapping = {i: 900000 - k for k, (i, *_ ) in enumerate(graph.atoms)}
        _, good = deliver(remap(graph, mapping), mapping)
        body = good[HEADER.size:-4]
        cases = {
            'magic': good[:0] + b'SMWX' + good[4:],
            'truncated': good[:-1],
            'trailing_bytes': good + b'\0',
            'checksum': good[:-4] + b'\0\0\0\0',
            'count_limit': wire(b'SMW2', 4097, 0, 0, body),
            'payload_length': wire(b'SMW2', len(graph.atoms), len(graph.bonds), 0, body, 1),
            'reserved': wire(b'SMW2', len(graph.atoms), len(graph.bonds), 0, body, reserved=1),
            'payload_length_big': wire(b'SMW2', 1, 0, 0, b'', MAX_PAYLOAD),
        }
        for category, data in cases.items():
            with self.subTest(category=category), self.assertRaises(WireError) as caught:
                decode_handover(io.BytesIO(data))
            want = {'payload_length_big': 'payload_length'}.get(category, category)
            self.assertEqual(caught.exception.category, want)

    def test_oversized_and_bad_semantics(self):
        # A CRC-correct payload whose atom attributes are invalid.
        body = bytearray()
        body.append(0)                      # old step 0 -> old 1
        body.extend(struct.pack('<I', 1))   # new 1
        body.append(7)                      # element index 7 -> invalid
        data = wire(b'SMW2', 1, 0, 0, bytes(body))
        with self.assertRaisesRegex(WireError, 'atom_attribute'):
            decode_handover(io.BytesIO(data))
        # A CRC-correct bond record referencing an out-of-range rank.
        body = bytearray()
        for atom_id in (1, 2):
            body.append(0)
            body.extend(struct.pack('<I', atom_id))
            body.append(1)                  # carbon
        body.extend((0, 5, 1))              # i=0, j=5 (beyond N=2), order 1
        data = wire(b'SMW2', 2, 1, 0, bytes(body))
        with self.assertRaises(WireError):
            decode_handover(io.BytesIO(data))
        # CRC-correct stereo code 0 on an otherwise valid double bond.
        atoms = Graph([(1, 6, 0, 0, 0), (2, 6, 0, 0, 0), (3, 1, 0, 0, 0), (4, 1, 0, 0, 0),
                       (5, 1, 0, 0, 0), (6, 1, 0, 0, 0)],
                      [(1, 2, 2), (1, 3, 1), (1, 4, 1), (2, 5, 1), (2, 6, 1)], [(1, 2, 1)])
        body = bytearray(payload(atoms, [(i, i) for i, *_ in atoms.atoms]))
        # flip the stereo code bits to 0 (packed last byte)
        body[-1] &= 0xfc
        data = wire(b'SMW2', 6, 5, 1, bytes(body))
        with self.assertRaises(WireError):
            decode_handover(io.BytesIO(data))

    def test_deep_chain_requires_handover(self):
        graph = chain(511)
        with self.assertRaisesRegex(WireError, 'depth_limit'):
            smw1(graph)
        with self.assertRaisesRegex(WireError, 'depth_limit'):
            renumber(graph, {i: 1000 - i for i, *_ in graph.atoms})
        mapping = {i: 1000 - i for i, *_ in graph.atoms}
        target = renumber(graph, mapping, _depth=MAX_ATOM_STEPS)
        kind, data = deliver(target, mapping)
        self.assertEqual(kind, 'SMW2')
        decoded, stored = decode_handover(io.BytesIO(data))
        self.assertEqual(decoded, target)
        self.assertEqual(stored, mapping)
        self.assertLessEqual(len(data), 49_152)


class FixtureTests(unittest.TestCase):
    def fixture(self):
        rng = random.Random(43127)
        old = rng.sample(range(2**30, 2**31), 4088)
        new = rng.sample(range(2**30, 2**31), 4088)

        def prepare(ids, pivot):
            segments = []
            for index in range(8):
                segment = list(ids[index*511:(index+1)*511])
                where = segment.index(min(segment))
                segment[where], segment[pivot] = segment[pivot], segment[where]
                segments.append(segment)
            return segments

        old_segments = prepare(old, 255)
        new_segments = prepare(new, 0)
        atoms = [(i, 6, 0, 0, 0) for segment in old_segments for i in segment]
        bonds = [(min(a, b), max(a, b), 1) for segment in old_segments
                 for a, b in zip(segment, segment[1:])]
        mapping = {a: b for old_segment, new_segment in zip(old_segments, new_segments)
                   for a, b in zip(old_segment, new_segment)}
        return Graph(atoms, bonds), mapping, old_segments, new_segments

    def test_eight_chains_fit_slot_and_roundtrip(self):
        graph, mapping, old_segments, new_segments = self.fixture()
        for segment in old_segments:
            self.assertEqual(segment[255], min(segment))
        for segment in new_segments:
            self.assertEqual(segment[0], min(segment))
        initial = smw1(graph)
        target = remap(graph, mapping)
        kind, data = deliver(target, mapping)
        self.assertEqual(kind, 'SMW2')
        self.assertLessEqual(len(data), 49_152)
        decoded, stored = decode_handover(io.BytesIO(data))
        self.assertEqual(decoded, target)
        self.assertEqual(stored, mapping)
        inverse = {new: old for old, new in mapping.items()}
        kind, back = deliver(renumber(decoded, inverse, _depth=MAX_ATOM_STEPS), inverse)
        self.assertEqual((kind, back), ('SMW1', initial))


if __name__ == '__main__':
    unittest.main()
