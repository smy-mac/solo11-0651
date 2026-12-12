"""End-to-end regression for the explicitly enabled handover commands.

Runs the real CLI over real files: an eight-chain 511-atom fixture built from
``random.Random(43127)``, a bidirectional handover, malformed-input retries
that must preserve the previous target, and the 48 KiB single-file slot.
"""
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
PYTHON = sys.executable or '/proc/self/exe'
SLOT = 49_152
SEED = 43127


def fixture():
    rng = random.Random(SEED)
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

    old_segments, new_segments = prepare(old, 255), prepare(new, 0)
    atoms = [(i, 6, 0, 0, 0) for segment in old_segments for i in segment]
    bonds = sorted((min(a, b), max(a, b), 1) for segment in old_segments
                   for a, b in zip(segment, segment[1:]))
    mapping = sorted((a, b) for old_segment, new_segment in zip(old_segments, new_segments)
                     for a, b in zip(old_segment, new_segment))
    return atoms, bonds, mapping


def dump(value):
    return json.dumps(value, separators=(',', ':')).encode('ascii')


def run(*args):
    return subprocess.run([PYTHON, '-B', '-m', 'stereo_molecule_wire', *map(os.fspath, args)],
                          cwd=ROOT, capture_output=True, timeout=120)


class HandoverCliTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.atoms, cls.bonds, cls.mapping = fixture()

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix='smw-handover-')
        self.directory = Path(self.temporary.name)
        self.old_json = self.directory / 'old.json'
        self.old_json.write_bytes(dump({'atoms': [list(r) for r in self.atoms],
                                        'bonds': [list(r) for r in self.bonds], 'stereo': []}))
        self.map_json = self.directory / 'map.json'
        self.map_json.write_bytes(dump([list(pair) for pair in self.mapping]))
        self.inverse_json = self.directory / 'inverse.json'
        self.inverse_json.write_bytes(dump([[new, old] for old, new in self.mapping]))

    def tearDown(self):
        self.temporary.cleanup()

    def cli(self, *args, check=True):
        result = run(*args)
        if check:
            self.assertEqual(result.returncode, 0, result.stderr.decode(errors='replace'))
        return result

    def test_bidirectional_handover_and_slot(self):
        initial, delivered, back = (self.directory/name for name in ('initial.smw', 'delivered.smw', 'back.smw'))
        self.cli('encode', self.old_json, '-o', initial)
        # The renumbered graph exceeds the SMW1 depth limit, so plain renumber fails.
        rejected = self.cli('renumber', initial, self.map_json, '-o', self.directory/'plain.smw', check=False)
        self.assertNotEqual(rejected.returncode, 0)
        self.assertIn(b'depth_limit', rejected.stderr)
        self.assertFalse((self.directory/'plain.smw').exists())

        # Delivery from full SMW1, then read the delivered file back without a map.
        self.cli('handover', initial, '--map', self.map_json, '-o', delivered)
        delivered_bytes = delivered.read_bytes()
        self.assertEqual(delivered_bytes[:4], b'SMW2')
        self.assertLessEqual(len(delivered_bytes), SLOT)
        self.cli('unhandover', delivered, self.inverse_json, '-o', back)
        self.assertEqual(back.read_bytes(), initial.read_bytes())

        # The delivered file is itself a valid handover input: repeating its
        # own mapping is a no-op, and the inverse mapping returns canonical
        # SMW1 bytes byte-for-byte equal to the original.
        self.cli('handover', delivered, '--map', self.map_json, '-o', self.directory/'again.smw')
        self.assertEqual((self.directory/'again.smw').read_bytes(), delivered_bytes)
        # Without a map a delivered file is refused rather than guessing.
        self.assertEqual(self.cli('handover', delivered, '-o', self.directory/'nomap.smw',
                                  check=False).returncode, 1)
        self.assertFalse((self.directory/'nomap.smw').exists())
        self.cli('handover', delivered, '--map', self.inverse_json, '-o', self.directory/'second.smw')
        self.assertEqual((self.directory/'second.smw').read_bytes(), initial.read_bytes())

        # JSON delivery yields the same bytes as SMW1 delivery.
        self.cli('handover', self.old_json, '--map', self.map_json, '-o', self.directory/'from-json.smw')
        self.assertEqual((self.directory/'from-json.smw').read_bytes(), delivered_bytes)

        # The intermediate file is independently readable and carries the
        # mapped structure with the full mapping, exactly.
        from stereo_molecule_wire.handover import decode_handover
        from stereo_molecule_wire.model import renumber
        from stereo_molecule_wire import Graph
        with delivered.open('rb') as source:
            graph, mapping = decode_handover(source)
        self.assertEqual(sorted(mapping.items()), self.mapping)
        source_graph = Graph(self.atoms, self.bonds)
        self.assertEqual(graph, renumber(source_graph, dict(self.mapping), _depth=2**31-1))

    def test_bad_input_preserves_target_and_retry(self):
        initial, delivered = self.directory/'initial.smw', self.directory/'delivered.smw'
        self.cli('encode', self.old_json, '-o', initial)
        self.cli('handover', initial, '--map', self.map_json, '-o', delivered)
        good = delivered.read_bytes()
        body = bytearray(good)
        cases = {
            'truncated': good[:-1],
            'trailing': good + b'\x00',
            'checksum': good[:-4] + b'\x00\x00\x00\x00',
        }
        for name, data in cases.items():
            with self.subTest(name=name):
                broken = self.directory/f'broken-{name}.smw'
                broken.write_bytes(data)
                result = self.cli('handover', broken, '-o', delivered, check=False)
                self.assertEqual(result.returncode, 1)
                self.assertTrue(result.stderr.strip())
                self.assertEqual(delivered.read_bytes(), good)
                # A malformed inverse mapping also leaves the target alone.
                self.cli('unhandover', delivered, self.old_json, '-o', delivered, check=False)
                self.assertEqual(delivered.read_bytes(), good)

        # An oversize declaration is rejected before reading its payload.
        import struct
        import zlib
        header = struct.pack('<4sHHHHI', b'SMW2', 4096, 8192, 0, 0, 131052)
        huge = header + b'\x00'
        (self.directory/'oversize.smw').write_bytes(huge)
        result = self.cli('handover', self.directory/'oversize.smw', '-o', delivered, check=False)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(delivered.read_bytes(), good)

        # Resending the valid file to the same target completes the handover.
        self.cli('handover', initial, '--map', self.map_json, '-o', delivered)
        self.assertEqual(delivered.read_bytes(), good)
        self.cli('unhandover', delivered, self.inverse_json, '-o', self.directory/'final.smw')
        self.assertEqual((self.directory/'final.smw').read_bytes(), initial.read_bytes())

    def test_regular_smw1_input_stays_smw1(self):
        small = self.directory/'small.json'
        small.write_bytes(dump({'atoms': [[1, 6, 0, 0, 0], [2, 6, 0, 0, 0]],
                                'bonds': [[1, 2, 1]], 'stereo': []}))
        mapping = self.directory/'small-map.json'
        mapping.write_bytes(dump([[1, 10], [2, 20]]))
        self.cli('handover', small, '--map', mapping, '-o', self.directory/'out.smw')
        self.cli('encode', small, '-o', self.directory/'plain.smw')
        # Delivery must be canonical SMW1 here, not SMW2.
        self.cli('decode', self.directory/'plain.smw', '-o', self.directory/'plain.json')
        self.assertEqual((self.directory/'out.smw').read_bytes()[:4], b'SMW1')
        self.cli('decode', self.directory/'out.smw', '-o', self.directory/'out.json')
        delivered = json.loads((self.directory/'out.json').read_bytes())
        self.assertEqual([row[0] for row in delivered['atoms']], [10, 20])

    def test_invalid_smw1_still_rejected(self):
        bad = self.directory/'bad.smw'
        bad.write_bytes(b'SMW1' + b'\x00'*16)
        result = self.cli('handover', bad, '--map', self.map_json, '-o', self.directory/'never.smw', check=False)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(b'never.smw' in os.listdir(self.directory), False)
        verify = self.cli('verify', bad, check=False)
        self.assertEqual(verify.returncode, 1)


if __name__ == '__main__':
    unittest.main()
