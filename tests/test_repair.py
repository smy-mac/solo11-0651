"""Regression tests for the explicit SMW1 bit-repair entry point."""
import io
import os
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import threading
import unittest
import zlib

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from stereo_molecule_wire import Graph, encode
from stereo_molecule_wire.repair import (
    RepairAmbiguous, RepairConflict, RepairNoCandidate, _equation_columns,
    find_valid_repairs, repair_request, repair_wire)

# The repository's three golden fixed vectors (see tests/test_smw.py).
VECTOR_RING = bytes.fromhex(
    '534d5731030003000c000000000000000106010206110306100002016bb5d57b')
VECTOR_TETRA = bytes.fromhex(
    '534d5731050004000f000000000000000a06441401101e09102811103223103910eaaf')
VECTOR_MIRROR = bytes.fromhex(
    '534d5731050004000f000000000000000a06841401101e091028111032231085a40db2')
VECTORS = (VECTOR_RING, VECTOR_TETRA, VECTOR_MIRROR)

RING_JSON = b'{"atoms":[[1,6,0,0,0],[2,6,0,0,0],[3,6,0,0,0]],"bonds":[[1,2,1],[1,3,1],[2,3,1]],"stereo":[]}\n'
TETRA_JSON = (b'{"atoms":[[10,6,0,0,1],[20,1,0,0,0],[30,9,0,0,0],[40,17,0,0,0],[50,35,0,0,0]],'
              b'"bonds":[[10,20,1],[10,30,1],[10,40,1],[10,50,1]],"stereo":[]}\n')

PYTHON = sys.executable or '/proc/self/exe'


def flip_payload_first_two(wire):
    bad = bytearray(wire)
    bad[16] ^= 1
    bad[17] ^= 1
    return bytes(bad)


def big_ambiguous_wire():
    """Seed-43127 sample: 4096 neutral carbon-12 atoms, no bonds or marks."""
    rng = random.Random(43127)
    ids = rng.sample(range(2 ** 30, 2 ** 31), 4096)
    graph = Graph([(atom_id, 6, 12, 0, 0) for atom_id in ids])
    sink = io.BytesIO()
    encode(graph, sink)
    return sink.getvalue()


class CrcLinearityTests(unittest.TestCase):
    def test_column_model_matches_zlib(self):
        # Exhaustive for the small ring vector; sampled for the large sample shape.
        for wire, every in ((VECTOR_RING, 1), (big_ambiguous_wire(), 997)):
            keys, position_bits, delta = _equation_columns(wire)
            # Rebuild position -> syndrome from the packed sorted array.
            pos_syn = {}
            mask = (1 << position_bits) - 1
            for key in keys:
                pos_syn[key & mask] = key >> position_bits
            covered_bits = (len(wire) - 4) * 8
            for position in range(0, len(wire) * 8, every):
                byte = position >> 3
                bit = position & 7
                if position < covered_bits:
                    flipped = bytearray(wire)
                    flipped[byte] ^= 1 << bit
                    expected = zlib.crc32(bytes(flipped[:-4])) ^ zlib.crc32(wire[:-4])
                else:
                    expected = 1 << (position - covered_bits)
                self.assertEqual(pos_syn[position], expected,
                                 f'column mismatch at file bit {position}')
            self.assertEqual(delta, struct.unpack('<I', wire[-4:])[0]
                             ^ zlib.crc32(wire[:-4]))

        # On the corrupted copies the injected pair (file bits 128 and 136, i.e.
        # payload bytes 0 and 1 LSB) must satisfy the CRC equation.
        for original in (VECTOR_RING, big_ambiguous_wire()):
            bad = flip_payload_first_two(original)
            keys, position_bits, delta = _equation_columns(bad)
            pos_syn = {key & ((1 << position_bits) - 1): key >> position_bits
                       for key in keys}
            self.assertEqual(pos_syn[128] ^ pos_syn[136], delta)


class RepairLibraryTests(unittest.TestCase):
    def test_story_vector_byte17_18_unique_exact(self):
        bad = flip_payload_first_two(VECTOR_RING)  # file bytes 17 and 18 (1-indexed)
        self.assertNotEqual(bad, VECTOR_RING)
        self.assertEqual(repair_wire(bad), VECTOR_RING)
        candidates = find_valid_repairs(bad, limit=2)
        self.assertEqual(candidates, [VECTOR_RING])

    def test_all_fixed_vectors_unique_exact(self):
        for vector in VECTORS:
            with self.subTest(vector=vector[:8].hex()):
                bad = flip_payload_first_two(vector)
                self.assertEqual(repair_wire(bad), vector)

    def test_valid_input_returned_unchanged(self):
        self.assertIs(repair_wire(VECTOR_RING), VECTOR_RING)
        empty = io.BytesIO()
        encode(Graph(), empty)
        empty_wire = empty.getvalue()
        self.assertEqual(repair_wire(empty_wire), empty_wire)

    def test_ambiguous_sample_has_two_valid_results(self):
        original = big_ambiguous_wire()
        bad = flip_payload_first_two(original)
        candidates = find_valid_repairs(bad, limit=2)
        self.assertEqual(len(candidates), 2)
        self.assertIn(original, candidates)
        with self.assertRaises(RepairAmbiguous):
            repair_wire(bad)

    def test_three_bit_damage_has_no_candidate(self):
        bad = bytearray(VECTOR_RING)
        for offset in (16, 17, 18):
            bad[offset] ^= 1
        with self.assertRaises(RepairNoCandidate):
            repair_wire(bytes(bad))


class CliRepairTests(unittest.TestCase):
    def cli(self, *args, data=None):
        return subprocess.run(
            [PYTHON, '-B', '-m', 'stereo_molecule_wire', *args],
            input=data, capture_output=True, timeout=60, cwd=str(ROOT))

    def repair_cli(self, bad_path, out_path, *, entry=('repair',)):
        return subprocess.run(
            [PYTHON, '-B', '-m', 'stereo_molecule_wire', *entry,
             str(bad_path), '-o', str(out_path)],
            capture_output=True, timeout=120, cwd=str(ROOT))

    def test_story_end_to_end_and_verify_rejection(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            bad = directory / 'ring-bad.smw'
            good = directory / 'ring-good.smw'
            out = directory / 'repaired.smw'
            bad.write_bytes(flip_payload_first_two(VECTOR_RING))
            good.write_bytes(VECTOR_RING)
            rejected = self.cli('verify', str(bad))
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn(b'field_range', rejected.stderr)
            result = self.repair_cli(bad, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(out.read_bytes(), VECTOR_RING)
            verified = self.cli('verify', str(out))
            self.assertEqual(verified.returncode, 0, verified.stderr)
            self.assertFalse(list(directory.glob('.smw1-*.stage')))
            # Alias subcommand names share the same entry.
            out2 = directory / 'repaired2.smw'
            result2 = self.repair_cli(bad, out2, entry=('recover',))
            self.assertEqual(result2.returncode, 0, result2.stderr)
            self.assertEqual(out2.read_bytes(), VECTOR_RING)

    def test_stdin_one_pass_pipe_repair(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / 'out.smw'
            proc = subprocess.run(
                [PYTHON, '-B', '-m', 'stereo_molecule_wire', 'repair', '-', '-o', str(out)],
                input=flip_payload_first_two(VECTOR_RING), capture_output=True,
                timeout=60, cwd=str(ROOT))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(out.read_bytes(), VECTOR_RING)

    def test_empty_graph_file_and_stdin_identity(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            empty = directory / 'empty.smw'
            sink = io.BytesIO()
            encode(Graph(), sink)
            empty.write_bytes(sink.getvalue())
            out = directory / 'empty-out.smw'
            result = self.repair_cli(empty, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(out.read_bytes(), sink.getvalue())

    def test_ambiguous_cli_distinct_exit_and_preservation(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            bad = directory / 'big-bad.smw'
            target = directory / 'live.smw'
            bad.write_bytes(flip_payload_first_two(big_ambiguous_wire()))
            sentinel = b'current-delivery-keep-me'
            target.write_bytes(sentinel)
            result = self.repair_cli(bad, target)
            self.assertEqual(result.returncode, 2, result.stderr)
            self.assertIn(b'repair_ambiguous', result.stderr)
            self.assertEqual(target.read_bytes(), sentinel)
            self.assertFalse(list(directory.glob('.smw1-*.stage')))

    def test_no_candidate_cli_distinct_exit_and_preservation(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            bad = directory / 'none-bad.smw'
            target = directory / 'live.smw'
            damaged = bytearray(VECTOR_RING)
            for offset in (16, 17, 18):
                damaged[offset] ^= 1
            bad.write_bytes(bytes(damaged))
            sentinel = b'keep'
            target.write_bytes(sentinel)
            result = self.repair_cli(bad, target)
            self.assertEqual(result.returncode, 3, result.stderr)
            self.assertIn(b'repair_no_candidate', result.stderr)
            self.assertEqual(target.read_bytes(), sentinel)

    def test_framing_and_limit_failures(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            target = directory / 'live.smw'
            target.write_bytes(b'old')
            cases = [
                ('truncated.smw', VECTOR_RING[:25], b'truncated', 1),
                ('trunc-head.smw', VECTOR_RING[:10], b'truncated', 1),
                ('trailing.smw', VECTOR_RING + b'x', b'trailing_bytes', 1),
                ('over-limit.smw',
                 struct.pack('<4sHHIHH', b'SMW1', 1, 0, 131073, 0, 0),
                 b'payload_length', 1),
                ('over-count.smw',
                 struct.pack('<4sHHIHH', b'SMW1', 4097, 0, 0, 0, 0),
                 b'count_limit', 1),
                ('bad-magic.smw', b'XXXX' + VECTOR_RING[4:], b'magic', 1),
            ]
            for name, data, category, code in cases:
                path = directory / name
                path.write_bytes(data)
                with self.subTest(name=name):
                    result = self.repair_cli(path, target)
                    self.assertEqual(result.returncode, code, result.stderr)
                    self.assertIn(category, result.stderr)
                    self.assertEqual(target.read_bytes(), b'old')

    def test_threaded_pause_conflict_with_concurrent_encode(self):
        """Repair blocked mid-input; a cooperative encode replaces the target first."""
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            target = directory / 'target.smw'
            ring_json = directory / 'ring.json'
            tetra_json = directory / 'tetra.json'
            ring_json.write_bytes(RING_JSON)
            tetra_json.write_bytes(TETRA_JSON)
            target.write_bytes(b'old-target-bytes')  # snapshot state at repair start

            started = threading.Event()
            release = threading.Event()

            class GateSource:
                def __init__(self, data):
                    self.data = data
                    self.offset = 0
                    self.primed = False

                def read(self, size):
                    if not self.primed:
                        self.primed = True
                        started.set()
                        release.wait(15)
                    if self.offset >= len(self.data):
                        return b''
                    chunk = self.data[self.offset:self.offset + min(size, 4096)]
                    self.offset += len(chunk)
                    return chunk

            source = GateSource(flip_payload_first_two(VECTOR_RING))
            outcome = []

            def worker():
                try:
                    repair_request(source, str(target), inputs=set())
                    outcome.append('delivered')
                except BaseException as error:  # noqa: BLE001 - captured for assertions
                    outcome.append(error)

            thread = threading.Thread(target=worker)
            thread.start()
            self.assertTrue(started.wait(10), 'repair never started reading')
            contender = subprocess.run(
                [PYTHON, '-B', '-m', 'stereo_molecule_wire', 'encode',
                 str(tetra_json), '-o', str(target)],
                capture_output=True, timeout=60, cwd=str(ROOT))
            self.assertEqual(contender.returncode, 0, contender.stderr)
            self.assertEqual(target.read_bytes(), VECTOR_TETRA)
            release.set()
            thread.join(20)
            self.assertFalse(thread.is_alive(), 'repair thread did not finish')
            self.assertEqual(len(outcome), 1)
            self.assertIsInstance(outcome[0], RepairConflict)
            self.assertEqual(target.read_bytes(), VECTOR_TETRA)
            self.assertFalse(list(directory.glob('.smw1-*.stage')))

            # Resending the same copy with no contender completes publication.
            bad = directory / 'ring-bad.smw'
            bad.write_bytes(flip_payload_first_two(VECTOR_RING))
            result = self.repair_cli(bad, target)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(target.read_bytes(), VECTOR_RING)


class ConflictSnapshotTests(unittest.TestCase):
    def test_absence_and_presence_drift_is_conflict(self):
        from stereo_molecule_wire.repair import conflict_preflight, snapshot_target
        with tempfile.TemporaryDirectory() as directory:
            target = Path(directory) / 'target'
            absent_snapshot = snapshot_target(str(target))
            self.assertIsNone(absent_snapshot)
            preflight = conflict_preflight(absent_snapshot)
            self.assertIsNone(preflight(None))  # still absent at lock time

            target.write_bytes(b'later delivery')
            existing = os.stat(str(target), follow_symlinks=False)
            with self.assertRaises(RepairConflict):
                preflight(existing)  # absence -> present

            present_snapshot = snapshot_target(str(target))
            present_preflight = conflict_preflight(present_snapshot)
            self.assertIsNone(present_preflight(existing))  # unchanged
            with self.assertRaises(RepairConflict):
                present_preflight(None)  # present -> absent

    def test_repair_reuses_output_alias_semantics(self):
        with tempfile.TemporaryDirectory() as directory:
            same = Path(directory) / 'same.smw'
            damaged = flip_payload_first_two(VECTOR_RING)
            same.write_bytes(damaged)
            result = subprocess.run(
                [PYTHON, '-B', '-m', 'stereo_molecule_wire', 'repair', str(same),
                 '-o', str(same)], capture_output=True, timeout=60, cwd=str(ROOT))
            self.assertEqual(result.returncode, 1, result.stderr)
            self.assertIn(b'output_alias', result.stderr)
            self.assertEqual(same.read_bytes(), damaged)  # original copy retained


if __name__ == '__main__':
    unittest.main(verbosity=2)
