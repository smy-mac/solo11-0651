"""Executable regressions for the offline multi-slot SMW1 receiver.

Covers the requirements of the memory-reduction task:

* one shared ``bytearray`` drives the cyclopropane (three-membered carbon ring)
  receipt: prefix first, then the last byte with its lowest bit flipped; the
  raised exception is logged and stays the failed instance's ``error`` while
  the same buffer is resized and reused for a legal package on another slot;
* overwriting the shared buffer immediately after a fragment feed cannot
  rewrite a structure that has not finished arriving (no retained views);
* bad packages are rejected at the same call as the frozen decoder with the
  same category, zero-based offset and associated ids -- truncation, trailing
  bytes, non-minimal varints, flipped CRC bytes, and CRC-valid but semantically
  or canonically invalid graphs;
* the fixed seed-43127 batch (16 baseline structures cycling over 64 slots,
  even completion / odd flipped-byte rejection + reset + original retry) is
  verified slot by slot against the independent oracle for atoms, bonds and
  both stereo marker kinds (tetrahedral codes and C=C marks).

The quantitative frozen-vs-modified peak gate lives in
``tools/compare_memory.py`` (warmup plus three fresh processes per side,
threshold 0.35).
"""
import itertools
import json
import logging
from pathlib import Path
import subprocess
import sys
import tracemalloc
import unittest
import zlib
import struct

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'tests'))
sys.path.insert(0, str(ROOT / 'tools'))

from oracle import relabel  # noqa: E402
from stereo_molecule_wire import Decoder, WireError, renumber  # noqa: E402
import memory_receiver as mr  # noqa: E402

# Golden vectors shared with tests/test_smw.py: VECTORS[0] is the format
# specification's cyclopropane (three carbon ring, three single bonds);
# VECTORS[1] is the tetrahedral-carbon fixture used as the second receipt.
RING_WIRE = bytes.fromhex(
    '534d5731030003000c000000000000000106010206110306100002016bb5d57b')
RING = (((1, 6, 0, 0, 0), (2, 6, 0, 0, 0), (3, 6, 0, 0, 0)),
        ((1, 2, 1), (1, 3, 1), (2, 3, 1)), ())
TETRA_WIRE = bytes.fromhex(
    '534d5731050004000f000000000000000a06441401101e09102811103223103910eaaf')
TETRA = (
    ((10, 6, 0, 0, 1), (20, 1, 0, 0, 0), (30, 9, 0, 0, 0),
     (40, 17, 0, 0, 0), (50, 35, 0, 0, 0)),
    tuple((10, i, 1) for i in (20, 30, 40, 50)), ())


def parts(graph):
    return graph.atoms, graph.bonds, graph.stereo


def make_wire(payload, n, e, s=0):
    body = struct.pack('<4sHHIHH', b'SMW1', n, e, len(payload), s, 0) + payload
    return body + struct.pack('<I', zlib.crc32(body))


class ListHandler(logging.Handler):
    def __init__(self):
        super().__init__()
        self.records = []

    def emit(self, record):
        self.records.append(record)


class SharedBufferTests(unittest.TestCase):
    def test_cyclopropane_flip_logged_then_buffer_reused_for_other_slot(self):
        ring, other = RING_WIRE, TETRA_WIRE
        self.assertEqual(len(ring), 32)
        self.assertEqual(len(other), 35)

        logger = logging.getLogger('smw.test.receiver.shared_buffer')
        logger.setLevel(logging.ERROR)
        logger.propagate = False
        handler = ListHandler()
        logger.addHandler(handler)
        self.addCleanup(logger.removeHandler, handler)
        self.addCleanup(setattr, logger, 'propagate', True)

        buffer = bytearray(ring)
        failed_slot = Decoder()
        other_slot = Decoder()

        # First receipt: all bytes except the final CRC byte through the one
        # reusable bytearray (a memoryview proves no caller copy is needed).
        failed_slot.feed(memoryview(buffer)[:-1])

        # Flip the lowest bit of the last byte inside the shared buffer and
        # deliver exactly that byte from the same buffer.
        buffer[-1] ^= 1
        self.assertEqual(buffer[-1], ring[-1] ^ 1)
        with self.assertRaises(WireError) as caught:
            failed_slot.feed(memoryview(buffer)[-1:])
        error = caught.exception

        # The importer leaves the actual raised exception in its log.
        logger.error('SMW1 slot rejected during receipt', exc_info=error)
        self.assertEqual(len(handler.records), 1)
        logged_exc = handler.records[0].exc_info[1]
        self.assertIs(logged_exc, error)
        self.assertEqual(handler.records[0].levelno, logging.ERROR)

        # Error category and the applicable zero-based offset (CRC field start).
        self.assertEqual(error.category, 'checksum')
        self.assertEqual(error.offset, len(ring) - 4)
        self.assertEqual(tuple(error.ids), ())

        # It is still the failed instance's error and the slot is terminated.
        self.assertIs(failed_slot.error, error)
        with self.assertRaisesRegex(WireError, 'decoder_terminated'):
            failed_slot.feed(b'')

        # While the failed instance keeps its error, immediately resize the
        # SAME bytearray to the other package and feed a different instance.
        buffer[:] = other  # bytearray length changes 32 -> 35 in place
        self.assertIsInstance(buffer, bytearray)
        self.assertEqual(len(buffer), len(other))
        self.assertEqual(bytes(buffer), other)
        other_slot.feed(buffer)
        delivered = other_slot.finish()
        self.assertEqual(parts(delivered), TETRA)

        # The failed slot's state was not touched by reuse on the other slot.
        self.assertIs(failed_slot.error, error)

        # reset() reopens the terminated slot; the original cyclopropane then
        # decodes correctly, and the graph already delivered elsewhere survives.
        failed_slot.reset()
        self.assertIsNone(failed_slot.error)
        failed_slot.feed(ring)
        self.assertEqual(parts(failed_slot.finish()), RING)
        self.assertEqual(parts(delivered), TETRA)

    def test_overwrite_buffer_right_after_fragment_feed(self):
        ring, other = RING_WIRE, TETRA_WIRE
        buffer = bytearray(max(len(ring), len(other)))
        slot_a, slot_b = Decoder(), Decoder()

        # Deliver a 17-byte fragment of the ring: 16 header bytes plus the
        # first payload byte (the one-byte atom id), leaving a record partial.
        buffer[:len(ring)] = ring
        cut = 17
        slot_a.feed(memoryview(buffer)[:cut])

        # Immediately overwrite and resize the shared buffer for another stream.
        buffer[:len(other)] = other
        slot_b.feed(memoryview(buffer)[:20])

        # Continue each receipt from the independently prepared canonical bytes.
        # A decoder that retained the caller's view would parse overwritten
        # content and fail or return a different graph here.
        slot_a.feed(ring[cut:])
        self.assertEqual(parts(slot_a.finish()), RING)
        slot_b.feed(other[20:])
        self.assertEqual(parts(slot_b.finish()), TETRA)

    def test_empty_fragments_and_byte_at_a_time_interleaving(self):
        a, b = Decoder(), Decoder()
        for index, pair in enumerate(itertools.zip_longest(RING_WIRE, TETRA_WIRE)):
            ra, tb = pair
            a.feed(b'')
            b.feed(b'')
            if ra is not None:
                a.feed(bytes((ra,)))
            if tb is not None:
                b.feed(bytes((tb,)))
            if index == 10:
                a.feed(b'')  # empty fragment in the middle must be a no-op
        self.assertEqual(parts(a.finish()), RING)
        self.assertEqual(parts(b.finish()), TETRA)


class BadPackageIsolationTests(unittest.TestCase):
    def check_rejection(self, wire, category, offset=None, ids=(), *,
                        byte_by_byte=False, finish_only=False, call_index=None):
        decoder = Decoder()
        error = None
        if byte_by_byte:
            raised_at = None
            for index, byte in enumerate(wire):
                try:
                    decoder.feed(bytes((byte,)))
                except WireError as raised:
                    error = raised
                    raised_at = index
                    break
            self.assertIsNotNone(error, 'expected a feed-time rejection')
            if call_index is not None:
                self.assertEqual(raised_at, call_index)
            self.assertIs(decoder.error, error)
        else:
            with self.assertRaises(WireError) as caught:
                decoder.feed(wire)
                if finish_only:
                    decoder.finish()
                else:
                    # Most malformed payloads raise inside feed; finish is
                    # still safe to call and must surface the same failure.
                    try:
                        decoder.finish()
                    except WireError:
                        raise
            error = caught.exception
        self.assertEqual(error.category, category, error)
        if offset is not None:
            self.assertEqual(error.offset, offset, error)
        self.assertEqual(tuple(error.ids), tuple(ids), error)
        with self.assertRaisesRegex(WireError, 'decoder_terminated'):
            decoder.feed(b'')
        decoder.reset()
        self.assertIsNone(decoder.error)
        return decoder

    def test_truncation_rejected_at_finish_with_end_offset(self):
        # One CRC byte missing: 31 bytes fed, waiting for the final CRC byte.
        self.check_rejection(RING_WIRE[:-1], 'truncated', offset=31, finish_only=True)
        # Cut inside the payload: the truncation offset is the byte count fed.
        self.check_rejection(RING_WIRE[:20], 'truncated', offset=20, finish_only=True)
        # Byte-at-a-time delivery of the prefix still fails only at finish.
        decoder = Decoder()
        for byte in RING_WIRE[:-1]:
            decoder.feed(bytes((byte,)))
        with self.assertRaises(WireError) as caught:
            decoder.finish()
        self.assertEqual(caught.exception.category, 'truncated')
        self.assertEqual(caught.exception.offset, 31)

    def test_trailing_bytes_rejected_on_the_extra_call(self):
        self.check_rejection(RING_WIRE + b'x', 'trailing_bytes', offset=len(RING_WIRE))
        self.check_rejection(RING_WIRE + b'x', 'trailing_bytes',
                             offset=len(RING_WIRE), byte_by_byte=True,
                             call_index=len(RING_WIRE))

    def test_non_minimal_and_overflow_varints(self):
        # 81 00 encodes 1 with a redundant terminating zero group.
        wire = make_wire(bytes.fromhex('81000600'), 1, 0)
        self.check_rejection(wire, 'varint', offset=16)
        self.check_rejection(wire, 'varint', offset=16, byte_by_byte=True, call_index=17)
        # Five continuation bytes with no terminator.
        wire5 = make_wire(bytes.fromhex('80808080800600'), 1, 0)
        self.check_rejection(wire5, 'varint', offset=16, byte_by_byte=True, call_index=20)
        # 0xffffffff-style overflow of the u32 ULEB budget is a varint error,
        # raised on the fifth varint byte (wire index 20).
        overflow = make_wire(bytes.fromhex('ffffffff1f0600'), 1, 0)
        self.check_rejection(overflow, 'varint', offset=16, byte_by_byte=True, call_index=20)

    def test_flipped_crc_byte_is_checksum_at_crc_offset(self):
        bad = RING_WIRE[:-1] + bytes((RING_WIRE[-1] ^ 1,))
        self.check_rejection(bad, 'checksum', offset=len(RING_WIRE) - 4)
        self.check_rejection(bad, 'checksum', offset=len(RING_WIRE) - 4,
                             byte_by_byte=True, call_index=len(RING_WIRE) - 1)

    def test_crc_valid_but_semantic_and_canonical_failures(self):
        # CRC is correct (make_wire computes it): H bonded with order 2
        # exceeds hydrogen valence 1 -> valence error carrying the atom id.
        valence = make_wire(bytes.fromhex('010101020620'), 2, 1)
        self.check_rejection(valence, 'valence', ids=(1,), finish_only=True)
        # CRC valid, stereo record references a plain order-1 bond as C=C.
        bad_stereo = make_wire(bytes.fromhex('010601020610000101'), 2, 1, 1)
        self.check_rejection(bad_stereo, 'stereo', ids=(1, 2), finish_only=True)
        # Wire preorder starts with id 2 then child id 1; canonical forest
        # must root at the smallest id -> noncanonical_forest at header offset.
        noncanonical = make_wire(bytes.fromhex('020601010610'), 2, 1)
        self.check_rejection(noncanonical, 'noncanonical_forest', offset=16, finish_only=True)
        noncanonical2 = make_wire(
            bytes.fromhex('010601030611020610000201'), 3, 3)
        self.check_rejection(noncanonical2, 'noncanonical_forest', offset=16, finish_only=True)
        # Reserved charge encoding (high attribute bits == 3) with associated id.
        bad_charge = make_wire(bytes.fromhex('01c600'), 1, 0)
        self.check_rejection(bad_charge, 'atom_attribute', offset=17, ids=(1,))
        # Reserved tetrahedral code 3 in the control byte.
        bad_tetra = make_wire(bytes.fromhex('0106c0'), 1, 0)
        self.check_rejection(bad_tetra, 'atom_control', offset=18, ids=(1,))

    def test_failure_isolation_across_slots_and_reuse(self):
        good_ring = Decoder()
        good_ring.feed(RING_WIRE)
        ring_graph = good_ring.finish()
        self.assertEqual(parts(ring_graph), RING)

        bad = Decoder()
        bad.feed(RING_WIRE[:-1])
        with self.assertRaises(WireError):
            bad.feed(bytes((RING_WIRE[-1] ^ 1,)))
        self.assertEqual(bad.error.category, 'checksum')

        good_tetra = Decoder()
        good_tetra.feed(TETRA_WIRE)
        tetra_graph = good_tetra.finish()
        self.assertEqual(parts(tetra_graph), TETRA)

        # The first delivered graph survives a neighbouring channel's failure.
        self.assertEqual(parts(ring_graph), RING)
        # Reuse the failed slot after reset with the original ring package;
        # earlier deliveries remain available and equal to the oracle rows.
        bad.reset()
        bad.feed(RING_WIRE)
        reused = bad.finish()
        self.assertEqual(parts(reused), RING)
        self.assertEqual(parts(ring_graph), RING)
        self.assertEqual(parts(tetra_graph), TETRA)
        # Renumbering an already delivered graph still works after reuse.
        mapping = {1: 101, 2: 102, 3: 103}
        self.assertEqual(parts(renumber(ring_graph, mapping)),
                         relabel(*RING, mapping))


class Seed43127BatchRegression(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.packs, cls.wires, cls.expected, cls.wire_sha, cls.fixture_sha = mr.prepare()

    def test_fixture_scale_and_deterministic_bytes(self):
        self.assertEqual(len(self.packs), 16)
        for rows, mapping, _anchor in self.packs:
            atoms, bonds, marks = rows
            self.assertEqual((len(atoms), len(bonds), len(marks)), (448, 384, 32))
            self.assertEqual(len(mapping), 448)
        self.assertEqual(len(self.wire_sha), 64)
        self.assertEqual(len(self.fixture_sha), 64)

    def test_all_64_slots_verified_item_by_item(self):
        batch = mr.run_batch(self.packs, self.wires, self.expected, slots=64)
        self.assertEqual(len(batch['evidence']), 64)
        self.assertEqual(len(batch['rejections']), 32)
        for record in batch['evidence']:
            self.assertEqual(record['atoms'], 448)
            self.assertEqual(record['bonds'], 384)
            self.assertEqual(record['double_marks'], 32)
            # Each baseline pack has exactly 32 explicitly tetra-labelled C atoms
            # (the 32 quaternary-ish centers generated by the fixture).
            self.assertEqual(record['tetra_marks'], 32)
            self.assertIn(record['mode'], ('complete', 'flipped-then-retry'))
        for rejection in batch['rejections']:
            self.assertEqual(rejection['category'], 'checksum')
            self.assertEqual(rejection['offset'],
                             len(self.wires[rejection['pack']]) - 4)
            self.assertEqual(rejection['slot'] % 2, 1)
        # Slot-to-pack cycling: slot s uses pack s % 16.
        self.assertEqual([e['pack'] for e in batch['evidence']],
                         [slot % 16 for slot in range(64)])

    def test_traced_peak_stays_in_compact_regime(self):
        import gc
        gc.collect()
        tracemalloc.start(1)
        try:
            batch = mr.run_batch(self.packs, self.wires, self.expected, slots=64)
            _current, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertEqual(len(batch['evidence']), 64)
        # The formal gate (tools/compare_memory.py) requires <= 35% of the
        # frozen max (~12.4 MiB); this loose ceiling guards against accidental
        # re-materialization of per-slot Python row state.
        self.assertLess(peak, 6 * 1024 * 1024,
                        f'64-slot tracemalloc peak {peak} bytes exceeded compact ceiling')


class MemoryHarnessCliTests(unittest.TestCase):
    def test_harness_emits_verified_round_json(self):
        command = [sys.executable, '-B', str(ROOT / 'tools' / 'memory_receiver.py'),
                   '--slots', '8']
        result = subprocess.run(command, cwd=str(ROOT), capture_output=True, timeout=180)
        self.assertEqual(result.returncode, 0, result.stderr.decode(errors='replace'))
        lines = result.stdout.decode(errors='replace').splitlines()
        report = json.loads(lines[-1])
        self.assertEqual(report['kind'], 'smw-receiver-round-v1')
        self.assertEqual(report['slots'], 8)
        self.assertEqual(report['checked'], 8)
        self.assertEqual(len(report['rejections']), 4)
        self.assertGreater(report['peak_bytes'], 0)
        self.assertEqual(len(report['evidence']), 8)


if __name__ == '__main__':
    unittest.main()
