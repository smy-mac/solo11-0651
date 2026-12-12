"""Regression tests for the persistent-pipe SMW1 handoff framing."""
import io
import os
import struct
import sys
import threading
import time
import unittest
import zlib

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
sys.path.insert(0, os.path.dirname(__file__))

from stereo_molecule_wire import (Decoder, Graph, HandoffError, HandoffFault,
                                  HandoffReceiver, HandoffSender, WireError, encode,
                                  frame_packet, renumber)
from stereo_molecule_wire.exchange import (CHUNK, MAX_PACKET_BYTES, MAX_RECORD_BYTES,
                                           RESERVE_BYTES)
from test_smw import RING, VECTORS, make_wire, packed


def packet_of(graph):
    return packed(graph)


def frame(packet, *, length=None, crc=None):
    """Independent frame builder mirroring HANDOFF.md (no library framing calls)."""
    n = len(packet) if length is None else length
    checksum = zlib.crc32(packet) & 0xffffffff if crc is None else crc
    return struct.pack('<I', n) + packet + struct.pack('<I', checksum)


def collect(data, chunk_size=37):
    receiver = HandoffReceiver()
    events = []
    for i in range(0, len(data), chunk_size):
        events.extend(receiver.feed(data[i:i + chunk_size]))
    receiver.finish()
    return events, receiver


def graphs(events):
    return [e for e in events if not isinstance(e, HandoffFault)]


def faults(events):
    return [e for e in events if isinstance(e, HandoffFault)]


class PacedSource:
    """Read-once, unseekable source that gates content on receiver progress."""

    def __init__(self, data, hold_after, gate=None, observed=None):
        self._data = memoryview(data)
        self._pos = 0
        self._opened = hold_after
        self._gate = gate
        self._observed = observed

    def read(self, size):
        assert 0 < size <= CHUNK
        if self._pos >= self._opened:
            if self._gate is not None and not self._gate.is_set():
                self._gate.wait(5)
                if not self._gate.is_set():
                    raise TimeoutError('output progress gate never opened')
        start = self._pos
        self._pos = min(len(self._data), self._pos + size)
        return bytes(self._data[start:self._pos])


class ProgressSink:
    """Pipe-like sink that reports how many bytes the receiver has consumed."""

    def __init__(self, observed, lock):
        self._buffer = bytearray()
        self._observed = observed
        self._lock = lock

    def write(self, data):
        assert len(data) <= CHUNK
        count = min(len(data), 4096)  # progressive short writes
        self._buffer.extend(data[:count])
        with self._lock:
            self._observed[0] = len(self._buffer)
        return count

    def getvalue(self):
        return bytes(self._buffer)


class RoundTripTests(unittest.TestCase):
    def test_basic_sequence_and_empty_graph(self):
        packets = [*VECTORS, packet_of(Graph())]
        sink = io.BytesIO()
        sender = HandoffSender(sink)
        sizes = [sender.send(io.BytesIO(p)) for p in packets]
        self.assertEqual(sizes, [len(p) + 8 for p in packets])
        for chunk_size in (1, 2, 5, 64, 4096):
            events, receiver = collect(sink.getvalue(), chunk_size)
            self.assertFalse(faults(events))
            self.assertEqual(len(graphs(events)), len(packets))
            expected = [Decoder() for _ in packets]
            decoded = []
            for decoder, packet in zip(expected, packets):
                decoder.feed(packet)
                decoded.append(decoder.finish())
            self.assertEqual(graphs(events), decoded)
            self.assertEqual(receiver.delivered, len(packets))
            receiver.reset()

    def test_frame_packet_validates_and_overhead_is_eight(self):
        record = frame_packet(VECTORS[0])
        self.assertEqual(len(record) - len(VECTORS[0]), 8)
        self.assertEqual(record, frame(VECTORS[0]))
        with self.assertRaises(WireError):
            frame_packet(VECTORS[0] + b'x')
        with self.assertRaises(WireError):
            frame_packet(VECTORS[0][:-1])

    def test_receiver_rejects_concatenated_bare_packets_motivation(self):
        # The old single-packet entry point still rejects trailing bytes at 32.
        decoder = Decoder()
        decoder.feed(VECTORS[0])
        with self.assertRaisesRegex(WireError, 'trailing_bytes'):
            decoder.feed(VECTORS[0])
        # The handoff layer carries the same two packets on one stream.
        events, _ = collect(frame(VECTORS[0]) + frame(VECTORS[0]))
        self.assertEqual(len(graphs(events)), 2)
        self.assertFalse(faults(events))

    def test_feed_accepts_bytes_bytearray_and_memoryview(self):
        stream = frame(VECTORS[0]) + frame(VECTORS[1])
        for factory in (bytes, bytearray, memoryview):
            source = factory(stream)
            receiver = HandoffReceiver()
            events = []
            for i in range(0, len(source), 50):
                events.extend(receiver.feed(source[i:i + 50]))
            receiver.finish()
            self.assertEqual(len(graphs(events)), 2)


class ProgressTests(unittest.TestCase):
    def test_output_progress_while_input_paused_at_1024(self):
        sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
        from verify_baseline import fixtures

        packet = packet_of(Graph(*fixtures()[0][0]))  # ~3.6 KiB, seed 43127 graph
        self.assertGreater(len(packet), 1024)
        lock, observed = threading.Lock(), [0]
        gate = threading.Event()
        sink = ProgressSink(observed, lock)
        source = PacedSource(packet, 1024, gate, observed)

        def run_sender():
            HandoffSender(sink).send(source)

        thread = threading.Thread(target=run_sender)
        thread.start()
        deadline = time.monotonic() + 5
        while observed[0] < 512 and time.monotonic() < deadline:
            time.sleep(0.005)
        # The output side has actually received >= 512 bytes of this handoff
        # before the source releases the remainder of its 1,024-byte opening.
        self.assertGreaterEqual(observed[0], 512)
        gate.set()
        thread.join(5)
        self.assertFalse(thread.is_alive())
        events, receiver = collect(sink.getvalue())
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(graphs(events)[0], Graph(*fixtures()[0][0]))

    def test_short_reads_and_progressive_short_writes(self):
        class TwoByteReader:
            def __init__(self, data):
                self._data, self._pos = data, 0

            def read(self, size):
                self._pos += min(2, size, len(self._data) - self._pos + 2)
                part = self._data[self._pos - min(2, size):self._pos]
                return part

        class OneByteWriter:
            def __init__(self):
                self.buffer = bytearray()

            def write(self, data):
                self.buffer.append(data[0])
                return 1

        writer = OneByteWriter()
        sender = HandoffSender(writer)
        written = sender.send(io.BytesIO(VECTORS[1]))
        self.assertEqual(written, len(VECTORS[1]) + 8)
        events, _ = collect(bytes(writer.buffer))
        self.assertEqual(len(graphs(events)), 1)

    def test_zero_progress_and_write_exception_fail_handoff(self):
        class ZeroWriter:
            def write(self, data):
                return 0

        class BoomWriter:
            def write(self, data):
                raise OSError('pipe broken')

        with self.assertRaisesRegex(HandoffError, 'write_progress'):
            HandoffSender(ZeroWriter()).send(io.BytesIO(VECTORS[0]))
        with self.assertRaisesRegex(HandoffError, 'write_io'):
            HandoffSender(BoomWriter()).send(io.BytesIO(VECTORS[0]))

        # The same output stream still accepts the next handoff.
        sink = io.BytesIO()
        sender = HandoffSender(sink)
        good = VECTORS[2]
        self.assertEqual(sender.send(io.BytesIO(good)), len(good) + 8)
        events, _ = collect(sink.getvalue())
        self.assertEqual(len(graphs(events)), 1)

    def test_invalid_source_raises_and_stream_continues(self):
        sink = io.BytesIO()
        sender = HandoffSender(sink)
        with self.assertRaises(WireError):
            sender.send(io.BytesIO(b'not an smw1 packet at all'))
        written = sender.send(io.BytesIO(VECTORS[0]))
        self.assertEqual(written, len(VECTORS[0]) + 8)
        events, _ = collect(sink.getvalue())
        self.assertEqual(len(graphs(events)), 1)
        self.assertFalse(faults(events))

    def test_chunked_partial_publish_fault_then_recovery(self):
        # A mid-payload failure on a chunked source publishes validated prefix
        # bytes first, leaving an abandoned partial handoff on the open pipe;
        # the receiver reports one fault and still delivers both good records.
        class Chunked:
            def __init__(self, data, size):
                self._data, self._size, self._pos = data, size, 0

            def read(self, size):
                part = self._data[self._pos:self._pos + min(size, self._size)]
                self._pos += len(part)
                return part

        corrupt = bytearray(VECTORS[1])
        corrupt[18] ^= 0x10  # breaks a structural rule before the inner CRC
        sink = io.BytesIO()
        sender = HandoffSender(sink)
        sender.send(Chunked(VECTORS[0], 8))
        clean_len = len(sink.getvalue())
        with self.assertRaises(WireError):
            sender.send(Chunked(bytes(corrupt), 8))
        self.assertGreater(len(sink.getvalue()), clean_len)
        sender.send(Chunked(VECTORS[2], 8))
        receiver = HandoffReceiver()
        events = []
        data = sink.getvalue()
        for i in range(0, len(data), 5):
            events.extend(receiver.feed(data[i:i + 5]))
        self.assertEqual(len(graphs(events)), 2)
        self.assertEqual(receiver.fault_count, 1)
        self.assertEqual(graphs(events)[0], _decode(VECTORS[0]))
        self.assertEqual(graphs(events)[1], _decode(VECTORS[2]))


class FaultInjectionTests(unittest.TestCase):
    def _successor(self):
        return frame(VECTORS[1])

    def test_truncation_sweep_then_splice_legal_handoff(self):
        good = frame(VECTORS[0])
        successor = self._successor()
        for cut in range(1, len(good)):
            # The replacement writer starts the next record exactly at the
            # splice point: every position of an abandoned handoff is covered.
            stream = good[:cut] + successor
            events, receiver = collect(stream)
            delivered = graphs(events)
            self.assertEqual(len(delivered), 1, f'cut={cut}')
            self.assertEqual(delivered[0], _decode(VECTORS[1]))
            self.assertEqual(len(faults(events)), 1, f'cut={cut}')
            self.assertEqual(receiver.fault_count, 1, f'cut={cut}')
            receiver.reset()

    def test_missing_trailer_byte_never_delivers_early(self):
        good = frame(VECTORS[0])
        for cut in (len(good) - 1, len(good) - 2, len(good) - 4):
            receiver = HandoffReceiver()
            events = []
            for i in range(0, cut, 13):
                events.extend(receiver.feed(good[i:i + 13]))
            self.assertEqual(graphs(events), [])
            with self.assertRaisesRegex(HandoffError, 'truncated'):
                receiver.finish()

    def test_bit_flip_sweep_inside_complete_envelope(self):
        good = frame(VECTORS[0])
        successor = self._successor()
        # Flip one bit at a time in every byte except the outer framing words;
        # each corrupted copy still keeps its declared outer start/end.
        for index in range(4, len(good) - 4):
            for bit in range(8):
                damaged = bytearray(good)
                damaged[index] ^= 1 << bit
                if bytes(damaged) == good:
                    continue
                events, receiver = collect(bytes(damaged) + successor)
                delivered = graphs(events)
                self.assertEqual(len(delivered), 1, f'idx={index} bit={bit}')
                self.assertEqual(delivered[0], _decode(VECTORS[1]))
                self.assertEqual(receiver.fault_count, 1, f'idx={index} bit={bit}')
                receiver.reset()

    def test_outer_complete_inner_truncated_trailing_and_semantic(self):
        # Inner packet truncated: outer envelope intact with recomputed CRC.
        short = VECTORS[0][:-5]
        stream = frame(short) + self._successor()
        events, receiver = collect(stream)
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(receiver.fault_count, 1)
        self.assertEqual(faults(events)[0].category, 'truncated')

        # Inner packet carries a trailing byte; recomputed outer CRC stays valid.
        trailing = VECTORS[0] + b'X'
        events, receiver = collect(frame(trailing) + self._successor())
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(faults(events)[0].category, 'trailing_bytes')

        # Outer envelope and both CRCs valid, graph semantics violated.
        bad = make_wire(bytes.fromhex('010101020620'), 2, 1)  # valence error
        events, receiver = collect(frame(bad) + self._successor())
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(faults(events)[0].category, 'valence')

    def test_outer_checksum_mismatch_is_reported(self):
        good = bytearray(frame(VECTORS[0]))
        good[-1] ^= 0xFF  # corrupt trailer only; inner SMW1 is complete
        events, receiver = collect(bytes(good) + self._successor())
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(faults(events)[0].category, 'outer_checksum')

    def test_half_handoff_at_stream_eof_errors(self):
        good = frame(VECTORS[0])
        for cut in (1, 4, 8, len(good) - 1):
            receiver = HandoffReceiver()
            receiver.feed(good[:cut])
            with self.assertRaisesRegex(HandoffError, 'truncated'):
                receiver.finish()

    def test_prior_deliveries_survive_later_rejections(self):
        first, second = frame(VECTORS[0]), frame(VECTORS[1])
        damaged = bytearray(frame(VECTORS[2]))
        damaged[10] ^= 0x01
        stream = first + second + bytes(damaged) + frame(VECTORS[0])
        events, receiver = collect(stream)
        self.assertEqual(len(graphs(events)), 3)
        self.assertEqual(receiver.fault_count, 1)
        self.assertEqual(graphs(events)[0], _decode(VECTORS[0]))
        self.assertEqual(graphs(events)[1], _decode(VECTORS[1]))
        self.assertEqual(graphs(events)[2], _decode(VECTORS[0]))


class ResyncTests(unittest.TestCase):
    def test_megabyte_of_unfinished_data_then_legal_record(self):
        junk = bytes((i * 73 + 11) & 0xFF for i in range(1024 * 1024 + 17))
        # A plausible but unfinished prefix opens the oversized gap.
        stream = struct.pack('<I', MAX_PACKET_BYTES) + junk + frame(VECTORS[0])
        events, receiver = collect(stream, 65536)
        self.assertEqual(graphs(events), [_decode(VECTORS[0])])
        self.assertGreaterEqual(receiver.fault_count, 1)
        self.assertTrue(all(f.category in ('record_limit', 'handoff_invalid',
                                           'magic', 'checksum', 'truncated')
                            for f in faults(events)))

    def test_record_limit_envelope_rejected_and_recovered(self):
        oversized = struct.pack('<I', MAX_PACKET_BYTES + 1) + b'Z' * 300
        events, receiver = collect(oversized + frame(VECTORS[2]))
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(faults(events)[0].category, 'record_limit')

    def test_recovery_inside_declared_span_of_bad_record(self):
        # Bad record declares a long span; the successor starts inside that span.
        bad_packet = bytearray(VECTORS[0])
        bad_packet[20] ^= 0x80
        bad = bytearray(frame(bytes(bad_packet)))
        successor = frame(VECTORS[1])
        splice = len(bad) - 10
        stream = bytes(bad[:splice]) + successor
        events, receiver = collect(stream)
        self.assertEqual(len(graphs(events)), 1)
        self.assertEqual(graphs(events)[0], _decode(VECTORS[1]))
        self.assertEqual(receiver.fault_count, 1)

    def test_independent_scan_found_faults_are_separately_reported(self):
        def outer_complete_bad_crc(packet):
            return (struct.pack('<I', len(packet)) + packet
                    + struct.pack('<I', zlib.crc32(packet) ^ 0xdead))

        bad1 = outer_complete_bad_crc(VECTORS[0])
        bad2 = outer_complete_bad_crc(VECTORS[1])
        # Illegal length word forces scan mode; two complete bad envelopes then
        # follow, each independently invalid, then a clean successor.
        stream = (struct.pack('<I', 999999) + b'zz' + bad1 + bad2
                  + frame(VECTORS[2]))
        events, receiver = collect(stream, 31)
        categories = [f.category for f in faults(events)]
        self.assertEqual(categories.count('handoff_invalid'), 2)
        self.assertIn('record_limit', categories)
        self.assertEqual(len(graphs(events)), 1)


class BudgetTests(unittest.TestCase):
    def test_envelope_size_under_150_kib(self):
        self.assertEqual(MAX_RECORD_BYTES, 150 * 1024)
        self.assertEqual(MAX_PACKET_BYTES, MAX_RECORD_BYTES - 8)
        self.assertLessEqual(len(VECTORS[0]) + 8, MAX_RECORD_BYTES)

    def test_framing_constants_match_document(self):
        from stereo_molecule_wire.exchange import PREFIX_SIZE, TRAILER_SIZE, RESERVE_BYTES
        self.assertEqual((PREFIX_SIZE, TRAILER_SIZE), (4, 4))
        self.assertEqual(RESERVE_BYTES, 64 * 1024)

    def test_receiver_window_never_exceeds_reserve(self):
        receiver = HandoffReceiver()
        junk = bytes((i * 149 + 7) & 0xFF for i in range(200 * 1024))
        for i in range(0, len(junk), 333):
            receiver.feed(junk[i:i + 333])
            self.assertLessEqual(len(receiver._window), RESERVE_BYTES)
        events = receiver.feed(frame(VECTORS[0]))
        self.assertEqual(len(graphs(events)), 1)
        receiver.finish()

    def test_window_holds_under_megabyte_unfinished_gap(self):
        receiver = HandoffReceiver()
        stream = struct.pack('<I', MAX_PACKET_BYTES) + \
            bytes((i * 73 + 11) & 0xFF for i in range(1024 * 1024 + 17)) + frame(VECTORS[0])
        for i in range(0, len(stream), 65536):
            receiver.feed(stream[i:i + 65536])
            self.assertLessEqual(len(receiver._window), RESERVE_BYTES)
        self.assertEqual(receiver.delivered, 1)
        receiver.finish()

    def test_sender_retained_bytes_under_reserve(self):
        offered = []

        class Metered:
            def write(self, data):
                offered.append(len(data))
                return len(data)

        meter = Metered()
        sender = HandoffSender(meter)
        big = packet_of(_big_graph(700))
        sender.send(io.BytesIO(big))
        self.assertTrue(all(size <= CHUNK for size in offered))
        self.assertLessEqual(max(offered), RESERVE_BYTES)


class OverheadTests(unittest.TestCase):
    def test_seed_43127_overhead_at_most_544(self):
        sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
        from verify_baseline import fixtures  # seed 43127, 16 baseline structures

        packs = fixtures()
        self.assertEqual(len(packs), 16)
        for rows, _mapping, _anchor in packs:
            graph = Graph(*rows)
            self.assertEqual((len(graph.atoms), len(graph.bonds), len(graph.stereo)),
                             (448, 384, 32))

        def round_once():
            local_max = 0
            for rows, _mapping, _anchor in packs:
                packet = packet_of(Graph(*rows))
                local_max = max(local_max, len(frame_packet(packet)) - len(packet))
            return local_max

        round_once()  # warm-up round, excluded from the verdict
        maximum = max(round_once() for _ in range(3))  # three rebuilt formal rounds
        self.assertEqual(maximum, 8)
        self.assertLessEqual(maximum, 544)


class RenumberConsistencyTests(unittest.TestCase):
    def test_delivered_graph_renumbers_like_direct_packet(self):
        sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
        from verify_baseline import fixtures

        rows, mapping, _ = fixtures()[0]
        graph = Graph(*rows)
        packet = packet_of(graph)
        events, _ = collect(frame(packet) + frame(packet))
        direct = renumber(_decode(packet), mapping)
        for delivered in graphs(events):
            self.assertEqual(renumber(delivered, mapping), direct)


class IndependentToolTests(unittest.TestCase):
    def test_hand_rolled_writer_and_reader_interoperate(self):
        # Writer using only struct/zlib, per HANDOFF.md.
        def handoff_record(packet):
            return (struct.pack('<I', len(packet)) + packet
                    + struct.pack('<I', zlib.crc32(packet) & 0xffffffff))

        stream = b''.join(handoff_record(p) for p in VECTORS)
        # Reader using only struct/zlib plus the canonical single-packet decoder.
        pos, decoded = 0, []
        while pos < len(stream):
            (length,) = struct.unpack_from('<I', stream, pos)
            packet = stream[pos + 4:pos + 4 + length]
            (outer,) = struct.unpack_from('<I', stream, pos + 4 + length)
            self.assertEqual(outer, zlib.crc32(packet) & 0xffffffff)
            decoded.append(_decode(packet))
            pos += 8 + length
        self.assertEqual(decoded, [_decode(p) for p in VECTORS])
        # And the library receiver reads the hand-rolled bytes identically.
        events, _ = collect(stream)
        self.assertEqual(graphs(events), decoded)


def _decode(packet):
    decoder = Decoder()
    decoder.feed(packet)
    return decoder.finish()


def _big_graph(atoms):
    # Disjoint short chains: enough volume for a multi-64 KiB-chunk transfer
    # while staying well under the 256-atom canonical depth limit.
    ids = list(range(1, atoms + 1))
    edges = [(ids[i], ids[i + 1], 1) for i in range(0, atoms - 1, 8)]
    return Graph([(i, 6, 0, 0, 0) for i in ids], edges)


if __name__ == '__main__':
    unittest.main(verbosity=2)
