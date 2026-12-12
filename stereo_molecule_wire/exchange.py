"""Persistent-pipe handoff framing for consecutive SMW1 structures.

A single unclosed byte pipe carries a sequence of independent handoffs.  The
framing (SMW1 handoff framing, version 1) is::

    handoff-stream := record*
    record         := u32le(length) || packet[length] || u32le(crc32)
    packet         := one complete canonical SMW1 packet: 16-byte header,
                      payload, 4-byte SMW1 CRC (20 <= length <= 153592)

The trailing CRC32 is ``zlib.crc32(packet, 0)``.  All multi-byte integers are
little-endian.  There is no record terminator: every boundary is derived from
the declared length, so a writer that exits in the middle of a structure can be
replaced by another writer that starts the next record directly, while the
reader process stays attached to the same pipe.

Guarantees and limits:

* A record occupies at most :data:`MAX_RECORD_BYTES` (150 KiB) of pipe bytes.
* Every read and write request is at most :data:`CHUNK` (64 KiB).  Short reads
  and progressive short writes are accepted; a zero-progress write or a write
  exception fails the current handoff and is reported to the caller.
* Beyond the structural state that SMW1 validation itself needs, each endpoint
  retains at most :data:`RESERVE_BYTES` (64 KiB) of handoff bytes, including
  internal copies and bytes waiting to be written.  Nothing is spooled to disk
  and finished handoffs leave no growing state behind.
* A structure is delivered only after both the outer integrity check and the
  full canonical SMW1 validation succeed; a failed record is reported and the
  receiver resynchronizes to the next well-formed record on the same stream.

The wire layout is deliberately trivial so independent tools can produce and
consume the same bytes with ``struct`` and ``zlib`` alone; see HANDOFF.md.
"""
import struct
import zlib

from .model import WireError
from .wire import CHUNK, CRC, HEADER, Decoder
PREFIX_SIZE = TRAILER_SIZE = 4
MAX_RECORD_BYTES = 150 * 1024
MAX_PACKET_BYTES = MAX_RECORD_BYTES - PREFIX_SIZE - TRAILER_SIZE
MIN_PACKET_BYTES = HEADER.size + CRC.size
# Exchange-layer retention cap.  The inner SMW1 Decoder keeps its own parsing
# state, which belongs to SMW1 semantic validation and is counted separately;
# this window only covers framing bytes needed for resynchronization.
RESERVE_BYTES = 64 * 1024
_ANCHOR = b'SMW1'


class HandoffError(OSError):
    """A handoff failed; the underlying stream remains usable for the next one."""

    def __init__(self, category, offset=None):
        self.category = category
        self.offset = offset
        detail = '' if offset is None else f' at byte {offset}'
        super().__init__(category + detail)


class HandoffFault:
    """A rejected record observed on a receive stream."""

    __slots__ = ('category', 'offset', 'record_offset', 'ids')

    def __init__(self, category, offset, record_offset=None, ids=()):
        self.category = category
        self.offset = offset
        self.record_offset = record_offset
        self.ids = tuple(ids)

    def __repr__(self):
        return (f'HandoffFault(category={self.category!r}, offset={self.offset}, '
                f'record_offset={self.record_offset}, ids={self.ids!r})')

    def __eq__(self, other):
        return (isinstance(other, HandoffFault) and self.category == other.category
                and self.offset == other.offset and self.record_offset == other.record_offset
                and self.ids == other.ids)


def frame_packet(packet):
    """Return the handoff record for one complete, valid SMW1 packet.

    The packet is validated through the canonical entry point, so library
    callers cannot emit a frame whose inner structure fails SMW1 rules.
    Independent tools re-implement the same three-part layout directly.
    """
    view = memoryview(packet).cast('B')
    decoder = Decoder()
    decoder.feed(view)
    decoder.finish()
    if not MIN_PACKET_BYTES <= len(view) <= MAX_PACKET_BYTES:
        raise HandoffError('record_limit')
    return b''.join((struct.pack('<I', len(view)), bytes(view),
                     struct.pack('<I', zlib.crc32(view) & 0xffffffff)))


def _crc32(value, start=0):
    return zlib.crc32(value, start) & 0xffffffff


class HandoffSender:
    """Stream one SMW1 structure per :meth:`send` call into one open sink.

    ``sink`` is a binary writer whose ``write`` request never exceeds 64 KiB
    and returns the number of bytes accepted.  Each source is read exactly
    once and need not be seekable.  Bytes are published as soon as they pass
    incremental SMW1 validation, so the receiver side makes progress while
    the source is still arriving.  Success is declared only after the source
    reaches EOF, the whole packet passes SMW1 validation and the outer
    trailer has been flushed.
    """

    def __init__(self, sink):
        self._sink = sink

    def _write(self, data, written):
        view = memoryview(data).cast('B')
        while view:
            offered = view[:CHUNK]
            try:
                count = self._sink.write(offered)
            except OSError as exc:
                raise HandoffError('write_io') from exc
            if type(count) is not int or not 0 < count <= len(offered):
                raise HandoffError('write_progress')
            view = view[count:]
            written += count
        return written

    def send(self, source):
        """Send one SMW1 packet read from ``source``; return pipe bytes written."""
        decoder = Decoder()
        buffer = bytearray()
        running_crc = 0
        total = None
        started = False
        written = 0
        while True:
            # Retention invariant: buffered packet bytes plus the not-yet-written
            # 4-byte length prefix stay within the 64 KiB reserve before start.
            limit = CHUNK if started else CHUNK - PREFIX_SIZE - len(buffer)
            chunk = source.read(max(1, limit))
            if chunk is None:
                chunk = b''
            if not isinstance(chunk, (bytes, bytearray, memoryview)):
                raise HandoffError('source_read')
            view = memoryview(chunk).cast('B')
            if not view:
                break
            # Validate before publishing: an invalid chunk raises the SMW1 error
            # to the caller.  Earlier validated chunks may already be in flight
            # as a deliberately abandoned partial handoff.
            decoder.feed(view)
            buffer.extend(view)
            running_crc = zlib.crc32(view, running_crc)
            if not started:
                if len(buffer) < HEADER.size:
                    continue
                length = int.from_bytes(buffer[8:12], 'little')
                total = HEADER.size + length + CRC.size
                if not MIN_PACKET_BYTES <= total <= MAX_PACKET_BYTES:
                    raise HandoffError('record_limit', 0)
                written = self._write(struct.pack('<I', total), written)
                started = True
            elif len(buffer) > total:
                raise WireError('trailing_bytes', total)
            written = self._write(buffer, written)
            buffer.clear()
        decoder.finish()
        if not started:
            raise WireError('truncated', len(buffer))
        written = self._write(struct.pack('<I', running_crc & 0xffffffff), written)
        return written


class HandoffReceiver:
    """Deliver complete structures from one persistent handoff stream.

    :meth:`feed` accepts arbitrary byte chunks and returns the events produced
    by those bytes, in arrival order: a validated :class:`~.Graph` or a
    :class:`HandoffFault` describing a rejected record.  Faults never terminate
    the session; the receiver scans forward to the next well-formed record.
    Call :meth:`finish` when the pipe reaches EOF to catch a half handoff.

    Modes:

    * ``prefix``  – waiting for the 4-byte length word of the next record;
    * ``record``  – streaming inner SMW1 bytes, then the 4-byte outer trailer;
    * ``scan``    – resynchronizing after a fault over a retained sliding window.

    Every legal envelope fits inside the 64 KiB retained window, so a candidate
    found during scanning is always verified as a complete envelope; nothing is
    spooled beyond the window and no record is delivered without full checks.
    """

    def __init__(self):
        self.reset()

    def reset(self):
        self._phase = 'active'
        self._mode = 'prefix'
        # Retained raw bytes; absolute stream offset of window[0] is _origin.
        self._window = bytearray()
        self._origin = 0
        self._idx = 0
        self._record_start = 0
        self._length = 0
        self._left = 0
        self._crc = 0
        self._graph = None
        self._inner_done = False
        self._decoder = None
        # Absolute stream offset that has not been ruled out as a record start.
        self._scan_floor = 0
        # Absolute [start, end) spans of records whose faults are already
        # reported, so resync re-discovery of the same envelope is deduplicated
        # while an independently corrupt record later in the stream still faults.
        self._fault_spans = []
        self.delivered = 0
        self.fault_count = 0

    # ------------------------------------------------------------- internals
    def _abs(self, rel):
        return self._origin + rel

    def _rel(self, absolute):
        return absolute - self._origin

    def _compact(self, cut=None):
        """Drop settled bytes, keeping every absolute index coherent."""
        if cut is None:
            cut = self._idx
        if not cut:
            return
        del self._window[:cut]
        self._origin += cut
        if cut == self._idx:
            self._idx = 0
        else:
            self._idx -= cut
        # Absolute indices (_scan_floor, fault spans) need no adjustment.
        self._fault_spans = [(start, end) for start, end in self._fault_spans
                             if end > self._origin]

    def _append(self, data):
        if self._mode == 'scan':
            # Keep every byte at or above the scan floor; only the prefix that
            # ordered scanning has already ruled out may be discarded.
            cut = min(self._idx, max(0, self._rel(self._scan_floor)))
        else:
            cut = self._idx
        self._compact(cut)
        self._window.extend(memoryview(data).cast('B'))

    def _fault(self, events, category, offset, record_offset=None, ids=()):
        fault = HandoffFault(category, offset, record_offset, ids)
        events.append(fault)
        self.fault_count += 1
        return fault

    def _enter_scan(self, events, category, detect_rel, ids=(), span=None):
        self._fault(events, category, self._abs(detect_rel), self._record_start, ids)
        self._decoder = None
        self._graph = None
        self._inner_done = False
        self._mode = 'scan'
        if span is None:
            span = (self._record_start, self._record_start + PREFIX_SIZE)
        self._fault_spans.append(span)
        # Ordered resync starts one byte after the failed record's own start:
        # a replacement writer may splice the next record so early that its
        # length word overlaps the abandoned record's prefix.  The scan loop
        # advances the floor itself once offsets are proven not to be records.
        self._scan_floor = self._record_start + 1
        # Retain every byte at or above the floor immediately; bytes the failed
        # streaming parse already consumed may contain the spliced successor.
        floor_rel = max(0, self._scan_floor - self._origin)
        self._compact(min(self._idx, floor_rel))
        self._idx = min(self._idx, floor_rel)

    def _verify_candidate(self, rel, length):
        """Full verification of a window-contained envelope."""
        packet_rel = rel + PREFIX_SIZE
        # Materialize an independent copy: a live memoryview over the window
        # would block the byte-array resizing performed by the next compaction.
        packet = bytes(self._window[packet_rel:packet_rel + length])
        if len(packet) != length:
            return None
        decoder = Decoder()
        try:
            decoder.feed(packet)
            graph = decoder.finish()
        except WireError:
            return False
        trailer_at = packet_rel + length
        (stored,) = struct.unpack('<I', self._window[trailer_at:trailer_at + TRAILER_SIZE])
        if stored != _crc32(packet):
            return False
        return graph

    # ------------------------------------------------------------------ feed
    def feed(self, data):
        if self._phase != 'active':
            raise HandoffError('receiver_terminated')
        events = []
        view = memoryview(data).cast('B')
        cursor = 0
        while cursor < len(view):
            room = RESERVE_BYTES - len(self._window)
            if room <= 0:
                # Only scan mode may discard, and only bytes already ruled out as
                # record starts (below the absolute floor); other modes consume.
                if self._mode != 'scan' or self._scan_floor <= self._origin:
                    raise HandoffError('receiver_buffer', self._origin)
                del self._window[0]
                self._origin += 1
                room = 1
            part = bytes(view[cursor:cursor + room])
            cursor += len(part)
            self._append(part)
            self._pump(events)
        return tuple(events)

    def _pump(self, events):
        while True:
            if self._mode == 'prefix':
                if not self._read_prefix(events):
                    return
            elif self._mode == 'record':
                if not self._read_record(events):
                    return
            elif not self._scan(events):
                return

    def _read_prefix(self, events):
        if len(self._window) - self._idx < PREFIX_SIZE:
            return False
        start_rel = self._idx
        self._record_start = self._abs(start_rel)
        (length,) = struct.unpack('<I', self._window[start_rel:start_rel + PREFIX_SIZE])
        self._idx += PREFIX_SIZE
        if not MIN_PACKET_BYTES <= length <= MAX_PACKET_BYTES:
            # An illegal length word is a fault by itself; resynchronize rather
            # than consume a declared (possibly huge) span blindly.
            self._enter_scan(events, 'record_limit', self._idx)
            return True
        self._length = length
        self._left = length
        self._crc = 0
        self._graph = None
        self._inner_done = False
        self._decoder = Decoder()
        self._mode = 'record'
        return True

    def _localize_inner_failure(self, events, segment, bulk_error, record_end_abs):
        """Replay a failed segment byte-wise to find the exact failing offset."""
        start_rel = self._idx
        decoder = Decoder()
        fail_rel, error = start_rel + len(segment), bulk_error
        for position in range(len(segment)):
            try:
                decoder.feed(segment[position:position + 1])
            except WireError as inner:
                fail_rel, error = start_rel + position, inner
                break
        self._decoder = decoder
        self._enter_scan(events, error.category, fail_rel, error.ids,
                         span=(self._record_start, record_end_abs))

    def _read_record(self, events):
        # Bulk inner feeding for the common valid path; a failed bulk feed is
        # retried byte-wise on a fresh decoder to pin the exact fault offset and
        # preserve the SMW1 error category, at a cost paid only by bad records.
        record_end_abs = self._record_start + PREFIX_SIZE + self._length + TRAILER_SIZE
        if not self._inner_done:
            if self._left and self._idx < len(self._window):
                end = min(len(self._window), self._idx + self._left)
                segment = bytes(self._window[self._idx:end])
                try:
                    self._decoder.feed(segment)
                except WireError as error:
                    self._localize_inner_failure(events, segment, error, record_end_abs)
                    return True
                self._crc = zlib.crc32(segment, self._crc)
                self._idx += len(segment)
                self._left -= len(segment)
            if self._left:
                return False
            try:
                self._graph = self._decoder.finish()
            except WireError as error:
                # The failure only manifests at the logical EOF of the packet;
                # the detection point is the byte just after the payload/CRC.
                self._enter_scan(events, error.category, self._idx, error.ids,
                                 span=(self._record_start, record_end_abs))
                return True
            # Retire the decoder before the trailer arrives so later bytes can
            # never touch a finished instance.
            self._decoder = None
            self._inner_done = True
        if len(self._window) - self._idx < TRAILER_SIZE:
            return False
        (stored,) = struct.unpack('<I', self._window[self._idx:self._idx + TRAILER_SIZE])
        record_end_rel = self._idx + TRAILER_SIZE
        if stored != (self._crc & 0xffffffff):
            self._enter_scan(events, 'outer_checksum', self._idx,
                             span=(self._record_start, record_end_abs))
            return True
        events.append(self._graph)
        self.delivered += 1
        self._idx = record_end_rel
        self._graph = None
        self._inner_done = False
        self._mode = 'prefix'
        return True

    def _scan(self, events):
        window = self._window
        while True:
            floor_rel = max(0, self._rel(self._scan_floor))
            # A record starts with u32 length immediately followed by SMW1 magic.
            magic_at = window.find(_ANCHOR, floor_rel)
            while magic_at >= 0 and self._abs(magic_at - PREFIX_SIZE) < self._scan_floor:
                magic_at = window.find(_ANCHOR, magic_at + 1)
            if magic_at < 0:
                # No anchor is reachable from the floor.  Bytes that cannot
                # participate in any future prefix (an anchor needs its 4-byte
                # word immediately before it) are settled, but the floor itself
                # is held so a partially buffered prefix can extend into an
                # anchor when more bytes arrive.
                settled = self._abs(len(window)) - PREFIX_SIZE - len(_ANCHOR) + 1
                if settled > self._scan_floor:
                    self._scan_floor = settled
                return False
            rel = magic_at - PREFIX_SIZE
            candidate_start = self._abs(rel)
            (length,) = struct.unpack('<I', window[rel:rel + PREFIX_SIZE])
            if not MIN_PACKET_BYTES <= length <= MAX_PACKET_BYTES:
                # This prefix cannot start a record; rule out exactly that start
                # so an overlapping valid prefix is examined on the next pass.
                self._scan_floor = candidate_start + 1
                continue
            end_rel = rel + PREFIX_SIZE + length + TRAILER_SIZE
            if end_rel > len(window):
                # Plausible envelope not fully buffered: hold the floor here
                # until more bytes arrive so no intervening start is skipped.
                self._scan_floor = candidate_start
                return False
            graph = self._verify_candidate(rel, length)
            if graph is None:
                self._scan_floor = candidate_start
                return False
            candidate_end = self._abs(end_rel)
            if graph is False:
                already_reported = any(
                    start <= candidate_start < end or start < candidate_end <= end
                    or (candidate_start <= start and candidate_end >= end)
                    for start, end in self._fault_spans)
                if not already_reported:
                    self._fault(events, 'handoff_invalid', candidate_start, candidate_start)
                    self._fault_spans.append((candidate_start, candidate_end))
                self._scan_floor = candidate_start + 1
                continue
            events.append(graph)
            self.delivered += 1
            self._idx = end_rel
            self._mode = 'prefix'
            return True

    def finish(self):
        """Mark the whole stream EOF.

        Raises :class:`HandoffError` if a partial handoff is still in flight;
        a clean stream with every record settled returns ``None``.
        """
        if self._phase != 'active':
            raise HandoffError('receiver_terminated')
        self._compact()
        if self._mode != 'prefix' or self._window:
            error = HandoffError('truncated', self._abs(len(self._window)))
            self._phase = 'failed'
            raise error
        self._phase = 'finished'
        return None
