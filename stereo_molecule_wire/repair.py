"""Explicit SMW1 bit-repair entry point.

The repair command is opt-in: the ordinary ``verify``/``decode`` paths keep applying the
strict original rules to every input.  This module implements the recovery contract for
media faults where the 16 byte header and the trailing CRC are intact and at most two
distinct payload bits flipped:

* an already valid wire is delivered byte-for-byte unchanged;
* otherwise every file at Hamming distance one or two *bits* from the input is considered;
* the CRC-32 linearity narrows the mask search to a handful of candidates;
* every surviving candidate is judged by the existing complete SMW1 decoder
  (CRC, framing, fields, graph semantics, stereo rules and canonical forest);
* exactly one valid candidate is published through the normal atomic target transaction;
* zero valid candidates and multiple valid candidates are distinct failures with distinct
  categories and exit codes;
* a target whose content or absence changed since the request started receiving the input
  raises ``repair_conflict`` inside the cooperative target lock, preserving the later
  delivery.

Candidate bytes live only in memory; the only disk staging is the normal publication
staging used for the single winning result.
"""
from __future__ import annotations

import argparse
import array
import os
import stat
import sys
import zlib
from bisect import bisect_left

from .cli_io import open_input
from .model import MAX_ATOMS, MAX_EDGES, WireError
from .publish import publish_bytes
from .wire import CHUNK, CRC, HEADER, MAX_PAYLOAD, Decoder

CATEGORY_AMBIGUOUS = 'repair_ambiguous'
CATEGORY_NO_CANDIDATE = 'repair_no_candidate'
CATEGORY_CONFLICT = 'repair_conflict'

EXIT_OK = 0
EXIT_FAILURE = 1
EXIT_AMBIGUOUS = 2
EXIT_NO_CANDIDATE = 3
EXIT_CONFLICT = 4


class RepairFailure(WireError):
    """Base class for repair-specific, caller-distinguishable outcomes."""

    exit_code = EXIT_FAILURE


class RepairAmbiguous(RepairFailure):
    """More than one one/two-bit neighbour passes the complete validation."""

    def __init__(self, valid_count=2):
        super().__init__(CATEGORY_AMBIGUOUS)
        self.exit_code = EXIT_AMBIGUOUS
        self.valid_count = valid_count


class RepairNoCandidate(RepairFailure):
    """No one/two-bit neighbour of the input passes complete SMW1 validation."""

    def __init__(self):
        super().__init__(CATEGORY_NO_CANDIDATE)
        self.exit_code = EXIT_NO_CANDIDATE


class RepairConflict(RepairFailure):
    """The target changed (content or absence) after repair started receiving."""

    def __init__(self):
        super().__init__(CATEGORY_CONFLICT)
        self.exit_code = EXIT_CONFLICT


# ---------------------------------------------------------------------------
# Input framing: one read pass, bounded requests, declaration checked first
# ---------------------------------------------------------------------------

class _ChunkReader:
    """Buffer short reads and hand out exact byte counts.

    Every underlying request asks for at most ``CHUNK`` (64 KiB); short reads are
    followed by another request until the wanted count or EOF.
    """

    def __init__(self, source):
        self.source = source
        self._buffer = bytearray()

    def read_exact(self, count, base_offset=0):
        result = bytearray()
        while len(result) < count:
            if not self._buffer:
                chunk = self.source.read(CHUNK)
                if not chunk:
                    raise WireError('truncated', base_offset + len(result))
                self._buffer.extend(chunk)
            take = min(count - len(result), len(self._buffer))
            result.extend(self._buffer[:take])
            del self._buffer[:take]
        return bytes(result)

    def read_more(self):
        """One bounded probe read used for the post-declaration EOF/trailing check."""
        if self._buffer:
            return bytes(self._buffer)
        return self.source.read(CHUNK)


def _validate_header(header):
    """Apply the same header rules as ``Decoder._header`` before reading the payload."""
    magic, n, e, length, s, reserved = HEADER.unpack(header)
    if magic != b'SMW1':
        raise WireError('magic', 0)
    if n > MAX_ATOMS or e > MAX_EDGES or e > n * (n - 1) // 2 or e > 2 * n:
        raise WireError('count_limit', 4 if n > MAX_ATOMS else 6)
    if s > e:
        raise WireError('count_limit', 12)
    if reserved:
        raise WireError('reserved', 14)
    if length > MAX_PAYLOAD or not (
            3 * (max(n, e + bool(n)) + s) <= length <= 8 * n + 5 * (e + s)):
        # Reject an over-limit/impossible declaration before reading or allocating
        # the declared payload.
        raise WireError('payload_length', 8)
    return n, e, length, s


def read_wire(source):
    """Read exactly one complete SMW1 file from a one-pass source.

    Returns the exact file bytes (16 header + L payload + 4 CRC).  Raises
    ``truncated``, ``trailing_bytes`` or the header categories on bad framing.
    """
    reader = _ChunkReader(source)
    header = reader.read_exact(HEADER.size, 0)
    _n, _e, length, _s = _validate_header(header)
    body = reader.read_exact(length + CRC.size, HEADER.size)
    # The declared file must end exactly here: buffered leftovers or one more read
    # means trailing bytes.
    extra = reader.read_more()
    if extra:
        raise WireError('trailing_bytes', HEADER.size + length + CRC.size)
    return header + body


# ---------------------------------------------------------------------------
# CRC-32 linear mask narrowing
# ---------------------------------------------------------------------------

def _build_crc_table():
    table = []
    for index in range(256):
        value = index
        for _ in range(8):
            value = (value >> 1) ^ 0xEDB88320 if value & 1 else value >> 1
        table.append(value)
    return tuple(table)


CRC_TABLE = _build_crc_table()


def _crc_difference_step(register):
    """Linear CRC byte transition for a zero input difference."""
    return CRC_TABLE[register & 0xFF] ^ (register >> 8)


def _radix_sort_u64(values):
    """LSD radix sort of an ``array('Q')`` in place-ish (returns the sorted array).

    Uses two compact 64-bit arrays and a 65536-entry counting array, keeping peak
    Python-allocator footprint small for the largest supported wire (~1 Mi bit
    positions).  Four 16-bit passes cover all 64 bits.
    """
    count_n = len(values)
    if count_n <= 1:
        return values
    temporary = array.array('Q', [0]) * count_n
    counts = array.array('I', [0]) * 65536
    source, destination = values, temporary
    for shift in (0, 16, 32, 48):
        for index in range(65536):
            counts[index] = 0
        for packed in source:
            counts[(packed >> shift) & 0xFFFF] += 1
        total = 0
        for digit in range(65536):
            current = counts[digit]
            counts[digit] = total
            total += current
        for packed in source:
            digit = (packed >> shift) & 0xFFFF
            destination[counts[digit]] = packed
            counts[digit] += 1
        source, destination = destination, source
    return source


def _equation_columns(wire):
    """Pack every file bit position with its CRC-equation syndrome.

    For a covered byte (header or payload) the syndrome is the XOR difference the bit
    flip induces in the CRC over the covered prefix.  For a CRC-field bit the syndrome
    is the XOR applied to the stored little-endian CRC integer.  The repair CRC
    equation is therefore ``XOR of token syndromes == stored_crc ^ computed_crc``.

    Returns ``(sorted_packed_array, position_bits, delta)`` where packed is
    ``(syndrome << position_bits) | file_bit_position``.
    """
    covered_length = len(wire) - CRC.size
    stored_crc = CRC.unpack(wire[-CRC.size:])[0]
    computed_crc = zlib.crc32(wire[:-CRC.size])
    delta = stored_crc ^ computed_crc

    position_count = len(wire) * 8
    position_bits = max(1, (position_count - 1).bit_length())
    keys = array.array('Q')
    append = keys.append

    # Last covered byte has zero bytes after it: its columns are TABLE[1<<b].
    row = [CRC_TABLE[1 << bit] for bit in range(8)]
    for byte_index in range(covered_length - 1, -1, -1):
        position_base = byte_index * 8
        for bit in range(8):
            append((row[bit] << position_bits) | (position_base + bit))
        row = [_crc_difference_step(state) for state in row]

    # The 32 CRC-field bits contribute powers of two to the stored CRC XOR side.
    crc_position_base = covered_length * 8
    for j in range(32):
        append((1 << j) << position_bits | (crc_position_base + j))

    _radix_sort_u64(keys)
    return keys, position_bits, delta


def _iter_masks(keys, position_bits, delta):
    """Yield weight-1 and weight-2 distinct file-bit masks satisfying the CRC equation.

    Masks are yielded as tuples of file bit positions in deterministic order.  The
    join is a grouped XOR self-join over sorted ``(syndrome, position)`` tokens; each
    unordered pair is produced exactly once via the ``first < second`` position filter.
    No group list is materialized, so the search stays compact for large wires.
    """
    position_mask = (1 << position_bits) - 1
    total = len(keys)
    start = 0
    while start < total:
        syndrome = keys[start] >> position_bits
        end = start + 1
        while end < total and (keys[end] >> position_bits) == syndrome:
            end += 1

        if syndrome == delta:
            for index in range(start, end):
                yield (keys[index] & position_mask,)

        partner = delta ^ syndrome
        partner_lo = bisect_left(keys, partner << position_bits)
        partner_hi = bisect_left(keys, (partner + 1) << position_bits)
        if partner_lo < partner_hi:
            for i in range(start, end):
                first = keys[i] & position_mask
                for j in range(partner_lo, partner_hi):
                    second = keys[j] & position_mask
                    if first < second:
                        yield (first, second)
        start = end


def candidate_bytes(wire, mask):
    candidate = bytearray(wire)
    for position in mask:
        candidate[position >> 3] ^= 1 << (position & 7)
    return bytes(candidate)


def passes_complete_validation(wire):
    """Run the existing full SMW1 validation (framing/CRC/structure/semantics/canonical)."""
    decoder = Decoder()
    try:
        decoder.feed(wire)
        decoder.finish()
    except (WireError, ValueError, TypeError):
        return False
    return True


def find_valid_repairs(wire, *, limit=2):
    """Return up to ``limit`` valid candidate byte strings.

    With ``limit=2`` the returned list has length 1 exactly when the unique result was
    exhausted, length 2 as soon as ambiguity is observed, and length 0 when none exists.
    """
    keys, position_bits, delta = _equation_columns(wire)
    found = []
    for mask in _iter_masks(keys, position_bits, delta):
        candidate = candidate_bytes(wire, mask)
        if passes_complete_validation(candidate):
            found.append(candidate)
            if len(found) >= limit:
                break
    return found


def repair_wire(wire):
    """Return the unique deliverable bytes for an in-memory input wire.

    Raises :class:`RepairAmbiguous` or :class:`RepairNoCandidate` when the recovery is
    not uniquely decidable.  A already-valid wire is returned unchanged.
    """
    if passes_complete_validation(wire):
        return wire
    candidates = find_valid_repairs(wire, limit=2)
    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) >= 2:
        raise RepairAmbiguous(len(candidates))
    raise RepairNoCandidate()


# ---------------------------------------------------------------------------
# Target state, conflict detection and publication
# ---------------------------------------------------------------------------

def snapshot_target(path):
    """Record the target's presence and identity/content fingerprint at request start."""
    try:
        info = os.lstat(path)
    except FileNotFoundError:
        return None
    return (info.st_dev, info.st_ino, stat.S_IFMT(info.st_mode), info.st_size,
            info.st_mtime_ns, info.st_ctime_ns)


def _target_matches(snapshot, existing):
    if snapshot is None:
        return existing is None
    if existing is None:
        return False
    current = (existing.st_dev, existing.st_ino, stat.S_IFMT(existing.st_mode),
               existing.st_size, existing.st_mtime_ns, existing.st_ctime_ns)
    return snapshot == current


def conflict_preflight(snapshot):
    """Build the ``publish`` preflight callable that raises on target drift."""
    def preflight(existing):
        if not _target_matches(snapshot, existing):
            raise RepairConflict()
    return preflight


def repair_request(source, target, inputs, *, checkpoint=None):
    """Run the full repair request against a one-pass binary source and publish to target."""
    # Snapshot before any input byte is read: this is the "repair started receiving"
    # state that concurrent cooperative deliveries are compared against.
    snapshot = snapshot_target(target)
    wire = read_wire(source)
    data = repair_wire(wire)
    publish_bytes(target, inputs, data, checkpoint=checkpoint,
                 preflight=conflict_preflight(snapshot))
    return data


def repair_command(pack, target, *, checkpoint=None):
    """CLI-shaped entry: open ``pack`` (``-`` for stdin) and run :func:`repair_request`."""
    source, close = open_input(pack)
    try:
        inputs = {(source.info.st_dev, source.info.st_ino)}
        return repair_request(source, target, inputs, checkpoint=checkpoint)
    finally:
        close()


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog='python -m stereo_molecule_wire.repair',
        description='Recover the unique one/two-bit SMW1 copy and publish it atomically.')
    parser.add_argument('pack', help='corrupt SMW1 file, or - for stdin (read once)')
    parser.add_argument('-o', required=True, help='delivery target path')
    args = parser.parse_args(argv)
    try:
        repair_command(args.pack, args.o)
    except RepairFailure as error:
        print(f'smw: {error}', file=sys.stderr)
        return error.exit_code
    except (WireError, OSError) as error:
        print(f'smw: {error}', file=sys.stderr)
        return EXIT_FAILURE
    return EXIT_OK


if __name__ == '__main__':
    raise SystemExit(main())
