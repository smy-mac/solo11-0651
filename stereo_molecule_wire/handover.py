"""SMW2 handover container for graphs beyond the SMW1 depth limit.

A handover file carries a renumbered graph together with the complete
old-to-new atom mapping, so a receiver can read the graph, apply the
inverse mapping and renumber it again without any external state.  When
the graph is representable in SMW1, delivery emits canonical SMW1 bytes
instead and the mapping is implicit in the SMW1 atom IDs.

Binary layout (all integers little endian)::

    offset  type    field
    0       4       ASCII ``SMW2``
    4       u16     atom count N, at most 4096
    6       u16     bond count E, at most 8192
    8       u16     stereo count S, at most E
    10      u16     reserved, zero
    12      u32     payload length L, at most 131052
    16      L       payload
    16+L    4       CRC-32 (initial 0) over header and payload

The payload, read sequentially, is:

* N atom records in strictly ascending old-ID order.  Each record is a
  ULEB128 old-ID step (``old - previous``, the first being ``old - 1``),
  a fixed u32 new ID, one flags byte and, when bit 7 is set, a ULEB128
  mass.  Flags bits 0-2 index the element in :data:`ELEMENTS`, bits 3-4
  encode charge 0/+1/-1 as 0/1/2, bits 5-6 hold the tetrahedral mark and
  bit 7 marks a present isotope mass.
* E bond records sorted by strictly ascending ``(i, j)`` where ``i`` and
  ``j`` are ranks in ascending new-ID order.  Each record is a ULEB128
  ``i - previous_i`` (previous starts at 0), a ULEB128 ``j - i - 1`` and
  later order bits.  The 2-bit bond orders follow the records, packed
  two per byte, low bits first, padded with zero bits.
* S stereo records with the same index coding, followed by their 2-bit
  codes packed the same way.

The stream must end exactly after the CRC, every declared count and
length is checked before its storage is read or allocated, and the
rebuilt graph is validated by the ordinary :class:`Graph` semantics.
"""
from io import BytesIO
import struct
import zlib

from .model import MAX_ATOMS, MAX_ATOM_STEPS, MAX_EDGES, MAX_ID, Graph, WireError
from .wire import CHUNK, encode, write_all

MAGIC = b'SMW2'
HEADER = struct.Struct('<4sHHHHI')
CRC = struct.Struct('<I')
MAX_FILE = 128 * 1024
MAX_PAYLOAD = MAX_FILE - HEADER.size - CRC.size
ELEMENTS = (1, 6, 7, 8, 9, 17, 35)
CHARGE_FROM_CODE = (0, 1, -1)
CHARGE_TO_CODE = {0: 0, 1: 1, -1: 2}


class _Writer:
    def __init__(self):
        self.data = bytearray()

    def varint(self, value):
        if not 0 <= value <= 0xffffffff:
            raise WireError('field_range')
        while value >= 128:
            self.data.append((value & 127) | 128)
            value >>= 7
        self.data.append(value)

    def bits(self, values, width=2):
        packed, used = 0, 0
        for value in values:
            packed |= value << used
            used += width
            while used >= 8:
                self.data.append(packed & 255)
                packed >>= 8
                used -= 8
        if used:
            self.data.append(packed & 255)


class _Reader:
    def __init__(self, data):
        self.data, self.position = data, 0

    def byte(self, low=0):
        if self.position < low or self.position == len(self.data):
            raise WireError('truncated', self.position)
        value = self.data[self.position]
        self.position += 1
        return value

    def varint(self, limit=0xffffffff):
        start = self.position
        value = 0
        for shift in range(0, 35, 7):
            byte = self.byte()
            value |= (byte & 127) << shift
            if byte < 128:
                if shift and byte == 0 or value > limit:
                    raise WireError('varint', start)
                return value
        raise WireError('varint', start)

    def bits(self, count):
        result = []
        packed = used = 0
        for _ in range(count):
            while used < 2:
                packed |= self.byte() << used
                used += 8
            result.append(packed & 3)
            packed >>= 2
            used -= 2
        return result


def _pairs(mapping):
    from collections.abc import Mapping
    if isinstance(mapping, Mapping):
        return [(old, new) for old, new in mapping.items()]
    try:
        return [(row[0], row[1]) for row in mapping]
    except (TypeError, IndexError, KeyError):
        raise WireError('mapping') from None


def validate_mapping(mapping, ids=None):
    """Return injective mapping pairs, optionally with source keys ``ids``."""
    pairs = _pairs(mapping)
    source = None if ids is None else set(ids)
    olds, news = set(), set()
    for old, new in pairs:
        if type(old) is not int or type(new) is not int or not 1 <= old <= MAX_ID or not 1 <= new <= MAX_ID:
            raise WireError('mapping')
        olds.add(old)
        news.add(new)
    if len(olds) != len(pairs) or len(news) != len(pairs) or (source is not None and olds != source):
        raise WireError('mapping')
    return pairs


def payload(graph, pairs):
    target = {row[0] for row in graph.atoms}
    old_of = {}
    for old, new in pairs:
        if new not in target or new in old_of:
            raise WireError('mapping')
        old_of[new] = old
    if len(old_of) != len(target):
        raise WireError('mapping')
    atoms = sorted((old_of[row[0]], row) for row in graph.atoms)
    rank = {row[0]: i for i, row in enumerate(sorted(graph.atoms))}
    writer = _Writer()
    previous_old = -1
    for old, (node, z, mass, charge, tetra) in atoms:
        writer.varint(old - previous_old - 1)
        writer.data.extend(struct.pack('<I', node))
        flags = (ELEMENTS.index(z) | CHARGE_TO_CODE[charge] << 3 | tetra << 5 | (128 if mass else 0))
        writer.data.append(flags)
        if mass:
            writer.varint(mass)
        previous_old = old
    for records in (graph.bonds, graph.stereo):
        ordered = sorted((min(rank[i], rank[j]), max(rank[i], rank[j]), value)
                         for i, j, value in records)
        previous = 0
        for i, j, value in ordered:
            writer.varint(i - previous)
            writer.varint(j - i - 1)
            previous = i
        writer.bits(value for _, _, value in ordered)
    return writer.data


def encode_handover(graph, mapping, sink):
    """Write a handover: canonical SMW1 when possible, otherwise SMW2.

    ``mapping`` is the old-to-new mapping applied to the original graph;
    the stored graph must use the mapped new IDs.
    """
    if not isinstance(graph, Graph):
        raise TypeError('expected Graph')
    buffer = BytesIO()
    try:
        encode(graph, buffer)
    except WireError as error:
        if error.category != 'depth_limit':
            raise
    else:
        write_all(sink, buffer.getvalue())
        return 'SMW1'
    pairs = validate_mapping(mapping, ids=None)
    body = payload(graph, pairs)
    if len(body) > MAX_PAYLOAD:
        raise WireError('payload_limit')
    header = HEADER.pack(MAGIC, len(graph.atoms), len(graph.bonds), len(graph.stereo), 0, len(body))
    write_all(sink, header)
    write_all(sink, body)
    write_all(sink, CRC.pack(zlib.crc32(body, zlib.crc32(header))))
    return 'SMW2'


def _decode_payload(data, n, e, s):
    reader = _Reader(data)
    atoms, olds = [], set()
    old = -1
    for _ in range(n):
        old += reader.varint(MAX_ID) + 1
        if old > MAX_ID or old in olds:
            raise WireError('atom_id', reader.position, (old,))
        new = struct.unpack('<I', reader.data[reader.position:reader.position+4])[0] \
            if reader.position + 4 <= len(reader.data) else None
        if new is None:
            raise WireError('truncated', reader.position)
        reader.position += 4
        if not 1 <= new <= MAX_ID:
            raise WireError('atom_id', reader.position, (new,))
        flags = reader.byte()
        mass = reader.varint(105) if flags & 128 else 0
        element, charge, tetra = flags & 7, (flags >> 3) & 3, (flags >> 5) & 3
        if element >= len(ELEMENTS) or charge == 3 or tetra == 3:
            raise WireError('atom_attribute', reader.position, (new,))
        atoms.append((old, new, ELEMENTS[element], mass, CHARGE_FROM_CODE[charge], tetra))
        olds.add(old)
    if len({row[0] for row in atoms}) != n:
        raise WireError('mapping')
    order = sorted(atoms, key=lambda row: row[0])
    new_order = sorted(atoms, key=lambda row: row[1])
    pairs, edges = [], set()
    previous = 0
    for _ in range(e):
        i = previous + reader.varint(n-1)
        j = i + 1 + reader.varint(n-1)
        if not 0 <= i < j < n:
            raise WireError('bond', reader.position, (i, j))
        if (i, j) in edges:
            raise WireError('bond', reader.position, (i, j))
        edges.add((i, j))
        pairs.append((i, j))
        previous = i
    orders = reader.bits(e)
    bonds = []
    for (i, j), value in zip(pairs, orders):
        if value not in (1, 2, 3):
            raise WireError('bond', reader.position, (i, j))
        bonds.append((new_order[i][1], new_order[j][1], value))
    pairs, seen = [], set()
    previous = 0
    for _ in range(s):
        i = previous + reader.varint(n-1)
        j = i + 1 + reader.varint(n-1)
        if not 0 <= i < j < n or (i, j) in seen:
            raise WireError('stereo', reader.position, (i, j))
        seen.add((i, j))
        pairs.append((i, j))
        previous = i
    codes = reader.bits(s)
    marks = []
    for (i, j), value in zip(pairs, codes):
        if value not in (1, 2):
            raise WireError('stereo', reader.position, (i, j))
        marks.append((new_order[i][1], new_order[j][1], value))
    if reader.position != len(data):
        raise WireError('payload_length', reader.position)
    graph = Graph([(row[1], row[2], row[3], row[4], row[5]) for row in new_order], bonds, marks,
                  _depth=MAX_ATOM_STEPS)
    mapping = {row[0]: row[1] for row in order}
    return graph, mapping


def _read_exact(source, size):
    data = bytearray()
    while len(data) < size:
        chunk = source.read(min(CHUNK, size-len(data)))
        if not isinstance(chunk, (bytes, bytearray, memoryview)):
            raise TypeError('expected bytes')
        if not chunk:
            break
        data.extend(chunk)
    if len(data) != size:
        raise WireError('truncated', len(data))
    return bytes(data)


def decode_handover(source):
    """Read a complete SMW2 stream, returning ``(Graph, old->new mapping)``."""
    head = _read_exact(source, HEADER.size)
    magic, n, e, s, reserved, length = HEADER.unpack(head)
    if magic != MAGIC:
        raise WireError('magic', 0)
    if reserved:
        raise WireError('reserved', 10)
    if n > MAX_ATOMS or e > MAX_EDGES or s > e:
        raise WireError('count_limit', 4)
    if e > min(2*n, n*(n-1)//2):
        raise WireError('count_limit', 6)
    # Bound the declared length before reading or allocating any body storage.
    if not 6*n+2*(e+s) <= length <= min(MAX_PAYLOAD, 15*n+11*(e+s)):
        raise WireError('payload_length', 12)
    body = _read_exact(source, length+CRC.size)
    if zlib.crc32(body[:length], zlib.crc32(head)) != CRC.unpack(body[length:])[0]:
        raise WireError('checksum', HEADER.size+length)
    if source.read(1):
        raise WireError('trailing_bytes', HEADER.size+length+CRC.size)
    return _decode_payload(body[:length], n, e, s)
