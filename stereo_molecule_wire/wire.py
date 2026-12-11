"""Canonical SMW1 writer and incremental, EOF-committed SMW1 reader."""
import struct
import zlib

from .model import (Graph, MAX_ATOMS, MAX_DEPTH, MAX_EDGES, MAX_ID, WireError,
                    adjacency, forest)

HEADER = struct.Struct('<4sHHIHH')
CRC = struct.Struct('<I')
CHUNK = 65536
MAX_PAYLOAD = 128 * 1024


def write_all(sink, data):
    remaining = memoryview(data)
    while remaining:
        offered = remaining[:CHUNK]
        count = sink.write(offered)
        if type(count) is not int or not 0 < count <= len(offered):
            raise OSError('invalid write progress')
        remaining = remaining[count:]


def varint(value):
    result = bytearray()
    while value >= 128:
        result.append((value & 127) | 128)
        value >>= 7
    result.append(value)
    return result


def encode(graph, sink):
    if not isinstance(graph, Graph):
        raise TypeError('expected Graph')
    adj = adjacency(graph.atoms, graph.bonds)
    order, parents, children = forest(adj)
    index = {node: i for i, node in enumerate(order)}
    atoms = {row[0]: row[1:] for row in graph.atoms}
    payload = bytearray()
    for node in order:
        z, mass, charge, tetra = atoms[node]
        parent = parents[node]
        bond = adj[node][parent] if parent is not None else 0
        payload.extend(varint(node))
        payload.extend((z | ({0: 0, 1: 1, -1: 2}[charge] << 6),
                        children[node] | (8 if mass else 0) | bond << 4 | tetra << 6))
        if mass:
            payload.extend(varint(mass))
    rings = ((i, j, kind) for i, j, kind in graph.bonds if parents[i] != j and parents[j] != i)
    for records in (rings, graph.stereo):
        indexed = sorted((*sorted((index[i], index[j])), value) for i, j, value in records)
        for i, j, value in indexed:
            payload.extend(varint(i))
            payload.extend(varint(j))
            payload.append(value)
    if len(payload) > MAX_PAYLOAD:
        raise WireError('payload_limit')
    header = HEADER.pack(b'SMW1', len(order), len(graph.bonds), len(payload), len(graph.stereo), 0)
    write_all(sink, header)
    write_all(sink, payload)
    write_all(sink, CRC.pack(zlib.crc32(payload, zlib.crc32(header))))


class _NeedMore(Exception):
    pass


class Decoder:
    def __init__(self):
        self.reset()

    def reset(self):
        self.error = None
        self._phase = 'header'
        self._offset = self._position = self._checksum = 0
        self._pending = bytearray()
        self._atoms, self._bonds, self._marks = [], [], []
        self._stack, self._roots, self._parents = [], [], []
        self._ids, self._edges = set(), set()
        self._previous = (-1, -1)
        self._n = self._e = self._s = self._end = self._slots = 0

    def _active(self):
        if self._phase in ('failed', 'finished'):
            raise WireError('decoder_terminated')

    def _fail(self, error):
        self.reset()
        self.error = error
        self._phase = 'failed'

    def feed(self, data):
        self._active()
        try:
            data = memoryview(data).cast('B')
            cursor = 0
            while cursor < len(data):
                phase = self._phase
                if phase == 'eof':
                    raise WireError('trailing_bytes', self._offset)
                if phase in ('header', 'crc'):
                    size = HEADER.size if phase == 'header' else CRC.size
                    count = min(len(data)-cursor, size-len(self._pending))
                else:
                    if self._offset + len(self._pending) >= self._end:
                        raise WireError('payload_boundary', self._end)
                    count = 1
                self._pending.extend(data[cursor:cursor+count])
                cursor += count
                if phase in ('header', 'crc') and len(self._pending) != size:
                    continue
                self._position = 0
                try:
                    if phase == 'header':
                        self._header()
                    elif phase == 'crc':
                        if CRC.unpack(self._pending)[0] != self._checksum:
                            raise WireError('checksum', self._offset)
                        self._phase = 'eof'
                    elif phase == 'atoms':
                        self._atom()
                    else:
                        self._pair(phase)
                except _NeedMore:
                    if self._offset + len(self._pending) == self._end:
                        raise WireError('payload_boundary', self._end) from None
                    continue
                if phase != 'crc':
                    self._checksum = zlib.crc32(self._pending, self._checksum)
                self._offset += len(self._pending)
                self._pending.clear()
                self._advance()
        except (WireError, TypeError, ValueError) as error:
            self._fail(error)
            raise

    def _header(self):
        magic, n, e, length, s, reserved = HEADER.unpack(self._pending)
        if magic != b'SMW1':
            raise WireError('magic', 0)
        if n > MAX_ATOMS or e > MAX_EDGES or e > n*(n-1)//2 or e > 2*n:
            raise WireError('count_limit', 4 if n > MAX_ATOMS else 6)
        if s > e:
            raise WireError('count_limit', 12)
        if reserved:
            raise WireError('reserved', 14)
        if length > MAX_PAYLOAD or not 3*(max(n, e+bool(n))+s) <= length <= 8*n+5*(e+s):
            raise WireError('payload_length', 8)
        self._n, self._e, self._s, self._end = n, e, s, HEADER.size + length
        self._phase = 'atoms'

    def _byte(self):
        if self._position == len(self._pending):
            raise _NeedMore
        value = self._pending[self._position]
        self._position += 1
        return value

    def _var(self, low, high):
        start = self._offset + self._position
        value = 0
        for shift in range(0, 35, 7):
            byte = self._byte()
            value |= (byte & 127) << shift
            if byte < 128:
                if shift and byte == 0 or value > 0xffffffff:
                    raise WireError('varint', start)
                if not low <= value <= high:
                    raise WireError('field_range', start)
                return value
        raise WireError('varint', start)

    def _atom(self):
        node = self._var(1, MAX_ID)
        attr_offset = self._offset + self._position
        attr, ctrl = self._byte(), self._byte()
        kids, parent_order, tetra = ctrl & 7, (ctrl >> 4) & 3, ctrl >> 6
        charge = attr >> 6
        if charge == 3:
            raise WireError('atom_attribute', attr_offset, (node,))
        if kids > 4 or tetra == 3:
            raise WireError('atom_control', attr_offset+1, (node,))
        attached = bool(self._stack)
        if attached != bool(parent_order):
            raise WireError('parent_slot', attr_offset+1, (node,))
        if len(self._stack) >= MAX_DEPTH:
            raise WireError('depth_limit', self._offset, (node,))
        if node in self._ids:
            raise WireError('atom_id', self._offset, (node,))
        mass = self._var(1, 105) if ctrl & 8 else 0
        child = len(self._atoms)
        slots = self._slots - attached + kids
        if slots > self._n-child-1 or len(self._bonds)+attached+slots > self._e:
            raise WireError('child_budget', attr_offset+1, (node,))
        parent = None
        root = child
        if attached:
            parent, remaining = self._stack[-1]
            root = self._roots[parent]
            self._stack[-1] = (parent, remaining-1)
            self._bonds.append((self._atoms[parent][0], node, parent_order))
            self._edges.add((parent, child))
        if kids:
            if len(self._stack) + 1 >= MAX_DEPTH:
                raise WireError('depth_limit', self._offset, (node,))
            self._stack.append((child, kids))
        else:
            while self._stack and not self._stack[-1][1]:
                self._stack.pop()
        self._slots = slots
        self._atoms.append((node, attr & 63, mass, (0, 1, -1)[charge], tetra))
        self._ids.add(node)
        self._roots.append(root)
        self._parents.append(None if parent is None else self._atoms[parent][0])

    def _pair(self, phase):
        i = self._var(0, self._n-1)
        j = self._var(i+1, self._n-1)
        value = self._byte()
        pair = (i, j)
        if pair <= self._previous:
            raise WireError('pair_order', self._offset)
        a, b = self._atoms[i][0], self._atoms[j][0]
        if phase == 'rings':
            if value not in (1, 2, 3) or pair in self._edges or self._roots[i] != self._roots[j]:
                raise WireError('ring_reference', self._offset, (a, b))
            self._edges.add(pair)
            self._bonds.append((a, b, value))
        else:
            if value not in (1, 2) or pair not in self._edges:
                raise WireError('stereo', self._offset, (a, b))
            self._marks.append((a, b, value))
        self._previous = pair

    def _advance(self):
        if self._phase == 'atoms' and len(self._atoms) == self._n:
            self._phase = 'rings'
        if self._phase == 'rings' and len(self._bonds) == self._e:
            self._phase = 'stereo'
            self._previous = (-1, -1)
        if self._phase == 'stereo' and len(self._marks) == self._s:
            if self._offset != self._end:
                raise WireError('payload_length', self._offset)
            self._phase = 'crc'
        if self._phase in ('atoms', 'rings', 'stereo'):
            atoms_left = self._n - len(self._atoms)
            edges_left = self._e - len(self._bonds)
            possible_parents = atoms_left if self._slots else max(0, atoms_left-1)
            minimum = atoms_left + max(0, edges_left-possible_parents) + self._s-len(self._marks)
            if self._end-self._offset < 3*minimum:
                raise WireError('payload_boundary', self._offset)

    def finish(self):
        self._active()
        try:
            if self._phase != 'eof':
                raise WireError('truncated', self._offset+len(self._pending))
            graph = Graph(self._atoms, self._bonds, self._marks)
            order, parents, _ = forest(adjacency(graph.atoms, graph.bonds))
            if order != [row[0] for row in self._atoms] or [parents[i] for i in order] != self._parents:
                raise WireError('noncanonical_forest', HEADER.size)
        except WireError as error:
            self._fail(error)
            raise
        self.reset()
        self._phase = 'finished'
        return graph


def decode_stream(source):
    decoder = Decoder()
    while chunk := source.read(CHUNK):
        decoder.feed(chunk)
    return decoder.finish()
