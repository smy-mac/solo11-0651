"""Canonical SMW1 writer and incremental, EOF-committed SMW1 reader."""
from array import array
import struct
import zlib

from .model import (Graph, MAX_ATOMS, MAX_DEPTH, MAX_EDGES, MAX_ID, WireError,
                    adjacency, forest)

HEADER = struct.Struct('<4sHHIHH')
CRC = struct.Struct('<I')
CHUNK = 65536
MAX_PAYLOAD = 128 * 1024

# Preorder indices fit twelve bits because N <= MAX_ATOMS == 4096.
INDEX_BITS = 12


def pair_key(i, j):
    """Pack an ascending pair of preorder indices into one nonzero u32 key."""
    return (i << INDEX_BITS) | j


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


class CompactSet:
    """Open-addressing set of nonzero 32-bit keys in a compact u32 table.

    A waiting decoder used to retain a Python ``set`` plus boxed tuples for
    every in-flight package.  All membership tests only need exact key
    equality, so the keys are packed into an ``array('I')`` table: one
    4-byte slot per entry instead of a multi-kilobyte Python set table and
    per-record tuple objects.  The table owns its storage and never aliases
    the caller's receive buffer.
    """

    __slots__ = ('_table', '_mask', '_count')

    def __init__(self):
        self._table = array('I', [0]) * 16
        self._mask = 15
        self._count = 0

    @staticmethod
    def _mix(key):
        return (key * 0x9E3779B9) & 0xFFFFFFFF

    def __contains__(self, key):
        table = self._table
        mask = self._mask
        index = self._mix(key) & mask
        while True:
            slot = table[index]
            if slot == 0:
                return False
            if slot == key:
                return True
            index = (index + 1) & mask

    def add(self, key):
        if self._count * 3 >= len(self._table) * 2:
            self._resize(len(self._table) * 2)
        table = self._table
        mask = self._mask
        index = self._mix(key) & mask
        while True:
            slot = table[index]
            if slot == 0:
                table[index] = key
                self._count += 1
                return
            if slot == key:
                return
            index = (index + 1) & mask

    def _resize(self, capacity):
        old = self._table
        table = array('I', [0]) * capacity
        mask = capacity - 1
        for key in old:
            if key == 0:
                continue
            index = self._mix(key) & mask
            while table[index] != 0:
                index = (index + 1) & mask
            table[index] = key
        self._table = table
        self._mask = mask


class Decoder:
    def __init__(self):
        self.reset()

    def reset(self):
        self.error = None
        self._phase = 'header'
        self._offset = self._position = self._checksum = 0
        # Bytes of the record currently being reassembled from fragments.
        self._pending = bytearray()
        # Compact column stores for the package in flight.  Values are copied
        # out of every feed fragment immediately, so a caller may overwrite or
        # resize its shared bytearray as soon as feed() returns.
        self._atom_id = array('I')
        self._atom_z = array('B')
        self._atom_mass = array('B')
        self._atom_charge = array('b')
        self._atom_tetra = array('B')
        # Every bond (tree parent edges and ring closures) as preorder indices.
        self._bond_i = array('H')
        self._bond_j = array('H')
        self._bond_order = array('B')
        self._mark_i = array('H')
        self._mark_j = array('H')
        self._mark_code = array('B')
        self._root = array('H')
        self._parent_id = array('I')
        self._ids = CompactSet()
        self._edges = CompactSet()
        self._stack, self._previous = [], (-1, -1)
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
        child = len(self._atom_id)
        slots = self._slots - attached + kids
        if slots > self._n-child-1 or len(self._bond_order)+attached+slots > self._e:
            raise WireError('child_budget', attr_offset+1, (node,))
        parent = None
        root = child
        if attached:
            parent, remaining = self._stack[-1]
            root = self._root[parent]
            self._stack[-1] = (parent, remaining-1)
            self._bond_i.append(parent)
            self._bond_j.append(child)
            self._bond_order.append(parent_order)
            self._edges.add(pair_key(parent, child))
        if kids:
            if len(self._stack) + 1 >= MAX_DEPTH:
                raise WireError('depth_limit', self._offset, (node,))
            self._stack.append((child, kids))
        else:
            while self._stack and not self._stack[-1][1]:
                self._stack.pop()
        self._slots = slots
        self._atom_id.append(node)
        self._atom_z.append(attr & 63)
        self._atom_mass.append(mass)
        self._atom_charge.append((0, 1, -1)[charge])
        self._atom_tetra.append(tetra)
        self._ids.add(node)
        self._root.append(root)
        self._parent_id.append(0 if parent is None else self._atom_id[parent])

    def _pair(self, phase):
        i = self._var(0, self._n-1)
        j = self._var(i+1, self._n-1)
        value = self._byte()
        pair = (i, j)
        if pair <= self._previous:
            raise WireError('pair_order', self._offset)
        a, b = self._atom_id[i], self._atom_id[j]
        key = pair_key(i, j)
        if phase == 'rings':
            if value not in (1, 2, 3) or key in self._edges or self._root[i] != self._root[j]:
                raise WireError('ring_reference', self._offset, (a, b))
            self._edges.add(key)
            self._bond_i.append(i)
            self._bond_j.append(j)
            self._bond_order.append(value)
        else:
            if value not in (1, 2) or key not in self._edges:
                raise WireError('stereo', self._offset, (a, b))
            self._mark_i.append(i)
            self._mark_j.append(j)
            self._mark_code.append(value)
        self._previous = pair

    def _advance(self):
        if self._phase == 'atoms' and len(self._atom_id) == self._n:
            self._phase = 'rings'
        if self._phase == 'rings' and len(self._bond_order) == self._e:
            self._phase = 'stereo'
            self._previous = (-1, -1)
        if self._phase == 'stereo' and len(self._mark_code) == self._s:
            if self._offset != self._end:
                raise WireError('payload_length', self._offset)
            self._phase = 'crc'
        if self._phase in ('atoms', 'rings', 'stereo'):
            atoms_left = self._n - len(self._atom_id)
            edges_left = self._e - len(self._bond_order)
            possible_parents = atoms_left if self._slots else max(0, atoms_left-1)
            minimum = atoms_left + max(0, edges_left-possible_parents) + self._s-len(self._mark_code)
            if self._end-self._offset < 3*minimum:
                raise WireError('payload_boundary', self._offset)

    def _atom_rows(self):
        for k in range(self._n):
            yield (self._atom_id[k], self._atom_z[k], self._atom_mass[k],
                   self._atom_charge[k], self._atom_tetra[k])

    def _bond_rows(self):
        for i, j, order in zip(self._bond_i, self._bond_j, self._bond_order):
            yield (self._atom_id[i], self._atom_id[j], order)

    def _mark_rows(self):
        for i, j, code in zip(self._mark_i, self._mark_j, self._mark_code):
            yield (self._atom_id[i], self._atom_id[j], code)

    def finish(self):
        self._active()
        try:
            if self._phase != 'eof':
                raise WireError('truncated', self._offset+len(self._pending))
            graph = Graph(self._atom_rows(), self._bond_rows(), self._mark_rows())
            order, parents, _ = forest(adjacency(graph.atoms, graph.bonds))
            canonical_parents = array('I', (parents[node] or 0 for node in order))
            if order != list(self._atom_id) or canonical_parents != self._parent_id:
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
