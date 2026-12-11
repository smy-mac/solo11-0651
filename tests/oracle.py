"""Independent edge-list interpreter for valid SMW1 fixtures."""
from itertools import combinations
import zlib


def interpret(wire):
    assert wire[:4] == b'SMW1' and wire[14:16] == b'\0\0'
    n = int.from_bytes(wire[4:6], 'little')
    e = int.from_bytes(wire[6:8], 'little')
    length = int.from_bytes(wire[8:12], 'little')
    s = int.from_bytes(wire[12:14], 'little')
    assert len(wire) == 20 + length
    assert zlib.crc32(wire[:-4]) == int.from_bytes(wire[-4:], 'little')
    data = iter(wire[16:-4])

    def number():
        digits = []
        byte = next(data)
        while byte >= 128:
            digits.append(byte-128)
            byte = next(data)
        digits.append(byte)
        assert len(digits) == 1 or digits[-1] != 0
        return sum(d * 128**i for i, d in enumerate(digits))

    atoms, edges, marks, pending = [], [], [], []
    for _ in range(n):
        node, flags, slots = number(), next(data), next(data)
        mass = number() if slots & 8 else 0
        atoms.append((node, flags % 64, mass, (0, 1, -1)[flags // 64], slots // 64))
        if pending:
            parent = pending.pop()
            edges.append((*sorted((parent, node)), slots // 16 % 4))
        pending.extend([node] * (slots % 8))
    assert not pending
    for records, count in ((edges, e-len(edges)), (marks, s)):
        for _ in range(count):
            i, j = number(), number()
            assert i < j
            records.append((*sorted((atoms[i][0], atoms[j][0])), next(data)))
    assert next(data, None) is None
    return tuple(map(lambda r: tuple(sorted(r)), (atoms, edges, marks)))


def relabel(atoms, edges, marks, mapping):
    def neighbors(node, omit):
        return sorted(b if a == node else a for a, b, _ in edges
                      if node in (a, b) and omit not in (a, b))

    def flips(node, omit=None):
        return sum(mapping[a] > mapping[b] for a, b in combinations(neighbors(node, omit), 2))

    return (
        tuple(sorted((mapping[i], z, mass, charge, 3-code if code and flips(i) % 2 else code)
                     for i, z, mass, charge, code in atoms)),
        tuple(sorted((*sorted((mapping[i], mapping[j])), order) for i, j, order in edges)),
        tuple(sorted((*sorted((mapping[i], mapping[j])), 3-code if (flips(i, j)+flips(j, i)) % 2 else code)
                     for i, j, code in marks)),
    )


def connected(atoms, edges, marks, node):
    group = {node}
    size = -1
    while size != len(group):
        size = len(group)
        for a, b, _ in edges:
            if a in group or b in group:
                group.update((a, b))
    return tuple(tuple(row for row in records if row[0] in group) for records in (atoms, edges, marks))
