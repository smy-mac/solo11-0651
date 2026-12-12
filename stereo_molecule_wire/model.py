"""Immutable labeled graphs and explicit stereo operations."""
from dataclasses import dataclass

MAX_ID = 2**31 - 1
MAX_ATOMS, MAX_EDGES, MAX_DEPTH, MAX_ATOM_STEPS = 4096, 8192, 256, 2**31 - 1
VALENCE = {1: (0, 1, 0), 6: (3, 4, 3), 7: (2, 3, 4), 8: (1, 2, 3),
           **dict.fromkeys((9, 17, 35), (0, 1, None))}


class WireError(ValueError):
    def __init__(self, category, offset=None, ids=()):
        self.category, self.offset, self.ids = category, offset, ids
        detail = '' if offset is None else f' at byte {offset}'
        super().__init__(category + detail + (f' ids={ids}' if ids else ''))


def integer(value, low, high):
    return type(value) is int and low <= value <= high


def rows(source, width, limit):
    result = []
    for row in source:
        if len(result) == limit:
            raise WireError('count_limit')
        if not isinstance(row, (tuple, list)) or len(row) != width or any(type(v) is not int for v in row):
            raise WireError('record_shape')
        result.append(tuple(row))
    return result


def forest(adj, limit=MAX_DEPTH):
    """Return preorder, parent IDs and number of children per atom."""
    order, parents, children = [], {}, {}
    neighbors = {i: sorted(adj[i]) for i in adj}
    steps = 0
    for root in sorted(adj):
        if root in parents:
            continue
        order.append(root)
        parents[root], children[root] = None, 0
        stack = [(root, iter(neighbors[root]))]
        while stack:
            node, items = stack[-1]
            neighbor = next(items, None)
            if neighbor is None:
                stack.pop()
            elif neighbor not in parents:
                steps += 1
                if steps > MAX_ATOM_STEPS:
                    raise WireError('depth_limit', ids=(neighbor,))
                if len(stack) == limit:
                    raise WireError('depth_limit', ids=(neighbor,))
                children[node] += 1
                parents[neighbor], children[neighbor] = node, 0
                order.append(neighbor)
                stack.append((neighbor, iter(neighbors[neighbor])))
    return order, parents, children


def adjacency(atoms, bonds):
    adj = {row[0]: {} for row in atoms}
    for i, j, order in bonds:
        adj[i][j] = adj[j][i] = order
    return adj


@dataclass(frozen=True, slots=True, init=False)
class Graph:
    atoms: tuple
    bonds: tuple
    stereo: tuple

    def __init__(self, atoms=(), bonds=(), stereo=(), *, _depth=MAX_DEPTH):
        atoms = rows(atoms, 5, MAX_ATOMS)
        atoms_by_id = {}
        limits = {}
        for i, z, mass, charge, tetra in atoms:
            if not integer(i, 1, MAX_ID) or i in atoms_by_id:
                raise WireError('atom_id', ids=(i,))
            if z not in VALENCE or not -1 <= charge <= 1 or not (mass == 0 or z <= mass <= 3*z):
                raise WireError('atom_attribute', ids=(i,))
            limit = VALENCE[z][charge + 1]
            if limit is None or tetra not in (0, 1, 2):
                raise WireError('atom_attribute', ids=(i,))
            atoms_by_id[i], limits[i] = z, limit
        edges = {}
        for i, j, order in rows(bonds, 3, MAX_EDGES):
            pair = (min(i, j), max(i, j))
            if i == j or i not in atoms_by_id or j not in atoms_by_id or pair in edges or order not in (1, 2, 3):
                raise WireError('bond', ids=pair)
            edges[pair] = order
        bonds = [(i, j, order) for (i, j), order in edges.items()]
        adj = adjacency(atoms, bonds)
        for i, z, _, _, tetra in atoms:
            orders = list(adj[i].values())
            if sum(orders) > limits[i]:
                raise WireError('valence', ids=(i,))
            if tetra and (z != 6 or orders != [1, 1, 1, 1]):
                raise WireError('tetra', ids=(i,))
        marks = {}
        for i, j, code in rows(stereo, 3, len(edges)):
            pair = (min(i, j), max(i, j))
            if code not in (1, 2) or pair in marks or edges.get(pair) != 2:
                raise WireError('stereo', ids=pair)
            for a, b in ((i, j), (j, i)):
                if atoms_by_id[a] != 6 or [v for k, v in adj[a].items() if k != b] != [1, 1]:
                    raise WireError('stereo', ids=pair)
            marks[pair] = code
        forest(adj, _depth)
        object.__setattr__(self, 'atoms', tuple(sorted(atoms)))
        object.__setattr__(self, 'bonds', tuple(sorted(bonds)))
        object.__setattr__(self, 'stereo', tuple(sorted((i, j, code) for (i, j), code in marks.items())))


def renumber(graph, mapping, *, _depth=MAX_DEPTH):
    from collections.abc import Mapping
    try:
        pairs = rows(mapping.items() if isinstance(mapping, Mapping) else mapping, 2, MAX_ATOMS)
    except (WireError, TypeError) as error:
        raise WireError('mapping') from error
    ids = {i for i, *_ in graph.atoms}
    new = dict(pairs)
    if (len(new) != len(pairs) or new.keys() != ids or len(set(new.values())) != len(ids)
            or any(not integer(i, 1, MAX_ID) for i in new.values())):
        raise WireError('mapping')
    adj = adjacency(graph.atoms, graph.bonds)

    def odd(i, exclude=None):
        values = [new[j] for j in sorted(adj[i]) if j != exclude]
        parity = False
        for index, value in enumerate(values):
            parity ^= sum(other > value for other in values[:index]) % 2 == 1
        return parity

    return Graph(
        ((new[i], z, mass, charge, 3-tetra if tetra and odd(i) else tetra)
         for i, z, mass, charge, tetra in graph.atoms),
        ((new[i], new[j], order) for i, j, order in graph.bonds),
        ((new[i], new[j], 3-code if odd(i, j) ^ odd(j, i) else code)
         for i, j, code in graph.stereo),
        _depth=_depth,
    )


def equivalent(left, right, mapping=None):
    return (left if mapping is None else renumber(left, mapping)) == right


def component(graph, atom_id):
    adj = adjacency(graph.atoms, graph.bonds)
    if not integer(atom_id, 1, MAX_ID) or atom_id not in adj:
        raise WireError('missing_atom', ids=(atom_id,))
    seen = {atom_id}
    stack = [atom_id]
    while stack:
        node = stack.pop()
        for neighbor in adj[node]:
            if neighbor not in seen:
                seen.add(neighbor)
                stack.append(neighbor)
    return Graph((r for r in graph.atoms if r[0] in seen),
                 (r for r in graph.bonds if r[0] in seen),
                 (r for r in graph.stereo if r[0] in seen))
