"""Tree posets and their labels P_{m,idx}.

A tree poset is a poset whose Hasse diagram is a tree. Each one on m elements
is identified by the arc tuple of its Hasse diagram after Sage's canonical
relabelling (``canonical_label(algorithm="sage")``), and sorting those keys
fixes idx: ``tree_poset(m, idx)`` is P_{m,idx}, the labelling used in the
database and the papers, and ``tree_index(P)`` inverts it.

The keys are found by enumerating the trees on m vertices and their
orientations. ``_oriented_tree_form`` is a Sage-free canonical form of an
oriented tree (AHU encoding rooted at the centre) that discards isomorphic
orientations before Sage is asked for a label. Enumeration takes about 2 s for
m = 10, 12 s for m = 11 and a minute for m = 12, once per session. For
m <= 13 the result is checked against the published list (a hash), since the
labels depend on Sage's canonical labelling.
"""

import hashlib
import warnings
from functools import lru_cache
from itertools import product

from sage.all import DiGraph, Poset, graphs

__all__ = ["tree_poset",
           "tree_index",
           "tree_posets",
           "tree_posets_up_to",
           "poset_from_arcs",
           "is_tree_poset",
           "is_delta_chain",
           "TREE_POSET_COUNTS"]

# From OEIS: https://oeis.org/A000238 (oriented trees on m vertices)
TREE_POSET_COUNTS = {1: 1, 2: 1, 3: 3, 4: 8, 5: 27, 6: 91, 7: 350, 8: 1376,
                     9: 5743, 10: 24635, 11: 108968, 12: 492180, 13: 2266502}

# SHA-256 of the sorted key list for each m (as compact JSON: [[[a,b],...],...]).
# The labels P_{m,idx} depend on Sage's canonical labelling; these are the
# keys behind the published labels and the database, so an enumeration that
# disagrees is reported rather than silently relabelling the posets.
_KEY_SHA256 = {
    1: "cf1cbb66a638b4860a516671fb74850e6ccf787fe6c4c8d29e9c04efe880bd05",
    2: "1aca49a8dbdbfb5c35f53689eb29625c4b03345f1a1c6da9cbd475613e962466",
    3: "fcddef913ee5a74447b114681f0171aafe3a11aa8a27f40da991a17a46e20b0d",
    4: "d170ab034f73e4bc3a37037cf10dd7fd925404d733165a30287a0334ed750a2b",
    5: "8cdaa036872783de3cd1c0e9ca979d29c9677b8938a49b9b969b4a31f64b8061",
    6: "55528f47355b532132a93aa03f388fcfddbaad7c0e7b90e5dea72127dbed731e",
    7: "d2aa66a745a59a42dfcebb5165f30f620b41e793463c5d81a4de0d73a36c9de2",
    8: "05ebe0b9922adacf5640c533e5af91fae4f2bed833cdb571e3c8f2019a641d31",
    9: "e94c4da1c40c9481eb68ff0155bc6acb69b92051ff3f8baf4e1296ee8fd5151e",
    10: "7ab2d940a277cf4b8fd9496f46c46582ed293cd088024ba02d0f599d2a3f189b",
    11: "eb3636147f30c90c2805fcd5299f053b1d005ab9b4c17d7ba5983ef1fca61fa1",
    12: "c3d4b74b9f9ae25c62aac96844fecbecb24f7edaec98d7a9dae500bf3ed4baba",
    13: "0924d4efc1cb042e3ec2babddbfe03248b19d8ab1786ae9cf29470a3fa129d13",
}


# ------------------------------------------------------------------ trees
def _trees_for_m(m):
    """Every tree on m vertices up to isomorphism, as a sorted edge tuple."""
    return [tuple(sorted(tuple(sorted(e)) for e in T.edge_iterator(labels=False)))
            for T in graphs.trees(m)]


# ------------------------------------------------------- canonical forms
def _oriented_tree_form(arcs, m):
    """A canonical form of the oriented forest `arcs` on 0..m-1: two arc sets
    give the same form iff the digraphs are isomorphic. Sage-free."""
    adj = [[] for _ in range(m)]
    for a, b in arcs:                     # a -> b
        adj[a].append((b, "d"))
        adj[b].append((a, "u"))

    def enc(u, parent):
        kids = sorted(tag + enc(c, u) for c, tag in adj[u] if c != parent)
        return "(" + "".join(kids) + ")"

    seen = [False] * m
    forms = []
    for s in range(m):
        if seen[s]:
            continue
        comp, stack = [], [s]
        seen[s] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for c, _ in adj[u]:
                if not seen[c]:
                    seen[c] = True
                    stack.append(c)
        # centre(s): strip leaves layer by layer until at most two remain
        deg = {u: len(adj[u]) for u in comp}
        removed = set()
        layer = [u for u in comp if deg[u] <= 1]
        left = len(comp)
        while left > 2:
            left -= len(layer)
            nxt = []
            for u in layer:
                removed.add(u)
            for u in layer:
                for c, _ in adj[u]:
                    if c not in removed:
                        deg[c] -= 1
                        if deg[c] == 1:
                            nxt.append(c)
            layer = nxt
        centres = [u for u in comp if u not in removed]
        if len(centres) == 1:
            forms.append(enc(centres[0], -1))
        else:
            c1, c2 = centres
            t12 = next(tag for c, tag in adj[c1] if c == c2)
            t21 = "u" if t12 == "d" else "d"
            forms.append(min("E" + t12 + enc(c1, c2) + enc(c2, c1),
                             "E" + t21 + enc(c2, c1) + enc(c1, c2)))
    return "|".join(sorted(forms))


def _canonical_arcs(arcs, m):
    """Arc tuple of the canonically relabelled digraph (Sage's algorithm --
    the source of the keys and hence of every idx)."""
    D = DiGraph(m)
    D.add_edges(arcs)
    try:
        C = D.canonical_label(algorithm="sage")
    except (TypeError, ValueError):
        C = D.canonical_label()
    return tuple(sorted(C.edge_iterator(labels=False)))


def _orientations(edges, m, prefix=()):
    """{canonical arcs: canonical arcs} for the non-isomorphic orientations
    of `edges` (optionally with the first len(prefix) directions fixed).
    Sage labels only one orientation per isomorphism class."""
    edges = list(edges)
    prefix = tuple(prefix)[:len(edges)]
    forms = set()
    out = {}
    for rest in product((0, 1), repeat=len(edges) - len(prefix)):
        dirs = prefix + rest
        arcs = tuple((a, b) if d else (b, a) for (a, b), d in zip(edges, dirs))
        f = _oriented_tree_form(arcs, m)
        if f in forms:
            continue
        forms.add(f)
        key = _canonical_arcs(arcs, m)
        out[key] = key
    return out


def _orient_tree(edges, m, prefix=()):
    return _orientations(edges, m, prefix=prefix)


def poset_from_arcs(arcs, m):
    """The poset whose Hasse diagram is `arcs` on 0..m-1."""
    return Poset((list(range(m)), [list(a) for a in arcs]), cover_relations=True)


# ------------------------------------------------------------ enumeration
def _keys_digest(keys):
    h = hashlib.sha256()
    h.update(b"[")
    for i, k in enumerate(keys):
        h.update(((("," if i else "") + "[" + ",".join("[%d,%d]" % tuple(a) for a in k) + "]")).encode())
    h.update(b"]")
    return h.hexdigest()


@lru_cache(maxsize=None)
def _all_keys(m):
    found = set()
    for edges in _trees_for_m(m):
        found.update(_orientations(edges, m))
    keys = tuple(sorted(found))
    want = _KEY_SHA256.get(m)
    if want is not None and _keys_digest(keys) != want:
        warnings.warn("this version of Sage labels the tree posets on %d elements "
                      "differently from the published list, so tree_poset(%d, idx) "
                      "may not match P_{%d,idx} in the database; use "
                      "Database.poset(%d, idx) for the published posets" % (m, m, m, m))
    return keys


def _tree_poset_keys(m, trees=None, tasks=None):
    """Sorted list of canonical arc tuples, one per tree poset on m elements.
    With `trees` or `tasks`, only the orientations of those trees."""
    if trees is not None and tasks is not None:
        raise ValueError("pass trees or tasks, not both")
    if trees is None and tasks is None:
        return list(_all_keys(int(m)))
    if tasks is None:
        tasks = [(edges, ()) for edges in trees]
    keys = set()
    for edges, prefix in tasks:
        keys.update(_orientations(edges, m, prefix=prefix))
    return sorted(keys)


# ------------------------------------------------------------ public API
def tree_posets(m):
    """Every tree poset on m elements, in label order: entry idx is P_{m,idx}."""
    return [poset_from_arcs(k, m) for k in _tree_poset_keys(m)]


def tree_posets_up_to(N):
    """{m: tree_posets(m)} for m = 1, ..., N."""
    return {m: tree_posets(m) for m in range(1, N + 1)}


def tree_poset(m, index):
    """The index-th (0-based) tree poset on m elements, P_{m,index}.

    EXAMPLES::

        sage: from IdThick import tree_poset, tree_index, TREE_POSET_COUNTS
        sage: P = tree_poset(4, 5); P
        Finite poset containing 4 elements
        sage: tree_index(P)
        5
        sage: TREE_POSET_COUNTS[4]
        8
    """
    keys = _tree_poset_keys(m)
    if not 0 <= index < len(keys):
        raise IndexError("there are %d tree posets on %d elements; index %r is out of range"
                         % (len(keys), m, index))
    return poset_from_arcs(keys[index], m)


@lru_cache(maxsize=None)
def _form_index(m):
    return {_oriented_tree_form(k, m): i for i, k in enumerate(_all_keys(m))}


def tree_index(P, m=None):
    """idx such that tree_poset(m, idx) is isomorphic to P (a tree poset, or
    an arc tuple on 0..m-1 with m given)."""
    if m is None:
        elts = list(P)
        pos = {x: i for i, x in enumerate(elts)}
        arcs = [(pos[x], pos[y]) for x, y in P.cover_relations()]
        m = len(elts)
    else:
        arcs = P
    try:
        return _form_index(int(m))[_oriented_tree_form(arcs, m)]
    except KeyError:
        raise ValueError("not a tree poset: its Hasse diagram is not a tree") from None


def _tree_chunks(m, nchunks):
    """Split the orientation work on m vertices into at most `nchunks` chunks
    of (edge tuple, direction prefix) tasks."""
    trees = _trees_for_m(m)
    nchunks = max(1, int(nchunks))
    n_edges = max(0, m - 1)
    k = 0
    while len(trees) * (1 << k) < nchunks and k < n_edges:
        k += 1
    tasks = [(edges, prefix) for edges in trees
             for prefix in product((0, 1), repeat=min(k, len(edges)))]
    nchunks = min(nchunks, len(tasks))
    chunks = [[] for _ in range(nchunks)]
    for i, task in enumerate(tasks):
        chunks[i % nchunks].append(task)
    return [c for c in chunks if c]


def _verify_tree_count(m):
    got = len(_tree_poset_keys(m, trees=_trees_for_m(m)))
    want = TREE_POSET_COUNTS.get(m)
    return got, want, (want is None or got == want)


def is_tree_poset(P):
    """Is the Hasse diagram of P a tree (connected, no cycles)?"""
    U = P.hasse_diagram().to_undirected()
    return U.is_connected() and U.is_forest()


def is_delta_chain(P, m=None):
    """Does P satisfy Stanley's delta-chain condition, in the form used here:
    for every x in P, all maximal chains of the principal filter {y >= x}
    have the same length?

    Accepts a Sage poset, or (arcs, m) with arcs the cover relations as
    position pairs (a, b), a < b. Linear in the number of covers.

    EXAMPLES::

        sage: from IdThick import is_delta_chain, poset_from_arcs
        sage: is_delta_chain(poset_from_arcs([(0, 1), (1, 2)], 3))
        True
        sage: is_delta_chain(poset_from_arcs([(0, 1), (1, 2), (0, 3)], 4))
        False

    For the local zeta functions this decides the functional equation: it is
    a theorem that the condition implies it, and on all data computed so far
    the converse holds too. The modular engine uses the symmetry that the
    functional equation gives only when this returns True.
    """
    if m is None:
        pos = {x: i for i, x in enumerate(P._elements)}
        arcs = [(pos[x], pos[y]) for x, y in P.cover_relations()]
        m = len(pos)
    else:
        arcs = P
    above = [[] for _ in range(m)]
    for a, b in arcs:
        above[a].append(b)
    # height[x] = length of every maximal chain from x up; None = not yet known
    height = [None] * m
    for x0 in range(m):
        if height[x0] is not None:
            continue
        stack = [(x0, 0)]
        while stack:
            x, i = stack.pop()
            if i < len(above[x]):
                stack.append((x, i + 1))
                y = above[x][i]
                if height[y] is None:
                    stack.append((y, 0))
                continue
            hs = {height[y] for y in above[x]}
            if len(hs) > 1:
                return False
            height[x] = (hs.pop() + 1) if hs else 0
    return True
