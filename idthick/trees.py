"""Graphical tree posets: the labelled graphical tree posets P_{m,idx}, and
families of trees.

A graphical tree poset is a poset whose Hasse diagram is a tree. Each one on
m elements is identified by the arc tuple of its Hasse diagram after Sage's
canonical relabelling (``canonical_label(algorithm="sage")``), and sorting those keys
fixes idx: ``tree_poset(m, idx)`` is P_{m,idx}, the labelling used in the
database and the papers, and ``tree_index(P)`` inverts it.

The keys are found by enumerating the trees on m vertices and their
orientations. ``_oriented_tree_form`` is a Sage-free canonical form of an
oriented tree (AHU encoding rooted at the centre) that discards isomorphic
orientations before Sage is asked for a label. Enumeration takes about 2 s for
m = 10, 12 s for m = 11 and a minute for m = 12, once per session. For
m <= 13 the result is checked against the published list (a hash), since the
labels depend on Sage's canonical labelling.

``star_poset``, ``binary_tree_poset`` and ``kary_tree_poset`` build star and
complete graphical tree posets on 0, 1, ..., with the root 0 at the bottom.
Sage already covers the rest: ``posets.ChainPoset(n)`` is the path, ``posets.UpDownPoset(n)``
the zigzag 0 < 1 > 2 < 3 ..., and ``P.dual()`` reverses any of them (a star
with its centre on top, a tree with its root on top).
"""

import hashlib
import warnings
from functools import lru_cache
from itertools import product

from sage.all import DiGraph, graphs

from ._posets import _cover_arcs, _poset_from_arcs

__all__ = ["tree_poset",
           "tree_index",
           "tree_posets",
           "is_delta_chain",
           "star_poset",
           "binary_tree_poset",
           "kary_tree_poset"]

# From OEIS: https://oeis.org/A000238 (oriented trees on m vertices)
_TREE_POSET_COUNTS = {1: 1, 2: 1, 3: 3, 4: 8, 5: 27, 6: 91, 7: 350, 8: 1376,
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


def _orientations(edges, m):
    """{canonical arcs: canonical arcs} for the non-isomorphic orientations
    of `edges`. Sage labels only one orientation per isomorphism class."""
    edges = list(edges)
    forms = set()
    out = {}
    for dirs in product((0, 1), repeat=len(edges)):
        arcs = tuple((a, b) if d else (b, a) for (a, b), d in zip(edges, dirs))
        f = _oriented_tree_form(arcs, m)
        if f in forms:
            continue
        forms.add(f)
        key = _canonical_arcs(arcs, m)
        out[key] = key
    return out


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
    """Sorted tuple of canonical arc tuples, one per graphical tree poset on m
    elements."""
    found = set()
    for edges in _trees_for_m(m):
        found.update(_orientations(edges, m))
    keys = tuple(sorted(found))
    want = _KEY_SHA256.get(m)
    if want is not None and _keys_digest(keys) != want:
        warnings.warn("this version of Sage labels the graphical tree posets "
                      "on %d elements differently from the published list, so tree_poset(%d, idx) "
                      "may not match P_{%d,idx} in the database; use "
                      "Database.poset(%d, idx) for the published posets" % (m, m, m, m))
    return keys


# ------------------------------------------------------------ public API
def tree_posets(m):
    """Every graphical tree poset on m elements, in label order: entry idx is
    P_{m,idx}."""
    return [_poset_from_arcs(k, m) for k in _all_keys(int(m))]


def tree_poset(m, index):
    """The index-th (0-based) graphical tree poset on m elements, P_{m,index}.

    EXAMPLES::

        sage: from idthick import tree_poset, tree_index, tree_posets
        sage: P = tree_poset(4, 5); P
        Finite poset containing 4 elements
        sage: tree_index(P)
        5
        sage: len(tree_posets(4))
        8
    """
    keys = _all_keys(int(m))
    if not 0 <= index < len(keys):
        raise IndexError("there are %d graphical tree posets on %d elements; "
                         "index %r is out of range" % (len(keys), m, index))
    return _poset_from_arcs(keys[index], m)


@lru_cache(maxsize=None)
def _form_index(m):
    return {_oriented_tree_form(k, m): i for i, k in enumerate(_all_keys(m))}


def tree_index(P):
    """idx such that tree_poset(m, idx) is isomorphic to the graphical tree
    poset P on m elements."""
    if not P.hasse_diagram().to_undirected().is_tree():
        raise ValueError("not a graphical tree poset: its Hasse diagram is "
                         "not a tree")
    m = len(P)
    return _form_index(m)[_oriented_tree_form(_cover_arcs(P), m)]


def is_delta_chain(P, m=None):
    """Does P satisfy Stanley's delta-chain condition, in the form used here:
    for every x in P, all maximal chains of the principal filter {y >= x}
    have the same length?

    Accepts a Sage poset, or (arcs, m) with arcs the cover relations as
    position pairs (a, b), a < b. Linear in the number of covers.

    EXAMPLES::

        sage: from idthick import is_delta_chain
        sage: is_delta_chain(Poset(([0, 1, 2], [[0, 1], [1, 2]])))
        True
        sage: is_delta_chain(Poset(([0, 1, 2, 3], [[0, 1], [1, 2], [0, 3]])))
        False

    For the local zeta functions this decides the functional equation: it is
    a theorem that the condition implies it, and on all data computed so far
    the converse holds too. The modular engine uses the symmetry that the
    functional equation gives only when this returns True.
    """
    if m is None:
        arcs, m = _cover_arcs(P), len(P)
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


# ------------------------------------------------------------------ families
def star_poset(n: int):
    """The star on n elements: 0 is covered by each of 1, ..., n-1.

    EXAMPLES::

        sage: from idthick import star_poset
        sage: sorted(star_poset(3).cover_relations())
        [[0, 1], [0, 2]]
    """
    return _poset_from_arcs([(0, j) for j in range(1, n)], n)


def kary_tree_poset(k: int, height: int):
    """The complete k-ary tree of the given height, with the root 0 at the
    bottom and i covered by its children k*i + 1, ..., k*i + k (for k = 1,
    the chain on height + 1 elements)."""
    n = sum(k ** h for h in range(height + 1))
    inner = sum(k ** h for h in range(height))
    return _poset_from_arcs([(i, k * i + j) for i in range(inner)
                             for j in range(1, k + 1)], n)


def binary_tree_poset(height: int):
    """The complete binary tree of the given height (2^(height+1) - 1
    elements), with the root 0 at the bottom and i covered by 2i+1 and 2i+2."""
    return kary_tree_poset(2, height)
