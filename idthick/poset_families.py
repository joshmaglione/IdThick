"""Families of forest posets, and the forest data the zeta functions run on.

``star_poset``, ``binary_tree_poset`` and ``kary_tree_poset`` build star and
complete tree posets on 0, 1, ..., with the root 0 at the bottom. Sage already
covers the rest: ``posets.ChainPoset(n)`` is the path, ``posets.UpDownPoset(n)``
the zigzag 0 < 1 > 2 < 3 ..., and ``P.dual()`` reverses any of them (a star
with its centre on top, a tree with its root on top).

The (D, N^-, N^+) decomposition of a forest (one root per component, and the
edges pointing towards and away from the roots) is what the zeta functions run
on; ``_in_out_sets`` reads it straight off the cover relations of a Sage poset.
"""

from .trees import _poset_from_arcs

__all__ = ["star_poset",
           "binary_tree_poset",
           "kary_tree_poset"]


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


# ------------------------------------------------------------- fast direct
def _cover_arcs(P):
    """Cover relations of P as position pairs (a, b), a < b in P, so that a
    P-partition v satisfies v[a] >= v[b]. Positions index P._elements."""
    index = {x: i for i, x in enumerate(P._elements)}
    return tuple(sorted((index[x], index[y]) for x, y in P.cover_relations()))


def _in_out_sets(P_or_arcs, m=None):
    """(D, N_minus, N_plus) for the dual Hasse diagram of P, in positions.

    Accepts a Sage poset or (arcs, m) with arcs as from _cover_arcs. The dual
    digraph has an edge b -> a for every cover a < b; each component is
    rooted at its smallest position, and a non-root vertex c reached from u
    goes to N^+ as (u, c) if the edge is u -> c and to N^- as (u, c) if it is
    c -> u.
    """
    if m is None:
        arcs = _cover_arcs(P_or_arcs)
        m = len(P_or_arcs)
    else:
        arcs = P_or_arcs
    out_e = [[] for _ in range(m)]
    in_e = [[] for _ in range(m)]
    for a, b in arcs:                      # dual edge b -> a
        out_e[b].append(a)
        in_e[a].append(b)
    seen = [False] * m
    D, Nm, Np = [], [], []
    for root in range(m):
        if seen[root]:
            continue
        D.append(root)
        seen[root] = True
        stack = [root]
        while stack:
            u = stack.pop()
            for c in out_e[u]:
                if not seen[c]:
                    seen[c] = True
                    Np.append((u, c))
                    stack.append(c)
            for c in in_e[u]:
                if not seen[c]:
                    seen[c] = True
                    Nm.append((u, c))
                    stack.append(c)
    if len(D) + len(Nm) + len(Np) != m:
        raise ValueError("the Hasse diagram is not a forest")
    return D, Nm, Np


def _gap_factors(D, N_minus, N_plus):
    """The q-binomial factors of a gap u |> v as (type, i, j):
    type 0 (x, -): [u_x, v_x];  type 1 (p, w): [u_p - v_w, u_w - v_w];
    type 2 (p, z): [u_z - v_p, v_z - v_p]."""
    return ([(0, x, 0) for x in D] + [(1, p, w) for p, w in N_minus]
            + [(2, p, z) for p, z in N_plus])
