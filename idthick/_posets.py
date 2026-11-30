"""Low-level poset helpers shared by the rest of the package.

``_poset_from_arcs`` builds a poset from its Hasse diagram, ``_cover_arcs``
reads the Hasse diagram of a poset as position pairs, ``_check_forest``
checks that it is a forest, ``_positive_n`` that n is a positive integer,
and ``_in_out_sets``
gives the (D, N^-, N^+) decomposition of a forest (one root per component,
and the edges pointing towards and away from the roots) that the zeta
functions run on; ``_gap_factors`` turns it into the q-binomial factors of a
gap.
"""

from sage.all import Poset, ZZ


def _poset_from_arcs(arcs, m):
    """The poset whose Hasse diagram is `arcs` on 0..m-1."""
    return Poset((list(range(m)), [list(a) for a in arcs]), cover_relations=True)


def _cover_arcs(P):
    """Cover relations of P as position pairs (a, b), a < b in P, so that a
    P-partition v satisfies v[a] >= v[b]. Positions index P._elements."""
    index = {x: i for i, x in enumerate(P._elements)}
    return tuple(sorted((index[x], index[y]) for x, y in P.cover_relations()))


def _positive_n(n):
    """n as a Python int; raise ValueError unless n is a positive integer."""
    if n not in ZZ or n < 1:
        raise ValueError("n must be a positive integer, not %r" % (n,))
    return int(n)


def _check_forest(P):
    """Raise ValueError unless P is a graphical forest poset, that is, its
    Hasse diagram is a forest."""
    if not P.hasse_diagram().to_undirected().is_forest():
        raise ValueError("not a graphical forest poset: its Hasse diagram "
                         "is not a forest")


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
    return D, Nm, Np


def _gap_factors(D, N_minus, N_plus):
    """The q-binomial factors of a gap u |> v as (type, i, j):
    type 0 (x, -): [u_x, v_x];  type 1 (p, w): [u_p - v_w, u_w - v_w];
    type 2 (p, z): [u_z - v_p, v_z - v_p]."""
    return ([(0, x, 0) for x in D] + [(1, p, w) for p, w in N_minus]
            + [(2, p, z) for p, z in N_plus])
