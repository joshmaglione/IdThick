"""Bounded P-partitions: the P-partitions of a poset P with values in {0, ..., n}.

They are enumerated in C (``_kernel.c``) straight from the cover relations of
P, at a cost proportional to their number; ``bounded_P_partitions`` returns
them as a sorted list of tuples.

The C contexts behind the zeta functions are cached on the shape of P. Large
ones are big (a topological lattice with 3.7M points holds about 0.7 GB), so
the cache keeps at most 16 contexts and about ``IDTHICK_CACHE_MB`` megabytes
(default 1024), least recently used out first; ``clear_cache()`` empties it.
"""

import os
from collections import OrderedDict, namedtuple
from functools import lru_cache, wraps

import numpy as np

from . import _kernel
from .poset_families import _cover_arcs, _gap_factors, _in_out_sets

__all__ = ["bounded_P_partitions",
           "clear_cache"]


def _cover_positions(P):
    """The cover relations of P as index pairs into P._elements."""
    return _cover_arcs(P)


# Contexts of large lattices are big (a topological m = 7, n = 10 lattice with
# 3.7M points holds about 0.7 GB), so the cache is bounded by memory as well as
# by count: at most 16 contexts and about IDTHICK_CACHE_MB megabytes
# (default 1024), least recently used out first. The newest context is always
# kept, however large, so repeated calls on one poset do not rebuild it.
CACHE_BYTES = int(float(os.environ.get("IDTHICK_CACHE_MB", 1024)) * 2 ** 20)
_CacheInfo = namedtuple("CacheInfo", ["hits", "misses", "maxsize", "currsize", "nbytes"])


def _context_cache(maxsize):
    def decorate(build):
        store = OrderedDict()
        stats = {"hits": 0, "misses": 0}

        @wraps(build)
        def cached(m, arcs, n, mode):
            key = (m, arcs, n, mode)
            ctx = store.get(key)
            if ctx is not None:
                store.move_to_end(key)
                stats["hits"] += 1
                return ctx
            stats["misses"] += 1
            ctx = build(m, arcs, n, mode)
            store[key] = ctx
            while len(store) > 1 and (len(store) > maxsize or
                                      sum(c.nbytes() for c in store.values()) > CACHE_BYTES):
                store.popitem(last=False)
            return ctx

        def cache_clear():
            store.clear()
            stats.update(hits=0, misses=0)

        cached.cache_clear = cache_clear
        cached.cache_info = lambda: _CacheInfo(stats["hits"], stats["misses"], maxsize, len(store),
                                               sum(c.nbytes() for c in store.values()))
        return cached
    return decorate


@_context_cache(maxsize=16)
def _lattice_context(m, arcs, n, mode):
    """The C context of the lattice of (P, n) (cached on the shape of P).
    mode 0: p-adic pairs, 1: topological covers, 2: points only."""
    D, Nm, Np = _in_out_sets(arcs, m)
    return _kernel.Context(m, n, arcs, _gap_factors(D, Nm, Np), mode)


@lru_cache(maxsize=8)
def _lattice_tuples(m, covers, n, lattice):
    if n == 0:                          # the box is one point: bottom = top
        return [(0,) * m] if lattice else []
    ctx = _lattice_context(m, covers, n, 2)
    V, S, XI, code = ctx.points()
    V = V[np.argsort(code, kind="stable")]
    parts = [tuple(int(x) for x in row) for row in V]
    if lattice:
        parts = [(0,) * m] + parts + [(n,) * m]
    return parts


def bounded_P_partitions(P, n, lattice=False):
    """The P-partitions of P bounded by n: the tuples v with entries in
    {0, ..., n}, indexed like ``list(P)``, with v[x] >= v[y] for every cover
    x < y of P.

    A sorted list. Unless ``lattice`` is set, the all-zero and all-n tuples
    (the bottom and top of the lattice) are left out.

    EXAMPLES::

        sage: from idthick import bounded_P_partitions
        sage: P = Poset(([0, 1], [[0, 1]]))
        sage: bounded_P_partitions(P, 2)
        [(1, 0), (1, 1), (2, 0), (2, 1)]
    """
    return list(_lattice_tuples(len(P), _cover_positions(P), int(n), bool(lattice)))


def clear_cache():
    """Forget the cached lattice points and contexts."""
    _lattice_tuples.cache_clear()
    _lattice_context.cache_clear()
