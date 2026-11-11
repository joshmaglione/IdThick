"""Many invariants at once.

Where the cores go. There are two levels of parallelism and they suit
different workloads:

* inside one invariant, the C kernel spreads its evaluation points over
  ``threads`` pthreads -- the only way to put several cores on a single large
  row (the m = 10, n = 2 star is one job of ~100,000 evaluations);
* across invariants, independent (P, n) jobs run in separate processes -- the
  right choice when there are many small rows, where one thread per job
  wastes nothing on synchronisation.

``compute_many`` does both: jobs below ``big`` lattice points run in
``ncpus`` forked worker processes with one kernel thread each (grouped into
chunks so the per-fork cost is paid once per chunk, not per row); jobs at or
above it run afterwards one at a time in this process with ``ncpus``
threads. Forking uses Sage's own ``parallel``.
"""

from sage.parallel.decorate import parallel

from ._kernel import default_threads
from .poset_families import _cover_arcs
from .gen_functions import _lattice_context
from .gen_functions_fast import local_zeta_function

__all__ = ["compute_many"]


def _normalise(jobs):
    out = []
    for j in jobs:
        if len(j) == 2:
            P, n = j
            key = None
        else:
            key, P, n = j
        out.append((key, P, int(n)))
    return out


def compute_many(jobs, function=None, ncpus=None, big=4000, verbose=False, **kwds):
    """Yield (key, n, Z) for every job, as results arrive (not in order).

    INPUT:

    - ``jobs`` -- iterable of (P, n) or (key, P, n); key defaults to None
    - ``function`` -- local_zeta_function (the default),
      topological_zeta_function, P_Igusa or reduced_zeta_function
    - ``ncpus`` -- processes and threads to use (default: all cores)
    - ``big`` -- jobs with at least this many lattice points run afterwards,
      one at a time with ``ncpus`` threads; smaller ones share the cores as
      separate processes with one thread each
    - other keywords (``fine``, ``engine``, ``seed``, ...) go to ``function``

    EXAMPLES::

        sage: from IdThick import compute_many, topological_zeta_function, tree_posets
        sage: jobs = [((3, i), P, 2) for i, P in enumerate(tree_posets(3))]
        sage: out = sorted(compute_many(jobs, topological_zeta_function, ncpus=1))
        sage: [key for key, n, Z in out]
        [(3, 0), (3, 1), (3, 2)]
    """
    if "threads" in kwds:
        raise ValueError("compute_many sets the threads itself; use ncpus")
    f = function or local_zeta_function
    ncpus = int(ncpus or default_threads())
    jobs = _normalise(jobs)
    small, large = [], []
    for key, P, n in jobs:
        size = _lattice_context(len(P), _cover_arcs(P), n, 2).npoints
        (large if size >= big else small).append((key, P, n))
    if verbose:
        print("compute_many: %d small job(s) over %d processes, %d large job(s) "
              "with %d threads each" % (len(small), ncpus, len(large), ncpus))
    if small:
        if ncpus == 1:
            for key, P, n in small:
                yield key, n, f(P, n, threads=1, **kwds)
        else:
            nchunks = min(len(small), 8 * ncpus)
            chunks = [small[i::nchunks] for i in range(nchunks)]

            @parallel(p_iter="fork", ncpus=ncpus)
            def _run(i):
                return [(key, n, f(P, n, threads=1, **kwds))
                        for key, P, n in chunks[i]]

            for _args, res in _run(list(range(nchunks))):
                if not isinstance(res, list):
                    raise RuntimeError("a worker process failed (got %r); rerun "
                                       "with ncpus=1 to see the error" % (res,))
                for item in res:
                    yield item
    for key, P, n in large:
        if verbose:
            print("  large job %r (n = %d)" % (key, n))
        yield key, n, f(P, n, threads=ncpus, **kwds)
