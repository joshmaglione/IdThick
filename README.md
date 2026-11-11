# IdThick

Representation zeta functions of id-thick representations of forest quivers for SageMath.

## Dependencies

You need SageMath and a C compiler.  Optional extras:

* `python-flint` makes the exact engine much faster:
  
    sage -pip install python-flint`
  
* `zstandard` is needed to read the database on Python < 3.14:
  `sage -pip install zstandard`.

## Installation

To install IdThick, run

    sage 

The C kernel (`_kernel.c`) is compiled the first time a computation needs it and cached, under a name that changes with the source and the machine. The cache is the package's `_build` folder if it is writable, otherwise `~/.cache/IdThick`; set `IDTHICK_BUILD_DIR` to choose another, and `CC` to choose the compiler. `IdThick.build_kernel(verbose=True)` compiles it up front.

## Quick start

```python
sage: import IdThick as it
sage: P = it.tree_poset(2, 0)                 # P_{2,0}, the chain with 2 elements
sage: it.local_zeta_function(P, 1)
1/(t^3 - t^2 - t + 1)
sage: it.topological_zeta_function(P, 1)
1/(2*s^2)
sage: it.P_Igusa(P, 1)
1/(T^2 - 2*T + 1)
```

Every function takes `fine=False`, `engine='auto'`, `threads=None`, `seed=None`,
`factored=False` and `verbose=False`; `local_zeta_function` and
`topological_zeta_function` also take `database=True` (see below).
`factored=True` returns the numerator and a `Factorization` of the
denominator instead of the quotient, without multiplying the denominator out
(modular and flint engines); for large fine functions that saves much of the
time.

## Engines

* `'modular'`: the recursion runs in C on numbers modulo primes below 2³¹, with
  SIMD and pthreads, and the rational function is reconstructed from its
  values. Coarse versions only. Every result is checked at random points
  modulo a prime that played no part in computing it.
* `'flint'`: exact rational functions over FLINT (needs `python-flint`).
* `'sage'`: the same exact recursion in Sage's fraction field.

`engine='auto'` uses the modular engine when it applies and the lattice is not
tiny, otherwise `flint` if it is installed, otherwise `sage`. All engines
return the same canonical pair N/D: integer coefficients, no common integer
factor, and a denominator with positive leading coefficient.

`threads` (default: every core, or `IDTHICK_THREADS`) is how many threads the
modular engine uses for one computation. For many computations at once,
`compute_many(jobs, function, ncpus=...)` runs small jobs in separate
processes with one thread each and large ones one at a time with every core.
Lattice contexts are cached (at most 16, and about `IDTHICK_CACHE_MB`
megabytes, default 1024); `clear_cache()` empties the cache.

## What else is included

* **Tree posets.** `tree_poset(m, idx)` is P_{m,idx}, the idx-th tree poset on
  m elements in the labelling used by the database. `tree_index(P)` inverts
  it, `tree_posets(m)` lists them all (`TREE_POSET_COUNTS[m]` of them), and
  `is_delta_chain(P)` tests the δ-chain condition. Labels depend on Sage's
  canonical labelling; for m ≤ 13 the enumeration is checked against the
  published list and a warning is raised if they differ.
* **Lattice points.** `lattice_points(P, n)` (a Sage poset) and
  `lattice_point_tuples(P, n)`.
* **Quiver Grassmannians.** `quiver_grassmannian_poincare_polynomial(F, m, n, d)`
  for a forest quiver F, and the families `path_quiver`, `zigzag_quiver`,
  `star_quiver`, `dual_star_quiver`, `binary_tree_quiver`, `kary_tree_quiver`;
  `networkx_to_poset` and `poset_to_networkx` convert between quivers and
  posets. `euler_ringel_form(P, n, v)` evaluates the Euler–Ringel form.
* **The database.** `Database(path)` reads a database of precomputed
  invariants, read-only (see also the next section):

  ```python
  sage: db = it.Database("IdThick.db")
  sage: db.invariant(10, 24316, 2)                       # local zeta function
  sage: db.invariant(10, 24316, 2, kind="topological")
  sage: db.poles(10, 24316, 2)                           # {s: order}
  sage: db.poset(10, 24316), db.record(10, 24316, 2)     # the poset; time, machine, ...
  ```

## Precomputed database

The coarse local and topological zeta functions of the tree posets have been
computed for a large range of m and n and stored in a database (a lite file
with the most expensive results, and a full one). When a database is found,
`local_zeta_function` and `topological_zeta_function` read a stored function
instead of computing it, which takes milliseconds:

```python
sage: it.database_info()                     # which file, and what it holds
sage: it.local_zeta_function(P, 3)           # read from the database if stored
sage: it.local_zeta_function(P, 3, database=False)    # always compute
```

The file is found, in this order, from `it.set_database(path)`
(`it.set_database(False)` turns lookups off), the environment variable
`IDTHICK_DB`, and `IdThick-full.db` or `IdThick-lite.db` in the folder
`$DOT_SAGE/IdThick` (usually `~/.sage/IdThick`). A poset is matched by the
canonical form of its Hasse diagram, so it is found under any labelling; the
answer is exactly the canonical pair a computation would give. Anything not
stored is computed as usual. Lookups happen only with `engine='auto'` and
`fine=False`: naming an engine always computes.

## Tests

    sage -t --force-lib src/IdThick          # doctests
    sage -python tests/test_public.py        # test suite (or: sage -python -m pytest tests)

With `IDTHICK_DB` set to a database file, the test suite also checks the tree
labels against the stored posets, recomputes a sample of the stored rows that
take under 2 CPU seconds, and checks lookups through relabelled posets.

## Licence

Not chosen yet.
