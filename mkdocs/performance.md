# Performance and configuration

## Engines

Two engines compute the rational functions; the `engine` option of each [rational function](rational-functions.md) chooses between them.

- **`'modular'`**: the computation runs in C on numbers modulo primes below $2^{31}$, with vector instructions and several threads, and the rational function is reconstructed from its values. It handles the coarse versions only (i.e. `fine = False`). Every result is checked at random points modulo a prime that played no part in computing it. If the reconstruction cannot be completed, `ReconstructionError` is raised.
- **`'flint'`**: exact rational functions over FLINT, with denominators kept as products of known factors.

With `engine='auto'` (the default), IdThick uses the modular engine when it applies and the computation is not tiny, and the flint engine otherwise. Both return the same rational function.

`verbose=True` shows the size of the computation and the engine chosen:

```python
sage: P = it.tree_poset(3, 0)
sage: it.topological_zeta_function(P, 2, verbose=True, database=False)
|L| = 12, 18 covers, 4 signatures; engine flint
(4*s - 1)/(36*s^7 - 84*s^6 + 69*s^5 - 24*s^4 + 3*s^3)
sage: Z = it.topological_zeta_function(it.star_poset(5), 3, verbose=True, database=False)
|L| = 352, 1109 covers, 20 signatures; engine modular
probe 1 (p = 2147483647)
  T line: 53 points, deg 12 / 27
probe 2 (p = 2147483629)
  T line: 51 points, deg 12 / 27
denominator: (1 T - 0)^5 (1 T - 1)^6 (2 T - 1)^3 (3 T - 1)^1 (4 T - 1)^1 (5 T - 1)^1 (1 T - 2)^1 (3 T - 2)^3 (5 T - 2)^1 (5 T - 4)^1 (7 T - 5)^1 (7 T - 8)^1 (9 T - 8)^1 (11 T - 8)^1
numerator bidegree (0, 12)
numerator grid: plain, 1 x 13 (plain would be 1 x 13)
  prime 1: not yet (13 nonzero coefficients, 31 bits)
  prime 2: rational lift verified
```

When a database is available, the local and topological zeta functions are read from it if stored, which is faster than either engine; `verbose=True` then says so.

## Threads

The modular engine spreads its work over `threads` threads, by default every core this process may use, or the number in the environment variable `IDTHICK_THREADS`. The flint engine uses one core.

## compute_many

The `compute_many` computes many rational functions at once and yields `(key, n, Z)` for every job, as the results arrive (not in order), given argument

- `jobs`: an iterable of `(P, n)` or `(key, P, n)`; `key` is anything you like, and is `None` if left out

and keyword arguments

- `function`: `local_zeta_function`, `topological_zeta_function`, `forest_P_Igusa` or `reduced_zeta_function`. Default: `None`, meaning `local_zeta_function`.
- `ncpus`: how many processes and threads to use. Default: `None`, meaning every core.
- `big`: jobs whose lattice of bounded $P$-partitions has at least this many points run afterwards, one at a time with `ncpus` threads. Default: `4000`.
- `verbose`: if true, print how the jobs were split. Default: `False`.

Any other keyword (`fine`, `engine`, `seed`, ...) is passed to `function`; `threads` cannot be given, since `compute_many` sets it.

Small jobs run in separate processes with one thread each, which keeps every core busy even when each job is tiny (and the flint engine, which uses one core, would otherwise leave the rest idle). Large jobs then run one at a time, each with every core.

#### Example (Graphical tree posets on three elements)

We compute the topological zeta functions of the three graphical tree posets on three elements at $n = 2$, keyed by their labels.

```python
sage: jobs = [((3, i), P, 2) for i, P in enumerate(it.tree_posets(3))]
sage: sorted(it.compute_many(jobs, it.topological_zeta_function))
[((3, 0), 2, (4*s - 1)/(36*s^7 - 84*s^6 + 69*s^5 - 24*s^4 + 3*s^3)),
 ((3, 1), 2, 1/(9*s^6 - 21*s^5 + 15*s^4 - 3*s^3)),
 ((3, 2), 2, 1/(36*s^6 - 66*s^5 + 36*s^4 - 6*s^3))]
```

## clear_cache

The `clear_cache` forgets the cached data behind recent computations.

IdThick keeps the C kernel's data for the posets it has worked on recently, so repeated calls on the same poset do not rebuild it. Large ones are big (a topological computation with 3.7 million lattice points holds about 0.7 GB), so the cache keeps at most 16 of them and about 1 GB in all, the least recently used going first; the environment variable `IDTHICK_CACHE_MB` sets the size in megabytes.

#### Example (Emptying the cache)

We empty the cache.

```python
sage: it.clear_cache()
```

## The C kernel

The C kernel is compiled with your C compiler the first time it is needed, and cached. It is compiled for the processor it runs on, so each kind of CPU gets its own build, and a new version of IdThick builds afresh.

- The build is saved in `$XDG_CACHE_HOME/idthick` if that variable is set, and in `~/.cache/idthick` otherwise. Set `IDTHICK_BUILD_DIR` to put it elsewhere.
- Set `CC` to choose the compiler; the default is `cc`. If it fails, IdThick says so and shows the compiler's errors. On macOS, the compiler comes with the Xcode Command Line Tools.

## Environment variables

| Variable | Effect |
| --- | --- |
| `IDTHICK_DB` | the database to use, unless `set_database` chose one |
| `IDTHICK_THREADS` | the default number of threads for the modular engine |
| `IDTHICK_CACHE_MB` | the size of the computation cache, in megabytes (default 1024) |
| `IDTHICK_BUILD_DIR` | where the compiled C kernel is kept |
| `CC` | the C compiler used to build the kernel |
| `DOT_SAGE` | Sage's own folder; databases are looked for in `$DOT_SAGE/idthick` |
| `XDG_CACHE_HOME` | the cache folder, if set, for the compiled kernel |
