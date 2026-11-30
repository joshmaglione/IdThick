# Database

IdThick's database holds precomputed coarse local and topological zeta functions of the graphical tree posets $P_{m,\mathrm{idx}}$ (see [Posets](posets.md#graphical-tree-posets-and-their-labels)). It has two uses:

- **Speed.** When a database is available, `local_zeta_function` and `topological_zeta_function` read a stored function instead of computing it, which takes milliseconds.
- **Exploration.** The data can be searched for patterns and used to test conjectures; see [Exploring the database](database-tutorial.md).

## What the database holds

Every graphical tree poset with at most 13 elements is stored (2,899,885 posets). For each kind and $n$, the functions of all graphical tree posets on $m$ elements are stored wherever a cell is filled (█) below: 6,934,411 entries in all, sharing 4,337,495 distinct functions. Here $m$ runs down the side, next to the number of graphical tree posets on $m$ elements, and $n$ runs across from 1 to 10. This is how [`.print_coverage`](#print_coverage) shows a database.

```text
                local     topological
 m    count   1234567890   1234567890
 1        1   ██████████   ██████████
 2        1   ██████████   ██████████
 3        3   ██████████   ██████████
 4        8   ██████████   ██████████
 5       27   ██████████   ██████████
 6       91   ██████····   ██████████
 7      350   ████······   ██████████
 8     1376   ███·······   ████████··
 9     5743   ██········   ███████···
10    24635   ██········   ██████····
11   108968   ██········   ████······
12   492180   █·········   ██········
13  2266502   ··········   ██········
```

## Getting a database

The database, `IdThick.db`, will be published on Zenodo. `download_database` fetches it and puts it where IdThick looks for it; a database file you already have can be used from anywhere with [`set_database`](#set_database).

## download_database

The `download_database` downloads the database from Zenodo and returns the path of the file, given keyword argument

- `folder`: where to save it. Default: `None`, meaning the data folder `~/.sage/idthick` (more precisely `$DOT_SAGE/idthick`), where the zeta functions and `Database()` look. If you save it anywhere else, point to it with [`set_database`](#set_database) or the environment variable `IDTHICK_DB`.

!!! note
    The database is not published yet. <!-- TODO: remove once it is on Zenodo -->

The download is checked against the checksum Zenodo lists for the file, and the file appears only once it is complete. A file that is already there is not downloaded again.

#### Example (Downloading)

We download the database into the data folder.

```python
sage: it.download_database()
```

## Which database is used

The zeta functions, and `Database()` with no argument, use the first of:

1. the file chosen with `set_database`;
2. the environment variable `IDTHICK_DB`;
3. `IdThick.db` in `~/.sage/idthick`.

A poset is matched by the canonical form of its Hasse diagram, so it is found under any labelling. A stored function is exactly what a computation would return. Anything not stored is computed as usual.

## set_database

The `set_database` chooses the database that the coarse `local_zeta_function` and `topological_zeta_function` read from, given argument

- `path`: a file name; `None` to go back to finding one as above; `False` to turn lookups off. Default: `None`.

#### Example (Turning lookups off)

We turn lookups off, so that the zeta functions are always computed, and then go back to finding a database.

```python
sage: it.set_database(False)
sage: it.database_info()["path"] is None
True
sage: it.set_database(None)
```

## database_info

The `database_info` returns a dict saying which database lookups use and what it holds: its path (`None` if there is none), where IdThick searched, its release, build date and source, the largest $m$ it covers, and its numbers of entries and distinct functions.

#### Example (The database in use)

We look at the database in use.

```python
sage: it.database_info()
{'path': '/Users/you/.sage/idthick/IdThick.db', 'searched': 'set_database(), IDTHICK_DB, then IdThick.db in /Users/you/.sage/idthick', 'release': '1.0', 'built': '2026-11-17', 'source': None, 'largest_m': 13, 'rows': 6934411, 'functions': 4337495}
```

## Database

The `Database` opens a database for reading, given argument

- `path`: the database file. Default: `None`, meaning the file the zeta functions use (see [Which database is used](#which-database-is-used)). If lookups are turned off, it still opens `IDTHICK_DB` or the file in `~/.sage/idthick`.

Opening a database reads nothing into memory: each method asks the file for just what it needs, so even the whole database is quick to use. The file is opened read-only and never changed.

Two keyword arguments recur below:

- `kind`: `'local'` (the coarse local zeta function) or `'topological'` (the coarse topological zeta function). Default: `'local'`.
- `form`: how a function is returned. Default: `'sage'`.
    - `'sage'`: a Sage rational function, in the same ring as `local_zeta_function` or `topological_zeta_function` returns;
    - `'factored'`: the numerator and a `Factorization` of the denominator, as with `factored=True`;
    - `'flint'`: the numerator and denominator as python-flint polynomials;
    - `'raw'`: the numerator as a dict of coefficients and the denominator's factor list, as stored. This is the fastest.

#### Example (Opening)

We open the database that the zeta functions use; the examples below use this `db`.

```python
sage: db = it.Database()
```

## .poset

The `.poset` method returns $P_{m,\mathrm{idx}}$ as a Sage poset, as stored, given arguments

- `m`: the number of elements
- `idx`: the label

#### Example (A tree on four elements)

We read $P_{4,5}$ from the database.

```python
sage: db.poset(4, 5).cover_relations()
[[1, 3], [0, 3], [3, 2]]
```

## .arcs

The `.arcs` method returns the Hasse diagram of $P_{m,\mathrm{idx}}$ as pairs $(a, b)$, $a < b$, on $0, \dots, m-1$, without building a Sage poset, given arguments

- `m`: the number of elements
- `idx`: the label

#### Example (A tree on four elements)

We read the Hasse diagram of $P_{4,5}$.

```python
sage: db.arcs(4, 5)
((0, 3), (1, 3), (3, 2))
```

## .index

The `.index` method returns the label `idx` such that $P$ is isomorphic to $P_{m,\mathrm{idx}}$, where $m$ is the number of elements of $P$, given argument

- `P`: a graphical tree poset

It finds $P$ by the canonical form of its Hasse diagram, as the lookups of the zeta functions do, so unlike [`tree_index`](posets.md#tree_index) it does not first list all graphical tree posets on $m$ elements. It raises `ValueError` if $P$ is not a graphical tree poset, and `KeyError` if the database has no posets on $m$ elements.

#### Example (Labels)

We find the labels of the dual of $P_{4,5}$ and of the chain on twelve elements.

```python
sage: db.index(db.poset(4, 5).dual())
7
sage: db.index(posets.ChainPoset(12))
491488
```

So the dual of $P_{4,5}$ is $P_{4,7}$, and the chain on twelve elements is $P_{12,491488}$. Both answers are immediate, whereas `tree_index` would first spend about a minute listing the 492,180 graphical tree posets on twelve elements.

## .invariant

The `.invariant` method returns the stored zeta function of $P_{m,\mathrm{idx}}$ at `n`, given arguments

- `m`: the number of elements
- `idx`: the label
- `n`: a positive integer

and keyword arguments

- `kind`: `'local'` or `'topological'`. Default: `'local'`.
- `form`: see [above](#database). Default: `'sage'`.

It raises `KeyError` if the function is not stored.

#### Example (Local and topological)

We read the local zeta function of $P_{4,5}$ at $n = 1$, and its topological zeta function at $n = 2$.

```python
sage: db.invariant(4, 5, 1)
1/(t^9 - 2*t^8 + t^7 - t^6 + t^5 + t^4 - t^3 + t^2 - 2*t + 1)
sage: db.invariant(4, 5, 2, kind="topological")
1/(144*s^8 - 372*s^7 + 324*s^6 - 108*s^5 + 12*s^4)
```

#### Example (Forms)

We read the same topological zeta function factored, and as stored.

```python
sage: db.invariant(4, 5, 2, kind="topological", form="factored")
(1/12, s^4 * (s - 1)^2 * (3*s - 1) * (4*s - 1))
sage: db.invariant(4, 5, 2, kind="topological", form="raw")
({0: 1}, (12, 4, [(1, 1, 2), (1, 3, 1), (1, 4, 1)]))
```

In the raw form, the denominator $12s^4(s - 1)^2(3s - 1)(4s - 1)$ is stored as its constant $12$, the power $4$ of $s$, and one triple $(a, b, e)$ for each factor $(bs - a)^e$.

## .poles

The `.poles` method returns the real poles of the stored zeta function with their orders, as a dict `{s: order}` in increasing `s`, given arguments

- `m`: the number of elements
- `idx`: the label
- `n`: a positive integer

and keyword argument

- `kind`: `'local'` or `'topological'`. Default: `'local'`.

The poles are read off the stored denominator, without building the function.

#### Example (Topological)

We read off the poles of the topological zeta function of $P_{4,5}$ at $n = 2$.

```python
sage: db.poles(4, 5, 2, kind="topological")
{Fraction(0, 1): 4, Fraction(1, 4): 1, Fraction(1, 3): 1, Fraction(1, 1): 2}
```

So it has a pole of order $4$ at $s = 0$, simple poles at $s = 1/4$ and $s = 1/3$, and a double pole at $s = 1$.

## .record

The `.record` method returns everything stored about one entry as a dict: the label, `n` and `kind`; the function's id, fingerprint and degrees; the sign of its functional equation (`None` if it has none); and how it was computed (engine, threads, time, date and CPU). It is given arguments

- `m`: the number of elements
- `idx`: the label
- `n`: a positive integer

and keyword argument

- `kind`: `'local'` or `'topological'`. Default: `'local'`.

See [Database file format](database-format.md#the-rows-view) for the fields.

#### Example (A local zeta function)

We look at the record of the local zeta function of $P_{4,5}$ at $n = 2$.

```python
sage: db.record(4, 5, 2)
{'m': 4, 'idx': 5, 'n': 2, 'kind': 'local', 'fn_id': 28, 'fingerprint': 3406757141415083279, 'num_terms': 1, 'num_deg_q': 0, 'num_deg_t': 0, 'den_deg_q': 4, 'den_deg_t': 18, 'fe_sign': 1, 'engine': 'modular', 'threads': 1, 'elapsed': 0.0015256404876708984, 'cpu': 0.0015259999999999996, 'computed_at': '2026-09-23 11:05:37', 'cpu_model': 'Apple M2'}
```

## .rows

The `.rows` method goes through the stored entries one at a time, as dicts with the same fields as [`.record`](#record), given keyword arguments

- `kind`: `'local'`, `'topological'`, or `None` for both. Default: `None`.
- `m`: only posets with `m` elements, or `None` for all. Default: `None`.
- `n`: only this `n`, or `None` for all. Default: `None`.

Only the entries asked for are read, so even the whole database can be gone through without filling memory. `pandas.DataFrame(db.rows(...))` turns a selection into a table.

#### Example (A selection)

We look at the first topological entry for $m = 4$ and $n = 2$, and count the topological entries for $m = 6$ and $n = 2$.

```python
sage: r = next(db.rows(kind="topological", m=4, n=2))
sage: r["idx"], r["fn_id"], r["den_deg_t"]
(0, 63868, 11)
sage: sum(1 for r in db.rows(kind="topological", m=6, n=2))
91
```

## .coverage

The `.coverage` method returns what is stored, as a dict `{(kind, m, n): (entries stored, graphical tree posets on m elements)}`. In `IdThick.db` the two numbers are equal wherever anything is stored.

#### Example (Four elements)

We look up how many topological zeta functions are stored for $m = 4$ and $n = 2$.

```python
sage: cov = db.coverage()
sage: cov["topological", 4, 2]
(8, 8)
```

So all eight graphical tree posets on four elements are stored.

## .print_coverage

The `.print_coverage` method prints what is stored as a grid: $m$ down the side, with the number of graphical tree posets on $m$ elements, $n$ across, and for each kind one glyph per cell showing how much of it is stored. Cells that are not complete are listed underneath with exact counts. Terminals that cannot show the shaded blocks get ASCII instead. It is given keyword argument

- `layout`: `'dense'` (one run of glyphs per kind, the narrowest), `'split'` (two spaced-out grids side by side) or `'paired'` (both kinds in one two-character cell). Default: `'dense'`.

#### Example (The whole database)

We print what the database holds.

```python
sage: db.print_coverage()
coverage  /Users/you/.sage/idthick/IdThick.db  (release 1.0)
█ 100  ▓ 67-99  ▒ 34-66  ░ 1-33  · none
columns are n = 1..10, left to right

                local     topological
 m    count   1234567890   1234567890
 1        1   ██████████   ██████████
 2        1   ██████████   ██████████
 3        3   ██████████   ██████████
 4        8   ██████████   ██████████
 5       27   ██████████   ██████████
 6       91   ██████····   ██████████
 7      350   ████······   ██████████
 8     1376   ███·······   ████████··
 9     5743   ██········   ███████···
10    24635   ██········   ██████····
11   108968   ██········   ████······
12   492180   █·········   ██········
13  2266502   ··········   ██········

all stored cells complete

6934411 invariants stored (4337495 distinct functions, 51.7 days of computing)
```

## .same_function

The `.same_function` method returns the other entries, as `(m, idx, n)`, whose stored function is exactly the same as that of $P_{m,\mathrm{idx}}$ at `n`, given arguments

- `m`: the number of elements
- `idx`: the label
- `n`: a positive integer

and keyword argument

- `kind`: `'local'` or `'topological'`. Default: `'local'`.

#### Example (A coincidence)

We find the entries whose topological zeta function is the same as that of $P_{4,5}$ at $n = 1$.

```python
sage: db.same_function(4, 5, 1, kind="topological")
[(4, 7, 1)]
```

So $P_{4,5}$ and its dual $P_{4,7}$ have the same topological zeta function at $n = 1$.

## .check

The `.check` method tests a property on every stored entry of a selection and returns the entries, as `(m, idx, n)`, where it fails, given argument

- `predicate`: a function of `(P, n, m, idx, Z)`, where `P` is the poset and `Z` the stored function, returning `True` or `False`

and keyword arguments

- `kind`: `'local'` or `'topological'`. Default: `'local'`.
- `m`: only posets with `m` elements, or `None` for all. Default: `None`.
- `n`: only this `n`, or `None` for all. Default: `None`.

#### Example (Non-zero)

We check that every topological zeta function stored for $m = 5$ and $n = 1$ is non-zero.

```python
sage: db.check(lambda P, n, m, idx, Z: Z != 0, kind="topological", m=5, n=1)
[]
```

There are no counterexamples.

## .function

The `.function` method returns a stored function by its id, the `fn_id` field of [`.rows`](#rows) and [`.record`](#record), given argument

- `fn_id`: the function's id

and keyword argument

- `form`: see [above](#database). Default: `'sage'`.

Many posets share a function, so working by id avoids repeating work.

#### Example (By id)

We read the function of the first topological entry for $m = 4$ and $n = 2$ by its id.

```python
sage: r = next(db.rows(kind="topological", m=4, n=2))
sage: db.function(r["fn_id"])
(180*s^3 - 140*s^2 + 35*s - 3)/(2880*s^11 - 10128*s^10 + 14720*s^9 - 11508*s^8 + 5240*s^7 - 1392*s^6 + 200*s^5 - 12*s^4)
```

## .function_poles

The `.function_poles` method returns the real poles of a stored function by its id, as for [`.poles`](#poles), given argument

- `fn_id`: the function's id

#### Example (By id)

We read off the poles of the same function as in the [`.function`](#function) example.

```python
sage: db.function_poles(r["fn_id"])
{Fraction(0, 1): 4, Fraction(1, 4): 1, Fraction(1, 3): 2, Fraction(1, 2): 2, Fraction(3, 5): 1, Fraction(1, 1): 1}
```

## .conn

The `.conn` attribute is the underlying SQLite connection, for your own SQL queries. The tables are described in [Database file format](database-format.md).

#### Example (Counting in SQL)

We count the local entries for $m = 6$, for each $n$.

```python
sage: db.conn.execute("SELECT n, count(*) FROM rows WHERE kind = 'local' AND m = 6 GROUP BY n").fetchall()
[(1, 91), (2, 91), (3, 91), (4, 91), (5, 91), (6, 91)]
```

So for $m = 6$ the local zeta functions are stored for $n \leqslant 6$.

## .close

The `.close` method closes the database. A database can also be used in a `with` block, which closes it at the end.

#### Example (A with block)

We read one function inside a `with` block.

```python
sage: with it.Database() as db:
....:     Z = db.invariant(4, 5, 1)
```
