# Database

IdThick's databases hold precomputed coarse local and topological zeta functions of the tree posets $P_{m,\mathrm{idx}}$ (see [Posets](posets.md#tree-posets-and-their-labels)). They have two uses:

- **Speed.** When a database is available, `local_zeta_function` and `topological_zeta_function` read a stored function instead of computing it, which takes milliseconds.
- **Exploration.** The data can be searched for patterns and used to test conjectures; see [Exploring the database](database-tutorial.md).

There are two databases: the full one, with every computed function, and a smaller lite one. <!-- TODO: what the lite database holds -->

## What the full database holds

Every tree poset with at most 13 elements is stored (2,899,885 posets). For each kind and $n$, the functions of all tree posets on $m$ elements are stored wherever a cell is filled (█) below: 6,934,411 entries in all, sharing 4,337,495 distinct functions. Here $m$ runs down the side, next to the number of tree posets on $m$ elements, and $n$ runs across from 1 to 10. This is how [`.print_coverage`](#print_coverage) shows a database.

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

The databases will be published on Zenodo. `download_database` fetches one and puts it where IdThick looks for it; a database you already have can be used from anywhere with [`set_database`](#set_database).

## download_database

Downloads the lite or full database from Zenodo and returns the path of the file.

!!! note
    The databases are not published yet. <!-- TODO: remove once they are on Zenodo -->

- `which`: `'lite'` or `'full'`. Default: `'lite'`.
- `folder`: where to save it. Default: `None`, meaning the data folder `~/.sage/idthick` (more precisely `$DOT_SAGE/idthick`), where the zeta functions and `Database()` look. If you save it anywhere else, point to it with [`set_database`](#set_database) or the environment variable `IDTHICK_DB`.

The download is checked against the checksum Zenodo lists for the file, and the file appears only once it is complete. A file that is already there is not downloaded again.

### Example

```python
sage: import idthick as it
sage: it.download_database("lite")
```

## Which database is used

The zeta functions, and `Database()` with no argument, use the first of:

1. the file chosen with `set_database`;
2. the environment variable `IDTHICK_DB`;
3. `IdThick-full.db`, then `IdThick-lite.db`, in `~/.sage/idthick`.

A poset is matched by the canonical form of its Hasse diagram, so it is found under any labelling. A stored function is exactly what a computation would return. Anything not stored is computed as usual.

## set_database

Chooses the database that the coarse `local_zeta_function` and `topological_zeta_function` read from.

- `path`: a file name; `None` to go back to finding one as above; `False` to turn lookups off. Default: `None`.

### Example

```python
sage: import idthick as it
sage: it.set_database(False)                 # always compute
sage: it.database_info()["path"] is None
True
sage: it.set_database(None)                  # back to finding one
```

## database_info

Returns a dict saying which database lookups use and what it holds: its path (`None` if there is none), where IdThick searched, its release, build date and source, the largest $m$ it covers, and its numbers of entries and distinct functions.

### Example

```python
sage: import idthick as it
sage: it.database_info()
{'path': '/Users/you/.sage/idthick/IdThick-full.db', 'searched': 'set_database(), IDTHICK_DB, then IdThick-full.db and IdThick-lite.db in /Users/you/.sage/idthick', 'release': '1.0', 'built': '2026-11-17', 'source': None, 'largest_m': 13, 'rows': 6934411, 'functions': 4337495}
```

## Database

Opens a database for reading.

- `path`: the database file. Default: `None`, meaning the file the zeta functions use (see [Which database is used](#which-database-is-used)). If lookups are turned off, it still opens `IDTHICK_DB` or the file in `~/.sage/idthick`.

Opening a database reads nothing into memory: each method asks the file for just what it needs, so even the full database is quick to use. The file is opened read-only and never changed.

Two arguments recur below:

- `kind`: `'local'` (the coarse local zeta function) or `'topological'` (the coarse topological zeta function). Default: `'local'`.
- `form`: how a function is returned. Default: `'sage'`.
    - `'sage'`: a Sage rational function, in the same ring as `local_zeta_function` or `topological_zeta_function` returns;
    - `'factored'`: the numerator and a `Factorization` of the denominator, as with `factored=True`;
    - `'flint'`: the numerator and denominator as python-flint polynomials;
    - `'raw'`: the numerator as a dict of coefficients and the denominator's factor list, as stored. This is the fastest.

### Example

```python
sage: import idthick as it
sage: db = it.Database()
```

## .poset

Returns $P_{m,\mathrm{idx}}$ as a Sage poset, as stored.

- `m`, `idx`: the label.

### Example

```python
sage: db.poset(4, 5).cover_relations()
[[1, 3], [0, 3], [3, 2]]
```

## .arcs

Returns the Hasse diagram of $P_{m,\mathrm{idx}}$ as pairs $(a, b)$, $a < b$, on $0, \dots, m-1$, without building a Sage poset.

- `m`, `idx`: the label.

### Example

```python
sage: db.arcs(4, 5)
((0, 3), (1, 3), (3, 2))
```

## .invariant

Returns the stored zeta function of $P_{m,\mathrm{idx}}$ at `n`. Raises `KeyError` if it is not stored.

- `m`, `idx`: the label.
- `n`: a positive integer.
- `kind`: `'local'` or `'topological'`. Default: `'local'`.
- `form`: see [above](#database). Default: `'sage'`.

### Example

```python
sage: db.invariant(4, 5, 1)
1/(t^9 - 2*t^8 + t^7 - t^6 + t^5 + t^4 - t^3 + t^2 - 2*t + 1)
sage: db.invariant(4, 5, 2, kind="topological")
1/(144*s^8 - 372*s^7 + 324*s^6 - 108*s^5 + 12*s^4)
sage: db.invariant(4, 5, 2, kind="topological", form="factored")
(1/12, s^4 * (s - 1)^2 * (3*s - 1) * (4*s - 1))
sage: db.invariant(4, 5, 2, kind="topological", form="raw")
({0: 1}, (12, 4, [(1, 1, 2), (1, 3, 1), (1, 4, 1)]))
```

## .poles

Returns the real poles of the stored zeta function, with their orders, as a dict `{s: order}` in increasing `s`. The poles are read off the stored denominator, without building the function.

- `m`, `idx`, `n`, `kind`: as for [`.invariant`](#invariant).

### Example

```python
sage: db.poles(4, 5, 2, kind="topological")
{Fraction(0, 1): 4, Fraction(1, 4): 1, Fraction(1, 3): 1, Fraction(1, 1): 2}
```

## .record

Returns everything stored about one entry, as a dict: the label, `n` and `kind`; the function's id, fingerprint and degrees; the sign of its functional equation (`None` if it has none); and how it was computed (engine, threads, time, date, CPU and code version). See [Database file format](database-format.md#the-rows-view) for the fields.

- `m`, `idx`, `n`, `kind`: as for [`.invariant`](#invariant).

### Example

```python
sage: db.record(4, 5, 2)
{'m': 4, 'idx': 5, 'n': 2, 'kind': 'local', 'fn_id': 28, 'fingerprint': 3406757141415083279, 'num_terms': 1, 'num_deg_q': 0, 'num_deg_t': 0, 'den_deg_q': 4, 'den_deg_t': 18, 'fe_sign': 1, 'engine': 'modular', 'threads': 1, 'elapsed': 0.0015256404876708984, 'cpu': 0.0015259999999999996, 'computed_at': '2026-09-23 11:05:37', 'cpu_model': 'Apple M2', 'code': 'IdThickFast-aebef6813bf4 (git 3b15058)'}
```

## .rows

Goes through the stored entries one at a time, as dicts with the same fields as [`.record`](#record). Only the entries asked for are read, so even the whole database can be gone through without filling memory. `pandas.DataFrame(db.rows(...))` turns a selection into a table.

- `kind`: `'local'`, `'topological'`, or `None` for both. Default: `None`.
- `m`: only posets with `m` elements, or `None` for all. Default: `None`.
- `n`: only this `n`, or `None` for all. Default: `None`.

### Example

```python
sage: r = next(db.rows(kind="topological", m=4, n=2))
sage: r["idx"], r["fn_id"], r["den_deg_t"]
(0, 63868, 11)
sage: sum(1 for r in db.rows(kind="topological", m=6, n=2))
91
```

## .coverage

Returns what is stored, as a dict `{(kind, m, n): (entries stored, tree posets on m elements)}`. In the full database the two numbers are equal wherever anything is stored.

### Example

```python
sage: cov = db.coverage()
sage: cov["topological", 4, 2]
(8, 8)
```

## .print_coverage

Prints what is stored as a grid: $m$ down the side, with the number of tree posets on $m$ elements, $n$ across, and for each kind one glyph per cell showing how much of it is stored. Cells that are not complete are listed underneath with exact counts. Terminals that cannot show the shaded blocks get ASCII instead.

- `layout`: `'dense'` (one run of glyphs per kind, the narrowest), `'split'` (two spaced-out grids side by side) or `'paired'` (both kinds in one two-character cell). Default: `'dense'`.

### Example

```python
sage: db.print_coverage()
coverage  /Users/you/.sage/idthick/IdThick-full.db  (release 1.0)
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

Returns the other entries, as `(m, idx, n)`, whose stored function is exactly the same as that of $P_{m,\mathrm{idx}}$ at `n`.

- `m`, `idx`, `n`, `kind`: as for [`.invariant`](#invariant).

### Example

```python
sage: db.same_function(4, 5, 1, kind="topological")
[(4, 7, 1)]
```

## .check

Tests a property on every stored entry of a selection and returns the entries, as `(m, idx, n)`, where it fails.

- `predicate`: a function of `(P, n, m, idx, Z)`, where `P` is the poset and `Z` the stored function, returning true or false.
- `kind`: `'local'` or `'topological'`. Default: `'local'`.
- `m`, `n`: restrict to posets with `m` elements and to this `n`, as for [`.rows`](#rows). Default: `None`.

### Example

```python
sage: db.check(lambda P, n, m, idx, Z: Z != 0, kind="topological", m=5, n=1)
[]
```

## .function

Returns a stored function by its id, the `fn_id` field of [`.rows`](#rows) and [`.record`](#record). Many posets share a function, so working by id avoids repeating work.

- `fn_id`: the function's id.
- `form`: see [above](#database). Default: `'sage'`.

### Example

```python
sage: r = next(db.rows(kind="topological", m=4, n=2))
sage: db.function(r["fn_id"])
(180*s^3 - 140*s^2 + 35*s - 3)/(2880*s^11 - 10128*s^10 + 14720*s^9 - 11508*s^8 + 5240*s^7 - 1392*s^6 + 200*s^5 - 12*s^4)
```

## .function_poles

Returns the real poles of a stored function by its id, as for [`.poles`](#poles).

- `fn_id`: the function's id.

### Example

```python
sage: db.function_poles(r["fn_id"])
{Fraction(0, 1): 4, Fraction(1, 4): 1, Fraction(1, 3): 2, Fraction(1, 2): 2, Fraction(3, 5): 1, Fraction(1, 1): 1}
```

## .conn

The underlying SQLite connection, for your own SQL queries. The tables are described in [Database file format](database-format.md).

### Example

```python
sage: db.conn.execute("SELECT n, count(*) FROM rows WHERE kind = 'local' AND m = 6 GROUP BY n").fetchall()
[(1, 91), (2, 91), (3, 91), (4, 91), (5, 91), (6, 91)]
```

## .close

Closes the database. A database can also be used in a `with` block, which closes it at the end.

### Example

```python
sage: with it.Database() as db:
....:     Z = db.invariant(4, 5, 1)
```
