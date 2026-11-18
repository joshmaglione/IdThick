# Exploring the database

This page walks through looking at the data and testing a conjecture on it. It assumes a database has been downloaded (see [Database](database.md#getting-a-database)). The full database has almost 7 million entries, so the data is never looked at all at once: you ask for one entry, go through a selection, or let SQLite summarise. The outputs below come from the full database.

## Opening it

```python
sage: import idthick as it
sage: db = it.Database()
```

Nothing is read yet. Each method below reads only what it needs.

## One poset

Entries are labelled by $(m, \mathrm{idx}, n)$, with the tree posets labelled as in [Posets](posets.md#tree-posets-and-their-labels).

```python
sage: P = it.tree_poset(4, 5)
sage: db.invariant(4, 5, 2, kind="topological")
1/(144*s^8 - 372*s^7 + 324*s^6 - 108*s^5 + 12*s^4)
sage: db.poles(4, 5, 2, kind="topological")
{Fraction(0, 1): 4, Fraction(1, 4): 1, Fraction(1, 3): 1, Fraction(1, 1): 2}
sage: db.invariant(4, 5, 2) == it.local_zeta_function(P, 2, database=False)
True
```

[`.record`](database.md#record) gives everything else stored about an entry: degrees, the sign of the functional equation, and how and when it was computed.

## A selection as a table

[`.rows`](database.md#rows) goes through a selection one entry at a time. With pandas installed (`sage -pip install pandas`), a selection becomes a table:

```python
sage: import pandas as pd
sage: df = pd.DataFrame(db.rows(kind="topological", m=6, n=2))
sage: df.shape
(91, 19)
sage: df.groupby("den_deg_t").size()
den_deg_t
12    20
13    15
14    15
15    12
16     7
17     9
18     2
19     3
20     5
21     2
22     1
dtype: int64
```

## Coincidences

Different posets can have exactly the same zeta function. [`.same_function`](database.md#same_function) finds them:

```python
sage: db.same_function(6, 27, 2, kind="topological")
[(6, 69, 2)]
```

Across the whole database this is common: the 2,899,885 topological zeta functions at $n = 1$ are only 559,089 distinct functions (see [SQL](#summaries-in-sql) below for how to count this).

## Testing a conjecture

On the data computed so far, a local zeta function satisfies a functional equation exactly when its poset satisfies the δ-chain condition (see [`is_delta_chain`](posets.md#is_delta_chain)). The `fe_sign` field of each entry is the sign of the functional equation, or `None` if there is none, so the claim can be tested on a selection:

```python
sage: bad = [(r["m"], r["idx"], r["n"]) for r in db.rows(kind="local", m=6)
....:        if (r["fe_sign"] is not None) != it.is_delta_chain(db.poset(r["m"], r["idx"]))]
sage: bad
[]
```

For properties of the functions themselves, [`.check`](database.md#check) returns the counterexamples directly. For example, every topological zeta function stored for $m = 6$ is non-zero:

```python
sage: db.check(lambda P, n, m, idx, Z: Z != 0, kind="topological", m=6)
[]
```

## Summaries in SQL

Counts and groupings are fastest inside SQLite, through [`.conn`](database.md#conn); the tables are described in [Database file format](database-format.md). For example, the number of local zeta functions at $n = 1$ without a functional equation, for each $m$:

```python
sage: db.conn.execute("SELECT m, count(*), sum(fe_sign IS NULL) FROM rows "
....:                 "WHERE kind = 'local' AND n = 1 GROUP BY m").fetchall()
[(1, 1, 0), (2, 1, 0), (3, 3, 0), (4, 8, 1), (5, 27, 7), (6, 91, 39), (7, 350, 193), (8, 1376, 918), (9, 5743, 4307), (10, 24635, 20104), (11, 108968, 94174), (12, 492180, 443236)]
```

and the number of distinct topological zeta functions at $n = 1$:

```python
sage: db.conn.execute("SELECT count(*), count(DISTINCT fn_id) FROM invariants "
....:                 "WHERE kind = 1 AND n = 1").fetchall()
[(2899885, 559089)]
```
