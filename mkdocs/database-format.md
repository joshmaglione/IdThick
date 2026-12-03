# Database file format

A database is an SQLite file. This page describes its tables, for writing your own queries through [`Database.conn`](database.md#conn) or any SQLite tool. For most questions the `rows` view is all you need.

The layout has a version number, `schema_version` in the `meta` table; this page describes version 2. IdThick reads only the version it was written for, and refuses other files with a message saying which version they are.

## The rows view

One row per stored entry, joining the tables below. This is what [`Database.rows`](database.md#rows) and [`Database.record`](database.md#record) return.

| Column | Meaning |
| --- | --- |
| `m`, `idx` | the label of the graphical tree poset $P_{m,\mathrm{idx}}$ |
| `n` | the value of $n$ |
| `kind` | `'local'` or `'topological'` |
| `fn_id` | the id of the function; shared by entries with the same function |
| `fingerprint` | a 62-bit hash of the function, for quick lookups: its values at a fixed point modulo the primes $2^{31} - 1$ and $2^{31} - 19$. Unlike `digest` (see [functions](#functions)), it need not be unique |
| `num_terms` | the number of terms of the numerator |
| `num_deg_q`, `num_deg_t` | the degrees of the numerator in $q$ and $t$ (for topological functions, `num_deg_t` is the degree in $s$) |
| `den_deg_q`, `den_deg_t` | the same for the denominator |
| `fe_sign` | for a local function with a functional equation, its sign $\varepsilon$ (see `fe_q` and `fe_t` in [functions](#functions)); `NULL` otherwise |
| `engine` | the engine that computed it |
| `threads` | the threads it used |
| `elapsed` | the time the computation took, in seconds, counting only time the machine was awake. The 162,333 entries computed before 24 September 2026, 11:53 UTC were timed by the wall clock, which can include time asleep |
| `cpu` | the CPU time of the computation, in seconds, summed over its threads |
| `computed_at` | when it was computed (UTC) |
| `cpu_model` | the CPU it was computed on |

## Tables

### posets

| Column | Meaning |
| --- | --- |
| `poset_id` | primary key |
| `m`, `idx` | the label; unique |
| `arcs` | the Hasse diagram as JSON pairs `[a, b]`, $a < b$, on $0, \dots, m-1$, after canonical relabelling |

Indexed by `(m, idx)` and by `(m, arcs)`; the second is how a poset is found by its shape.

### invariants

One row per stored entry.

| Column | Meaning |
| --- | --- |
| `poset_id`, `n`, `kind` | the entry; together the primary key. `kind` is 0 for local and 1 for topological |
| `fn_id` | the function (see `functions`) |
| `engine`, `threads`, `elapsed`, `cpu` | as in the `rows` view |
| `computed_at` | when it was computed, in seconds since 1970 (UTC) |
| `machine_id` | the machine (see `machines`) |

Also indexed by `fn_id`.

### functions

One row per distinct function.

| Column | Meaning |
| --- | --- |
| `fn_id` | primary key |
| `kind` | 0 for local, 1 for topological |
| `digest` | the first 16 bytes of the SHA-256 hash of the function's stored encoding (its kind, numerator and denominator); unique, so equal functions share one row |
| `fingerprint` | as in the `rows` view; indexed |
| `num`, `den` | the numerator and denominator, encoded as below |
| `num_terms`, `num_bits` | the number of terms of the numerator, and the bit length of its largest coefficient in absolute value |
| `num_deg_q`, `num_deg_t`, `den_deg_q`, `den_deg_t` | degrees, as in the `rows` view |
| `fe_sign`, `fe_q`, `fe_t` | for a local function $Z$ with a functional equation $Z(1/q, 1/t) = \varepsilon\, q^{a} t^{b} Z(q, t)$: $\varepsilon$, $a$ and $b$; `NULL` otherwise |

### machines

The machines the functions were computed on: operating system and release, architecture, CPU, number of cores, and the versions of Python, Sage and FLINT. The `hostname` column is empty.

### meta

Key–value pairs: `schema_version`, `release`, `release_built`, `release_source` (when known) and `kinds`. [`database_info`](database.md#database_info) reports the release fields.

## How functions are stored

Every function $Z = N/D$ is stored in canonical form: integer coefficients, no common integer factor, and a denominator with positive leading coefficient.

- **Numerator:** expanded, as a compact list of integer coefficients, usually compressed with zstd. `Database.function(fn_id, form='raw')` returns it as a dict from exponents to coefficients: `{(i, j): c}` for $c\,q^i t^j$ (local) or `{j: c}` for $c\,s^j$ (topological).
- **Denominator:** as its factorization, which always has the form

    | kind | denominator | `form='raw'` |
    | --- | --- | --- |
    | local | $c\, q^E t^F \prod \Phi_d(q^a t^b)^e$, with $a, b$ coprime | `(c, E, F, [(a, b, d, e), ...])` |
    | topological | $c\, s^K \prod (b s - a)^e$, with $a, b$ coprime and $b > 0$ | `(c, K, [(a, b, e), ...])` |

    where $\Phi_d$ is the $d$-th cyclotomic polynomial.

So the real poles and their orders can be read off the denominator without building the function, which is what [`Database.poles`](database.md#poles) does: $\Phi_1(q^a t^b)^e$ is a pole at $s = a/b$ of order $e$ (with $t = q^{-s}$), and likewise $(bs - a)^e$ and $s^K$.
