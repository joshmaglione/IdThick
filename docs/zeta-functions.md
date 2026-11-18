# Zeta functions

The four zeta functions all take a finite Sage poset `P` and a non-negative integer `n`, and return a rational function.

| Function | Coarse version | Fine version |
| --- | --- | --- |
| `local_zeta_function` | $\mathbb{Q}(q, t)$ | $\mathbb{Q}(q, t_x : x \in P)$ |
| `topological_zeta_function` | $\mathbb{Q}(s)$ | $\mathbb{Q}(s_x : x \in P)$ |
| `forest_P_Igusa` | $\mathbb{Q}(Y, T)$ | $\mathbb{Q}(Y, T_v : v \in L)$ |
| `reduced_zeta_function` | $\mathbb{Q}(t)$ | $\mathbb{Q}(t_x : x \in P)$ |

Here $L$ is the set of bounded P-partitions of $P$ with values in $\{0, \dots, n\}$ (see [`bounded_P_partitions`](posets.md#bounded_p_partitions)). In the fine versions the variables are named after the elements of `P`, or for `forest_P_Igusa` after the entries of each $v \in L$.

Every result is returned in the same canonical form, whichever engine computed it: integer coefficients, no common integer factor, and a denominator with positive leading coefficient.

<!-- TODO: definitions of the four functions, with references -->

## Options

All four functions take these keyword arguments.

- `fine`: if true, one variable per element of `P` instead of one in all. Default: `False`.
- `engine`: `'auto'`, `'modular'` or `'flint'`. The modular engine handles the coarse versions only; `'auto'` uses it unless the computation is small, and uses `'flint'` otherwise. See [Engines](performance.md#engines). Default: `'auto'`.
- `threads`: how many threads the modular engine uses. Default: `None`, meaning every core, or the environment variable `IDTHICK_THREADS`.
- `seed`: makes the modular engine's random choices reproducible. Default: `None`.
- `factored`: if true, return the numerator and a `Factorization` of the denominator, without multiplying the denominator out. This is much faster for large fine functions. Default: `False`.
- `verbose`: if true, print the size of the computation, the engine used, and its progress. Default: `False`.

`local_zeta_function` and `topological_zeta_function` also take:

- `database`: if true and a database is available (see [Database](database.md)), the coarse function is read from it when it is stored there, instead of being computed. Lookups happen only with `engine='auto'` and `fine=False`. If false, always compute. Default: `True`.

## local_zeta_function

Returns the local zeta function of `P` at `n`: in $q$ and $t$ (coarse) or in $q$ and $t_x$ for $x \in P$ (fine).

- `P`: a finite Sage poset; the modular engine needs a forest poset.
- `n`: a non-negative integer.
- the [options](#options) above, including `database`.

### Example

```python
sage: import idthick as it
sage: P = it.tree_poset(3, 0)
sage: P.cover_relations()
[[0, 1], [0, 2]]
sage: it.local_zeta_function(P, 1)
(-t^2 - 1)/(t^6 - t^5 - t^4 + t^2 + t - 1)
sage: C = posets.ChainPoset(2)
sage: it.local_zeta_function(C, 2)
1/(q^2*t^6 - q^2*t^5 - q^2*t^4 - q*t^5 + q^2*t^3 + 2*q*t^3 + t^3 - q*t - t^2 - t + 1)
sage: it.local_zeta_function(C, 2, factored=True)
(1, (t - 1)^2 * (t + 1) * (q*t - 1) * (q*t^2 - 1))
sage: it.local_zeta_function(C, 1, fine=True)
1/(t0^2*t1 - t0*t1 - t0 + 1)
```

## topological_zeta_function

Returns the topological zeta function of `P` at `n`: in $s$ (coarse) or in $s_x$ for $x \in P$ (fine). The coarse version has integer coefficients.

- `P`: a finite Sage poset; the modular engine needs a forest poset.
- `n`: a non-negative integer.
- the [options](#options) above, including `database`.

### Example

```python
sage: import idthick as it
sage: P = it.tree_poset(3, 0)
sage: it.topological_zeta_function(P, 1)
1/(3*s^3)
sage: it.topological_zeta_function(P, 2)
(4*s - 1)/(36*s^7 - 84*s^6 + 69*s^5 - 24*s^4 + 3*s^3)
sage: it.topological_zeta_function(P, 2, factored=True)
(4/3*s - 1/3, s^3 * (s - 1) * (2*s - 1)^2 * (3*s - 1))
sage: it.topological_zeta_function(posets.ChainPoset(2), 2, fine=True)
1/(s0^4 + 2*s0^3*s1 + s0^2*s1^2 - 2*s0^3 - 3*s0^2*s1 - s0*s1^2 + s0^2 + s0*s1)
```

## forest_P_Igusa

Returns the P-Igusa function of `P` at `n`: in $Y$ and $T$ (coarse), or in $Y$ and one variable $T_v$ for each bounded P-partition $v$ (fine). The fine version is computed only by the `'flint'` engine.

- `P`: a finite Sage poset.
- `n`: a non-negative integer.
- the [options](#options) above (no `database`).

### Example

```python
sage: import idthick as it
sage: it.forest_P_Igusa(it.tree_poset(3, 0), 1)
(-T - 1)/(T^3 - 3*T^2 + 3*T - 1)
sage: it.forest_P_Igusa(it.tree_poset(2, 0), 1, fine=True)
1/(T10*T11 - T10 - T11 + 1)
```

## reduced_zeta_function

Returns the reduced zeta function of `P` at `n`: in $t$ (coarse) or in $t_x$ for $x \in P$ (fine).

- `P`: a finite Sage poset; the modular engine needs a forest poset.
- `n`: a non-negative integer.
- the [options](#options) above (no `database`).

### Example

```python
sage: import idthick as it
sage: it.reduced_zeta_function(it.tree_poset(3, 0), 1)
(-t^2 - 1)/(t^6 - t^5 - t^4 + t^2 + t - 1)
sage: it.reduced_zeta_function(posets.ChainPoset(2), 2, fine=True)
1/(t0^4*t1^2 - 2*t0^3*t1^2 - 2*t0^3*t1 + t0^2*t1^2 + 4*t0^2*t1 + t0^2 - 2*t0*t1 - 2*t0 + 1)
```
