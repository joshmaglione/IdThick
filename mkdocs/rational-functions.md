# Rational functions

The four rational functions all take a graphical tree poset $P$ and a positive integer $n$, and return a rational function. All functions take a keyword argument to toggle between coarse or fine.

## local_zeta_function

The (**fine**) **local representation zeta function** associated with the $\mathfrak{o}^n$-id-thick representation $\Lambda$ of $\mathsf{Q} = \mathsf{Q}(P)$, for some graphical forest poset $P$, is 

\[
	\zeta_{\mathsf{Q}, n, \mathfrak{o}}(\bm{s}) = \sum_{\Lambda'} \prod_{i\in Q_0} \left|\Lambda_i : \Lambda_i'\right|^{s_i},
\]

where the sum runs over all finite-index subrepresentations $\Lambda'$ of $\Lambda$. For all discrete valuation rings $\mathfrak{o}$ of arbitrary characteristic and with residue field cardinality $q$, a power of a prime, there exists a rational function $W_{\mathsf{Q},n}\in \mathbb{Q}(Y, (X_i)_{i\in Q_0})$ such that 

\[
	\zeta_{\mathsf{Q}, n, \mathfrak{o}}(\bm{s}) = W_{\mathsf{Q}, n}\left(q, \left(q^{-s_i}\right)_{i\in Q_0}\right) . 
\]

The `local_zeta_function` returns $W_{\mathsf{Q}(P), n}\left(q, \left(t_x\right)_{x\in P}\right)$ given arguments 

- `P`: a finite Sage poset; the modular engine needs a forest poset
- `n`: a positive integer

and keyword arguments 

- `fine`: if `False`, then the rational function is bivariate with each $t_x = t$. Default: `False`.
- `engine`: `'auto'`, `'modular'` or `'flint'`. The modular engine handles the coarse versions only; `'auto'` uses it unless the computation is small, and uses `'flint'` otherwise. See [Engines](performance.md#engines). Default: `'auto'`.
- `threads`: how many threads the modular engine uses. Default: `None`, meaning every core, or the environment variable `IDTHICK_THREADS`.
- `seed`: makes the modular engine's random choices reproducible. Default: `None`.
- `factored`: if true, return the numerator and a `Factorization` of the denominator, without multiplying the denominator out. This is much faster for large fine functions. Default: `False`.
- `verbose`: if true, print the size of the computation, the engine used, and its progress. Default: `False`.
- `database`: if true and a database is available (see [Database](database.md)), the coarse function is read from it when it is stored there, instead of being computed. Lookups happen only with `engine='auto'` and `fine=False`. If false, always compute. Default: `True`.




#### Example (Star poset)

We compute the local zeta function of the star poset on three elements at $n = 2$. See it [here](https://joshmaglione.com/IdThickApp/#m=3&a=0-1,0-2&n=2&k=local) as well.

```python
sage: P = it.star_poset(3)
sage: Z = it.local_zeta_function(P, 2)
sage: Z.factor()
(t - 1)^-3 * (t + 1)^-1 * (t^2 + t + 1)^-1 * (q*t - 1)^-1 * (t^2 + 1) * (q*t^2 - 1)^-2 * (q*t^3 - 1)^-1 * (q*t^4 - 1)
```

Using [BRational](https://joshmaglione.com/BRational/), we get the following expression for the local zeta function:

\[ 
	\dfrac{(1 + t^2)(1 - qt^4)}{(1 - t)(1 - qt)(1 - t^2)(1 - qt^2)^2(1 - t^3)(1 - qt^3)}.
\]

#### Example (Functional equation)

The star poset on four elements $P$ satisfies the δ-chain condition, so its local zeta function satisfies a functional equation. (See more $P_{4,0}$ data [here](https://joshmaglione.com/IdThickApp/#m=4&a=0-1,0-2,0-3&n=2&k=local).) We verify this.

```python
sage: P = it.star_poset(4)
sage: it.is_delta_chain(P)
True
sage: Z = it.local_zeta_function(P, 2)
sage: q, t = Z.parent().gens()
sage: (Z(1/q, 1/t)/Z).factor()
q^4 * t^10
```

In other words, we have verified that 

\[ 
	W_{\mathsf{Q}(P), 2}(q^{-1}, t^{-1}) = q^4t^{10}\, W_{\mathsf{Q}(P), 2}(q, t). 
\]

The poset $P_{4,1}$ does not satisfy the δ-chain condition (see [here](https://joshmaglione.com/IdThickApp/#m=4&a=0-2,0-3,3-1&n=2&k=local)), and the quotient is not a monomial:

```python
sage: P = it.tree_poset(4, 1)
sage: it.is_delta_chain(P)
False
sage: Z = it.local_zeta_function(P, 2)
sage: q, t = Z.parent().gens()
sage: (Z(1/q, 1/t)/Z).factor()
q^4 * t^14 * (q^2*t^11 + q^2*t^10 + q^2*t^9 + q*t^10 - q*t^9 - q*t^8 - q*t^7 - 2*q*t^6 - q*t^5 - q*t^4 + t^3 + t^2 + 1)^-1 * (q^2*t^11 + q^2*t^9 + q^2*t^8 - q*t^7 - q*t^6 - 2*q*t^5 - q*t^4 - q*t^3 - q*t^2 + q*t + t^2 + t + 1)
```

## topological_zeta_function

The (**fine**) **topological representation zeta function** $\mathrm{Z}_{\mathsf{Q}(P), n}\left(\left(s_x\right)_{x\in P}\right)$ associated with the $\mathfrak{o}^n$-id-thick representation $\Lambda$ of $\mathsf{Q} = \mathsf{Q}(P)$, for some graphical forest poset $P$ on $m$ elements, is the constant term of the $(q-1)$-expansion of 

\[ 
	(1-q^{-1})^{mn} \zeta_{\mathsf{Q}, n, \mathfrak{o}}(\bm{s}).
\]

The `topological_zeta_function` returns $\mathrm{Z}_{\mathsf{Q}(P), n}\left(\left(s_x\right)_{x\in P}\right)$ given arguments 

- `P`: a finite Sage poset; the modular engine needs a forest poset
- `n`: a positive integer

and keyword arguments 

- `fine`: if `False`, then the rational function is univariate with each $s_x = s$. Default: `False`.
- `engine`: `'auto'`, `'modular'` or `'flint'`. The modular engine handles the coarse versions only; `'auto'` uses it unless the computation is small, and uses `'flint'` otherwise. See [Engines](performance.md#engines). Default: `'auto'`.
- `threads`: how many threads the modular engine uses. Default: `None`, meaning every core, or the environment variable `IDTHICK_THREADS`.
- `seed`: makes the modular engine's random choices reproducible. Default: `None`.
- `factored`: if true, return the numerator and a `Factorization` of the denominator, without multiplying the denominator out. This is much faster for large fine functions. Default: `False`.
- `verbose`: if true, print the size of the computation, the engine used, and its progress. Default: `False`.
- `database`: if true and a database is available (see [Database](database.md)), the coarse function is read from it when it is stored there, instead of being computed. Lookups happen only with `engine='auto'` and `fine=False`. If false, always compute. Default: `True`.

#### Example (A tree on four elements)

We compute the topological zeta function of $P = P_{4,5}$ at $n = 2$ and factor it. (Find more data [here](https://joshmaglione.com/IdThickApp/#m=4&a=0-3,1-3,3-2&n=2&k=topological).)

```python
sage: P = it.tree_poset(4, 5)
sage: P.cover_relations()
[[1, 3], [0, 3], [3, 2]]
sage: Z = it.topological_zeta_function(P, 2)
sage: Z.factor()
2^-2 * 3^-1 * s^-4 * (s - 1)^-2 * (3*s - 1)^-1 * (4*s - 1)^-1
```

This shows that 

\[
	\mathrm{Z}_{\mathsf{Q}(P), 2}(s) = \frac{1}{12s^{4}(4s - 1)(3s - 1)(s - 1)^{2}} . 
\]

#### Example (Fine)

We compute the fine topological zeta function of the chain poset $P$ on three elements at $n = 1$; there is one variable $s_x$ for each element $x$.

```python
sage: P = posets.ChainPoset(3)
sage: Z = it.topological_zeta_function(P, 1, fine=True)
sage: Z.parent()
Fraction Field of Multivariate Polynomial Ring in s0, s1, s2 over Rational Field
sage: Z.factor()
s0^-1 * (s0 + s1)^-1 * (s0 + s1 + s2)^-1
```

Therefore,

\[
	\mathrm{Z}_{\mathsf{Q}(P), 1}(\bm{s}) = \dfrac{1}{s_0(s_0 + s_1)(s_0+s_1+s_2)} . 
\]

## forest_P_Igusa

We assume that $P$ is a graphical forest poset. We write $L(P, n)$ for the set of (bounded) $P$-partitions $P \to \{0,1, \dots, n\}$ which excludes the zero $P$-partition (see [`bounded_P_partitions`](posets.md#bounded_p_partitions)). 
The **forest $P$-Igusa function** of degree $n$ is 

\[
	\mathrm{I}_{P, n}(Y, \bm{T}) = \sum_{C} \Phi_C(Y) \prod_{v\in C}\dfrac{T_v}{1 - T_v},
\]

where $C$ is a chain of $L(P, n)$ and $\Phi_C(Y)$ is a product of $Y$-binomial coefficients that count the number of points of a quiver Grassmannian upon $Y=q$.

The `forest_P_Igusa` returns $\mathrm{I}_{P, n}\left(Y, \bm{T}\right)$, given arguments 

- `P`: a finite Sage poset; the modular engine needs a forest poset
- `n`: a positive integer

and keyword arguments 

- `fine`: if `False`, then the rational function is bivariate with each $T_v = T$. The fine version is computed only by the `'flint'` engine. Default: `True`.
- `engine`: `'auto'`, `'modular'` or `'flint'`. The modular engine handles the coarse versions only; `'auto'` uses it unless the computation is small, and uses `'flint'` otherwise. See [Engines](performance.md#engines). Default: `'auto'`.
- `threads`: how many threads the modular engine uses. Default: `None`, meaning every core, or the environment variable `IDTHICK_THREADS`.
- `seed`: makes the modular engine's random choices reproducible. Default: `None`.
- `factored`: if true, return the numerator and a `Factorization` of the denominator, without multiplying the denominator out. This is much faster for large fine functions. Default: `False`.
- `verbose`: if true, print the size of the computation, the engine used, and its progress. Default: `False`.

#### Example (Coarse star poset)

We compute the $P$-Igusa function of the star poset $P$ on five elements at $n = 1$.

```python
sage: P = it.star_poset(5)
sage: I = it.forest_P_Igusa(P, 1, fine=False)
sage: I.factor()
(-1) * (T - 1)^-5 * (T + 1) * (T^2 + 10*T + 1)
```

In other words, the coarse forest $P$-Igusa function is 

\[
	\mathrm{I}_{P, n} (Y, T) = \dfrac{1 + 11T + 11T^2 + T^3}{(1 - T)^5} . 
\]

#### Example (Chain)

The fine $P$-Igusa function of the chain poset $P$ on two elements at $n = 2$ has a variable for each non-zero $v \in L(P, 2)$; for example, `T21` corresponds to $v = (2, 1)$.

```python
sage: P = posets.ChainPoset(2)
sage: I = it.forest_P_Igusa(P, 2)
sage: I.parent().gens()
(Y, T10, T11, T20, T21, T22)
sage: I.numerator()
Y^2*T10*T11*T21 - Y^2*T10*T21 + Y*T10*T11 + Y*T11*T20 + Y*T11*T21 - Y*T10 - Y*T11 + T11*T20 - Y*T21 - 1
```

This shows that the forest $P$-Igusa function for $P$ is 

\[
	\mathrm{I}_{P, 2}(Y, \bm{T}) = \dfrac{1 + YT_{10} + YT_{11} - T_{11}T_{20} + YT_{21} - YT_{10}T_{11} - YT_{11}T_{20} - YT_{11}T_{21} + Y^2T_{10}T_{21} - Y^2T_{10}T_{11}T_{21}}{(1 - T_{10})(1 - T_{11})(1 - T_{20})(1 - T_{21})(1 - T_{22})} . 
\]

## reduced_zeta_function

Thanks to the strong uniformity of the local representation zeta function $\zeta_{\mathsf{Q}, n, \mathfrak{o}}(\bm{s})$, the associated (**fine**) **reduced zeta function** is given by

\[
	\mathrm{R}_{\mathsf{Q}, n}(\bm{t}) = W_{\mathsf{Q}, n}\left(1, \left(t_{x}\right)_{x\in P}\right) . 
\]

The `reduced_zeta_function` returns $\mathrm{R}_{\mathsf{Q}(P), n}(\bm{t})$ given arguments 

- `P`: a finite Sage poset; the modular engine needs a forest poset
- `n`: a positive integer

and keyword arguments 

- `fine`: if `False`, then the rational function is univariate with each $t_x = t$. Default: `False`.
- `engine`: `'auto'`, `'modular'` or `'flint'`. The modular engine handles the coarse versions only; `'auto'` uses it unless the computation is small, and uses `'flint'` otherwise. See [Engines](performance.md#engines). Default: `'auto'`.
- `threads`: how many threads the modular engine uses. Default: `None`, meaning every core, or the environment variable `IDTHICK_THREADS`.
- `seed`: makes the modular engine's random choices reproducible. Default: `None`.
- `factored`: if true, return the numerator and a `Factorization` of the denominator, without multiplying the denominator out. This is much faster for large fine functions. Default: `False`.
- `verbose`: if true, print the size of the computation, the engine used, and its progress. Default: `False`.

#### Example (Star poset)

We compute the reduced zeta function of the star poset on four elements at $n = 2$, and compare it with the local zeta function at $q = 1$.

```python
sage: P = it.star_poset(4)
sage: R = it.reduced_zeta_function(P, 2)
sage: R.factor()
(t - 1)^-8 * (t + 1)^-2 * (t^2 + 1)^-2 * (t^2 + t + 1)^-2 * (t^4 - t^3 + 3*t^2 - t + 1)^2
sage: Z = it.local_zeta_function(P, 2)
sage: Z(1, R.parent().gen()) == R
True
```

This additionally verifies that there is a rational function $\mathrm{G}_P(t)$ such that $\mathrm{R}_{\mathsf{Q}(P), 2}(t) = \mathrm{G}_P(t)^2$, namely, 

\[
	\mathrm{R}_{\mathsf{Q}(P), 2}(t) = \left(\dfrac{1 + 2t^2 + 2t^3 + t^5}{(1-t)(1-t^2)(1-t^3)(1-t^4)}\right)^2 . 
\]


#### Example (Fine chain)

We compute the fine reduced zeta function of the chain poset $P$ on three elements at $n = 2$.

```python
sage: P = posets.ChainPoset(3)
sage: R = it.reduced_zeta_function(P, 2, fine=True)
sage: R.factor()
(t0 - 1)^-2 * (t0*t1 - 1)^-2 * (t0*t1*t2 - 1)^-2
```

As expected, this shows that the square of the fundamental $P$-partition generating series associated with $P$ is the reduced zeta function:

\[
	\mathrm{R}_{\mathsf{Q}(P), 2}(\bm{t}) = \dfrac{1}{(1 - t_0)^2(1 - t_0t_1)^2(1 - t_0t_1t_2)^2} . 
\]