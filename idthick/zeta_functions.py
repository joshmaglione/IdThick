"""The zeta functions of a poset P at n: local, topological, P-Igusa, reduced.

Each is a rational function computed by one recursion over the lattice L of
P-partitions of P with values in {0, ..., n} (a transfer-matrix sum over
comparable pairs of L, or over covers for the topological one), with weights
that are products of Gaussian binomials. They differ in the substitution
applied to the variables; ``fine=True`` keeps one variable per element of P
(or per lattice point, for forest_P_Igusa) where the coarse version has one.

    local_zeta_function        coarse: Q(q, t)         fine: Q(q, t_x : x in P)
    topological_zeta_function  coarse: Q(s)            fine: Q(s_x : x in P)
    forest_P_Igusa             coarse: Q(Y, T)         fine: Q(Y, T_v : v in L)
    reduced_zeta_function      coarse: Q(t)            fine: Q(t_x : x in P)

Two engines evaluate the recursion:

'modular'  Run in C on numbers modulo primes p < 2^31 -- no polynomials, no
           expression swell, SIMD over batches of points, pthreads over
           batches -- and the rational function is reconstructed from its
           values (see _reconstruct.py). Coarse versions only. Correct with
           overwhelming probability: every result is checked at random points
           modulo a prime that played no part in computing it.
'flint'    Exact rational functions over FLINT (python-flint's fmpz_mpoly),
           denominators kept as products of known irreducible factors, so
           no polynomial gcds. Every version.

``engine='auto'`` (the default) picks 'modular' when it applies and the
lattice is not tiny, otherwise 'flint'.

Both engines return the same canonical pair N/D: integer coefficients, no
common integer factor, denominator with positive leading coefficient.

``threads`` (default: all cores, or IDTHICK_THREADS) is the number of
pthreads the modular engine spreads its evaluation points over. To compute
many invariants at once, use ``compute_many``, which gives each worker
process one thread.
"""

import random

import numpy as np
from sage.all import Factorization, PolynomialRing, QQ, ZZ, cyclotomic_polynomial

from . import _reconstruct
from . import database as _database
from ._exact import _canonical, _exact_padic, _exact_top
from ._posets import _check_forest, _cover_arcs, _positive_n
from .P_partitions import bounded_P_partitions, _lattice_context
from .trees import is_delta_chain

__all__ = ["local_zeta_function",
           "topological_zeta_function",
           "forest_P_Igusa",
           "reduced_zeta_function"]

# Substitutions the modular engine handles: variables, Y = X^ysign, the
# exponents of x_v = X^(xi or 0) T^(|v| or 1), and the outer exponent.
_MODULAR_PADIC = {
    "gr-submod": dict(nvars=2, ysign=-1, amode=1, bmode=1, cout=None),
    "coarse": dict(nvars=2, ysign=1, amode=0, bmode=0, cout=1),
    "reduced": dict(nvars=1, ysign=0, amode=0, bmode=1, cout=None),
}
_PADIC_SUBS = (None, "coarse", "fine-gr-submod", "gr-submod", "fine-reduced", "reduced")
_TOP_SUBS = ("gr-submod", "fine-gr-submod")

# Below this much work (pairs for p-adic, points for topological) the exact
# engine wins: reconstruction has a fixed cost of a few dozen kernel calls.
AUTO_MODULAR_MIN = {"padic": 300, "top": 100}


# ------------------------------------------------------------------ rings
def _to_str(t):
    return "".join(map(str, t))


def _padic_ring(P, n, sub):
    elts = list(P)
    if sub == "coarse":
        return PolynomialRing(QQ, ["Y", "T"])
    if sub == "fine-gr-submod":
        return PolynomialRing(QQ, ["q"] + ["t%s" % (x,) for x in elts])
    if sub == "gr-submod":
        return PolynomialRing(QQ, ["q", "t"])
    if sub == "fine-reduced":
        return PolynomialRing(QQ, ["t%s" % (x,) for x in elts])
    if sub == "reduced":
        return PolynomialRing(QQ, "t")
    L = bounded_P_partitions(P, n)
    return PolynomialRing(QQ, ["Y"] + ["T%s" % _to_str(v) for v in L]
                          + ["T%s" % _to_str([n] * len(P))])


def _top_ring(P, sub):
    if sub == "gr-submod":
        return PolynomialRing(ZZ, "s")
    return PolynomialRing(QQ, ["s%s" % (x,) for x in P])


# ------------------------------------------------------------- modular
class _PadicProblem(_reconstruct.Problem):
    def __init__(self, ctx, spec, n, m, delta_chain=False):
        self.ctx = ctx
        # the functional-equation symmetry is used only when P satisfies the
        # delta-chain condition (see trees.is_delta_chain)
        self.use_symmetry = bool(delta_chain)
        self.nvars = spec["nvars"]
        self.ysign, self.amode, self.bmode = spec["ysign"], spec["amode"], spec["bmode"]
        self.c_out = n * m if spec["cout"] is None else spec["cout"]
        V, S, XI, code = ctx.points()
        A = XI if self.amode else np.zeros_like(S)
        B = S if self.bmode else np.ones_like(S)
        pairs = set(zip(A.tolist(), B.tolist()))
        pairs.add((0, self.c_out))
        self.candidates = _reconstruct.cyclo_candidates(pairs)
        # T values at which the kernel divides by zero whatever X is: the
        # roots of 1 - T^c_out and of the pure-T candidates Phi_d(T)
        self._t_orders = sorted({self.c_out} | {f.d for f in self.candidates
                                                if f.kind == "cyclo" and f.a == 0})

    def evaluate(self, p, X, T, threads):
        return self.ctx.evaluate(p, X, T, self.ysign, self.amode, self.bmode,
                                 self.c_out, threads)

    def valid_T(self, p, ts):
        ts = np.asarray(ts, dtype=np.uint64)
        ok = ts != 0
        for d in self._t_orders:
            ok &= _reconstruct._powvec(ts, d, p) != 1
        return ok


class _TopProblem(_reconstruct.Problem):
    nvars = 1

    def __init__(self, ctx):
        self.ctx = ctx
        V, S, XI, code = ctx.points()
        pairs = set(zip(XI.tolist(), S.tolist()))
        pairs.add((0, 1))
        self.candidates = _reconstruct.linear_candidates(pairs)
        self._roots = {}

    def evaluate(self, p, X, T, threads):
        return self.ctx.evaluate(p, T, threads=threads)

    def valid_T(self, p, ts):
        """s != 0 and no candidate b s - a vanishes at s. The kernel divides
        by |v| s - xi(v), which is zero exactly at the roots of the candidates,
        so a node there would come back flagged."""
        roots = self._roots.get(p)
        if roots is None:
            roots = np.array(sorted({f.a * pow(f.b, p - 2, p) % p for f in self.candidates}),
                             dtype=np.uint64)
            self._roots[p] = roots
        ts = np.asarray(ts, dtype=np.uint64) % p
        return (ts != 0) & ~np.isin(ts, roots)


def _factor_sage(f, X, T):
    if f.kind == "cyclo":
        phi = cyclotomic_polynomial(f.d)
        u = T ** f.b if X is None else X ** f.a * T ** f.b
        return phi(u)
    if f.kind == "lin":
        return f.b * T - f.a
    return X if f.kind == "monoX" else T


def _modular_result(R, nvars, terms, factors, shape, factored, integral_ring):
    rows, cols = shape
    RQ = R.change_ring(QQ)
    gens = RQ.gens()
    X = gens[0] if nvars == 2 else None
    T = gens[-1]
    d = {}
    for idx, c in terms.items():
        i, j = divmod(idx, cols)
        d[(i, j) if nvars == 2 else j] = QQ(c.numerator) / QQ(c.denominator)
    N = RQ(d)
    facs = [(_factor_sage(f, X, T), e) for f, e in factors]
    if factored:
        return N, Factorization(facs, unit=RQ(1), sort=False, simplify=False)
    D = RQ(1)
    for g, e in facs:
        D *= g ** e
    if integral_ring:
        lcm = ZZ(1)
        for c in N.coefficients():
            lcm = lcm.lcm(ZZ(c.denominator()))
        N, D = R(N * lcm), R(D * lcm)
    else:
        N, D = R(N), R(D)
    F = R.fraction_field()
    return F(N) / F(D)


# ------------------------------------------------------------- dispatch
def _engine(engine, kind, sub, work):
    modular_ok = (sub in _MODULAR_PADIC) if kind == "padic" else (sub == "gr-submod")
    if engine == "auto":
        if modular_ok and work >= AUTO_MODULAR_MIN[kind]:
            return "modular"
        return "flint"
    if engine == "modular" and not modular_ok:
        raise NotImplementedError("the modular engine does not handle sub=%r "
                                  "(use engine='flint')" % (sub,))
    if engine not in ("modular", "flint"):
        raise ValueError("engine must be 'auto', 'modular' or 'flint'")
    return engine


def _padic(P, n, sub=None, verbose=False, engine="auto", threads=None,
           seed=None, factored=False):
    """The p-adic recursion of P at n under the substitution `sub` (None,
    'coarse', 'fine-gr-submod', 'gr-submod', 'fine-reduced' or 'reduced');
    see local_zeta_function for the other arguments."""
    if sub not in _PADIC_SUBS:
        raise ValueError("unknown substitution %r" % (sub,))
    n = int(n)
    m, arcs = len(P), _cover_arcs(P)
    ctx = _lattice_context(m, arcs, n, 0)
    eng = _engine(engine, "padic", sub, ctx.npairs)
    if verbose:
        print("|L| = %d, %d pairs, %d signatures; engine %s"
              % (ctx.npoints, ctx.npairs, ctx.nsig, eng))
    if eng == "flint":
        return _exact_padic(P, n, sub, _padic_ring(P, n, sub), verbose, factored)
    if ctx.minxi < 0:
        raise NotImplementedError("negative xi; use an exact engine")
    spec = _MODULAR_PADIC[sub]
    prob = _PadicProblem(ctx, spec, n, m, delta_chain=is_delta_chain(arcs, m))
    terms, factors, shape = _reconstruct.reconstruct(
        prob, random.Random(seed if seed is None else int(seed)), threads, verbose)
    Z = _modular_result(_padic_ring(P, n, sub), spec["nvars"], terms, factors,
                        shape, factored, integral_ring=False)
    return Z if factored else _canonical(Z)


def _topological(P, n, sub=None, verbose=False, engine="auto", threads=None,
                 seed=None, factored=False):
    """The topological recursion of P at n under the substitution `sub`
    ('gr-submod' or 'fine-gr-submod')."""
    if sub not in _TOP_SUBS:
        raise NotImplementedError("the topological zeta function supports "
                                  "sub='gr-submod' and 'fine-gr-submod' only")
    n = int(n)
    m, arcs = len(P), _cover_arcs(P)
    ctx = _lattice_context(m, arcs, n, 1)
    eng = _engine(engine, "top", sub, ctx.npoints)
    if verbose:
        print("|L| = %d, %d covers, %d signatures; engine %s"
              % (ctx.npoints, ctx.npairs, ctx.nsig, eng))
    if eng == "flint":
        return _exact_top(P, n, sub, _top_ring(P, sub), verbose, factored)
    prob = _TopProblem(ctx)
    terms, factors, shape = _reconstruct.reconstruct(
        prob, random.Random(seed if seed is None else int(seed)), threads, verbose)
    Z = _modular_result(_top_ring(P, sub), 1, terms, factors, shape,
                        factored, integral_ring=True)
    return Z if factored else _canonical(Z)


# --------------------------------------------------------------- public
_COMMON_ARGS = """
    - ``fine`` -- if True, one variable per element of P instead of one in all
    - ``engine`` -- 'auto' (default), 'modular' or 'flint'; the modular
      engine handles the coarse version only
    - ``threads`` -- C threads for the modular engine (default: all cores,
      or the environment variable IDTHICK_THREADS)
    - ``seed`` -- make the modular engine's random choices reproducible
    - ``factored`` -- return (numerator, Factorization of the denominator)
      instead of the quotient, without multiplying the denominator out
    - ``verbose`` -- print the lattice size, the engine and progress
"""


def local_zeta_function(P, n, fine=False, engine="auto", threads=None, seed=None,
                        factored=False, verbose=False, database=True):
    """The local zeta function of the poset P at n.

    INPUT:

    - ``P`` -- a finite graphical forest poset: a Sage poset whose Hasse
      diagram is a forest
    - ``n`` -- a positive integer
    %s
    - ``database`` -- True (default): if an IdThick database is found (see
      ``set_database``) and stores this coarse function, read it from there
      instead of computing it. False: always compute. Lookups happen only
      with ``engine='auto'`` and ``fine=False``; naming an engine always
      computes.
    OUTPUT: an element of the fraction field of Q[q, t] (coarse) or of
    Q[q, t_x : x in P] (fine, one variable t_x for each element x of P).

    EXAMPLES::

        sage: from idthick import local_zeta_function, tree_poset
        sage: Z = local_zeta_function(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Multivariate Polynomial Ring in q, t over Rational Field
    """
    _check_forest(P)
    n = _positive_n(n)
    _database._check_flag(database)
    if database and not fine and engine == "auto":
        Z = _database._lookup(P, n, "local", factored, verbose)
        if Z is not None:
            return Z
    sub = "fine-gr-submod" if fine else "gr-submod"
    return _padic(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                  seed=seed, factored=factored)


def topological_zeta_function(P, n, fine=False, engine="auto", threads=None, seed=None,
                              factored=False, verbose=False, database=True):
    """The topological zeta function of the poset P at n.

    INPUT:

    - ``P`` -- a finite graphical forest poset: a Sage poset whose Hasse
      diagram is a forest
    - ``n`` -- a positive integer
    %s
    - ``database`` -- True (default): if an IdThick database is found (see
      ``set_database``) and stores this coarse function, read it from there
      instead of computing it. False: always compute. Lookups happen only
      with ``engine='auto'`` and ``fine=False``; naming an engine always
      computes.
    OUTPUT: an element of the fraction field of Z[s] (coarse) or of
    Q[s_x : x in P] (fine).

    EXAMPLES::

        sage: from idthick import topological_zeta_function, tree_poset
        sage: Z = topological_zeta_function(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Univariate Polynomial Ring in s over Integer Ring
    """
    _check_forest(P)
    n = _positive_n(n)
    _database._check_flag(database)
    if database and not fine and engine == "auto":
        Z = _database._lookup(P, n, "topological", factored, verbose)
        if Z is not None:
            return Z
    sub = "fine-gr-submod" if fine else "gr-submod"
    return _topological(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                        seed=seed, factored=factored)


def forest_P_Igusa(P, n, fine=True, engine="auto", threads=None, seed=None,
                   factored=False, verbose=False):
    """The P-Igusa function of the poset P at n.

    The coarse version is in Y and T. The fine version has a variable T_v for
    each point v of the lattice L of P-partitions (named after the entries of
    v), and so is computed only by the 'flint' engine. Unlike the other zeta
    functions, the fine version is the default.

    INPUT:

    - ``P`` -- a finite graphical forest poset: a Sage poset whose Hasse
      diagram is a forest
    - ``n`` -- a positive integer
    %s
    OUTPUT: an element of the fraction field of Q[Y, T] (coarse) or of
    Q[Y, T_v : v in L] (fine).

    EXAMPLES::

        sage: from idthick import forest_P_Igusa, tree_poset
        sage: Z = forest_P_Igusa(tree_poset(3, 0), 2, fine=False)
        sage: Z.parent()
        Fraction Field of Multivariate Polynomial Ring in Y, T over Rational Field
    """
    _check_forest(P)
    n = _positive_n(n)
    sub = None if fine else "coarse"
    return _padic(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                  seed=seed, factored=factored)


def reduced_zeta_function(P, n, fine=False, engine="auto", threads=None, seed=None,
                          factored=False, verbose=False):
    """The reduced zeta function of the poset P at n.

    INPUT:

    - ``P`` -- a finite graphical forest poset: a Sage poset whose Hasse
      diagram is a forest
    - ``n`` -- a positive integer
    %s
    OUTPUT: an element of the fraction field of Q[t] (coarse) or of
    Q[t_x : x in P] (fine).

    EXAMPLES::

        sage: from idthick import reduced_zeta_function, tree_poset
        sage: Z = reduced_zeta_function(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Univariate Polynomial Ring in t over Rational Field
    """
    _check_forest(P)
    n = _positive_n(n)
    sub = "fine-reduced" if fine else "reduced"
    return _padic(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                  seed=seed, factored=factored)


for _f in (local_zeta_function, topological_zeta_function, forest_P_Igusa,
           reduced_zeta_function):
    _f.__doc__ = _f.__doc__ % _COMMON_ARGS
del _f
