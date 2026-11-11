"""The zeta functions of a poset P at n: local, topological, P-Igusa, reduced.

Each is a rational function computed by one recursion over the lattice L of
P-partitions of P with values in {0, ..., n} (a transfer-matrix sum over
comparable pairs of L, or over covers for the topological one), with weights
that are products of Gaussian binomials. They differ in the substitution
applied to the variables; ``fine=True`` keeps one variable per element of P
(or per lattice point, for P_Igusa) where the coarse version has one.

    local_zeta_function        coarse: Q(q, t)         fine: Q(q, t_x : x in P)
    topological_zeta_function  coarse: Q(s)            fine: Q(s_x : x in P)
    P_Igusa                    coarse: Q(Y, T)         fine: Q(Y, T_v : v in L)
    reduced_zeta_function      coarse: Q(t)            fine: Q(t_x : x in P)

Three engines evaluate the recursion:

'modular'  Run in C on numbers modulo primes p < 2^31 -- no polynomials, no
           expression swell, SIMD over batches of points, pthreads over
           batches -- and the rational function is reconstructed from its
           values (see _reconstruct.py). Coarse versions only. Correct with
           overwhelming probability: every result is checked at random points
           modulo a prime that played no part in computing it.
'flint'    Exact rational functions over FLINT (python-flint's fmpz_mpoly),
           denominators kept as products of known irreducible factors, so
           no polynomial gcds. Every version. Needs python-flint
           (``sage -pip install python-flint``).
'sage'     The same exact recursion in Sage's fraction field; the fallback
           when python-flint is missing.

``engine='auto'`` (the default) picks 'modular' when it applies and the
lattice is not tiny, otherwise 'flint' if available, else 'sage'.

Every engine returns the same canonical pair N/D: integer coefficients, no
common integer factor, denominator with positive leading coefficient.

``threads`` (default: all cores, or IDTHICK_THREADS) is the number of
pthreads the modular engine spreads its evaluation points over. To compute
many invariants at once, use ``compute_many``, which gives each worker
process one thread.
"""

import math
import random
import time

import numpy as np
from sage.all import (Factorization, PolynomialRing, QQ, ZZ, binomial,
                      cyclotomic_polynomial, q_binomial)
from sage.rings.fraction_field_element import FractionFieldElement_1poly_field

from . import _kernel, _reconstruct
from . import database as _database
from .Grassmannians import (_cover_arcs, _gap_factors, _in_n_out_sets,
                            _in_out_sets, _pairs_to_binomials, poset_to_networkx)
from .gen_functions import lattice_points, _lattice_context
from .trees import is_delta_chain

__all__ = ["local_zeta_function",
           "topological_zeta_function",
           "P_Igusa",
           "reduced_zeta_function",
           "euler_ringel_form"]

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
# engines win: reconstruction has a fixed cost of a few dozen kernel calls.
AUTO_MODULAR_MIN = {"padic": 300, "top": 100}


def _have_flint():
    try:
        import flint  # noqa: F401
        return True
    except ImportError:
        return False


# ------------------------------------------------------------ Euler-Ringel
def _gap_pairs(u, v, D, N_minus, N_plus):
    """Integer (numerator, denominator) pairs whose q-binomial product is the
    local weight B_{u,v} for the single gap u |> v."""
    pairs = [(u[x], v[x]) for x in D]
    pairs += [(u[p] - v[w], u[w] - v[w]) for (p, w) in N_minus]
    pairs += [(u[z] - v[p], v[z] - v[p]) for (p, z) in N_plus]
    return pairs


def _euler_ringel_sets(P):
    """The in/out data of P that :func:`euler_ringel_form` runs on. Depends on
    P alone, so compute it once per P and pass it to euler_ringel_form."""
    return _in_n_out_sets(poset_to_networkx(P, dual=True))


def euler_ringel_form(P, n, v, sets=None):
    """The Euler-Ringel form of the P-partition v (a tuple indexed like
    ``list(P)``, entries in {0, ..., n}).

    ``sets`` is the precomputed ``_euler_ringel_sets(P)``, worth passing when
    evaluating many v for one P.
    """
    D, N_minus, N_plus = _euler_ringel_sets(P) if sets is None else sets
    d_sum = sum(v[u] * (n - v[u]) for u in D)
    minus_sum = sum(v[x] * (v[nx] - v[x]) for nx, x in N_minus)
    plus_sum = sum((v[x] - v[nx]) * (n - v[x]) for nx, x in N_plus)
    return d_sum + minus_sum + plus_sum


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
    L = lattice_points(P, n)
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


# ------------------------------------------------------- canonical form
# Sage keeps a multivariate fraction as whatever (numerator, denominator)
# pair its arithmetic produced -- the gcd is removed, but not a constant
# factor -- so one rational function can come out as N/D, (-N)/(-D) or
# (cN)/(cD) depending on how it was computed (the pairs of a naive sum depend on the
# order of its terms). IdThick returns one canonical pair instead, the
# same from every engine: integer coefficients, no common integer factor,
# denominator with positive leading coefficient. (Univariate rings over a
# field are left to Sage, which makes the denominator monic.)
def _canonical(Z):
    if isinstance(Z, FractionFieldElement_1poly_field):
        return Z
    from sage.all import gcd as _gcd, lcm as _lcm
    from sage.rings.fraction_field_element import FractionFieldElement
    N, D = Z.numerator(), Z.denominator()
    coeffs = list(N.coefficients()) + list(D.coefficients())
    c = _lcm([ZZ(QQ(x).denominator()) for x in coeffs])
    g = _gcd([ZZ(QQ(x) * c) for x in coeffs])
    k = QQ(c) / QQ(g)
    if D.lc() < 0:
        k = -k
    if k == 1:
        return Z
    N, D = N * k, D * k
    try:                                  # already coprime: no gcd needed
        return FractionFieldElement(Z.parent(), N, D, coerce=False, reduce=False)
    except Exception:
        F = Z.parent()
        return F(N) / F(D)


# --------------------------------------------------------------- exact
class _SageArith(object):
    """Exact arithmetic in Sage's fraction field."""

    def __init__(self, R):
        self.R = R
        self.nv = R.ngens()
        self.F = R.fraction_field()
        self.one, self.zero = self.F(1), self.F(0)

    def const(self, c):
        return self.F(c)

    def mono(self, exps):
        g = self.R.gens()
        r = self.R(1)
        for x, e in zip(g, exps):
            if e:
                r *= x ** e
        return r

    def poly(self, p):
        return self.F(p)

    def frac(self, num, den):
        return self.F(num) / self.F(den)

    def add(self, a, b):
        return a + b

    def mul(self, a, b):
        return a * b

    def gauss(self, a, b, var):
        return self.F(q_binomial(a, b, self.R.gens()[var]))

    def gen(self, i):
        return self.R.gens()[i]

    def result(self, x):
        return x


class _Frac(object):
    """N / (c * prod f^e) in lowest terms: N an integer polynomial, c > 0,
    F = {factor key: e > 0} over irreducible primitive factors f; v = N(pt)."""
    __slots__ = ("N", "c", "F", "v")

    def __init__(self, N, c, F, v):
        self.N, self.c, self.F, self.v = N, c, F, v


class _FlintArith(object):
    """Exact arithmetic over FLINT (fmpz_mpoly) with factored denominators.

    Every denominator in the recursions is a product of a few small known
    polynomials -- 1 - x_v, the outer 1 - x, powers of q, linear forms -- so
    a fraction is kept as N / (c prod f^e) with the f irreducible (each small
    polynomial is factored once, by FLINT). Products and sums only multiply
    numerators by the factors they lack; no polynomial gcd is ever taken.
    Fractions stay in lowest terms by exact division, and only where a factor
    can cancel at all: in a product, the factors of one side's denominator
    against the other side's numerator; in a sum, the factors with the same
    exponent on both sides (any other factor divides exactly one of the two
    terms of the new numerator, so not their sum).

    Such a trial division almost always fails, and costs as much as a gcd. So
    every numerator carries its exact value at a fixed integer point; as
    evaluation is a ring map, f | N forces f(pt) | N(pt), and the division is
    tried only when that integer test passes. The point affects the speed
    only, never the result."""

    def __init__(self, R):
        import flint
        self.R = R
        names = tuple(str(g) for g in R.gens())
        self.nv = len(names)
        self.ctx = flint.fmpz_mpoly_ctx.get(names, "lex")
        self.ONE = self.ctx.from_dict({(0,) * self.nv: 1})
        self.one, self.zero = _Frac(self.ONE, 1, {}, 1), None
        self.fac, self.raw, self.val = {}, {}, {}   # factor key -> f, f(pt), test value
        self._inv = {}                              # denominator -> its inverse
        rnd = random.Random(12345)
        self.pt = [rnd.randrange(1 << 15, 1 << 16) for _ in range(self.nv)]

    def _ev(self, poly):
        return int(poly(*self.pt))

    def const(self, c):
        c = int(c)
        return _Frac(self.ONE * c, 1, {}, c) if c else None

    def mono(self, exps):
        return self.ctx.from_dict({tuple(int(e) for e in exps): 1})

    def poly(self, p):
        return _Frac(p, 1, {}, self._ev(p)) if p != 0 else None

    def gen(self, i):
        return self.mono([1 if j == i else 0 for j in range(self.nv)])

    def gauss(self, a, b, var):
        y = self.gen(var)
        T = {}
        for i in range(a + 1):
            T[i, 0] = T[i, i] = self.ONE
            for j in range(1, i):
                T[i, j] = T[i - 1, j - 1] + y ** j * T[i - 1, j]
        return self.poly(T[a, b])

    def _inverse(self, den):
        key = tuple(sorted(den.to_dict().items()))
        inv = self._inv.get(key)
        if inv is None:
            unit, facs = den.factor()
            F = {}
            for f, e in facs:
                k = tuple(sorted(f.to_dict().items()))
                if k not in self.fac:
                    fv = self._ev(f)
                    self.fac[k], self.raw[k] = f, fv
                    # f(pt) = 0 or +-1 would make the test useless: then
                    # always trial-divide by f
                    self.val[k] = fv if abs(fv) > 1 else None
                F[k] = F.get(k, 0) + int(e)
            s = 1 if unit > 0 else -1
            inv = self._inv[key] = (s, abs(int(unit)), F)
        s, c, F = inv
        return _Frac(self.ONE * s, c, dict(F), s)

    def frac(self, num, den):
        return self.mul(self.poly(num), self._inverse(den))

    def _cancel(self, N, v, F, keys):
        """Divide N (value v) by the factors `keys` of F as often as they go."""
        for k in keys:
            e = F.get(k, 0)
            if not e:
                continue
            f, fv = self.fac[k], self.val[k]
            while e:
                if fv is not None and v % fv:
                    break
                Q, r = divmod(N, f)
                if r != 0:
                    break
                N, e = Q, e - 1
                v = v // fv if fv is not None else self._ev(N)
            if e:
                F[k] = e
            else:
                del F[k]
        return N, v

    @staticmethod
    def _content(N, v, c):
        if c != 1:
            g = math.gcd(v, c)             # the content of N divides v
            if g > 1:
                g = math.gcd(int(N.content()), g)
                if g > 1:
                    N, v, c = N / g, v // g, c // g
        return N, v, c

    def mul(self, a, b):
        if a is None or b is None:
            return None
        Na, va, Fb = a.N, a.v, dict(b.F)
        if Fb and not Na.is_constant():
            Na, va = self._cancel(Na, va, Fb, list(Fb))
        Nb, vb, Fa = b.N, b.v, dict(a.F)
        if Fa and not Nb.is_constant():
            Nb, vb = self._cancel(Nb, vb, Fa, list(Fa))
        for k, e in Fb.items():
            Fa[k] = Fa.get(k, 0) + e
        N, v, c = self._content(Na * Nb, va * vb, a.c * b.c)
        return _Frac(N, c, Fa, v)

    def add(self, a, b):
        if a is None:
            return b
        if b is None:
            return a
        c = a.c * b.c // math.gcd(a.c, b.c)
        ka, kb = c // a.c, c // b.c
        Na, va, Nb, vb = a.N, a.v * ka, b.N, b.v * kb
        if ka != 1:
            Na = Na * ka
        if kb != 1:
            Nb = Nb * kb
        F, same = dict(a.F), []
        ma = mb = None                     # the factors each side lacks
        for k, e in b.F.items():
            ea = F.get(k, 0)
            if ea == e:
                same.append(k)
            elif ea < e:
                g = self.fac[k] ** (e - ea)
                ma = g if ma is None else ma * g
                va *= self.raw[k] ** (e - ea)
                F[k] = e
        for k, ea in a.F.items():
            eb = b.F.get(k, 0)
            if eb < ea:
                g = self.fac[k] ** (ea - eb)
                mb = g if mb is None else mb * g
                vb *= self.raw[k] ** (ea - eb)
        if ma is not None:
            Na = Na * ma
        if mb is not None:
            Nb = Nb * mb
        N = Na + Nb
        if N == 0:
            return None
        v = va + vb
        if same:
            N, v = self._cancel(N, v, F, same)
        N, v, c = self._content(N, v, c)
        return _Frac(N, c, F, v)

    def result(self, x):
        """The canonical Sage fraction (see _canonical)."""
        from sage.rings.fraction_field_element import FractionFieldElement
        R = self.R
        F = R.fraction_field()
        if x is None:
            return F(0)
        uni = R.ngens() == 1

        def conv(f):
            return R({(k[0] if uni else k): ZZ(int(c)) for k, c in f.to_dict().items()})
        # The expanded denominator can be far larger than anything in the
        # recursion: multiply it out in Sage from its few factors.
        N, D = conv(x.N), R(x.c)
        for k, e in x.F.items():
            D *= conv(self.fac[k]) ** e
        if uni:
            return _canonical(F(N) / F(D))
        # lowest terms, integer content 1: only the sign is left to fix
        if D.lc() < 0:
            N, D = -N, -D
        return FractionFieldElement(F, N, D, coerce=False, reduce=False)

    def result_factored(self, x):
        """(N, Factorization of D) over Q, as the modular engine gives with
        factored=True: the denominator's irreducible factors are never
        multiplied out."""
        RQ = self.R.change_ring(QQ)
        if x is None:
            return RQ(0), Factorization([], unit=RQ(1))
        uni = RQ.ngens() == 1

        def conv(f):
            return RQ({(k[0] if uni else k): QQ(int(c)) for k, c in f.to_dict().items()})
        facs = sorted(((conv(self.fac[k]), e) for k, e in x.F.items()),
                      key=lambda fe: (fe[0].degree(), str(fe[0])))
        return conv(x.N) / x.c, Factorization(facs, unit=RQ(1), sort=False, simplify=False)


def _beta_table(A, sigs, ysign, var):
    """Value of every signature: the product of its [a, b]_Y, Y = gen^ysign
    (ysign = 0: Y = 1, ordinary binomials)."""
    out = []
    cache = {}
    for codes in sigs:
        if codes is None:
            out.append(A.zero)
            continue
        val = A.one
        e = 0
        for a, b in codes:
            if ysign == 0:
                val = A.mul(val, A.const(int(binomial(a, b))))
                continue
            if (a, b) not in cache:
                cache[a, b] = A.gauss(a, b, var)
            val = A.mul(val, cache[a, b])
            e += b * (a - b)
        if ysign < 0 and e:
            # [a, b]_{q^-1} = q^{-b(a-b)} [a, b]_q
            qe = [0] * A.nv
            qe[var] = e
            val = A.mul(val, A.frac(A.mono([0] * A.nv), A.mono(qe)))
        out.append(val)
    return out


def _exact_padic(P, n, sub, backend, verbose, factored=False):
    m, arcs = len(P), _cover_arcs(P)
    R = _padic_ring(P, n, sub)
    A = _FlintArith(R) if backend == "flint" else _SageArith(R)
    ctx = _lattice_context(m, arcs, n, 0)
    V, S, XI, code = ctx.points()
    row, pw, ps = ctx.pairs()
    lo, hi, hh, _, _ = ctx.bounds()
    NL = ctx.npoints
    nv = A.nv
    # the substitution: Y, x_v, outer
    if sub == "coarse":
        ysign, var = 1, 0
        xmono = lambda i: [0, 1]
        outer = [0, 1]
    elif sub == "gr-submod":
        ysign, var = -1, 0
        xmono = lambda i: [int(XI[i]), int(S[i])]
        outer = [0, n * m]
    elif sub == "reduced":
        ysign, var = 0, 0
        xmono = lambda i: [int(S[i])]
        outer = [n * m]
    elif sub == "fine-gr-submod":
        ysign, var = -1, 0
        xmono = lambda i: [int(XI[i])] + [int(x) for x in V[i]]
        outer = [0] + [n] * m
    elif sub == "fine-reduced":
        ysign, var = 0, 0
        xmono = lambda i: [int(x) for x in V[i]]
        outer = [n] * m
    else:                                   # one variable per lattice point
        ysign, var = 1, 0
        L = lattice_points(P, n)
        where = {tuple(int(x) for x in v): k + 1 for k, v in enumerate(L)}

        def xmono(i):
            e = [0] * nv
            e[where[tuple(int(x) for x in V[i])]] = 1
            return e
        outer = [0] * (nv - 1) + [1]
    betas = _beta_table(A, ctx.signatures(), ysign, var)
    one_poly = A.mono([0] * nv)
    if NL:
        owner = np.repeat(np.arange(NL), np.diff(row))
        last = np.full(NL, -1, dtype=np.int64)
        if len(pw):
            np.maximum.at(last, pw.astype(np.int64), owner)
        free_at = {}
        for w, i in enumerate(last.tolist()):
            if i >= 0:
                free_at.setdefault(i, []).append(w)
    h = {}
    total = betas[hh]
    t0 = time.time()
    for i in range(NL):
        acc = betas[lo[i]]
        for e in range(int(row[i]), int(row[i + 1])):
            acc = A.add(acc, A.mul(betas[ps[e]], h[int(pw[e])]))
        x = A.mono(xmono(i))
        xf = A.frac(x, one_poly - x)
        hv = A.mul(xf, acc)
        total = A.add(total, A.mul(betas[hi[i]], hv))
        h[i] = hv
        for w in free_at.get(i, ()):
            h.pop(w, None)
        if verbose and i and i % 2000 == 0:
            print("  %d / %d points (%.1fs)" % (i, NL, time.time() - t0))
    out = A.mul(total, A.frac(one_poly, one_poly - A.mono(outer)))
    return A.result_factored(out) if factored else A.result(out)


def _exact_top(P, n, sub, backend, verbose, factored=False):
    m, arcs = len(P), _cover_arcs(P)
    R = _top_ring(P, sub)
    A = _FlintArith(R) if backend == "flint" else _SageArith(R)
    ctx = _lattice_context(m, arcs, n, 1)
    V, S, XI, code = ctx.points()
    row, pw, ps = ctx.pairs()
    lo, hi, hh, up, down = ctx.bounds()
    NL = ctx.npoints
    nv = A.nv
    betas = _beta_table(A, ctx.signatures(), 0, 0)
    gens = [A.gen(i) for i in range(nv)]
    one_poly = A.mono([0] * nv)
    if sub == "gr-submod":
        lin = lambda i: gens[0] * int(S[i]) - one_poly * int(XI[i])
        outer = gens[0] * (n * m)
    else:
        def lin(i):
            f = one_poly * (-int(XI[i]))
            for k in range(m):
                if V[i][k]:
                    f = f + gens[k] * int(V[i][k])
            return f
        outer = gens[0] * 0
        for k in range(m):
            outer = outer + gens[k] * n
    Av = [None] * NL
    top = A.zero
    for i in range(NL):
        wt = A.frac(one_poly, lin(i))
        if not up[i]:
            acc = betas[lo[i]]
        else:
            acc = A.zero
            for e in range(int(row[i]), int(row[i + 1])):
                acc = A.add(acc, A.mul(betas[ps[e]], Av[int(pw[e])]))
        Av[i] = A.mul(wt, acc)
        if not down[i]:
            top = A.add(top, A.mul(betas[hi[i]], Av[i]))
    if NL == 0:
        top = betas[hh]
    out = A.mul(top, A.frac(one_poly, outer))
    return A.result_factored(out) if factored else A.result(out)


# ------------------------------------------------------------- dispatch
def _engine(engine, kind, sub, work):
    modular_ok = (sub in _MODULAR_PADIC) if kind == "padic" else (sub == "gr-submod")
    if engine == "auto":
        if modular_ok and work >= AUTO_MODULAR_MIN[kind]:
            return "modular"
        return "flint" if _have_flint() else "sage"
    if engine == "modular" and not modular_ok:
        raise NotImplementedError("the modular engine does not handle sub=%r "
                                  "(use engine='flint' or 'sage')" % (sub,))
    if engine == "flint" and not _have_flint():
        raise ImportError("engine='flint' needs python-flint: sage -pip install python-flint")
    if engine not in ("modular", "flint", "sage"):
        raise ValueError("engine must be 'auto', 'modular', 'flint' or 'sage'")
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
    if eng != "modular":
        if factored and eng != "flint":
            raise ValueError("factored=True needs the modular or flint engine")
        Z = _exact_padic(P, n, sub, eng, verbose, factored)
        return Z if eng == "flint" else _canonical(Z)    # flint: canonical already
    if ctx.minxi < 0:
        raise NotImplementedError("negative xi; use an exact engine")
    spec = _MODULAR_PADIC[sub]
    prob = _PadicProblem(ctx, spec, n, m, delta_chain=is_delta_chain(arcs, m))
    terms, factors, shape = _reconstruct.reconstruct(
        prob, random.Random(seed), threads, verbose)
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
    if eng != "modular":
        if factored and eng != "flint":
            raise ValueError("factored=True needs the modular or flint engine")
        Z = _exact_top(P, n, sub, eng, verbose, factored)
        return Z if eng == "flint" else _canonical(Z)
    prob = _TopProblem(ctx)
    terms, factors, shape = _reconstruct.reconstruct(
        prob, random.Random(seed), threads, verbose)
    Z = _modular_result(_top_ring(P, sub), 1, terms, factors, shape,
                        factored, integral_ring=True)
    return Z if factored else _canonical(Z)


def _invariant_data(P, n, kind="padic", threads=None, seed=None, verbose=False):
    """The modular engine's raw answer, without Sage objects: a dict with
    'terms' {(i, j): coefficient} of the numerator (in X, T = q, t for
    p-adic 'gr-submod'; (j,) in s for topological), 'factors' [(repr, e)]
    of the denominator and the lattice sizes. Handy for storage and for
    checking against other implementations."""
    n = int(n)
    m, arcs = len(P), _cover_arcs(P)
    if kind == "padic":
        ctx = _lattice_context(m, arcs, n, 0)
        prob = _PadicProblem(ctx, _MODULAR_PADIC["gr-submod"], n, m, delta_chain=is_delta_chain(arcs, m))
    else:
        ctx = _lattice_context(m, arcs, n, 1)
        prob = _TopProblem(ctx)
    terms, factors, (rows, cols) = _reconstruct.reconstruct(
        prob, random.Random(seed), threads, verbose)
    return {"terms": {divmod(k, cols): c for k, c in terms.items()},
            "factors": [(f, e) for f, e in factors],
            "points": ctx.npoints, "pairs": ctx.npairs}


# --------------------------------------------------------------- public
_COMMON_ARGS = """
    - ``fine`` -- if True, one variable per element of P instead of one in all
    - ``engine`` -- 'auto' (default), 'modular', 'flint' or 'sage'; the
      modular engine handles the coarse version only
    - ``threads`` -- C threads for the modular engine (default: all cores,
      or the environment variable IDTHICK_THREADS)
    - ``seed`` -- make the modular engine's random choices reproducible
    - ``factored`` -- return (numerator, Factorization of the denominator)
      instead of the quotient, without multiplying the denominator out
      (modular and flint engines; the 'sage' engine does not support it)
    - ``verbose`` -- print the lattice size, the engine and progress
"""


def local_zeta_function(P, n, fine=False, engine="auto", threads=None, seed=None,
                        factored=False, verbose=False, database=True):
    """The local zeta function of the poset P at n.

    INPUT:

    - ``P`` -- a finite Sage poset (a forest poset for the modular engine)
    - ``n`` -- a non-negative integer
    %s
    - ``database`` -- True (default): if an IdThick database is found (see
      ``set_database``) and stores this coarse function, read it from there
      instead of computing it. False: always compute. A file name: use that
      database. Lookups happen only with ``engine='auto'`` and ``fine=False``;
      naming an engine always computes.
    OUTPUT: an element of the fraction field of Q[q, t] (coarse) or of
    Q[q, t_x : x in P] (fine, one variable t_x for each element x of P).

    EXAMPLES::

        sage: from IdThick import local_zeta_function, tree_poset
        sage: Z = local_zeta_function(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Multivariate Polynomial Ring in q, t over Rational Field
    """
    if database and not fine and engine == "auto":
        Z = _database.lookup(P, n, "padic", database, factored, verbose)
        if Z is not None:
            return Z
    sub = "fine-gr-submod" if fine else "gr-submod"
    return _padic(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                  seed=seed, factored=factored)


def topological_zeta_function(P, n, fine=False, engine="auto", threads=None, seed=None,
                              factored=False, verbose=False, database=True):
    """The topological zeta function of the poset P at n.

    INPUT:

    - ``P`` -- a finite Sage poset (a forest poset for the modular engine)
    - ``n`` -- a non-negative integer
    %s
    - ``database`` -- True (default): if an IdThick database is found (see
      ``set_database``) and stores this coarse function, read it from there
      instead of computing it. False: always compute. A file name: use that
      database. Lookups happen only with ``engine='auto'`` and ``fine=False``;
      naming an engine always computes.
    OUTPUT: an element of the fraction field of Z[s] (coarse) or of
    Q[s_x : x in P] (fine).

    EXAMPLES::

        sage: from IdThick import topological_zeta_function, tree_poset
        sage: Z = topological_zeta_function(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Univariate Polynomial Ring in s over Integer Ring
    """
    if database and not fine and engine == "auto":
        Z = _database.lookup(P, n, "topological", database, factored, verbose)
        if Z is not None:
            return Z
    sub = "fine-gr-submod" if fine else "gr-submod"
    return _topological(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                        seed=seed, factored=factored)


def P_Igusa(P, n, fine=False, engine="auto", threads=None, seed=None,
            factored=False, verbose=False):
    """The P-Igusa function of the poset P at n.

    The coarse version is in Y and T. The fine version has a variable T_v for
    each point v of the lattice L of P-partitions (named after the entries of
    v), and so is computed only by the exact engines.

    INPUT:

    - ``P`` -- a finite Sage poset
    - ``n`` -- a non-negative integer
    %s
    OUTPUT: an element of the fraction field of Q[Y, T] (coarse) or of
    Q[Y, T_v : v in L] (fine).

    EXAMPLES::

        sage: from IdThick import P_Igusa, tree_poset
        sage: Z = P_Igusa(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Multivariate Polynomial Ring in Y, T over Rational Field
    """
    sub = None if fine else "coarse"
    return _padic(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                  seed=seed, factored=factored)


def reduced_zeta_function(P, n, fine=False, engine="auto", threads=None, seed=None,
                          factored=False, verbose=False):
    """The reduced zeta function of the poset P at n.

    INPUT:

    - ``P`` -- a finite Sage poset (a forest poset for the modular engine)
    - ``n`` -- a non-negative integer
    %s
    OUTPUT: an element of the fraction field of Q[t] (coarse) or of
    Q[t_x : x in P] (fine).

    EXAMPLES::

        sage: from IdThick import reduced_zeta_function, tree_poset
        sage: Z = reduced_zeta_function(tree_poset(3, 0), 2)
        sage: Z.parent()
        Fraction Field of Univariate Polynomial Ring in t over Rational Field
    """
    sub = "fine-reduced" if fine else "reduced"
    return _padic(P, n, sub, verbose=verbose, engine=engine, threads=threads,
                  seed=seed, factored=factored)


for _f in (local_zeta_function, topological_zeta_function, P_Igusa, reduced_zeta_function):
    _f.__doc__ = _f.__doc__ % _COMMON_ARGS
del _f
