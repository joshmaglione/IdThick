"""The 'flint' engine: the recursions of zeta_functions.py in exact arithmetic.

Rational functions are kept over FLINT (python-flint's fmpz_mpoly) with their
denominators as products of known irreducible factors, so no polynomial gcd
is ever taken (see _FlintArith). It handles every version, coarse and fine.
``_canonical``, the canonical pair N/D that both engines return, is here too.
"""

import math
import random
import time

import numpy as np
from sage.all import Factorization, QQ, ZZ, binomial
from sage.rings.fraction_field_element import FractionFieldElement_1poly_field

from ._posets import _cover_arcs
from .P_partitions import bounded_P_partitions, _lattice_context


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


# ------------------------------------------------------------ flint arithmetic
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


def _exact_padic(P, n, sub, R, verbose, factored=False):
    """The p-adic recursion of P at n under `sub`, in the ring R."""
    m, arcs = len(P), _cover_arcs(P)
    A = _FlintArith(R)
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
        L = bounded_P_partitions(P, n)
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


def _exact_top(P, n, sub, R, verbose, factored=False):
    """The topological recursion of P at n under `sub`, in the ring R."""
    m, arcs = len(P), _cover_arcs(P)
    A = _FlintArith(R)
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
