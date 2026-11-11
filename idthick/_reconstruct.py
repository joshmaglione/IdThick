"""IdThick's modular engine: a rational function from its values mod p.

The invariants are rational functions in one variable (topological: s;
'reduced': t) or two (p-adic 'gr-submod': q, t; 'coarse': Y, T). The C kernel
evaluates them at any point modulo a prime p < 2^31 in time linear in the
number of pairs of L, with no expression swell. What is left is to recover
Z = N / D from values, which is done here:

1. Denominator. Every factor of the reduced denominator is known in advance
   up to multiplicity: it divides q^E (1 - t^(nm)) prod_v (1 - q^xi(v) t^|v|),
   so it is a product of cyclotomic pieces Phi_d(q^a t^b) (topological:
   linear forms b s - a). Z is reconstructed along a random line in each
   variable (maximal-quotient rational reconstruction, with the number of
   points doubled until the fit is overdetermined and checked at fresh
   points), and each line's denominator is split against the candidates.
   That gives every multiplicity, the monomial part, and the degrees of
   N = Z * D. Two independent probes (different primes and lines) are taken
   and the maxima used, so an unlucky line cannot shrink a degree.

2. Numerator. N is a polynomial of known bidegree (dX, dT). Evaluate Z on a
   (dX+1) x (dT+1) grid of random nodes, multiply by D, and interpolate:
   C = Vx^-1 . N . Vt^-T (inverse Vandermonde matrices, O(d^2) each; the
   products run in C).

3. Lifting. Repeat step 2 for further primes, combine by the Chinese remainder
   theorem, and after every prime lift the coefficients to integers
   (symmetric residues) or, failing that, rationals (Wang's rational
   reconstruction). A lift is accepted only once N/D agrees with the kernel
   at random points modulo a prime never used for the grid.

The result is correct unless a random choice was unlucky and the final check
still passed, which for p ~ 2^31 has probability of order deg / p per checked
point; three points are checked. Every step that could be fooled by an
unlucky choice (a degree drop on a line, a vanishing denominator at a node)
is either detected and retried or caught by that check.
"""

import math
import random
from fractions import Fraction

import numpy as np

from . import _kernel as K


# ------------------------------------------------------------------ primes
def _is_prime(n):
    if n < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _primes(count, below=1 << 31):
    out, c = [], below - 1
    while len(out) < count:
        if _is_prime(c):
            out.append(c)
        c -= 2
    return out


_ALL = _primes(1024)
CHECK_PRIMES = _ALL[-4:]          # never used for a grid
PRIMES = _ALL[:-4]


# ------------------------------------------------------------ polynomials
_PHI = {}


def cyclotomic(d):
    """Phi_d as an integer coefficient list, constant term first."""
    got = _PHI.get(d)
    if got is not None:
        return got
    num = [-1] + [0] * (d - 1) + [1]                    # x^d - 1
    for e in range(1, d):
        if d % e == 0:
            den = cyclotomic(e)
            q = [0] * (len(num) - len(den) + 1)
            r = list(num)
            for i in range(len(q) - 1, -1, -1):
                c = r[i + len(den) - 1]                 # den is monic
                q[i] = c
                if c:
                    for j, dj in enumerate(den):
                        r[i + j] -= c * dj
            num = q
    _PHI[d] = num
    return num


def divisors(g):
    return [d for d in range(1, g + 1) if g % d == 0]


def _polyval(coeffs, x, p):
    r = 0
    for c in reversed(coeffs):
        r = (r * x + c) % p
    return r


def _deg(c):
    d = len(c) - 1
    while d >= 0 and c[d] == 0:
        d -= 1
    return d


def _val(c):
    """Index of the lowest nonzero coefficient (the valuation), or 0."""
    for i, x in enumerate(c):
        if x:
            return i
    return 0


def _powvec(base, e, p):
    """base**e mod p for a numpy uint64 vector."""
    r = np.ones_like(base)
    b = base % p
    while e:
        if e & 1:
            r = r * b % p
        b = b * b % p
        e >>= 1
    return r


class Factor(object):
    """A candidate irreducible piece of the denominator.

    'cyclo'  Phi_d(X^a T^b)   (p-adic; univariate problems have a = 0)
    'lin'    b T - a          (topological, T = s)
    'monoX'  X                'monoT'  T
    """

    __slots__ = ("kind", "a", "b", "d")

    def __init__(self, kind, a=0, b=0, d=1):
        self.kind, self.a, self.b, self.d = kind, int(a), int(b), int(d)

    def key(self):
        return (self.kind, self.a, self.b, self.d)

    def __repr__(self):
        if self.kind == "cyclo":
            return "Phi_%d(X^%d T^%d)" % (self.d, self.a, self.b)
        if self.kind == "lin":
            return "(%d T - %d)" % (self.b, self.a)
        return self.kind[-1]

    def deg(self):
        """(degree in X, degree in T)"""
        if self.kind == "cyclo":
            e = len(cyclotomic(self.d)) - 1
            return (self.a * e, self.b * e)
        if self.kind == "lin":
            return (0, 1)
        return (1, 0) if self.kind == "monoX" else (0, 1)

    def spec_T(self, p, x0):
        """Monic coefficient list in T at X = x0, or None if constant in T."""
        if self.kind == "cyclo":
            if self.b == 0:
                return None
            phi = cyclotomic(self.d)
            c = pow(x0, self.a, p)
            out = [0] * (self.b * (len(phi) - 1) + 1)
            cj = 1
            for j, f in enumerate(phi):
                out[self.b * j] = f * cj % p
                cj = cj * c % p
            lc = out[-1]
            li = pow(lc, p - 2, p)
            return [x * li % p for x in out]
        if self.kind == "lin":
            return [(-self.a) * pow(self.b, p - 2, p) % p, 1]
        if self.kind == "monoT":
            return [0, 1]
        return None

    def spec_X(self, p, t0):
        """Monic coefficient list in X at T = t0, or None if constant in X."""
        if self.kind == "cyclo":
            if self.a == 0:
                return None
            phi = cyclotomic(self.d)
            c = pow(t0, self.b, p)
            out = [0] * (self.a * (len(phi) - 1) + 1)
            cj = 1
            for j, f in enumerate(phi):
                out[self.a * j] = f * cj % p
                cj = cj * c % p
            li = pow(out[-1], p - 2, p)
            return [x * li % p for x in out]
        if self.kind == "monoX":
            return [0, 1]
        return None

    def grid(self, p, xs, ts):
        """Values on the grid rows xs x columns ts (numpy uint64)."""
        xs = np.asarray(xs, dtype=np.uint64)
        ts = np.asarray(ts, dtype=np.uint64)
        if self.kind == "cyclo":
            u = (_powvec(xs, self.a, p)[:, None] * _powvec(ts, self.b, p)[None, :]) % p
            acc = np.zeros_like(u)
            for c in reversed(cyclotomic(self.d)):
                acc = (acc * u + (c % p)) % p
            return acc
        if self.kind == "lin":
            row = (ts * (self.b % p) + (p - self.a % p)) % p
            return np.broadcast_to(row[None, :], (len(xs), len(ts))).copy()
        if self.kind == "monoX":
            return np.broadcast_to((xs % p)[:, None], (len(xs), len(ts))).copy()
        return np.broadcast_to((ts % p)[None, :], (len(xs), len(ts))).copy()

    def value(self, p, x, t):
        if self.kind == "cyclo":
            return _polyval([c % p for c in cyclotomic(self.d)], pow(x, self.a, p) * pow(t, self.b, p) % p, p)
        if self.kind == "lin":
            return (self.b * t - self.a) % p
        return x % p if self.kind == "monoX" else t % p


def cyclo_candidates(pairs):
    """Candidates for denominators made of factors 1 - X^a T^b, (a, b) in
    pairs (b > 0): Phi_d over primitive directions, d dividing any multiple
    that occurs. The union over *all* multiples matters: (0, 2) and (0, 3)
    both give the direction (0, 1) and each brings its own divisors."""
    by_dir = {}
    for a, b in pairs:
        a, b = int(a), int(b)
        if b <= 0:
            continue
        g = math.gcd(a, b)
        by_dir.setdefault((a // g, b // g), set()).add(g)
    out = []
    for (a, b), gs in sorted(by_dir.items()):
        ds = set()
        for g in gs:
            ds.update(divisors(g))
        out += [Factor("cyclo", a, b, d) for d in sorted(ds)]
    return out


def linear_candidates(pairs):
    """Candidates b T - a (primitive, b > 0) for linear factors b T - a."""
    seen = set()
    for a, b in pairs:
        a, b = int(a), int(b)
        if b <= 0:
            continue
        g = math.gcd(a, b)
        seen.add((a // g, b // g))
    return [Factor("lin", a, b) for a, b in sorted(seen)]


# ---------------------------------------------------------------- the driver
class Problem(object):
    """What the driver needs. Subclasses set nvars (1: variable T only;
    2: X and T), candidates, and implement evaluate(p, X, T, threads) ->
    (values, bad) on numpy arrays; valid_T/valid_X filter nodes cheaply."""

    nvars = 2
    candidates = ()

    def evaluate(self, p, X, T, threads):
        raise NotImplementedError

    def valid_X(self, p, xs):
        return np.asarray(xs) != 0

    def valid_T(self, p, ts):
        return np.asarray(ts) != 0


class ReconstructionError(RuntimeError):
    pass


def _sample(rng, p, count, avoid, valid):
    """count distinct residues in [2, p-1], not in avoid, passing valid."""
    out = []
    while len(out) < count:
        need = count - len(out)
        cand = [rng.randrange(2, p) for _ in range(need + 8)]
        cand = [c for c in dict.fromkeys(cand) if c not in avoid]
        if not cand:
            continue
        ok = valid(p, np.array(cand, dtype=np.uint64))
        for c, g in zip(cand, ok):
            if g and len(out) < count:
                out.append(c)
                avoid.add(c)
    return out


def _line(evaluate, p, rng, valid, log, what, start=None):
    """Rational function of one variable, mod p, from values: (num, den).
    start: expected number of points (from an earlier probe); otherwise the
    count grows from 32 by half again each time the fit is not yet
    overdetermined."""
    xs, ys, used = [], [], set()
    M = max(8, int(start)) if start else 32
    while True:
        while len(xs) < M:
            cand = _sample(rng, p, M - len(xs), used, valid)
            vals, bad = evaluate(np.array(cand, dtype=np.uint32))
            for x, v, b in zip(cand, vals, bad):
                if not b:
                    xs.append(x)
                    ys.append(int(v))
        num, den, mq = K.ratrecon(p, xs, ys)
        if mq >= 3:
            chk = _sample(rng, p, 4, used, valid)
            vals, bad = evaluate(np.array(chk, dtype=np.uint32))
            good = True
            for x, v, b in zip(chk, vals, bad):
                if b:
                    continue
                dv = _polyval(den, x, p)
                if dv == 0 or _polyval(num, x, p) * pow(dv, p - 2, p) % p != int(v):
                    good = False
                xs.append(x)
                ys.append(int(v))
            if good:
                log("  %s line: %d points, deg %d / %d" % (what, len(xs), _deg(num), _deg(den)))
                return num, den
        M = M * 3 // 2 + 1
        if M > (1 << 18):
            raise ReconstructionError("no rational function fits %s along a line" % what)


def _split(p, den, specs):
    """Multiplicity of each candidate in den (monic), and the remainder."""
    mult = {}
    rem = list(den)
    for i, f in specs:
        if f is None or len(f) < 2:
            continue
        c, rem = K.divcount(p, rem, f)
        if c:
            mult[i] = c
    return mult, rem


def _monomial_degree(rem):
    """k if rem is c * x^k, else None."""
    nz = [i for i, c in enumerate(rem) if c]
    return nz[0] if len(nz) == 1 else None


def _probe(problem, p, rng, threads, log, hint=None):
    """One look at the denominator and the degrees through two random lines
    (one per variable) mod p. hint: an earlier probe's result, used to size
    the lines (the fits are checked as always)."""
    cands = problem.candidates
    X1 = np.ones(1, dtype=np.uint32)
    if problem.nvars == 2:
        x0 = _sample(rng, p, 1, set(), problem.valid_X)[0]
    else:
        x0 = 1

    def ev_T(ts):
        return problem.evaluate(p, np.full(len(ts), x0, dtype=np.uint32), ts, threads)

    numT, denT = _line(ev_T, p, rng, problem.valid_T, log, "T",
                       start=(hint["dnT"] + hint["ddT"] + 8) if hint else None)
    if _deg(numT) < 0:
        return None
    multT, remT = _split(p, denT, [(i, f.spec_T(p, x0)) for i, f in enumerate(cands)])
    ET = _monomial_degree(remT)
    if ET is None:
        raise ReconstructionError("denominator along T is not a product of the "
                                  "expected factors (remainder of degree %d)" % _deg(remT))
    info = {"mult": dict(multT), "EX": 0, "ET": ET, "dnT": _deg(numT), "ddT": _deg(denT),
            "vT": _val(numT), "vX": 0}
    if problem.nvars == 2:
        t0 = _sample(rng, p, 1, set(), problem.valid_T)[0]

        def ev_X(xs):
            return problem.evaluate(p, xs, np.full(len(xs), t0, dtype=np.uint32), threads)

        numX, denX = _line(ev_X, p, rng, problem.valid_X, log, "X",
                           start=(hint["dnX"] + hint["ddX"] + 8) if hint and "dnX" in hint else None)
        multX, remX = _split(p, denX, [(i, f.spec_X(p, t0)) for i, f in enumerate(cands)])
        EX = _monomial_degree(remX)
        if EX is None:
            raise ReconstructionError("denominator along X is not a product of the "
                                      "expected factors (remainder of degree %d)" % _deg(remX))
        for i, c in multX.items():
            info["mult"][i] = max(info["mult"].get(i, 0), c)
        info.update(EX=EX, dnX=_deg(numX), ddX=_deg(denX), vX=_val(numX))
    return info


def _degrees(problem, info):
    cands = problem.candidates
    dX = info["EX"] + sum(e * cands[i].deg()[0] for i, e in info["mult"].items())
    dT = info["ET"] + sum(e * cands[i].deg()[1] for i, e in info["mult"].items())
    nT = info["dnT"] - info["ddT"] + dT
    nX = (info["dnX"] - info["ddX"] + dX) if problem.nvars == 2 else 0
    return nX, nT


class _CRT(object):
    def __init__(self):
        self.mod = 1
        self.vals = {}

    def add(self, p, res):
        nz = np.nonzero(res)[0].tolist()
        if self.mod == 1:
            self.vals = {i: int(res[i]) for i in nz}
            self.mod = p
            return
        inv = pow(self.mod % p, p - 2, p)
        M = self.mod
        new = {}
        for i in set(self.vals).union(nz):
            a = self.vals.get(i, 0)
            t = ((int(res[i]) - a) * inv) % p
            v = a + M * t
            if v:
                new[i] = v
        self.vals = new
        self.mod = M * p

    def int_lift(self):
        M, h = self.mod, self.mod // 2
        return {i: (v if v <= h else v - M) for i, v in self.vals.items()}

    def rat_lift(self, share=None):
        """The coefficients as fractions, from their residues mod M; None if
        they do not fit the bounds yet.

        share=None: each coefficient on its own, numerator and denominator
        both up to sqrt(M/2).
        share=k: the coefficients share one denominator of at most M^(1/k)
        bits' worth (built up as they are read), numerators up to
        M^(1-1/k)/2. Typical here: numerators of thousands of bits over a
        common denominator of a hundred (the gcds g in |v| s - xi = g (b s - a)),
        where this needs about half the primes of the balanced bound.
        Either way the lift is only a candidate: reconstruct checks it."""
        M = self.mod
        if share is None:
            bound = math.isqrt(M // 2)
            out = {}
            for i, u in self.vals.items():
                rs = _ratrecon(u, M, bound, bound)
                if rs is None:
                    return None
                out[i] = Fraction(*rs)
            return out
        Db = 1 << (M.bit_length() // share)
        Nb = (M - 1) // (2 * Db)
        L, out = 1, {}
        for i, u in self.vals.items():
            w = u * L % M
            if w <= Nb:
                out[i] = Fraction(w, L)
            elif M - w <= Nb:
                out[i] = Fraction(w - M, L)
            else:
                rs = _ratrecon(w, M, Nb, Db // L)
                if rs is None:
                    return None
                L *= rs[1]
                out[i] = Fraction(rs[0], L)
        return out


def _ratrecon(u, M, Nb, Db):
    """(r, s) with r = s u mod M, |r| <= Nb, 0 < s <= Db, gcd(r, s) = 1, or
    None. Unique when 2 Nb Db < M."""
    if Db < 1:
        return None
    r0, r1, s0, s1 = M, u % M, 0, 1
    while r1 > Nb:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if s1 == 0 or abs(s1) > Db or math.gcd(r1, abs(s1)) != 1:
        return None
    return (r1, s1) if s1 > 0 else (-r1, -s1)


def _grid_values(problem, p, xs, ts, used, rng, threads):
    """Z on the grid xs x ts; nodes where a denominator vanishes are replaced
    (a whole row in X, or a column for univariate problems) and redone."""
    rows, cols = len(xs), len(ts)
    vals = np.zeros((rows, cols), dtype=np.uint64)
    if problem.nvars == 1:
        todo = list(range(cols))
        while todo:
            T = np.array([ts[j] for j in todo], dtype=np.uint32)
            v, b = problem.evaluate(p, np.ones(len(todo), dtype=np.uint32), T, threads)
            again = []
            for r, j in enumerate(todo):
                if b[r]:
                    ts[j] = _sample(rng, p, 1, used, problem.valid_T)[0]
                    again.append(j)
                else:
                    vals[0, j] = v[r]
            todo = again
        return vals
    todo = list(range(rows))
    usedx = set(xs)
    while todo:
        Xg = np.repeat(np.array([xs[i] for i in todo], dtype=np.uint32), cols)
        Tg = np.tile(np.array(ts, dtype=np.uint32), len(todo))
        v, b = problem.evaluate(p, Xg, Tg, threads)
        v = v.reshape(len(todo), cols)
        b = b.reshape(len(todo), cols)
        again = []
        for r, i in enumerate(todo):
            if b[r].any():
                xs[i] = _sample(rng, p, 1, usedx, problem.valid_X)[0]
                again.append(i)
            else:
                vals[i] = v[r]
        todo = again
    return vals


def _check(problem, terms, factors, shape, rng, threads, npts=3, prime_index=0):
    """Does N/D agree with the kernel at random points mod a check prime?"""
    p = CHECK_PRIMES[prime_index % len(CHECK_PRIMES)]
    rows, cols = shape
    ok = 0
    tries = 0
    while ok < npts:
        tries += 1
        if tries > 20 * npts:
            return False
        x = _sample(rng, p, 1, set(), problem.valid_X)[0] if problem.nvars == 2 else 1
        t = _sample(rng, p, 1, set(), problem.valid_T)[0]
        vals, bad = problem.evaluate(p, np.array([x], dtype=np.uint32),
                                     np.array([t], dtype=np.uint32), threads)
        if bad[0]:
            continue
        dv = 1
        for f, e in factors:
            dv = dv * pow(f.value(p, x, t), e, p) % p
        if dv == 0:
            continue
        xp = [1] * rows
        for i in range(1, rows):
            xp[i] = xp[i - 1] * x % p
        tp = [1] * cols
        for j in range(1, cols):
            tp[j] = tp[j - 1] * t % p
        nv = 0
        for idx, c in terms.items():
            i, j = divmod(idx, cols)
            if isinstance(c, Fraction):
                c = c.numerator * pow(c.denominator % p, p - 2, p)
            nv = (nv + c * xp[i] * tp[j]) % p
        if nv != int(vals[0]) * dv % p:
            return False
        ok += 1
    return True


# --------------------------------------------------------------------------
# The numerator grid: coordinates, symmetry, one prime
# --------------------------------------------------------------------------
# Numerators fill only 15-30% of the rectangle [0, dX] x [0, dT] of exponents:
# their terms lie in a diagonal band. A monomial change of variables
#     t-shear by k:  X = r s^-k, T = s      (q^i t^j  ->  r^i s^(j - k i))
#     q-shear by k:  X = r, T = r^-k s      (q^i t^j  ->  r^(i - k j) s^j)
# maps the band into a much smaller rectangle, and interpolating there is the
# same exact interpolation in other coordinates. The rectangle is read off
# "curve probes" (N along X = l z^-k, T = m z has exponents j - k i, so the
# lowest and highest degree in z give their range). Separately, when P
# satisfies the delta-chain condition (problem.use_symmetry) the functional
# equation holds, N is palindromic in its rectangle, and every value also
# gives the value at the reciprocal point, so only about half the grid is
# evaluated. Two random points fix the sign of the symmetry; for other
# posets it is never used.
#
# Neither is trusted: at every prime the interpolated polynomial is compared
# with the kernel at fresh random points, and any disagreement (or a term
# outside [0, dX] x [0, dT]) sends that prime and all later ones back to the
# plain rectangle with no symmetry. The final check against an unused prime
# is unchanged.

STATS = {}                  # diagnostics of the last reconstruction (layout, fallback)
SHEAR_MIN_GRID = 20000      # plain grids at least this large try other coordinates
SYMMETRY_MIN_GRID = 500     # grids at least this large test for the symmetry
USE_SHEAR = True
USE_SYMMETRY = True


class Layout(object):
    """N(X, T) = r^i0 s^j0 M(r, s), X = r^X[0] s^X[1], T = r^T[0] s^T[1], with
    M a polynomial of bidegree (R, S); sym = +1/-1 if M(1/r, 1/s) = sym r^-R
    s^-S M(r, s), else None."""

    def __init__(self, mode, k, i0, j0, R, S, sym=None):
        self.mode, self.k, self.i0, self.j0, self.R, self.S, self.sym = mode, k, i0, j0, R, S, sym
        if mode == "id":
            self.X, self.T = (1, 0), (0, 1)
        elif mode == "t":
            self.X, self.T = (1, -k), (0, 1)
        else:
            self.X, self.T = (1, 0), (-k, 1)

    def mono(self, a, b):
        """(r, s) exponents of X^a T^b."""
        return (a * self.X[0] + b * self.T[0], a * self.X[1] + b * self.T[1])

    def old_exp(self, ip, jp):
        """(i, j) of the monomial r^ip s^jp."""
        if self.mode == "t":
            return ip, jp + self.k * ip
        if self.mode == "q":
            return ip + self.k * jp, jp
        return ip, jp

    def size(self):
        return (self.R + 1) * (self.S + 1)

    def __repr__(self):
        name = {"id": "plain", "t": "t-shear by %d" % self.k, "q": "q-shear by %d" % self.k}[self.mode]
        return "%s, %d x %d%s" % (name, self.R + 1, self.S + 1,
                                  "" if self.sym is None else ", symmetric (%+d)" % self.sym)


def _pw(p, v, e):
    """v^e elementwise (e may be negative; v nonzero)."""
    v = np.asarray(v, dtype=np.uint64) % p
    if e >= 0:
        return _powvec(v, e, p)
    return _powvec(_powvec(v, p - 2, p), -e, p)


def _outer(p, rn, sn, a, b):
    """The grid r^a s^b over row nodes rn and column nodes sn."""
    return (_pw(p, rn, a)[:, None] * _pw(p, sn, b)[None, :]) % p


def _factor_grid(p, f, L, rn, sn):
    if f.kind == "cyclo":
        u = _outer(p, rn, sn, *L.mono(f.a, f.b))
        acc = np.zeros_like(u)
        for c in reversed(cyclotomic(f.d)):
            acc = (acc * u + (c % p)) % p
        return acc
    if f.kind == "lin":
        Tg = _outer(p, rn, sn, *L.T)
        return (Tg * (f.b % p) + (p - f.a % p)) % p
    return _outer(p, rn, sn, *(L.X if f.kind == "monoX" else L.T))


def _factor_values(p, f, X, T):
    """f at the points (X[k], T[k]) (elementwise)."""
    X = np.asarray(X, dtype=np.uint64) % p
    T = np.asarray(T, dtype=np.uint64) % p
    if f.kind == "cyclo":
        u = _powvec(X, f.a, p) * _powvec(T, f.b, p) % p
        acc = np.zeros_like(u)
        for c in reversed(cyclotomic(f.d)):
            acc = (acc * u + (c % p)) % p
        return acc
    if f.kind == "lin":
        return (T * (f.b % p) + (p - f.a % p)) % p
    return X if f.kind == "monoX" else T


def _D_values(p, factors, X, T):
    D = np.ones(len(X), dtype=np.uint64)
    for f, e in factors:
        D = D * _powvec(_factor_values(p, f, X, T), e, p) % p
    return D


def _nonzero(p, a):
    return np.asarray(a) != 0


def _support(problem, p, rng, threads, factors, mode, k, nX, nT):
    """(min, max) of j - k i ('t') or i - k j ('q') over the terms of N, from
    N along a monomial curve; None if the fit does not check out."""
    lo, hi = (-k * nX, nT) if mode == "t" else (-k * nT, nX)
    need = hi - lo + 2                      # degree bound + 1, plus one to check
    lam, mu = _sample(rng, p, 2, set(), _nonzero)
    zs, gs, used = [], [], set()
    for _ in range(50):
        if len(zs) >= need:
            break
        cand = _sample(rng, p, need - len(zs) + 8, used, _nonzero)
        z = np.array(cand, dtype=np.uint64)
        zk = _pw(p, z, -k)
        if mode == "t":
            X, T = lam * zk % p, mu * z % p
        else:
            X, T = lam * z % p, mu * zk % p
        v, bad = problem.evaluate(p, X.astype(np.uint32), T.astype(np.uint32), threads)
        Dv = _D_values(p, factors, X, T)
        g = v.astype(np.uint64) * Dv % p * _pw(p, z, -lo) % p
        for zi, gi, b, d in zip(cand, g, bad, Dv):
            if not b and d and len(zs) < need:
                zs.append(zi)
                gs.append(int(gi))
    if len(zs) < need:
        return None
    coeffs = K.interp(p, zs[:-1], gs[:-1])
    if _polyval([int(c) for c in coeffs], zs[-1], p) != gs[-1]:
        return None
    nz = np.nonzero(coeffs)[0]
    if not len(nz):
        return None
    return int(nz[0]) + lo, int(nz[-1]) + lo


def _model_at(problem, p, L, factors, rn, sn, cells, threads):
    """M at the grid cells [(a, b)] over nodes rn x sn, from the kernel; None
    where the kernel flags the point (as an array with a mask)."""
    Xg = _outer(p, rn, sn, *L.X)
    Tg = _outer(p, rn, sn, *L.T)
    ia = np.array([c[0] for c in cells], dtype=np.int64)
    ib = np.array([c[1] for c in cells], dtype=np.int64)
    X, T = Xg[ia, ib], Tg[ia, ib]
    v, bad = problem.evaluate(p, X.astype(np.uint32), T.astype(np.uint32), threads)
    D = _D_values(p, factors, X, T)
    sh = _pw(p, np.asarray(rn, dtype=np.uint64)[ia], -L.i0) * _pw(p, np.asarray(sn, dtype=np.uint64)[ib], -L.j0) % p
    return v.astype(np.uint64) * D % p * sh % p, bad | (D == 0)


def _symmetry(problem, p, rng, threads, factors, L):
    """+1 or -1 if M(1/r, 1/s) = sign r^-R s^-S M(r, s) at two random points."""
    sign, ok = None, 0
    for _ in range(12):
        r, s = _sample(rng, p, 2, set(), lambda p, a: (np.asarray(a) != 0) & (np.asarray(a) * np.asarray(a) % p != 1))
        rn = np.array([r, pow(r, p - 2, p)], dtype=np.uint64)
        sn = np.array([s, pow(s, p - 2, p)], dtype=np.uint64)
        M, bad = _model_at(problem, p, L, factors, rn, sn, [(0, 0), (1, 1)], threads)
        if bad.any() or not M[0]:
            continue
        ratio = int(M[1]) * pow(r, L.R, p) % p * pow(s, L.S, p) % p * pow(int(M[0]), p - 2, p) % p
        e = 1 if ratio == 1 else (-1 if ratio == p - 1 else 0)
        if e == 0 or (sign is not None and e != sign):
            return None
        sign, ok = e, ok + 1
        if ok == 2:
            return sign
    return None


def _choose_layout(problem, p, rng, threads, factors, nX, nT, vX, vT, log):
    plain = Layout("id", 0, vX, vT, nX - vX, nT - vT)
    best = plain
    if problem.nvars == 2 and USE_SHEAR and plain.size() >= SHEAR_MIN_GRID:
        for mode in ("t", "q"):
            prev = plain.size()
            for k in (1, 2, 3, 4):
                sup = _support(problem, p, rng, threads, factors, mode, k, nX, nT)
                if sup is None:
                    break
                lo, hi = sup
                if mode == "t":
                    L = Layout("t", k, vX, lo, nX - vX, hi - lo)
                else:
                    L = Layout("q", k, lo, vT, hi - lo, nT - vT)
                if L.size() < best.size():
                    best = L
                if L.size() >= prev:
                    break
                prev = L.size()
    if (problem.nvars == 2 and USE_SYMMETRY and getattr(problem, "use_symmetry", False)
            and best.size() >= SYMMETRY_MIN_GRID):
        # P satisfies the delta-chain condition, so the functional equation
        # holds; the test only reads off its sign (and confirms the rectangle)
        best.sym = _symmetry(problem, p, rng, threads, factors, best)
        if best.sym is None:
            STATS["symmetry_not_found"] = True
            log("  delta-chain poset, but no symmetry found in this rectangle; not using it")
    log("numerator grid: %r (plain would be %d x %d)" % (best, nX + 1, nT + 1))
    STATS["layout"] = repr(best)
    return best


def _nodes(problem, p, rng, count, used, valid, paired):
    """count distinct nodes; with paired, as reciprocal pairs (plus one
    unpaired node if count is odd). Returns (nodes, partner index or -1)."""
    if not paired:
        return _sample(rng, p, count, used, valid), [-1] * count
    ok = lambda p, a: valid(p, a) & (np.asarray(a) * np.asarray(a) % p != 1)
    nodes, part = [], []
    while len(nodes) + 1 < count:
        r = _sample(rng, p, 1, used, ok)[0]
        ri = pow(r, p - 2, p)
        if ri in used:
            continue
        used.add(ri)
        nodes += [r, ri]
        part += [len(nodes) - 1, len(nodes) - 2]
    if len(nodes) < count:
        nodes.append(_sample(rng, p, 1, used, ok)[0])
        part.append(-1)
    return nodes, part


def _numerator_mod_p(problem, p, L, factors, rng, threads, nX, nT):
    """Coefficients of N mod p, flat over [0, nX] x [0, nT], or None if the
    layout fails its check at this prime."""
    rows, cols = L.R + 1, L.S + 1
    sym = L.sym if (L.sym is not None and rows > 1) else None
    s_valid = problem.valid_T if L.T == (0, 1) else _nonzero
    r_valid = problem.valid_X if L.X == (1, 0) else _nonzero
    if problem.nvars == 1:
        rn, rp = [1], [-1]
    else:
        rn, rp = _nodes(problem, p, rng, rows, set(), r_valid, sym is not None)
    sn, spart = _nodes(problem, p, rng, cols, set(), s_valid, sym is not None)
    unpaired_cols = [b for b in range(cols) if spart[b] < 0]
    # row groups and the cells each must evaluate
    groups = []
    done = set()
    for a in range(rows):
        if a in done:
            continue
        if rp[a] >= 0:
            b_ = rp[a]
            done.update((a, b_))
            groups.append((a, b_))
        else:
            done.add(a)
            groups.append((a,))

    def cells_of(g):
        if len(g) == 2:
            return [(g[0], b) for b in range(cols)] + [(g[1], b) for b in unpaired_cols]
        return [(g[0], b) for b in range(cols)]

    Mg = np.zeros((rows, cols), dtype=np.uint64)
    todo = [] if problem.nvars == 1 else list(groups)
    if problem.nvars == 1:
        # One row, so a node where the kernel divides by zero (or D vanishes)
        # cannot be fixed by moving the row: replace that column node instead.
        # valid_T normally keeps such nodes out; this is the safety net.
        used_s = set(sn)
        todo_b = list(range(cols))
        for _attempt in range(64):
            if not todo_b:
                break
            cells = [(0, b) for b in todo_b]
            M, bad = _model_at(problem, p, L, factors, np.array(rn, dtype=np.uint64),
                               np.array(sn, dtype=np.uint64), cells, threads)
            again = []
            for (_a, b), mv, bv in zip(cells, M, bad):
                if bv:
                    sn[b] = _sample(rng, p, 1, used_s, s_valid)[0]
                    again.append(b)
                else:
                    Mg[0, b] = mv
            todo_b = again
        if todo_b:
            return None
    used_r = set(rn)
    for _attempt in range(64):
        if not todo:
            break
        cells, owner = [], []
        for gi, g in enumerate(todo):
            cs = cells_of(g)
            cells += cs
            owner += [gi] * len(cs)
        M, bad = _model_at(problem, p, L, factors, np.array(rn, dtype=np.uint64),
                           np.array(sn, dtype=np.uint64), cells, threads)
        badg = set(np.array(owner)[np.nonzero(bad)[0]].tolist()) if bad.any() else set()
        again = []
        for gi, g in enumerate(todo):
            if gi in badg:
                if len(g) == 2:
                    new, _ = _nodes(problem, p, rng, 2, used_r, r_valid, True)
                    rn[g[0]], rn[g[1]] = new
                else:
                    rn[g[0]] = _sample(rng, p, 1, used_r, r_valid)[0]
                again.append(g)
        ok_idx = [i for i in range(len(cells)) if owner[i] not in badg]
        for i in ok_idx:
            Mg[cells[i]] = M[i]
        todo = again
    if todo:
        return None
    if sym is not None:
        e = sym % p
        rinv = _pw(p, np.array(rn, dtype=np.uint64), -L.R)
        sinv = _pw(p, np.array(sn, dtype=np.uint64), -L.S)
        pb = np.array([b for b in range(cols) if spart[b] >= 0], dtype=np.int64)
        pbs = np.array([spart[b] for b in pb], dtype=np.int64)
        for g in groups:
            if len(g) == 2:
                a, a2 = g
                Mg[a2, pbs] = e * rinv[a] % p * sinv[pb] % p * Mg[a, pb] % p
    Vs = K.vander_inv(p, sn)
    coef = K.matmul(p, Mg.astype(np.uint32), np.ascontiguousarray(Vs.T))
    C = K.matmul(p, K.vander_inv(p, rn), coef) if rows > 1 else coef
    # check the fit at fresh points
    for _ in range(2):
        for _try in range(20):
            if problem.nvars == 2:
                r, s = _sample(rng, p, 1, set(rn), r_valid)[0], _sample(rng, p, 1, set(sn), s_valid)[0]
            else:
                r, s = 1, _sample(rng, p, 1, set(sn), s_valid)[0]
            M1, bad = _model_at(problem, p, L, factors, np.array([r], dtype=np.uint64),
                                np.array([s], dtype=np.uint64), [(0, 0)], threads)
            if not bad[0]:
                break
        else:
            return None
        sp = np.ones(cols, dtype=np.uint64)
        for b in range(1, cols):
            sp[b] = sp[b - 1] * s % p
        col = K.matmul(p, C, sp.reshape(-1, 1).astype(np.uint32)).reshape(-1)
        val, rpow = 0, 1
        for a in range(rows):
            val = (val + int(col[a]) * rpow) % p
            rpow = rpow * r % p
        if val != int(M1[0]):
            return None
    # back to exponents (i, j)
    a_idx, b_idx = np.nonzero(C)
    ip = a_idx.astype(np.int64) + L.i0
    jp = b_idx.astype(np.int64) + L.j0
    if L.mode == "t":
        i, j = ip, jp + L.k * ip
    elif L.mode == "q":
        i, j = ip + L.k * jp, jp
    else:
        i, j = ip, jp
    if len(i) and (i.min() < 0 or j.min() < 0 or i.max() > nX or j.max() > nT):
        return None
    res = np.zeros((nX + 1) * (nT + 1), dtype=np.uint32)
    res[i * (nT + 1) + j] = C[a_idx, b_idx]
    return res


def reconstruct(problem, rng=None, threads=None, verbose=False, max_primes=None, probes=2):
    """Returns (terms, factors, shape): N = sum terms[i*cols + j] X^i T^j with
    shape = (rows, cols); D = prod f^e over factors (Factor, e). Z = N / D."""
    rng = rng or random.Random()
    threads = threads or K.default_threads()
    max_primes = min(max_primes or len(PRIMES), len(PRIMES))
    log = print if verbose else (lambda *a: None)
    cands = problem.candidates
    for restart in range(4):
        infos = []
        for k in range(probes):
            p = PRIMES[(k + 3 * restart) % len(PRIMES)]
            log("probe %d (p = %d)" % (k + 1, p))
            info = _probe(problem, p, rng, threads, log, hint=infos[0] if infos else None)
            if info is None:
                return {}, [], (1, 1)
            infos.append(info)
        mult = {}
        for info in infos:
            for i, e in info["mult"].items():
                mult[i] = max(mult.get(i, 0), e)
        merged = dict(infos[0])
        merged["mult"] = mult
        merged["EX"] = max(i["EX"] for i in infos)
        merged["ET"] = max(i["ET"] for i in infos)
        dims = [_degrees(problem, dict(i, mult=mult, EX=merged["EX"], ET=merged["ET"])) for i in infos]
        # after a failed attempt, allow one more degree (in X only if there is an X)
        nX = max(d[0] for d in dims) + (1 if restart and problem.nvars == 2 else 0)
        nT = max(d[1] for d in dims) + (1 if restart else 0)
        vX = min(min(i["vX"] for i in infos), nX)
        vT = min(min(i["vT"] for i in infos), nT)
        factors = [(cands[i], e) for i, e in sorted(mult.items())]
        if merged["EX"]:
            factors.append((Factor("monoX"), merged["EX"]))
        if merged["ET"]:
            factors.append((Factor("monoT"), merged["ET"]))
        rows, cols = nX + 1, nT + 1
        log("denominator: %s" % " ".join("%r^%d" % (f, e) for f, e in factors))
        log("numerator bidegree (%d, %d)" % (nX, nT))
        plain = Layout("id", 0, 0, 0, nX, nT)
        STATS.update(layout=repr(plain), fallback=False, restart=restart, symmetry_not_found=False)
        if restart:
            L = plain
        else:
            L = _choose_layout(problem, PRIMES[0], rng, threads, factors, nX, nT, vX, vT, log)
        crt = _CRT()
        prev = None
        k = 0
        for k in range(max_primes):
            p = PRIMES[k]
            res = _numerator_mod_p(problem, p, L, factors, rng, threads, nX, nT)
            if res is None and L is not plain:
                log("  prime %d: %r failed its check; using the plain grid" % (k + 1, L))
                L, crt, prev = plain, _CRT(), None
                STATS["fallback"] = True
                res = _numerator_mod_p(problem, p, L, factors, rng, threads, nX, nT)
            if res is None:
                log("  prime %d: the plain grid fails its check; re-probing" % (k + 1))
                break
            crt.add(p, res)
            cand = crt.int_lift()
            if _check(problem, cand, factors, (rows, cols), rng, threads, prime_index=k):
                log("  prime %d: integer lift verified" % (k + 1))
                return cand, factors, (rows, cols)
            if k >= 1:
                tried = []
                for share in (16, 4, None):
                    rat = crt.rat_lift(share)
                    if rat is None or rat in tried:
                        continue
                    tried.append(rat)
                    if _check(problem, rat, factors, (rows, cols), rng, threads, prime_index=k):
                        log("  prime %d: rational lift verified" % (k + 1))
                        return rat, factors, (rows, cols)
            log("  prime %d: not yet (%d nonzero coefficients, %d bits)"
                % (k + 1, len(cand), crt.mod.bit_length()))
            if prev is not None and cand == prev and k >= 4:
                # the lift has stopped moving but does not check out: the
                # degrees or the denominator were misjudged -- start again
                log("  lift is stable but fails the check; re-probing")
                break
            prev = cand
        else:
            # every prime used and still no lift that checks out: more primes
            # would be needed, and starting again would not help
            raise ReconstructionError(
                "no verified lift after %d primes (%d bits); the coefficients are "
                "larger than that" % (max_primes, crt.mod.bit_length()))
    raise ReconstructionError("reconstruction did not converge")
