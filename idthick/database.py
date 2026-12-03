"""Read-only access to an IdThick database.

The database (SQLite) holds the coarse local and topological zeta functions
of graphical tree posets P_{m,idx}, each with the time and machine of its
computation:

    posets      (poset_id, m, idx, arcs)            graphical tree posets P_{m,idx}
    functions   (fn_id, kind, num, den, ...)        distinct rational functions
    invariants  (poset_id, n, kind, fn_id, ...)     one row per computed invariant
    rows                                             a view joining everything

kind: 0 = local (in q and t), 1 = topological (in s); the ``kind`` arguments
below are 'local' and 'topological', as in the rows view.

A function Z = N / D is stored in canonical form (integer coefficients, no
common integer factor, denominator with positive leading coefficient). The
numerator is stored expanded, as varints compressed with zstd (lzma if zstd
was missing; the first byte of the blob says which). The denominator is
stored as its factorization, which always has the form

    local        D = c * q^E * t^F * prod Phi_d(q^a t^b)^e     (a, b coprime)
    topological  D = c * s^K * prod (b s - a)^e                (a, b coprime, b > 0)

so the real poles and their orders are read off it (Database.poles):
Phi_1(q^a t^b)^e is a pole at s = a/b of order e (t = q^-s), and likewise
(b s - a)^e and s^K.

    sage: from idthick import Database, download_database
    sage: download_database()                             # doctest: +SKIP
    sage: db = Database()                                 # doctest: +SKIP
    sage: db.invariant(10, 24316, 2)                      # doctest: +SKIP
    sage: db.invariant(10, 24316, 2, kind="topological")  # doctest: +SKIP
    sage: db.poles(10, 24316, 2)                          # doctest: +SKIP
    sage: db.poset(10, 24316)                             # doctest: +SKIP

Reading zstd-compressed numerators uses Python's own zstd module (Python
>= 3.14) or the ``zstandard`` package, which is installed with IdThick on
older versions.

Lookups. When a database is found, the coarse ``local_zeta_function`` and
``topological_zeta_function`` read stored functions from it instead of
computing them (``database=False`` turns this off for one call). The file is
found, in this order, from

1. ``set_database(path)`` (``set_database(False)`` turns lookups off);
2. the environment variable IDTHICK_DB;
3. ``IdThick.db`` in the data folder ``$DOT_SAGE/idthick`` (usually
   ``~/.sage/idthick``), which is where ``download_database`` saves it.

``Database()`` with no path opens the same file (or, if lookups are turned
off, the one 2. or 3. would give).

A poset is matched by the arcs of its canonically relabelled Hasse diagram,
as the database stores them, so a hit is always a poset isomorphic to P;
anything not stored is computed as usual. ``database_info()`` says which
file is in use and what it holds.
"""

import hashlib
import json
import lzma
import math
import os
import pathlib
import sqlite3
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import warnings
from fractions import Fraction

import flint
from sage.all import Factorization, PolynomialRing, QQ, ZZ, cyclotomic_polynomial
from sage.rings.fraction_field_element import FractionFieldElement

from ._posets import _cover_arcs, _poset_from_arcs
from ._reconstruct import cyclotomic
from .trees import _TREE_POSET_COUNTS, _canonical_arcs

_SCHEMA_VERSION = 2
_KINDS = {"local": 0, "topological": 1}          # kind argument -> stored kind
_KIND_NAMES = {0: "local", 1: "topological"}     # stored kind -> kind argument (and rows view)

__all__ = ["Database", "set_database", "database_info", "download_database"]


def _kind(kind):
    """The stored kind (0 or 1) of kind='local' or 'topological'."""
    try:
        return _KINDS[kind]
    except (KeyError, TypeError):
        raise ValueError("kind must be 'local' or 'topological'") from None


# ------------------------------------------------------------------ codecs
def _zstd():
    try:
        from compression import zstd              # Python >= 3.14
        return (lambda b: zstd.compress(b, level=19)), zstd.decompress
    except ImportError:
        pass
    try:
        import zstandard as zs
        comp = zs.ZstdCompressor(level=19)
        return comp.compress, (lambda b: zs.ZstdDecompressor().decompressobj().decompress(b))
    except ImportError:
        return None, None


_ZC, _ZD = _zstd()


def _unpack(blob):
    blob = bytes(blob)
    tag, body = blob[:1], blob[1:]
    if tag == b"r":
        return body
    if tag == b"z":
        if _ZD is None:
            raise ImportError("this database stores zstd-compressed numerators: "
                              "sage -pip install zstandard (or use Python >= 3.14)")
        return _ZD(body)
    if tag == b"x":
        return lzma.decompress(body)
    raise ValueError("unknown numerator encoding %r" % tag)


class _Reader(object):
    __slots__ = ("b", "i")

    def __init__(self, b):
        self.b, self.i = b, 0

    def uint(self):
        b, i, shift, res = self.b, self.i, 0, 0
        while True:
            x = b[i]
            i += 1
            res |= (x & 0x7F) << shift
            if not x & 0x80:
                self.i = i
                return res
            shift += 7

    def int(self):
        u = self.uint()
        return u >> 1 if not u & 1 else -((u + 1) >> 1)


def _decode_numerator(payload):
    r = _Reader(payload)
    if r.uint() != 1:
        raise ValueError("unknown numerator payload version")
    nv = r.uint()
    N = {}
    if nv == 1:
        lo, ln = r.uint(), r.uint()
        for j in range(lo, lo + ln):
            c = r.int()
            if c:
                N[j] = c
        return N
    prev = -1
    for _ in range(r.uint()):
        j = prev + 1 + r.uint()
        lo, ln = r.uint(), r.uint()
        for i in range(lo, lo + ln):
            c = r.int()
            if c:
                N[(i, j)] = c
        prev = j
    return N


def _decode_denominator(blob):
    r = _Reader(bytes(blob))
    if r.uint() != 1:
        raise ValueError("unknown denominator version")
    kind = r.uint()
    if kind == 0:
        c, E, F, k = r.uint(), r.uint(), r.uint(), r.uint()
        return kind, (c, E, F, [(r.uint(), r.uint(), r.uint(), r.uint()) for _ in range(k)])
    c, K, k = r.uint(), r.uint(), r.uint()
    return kind, (c, K, [(r.int(), r.uint(), r.uint()) for _ in range(k)])


# ------------------------------------------------------------------ reading
def _denominator_poles(den, kind=None):
    """The real poles of Z = N/D with their orders, read off the stored
    denominator: a sorted list of (a, b, order), one per pole s = a/b in lowest
    terms (b > 0).

    `den` is a stored denominator blob, a decoded (kind, D) pair, or D itself
    with `kind` given. Phi_1(q^a t^b)^e is a pole at s = a/b of order e
    (t = q^-s); Phi_d for d > 1 and q^E t^F never vanish at a real point.
    Topologically (b s - a)^e is a pole at s = a/b of order e and s^K one at
    0 of order K. D is the denominator of the reduced form, so these are the
    poles of Z with their true orders. About 15-25 microseconds per function.
    """
    if kind is None:
        kind, D = _decode_denominator(den) if isinstance(den, (bytes, bytearray, memoryview)) else den
    else:
        D = den
    poles = {}
    if kind == 0:
        pairs = [(a, b, e) for a, b, d, e in D[3] if d == 1 and b > 0]
    else:
        pairs = list(D[2])
        if D[1]:
            pairs.append((0, 1, D[1]))
    for a, b, e in pairs:
        if b < 0:
            a, b = -a, -b
        g = math.gcd(a, b)
        key = (a // g, b // g)
        poles[key] = poles.get(key, 0) + e
    return sorted((a, b, o) for (a, b), o in poles.items())


# ------------------------------------------------------------ coverage grid
_RAMPS = (("\u2591", "\u2592", "\u2593", "\u2588"), (".", ":", "+", "#"))   # light .. full
_EMPTY = ("\u00b7", "-")


def _ramp():
    """Glyphs for 1-33%, 34-66%, 67-99% and 100% of a cell stored, and for
    nothing stored: shaded blocks, or ASCII if the terminal cannot show them."""
    blocks, ascii_ramp = _RAMPS
    enc = getattr(sys.stdout, "encoding", None) or "utf-8"
    try:
        ("".join(blocks) + _EMPTY[0]).encode(enc)
    except (UnicodeEncodeError, LookupError):
        return ascii_ramp, _EMPTY[1]
    return blocks, _EMPTY[0]


def _glyph(entry, ramp, empty):
    """The glyph of a cell (stored, total), or of a missing one."""
    if not entry or not entry[0]:
        return empty
    pct = 100 * entry[0] // entry[1]            # floored, so 100 means complete
    return ramp[3] if pct >= 100 else ramp[2] if pct >= 67 else ramp[1] if pct >= 34 else ramp[0]


def _duration(sec):
    for unit, size in (("days", 86400), ("h", 3600), ("min", 60)):
        if sec >= 2 * size:
            return "%.1f %s" % (sec / size, unit)
    return "%.1f s" % sec


class Database(object):
    """Read-only access to an IdThick database.

    ``path`` is the database file. By default it is the one the zeta
    functions read from: the file given to ``set_database``, else the
    environment variable IDTHICK_DB, else IdThick.db in the data folder
    ($DOT_SAGE/idthick, usually ~/.sage/idthick), which is where
    ``download_database`` puts it. The file is opened read-only and is
    never changed.
    """

    def __init__(self, path=None, check_same_thread=True):
        path = path or _chosen or _default_database()
        if not path:
            raise FileNotFoundError("no IdThick database found: download it with "
                                    "download_database(), or give its path")
        if not os.path.exists(path):
            raise FileNotFoundError("no database at %s" % path)
        self.path = path
        uri = pathlib.Path(path).resolve().as_uri() + "?mode=ro"
        self.conn = sqlite3.connect(uri, uri=True, check_same_thread=check_same_thread)
        try:
            version = self.conn.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()
        except sqlite3.Error:
            version = None
        if version is None:
            raise ValueError("%s is not an IdThick database" % path)
        if int(version[0]) != _SCHEMA_VERSION:
            raise ValueError("%s is an IdThick database in format version %s; this version "
                             "of IdThick reads format version %d" % (path, version[0], _SCHEMA_VERSION))

    def close(self):
        self.conn.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    # posets
    def arcs(self, m, idx):
        """The Hasse diagram of P_{m,idx} as arcs (a, b) on 0, ..., m-1."""
        row = self.conn.execute("SELECT arcs FROM posets WHERE m = ? AND idx = ?", (int(m), int(idx))).fetchone()
        if row is None:
            raise KeyError("no poset P_{%d,%d}" % (m, idx))
        return tuple(map(tuple, json.loads(row[0])))

    def poset(self, m, idx):
        """P_{m,idx} as a Sage poset, as stored."""
        return _poset_from_arcs(self.arcs(m, idx), m)

    def index(self, P):
        """The label idx with P isomorphic to P_{m,idx}, m = len(P).

        P is found by the canonical form of its Hasse diagram, as the zeta
        functions' lookups find it, so unlike tree_index this does not list
        the graphical tree posets on m elements. Raises ValueError if P is
        not a graphical tree poset, and KeyError if the database has no
        posets with m elements."""
        if not P.hasse_diagram().to_undirected().is_tree():
            raise ValueError("not a graphical tree poset: its Hasse diagram is "
                             "not a tree")
        m = len(P)
        arcs = json.dumps([[int(a), int(b)] for a, b in _canonical_arcs(_cover_arcs(P), m)])
        row = self.conn.execute("SELECT idx FROM posets WHERE m = ? AND arcs = ?",
                                (m, arcs)).fetchone()
        if row is None:
            raise KeyError("no graphical tree poset with %d elements in the database" % m)
        return row[0]

    def _fn(self, m, idx, n, kind):
        row = self.conn.execute(
            "SELECT i.fn_id FROM invariants i JOIN posets p USING (poset_id) "
            "WHERE p.m = ? AND p.idx = ? AND i.n = ? AND i.kind = ?", (int(m), int(idx), int(n), _kind(kind))).fetchone()
        if row is None:
            raise KeyError("P_{%d,%d} at n = %d (%s) is not in the database" % (m, idx, n, kind))
        return row[0]

    # functions
    def function(self, fn_id, form="sage"):
        """The stored function with this fn_id.

        form: 'sage' (a Sage rational function, in the same ring as
        local_zeta_function or topological_zeta_function), 'factored' ((N,
        Factorization of D) over Q, as those functions give with
        factored=True), 'flint' ((N, D) as python-flint polynomials) or 'raw'
        ((N as a dict of coefficients, the denominator's factor list))."""
        kind, num, den = self.conn.execute("SELECT kind, num, den FROM functions WHERE fn_id = ?",
                                           (int(fn_id),)).fetchone()
        N = _decode_numerator(_unpack(num))
        _, D = _decode_denominator(den)
        if form == "raw":
            return N, D
        if form == "flint":
            return _to_flint(N, D, kind)
        if form == "sage":
            return _to_sage(N, D, kind)
        if form == "factored":
            return _to_factored(N, D, kind)
        raise ValueError("form must be 'sage', 'factored', 'flint' or 'raw'")

    def invariant(self, m, idx, n, kind="local", form="sage"):
        """The stored invariant of P_{m,idx} at n: kind 'local' (the coarse
        local zeta function) or 'topological' (the coarse topological zeta
        function). See function() for `form`."""
        return self.function(self._fn(m, idx, n, kind), form)

    def poles(self, m, idx, n, kind="local"):
        """{s: order} for the real poles of the invariant, in increasing s,
        read off its stored denominator."""
        (den,) = self.conn.execute("SELECT den FROM functions WHERE fn_id = ?",
                                   (self._fn(m, idx, n, kind),)).fetchone()
        return dict(sorted((Fraction(a, b), o) for a, b, o in _denominator_poles(den)))

    def record(self, m, idx, n, kind="local"):
        """Everything stored about the invariant of P_{m,idx} at n: degrees,
        fingerprint, functional equation, time, threads, machine."""
        cur = self.conn.execute(
            "SELECT * FROM rows WHERE m = ? AND idx = ? AND n = ? AND kind = ?",
            (int(m), int(idx), int(n), _KIND_NAMES[_kind(kind)]))
        row = cur.fetchone()
        if row is None:
            raise KeyError("not in the database")
        return dict(zip([d[0] for d in cur.description], row))

    def same_function(self, m, idx, n, kind="local"):
        """The other (m, idx, n) with exactly the same rational function."""
        fn = self._fn(m, idx, n, kind)
        return [(a, b, c) for a, b, c in self.conn.execute(
            "SELECT p.m, p.idx, i.n FROM invariants i JOIN posets p USING (poset_id) "
            "WHERE i.fn_id = ? ORDER BY p.m, p.idx, i.n", (fn,)) if (a, b, c) != (m, idx, n)]

    def rows(self, kind=None, m=None, n=None):
        """Iterate over stored invariants as dicts (m, idx, n, kind, fn_id, ...);
        get the function itself with db.function(row['fn_id'])."""
        q, args = "SELECT * FROM rows WHERE 1", []
        for col, val in (("kind", _KIND_NAMES[_kind(kind)] if kind is not None else None),
                         ("m", None if m is None else int(m)), ("n", None if n is None else int(n))):
            if val is not None:
                q += " AND %s = ?" % col
                args.append(val)
        cur = self.conn.execute(q + " ORDER BY kind, m, n, idx", args)
        cols = [d[0] for d in cur.description]
        for row in cur:
            yield dict(zip(cols, row))

    def coverage(self):
        """{(kind, m, n): (rows stored, graphical tree posets on m elements)}."""
        tot = dict(self.conn.execute("SELECT m, count(*) FROM posets GROUP BY m"))
        tot.update(_TREE_POSET_COUNTS)
        return {(_KIND_NAMES[k], m, n): (c, tot.get(m)) for k, m, n, c in self.conn.execute(
            "SELECT i.kind, p.m, i.n, count(*) FROM invariants i JOIN posets p USING (poset_id) "
            "GROUP BY i.kind, p.m, i.n")}

    def print_coverage(self, layout="dense"):
        """Print what is stored as a grid: m down the side, with the number of
        graphical tree posets on m elements, n across, and for each kind one
        glyph per cell for how much of it is stored.

        layout: 'dense' (one run of glyphs per kind, the narrowest), 'split'
        (two spaced-out grids side by side) or 'paired' (both kinds in one
        two-character cell). Cells that are not complete are listed underneath
        with exact counts. Use coverage() for the numbers themselves.
        """
        if layout not in ("dense", "split", "paired"):
            raise ValueError("layout must be 'dense', 'split' or 'paired'")
        cov = self.coverage()
        if not cov:
            print("Nothing is stored in %s." % self.path)
            return
        ramp, empty = _ramp()
        kinds = ("local", "topological")
        ms = sorted({m for _k, m, _n in cov})
        ns = sorted({n for _k, _m, n in cov})
        totals = {m: t for (_k, m, _n), (_c, t) in cov.items()}

        def cell(m, n, kind):
            return _glyph(cov.get((kind, m, n)), ramp, empty)

        w_m = max(1, max(len(str(m)) for m in ms))
        w_c = max(len("count"), max(len(str(t)) for t in totals.values()))
        w_n = max(len(str(n)) for n in ns)
        stub = lambda a, b: "%s  %s   " % (str(a).rjust(w_m), str(b).rjust(w_c))
        caption = ("n = %d..%d" % (ns[0], ns[-1]) if len(ns) > 1 and ns == list(range(ns[0], ns[-1] + 1))
                   else "n = " + ", ".join(map(str, ns)))
        release = dict(self.conn.execute("SELECT key, value FROM meta")).get("release")
        print("coverage  %s%s" % (self.path, "  (release %s)" % release if release else ""))
        print("%s 100  %s 67-99  %s 34-66  %s 1-33  %s none" % (ramp[3], ramp[2], ramp[1], ramp[0], empty))
        if layout == "dense":
            print("columns are %s, left to right" % caption)
            print()
            bw = [max(len(ns), len(k)) for k in kinds]
            ruler = "".join(str(n % 10) for n in ns)
            print((" " * len(stub("m", "count")) + "  ".join(k.center(w) for k, w in zip(kinds, bw))).rstrip())
            print((stub("m", "count") + "  ".join(ruler.center(w) for w in bw)).rstrip())
            for m in ms:
                print((stub(m, totals[m]) + "  ".join(
                    "".join(cell(m, n, k) for n in ns).center(w) for k, w in zip(kinds, bw))).rstrip())
        elif layout == "paired":
            print(stub("m", "count") + "  ".join(("n=%d" % n).center(3) for n in ns)
                  + "     (cells are local|topological)")
            for m in ms:
                print(stub(m, totals[m]) + "  ".join((cell(m, n, "local") + cell(m, n, "topological")).center(3)
                                                     for n in ns))
        else:
            gap = " " * 6
            n_head = "  ".join(str(n).rjust(w_n) for n in ns)
            bw = max([len(n_head)] + [len(k) for k in kinds])
            band = lambda m, k: "  ".join(cell(m, n, k).rjust(w_n) for n in ns).center(bw)
            print((" " * len(stub("m", "count")) + kinds[0].center(bw) + gap + kinds[1].center(bw)).rstrip())
            print(stub("m", "count") + n_head.center(bw) + gap + n_head.center(bw) + "     <- n")
            for m in ms:
                print((stub(m, totals[m]) + band(m, "local") + gap + band(m, "topological")).rstrip())
        lines = []
        for m in ms:
            for n in ns:
                parts = ["%s %d/%d" % (k, cov[k, m, n][0], cov[k, m, n][1]) for k in kinds
                         if (k, m, n) in cov and cov[k, m, n][0] < cov[k, m, n][1]]
                if parts:
                    lines.append("  m=%d n=%d  %s" % (m, n, "   ".join(parts)))
        if lines:
            print("\nincomplete:")
            for line in lines:
                print(line)
        else:
            print("\nall stored cells complete")
        nfun = self.conn.execute("SELECT count(*) FROM functions").fetchone()[0]
        tsum = self.conn.execute("SELECT sum(elapsed) FROM invariants").fetchone()[0]
        print("\n%d invariants stored (%d distinct functions, %s of computing)"
              % (sum(c for c, _t in cov.values()), nfun, _duration(tsum or 0)))

    def check(self, predicate, kind="local", m=None, n=None):
        """[(m, idx, n)] for which predicate(P, n, m, idx, Z) is False."""
        bad = []
        for r in self.rows(kind=kind, m=m, n=n):
            if not predicate(self.poset(r["m"], r["idx"]), r["n"], r["m"], r["idx"], self.function(r["fn_id"])):
                bad.append((r["m"], r["idx"], r["n"]))
        return bad


def _to_sage(N, D, kind):
    if kind == 0:
        R = PolynomialRing(QQ, ["q", "t"])
        q, t = R.gens()
        c, E, F, cyc = D
        Np = R(N)
        Dp = R(c) * q ** E * t ** F
        for a, b, d, e in cyc:
            Dp *= cyclotomic_polynomial(d)(q ** a * t ** b) ** e
    else:
        R = PolynomialRing(ZZ, "s")
        s = R.gen()
        c, K, lin = D
        Np = R(N)
        Dp = R(c) * s ** K
        for a, b, e in lin:
            Dp *= (b * s - a) ** e
    return FractionFieldElement(R.fraction_field(), Np, Dp, coerce=False, reduce=False)


def _to_factored(N, D, kind):
    if kind == 0:
        R = PolynomialRing(QQ, ["q", "t"])
        q, t = R.gens()
        c, E, F, cyc = D
        facs = [(q, E)] * bool(E) + [(t, F)] * bool(F)
        facs += [(cyclotomic_polynomial(d)(q ** a * t ** b), e) for a, b, d, e in cyc]
    else:
        R = PolynomialRing(QQ, "s")
        s = R.gen()
        c, K, lin = D
        facs = [(s, K)] * bool(K) + [(b * s - a, e) for a, b, e in lin]
    return R(N) / c, Factorization(facs, unit=R(1), sort=False, simplify=False)


def _to_flint(N, D, kind):
    if kind == 0:
        ctx = flint.fmpz_mpoly_ctx.get(("q", "t"), "lex")
        Np = ctx.from_dict(N)
        c, E, F, cyc = D
        Dp = ctx.from_dict({(E, F): c})
        for a, b, d, e in cyc:
            Dp *= ctx.from_dict({(a * k, b * k): co for k, co in enumerate(cyclotomic(d)) if co}) ** e
    else:
        ctx = flint.fmpz_mpoly_ctx.get(("s",), "lex")
        Np = ctx.from_dict({(j,): c for j, c in N.items()})
        c, K, lin = D
        Dp = ctx.from_dict({(K,): c})
        for a, b, e in lin:
            Dp *= ctx.from_dict({(1,): b, (0,): -a}) ** e
    return Np, Dp


# ------------------------------------------------------------------ lookups
_DATABASE_FILE = "IdThick.db"
_chosen = None          # set_database: None = find one, False = off, or a path
_open = {}              # (path, pid) -> (Database, largest m)


def _data_folder():
    """The folder searched for IdThick.db: $DOT_SAGE/idthick, usually
    ~/.sage/idthick."""
    dot = os.environ.get("DOT_SAGE")
    if not dot:
        try:
            from sage.env import DOT_SAGE as dot
        except ImportError:
            dot = os.path.join(os.path.expanduser("~"), ".sage")
    return os.path.join(dot, "idthick")


def set_database(path=None):
    """Choose the database that the coarse local_zeta_function and
    topological_zeta_function read from: a file name; None to go back to
    finding one (IDTHICK_DB, then the data folder); False for no lookups."""
    global _chosen
    if path is None or path is False:
        _chosen = path
        return
    path = os.path.abspath(os.fspath(path))
    _get(path)                             # fails here if it is not a database
    _chosen = path


def _find_database():
    """The database file lookups would use now, or None."""
    if _chosen is False:
        return None
    return _chosen or _default_database()


def _default_database():
    """IDTHICK_DB, else IdThick.db in the data folder if it is there, or None."""
    env = os.environ.get("IDTHICK_DB")
    if env:
        return env
    path = os.path.join(_data_folder(), _DATABASE_FILE)
    return path if os.path.exists(path) else None


def _get(path):
    """The open Database at path (one per process: a connection is never
    carried across a fork) and the largest m it has."""
    key = (os.path.abspath(path), os.getpid())
    hit = _open.get(key)
    if hit is None:
        db = Database(key[0], check_same_thread=False)
        (mmax,) = db.conn.execute("SELECT max(m) FROM posets").fetchone()
        hit = _open[key] = (db, mmax or 0)
    return hit


def database_info():
    """Which database lookups use and what it holds, as a dict (path None if
    there is none)."""
    path = _find_database()
    info = {"path": path, "searched": "set_database(), IDTHICK_DB, then %s in %s"
            % (_DATABASE_FILE, _data_folder())}
    if path is None:
        return info
    db, mmax = _get(path)
    meta = dict(db.conn.execute("SELECT key, value FROM meta"))
    info.update(release=meta.get("release"), built=meta.get("release_built"),
                source=meta.get("release_source"), largest_m=mmax,
                rows=db.conn.execute("SELECT count(*) FROM invariants").fetchone()[0],
                functions=db.conn.execute("SELECT count(*) FROM functions").fetchone()[0])
    return info


# ---------------------------------------------------------------- download
# The Zenodo record holding IdThick.db: https://zenodo.org/records/24688155,
# DOI 10.5281/zenodo.24688155.
_ZENODO_RECORD = 24688155
_ZENODO_FILES = "https://zenodo.org/api/records/%s/files"


def download_database(folder=None):
    """Download the IdThick database from Zenodo and return the path of the
    file.

    It is saved in ``folder``, by default the data folder ($DOT_SAGE/idthick,
    usually ~/.sage/idthick), where the zeta functions and ``Database()`` find
    it; saved anywhere else, point to it with ``set_database`` or IDTHICK_DB.
    The download shows its progress, is checked against the checksum Zenodo
    lists for the file, and the file appears only once it is complete, so an
    interrupted download leaves nothing behind. A file that is already there
    is not downloaded again.
    """
    if _ZENODO_RECORD is None:
        raise RuntimeError("the IdThick database is not published yet")
    name = _DATABASE_FILE
    folder = _data_folder() if folder is None else os.fspath(folder)
    path = os.path.join(folder, name)
    if os.path.exists(path):
        print("%s is already there" % path)
        return path
    listing = _ZENODO_FILES % _ZENODO_RECORD
    with urllib.request.urlopen(listing) as r:
        entries = json.load(r)["entries"]
    if isinstance(entries, dict):
        entries = list(entries.values())
    entry = next((e for e in entries if e["key"] == name), None)
    if entry is None:
        raise RuntimeError("Zenodo record %s has no file %s" % (_ZENODO_RECORD, name))
    url = (entry.get("links", {}).get("content")
           or "%s/%s/content" % (listing, urllib.parse.quote(name)))
    algorithm, expected = entry["checksum"].split(":", 1)
    os.makedirs(folder, exist_ok=True)
    total = entry["size"]
    print("downloading %s (%.2f GB) to %s" % (name, total / 1e9, folder))
    fd, tmp = tempfile.mkstemp(prefix=name, suffix=".part", dir=folder)
    done, start, finished = 0, time.time(), False
    try:
        h = hashlib.new(algorithm)
        last = start
        with os.fdopen(fd, "wb") as out, urllib.request.urlopen(url) as r:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
                h.update(chunk)
                done += len(chunk)
                now = time.time()
                if now - last >= 1:
                    last = now
                    _download_progress(done, total, now - start)
        _download_progress(done, total, time.time() - start, final=True)
        finished = True
        if h.hexdigest() != expected:
            raise RuntimeError("the download of %s does not match its checksum; "
                               "please try again" % name)
        os.replace(tmp, path)
    except BaseException:
        if done and not finished:
            print()                        # end the status line
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise
    print("checksum ok; saved %s" % path)
    return path


def _download_progress(done, total, elapsed, final=False):
    """Rewrite the download's status line in place."""
    rate = done / elapsed if elapsed > 0 else 0
    line = "  %.2f of %.2f GB (%.0f%%), %.1f MB/s" % (
        done / 1e9, total / 1e9, 100.0 * done / total if total else 100.0, rate / 1e6)
    if final:
        line += ", %s" % _duration(elapsed)
    elif rate > 0 and done < total:
        line += ", about %s left" % _duration((total - done) / rate)
    print("\r" + line.ljust(64), end="\n" if final else "", flush=True)


_warned = set()


def _warn(path, err):
    # never let the database stand in the way of a computation, but say so once
    if path not in _warned:
        _warned.add(path)
        warnings.warn("IdThick: could not read the database %s (%s: %s); computing "
                      "instead" % (path, type(err).__name__, err), stacklevel=4)


def _check_flag(database):
    """The zeta functions' ``database`` argument must be True or False."""
    if database is not True and database is not False:
        raise TypeError("database must be True or False; choose the database "
                        "file with set_database")


def _lookup(P, n, kind, factored=False, verbose=False):
    """The stored coarse zeta function of P at n (kind 'local' or
    'topological') in the database lookups use, or None if there is no
    database or it does not have it."""
    path = _find_database()
    if path is None:
        return None
    try:
        db, mmax = _get(path)
    except Exception as err:
        _warn(path, err)
        return None
    m, n = len(P), int(n)
    if m > mmax:
        return None
    arcs = json.dumps([[int(a), int(b)] for a, b in _canonical_arcs(_cover_arcs(P), m)])
    try:
        row = db.conn.execute(
            "SELECT p.idx, i.fn_id FROM posets p JOIN invariants i USING (poset_id) "
            "WHERE p.m = ? AND p.arcs = ? AND i.n = ? AND i.kind = ?",
            (m, arcs, n, _kind(kind))).fetchone()
        if row is None:
            return None
        Z = db.function(row[1], form="factored" if factored else "sage")
    except Exception as err:
        _warn(path, err)
        return None
    if verbose:
        print("P_{%d,%d} at n = %d (%s): read from %s" % (m, row[0], n, kind, path))
    return Z
