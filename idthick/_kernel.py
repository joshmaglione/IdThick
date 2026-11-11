"""Build, load and wrap the C kernel (_kernel.c).

The shared library is compiled on first use with the system C compiler and
cached under a name that includes a hash of the source, the platform, the
architecture and the CPU (it is compiled with -march=native), so a new
version or a different kind of CPU triggers a rebuild and never loads a stale
or foreign binary, even when several machines share the cache folder. The
cache is ``$XDG_CACHE_HOME/IdThick`` if that variable is set, otherwise
``~/.cache/IdThick``; set ``IDTHICK_BUILD_DIR`` to put the build somewhere
else, and ``CC`` to choose the compiler.

ctypes releases the GIL for the duration of every call, and the evaluation
routine runs its own pthreads, so nothing here is limited by the GIL.
"""

import ctypes
import hashlib
import os
import platform
import subprocess
import sys
import tempfile

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_SRC = os.path.join(_HERE, "_kernel.c")


def _build_dir():
    env = os.environ.get("IDTHICK_BUILD_DIR")
    if env:
        return env
    cache = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(cache, "IdThick")


_BUILD_DIR = _build_dir()

# Tried in order; the first that compiles wins. -march=native is what makes
# the inner loops use the full vector width of the machine they run on.
_FLAG_SETS = (
    ["-O3", "-march=native"],
    ["-O3", "-mcpu=native"],
    ["-O3"],
    ["-O2"],
)

_ERRORS = {1: "out of memory", 2: "bad argument", 3: "the arcs contain a cycle",
           4: "the value box (n+1)^m is too large", 5: "negative xi (unsupported)"}


def default_threads():
    """Worker threads for one evaluation: IDTHICK_THREADS, else every
    core this process may use."""
    env = os.environ.get("IDTHICK_THREADS")
    if env:
        return max(1, int(env))
    aff = getattr(os, "sched_getaffinity", None)
    if aff is not None:
        return len(aff(0))
    return os.cpu_count() or 1


# What /proc/cpuinfo says about the CPU model and its instruction sets (x86:
# vendor_id, model name, flags; ARM: Features, CPU implementer/part/...).
_CPUINFO_KEYS = ("vendor_id", "model name", "flags", "Features", "CPU implementer",
                 "CPU architecture", "CPU variant", "CPU part")


def _cpu_id():
    """A short fingerprint of this machine's CPU model and features."""
    info = ""
    try:
        if sys.platform.startswith("linux"):
            with open("/proc/cpuinfo") as f:
                for line in f:
                    if not line.strip():
                        if info:              # the first processor is enough
                            break
                        continue
                    if line.split(":", 1)[0].strip() in _CPUINFO_KEYS:
                        info += line
        elif sys.platform == "darwin":
            info = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"],
                                  capture_output=True, text=True).stdout
    except OSError:
        pass
    info = info.strip() or platform.processor()
    return hashlib.sha1(info.encode()).hexdigest()[:8]


def library_path():
    with open(_SRC, "rb") as f:
        digest = hashlib.sha1(f.read()).hexdigest()[:12]
    tag = "%s-%s-%s" % (sys.platform, platform.machine(), _cpu_id())
    return os.path.join(_BUILD_DIR, "libidthick-%s-%s.so" % (tag, digest))


def build():
    """Compile the kernel if needed and return the path of the library."""
    path = library_path()
    if os.path.exists(path):
        return path
    os.makedirs(_BUILD_DIR, exist_ok=True)
    cc = os.environ.get("CC") or "cc"
    errors = []
    for flags in _FLAG_SETS:
        fd, tmp = tempfile.mkstemp(suffix=".so", dir=_BUILD_DIR)
        os.close(fd)
        cmd = [cc] + flags + ["-fPIC", "-shared", "-pthread", "-o", tmp, _SRC]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            os.replace(tmp, path)          # atomic: parallel builds cannot collide
            return path
        errors.append("%s\n%s" % (" ".join(cmd), r.stderr.strip()))
        try:
            os.unlink(tmp)
        except OSError:
            pass
    raise RuntimeError("IdThick could not compile its C kernel. Is a C "
                       "compiler installed (Xcode command line tools on macOS)?\n\n"
                       + "\n\n".join(errors))


_lib = None


def lib():
    global _lib
    if _lib is not None:
        return _lib
    L = ctypes.CDLL(build())
    P = ctypes.c_void_p
    i64 = ctypes.c_int64
    u32 = ctypes.c_uint32
    ip = ctypes.POINTER(ctypes.c_int)
    vp = ctypes.c_void_p               # numpy .ctypes.data
    L.ifk_ctx_new.restype = P
    L.ifk_ctx_new.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                              vp, vp, vp, vp, ip]
    L.ifk_ctx_free.argtypes = [P]
    L.ifk_ctx_info.argtypes = [P, vp]
    L.ifk_ctx_points.argtypes = [P, vp, vp, vp, vp]
    L.ifk_ctx_pairs.argtypes = [P, vp, vp, vp]
    L.ifk_ctx_bounds.argtypes = [P, vp, vp, vp, vp, vp]
    L.ifk_ctx_sigs.argtypes = [P, vp, vp]
    L.ifk_eval.restype = ctypes.c_int
    L.ifk_eval.argtypes = [P, u32, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                           i64, vp, vp, vp, vp, ctypes.c_int]
    L.ifk_vander_inv.restype = ctypes.c_int
    L.ifk_vander_inv.argtypes = [u32, i64, vp, vp]
    L.ifk_interp.restype = ctypes.c_int
    L.ifk_interp.argtypes = [u32, i64, vp, vp, vp]
    L.ifk_matmul.argtypes = [u32, i64, i64, i64, vp, vp, vp]
    L.ifk_ratrecon.restype = ctypes.c_int
    L.ifk_ratrecon.argtypes = [u32, i64, vp, vp, vp, vp, vp, vp, vp]
    L.ifk_divcount.restype = i64
    L.ifk_divcount.argtypes = [u32, vp, vp, vp, i64]
    _lib = L
    return L


def _ptr(a):
    return a.ctypes.data if a is not None else None


def _u32(a):
    return np.ascontiguousarray(a, dtype=np.uint32)


class Context(object):
    """Everything the evaluation needs for one (P, n) and one kind.

    ``arcs`` are pairs (a, b) of positions with v[a] >= v[b]; ``factors`` is
    the list of (type, i, j) q-binomial factors of a gap (see
    poset_families._gap_factors). ``mode`` is 0 for the p-adic invariant (all
    comparable pairs of L) and 1 for the topological one (covers).
    """

    def __init__(self, m, n, arcs, factors, mode):
        L = lib()
        self.m, self.n, self.mode = int(m), int(n), int(mode)
        arcs = np.array([x for a in arcs for x in a] or [0], dtype=np.intc)
        ft = np.array([f[0] for f in factors], dtype=np.intc)
        fi = np.array([f[1] for f in factors], dtype=np.intc)
        fj = np.array([f[2] for f in factors], dtype=np.intc)
        if len(factors) != self.m:
            raise ValueError("need exactly m gap factors")
        err = ctypes.c_int(0)
        narcs = len(arcs) // 2 if arcs.size > 1 else 0
        self._h = L.ifk_ctx_new(self.m, self.n, self.mode, narcs, _ptr(arcs),
                                _ptr(ft), _ptr(fi), _ptr(fj), ctypes.byref(err))
        if not self._h:
            raise RuntimeError("IdThick kernel: " + _ERRORS.get(err.value, "error %d" % err.value))
        info = np.zeros(4, dtype=np.int64)
        L.ifk_ctx_info(self._h, _ptr(info))
        self.npoints, self.npairs, self.nsig, self.minxi = (int(x) for x in info)
        self._cache = {}

    def nbytes(self):
        """Rough memory held by this context, in bytes: the C side (about 9
        bytes per pair or cover plus ~60 per point; 16 and 64 are used to be
        safe) and the arrays already handed out and cached here."""
        own = sum(a.nbytes for v in self._cache.values()
                  for a in (v if isinstance(v, tuple) else (v,)) if hasattr(a, "nbytes"))
        return 16 * self.npairs + 64 * self.npoints + own

    def __del__(self):
        h = getattr(self, "_h", None)
        if h and _lib is not None:
            _lib.ifk_ctx_free(h)
            self._h = None

    # -------------------------------------------------------------- data out
    def points(self):
        """(V, S, XI, code): points of L in DP order (coordinate sum
        ascending, lexicographic within a sum), their sums, xi values and
        lexicographic box codes."""
        if "points" not in self._cache:
            NL, m = self.npoints, self.m
            V = np.zeros((NL, m), dtype=np.int32)
            S = np.zeros(NL, dtype=np.int32)
            XI = np.zeros(NL, dtype=np.int32)
            code = np.zeros(NL, dtype=np.uint64)
            if NL:
                lib().ifk_ctx_points(self._h, _ptr(V), _ptr(S), _ptr(XI), _ptr(code))
            self._cache["points"] = (V, S, XI, code)
        return self._cache["points"]

    def pairs(self):
        """(row, w, sig): CSR lists of the pairs w < v (p-adic) or upper
        covers (topological) of each point, with the signature of beta(v, w).
        Pairs with beta = 0 are omitted."""
        if "pairs" not in self._cache:
            row = np.zeros(self.npoints + 1, dtype=np.int64)
            w = np.zeros(max(self.npairs, 1), dtype=np.uint32)
            s = np.zeros(max(self.npairs, 1), dtype=np.uint32)
            lib().ifk_ctx_pairs(self._h, _ptr(row), _ptr(w), _ptr(s))
            self._cache["pairs"] = (row, w[:self.npairs], s[:self.npairs])
        return self._cache["pairs"]

    def bounds(self):
        """(sig_lo, sig_hi, sig_hh, has_up, has_down): signatures of
        beta(v, hat1), beta(hat0, v), beta(hat0, hat1); cover flags
        (topological only)."""
        if "bounds" not in self._cache:
            NL = self.npoints
            lo = np.zeros(max(NL, 1), dtype=np.uint32)
            hi = np.zeros(max(NL, 1), dtype=np.uint32)
            hh = np.zeros(1, dtype=np.uint32)
            up = np.zeros(max(NL, 1), dtype=np.uint8)
            down = np.zeros(max(NL, 1), dtype=np.uint8)
            lib().ifk_ctx_bounds(self._h, _ptr(lo), _ptr(hi), _ptr(hh), _ptr(up), _ptr(down))
            self._cache["bounds"] = (lo[:NL], hi[:NL], int(hh[0]), up[:NL], down[:NL])
        return self._cache["bounds"]

    def signatures(self):
        """List of q-binomial (a, b) lists, one per signature; signature 0 is
        the empty product 1 and signature 1 is 0 (returned as None)."""
        if "sigs" not in self._cache:
            ln = np.zeros(self.nsig, dtype=np.int32)
            codes = np.zeros(self.nsig * self.m, dtype=np.int32)
            lib().ifk_ctx_sigs(self._h, _ptr(ln), _ptr(codes))
            n1 = self.n + 1
            out = []
            for s in range(self.nsig):
                if s == 1:
                    out.append(None)
                    continue
                cs = codes[s * self.m: s * self.m + (ln[s] if s >= 2 else 0)]
                out.append([(int(c) // n1, int(c) % n1) for c in cs])
            self._cache["sigs"] = out
        return self._cache["sigs"]

    # ------------------------------------------------------------ evaluation
    def evaluate(self, p, xs, ts=None, ysign=-1, amode=1, bmode=1, c_out=None,
                 threads=None):
        """Values mod p at the points (xs[k], ts[k]) (p-adic) or s = xs[k]
        (topological). Returns (values, bad) as numpy arrays; bad marks the
        points where a denominator vanished."""
        xs = _u32(xs)
        K = xs.shape[0]
        ts = xs if ts is None else _u32(ts)
        if ts.shape[0] != K:
            raise ValueError("xs and ts differ in length")
        if c_out is None:
            c_out = self.n * self.m
        out = np.zeros(K, dtype=np.uint32)
        bad = np.zeros(K, dtype=np.uint8)
        if threads is None:
            threads = default_threads()
        e = lib().ifk_eval(self._h, int(p), int(ysign), int(amode), int(bmode), int(c_out),
                           K, _ptr(xs), _ptr(ts), _ptr(out), _ptr(bad), int(threads))
        if e:
            raise RuntimeError("IdThick kernel: " + _ERRORS.get(e, "error %d" % e))
        return out, bad.astype(bool)


# ------------------------------------------------------------ linear algebra
def vander_inv(p, nodes):
    nodes = _u32(nodes)
    K = nodes.shape[0]
    out = np.zeros(K * K, dtype=np.uint32)
    if lib().ifk_vander_inv(int(p), K, _ptr(nodes), _ptr(out)):
        raise ValueError("interpolation nodes are not distinct mod p")
    return out.reshape(K, K)


def interp(p, xs, ys):
    xs, ys = _u32(xs), _u32(ys)
    K = xs.shape[0]
    c = np.zeros(max(K, 1), dtype=np.uint32)
    if K and lib().ifk_interp(int(p), K, _ptr(xs), _ptr(ys), _ptr(c)):
        raise ValueError("interpolation nodes are not distinct mod p")
    return c[:K]


def matmul(p, A, B):
    A, B = _u32(A), _u32(B)
    r, k = A.shape
    k2, c = B.shape
    if k != k2:
        raise ValueError("shape mismatch")
    C = np.zeros((r, c), dtype=np.uint32)
    lib().ifk_matmul(int(p), r, k, c, _ptr(A), _ptr(B), _ptr(C))
    return C


def ratrecon(p, xs, ys):
    """Maximal-quotient rational reconstruction: (num, den, maxq) with num,
    den coefficient lists (den monic) and maxq the largest quotient degree."""
    xs, ys = _u32(xs), _u32(ys)
    K = xs.shape[0]
    num = np.zeros(K + 1, dtype=np.uint32)
    den = np.zeros(K + 1, dtype=np.uint32)
    dn = np.zeros(1, dtype=np.int64)
    dd = np.zeros(1, dtype=np.int64)
    mq = np.zeros(1, dtype=np.int64)
    if lib().ifk_ratrecon(int(p), K, _ptr(xs), _ptr(ys), _ptr(num), _ptr(dn), _ptr(den),
                          _ptr(dd), _ptr(mq)):
        raise ValueError("rational reconstruction failed (repeated nodes?)")
    return ([int(c) for c in num[:dn[0] + 1]], [int(c) for c in den[:dd[0] + 1]], int(mq[0]))


def divcount(p, a, f):
    """(count, quotient): how many times the monic-or-not polynomial f
    divides a exactly mod p, and what is left."""
    a = np.array(list(a) + [0], dtype=np.uint32)
    da = np.array([len(a) - 2], dtype=np.int64)
    f = _u32(f)
    cnt = lib().ifk_divcount(int(p), _ptr(a), _ptr(da), _ptr(f), len(f) - 1)
    if cnt < 0:
        raise MemoryError
    return int(cnt), [int(c) for c in a[:da[0] + 1]]
