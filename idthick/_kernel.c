/*
 * IdThick numeric kernel.
 *
 * Two jobs, both pure integer arithmetic -- there is no symbolic algebra in
 * this file; the rational functions are reconstructed from values on the
 * Python side (_reconstruct.py).
 *
 *  1. Build, once per (P, n), everything the dynamic programme of
 *     gen_functions_fast needs that is combinatorics: the lattice L of
 *     P-partitions with values in 0..n (hats excluded), the comparable pairs
 *     w < v (p-adic) or the covers (topological), and the product of
 *     q-binomials each pair carries. Those products are deduplicated into
 *     "signatures" (multisets of q-binomial codes): there are few of them --
 *     for n = 2 at most m + 1 -- so per evaluation point the q-binomial
 *     arithmetic is done once per signature rather than once per pair.
 *
 *  2. Evaluate the p-adic or topological invariant modulo a prime p < 2^31 at
 *     many points, Kc points ("lanes") at a time, so the inner loop over pairs
 *     is a vectorisable multiply-add over lanes; batches are spread over
 *     pthreads. Montgomery arithmetic with R = 2^32; sums of products are
 *     accumulated lazily in 64 bits and reduced once per lattice point.
 *
 * Plus O(d^2) univariate helpers mod p used by the reconstruction:
 * interpolation, the inverse Vandermonde matrix, matrix products, rational
 * reconstruction (maximal-quotient) and exact division counts.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;
typedef uint64_t u64;
typedef int32_t i32;
typedef int64_t i64;

#define IFK_MAXM 64
#define SIG_ONE 0
#define SIG_ZERO 1
#define DENSE_LIMIT ((u64)1 << 25)

enum { IFK_OK = 0, IFK_ENOMEM = 1, IFK_EARG = 2, IFK_ECYCLE = 3,
       IFK_ETOOBIG = 4, IFK_ENEGXI = 5 };

/* ------------------------------------------------------------ Montgomery */
typedef struct { u32 p, pinv, r2, one; u64 pR; } mont_t;

static void mont_init(mont_t *M, u32 p)
{
    u32 inv = p;                                /* p^-1 mod 2^32, Newton */
    for (int i = 0; i < 5; i++) inv *= 2u - p * inv;
    M->p = p;
    M->pinv = (u32)(0u - inv);
    u64 one = ((u64)1 << 32) % p;
    M->one = (u32)one;
    M->r2 = (u32)((one * one) % p);
    M->pR = (u64)p << 32;
}
static inline u32 m_redc(const mont_t *M, u64 T)      /* T < p 2^32 */
{
    u32 m = (u32)T * M->pinv;
    u64 t = (T + (u64)m * M->p) >> 32;
    return (u32)(t >= M->p ? t - M->p : t);
}
static inline u32 m_mul(const mont_t *M, u32 a, u32 b) { return m_redc(M, (u64)a * b); }
static inline u32 m_add(const mont_t *M, u32 a, u32 b) { u32 s = a + b; return s >= M->p ? s - M->p : s; }
static inline u32 m_sub(const mont_t *M, u32 a, u32 b) { return a >= b ? a - b : a + M->p - b; }
static inline u32 m_to(const mont_t *M, u64 x) { return m_redc(M, (x % M->p) * M->r2); }
static inline u32 m_from(const mont_t *M, u32 x) { return m_redc(M, x); }
static u32 m_pow(const mont_t *M, u32 a, u64 e)
{
    u32 r = M->one;
    while (e) { if (e & 1) r = m_mul(M, r, a); a = m_mul(M, a, a); e >>= 1; }
    return r;
}
static inline u32 m_inv(const mont_t *M, u32 a) { return m_pow(M, a, M->p - 2); }
static inline u32 m_to_signed(const mont_t *M, i64 x)
{
    i64 r = x % (i64)M->p; if (r < 0) r += M->p;
    return m_to(M, (u64)r);
}

/* ---------------------------------------------------------------- context */
typedef struct {
    int m, n, mode, nf;
    int ft[IFK_MAXM], fi[IFK_MAXM], fj[IFK_MAXM];
    int ord[IFK_MAXM];
    int ncap[IFK_MAXM], cap[IFK_MAXM][IFK_MAXM];
    u64 stride[IFK_MAXM];
    i64 NL;
    i32 *V, *S, *XI;
    u64 *code;
    i32 *dense; u64 boxsize;
    u64 *scode; i32 *sidx;
    i64 R; i64 *row; u32 *pw, *ps; i64 capR;
    u8 *has_up, *has_down;
    u32 *sig_lo, *sig_hi, sig_hh;
    i64 nsig, sigcap; u8 *siglen; u16 *sigcodes; u64 *sh1, *sh2;
    i64 hcap; i64 *htab;
    u64 *rnd1, *rnd2; int ncode;
    i32 maxxi, minxi, maxsum;
    /* p-adic: the pairs of each row sorted by (signature, w) and cut into
     * groups of one signature: groups of row i are [grow[i], grow[i+1]),
     * pairs of group g are [gbeg[g], gbeg[g+1]) */
    i64 ng; i64 *grow, *gbeg; u32 *gsig;
    /* topological: points by layer (coordinate sum) -- layer s is
     * [lstart[s], lstart[s+1]) -- the slot of each cover's lower end in its
     * layer, and the index of each point's weight pair (|v|, xi(v)) */
    i64 *lstart; i64 maxlayer; u32 *pslot;
    i64 nw; u32 *wid; i32 *wS, *wXI;
} ctx_t;

static u64 splitmix(u64 *s)
{
    u64 z = (*s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

static int cmp_u64(const void *a, const void *b)
{
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : x > y;
}

static i64 lookup(const ctx_t *C, u64 c)
{
    if (C->dense) return c < C->boxsize ? C->dense[c] : -1;
    i64 lo = 0, hi = C->NL - 1;
    while (lo <= hi) {
        i64 mid = (lo + hi) >> 1;
        if (C->scode[mid] == c) return C->sidx[mid];
        if (C->scode[mid] < c) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
}

/* q-binomial codes of beta(u, w), u dominating w entrywise. -1 if beta = 0,
 * else the number of non-trivial codes a*(n+1)+b (0 < b < a) written. */
static int beta_codes(const ctx_t *C, const i32 *u, const i32 *w, u16 *codes)
{
    int cnt = 0, n1 = C->n + 1;
    for (int f = 0; f < C->nf; f++) {
        int a, b, i = C->fi[f], j = C->fj[f];
        switch (C->ft[f]) {
        case 0:  a = u[i];        b = w[i];        break;   /* x in D      */
        case 1:  a = u[i] - w[j]; b = u[j] - w[j]; break;   /* (p,w) in N- */
        default: a = u[j] - w[i]; b = w[j] - w[i]; break;   /* (p,z) in N+ */
        }
        if (b < 0 || a < b) return -1;
        if (b > 0 && a > b) codes[cnt++] = (u16)(a * n1 + b);
    }
    return cnt;
}

static i64 xi_of(const ctx_t *C, const i32 *v)
{
    i64 s = 0; int n = C->n;
    for (int f = 0; f < C->nf; f++) {
        int i = C->fi[f], j = C->fj[f];
        switch (C->ft[f]) {
        case 0:  s += (i64)v[i] * (n - v[i]); break;
        case 1:  s += (i64)v[j] * (v[i] - v[j]); break;
        default: s += (i64)(v[j] - v[i]) * (n - v[j]); break;
        }
    }
    return s;
}

static int sig_grow(ctx_t *C)
{
    i64 nc = C->sigcap ? 2 * C->sigcap : 256;
    u8 *l = realloc(C->siglen, nc);                     if (!l) return -1; C->siglen = l;
    u16 *c = realloc(C->sigcodes, nc * C->nf * sizeof(u16) + 2); if (!c) return -1; C->sigcodes = c;
    u64 *a = realloc(C->sh1, nc * sizeof(u64));         if (!a) return -1; C->sh1 = a;
    u64 *b = realloc(C->sh2, nc * sizeof(u64));         if (!b) return -1; C->sh2 = b;
    C->sigcap = nc;
    return 0;
}

static int hash_rebuild(ctx_t *C, i64 cap)
{
    i64 *t = malloc(cap * sizeof(i64));
    if (!t) return -1;
    for (i64 i = 0; i < cap; i++) t[i] = -1;
    for (i64 s = 2; s < C->nsig; s++) {
        u64 slot = (C->sh1[s] ^ (C->sh2[s] >> 7)) & (u64)(cap - 1);
        while (t[slot] >= 0) slot = (slot + 1) & (u64)(cap - 1);
        t[slot] = s;
    }
    free(C->htab); C->htab = t; C->hcap = cap;
    return 0;
}

static i64 sig_intern(ctx_t *C, const u16 *codes, int cnt)
{
    if (cnt == 0) return SIG_ONE;
    u64 h1 = (u64)cnt * 0x9E3779B97F4A7C15ull, h2 = (u64)cnt;
    for (int i = 0; i < cnt; i++) { h1 += C->rnd1[codes[i]]; h2 += C->rnd2[codes[i]]; }
    u64 slot = (h1 ^ (h2 >> 7)) & (u64)(C->hcap - 1);
    for (;;) {
        i64 s = C->htab[slot];
        if (s < 0) break;
        if (C->sh1[s] == h1 && C->sh2[s] == h2 && C->siglen[s] == cnt) return s;
        slot = (slot + 1) & (u64)(C->hcap - 1);
    }
    if (C->nsig == C->sigcap && sig_grow(C)) return -1;
    i64 s = C->nsig++;
    C->sh1[s] = h1; C->sh2[s] = h2; C->siglen[s] = (u8)cnt;
    memcpy(C->sigcodes + s * C->nf, codes, cnt * sizeof(u16));
    C->htab[slot] = s;
    if (2 * C->nsig > C->hcap && hash_rebuild(C, 2 * C->hcap)) return -1;
    return s;
}

static int push_pair(ctx_t *C, u32 w, u32 s)
{
    if (C->R == C->capR) {
        i64 nc = C->capR ? 2 * C->capR : 4096;
        u32 *a = realloc(C->pw, nc * sizeof(u32)); if (!a) return -1; C->pw = a;
        u32 *b = realloc(C->ps, nc * sizeof(u32)); if (!b) return -1; C->ps = b;
        C->capR = nc;
    }
    C->pw[C->R] = w; C->ps[C->R] = s; C->R++;
    return 0;
}

static void decode(const ctx_t *C, u64 c, i32 *v)
{
    for (int i = 0; i < C->m; i++) v[i] = (i32)((c / C->stride[i]) % (u64)(C->n + 1));
}

static int build_lattice(ctx_t *C)
{
    int m = C->m, n = C->n;
    int cur[IFK_MAXM], hi[IFK_MAXM];
    u64 cap = 1 << 12, cnt = 0;
    u64 *codes = malloc(cap * sizeof(u64));
    if (!codes) return IFK_ENOMEM;
    u64 top = 0;
    for (int i = 0; i < m; i++) top += (u64)n * C->stride[i];

    int d = 0, y = C->ord[0];
    hi[0] = n;                                /* ord[0] has no caps */
    cur[y] = -1;
    while (d >= 0) {
        y = C->ord[d];
        if (cur[y] < hi[d]) {
            cur[y]++;
            if (d == m - 1) {
                u64 c = 0;
                for (int i = 0; i < m; i++) c += (u64)cur[i] * C->stride[i];
                if (c != 0 && c != top) {
                    if (cnt == cap) {
                        u64 *q = realloc(codes, 2 * cap * sizeof(u64));
                        if (!q) { free(codes); return IFK_ENOMEM; }
                        codes = q; cap *= 2;
                    }
                    codes[cnt++] = c;
                }
            } else {
                d++;
                int y2 = C->ord[d], h = n;
                for (int k = 0; k < C->ncap[y2]; k++) if (cur[C->cap[y2][k]] < h) h = cur[C->cap[y2][k]];
                hi[d] = h; cur[y2] = -1;
            }
        } else d--;
    }
    qsort(codes, cnt, sizeof(u64), cmp_u64);             /* lex order */
    C->NL = (i64)cnt;
    i64 NL = C->NL;
    int maxs = n * m;
    i64 *start = calloc(maxs + 2, sizeof(i64));
    C->V = malloc((NL * m + 1) * sizeof(i32));
    C->S = malloc((NL + 1) * sizeof(i32));
    C->XI = malloc((NL + 1) * sizeof(i32));
    C->code = malloc((NL + 1) * sizeof(u64));
    if (!start || !C->V || !C->S || !C->XI || !C->code) { free(codes); free(start); return IFK_ENOMEM; }
    i32 v[IFK_MAXM];
    for (i64 i = 0; i < NL; i++) {
        decode(C, codes[i], v);
        int s = 0; for (int k = 0; k < m; k++) s += v[k];
        start[s + 1]++;
    }
    for (int s = 0; s <= maxs; s++) start[s + 1] += start[s];
    C->maxxi = 0; C->minxi = 0; C->maxsum = 0;
    for (i64 i = 0; i < NL; i++) {                          /* stable by sum */
        decode(C, codes[i], v);
        int s = 0; for (int k = 0; k < m; k++) s += v[k];
        i64 j = start[s]++;
        memcpy(C->V + j * m, v, m * sizeof(i32));
        C->S[j] = s;
        i64 x = xi_of(C, v);
        C->XI[j] = (i32)x;
        C->code[j] = codes[i];
        if (i == 0 || x > C->maxxi) C->maxxi = (i32)x;
        if (i == 0 || x < C->minxi) C->minxi = (i32)x;
        if (s > C->maxsum) C->maxsum = s;
    }
    free(start);
    u64 box = 1;
    int big = 0;
    for (int i = 0; i < m; i++) { if (box > DENSE_LIMIT) big = 1; box *= (u64)(n + 1); }
    if (!big && box <= DENSE_LIMIT) {
        C->boxsize = box;
        C->dense = malloc(box * sizeof(i32));
        if (!C->dense) { free(codes); return IFK_ENOMEM; }
        for (u64 c = 0; c < box; c++) C->dense[c] = -1;
        for (i64 i = 0; i < NL; i++) C->dense[C->code[i]] = (i32)i;
        free(codes);
    } else {
        C->scode = codes;                                   /* already sorted */
        C->sidx = malloc((NL + 1) * sizeof(i32));
        if (!C->sidx) return IFK_ENOMEM;
        for (i64 i = 0; i < NL; i++) {
            i64 lo = 0, hi2 = NL - 1, c = (i64)C->code[i];
            while (lo < hi2) { i64 mid = (lo + hi2) >> 1; if ((i64)codes[mid] < c) lo = mid + 1; else hi2 = mid; }
            C->sidx[lo] = (i32)i;
        }
    }
    return IFK_OK;
}

static int build_pairs(ctx_t *C)
{
    int m = C->m;
    i64 NL = C->NL;
    int cur[IFK_MAXM], hi[IFK_MAXM];
    u16 codes[IFK_MAXM];
    C->row = malloc((NL + 1) * sizeof(i64));
    if (!C->row) return IFK_ENOMEM;
    for (i64 i = 0; i < NL; i++) {
        C->row[i] = C->R;
        const i32 *v = C->V + i * m;
        int d = 0, y = C->ord[0];
        hi[0] = v[y];
        cur[y] = -1;
        while (d >= 0) {
            y = C->ord[d];
            if (cur[y] < hi[d]) {
                cur[y]++;
                if (d == m - 1) {
                    u64 c = 0;
                    for (int t = 0; t < m; t++) c += (u64)cur[t] * C->stride[t];
                    i64 j = lookup(C, c);
                    if (j >= 0 && j != i) {
                        int cnt = beta_codes(C, v, cur, codes);
                        if (cnt >= 0) {
                            i64 s = sig_intern(C, codes, cnt);
                            if (s < 0 || push_pair(C, (u32)j, (u32)s)) return IFK_ENOMEM;
                        }
                    }
                } else {
                    d++;
                    int y2 = C->ord[d], h = v[y2];
                    for (int k = 0; k < C->ncap[y2]; k++) if (cur[C->cap[y2][k]] < h) h = cur[C->cap[y2][k]];
                    hi[d] = h; cur[y2] = -1;
                }
            } else d--;
        }
    }
    C->row[NL] = C->R;
    /* Sort each row by (signature, w) and cut it into groups sharing one
     * signature: the evaluation adds up h[w] over a group and multiplies by
     * the q-binomial weight once. Within a group w ascends, so the reads of
     * h[w] walk memory upwards. */
    u64 *tmp = NULL; i64 tcap = 0;
    for (i64 i = 0; i < NL; i++) {
        i64 a = C->row[i], b = C->row[i + 1], len = b - a;
        if (len < 2) continue;
        if (len > tcap) { free(tmp); tcap = len; tmp = malloc(tcap * sizeof(u64)); if (!tmp) return IFK_ENOMEM; }
        for (i64 e = 0; e < len; e++) tmp[e] = ((u64)C->ps[a + e] << 32) | C->pw[a + e];
        qsort(tmp, len, sizeof(u64), cmp_u64);
        for (i64 e = 0; e < len; e++) { C->ps[a + e] = (u32)(tmp[e] >> 32); C->pw[a + e] = (u32)tmp[e]; }
    }
    free(tmp);
    i64 ng = 0;
    for (i64 i = 0; i < NL; i++)
        for (i64 e = C->row[i]; e < C->row[i + 1]; e++)
            if (e == C->row[i] || C->ps[e] != C->ps[e - 1]) ng++;
    C->grow = malloc((NL + 1) * sizeof(i64));
    C->gbeg = malloc((ng + 1) * sizeof(i64));
    C->gsig = malloc((ng + 1) * sizeof(u32));
    if (!C->grow || !C->gbeg || !C->gsig) return IFK_ENOMEM;
    i64 g = 0;
    for (i64 i = 0; i < NL; i++) {
        C->grow[i] = g;
        for (i64 e = C->row[i]; e < C->row[i + 1]; e++)
            if (e == C->row[i] || C->ps[e] != C->ps[e - 1]) { C->gbeg[g] = e; C->gsig[g] = C->ps[e]; g++; }
    }
    C->grow[NL] = g;
    C->gbeg[g] = C->R;
    C->ng = ng;
    return IFK_OK;
}

/* Topological extras: layers, cover slots, and the distinct weight pairs. */
static int build_top_extras(ctx_t *C)
{
    i64 NL = C->NL;
    int L = C->maxsum + 2;
    C->lstart = calloc(L + 1, sizeof(i64));
    C->wid = malloc((NL + 1) * sizeof(u32));
    C->pslot = malloc((C->R + 1) * sizeof(u32));
    if (!C->lstart || !C->wid || !C->pslot) return IFK_ENOMEM;
    for (i64 i = 0; i < NL; i++) C->lstart[C->S[i] + 1]++;
    for (int k = 0; k < L; k++) C->lstart[k + 1] += C->lstart[k];
    C->maxlayer = 1;
    for (int k = 0; k < L; k++) if (C->lstart[k + 1] - C->lstart[k] > C->maxlayer) C->maxlayer = C->lstart[k + 1] - C->lstart[k];
    for (i64 e = 0; e < C->R; e++) {
        i64 w = C->pw[e];
        C->pslot[e] = (u32)(w - C->lstart[C->S[w]]);
    }
    i64 span = (i64)C->maxxi - C->minxi + 1;
    i64 cells = (i64)(C->maxsum + 1) * span;
    if (cells > ((i64)1 << 26)) { C->nw = 0; return IFK_OK; }   /* use the per-point path */
    i32 *slot = malloc(cells * sizeof(i32));
    if (!slot) return IFK_ENOMEM;
    for (i64 c = 0; c < cells; c++) slot[c] = -1;
    i64 nw = 0;
    for (i64 i = 0; i < NL; i++) {
        i64 c = (i64)C->S[i] * span + (C->XI[i] - C->minxi);
        if (slot[c] < 0) slot[c] = (i32)nw++;
        C->wid[i] = (u32)slot[c];
    }
    C->wS = malloc((nw + 1) * sizeof(i32));
    C->wXI = malloc((nw + 1) * sizeof(i32));
    if (!C->wS || !C->wXI) { free(slot); return IFK_ENOMEM; }
    for (i64 i = 0; i < NL; i++) { C->wS[C->wid[i]] = C->S[i]; C->wXI[C->wid[i]] = C->XI[i]; }
    free(slot);
    C->nw = nw;
    return IFK_OK;
}

static int build_covers(ctx_t *C)
{
    int m = C->m, n = C->n;
    i64 NL = C->NL;
    u16 codes[IFK_MAXM];
    C->row = malloc((NL + 1) * sizeof(i64));
    C->has_up = calloc(NL + 1, 1);
    C->has_down = calloc(NL + 1, 1);
    if (!C->row || !C->has_up || !C->has_down) return IFK_ENOMEM;
    for (i64 i = 0; i < NL; i++) {
        C->row[i] = C->R;
        const i32 *v = C->V + i * m;
        for (int c = 0; c < m; c++) {
            if (v[c] > 0) {
                i64 j = lookup(C, C->code[i] - C->stride[c]);
                if (j >= 0) {
                    C->has_up[i] = 1;
                    int cnt = beta_codes(C, v, C->V + j * m, codes);
                    if (cnt >= 0) {
                        i64 s = sig_intern(C, codes, cnt);
                        if (s < 0 || push_pair(C, (u32)j, (u32)s)) return IFK_ENOMEM;
                    }
                }
            }
            if (v[c] < n && lookup(C, C->code[i] + C->stride[c]) >= 0) C->has_down[i] = 1;
        }
    }
    C->row[NL] = C->R;
    return IFK_OK;
}

static i64 bound_sig(ctx_t *C, const i32 *u, const i32 *w)
{
    u16 codes[IFK_MAXM];
    int cnt = beta_codes(C, u, w, codes);
    if (cnt < 0) return SIG_ZERO;
    return sig_intern(C, codes, cnt);
}

void ifk_ctx_free(void *vp)
{
    ctx_t *C = vp;
    if (!C) return;
    free(C->V); free(C->S); free(C->XI); free(C->code); free(C->dense);
    free(C->scode); free(C->sidx); free(C->row); free(C->pw); free(C->ps);
    free(C->has_up); free(C->has_down); free(C->sig_lo); free(C->sig_hi);
    free(C->siglen); free(C->sigcodes); free(C->sh1); free(C->sh2); free(C->htab);
    free(C->rnd1); free(C->rnd2);
    free(C->grow); free(C->gbeg); free(C->gsig);
    free(C->lstart); free(C->pslot); free(C->wid); free(C->wS); free(C->wXI);
    free(C);
}

/*
 * m, n: size of P and the value bound.  mode: 0 p-adic (all comparable
 * pairs), 1 topological (covers), 2 the lattice only.  arcs: narcs pairs (a, b) meaning
 * v[a] >= v[b] (a cover a < b of P, in positions).  ft/fi/fj: the m
 * q-binomial factors of a gap (type 0: x in D; 1: (p, w) in N-; 2: (p, z)
 * in N+), which also define xi.
 */
void *ifk_ctx_new(int m, int n, int mode, int narcs, const int *arcs,
                  const int *ft, const int *fi, const int *fj, int *err)
{
    *err = IFK_EARG;
    if (m < 1 || m > IFK_MAXM || n < 1 || n > 250 || narcs < 0) return NULL;
    ctx_t *C = calloc(1, sizeof(ctx_t));
    if (!C) { *err = IFK_ENOMEM; return NULL; }
    C->m = m; C->n = n; C->mode = mode; C->nf = m;
    for (int f = 0; f < m; f++) { C->ft[f] = ft[f]; C->fi[f] = fi[f]; C->fj[f] = fj[f]; }
    int waiting[IFK_MAXM] = {0}, below_n[IFK_MAXM] = {0}, below[IFK_MAXM][IFK_MAXM];
    for (int k = 0; k < narcs; k++) {
        int a = arcs[2 * k], b = arcs[2 * k + 1];
        if (a < 0 || a >= m || b < 0 || b >= m) { ifk_ctx_free(C); return NULL; }
        C->cap[b][C->ncap[b]++] = a;
        below[a][below_n[a]++] = b;
        waiting[b]++;
    }
    int ready[IFK_MAXM], nr = 0, no = 0;
    for (int i = 0; i < m; i++) if (!waiting[i]) ready[nr++] = i;
    while (nr) {
        int i = ready[--nr];
        C->ord[no++] = i;
        for (int k = 0; k < below_n[i]; k++) if (!--waiting[below[i][k]]) ready[nr++] = below[i][k];
    }
    if (no != m) { *err = IFK_ECYCLE; ifk_ctx_free(C); return NULL; }
    u64 s = 1;
    for (int i = m - 1; i >= 0; i--) { C->stride[i] = s; s *= (u64)(n + 1); }
    for (int i = 0; i < m; i++) if (n > 0 && C->stride[0] > ((u64)1 << 62) / (u64)(n + 1)) { *err = IFK_ETOOBIG; ifk_ctx_free(C); return NULL; }

    C->ncode = (n + 1) * (n + 1);
    C->rnd1 = malloc(C->ncode * sizeof(u64));
    C->rnd2 = malloc(C->ncode * sizeof(u64));
    if (!C->rnd1 || !C->rnd2) { *err = IFK_ENOMEM; ifk_ctx_free(C); return NULL; }
    u64 seed = 0x1D7F1C4ull;
    for (int c = 0; c < C->ncode; c++) { C->rnd1[c] = splitmix(&seed); C->rnd2[c] = splitmix(&seed); }
    if (sig_grow(C) || hash_rebuild(C, 1024)) { *err = IFK_ENOMEM; ifk_ctx_free(C); return NULL; }
    C->nsig = 2;
    C->siglen[SIG_ONE] = 0; C->siglen[SIG_ZERO] = 255;
    C->sh1[0] = C->sh1[1] = C->sh2[0] = C->sh2[1] = 0;

    int e = build_lattice(C);
    if (e) { *err = e; ifk_ctx_free(C); return NULL; }
    if (mode == 2) { *err = IFK_OK; return C; }       /* lattice only */
    e = mode == 0 ? build_pairs(C) : build_covers(C);
    if (!e && mode == 1) e = build_top_extras(C);
    if (e) { *err = e; ifk_ctx_free(C); return NULL; }

    i32 zero[IFK_MAXM], full[IFK_MAXM];
    for (int i = 0; i < m; i++) { zero[i] = 0; full[i] = n; }
    C->sig_lo = malloc((C->NL + 1) * sizeof(u32));
    C->sig_hi = malloc((C->NL + 1) * sizeof(u32));
    if (!C->sig_lo || !C->sig_hi) { *err = IFK_ENOMEM; ifk_ctx_free(C); return NULL; }
    for (i64 i = 0; i < C->NL; i++) {
        i64 a = bound_sig(C, C->V + i * m, zero), b = bound_sig(C, full, C->V + i * m);
        if (a < 0 || b < 0) { *err = IFK_ENOMEM; ifk_ctx_free(C); return NULL; }
        C->sig_lo[i] = (u32)a; C->sig_hi[i] = (u32)b;
    }
    i64 hh = bound_sig(C, full, zero);
    if (hh < 0) { *err = IFK_ENOMEM; ifk_ctx_free(C); return NULL; }
    C->sig_hh = (u32)hh;
    *err = IFK_OK;
    return C;
}

/* info: NL, R, nsig, maxxi, minxi, maxsum, dense? */
void ifk_ctx_info(void *vp, i64 *info)
{
    ctx_t *C = vp;
    info[0] = C->NL; info[1] = C->R; info[2] = C->nsig; info[3] = C->maxxi;
    info[4] = C->minxi; info[5] = C->maxsum; info[6] = C->dense != NULL;
    info[7] = C->ng; info[8] = C->nw; info[9] = C->maxlayer;
}

void ifk_ctx_points(void *vp, i32 *V, i32 *S, i32 *XI, u64 *code)
{
    ctx_t *C = vp;
    if (V) memcpy(V, C->V, C->NL * C->m * sizeof(i32));
    if (S) memcpy(S, C->S, C->NL * sizeof(i32));
    if (XI) memcpy(XI, C->XI, C->NL * sizeof(i32));
    if (code) memcpy(code, C->code, C->NL * sizeof(u64));
}

void ifk_ctx_pairs(void *vp, i64 *row, u32 *pw, u32 *ps)
{
    ctx_t *C = vp;
    if (row && C->row) memcpy(row, C->row, (C->NL + 1) * sizeof(i64));
    if (pw && C->pw) memcpy(pw, C->pw, C->R * sizeof(u32));
    if (ps && C->ps) memcpy(ps, C->ps, C->R * sizeof(u32));
}

void ifk_ctx_bounds(void *vp, u32 *lo, u32 *hi, u32 *hh, u8 *up, u8 *down)
{
    ctx_t *C = vp;
    if (lo && C->sig_lo) memcpy(lo, C->sig_lo, C->NL * sizeof(u32));
    if (hi && C->sig_hi) memcpy(hi, C->sig_hi, C->NL * sizeof(u32));
    if (hh) *hh = C->sig_hh;
    if (up && C->has_up) memcpy(up, C->has_up, C->NL);
    if (down && C->has_down) memcpy(down, C->has_down, C->NL);
}

/* codes: nsig * m entries (unused slots -1); len: nsig (255 marks ZERO) */
void ifk_ctx_sigs(void *vp, i32 *len, i32 *codes)
{
    ctx_t *C = vp;
    for (i64 s = 0; s < C->nsig; s++) {
        len[s] = C->siglen[s];
        for (int k = 0; k < C->nf; k++)
            codes[s * C->nf + k] = (s >= 2 && k < C->siglen[s]) ? C->sigcodes[s * C->nf + k] : -1;
    }
}

/* ------------------------------------------------------------ evaluation */
typedef struct {
    const ctx_t *C;
    mont_t M;
    int ysign, amode, bmode, c_out, maxA, maxT;
    i64 K;
    const u32 *xs, *ts;
    u32 *out;
    u8 *bad;
    int Kc;
    i64 ntask, next;
    int err;
} job_t;

typedef struct {
    u32 *h, *bval, *qb, *ypow, *xpow, *tpow, *X, *T, *Y, *xv, *den, *pre, *dinv, *gv, *tot;
    u32 *winv, *wden, *wpre;
    u64 *acc, *gsum;
    u8 *badl;
} scratch_t;

static void scratch_free(scratch_t *W)
{
    free(W->h); free(W->bval); free(W->qb); free(W->ypow); free(W->xpow); free(W->tpow);
    free(W->X); free(W->T); free(W->Y); free(W->xv); free(W->den); free(W->pre);
    free(W->dinv); free(W->gv); free(W->tot); free(W->acc); free(W->badl);
    free(W->winv); free(W->wden); free(W->wpre); free(W->gsum);
}

static int scratch_alloc(scratch_t *W, const job_t *J)
{
    const ctx_t *C = J->C;
    size_t Kc = (size_t)J->Kc, n1 = (size_t)C->n + 1;
    memset(W, 0, sizeof(*W));
    /* topological: two layers suffice (a cover joins adjacent layers) */
    size_t hrows = C->mode == 1 ? 2 * (size_t)C->maxlayer : (size_t)C->NL + 1;
    W->h = malloc(hrows * Kc * sizeof(u32));
    W->gsum = malloc(Kc * sizeof(u64));
    if (C->mode == 1 && C->nw > 0) {
        W->winv = malloc((size_t)C->nw * Kc * sizeof(u32));
        W->wden = malloc((size_t)C->nw * Kc * sizeof(u32));
        W->wpre = malloc((size_t)C->nw * Kc * sizeof(u32));
        if (!W->winv || !W->wden || !W->wpre) { scratch_free(W); return -1; }
    }
    W->bval = malloc((size_t)C->nsig * Kc * sizeof(u32));
    W->qb = malloc(n1 * n1 * Kc * sizeof(u32));
    W->ypow = malloc(n1 * Kc * sizeof(u32));
    W->xpow = malloc(((size_t)J->maxA + 1) * Kc * sizeof(u32));
    W->tpow = malloc(((size_t)J->maxT + 1) * Kc * sizeof(u32));
    W->X = malloc(Kc * sizeof(u32)); W->T = malloc(Kc * sizeof(u32)); W->Y = malloc(Kc * sizeof(u32));
    W->xv = malloc(Kc * sizeof(u32)); W->den = malloc(Kc * sizeof(u32)); W->pre = malloc(Kc * sizeof(u32));
    W->dinv = malloc(Kc * sizeof(u32)); W->gv = malloc(Kc * sizeof(u32)); W->tot = malloc(Kc * sizeof(u32));
    W->acc = malloc(Kc * sizeof(u64)); W->badl = malloc(Kc);
    if (!W->h || !W->gsum || !W->bval || !W->qb || !W->ypow || !W->xpow || !W->tpow || !W->X || !W->T ||
        !W->Y || !W->xv || !W->den || !W->pre || !W->dinv || !W->gv || !W->tot || !W->acc || !W->badl) {
        scratch_free(W);
        return -1;
    }
    return 0;
}

/* dinv[k] = 1/den[k] for all lanes at the cost of one inversion; lanes with
 * den = 0 are flagged in badl and get dinv = 0. */
static void batch_inv(const mont_t *M, int kc, const u32 *den, u32 *dinv, u32 *pre, u8 *badl)
{
    u32 acc = M->one;
    for (int k = 0; k < kc; k++) {
        pre[k] = acc;
        if (den[k]) acc = m_mul(M, acc, den[k]); else badl[k] = 1;
    }
    u32 inv = m_inv(M, acc);
    for (int k = kc - 1; k >= 0; k--) {
        if (den[k]) { dinv[k] = m_mul(M, inv, pre[k]); inv = m_mul(M, inv, den[k]); }
        else dinv[k] = 0;
    }
}

/* per-lane q-binomials at Y and the value of every signature */
static void make_bval(const job_t *J, scratch_t *W, int kc)
{
    const ctx_t *C = J->C; const mont_t *M = &J->M;
    int n = C->n, n1 = n + 1, Kc = J->Kc;
    for (int k = 0; k < kc; k++) W->ypow[k] = M->one;
    for (int b = 1; b <= n; b++)
        for (int k = 0; k < kc; k++) W->ypow[b * Kc + k] = m_mul(M, W->ypow[(b - 1) * Kc + k], W->Y[k]);
    for (int a = 0; a <= n; a++) {
        u32 *r0 = W->qb + (size_t)(a * n1) * Kc, *ra = W->qb + (size_t)(a * n1 + a) * Kc;
        for (int k = 0; k < kc; k++) { r0[k] = M->one; ra[k] = M->one; }
        for (int b = 1; b < a; b++) {
            u32 *r = W->qb + (size_t)(a * n1 + b) * Kc;
            const u32 *u1 = W->qb + (size_t)((a - 1) * n1 + b - 1) * Kc;
            const u32 *u2 = W->qb + (size_t)((a - 1) * n1 + b) * Kc;
            const u32 *yb = W->ypow + (size_t)b * Kc;
            for (int k = 0; k < kc; k++) r[k] = m_add(M, u1[k], m_mul(M, yb[k], u2[k]));
        }
    }
    for (i64 s = 0; s < C->nsig; s++) {
        u32 *r = W->bval + (size_t)s * Kc;
        if (s == SIG_ZERO) { for (int k = 0; k < kc; k++) r[k] = 0; continue; }
        for (int k = 0; k < kc; k++) r[k] = M->one;
        if (s < 2) continue;
        for (int c = 0; c < C->siglen[s]; c++) {
            const u32 *q = W->qb + (size_t)C->sigcodes[s * C->nf + c] * Kc;
            for (int k = 0; k < kc; k++) r[k] = m_mul(M, r[k], q[k]);
        }
    }
}

static void powers(const mont_t *M, u32 *out, const u32 *base, int emax, int Kc, int kc)
{
    for (int k = 0; k < kc; k++) out[k] = M->one;
    for (int e = 1; e <= emax; e++)
        for (int k = 0; k < kc; k++) out[(size_t)e * Kc + k] = m_mul(M, out[(size_t)(e - 1) * Kc + k], base[k]);
}

/* sum over the pairs/covers of row i of bval[sig] * h[w], lazily reduced */
static inline void accumulate(const ctx_t *C, const mont_t *M, const scratch_t *W, i64 i, int Kc, int kc, u64 *acc)
{
    const u64 pR = M->pR;
    for (i64 e = C->row[i]; e < C->row[i + 1]; e++) {
        const u32 *restrict b = W->bval + (size_t)C->ps[e] * Kc;
        const u32 *restrict hw = W->h + (size_t)C->pw[e] * Kc;
        for (int k = 0; k < kc; k++) {
            u64 t = acc[k] + (u64)b[k] * hw[k];
            acc[k] = t >= pR ? t - pR : t;
        }
    }
}

/* p-adic: sum over the pairs of row i of bval[sig] * h[w], a group at a
 * time. In a group of one signature the h[w] (Montgomery form, < p) are
 * added up in 64 bits, reduced once (redc gives the plain sum mod p) and
 * multiplied by bval[sig] * R (so the product has the same R^2 scaling as
 * the pairwise products). Small groups are done pair by pair. */
/* Groups smaller than this go pair by pair. Measured: the pairwise loop is
 * limited by reading h[w], not by the multiplications, so grouping only pays
 * for large groups (about +10% at n = 2, where groups have 40-80 pairs). */
static int group_min = 32;
void ifk_set_group_min(int g) { group_min = g < 1 ? 1 : g; }
static inline void accumulate_grouped(const ctx_t *C, const mont_t *M, scratch_t *W, i64 i, int Kc, int kc, u64 *acc)
{
    const u64 pR = M->pR;
    u64 *restrict s = W->gsum;
    for (i64 g = C->grow[i]; g < C->grow[i + 1]; g++) {
        i64 a = C->gbeg[g], b = C->gbeg[g + 1];
        const u32 *restrict bv = W->bval + (size_t)C->gsig[g] * Kc;
        if (b - a < group_min) {
            for (i64 e = a; e < b; e++) {
                const u32 *restrict hw = W->h + (size_t)C->pw[e] * Kc;
                for (int k = 0; k < kc; k++) {
                    u64 t = acc[k] + (u64)bv[k] * hw[k];
                    acc[k] = t >= pR ? t - pR : t;
                }
            }
            continue;
        }
        for (int k = 0; k < kc; k++) s[k] = 0;
        for (i64 e = a; e < b; e++) {
            const u32 *restrict hw = W->h + (size_t)C->pw[e] * Kc;
            for (int k = 0; k < kc; k++) s[k] += hw[k];
        }
        for (int k = 0; k < kc; k++) {
            u32 sum = m_redc(M, s[k]);                   /* plain sum mod p   */
            u32 b2 = m_mul(M, bv[k], M->r2);             /* bval * R mod p    */
            u64 t = acc[k] + (u64)b2 * sum;
            acc[k] = t >= pR ? t - pR : t;
        }
    }
}

/* topological: covers of row i, whose lower ends sit in the previous layer's
 * buffer hprev at their slot */
static inline void accumulate_top(const ctx_t *C, const mont_t *M, const scratch_t *W, const u32 *hprev,
                                  i64 i, int Kc, int kc, u64 *acc)
{
    const u64 pR = M->pR;
    for (i64 e = C->row[i]; e < C->row[i + 1]; e++) {
        const u32 *restrict b = W->bval + (size_t)C->ps[e] * Kc;
        const u32 *restrict hw = hprev + (size_t)C->pslot[e] * Kc;
        for (int k = 0; k < kc; k++) {
            u64 t = acc[k] + (u64)b[k] * hw[k];
            acc[k] = t >= pR ? t - pR : t;
        }
    }
}

static void batch_padic(job_t *J, scratch_t *W, i64 k0, int kc)
{
    const ctx_t *C = J->C; const mont_t *M = &J->M;
    int Kc = J->Kc;
    memset(W->badl, 0, kc);
    for (int k = 0; k < kc; k++) { W->X[k] = m_to(M, J->xs[k0 + k]); W->T[k] = m_to(M, J->ts[k0 + k]); }
    if (J->ysign < 0) {
        for (int k = 0; k < kc; k++) W->den[k] = W->X[k];
        batch_inv(M, kc, W->den, W->Y, W->pre, W->badl);
    } else if (J->ysign == 0) {
        for (int k = 0; k < kc; k++) W->Y[k] = M->one;
    } else {
        for (int k = 0; k < kc; k++) W->Y[k] = W->X[k];
    }
    make_bval(J, W, kc);
    powers(M, W->xpow, W->X, J->maxA, Kc, kc);
    powers(M, W->tpow, W->T, J->maxT, Kc, kc);
    const u32 *bhh = W->bval + (size_t)C->sig_hh * Kc;
    for (int k = 0; k < kc; k++) W->tot[k] = bhh[k];
    for (i64 i = 0; i < C->NL; i++) {
        const u32 *b0 = W->bval + (size_t)C->sig_lo[i] * Kc;
        for (int k = 0; k < kc; k++) W->acc[k] = (u64)b0[k] * M->one;
        accumulate_grouped(C, M, W, i, Kc, kc, W->acc);
        int ea = J->amode ? C->XI[i] : 0, eb = J->bmode ? C->S[i] : 1;
        const u32 *xa = W->xpow + (size_t)ea * Kc, *tb = W->tpow + (size_t)eb * Kc;
        for (int k = 0; k < kc; k++) {
            W->gv[k] = m_redc(M, W->acc[k]);
            u32 x = m_mul(M, xa[k], tb[k]);
            W->xv[k] = x;
            W->den[k] = m_sub(M, M->one, x);
        }
        batch_inv(M, kc, W->den, W->dinv, W->pre, W->badl);
        u32 *hv = W->h + (size_t)i * Kc;
        const u32 *bh = W->bval + (size_t)C->sig_hi[i] * Kc;
        for (int k = 0; k < kc; k++) {
            hv[k] = m_mul(M, m_mul(M, W->xv[k], W->dinv[k]), W->gv[k]);
            W->tot[k] = m_add(M, W->tot[k], m_mul(M, bh[k], hv[k]));
        }
    }
    const u32 *tc = W->tpow + (size_t)J->c_out * Kc;
    for (int k = 0; k < kc; k++) W->den[k] = m_sub(M, M->one, tc[k]);
    batch_inv(M, kc, W->den, W->dinv, W->pre, W->badl);
    for (int k = 0; k < kc; k++) {
        J->out[k0 + k] = m_from(M, m_mul(M, W->tot[k], W->dinv[k]));
        J->bad[k0 + k] = W->badl[k];
    }
}

static int top_weights = 1;               /* 0: per-point weights (testing) */
void ifk_set_top_weights(int on) { top_weights = on ? 1 : 0; }

static void batch_top(job_t *J, scratch_t *W, i64 k0, int kc)
{
    const ctx_t *C = J->C; const mont_t *M = &J->M;
    int Kc = J->Kc;
    memset(W->badl, 0, kc);
    for (int k = 0; k < kc; k++) { W->X[k] = m_to(M, J->xs[k0 + k]); W->Y[k] = M->one; }
    make_bval(J, W, kc);
    for (int k = 0; k < kc; k++) W->tot[k] = 0;
    /* the weights 1/(|v| s - xi(v)) depend only on (|v|, xi(v)): invert each
     * distinct pair once for all lanes (one inversion for the whole batch) */
    int shared = C->nw > 0 && top_weights;
    if (shared) {
        size_t nwk = (size_t)C->nw * Kc;
        for (i64 w = 0; w < C->nw; w++) {
            u32 sw = m_to(M, (u64)C->wS[w]), xw = m_to_signed(M, C->wXI[w]);
            u32 *d = W->wden + (size_t)w * Kc;
            for (int k = 0; k < kc; k++) d[k] = m_sub(M, m_mul(M, sw, W->X[k]), xw);
        }
        u32 acc = M->one;
        for (size_t q = 0; q < nwk; q++) {
            int k = (int)(q % Kc);
            if (k >= kc) { W->wpre[q] = 0; continue; }
            W->wpre[q] = acc;
            if (W->wden[q]) acc = m_mul(M, acc, W->wden[q]); else W->badl[k] = 1;
        }
        u32 inv = m_inv(M, acc);
        for (size_t q = nwk; q-- > 0;) {
            int k = (int)(q % Kc);
            if (k >= kc) continue;
            if (W->wden[q]) { W->winv[q] = m_mul(M, inv, W->wpre[q]); inv = m_mul(M, inv, W->wden[q]); }
            else W->winv[q] = 0;
        }
    }
    for (i64 i = 0; i < C->NL; i++) {
        i32 layer = C->S[i];
        u32 *av = W->h + ((size_t)(layer & 1) * C->maxlayer + (size_t)(i - C->lstart[layer])) * Kc;
        const u32 *hprev = W->h + (size_t)((layer - 1) & 1) * C->maxlayer * Kc;
        const u32 *wt;
        if (shared) {
            wt = W->winv + (size_t)C->wid[i] * Kc;
        } else {
            u32 si = m_to(M, (u64)C->S[i]), xi = m_to_signed(M, C->XI[i]);
            for (int k = 0; k < kc; k++) W->den[k] = m_sub(M, m_mul(M, si, W->X[k]), xi);
            batch_inv(M, kc, W->den, W->dinv, W->pre, W->badl);
            wt = W->dinv;
        }
        if (!C->has_up[i]) {
            const u32 *b0 = W->bval + (size_t)C->sig_lo[i] * Kc;
            for (int k = 0; k < kc; k++) av[k] = m_mul(M, wt[k], b0[k]);
        } else {
            for (int k = 0; k < kc; k++) W->acc[k] = 0;
            accumulate_top(C, M, W, hprev, i, Kc, kc, W->acc);
            for (int k = 0; k < kc; k++) av[k] = m_mul(M, wt[k], m_redc(M, W->acc[k]));
        }
        if (!C->has_down[i]) {
            const u32 *bh = W->bval + (size_t)C->sig_hi[i] * Kc;
            for (int k = 0; k < kc; k++) W->tot[k] = m_add(M, W->tot[k], m_mul(M, bh[k], av[k]));
        }
    }
    if (C->NL == 0) {
        const u32 *bhh = W->bval + (size_t)C->sig_hh * Kc;
        for (int k = 0; k < kc; k++) W->tot[k] = bhh[k];
    }
    u32 nm = m_to(M, (u64)C->n * C->m);
    for (int k = 0; k < kc; k++) W->den[k] = m_mul(M, nm, W->X[k]);
    batch_inv(M, kc, W->den, W->dinv, W->pre, W->badl);
    for (int k = 0; k < kc; k++) {
        J->out[k0 + k] = m_from(M, m_mul(M, W->tot[k], W->dinv[k]));
        J->bad[k0 + k] = W->badl[k];
    }
}

static void *worker(void *arg)
{
    job_t *J = arg;
    scratch_t W;
    if (scratch_alloc(&W, J)) { __atomic_store_n(&J->err, IFK_ENOMEM, __ATOMIC_RELAXED); return NULL; }
    for (;;) {
        i64 t = __atomic_fetch_add(&J->next, 1, __ATOMIC_RELAXED);
        if (t >= J->ntask) break;
        i64 k0 = t * J->Kc;
        int kc = (int)(J->K - k0 < J->Kc ? J->K - k0 : J->Kc);
        if (J->C->mode == 0) batch_padic(J, &W, k0, kc); else batch_top(J, &W, k0, kc);
    }
    scratch_free(&W);
    return NULL;
}

/*
 * Evaluate at K points. p-adic: (xs[k], ts[k]) = (X, T) with Y = X^ysign,
 * x_v = X^(amode ? xi(v) : 0) T^(bmode ? |v| : 1), outer 1 - T^c_out.
 * Topological: xs[k] = s (ts unused). bad[k] = 1 where a denominator
 * vanished (the value there is meaningless). Kc lanes per batch (0: auto).
 */
int ifk_eval(void *vp, u32 p, int ysign, int amode, int bmode, int c_out,
             i64 K, const u32 *xs, const u32 *ts, u32 *out, u8 *bad,
             int nthreads, int Kc)
{
    ctx_t *C = vp;
    if (p < 3 || !(p & 1) || p >= (1u << 31) || K < 0 || C->mode == 2) return IFK_EARG;
    if (K == 0) return IFK_OK;
    job_t J;
    memset(&J, 0, sizeof(J));
    J.C = C; mont_init(&J.M, p);
    J.ysign = ysign; J.amode = amode; J.bmode = bmode; J.c_out = c_out;
    if (C->mode == 0) {
        if (amode && C->minxi < 0) return IFK_ENEGXI;
        J.maxA = amode ? C->maxxi : 0;
        J.maxT = bmode ? C->maxsum : 1;
        if (c_out > J.maxT) J.maxT = c_out;
    }
    J.K = K; J.xs = xs; J.ts = ts; J.out = out; J.bad = bad;
    if (nthreads < 1) nthreads = 1;
    if (Kc <= 0) {
        /* 128 lanes measured best with several threads: wider batches make
         * the h table outgrow the caches and the loop memory-bound. */
        i64 budget = (i64)32 << 20;
        i64 per = (C->mode == 1 ? 2 * C->maxlayer * 4 + C->nw * 12 : (C->NL + 1) * 4) + C->nsig * 4;
        i64 kc = budget / (per ? per : 1);
        if (kc > 128) kc = 128;
        i64 share = (K + nthreads - 1) / nthreads;
        if (kc > share) kc = share;
        if (kc < 8) kc = 8;
        kc = (kc + 7) & ~(i64)7;
        Kc = (int)kc;
    }
    J.Kc = Kc;
    J.ntask = (K + Kc - 1) / Kc;
    if (nthreads > J.ntask) nthreads = (int)J.ntask;
    pthread_t *th = malloc(sizeof(pthread_t) * (size_t)nthreads);
    if (!th) return IFK_ENOMEM;
    int started = 0;
    for (int t = 1; t < nthreads; t++) {
        if (pthread_create(&th[t], NULL, worker, &J) == 0) started++;
        else break;
    }
    worker(&J);
    for (int t = 1; t <= started; t++) pthread_join(th[t], NULL);
    free(th);
    return J.err;
}

/* -------------------------------------------- univariate helpers mod p */
static inline u32 pmul(u32 a, u32 b, u32 p) { return (u32)((u64)a * b % p); }
static inline u32 padd(u32 a, u32 b, u32 p) { u32 s = a + b; return s >= p ? s - p : s; }
static inline u32 psub(u32 a, u32 b, u32 p) { return a >= b ? a - b : a + p - b; }
static u32 ppow(u32 a, u64 e, u32 p) { u32 r = 1 % p; while (e) { if (e & 1) r = pmul(r, a, p); a = pmul(a, a, p); e >>= 1; } return r; }
static u32 pinv(u32 a, u32 p) { return ppow(a, p - 2, p); }

/* M = prod (X - x_i), degree K, K+1 coefficients */
static void master(u32 p, i64 K, const u32 *x, u32 *M)
{
    M[0] = 1;
    for (i64 i = 0; i < K; i++) {
        M[i + 1] = M[i];
        for (i64 j = i; j >= 1; j--) M[j] = psub(M[j - 1], pmul(M[j], x[i], p), p);
        M[0] = psub(0, pmul(M[0], x[i], p), p);
    }
}

/* out[k*K + i] = coefficient of X^k in the i-th Lagrange basis polynomial,
 * so coefficients = out . values.  -1 if two nodes coincide. */
int ifk_vander_inv(u32 p, i64 K, const u32 *x, u32 *out)
{
    u32 *M = malloc((K + 1) * sizeof(u32)), *Q = malloc((K + 1) * sizeof(u32));
    if (!M || !Q) { free(M); free(Q); return IFK_ENOMEM; }
    master(p, K, x, M);
    for (i64 i = 0; i < K; i++) {
        Q[K - 1] = M[K];
        for (i64 j = K - 1; j >= 1; j--) Q[j - 1] = padd(M[j], pmul(x[i], Q[j], p), p);
        u32 d = 0;
        for (i64 j = K - 1; j >= 0; j--) d = padd(pmul(d, x[i], p), Q[j], p);
        if (!d) { free(M); free(Q); return -1; }
        u32 di = pinv(d, p);
        for (i64 k = 0; k < K; k++) out[k * K + i] = pmul(Q[k], di, p);
    }
    free(M); free(Q);
    return 0;
}

/* coefficients c[0..K-1] of the polynomial through (x_i, y_i) */
int ifk_interp(u32 p, i64 K, const u32 *x, const u32 *y, u32 *c)
{
    u32 *M = malloc((K + 1) * sizeof(u32)), *Q = malloc((K + 1) * sizeof(u32));
    if (!M || !Q) { free(M); free(Q); return IFK_ENOMEM; }
    master(p, K, x, M);
    for (i64 k = 0; k < K; k++) c[k] = 0;
    for (i64 i = 0; i < K; i++) {
        Q[K - 1] = M[K];
        for (i64 j = K - 1; j >= 1; j--) Q[j - 1] = padd(M[j], pmul(x[i], Q[j], p), p);
        u32 d = 0;
        for (i64 j = K - 1; j >= 0; j--) d = padd(pmul(d, x[i], p), Q[j], p);
        if (!d) { free(M); free(Q); return -1; }
        u32 w = pmul(y[i] % p, pinv(d, p), p);
        for (i64 k = 0; k < K; k++) c[k] = padd(c[k], pmul(w, Q[k], p), p);
    }
    free(M); free(Q);
    return 0;
}

/* C (r x c) = A (r x k) . B (k x c) mod p */
void ifk_matmul(u32 p, i64 r, i64 k, i64 c, const u32 *A, const u32 *B, u32 *Cm)
{
    u64 pR = (u64)p << 32;
    u64 *acc = malloc((size_t)(c ? c : 1) * sizeof(u64));
    if (!acc) return;
    for (i64 i = 0; i < r; i++) {
        for (i64 j = 0; j < c; j++) acc[j] = 0;
        for (i64 l = 0; l < k; l++) {
            u64 a = A[i * k + l];
            if (!a) continue;
            const u32 *restrict b = B + l * c;
            for (i64 j = 0; j < c; j++) { u64 t = acc[j] + a * b[j]; acc[j] = t >= pR ? t - pR : t; }
        }
        for (i64 j = 0; j < c; j++) Cm[i * c + j] = (u32)(acc[j] % p);
    }
    free(acc);
}

static i64 pdeg(const u32 *a, i64 d) { while (d >= 0 && !a[d]) d--; return d; }

/* a := a mod b, q := a div b (q may be NULL); returns deg of remainder */
static i64 pdivmod(u32 p, u32 *a, i64 da, const u32 *b, i64 db, u32 *q, i64 *dq)
{
    u32 li = pinv(b[db], p);
    if (dq) *dq = da - db;
    for (i64 i = da - db; i >= 0; i--) {
        u32 c = pmul(a[i + db], li, p);
        if (q) q[i] = c;
        if (c) for (i64 j = 0; j <= db; j++) a[i + j] = psub(a[i + j], pmul(c, b[j], p), p);
    }
    return pdeg(a, db - 1);
}

/*
 * Maximal-quotient rational reconstruction (Monagan) of the function through
 * (x_i, y_i). num/den must hold K+1 entries each; den is made monic.
 * *maxq is the degree of the largest quotient: the fit is overdetermined by
 * maxq - 1 points, so a large value means the answer is trustworthy.
 */
int ifk_ratrecon(u32 p, i64 K, const u32 *x, const u32 *y, u32 *num, i64 *dn,
                 u32 *den, i64 *dd, i64 *maxq)
{
    size_t sz = (size_t)(K + 2) * sizeof(u32);
    u32 *r0 = calloc(K + 2, 4), *r1 = calloc(K + 2, 4), *t0 = calloc(K + 2, 4),
        *t1 = calloc(K + 2, 4), *q = calloc(K + 2, 4), *tt = calloc(K + 2, 4);
    if (!r0 || !r1 || !t0 || !t1 || !q || !tt) { free(r0); free(r1); free(t0); free(t1); free(q); free(tt); return IFK_ENOMEM; }
    (void)sz;
    master(p, K, x, r0);
    i64 d0 = K;
    if (ifk_interp(p, K, x, y, r1)) { free(r0); free(r1); free(t0); free(t1); free(q); free(tt); return -1; }
    i64 d1 = pdeg(r1, K - 1);
    i64 e0 = -1, e1 = 0;                   /* degrees of t0, t1 */
    t1[0] = 1;
    i64 best = -1;
    memset(num, 0, (K + 1) * 4); memset(den, 0, (K + 1) * 4);
    if (d1 < 0) { *dn = -1; den[0] = 1; *dd = 0; *maxq = K; goto done; }
    *dn = -1; *dd = 0; den[0] = 1;
    while (d1 >= 0) {
        i64 dqq = d0 - d1;
        if (dqq > best) {
            best = dqq;
            memset(num, 0, (K + 1) * 4); memset(den, 0, (K + 1) * 4);
            memcpy(num, r1, (d1 + 1) * 4); *dn = d1;
            memcpy(den, t1, (e1 + 1) * 4); *dd = e1;
        }
        i64 dq;
        memset(q, 0, (K + 2) * 4);
        i64 dr = pdivmod(p, r0, d0, r1, d1, q, &dq);
        /* t2 = t0 - q t1 */
        memset(tt, 0, (K + 2) * 4);
        for (i64 i = 0; i <= e0; i++) tt[i] = t0[i];
        for (i64 i = 0; i <= dq; i++) if (q[i]) for (i64 j = 0; j <= e1; j++) tt[i + j] = psub(tt[i + j], pmul(q[i], t1[j], p), p);
        i64 e2 = pdeg(tt, (dq + e1 > e0 ? dq + e1 : e0));
        /* rotate */
        u32 *tmp = r0; r0 = r1; r1 = tmp; d0 = d1; d1 = dr;
        tmp = t0; t0 = t1; t1 = tt; tt = tmp; e0 = e1; e1 = e2;
    }
    *maxq = best;
    if (*dd >= 0 && den[*dd] != 1) {
        u32 li = pinv(den[*dd], p);
        for (i64 i = 0; i <= *dd; i++) den[i] = pmul(den[i], li, p);
        for (i64 i = 0; i <= *dn; i++) num[i] = pmul(num[i], li, p);
    }
done:
    free(r0); free(r1); free(t0); free(t1); free(q); free(tt);
    return 0;
}

/* Divide a (degree *da) by f (degree df) as often as it goes exactly; a is
 * overwritten by the final quotient. Returns the number of divisions. */
i64 ifk_divcount(u32 p, u32 *a, i64 *da, const u32 *f, i64 df)
{
    if (df < 0) return 0;
    if (df == 0) return 0;
    u32 *w = malloc((size_t)(*da + 1) * 4), *q = malloc((size_t)(*da + 1) * 4);
    if (!w || !q) { free(w); free(q); return -1; }
    i64 cnt = 0;
    while (*da >= df) {
        memcpy(w, a, (size_t)(*da + 1) * 4);
        i64 dq;
        i64 dr = pdivmod(p, w, *da, f, df, q, &dq);
        if (dr >= 0) break;
        memset(a, 0, (size_t)(*da + 1) * 4);
        memcpy(a, q, (size_t)(dq + 1) * 4);
        *da = dq; cnt++;
    }
    free(w); free(q);
    return cnt;
}
