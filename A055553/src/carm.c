// carm.c -- Carmichael number tabulation engine (CPU driver).
//
// Counts / lists all Carmichael numbers n < B = 10^e.
// See ../ref/carm_ref.c for the plain reference version of the same algorithm.
//
// Tree of preproducts P (the k smallest primes of n).  For a node:
//   A  = floor((B-1)/P), L = lambda(P), rs = least R >= 1 with P*R == 1 (mod L)
//   every Carmichael n = P*R < B has R == rs (mod L), R <= A.
//   N  = number of such R;  Kq = number of primes q in (p, sqrt A].
// Node processing
//   sqrt A <= p           : R must be a single prime      -> alpha()
//   N <= max(1, c*Kq)     : scan the progression           -> AP job (Fermat filter + proof)
//   otherwise             : alpha() + q-loop job (children q in (p, sqrt A])
//   P < X0 (tiny P)       : alpha() + children q <= cbrt A + D-Delta method for R = q*r
//
// Everything reported is proven Carmichael by factorisation + Korselt's criterion.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#include "carm_common.h"

// ------------------------------------------------------------------ parameters
static u128 BMAX;             // largest admissible n
static int BEXP;
static double X0 = 0;         // below this, the tiny-P path is used
static double CTHR = 0.1;     // AP-scan when N <= max(1, CTHR*Kq)
static double XSPLIT = 1e5;   // nodes with P < XSPLIT hand their children to the shared queue
static int NTHREADS = 1, SEED = 1;
static const char *PRIMECACHE = NULL; static long SELFTEST = 0;
static const char *GENUNITS = NULL, *UNITFILE = NULL, *IDFILE = NULL, *RESFILE = NULL; static size_t NUNITS_WANT = 100000;
static int VERBOSE = 0;
static const char *OUTFILE = NULL;

static void die(const char *msg) { fprintf(stderr, "FATAL: %s\n", msg); exit(2); }

// ------------------------------------------------------------------ primes
static u32 *primes; static size_t nprimes; static u64 PLIM;
#define PBLK_SHIFT 14
static u32 *pblk; static size_t npblk;

static void make_primes(u64 lim) {
    if (lim > 0xFFFFFFFFull) lim = 0xFFFFFFFFull;
    PLIM = lim;
    u64 sq = (u64)sqrt((double)lim) + 2;
    u8 *small = calloc(sq + 1, 1);
    u32 *base = malloc((sq + 1) * sizeof(u32)); size_t nbase = 0;
    for (u64 i = 2; i <= sq; i++) { if (!small[i]) { base[nbase++] = (u32)i; for (u64 j = i * i; j <= sq; j += i) small[j] = 1; } }
    double est = lim < 100 ? 30 : 1.25506 * (double)lim / log((double)lim) + 16;
    primes = malloc((size_t)est * sizeof(u32));
    if (!primes) die("out of memory for prime table");
    nprimes = 0; primes[nprimes++] = 2;
    const u64 SEG = 1 << 19; // odd numbers per segment
    u8 *seg = malloc(SEG);
    for (u64 lo = 3; lo <= lim; lo += 2 * SEG) {
        memset(seg, 0, SEG);
        u64 hi = lo + 2 * SEG - 2; // last odd number in the segment
        for (size_t b = 1; b < nbase; b++) {
            u64 pr = base[b]; if (pr * pr > hi) break;
            u64 st = pr * pr; if (st < lo) { st = (lo + pr - 1) / pr * pr; if (!(st & 1)) st += pr; }
            for (u64 j = (st - lo) / 2; j < SEG; j += pr) seg[j] = 1;
        }
        for (u64 j = 0; j < SEG; j++) { u64 v = lo + 2 * j; if (v > lim) break; if (!seg[j]) primes[nprimes++] = (u32)v; }
    }
    free(seg); free(small); free(base);
    npblk = (size_t)(lim >> PBLK_SHIFT) + 2;
    pblk = malloc((npblk + 1) * sizeof(u32));
    size_t j = 0;
    for (size_t b = 0; b <= npblk; b++) { u64 v = (u64)b << PBLK_SHIFT; while (j < nprimes && primes[j] < v) j++; pblk[b] = (u32)j; }
}
// index of the first prime > x
static inline size_t pidx_gt(u64 x) {
    if (x >= PLIM) { if (x > PLIM) die("prime table too small"); return nprimes; }
    size_t b = (size_t)(x >> PBLK_SHIFT);
    size_t lo = pblk[b], hi = pblk[b + 1];
    while (lo < hi) { size_t m = (lo + hi) / 2; if (primes[m] <= x) lo = m + 1; else hi = m; }
    return lo;
}

// ------------------------------------------------------------------ number theory
// floor(sqrt(x)), exact.  The double estimate is off by at most a few units; the loops repair it.
static inline u64 isqrt64(u64 x) {
    u64 r = (u64)sqrt((double)x);
    if (r > 0xFFFFFFFFull) r = 0xFFFFFFFFull;
    while (r * r > x) r--;
    while (r < 0xFFFFFFFFull && (r + 1) * (r + 1) <= x) r++;
    return r;
}
static inline u64 isqrt128_slow(u128 x) {
    u64 r = (u64)sqrtl((long double)x);
    while ((u128)r * r > x) r--;
    while ((u128)(r + 1) * (r + 1) <= x) r++;
    return r;
}
// (long double is software-emulated on aarch64 Linux, so the 64-bit case is kept out of it)
static inline u64 isqrt128(u128 x) { return (x >> 64) ? isqrt128_slow(x) : isqrt64((u64)x); }
static inline u64 icbrt128(u128 x) {
    u64 r = (u64)cbrtl((long double)x);
    while ((u128)r * r * r > x) r--;
    while ((u128)(r + 1) * (r + 1) * (r + 1) <= x) r++;
    return r;
}
static u64 powmod64(u64 b, u64 e, u64 m) { // m odd
    u64 ni = inv64(m), one = (0 - m) % m;
    u64 r2 = (u64)((u128)one * one % m);
    u64 x = mont_mul(b % m, r2, m, ni), r = one;
    while (e) { if (e & 1) r = mont_mul(r, x, m, ni); x = mont_mul(x, x, m, ni); e >>= 1; }
    return mont_mul(r, 1, m, ni);
}
static int is_prime64(u64 n) {
    if (n < 2) return 0;
    static const u32 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    if (n < 37 * 37) return 1;
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    u64 ni = inv64(n), one = (0 - n) % n, mone = n - one;
    u64 r2 = (u64)((u128)one * one % n);
    for (int i = 0; i < 12; i++) { // the first 12 primes are a deterministic set of bases below 3.18e23
        u64 a = mont_mul(sp[i], r2, n, ni);
        u64 x = one, bb = a, e = d;
        while (e) { if (e & 1) x = mont_mul(x, bb, n, ni); bb = mont_mul(bb, bb, n, ni); e >>= 1; }
        if (x == one || x == mone) continue;
        int comp = 1;
        for (int j = 1; j < s; j++) { x = mont_mul(x, x, n, ni); if (x == mone) { comp = 0; break; } }
        if (comp) return 0;
    }
    return 1;
}
// Pollard rho (Brent), n odd composite
static u64 rho64(u64 n) {
    u64 ni = inv64(n), one = (0 - n) % n;
    for (u64 c = 1;; c++) {
        u64 cc = c % n;
        u64 y = one + cc; if (y < cc || y >= n) y -= n;
        u64 x = y, q = one, g = 1, ys = y;
        const int M = 128; u64 r = 1;
        do {
            x = y;
            for (u64 i = 0; i < r; i++) { y = mont_mul(y, y, n, ni) + cc; if (y < cc || y >= n) y -= n; }
            u64 k = 0;
            do {
                ys = y;
                for (u64 i = 0; i < (u64)M && i < r - k; i++) {
                    y = mont_mul(y, y, n, ni) + cc; if (y < cc || y >= n) y -= n;
                    q = mont_mul(q, x > y ? x - y : y - x, n, ni);
                }
                g = gcd64(q, n); k += M;
            } while (k < r && g == 1);
            r <<= 1;
        } while (g == 1);
        if (g == n) {
            do { ys = mont_mul(ys, ys, n, ni) + cc; if (ys < cc || ys >= n) ys -= n; g = gcd64(x > ys ? x - ys : ys - x, n); } while (g == 1);
        }
        if (g != n) return g;
    }
}
// complete factorisation (with multiplicity); returns number of prime factors written
static int factor64(u64 n, u64 *f) {
    int nf = 0;
    for (size_t i = 0; i < 54 && i < nprimes; i++) { u32 q = primes[i]; while (n % q == 0) { f[nf++] = q; n /= q; } }
    if (n == 1) return nf;
    u64 stack[64]; int sp = 0; stack[sp++] = n;
    while (sp) {
        u64 m = stack[--sp];
        if (m == 1) continue;
        if (m < 257ull * 257ull || is_prime64(m)) { f[nf++] = m; continue; }
        u64 d = rho64(m);
        stack[sp++] = d; stack[sp++] = m / d;
    }
    return nf;
}

// ------------------------------------------------------------------ per-thread state
typedef struct { u128 n; u8 d; } found_t;
typedef struct { node_t *a; size_t n, cap; } nvec_t;
#define MAXDIG 40
#define MAXK 40
typedef struct {
    found_t *found; size_t nfound, capfound;
    u64 counts[MAXDIG][MAXK];
    nvec_t stack, tmpv;
    // per-frame work lists
    node_t *xn; size_t nxn, capxn;             // expanded nodes of the frame
    u32 *xr; size_t capxr;                     // their prime index ranges [xr[2i], xr[2i+1]) in this frame
    node_t *fn; size_t nfn, capfn;             // AP-scan nodes of the frame
    qjob_t *gj; u32 *gjn; size_t ngj, capgj;   // generic q-jobs (reference kernel) and their node index
    njob_t *nj; size_t nnj, capnj;             // narrow jobs
    wjob_t *wj; size_t nwj, capwj;             // wide jobs
    w64job_t *xj; size_t nxj, capxj;           // wide jobs with P >= 2^32
    fjob_t *fj; u64 *fcnt; size_t nfj, capfj;  // AP jobs and their candidate counts
    qhit_t *qhits; size_t nqh, capqh;          // q-hits; .job = index into xn
    qhit_t *chits; size_t nch, capch;          // (check mode) hits of the reference kernel
    aphit_t *aphits; size_t naph, capaph;      // .job = index into fn
    u64 st_nunits, st_wunits, st_xunits, st_gunits, st_flagged;
    u64 rng; double ws_units[4], ws_jobs[4], ws_apcand, ws_apleaves, ws_hits, ws_exp, ws_alpha;
    struct kbatch_s *kbp;
    // statistics
    double tm_class, tm_ap, tm_q, tm_child;
    u64 st_nodes, st_exp, st_qunits, st_qhits, st_apnodes, st_apcand, st_appass, st_alpha, st_alphacalls, st_dd, st_tiny, st_stage2;
} tls_t;

static void emit(tls_t *t, u128 n, int d) {
    int dig = 0; u128 x = n; while (x) { dig++; x /= 10; }
    t->counts[dig][d]++;
    if (t->nfound == t->capfound) { t->capfound = t->capfound ? 2 * t->capfound : 4096; t->found = realloc(t->found, t->capfound * sizeof(found_t)); }
    t->found[t->nfound].n = n; t->found[t->nfound].d = (u8)d; t->nfound++;
}
static void push_node(nvec_t *v, const node_t *nd) {
    if (v->n == v->cap) { v->cap = v->cap ? 2 * v->cap : 1024; v->a = realloc(v->a, v->cap * sizeof(node_t)); if (!v->a) die("oom"); }
    v->a[v->n++] = *nd;
}

// ------------------------------------------------------------------ shared work queue
static pthread_mutex_t qmu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t qcv = PTHREAD_COND_INITIALIZER;
static nvec_t gqueue; static int nidle = 0; static int alldone = 0;
static void gq_push_many(const node_t *a, size_t n) {
    pthread_mutex_lock(&qmu);
    for (size_t i = 0; i < n; i++) push_node(&gqueue, &a[i]);
    pthread_cond_broadcast(&qcv);
    pthread_mutex_unlock(&qmu);
}
// take up to max nodes (from the end: deepest first); returns 0 when everything is finished
static size_t gq_take(node_t *out, size_t max) {
    pthread_mutex_lock(&qmu);
    for (;;) {
        if (gqueue.n) {
            size_t n = gqueue.n < max ? gqueue.n : max;
            // hand out fewer when the queue is short so that other threads find work too
            if (n > 1 && gqueue.n < (size_t)NTHREADS * 4) n = 1;
            memcpy(out, gqueue.a + gqueue.n - n, n * sizeof(node_t)); gqueue.n -= n;
            pthread_mutex_unlock(&qmu); return n;
        }
        if (alldone) { pthread_mutex_unlock(&qmu); return 0; }
        nidle++;
        if (nidle == NTHREADS) { alldone = 1; pthread_cond_broadcast(&qcv); pthread_mutex_unlock(&qmu); return 0; }
        pthread_cond_wait(&qcv, &qmu);
        nidle--;
    }
}

// ------------------------------------------------------------------ completions
// R = r prime:  r == rs (mod L), p < r <= min(A, P), r-1 | P-1.
static inline void alpha_try(tls_t *t, const node_t *nd, u64 r) {
    if (r <= nd->p) return;
    if ((nd->P - 1) % (u128)(r - 1) != 0) return;
    if (!is_prime64(r)) return;
    emit(t, nd->P * r, nd->k + 1);
}
static void alpha(tls_t *t, const node_t *nd) {
    if (nd->k < 2) return;
    t->st_alphacalls++;
    u128 lim = nd->A < nd->P ? nd->A : nd->P;
    if ((u128)nd->rs > lim) return;
    if (lim >> 64) lim = ~(u64)0; // a prime factor of n is below 2^64 anyway
    u64 lim64 = (u64)lim;
    if (nd->bigL) { t->st_alpha++; alpha_try(t, nd, nd->rs); return; }
    u64 L = nd->L, rs = nd->rs;
    u64 cnt = (lim64 - rs) / L + 1;
    if (cnt <= 64 || (nd->P >> 64)) {
        t->st_alpha += cnt;
        u64 r = rs;
        for (u64 i = 0; i < cnt; i++, r += L) alpha_try(t, nd, r);
        return;
    }
    // many candidates: look for divisors d = r-1 of T = P-1 with d == rs-1 (mod L), from both ends.
    u64 T = (u64)nd->P - 1, c = rs - 1;
    u64 gg = c ? gcd64(c, L) : L;
    if (T % gg) return;
    u64 T2 = T / gg, L2 = L / gg, c2 = c / gg;
    u64 s = isqrt64(T2);
    u64 dmax = (lim64 - 1) / gg;
    u64 top = s < dmax ? s : dmax;
    for (u64 d = c2 ? c2 : L2; d <= top; d += L2) {
        t->st_alpha++;
        if (T2 % d == 0) { u64 r = gg * d + 1; if (r <= lim64 && (r - rs) % L == 0) alpha_try(t, nd, r); }
        if (d > top - L2) break; // overflow guard
    }
    u64 emax = T2 / (s + 1);
    if (emax >= 1) {
        u64 e0;
        if (L2 == 1) e0 = 1;
        else { u64 ci = invmod64(c2 % L2, L2); if (!ci) die("alpha: unexpected gcd"); e0 = (u64)((u128)(T2 % L2) * ci % L2); if (e0 == 0) e0 = L2; }
        for (u64 e = e0; e <= emax; e += L2) {
            t->st_alpha++;
            if (T2 % e == 0) {
                u64 d = T2 / e;
                if (d <= dmax) { u64 r = gg * d + 1; if (r >= rs && (r - rs) % L == 0) alpha_try(t, nd, r); }
            }
            if (e > emax - L2) break;
        }
    }
}

// Full proof for n = P*R (R < 2^64): R squarefree, all primes > p, Korselt for the primes of R.
static void verify_emit(tls_t *t, u128 P, u64 R, u32 p, int k) {
    u64 f[64]; int nf = factor64(R, f);
    u128 n = P * R;
    for (int i = 0; i < nf; i++) {
        if (f[i] <= p) return;
        for (int j = 0; j < i; j++) if (f[j] == f[i]) return;
        if ((n - 1) % (u128)(f[i] - 1) != 0) return;
    }
    emit(t, n, k + nf);
}

// ------------------------------------------------------------------ CPU kernels
static void qhit_push(qhit_t **v, size_t *n, size_t *cap, u32 node, u32 qidx, u64 R) {
    if (*n == *cap) { *cap = *cap ? 2 * *cap : 4096; *v = realloc(*v, *cap * sizeof(qhit_t)); if (!*v) die("oom"); }
    (*v)[*n].job = node; (*v)[*n].qidx = qidx; (*v)[*n].R = R; (*n)++;
}
// smallest j >= 0 with u*j == v (mod m); returns 1 and sets *j0 if j <= J
static inline int solve_lin(u64 u, u64 v, u64 m, u64 J, u64 *j0) {
    if (v == 0) { *j0 = 0; return 1; }
    if (J == 0 || u == 0) return 0;
    i64 t0 = 0, t1 = 1; u64 r0 = m, r1 = u;
    while (r1) { u64 qq = r0 / r1; u64 r2 = r0 - qq * r1; i64 t2 = t0 - (i64)qq * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    u64 g = r0;
    if (v % g) return 0;
    u64 mg = m / g; i64 x = t0 % (i64)mg; if (x < 0) x += (i64)mg;
    u64 j = (u64)((u128)(v / g) * (u64)x % mg);
    *j0 = j; return j <= J;
}
// second stage of the reference kernel: b is the least residue of rs/q mod L (b*q <= A)
static inline int generic_stage2(u128 P, u64 A, u64 L, u64 b, u32 q, u64 *Rout) {
    u64 Rmax = A / q;
    u64 J = (Rmax - b) / L;
    u64 m = q - 1;
    u64 Pm = (u64)(P % m), Lm = L % m, bm = b % m;
    u64 c0 = Pm * bm % m, u = Pm * Lm % m;
    u64 v = c0 <= 1 ? (1 - c0) % m : m + 1 - c0;
    u64 j0;
    if (!solve_lin(u, v, m, J, &j0)) return 0;
    *Rout = b + j0 * L; return 1;
}
// one prime, no batching (used to finish flagged hits)
static int generic_one(const node_t *nd, u32 q, u64 *Rout) {
    u64 L = nd->L, A = (u64)nd->A;
    u64 qi = invmod64(q % L, L); if (!qi && L > 1) die("generic_one: gcd");
    u64 b = L > 1 ? (u64)((u128)(nd->rs % L) * qi % L) : 0;
    if (b == 0) b = L;
    if ((u128)b * q > A) return 0;
    return generic_stage2(nd->P, A, L, b, q, Rout);
}
// REFERENCE q-loop (any L < 2^64): Montgomery batch inversion mod the odd part of L.
#define QCH 128
static void qloop_generic(const qjob_t *jobs, const u32 *jnode, size_t nj, qhit_t **hv, size_t *hn, size_t *hc, u64 *stage2) {
    for (size_t ji = 0; ji < nj; ji++) {
        const qjob_t *jb = &jobs[ji];
        const u64 L = jb->L, A = jb->A, rs = jb->rs;
        const u128 P = ((u128)jb->Phi << 64) | jb->Plo;
        const int e2 = __builtin_ctzll(L);
        const u64 Lo = L >> e2, mask2 = ((u64)1 << e2) - 1;
        u64 ni = 0, R1 = 0, R2 = 0, rs_adj = 0;
        if (Lo > 1) { ni = inv64(Lo); R1 = (0 - Lo) % Lo; R2 = (u64)((u128)R1 * R1 % Lo); rs_adj = mont_mul(rs % Lo, 1, Lo, ni); }
        const u64 Loinv2 = inv64(Lo);
        u64 c[QCH];
        for (u32 i0 = jb->i0; i0 < jb->i1; i0 += QCH) {
            u32 n = jb->i1 - i0 < QCH ? jb->i1 - i0 : QCH;
            u64 inv = 0;
            if (Lo > 1) {
                u64 acc = R1;
                for (u32 i = 0; i < n; i++) { acc = mont_mul(acc, primes[i0 + i], Lo, ni); c[i] = acc; }
                u64 tin = invmod64(c[n - 1], Lo);
                if (!tin) die("qloop: non-invertible product");
                inv = mont_mul(mont_mul(tin, R2, Lo, ni), R2, Lo, ni);
            }
            for (u32 ii = n; ii-- > 0;) {
                u64 q = primes[i0 + ii];
                u64 bo = 0;
                if (Lo > 1) {
                    u64 prev = ii ? c[ii - 1] : R1;
                    u64 invi = mont_mul(inv, prev, Lo, ni);
                    inv = mont_mul(inv, q, Lo, ni);
                    bo = mont_mul(invi, rs_adj, Lo, ni);
                    if ((u128)bo * q > A) continue;
                }
                u64 b2 = (rs * inv64(q)) & mask2;
                u64 b = bo + Lo * (((b2 - bo) * Loinv2) & mask2);
                if ((u128)b * q > A) continue;
                if (stage2) (*stage2)++;
                u64 R;
                if (generic_stage2(P, A, L, b, (u32)q, &R)) qhit_push(hv, hn, hc, jnode[ji], i0 + ii, R);
            }
        }
    }
}

// ---- kernel batch: the unit of work handed to a backend (CPU twins here, CUDA in gpu_backend.cu)
#include "kbatch.h"

static void kbatch_run_cpu(kbatch_t *b) {
    qhit_t tmp[KCH]; u32 nt;
    b->nnh = b->nwh = b->nxh = b->nfh = 0;
    for (size_t j = 0; j < b->nnj; j++) {
        const njob_t *jb = &b->nj[j];
        for (u32 ib = jb->i0; ib < jb->i1; ib += KCH) {
            u32 n = jb->i1 - ib < KCH ? jb->i1 - ib : KCH; nt = 0;
            kn_chunk(primes, jb, (u32)j, ib, n, tmp, &nt, KCH);
            for (u32 i = 0; i < nt; i++) { if (b->nnh == b->capnh) { b->capnh = b->capnh ? 2 * b->capnh : 4096; b->nh = realloc(b->nh, b->capnh * sizeof(qhit_t)); } b->nh[b->nnh++] = tmp[i]; }
        }
    }
    for (size_t j = 0; j < b->nwj; j++) {
        const wjob_t *jb = &b->wj[j];
        for (u32 ib = jb->i0; ib < jb->i1; ib += KCH) {
            u32 n = jb->i1 - ib < KCH ? jb->i1 - ib : KCH; nt = 0;
            kw_chunk(primes, jb, (u32)j, ib, n, tmp, &nt, KCH);
            for (u32 i = 0; i < nt; i++) { if (b->nwh == b->capwh) { b->capwh = b->capwh ? 2 * b->capwh : 4096; b->wh = realloc(b->wh, b->capwh * sizeof(qhit_t)); } b->wh[b->nwh++] = tmp[i]; }
        }
    }
    for (size_t j = 0; j < b->nxj; j++) {
        const w64job_t *jb = &b->xj[j];
        for (u32 ib = jb->i0; ib < jb->i1; ib += KCH) {
            u32 n = jb->i1 - ib < KCH ? jb->i1 - ib : KCH; nt = 0;
            kw64_chunk(primes, jb, (u32)j, ib, n, tmp, &nt, KCH);
            for (u32 i = 0; i < nt; i++) { if (b->nxh == b->capxh) { b->capxh = b->capxh ? 2 * b->capxh : 4096; b->xh = realloc(b->xh, b->capxh * sizeof(qhit_t)); } b->xh[b->nxh++] = tmp[i]; }
        }
    }
    for (size_t j = 0; j < b->nfj; j++) {
        for (u64 i = 0; i < b->fcnt[j]; i++) {
            u64 R;
            if (kf_test(&b->fj[j], i, &R)) { if (b->nfh == b->capfh) { b->capfh = b->capfh ? 2 * b->capfh : 1024; b->fh = realloc(b->fh, b->capfh * sizeof(aphit_t)); } b->fh[b->nfh].job = (u32)j; b->fh[b->nfh].pad = 0; b->fh[b->nfh].R = R; b->nfh++; }
        }
    }
}
static int USEGPU = 0, MAXDEV = 0;
static u64 GPU_MIN_UNITS = 200000;

// ------------------------------------------------------------------ tiny-P path
static u32 *spf; static u64 spf_lim;
static int factor_small(u64 x, u64 *pr, int *ex) {
    int nf = 0;
    while (x > 1) { u64 f = spf[x]; int e = 0; while (x % f == 0) { x /= f; e++; } pr[nf] = f; ex[nf++] = e; }
    return nf;
}
// D-Delta method: all primes q in (qlo, qhi], r > q with P*q*r <= BMAX Carmichael.
// Uses (q-1) | (P-1)(P+D) where D = (Pq-1)/(r-1), 2 <= D < P.
static void ddelta(tls_t *t, const node_t *nd, u64 qlo, u64 qhi) {
    u64 P = (u64)nd->P; u128 A = nd->A;
    u64 pr1[16]; int ex1[16]; int nf1 = factor_small(P - 1, pr1, ex1);
    for (u64 D = 2; D < P; D++) {
        if (gcd64(D, P) != 1) continue;
        t->st_dd++;
        u64 pr[32]; int ex[32]; int nf = nf1;
        memcpy(pr, pr1, sizeof(u64) * nf1); memcpy(ex, ex1, sizeof(int) * nf1);
        u64 pr2[16]; int ex2[16]; int nf2 = factor_small(P + D, pr2, ex2);
        for (int i = 0; i < nf2; i++) {
            int j; for (j = 0; j < nf1; j++) if (pr[j] == pr2[i]) { ex[j] += ex2[i]; break; }
            if (j == nf1) { pr[nf] = pr2[i]; ex[nf++] = ex2[i]; }
        }
        int e[32]; memset(e, 0, sizeof e);
        u128 dv = 1;
        for (;;) {
            if (dv >= qlo && dv < qhi) {
                u64 q = (u64)dv + 1;
                u128 Pq1 = (u128)P * q - 1;
                if (Pq1 % D == 0) {
                    u128 r = Pq1 / D + 1;
                    if (r > q && r <= A / q && !(r >> 64) && is_prime64(q) && is_prime64((u64)r)) {
                        u128 n = (u128)P * q * r;
                        if ((n - 1) % nd->L == 0 && (n - 1) % (q - 1) == 0 && (n - 1) % (r - 1) == 0) emit(t, n, nd->k + 2);
                    }
                }
            }
            int i = 0;
            for (; i < nf; i++) {
                if (e[i] < ex[i] && dv * pr[i] < qhi) { e[i]++; dv *= pr[i]; break; }
                while (e[i] > 0) { dv /= pr[i]; e[i]--; }
            }
            if (i == nf) break;
        }
    }
}
static u128 mulmod128(u128 a, u128 b, u128 m) {
    a %= m; b %= m;
    if (m <= ((u128)1 << 64)) return a * b % m;
    u128 r = 0;
    while (b) { if (b & 1) { r += a; if (r >= m) r -= m; } a += a; if (a >= m) a -= m; b >>= 1; }
    return r;
}
static u128 invmod128(u128 a, u128 m) {
    i128 t0 = 0, t1 = 1; u128 r0 = m, r1 = a % m;
    while (r1) { u128 q = r0 / r1; u128 r2 = r0 - q * r1; i128 t2 = t0 - (i128)q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    if (r0 != 1) return 0;
    if (t0 < 0) t0 += (i128)m;
    return (u128)t0;
}

// ------------------------------------------------------------------ engine
static int CHECK = 0, GENERIC_ONLY = 0;
// sampling mode (statistics / job dumps only; the counts are meaningless then)
static double SAMPLE_C = 0, SAMPLE_R0 = 300;
static const char *DUMP = NULL; static double DUMPMAX = 4e9;
static pthread_mutex_t dmu = PTHREAD_MUTEX_INITIALIZER;
static FILE *dfile[4]; static double dunits[4];
static size_t FRAME = 2048;
static double now(void);
static void process_child(tls_t *t, const node_t *ch, nvec_t *out);
#define GROW(ptr, n, cap, type) do { if ((n) == (cap)) { (cap) = (cap) ? 2 * (cap) : 256; (ptr) = realloc((ptr), (cap) * sizeof(type)); if (!(ptr)) die("oom"); } } while (0)

static inline double trnd(tls_t *t) { t->rng ^= t->rng << 13; t->rng ^= t->rng >> 7; t->rng ^= t->rng << 17; return (t->rng >> 11) * (1.0 / 9007199254740992.0); }
// scale lam so that sum_i min(1, lam * q_i^-0.7) = C  (q values supplied through a callback-free array of weights)
static double sample_lambda(const double *wq, size_t n, double C) {
    if ((double)n <= C) return 1e300;
    double S = 0; for (size_t i = 0; i < n; i++) S += wq[i];
    double lam = C / S;
    for (int it = 0; it < 8; it++) {
        double full = 0, rest = 0;
        for (size_t i = 0; i < n; i++) { if (lam * wq[i] >= 1) full += 1; else rest += wq[i]; }
        if (rest <= 0 || C <= full) break;
        double l2 = (C - full) / rest;
        if (fabs(l2 - lam) < 1e-9 * lam) break;
        lam = l2;
    }
    return lam;
}
static inline void child_primes(node_t *ch, const node_t *nd, u32 q) {
    if (!(ch->P >> 64)) { for (int i = 0; i < nd->k; i++) ch->pr[i] = nd->pr[i]; ch->pr[nd->k] = q; }
}
// child of nd by the prime q = primes[qidx] whose smallest completion is R (R <= A/q)
static inline void make_child(tls_t *t, const node_t *nd, u32 qidx, u64 R, nvec_t *out, float wt) {
    u32 q = primes[qidx]; u64 m = q - 1;
    u64 g = gcd64(nd->L % m, m);
    u128 L2 = (u128)(nd->L / g) * m;
    node_t ch;
    ch.P = nd->P * q; ch.A = nd->A / q;
    ch.bigL = (L2 >> 64) != 0; ch.L = ch.bigL ? 0 : (u64)L2;
    ch.rs = R; ch.p = q; ch.pidx = qidx; ch.k = nd->k + 1; ch.w = wt; ch.mode = 0; ch.ua = ch.ub = 0;
    child_primes(&ch, nd, q);
    process_child(t, &ch, out);
}
// children whose only possible completion is a single prime are finished on the spot
static void process_child(tls_t *t, const node_t *ch, nvec_t *out) {
    t->st_nodes++;
    u64 sqA = isqrt128(ch->A);
    if (sqA <= ch->p) { alpha(t, ch); return; }
    push_node(out, ch);
}

// ---- tiny P (P < X0): generic 128-bit child construction for q <= cbrt A, D-Delta for the rest
// child of the tiny node nd by the prime with index i; returns 0 if there is no such child
static int tiny_child(const node_t *nd, size_t i, node_t *ch) {
    u32 q = primes[i]; u64 m = q - 1;
    if (gcd64((u64)(nd->P % m), m) != 1) return 0;
    u64 g = gcd64(nd->L % m, m);
    u128 L2 = (u128)(nd->L / g) * m;
    u128 rs2 = invmod128(mulmod128(nd->P, q, L2), L2);
    if (!rs2) die("tiny_child: non-invertible");
    ch->P = nd->P * q; ch->A = nd->A / q;
    if (rs2 > ch->A) return 0;
    ch->bigL = (L2 >> 64) != 0; ch->L = ch->bigL ? 0 : (u64)L2;
    ch->rs = (u64)rs2; ch->p = q; ch->pidx = (u32)i; ch->k = nd->k + 1; ch->w = nd->w; ch->mode = 0; ch->ua = ch->ub = 0;
    child_primes(ch, nd, q);
    return 1;
}
// own completions of a tiny node: R = r (alpha) and R = q*r with q > cbrt A (D-Delta)
static void tiny_self(tls_t *t, const node_t *nd) {
    alpha(t, nd);
    u64 sqA = isqrt128(nd->A), cbA = icbrt128(nd->A);
    u64 qlo = cbA > nd->p ? cbA : nd->p;
    if (sqA > qlo) ddelta(t, nd, qlo, sqA);
}
// index range of the children q <= cbrt A of a tiny node
static void tiny_range(const node_t *nd, size_t *i0, size_t *ic) {
    u64 cbA = icbrt128(nd->A);
    *i0 = (size_t)nd->pidx + 1;
    *ic = cbA > nd->p ? pidx_gt(cbA) : *i0;
}
// children with prime index in [a, b); with skip_tiny, children that are themselves tiny (P*q < X0) are left out
static void tiny_children(tls_t *t, const node_t *nd, size_t a, size_t b, int skip_tiny, nvec_t *out) {
    for (size_t i = a; i < b; i++) {
        if (skip_tiny && (double)nd->P * (double)primes[i] < X0) continue;
        node_t ch;
        if (!tiny_child(nd, i, &ch)) continue;
        if (SAMPLE_C > 0) push_node(&t->tmpv, &ch); else process_child(t, &ch, out);
    }
}
static void tiny_expand(tls_t *t, const node_t *nd, nvec_t *out) {
    t->st_tiny++;
    size_t i0, ic; tiny_range(nd, &i0, &ic);
    if (SAMPLE_C > 0) {
        alpha(t, nd);
        tiny_children(t, nd, i0, ic, 0, out);
        size_t H = t->tmpv.n;
        double *wq = malloc((H + 1) * sizeof(double));
        for (size_t i = 0; i < H; i++) wq[i] = pow((double)t->tmpv.a[i].p, -0.7);
        double lam = sample_lambda(wq, H, SAMPLE_C);
        t->ws_hits += nd->w * (double)H;
        for (size_t i = 0; i < H; i++) { double rho = lam * wq[i]; if (rho >= 1 || trnd(t) < rho) { if (rho > 1) rho = 1; t->tmpv.a[i].w = (float)(nd->w / rho); process_child(t, &t->tmpv.a[i], out); } }
        free(wq);
        t->tmpv.n = 0;
        return; // (D-Delta results are not needed for statistics)
    }
    tiny_self(t, nd);
    tiny_children(t, nd, i0, ic, 0, out);
}

static void add_generic(tls_t *t, const node_t *nd, u32 xi, size_t a, size_t b) {
    if (a >= b) return;
    if (t->ngj == t->capgj) { t->capgj = t->capgj ? 2 * t->capgj : 256; t->gj = realloc(t->gj, t->capgj * sizeof(qjob_t)); t->gjn = realloc(t->gjn, t->capgj * sizeof(u32)); if (!t->gj || !t->gjn) die("oom"); }
    qjob_t *j = &t->gj[t->ngj]; t->gjn[t->ngj++] = xi;
    j->Plo = (u64)nd->P; j->Phi = (u64)(nd->P >> 64); j->A = (u64)nd->A; j->L = nd->L; j->rs = nd->rs; j->i0 = (u32)a; j->i1 = (u32)b;
}
static void add_narrow(tls_t *t, const node_t *nd, u32 xi, size_t a, size_t b) {
    if (a >= b) return;
    GROW(t->nj, t->nnj, t->capnj, njob_t);
    njob_t *j = &t->nj[t->nnj++];
    u32 L = (u32)nd->L; int e2 = __builtin_ctz(L); u32 Lo = L >> e2;
    j->Plo = (u64)nd->P; j->Phi = (u64)(nd->P >> 64); j->A = (u64)nd->A;
    j->L = L; j->rs = (u32)nd->rs; j->Lo = Lo; j->e2 = (u32)e2;
    j->ni = k_inv32(Lo);
    j->R1 = Lo > 1 ? (u32)(0x100000000ull % Lo) : 0;
    j->R2 = Lo > 1 ? (u32)((u64)j->R1 * j->R1 % Lo) : 0;
    j->rs_adj = Lo > 1 ? k_mont32(j->rs % Lo, 1, Lo, j->ni) : 0;
    j->i0 = (u32)a; j->i1 = (u32)b; j->node = xi; j->pad = 0;
    t->st_nunits += b - a;
}
static void add_wide(tls_t *t, const node_t *nd, u32 xi, size_t a, size_t b) {
    if (a >= b) return;
    GROW(t->wj, t->nwj, t->capwj, wjob_t);
    wjob_t *j = &t->wj[t->nwj++];
    u32 P = (u32)nd->P;
    j->A = (u64)nd->A; j->Pinv64 = inv64(P); j->muL = ~(u64)0 / nd->L;
    j->P = P; j->ni = k_inv32(P); j->R1 = (u32)(0x100000000ull % P); j->R2 = (u32)((u64)j->R1 * j->R1 % P); j->Rinv = k_mont32(1, 1, P, j->ni);
    j->L = (u32)nd->L; j->rs = (u32)nd->rs; j->i0 = (u32)a; j->i1 = (u32)b; j->node = xi; j->k = nd->k;
    for (int i = 0; i < 9; i++) j->pr[i] = i < nd->k ? nd->pr[i] : 0;
    t->st_wunits += b - a;
}
static void add_wide64(tls_t *t, const node_t *nd, u32 xi, size_t a, size_t b) {
    if (a >= b) return;
    GROW(t->xj, t->nxj, t->capxj, w64job_t);
    w64job_t *j = &t->xj[t->nxj++];
    u64 P = (u64)nd->P;
    j->A = (u64)nd->A; j->P = P; j->ni = inv64(P); j->R1 = (0 - P) % P; j->R2 = (u64)((u128)j->R1 * j->R1 % P); j->Rinv = k_mont64(1, 1, P, j->ni);
    j->muL = ~(u64)0 / nd->L;
    j->L = (u32)nd->L; j->rs = (u32)nd->rs; j->i0 = (u32)a; j->i1 = (u32)b; j->node = xi; j->k = nd->k; j->pad = 0;
    for (int i = 0; i < 15; i++) j->pr[i] = i < nd->k ? nd->pr[i] : 0;
    t->st_xunits += b - a;
}
static int cmp_qhit(const void *a, const void *b) {
    const qhit_t *x = a, *y = b;
    if (x->job != y->job) return x->job < y->job ? -1 : 1;
    if (x->qidx != y->qidx) return x->qidx < y->qidx ? -1 : 1;
    return x->R < y->R ? -1 : x->R > y->R;
}
// full proof for n = P*R; returns the number of prime factors of R, or 0
static int verify_R(u128 P, u64 R, u32 p) {
    u64 f[64]; int nf = factor64(R, f);
    u128 n = P * R;
    for (int i = 0; i < nf; i++) {
        if (f[i] <= p) return 0;
        for (int j = 0; j < i; j++) if (f[j] == f[i]) return 0;
        if ((n - 1) % (u128)(f[i] - 1) != 0) return 0;
    }
    return nf;
}

static u64 UNITCAP = (u64)1 << 28, HITCAP = (u64)1 << 21;
static size_t UNITCHUNK = (size_t)1 << 27; // at most this many primes of one node per frame (bounds the hit lists)
static size_t NODECHUNK = (size_t)1 << 20; // at most this many sure-hit primes of one node per frame (bounds memory)
static size_t run_frame(tls_t *t, node_t *fr, size_t nfr, nvec_t *out, nvec_t *gout) {
    double ta = now();
    t->nxn = t->nfn = t->ngj = t->nnj = t->nwj = t->nxj = t->nfj = 0; t->nqh = t->nch = t->naph = 0;
    u64 units = 0, ehits = 0; size_t nused = nfr;
    for (size_t i = 0; i < nfr; i++) {
        if (i && (units >= UNITCAP || ehits >= HITCAP)) { nused = i; break; }
        const node_t *nd = &fr[i];
        if (nd->mode == 1) { t->st_tiny++; tiny_self(t, nd); continue; }
        if (nd->mode == 2) { tiny_children(t, nd, nd->ua, nd->ub, 1, out); units += (nd->ub - nd->ua) * 64; continue; }
        u64 sqA = isqrt128(nd->A);
        if (sqA <= nd->p) { alpha(t, nd); continue; }
        if ((double)nd->P < X0) { tiny_expand(t, nd, (double)nd->P < XSPLIT ? gout : out); continue; }
        // mode 3: continuation of a node that is being expanded piecewise; its primes start at index ua
        const int cont = nd->mode == 3;
        size_t i0 = cont ? (size_t)nd->ua : (size_t)nd->pidx + 1, i1 = pidx_gt(sqA);
        size_t Kq = i1 > i0 ? i1 - i0 : 0;
        if (Kq == 0) { if (!cont) alpha(t, nd); continue; }
        u64 A = (u64)nd->A;
        u64 N = nd->bigL ? 1 : (A - nd->rs) / nd->L + 1;
        double thr = CTHR * (double)Kq; if (thr < 1) thr = 1;
        if (!cont && (double)N <= thr) {
            GROW(t->fn, t->nfn, t->capfn, node_t);
            if (t->nfj == t->capfj) { t->capfj = t->capfj ? 2 * t->capfj : 256; t->fj = realloc(t->fj, t->capfj * sizeof(fjob_t)); t->fcnt = realloc(t->fcnt, t->capfj * sizeof(u64)); if (!t->fj || !t->fcnt) die("oom"); }
            fjob_t *j = &t->fj[t->nfj]; t->fcnt[t->nfj++] = N;
            j->Plo = (u64)nd->P; j->Phi = (u64)(nd->P >> 64); j->A = A; j->L = nd->bigL ? 0 : nd->L; j->rs = nd->rs; j->p = nd->p; j->node = (u32)t->nfn;
            t->fn[t->nfn++] = *nd;
            t->st_apnodes++; t->st_apcand += N; units += 8 * N;
            t->ws_apleaves += nd->w; t->ws_apcand += nd->w * (double)N; t->ws_units[3] += nd->w * (double)N; t->ws_jobs[3] += nd->w;
        } else {
            if (!cont) alpha(t, nd);
            // Primes q <= sqrt(A/L) almost surely give a child.  Take at most NODECHUNK of them now and
            // leave the rest of the node on the stack (underneath the children produced by this piece).
            size_t ie = i1;
            {
                u64 qc = isqrt64(A / nd->L);
                size_t ic = qc <= nd->p ? i0 : qc >= sqA ? i1 : pidx_gt(qc);
                if (ic > i0 && ic - i0 > NODECHUNK) ie = i0 + NODECHUNK;
                if (ie - i0 > UNITCHUNK) ie = i0 + UNITCHUNK;
                if (ic > i0) ehits += (ie < ic ? ie : ic) - i0;
            }
            if (ie < i1) { node_t rest = *nd; rest.mode = 3; rest.ua = (u32)ie; push_node(out, &rest); }
            GROW(t->xn, t->nxn, t->capxn, node_t);
            if (t->nxn == t->capxr) { t->capxr = t->capxr ? 2 * t->capxr : 256; t->xr = realloc(t->xr, 2 * t->capxr * sizeof(u32)); if (!t->xr) die("oom"); }
            u32 xi = (u32)t->nxn; t->xr[2 * xi] = (u32)i0; t->xr[2 * xi + 1] = (u32)ie; t->xn[t->nxn++] = *nd;
            // q >= qN  =>  (L+1)*q > A, i.e. at most one candidate R' per prime ("narrow")
            u64 qN = A / (nd->L + 1) + 1;
            size_t iN = qN - 1 >= PLIM ? ie : pidx_gt(qN - 1);
            if (iN < i0) iN = i0;
            if (iN > ie) iN = ie;
            if (GENERIC_ONLY) add_generic(t, nd, xi, i0, ie);
            else {
                if (!(nd->P >> 32)) add_wide(t, nd, xi, i0, iN);
                else if (!(nd->P >> 64) && !(nd->L >> 32)) add_wide64(t, nd, xi, i0, iN);
                else add_generic(t, nd, xi, i0, iN);
                if (!(nd->L >> 32)) add_narrow(t, nd, xi, iN, ie); else add_generic(t, nd, xi, iN, ie);
            }
            if (!cont) { t->st_exp++; t->ws_exp += nd->w; }
            t->st_qunits += ie - i0; units += ie - i0;
            if (SAMPLE_C > 0) {
                double wide = (double)(iN - i0), nar = (double)(ie - iN);
                int wk = !(nd->P >> 32) ? 1 : 2;
                t->ws_units[0] += nd->w * nar; if (nar > 0) t->ws_jobs[0] += nd->w;
                t->ws_units[wk] += nd->w * wide; if (wide > 0) t->ws_jobs[wk] += nd->w;
            }
        }
    }
    if (DUMP) {
        pthread_mutex_lock(&dmu);
        for (size_t j = 0; j < t->nnj && dunits[0] < DUMPMAX; j++) { float w = t->xn[t->nj[j].node].w; fwrite(&w, 4, 1, dfile[0]); fwrite(&t->nj[j], sizeof(njob_t), 1, dfile[0]); dunits[0] += t->nj[j].i1 - t->nj[j].i0; }
        for (size_t j = 0; j < t->nwj && dunits[1] < DUMPMAX; j++) { float w = t->xn[t->wj[j].node].w; fwrite(&w, 4, 1, dfile[1]); fwrite(&t->wj[j], sizeof(wjob_t), 1, dfile[1]); dunits[1] += t->wj[j].i1 - t->wj[j].i0; }
        for (size_t j = 0; j < t->nxj && dunits[2] < DUMPMAX; j++) { float w = t->xn[t->xj[j].node].w; fwrite(&w, 4, 1, dfile[2]); fwrite(&t->xj[j], sizeof(w64job_t), 1, dfile[2]); dunits[2] += t->xj[j].i1 - t->xj[j].i0; }
        for (size_t j = 0; j < t->nfj && dunits[3] < DUMPMAX; j++) { float w = t->fn[t->fj[j].node].w; fwrite(&w, 4, 1, dfile[3]); fwrite(&t->fcnt[j], 8, 1, dfile[3]); fwrite(&t->fj[j], sizeof(fjob_t), 1, dfile[3]); dunits[3] += (double)t->fcnt[j]; }
        pthread_mutex_unlock(&dmu);
    }
    double tb = now(); t->tm_class += tb - ta;
    // ---- kernels
    if (!t->kbp) t->kbp = calloc(1, sizeof(kbatch_t));
    kbatch_t *b = t->kbp;
    b->nj = t->nj; b->nnj = t->nnj; b->wj = t->wj; b->nwj = t->nwj; b->xj = t->xj; b->nxj = t->nxj; b->fj = t->fj; b->fcnt = t->fcnt; b->nfj = t->nfj;
    b->nnh = b->nwh = b->nxh = b->nfh = 0;
    int ongpu = 0;
#ifdef USE_GPU
    if (USEGPU && units >= GPU_MIN_UNITS) ongpu = gpu_backend_run(b, units);
#endif
    if (!ongpu) kbatch_run_cpu(b);
    for (size_t j = 0; j < t->ngj; j++) t->st_gunits += t->gj[j].i1 - t->gj[j].i0;
    qloop_generic(t->gj, t->gjn, t->ngj, &t->qhits, &t->nqh, &t->capqh, &t->st_stage2);
    for (size_t h = 0; h < b->nnh; h++) {
        u32 job = b->nh[h].job & ~HIT_FLAG, xi = t->nj[job].node;
        if (b->nh[h].job & HIT_FLAG) { u64 R; t->st_flagged++; if (generic_one(&t->xn[xi], primes[b->nh[h].qidx], &R)) qhit_push(&t->qhits, &t->nqh, &t->capqh, xi, b->nh[h].qidx, R); }
        else qhit_push(&t->qhits, &t->nqh, &t->capqh, xi, b->nh[h].qidx, b->nh[h].R);
    }
    for (size_t h = 0; h < b->nwh; h++) qhit_push(&t->qhits, &t->nqh, &t->capqh, t->wj[b->wh[h].job].node, b->wh[h].qidx, b->wh[h].R);
    for (size_t h = 0; h < b->nxh; h++) qhit_push(&t->qhits, &t->nqh, &t->capqh, t->xj[b->xh[h].job].node, b->xh[h].qidx, b->xh[h].R);
    double tc = now(); t->tm_q += tc - tb;
    // ---- AP survivors: full proof
    t->st_appass += b->nfh;
    for (size_t h = 0; h < b->nfh; h++) { const node_t *nd = &t->fn[t->fj[b->fh[h].job].node]; verify_emit(t, nd->P, b->fh[h].R, nd->p, nd->k); }
    if (CHECK) {
        // (1) q-hits must coincide with the reference kernel run over the full prime ranges
        size_t ng = 0; qjob_t *gj = malloc((t->nxn + 1) * sizeof(qjob_t)); u32 *gn = malloc((t->nxn + 1) * sizeof(u32));
        for (size_t x = 0; x < t->nxn; x++) {
            const node_t *nd = &t->xn[x]; u64 sqA = isqrt128(nd->A);
            gj[ng].Plo = (u64)nd->P; gj[ng].Phi = (u64)(nd->P >> 64); gj[ng].A = (u64)nd->A; gj[ng].L = nd->L; gj[ng].rs = nd->rs;
            (void)sqA; gj[ng].i0 = t->xr[2 * x]; gj[ng].i1 = t->xr[2 * x + 1]; gn[ng] = (u32)x; ng++;
        }
        qloop_generic(gj, gn, ng, &t->chits, &t->nch, &t->capch, NULL);
        free(gj); free(gn);
        qsort(t->qhits, t->nqh, sizeof(qhit_t), cmp_qhit); qsort(t->chits, t->nch, sizeof(qhit_t), cmp_qhit);
        int bad = t->nqh != t->nch;
        for (size_t h = 0; !bad && h < t->nqh; h++) bad = cmp_qhit(&t->qhits[h], &t->chits[h]) != 0;
        if (bad) {
            fprintf(stderr, "CHECK FAILED: kernel hits %zu vs reference %zu\n", t->nqh, t->nch);
            size_t x = 0, y = 0; int shown = 0;
            while ((x < t->nqh || y < t->nch) && shown < 10) {
                int c = x == t->nqh ? 1 : y == t->nch ? -1 : cmp_qhit(&t->qhits[x], &t->chits[y]);
                if (c == 0) { x++; y++; continue; }
                const qhit_t *h = c < 0 ? &t->qhits[x] : &t->chits[y]; const node_t *nd = &t->xn[h->job];
                fprintf(stderr, "  %s: P=%llu L=%llu rs=%llu A=%llu q=%u R=%llu\n", c < 0 ? "kernel only" : "reference only", (unsigned long long)nd->P, (unsigned long long)nd->L, (unsigned long long)nd->rs, (unsigned long long)nd->A, primes[h->qidx], (unsigned long long)h->R);
                if (c < 0) x++; else y++;
                shown++;
            }
            die("kernel/reference mismatch");
        }
        // (2) AP jobs: every candidate that is really Carmichael must have survived the kernel filter
        u64 good_ref = 0, good_k = 0;
        for (size_t j = 0; j < t->nfj; j++) {
            const node_t *nd = &t->fn[t->fj[j].node];
            u64 R = nd->rs;
            for (u64 c = 0; c < t->fcnt[j]; c++, R += t->fj[j].L) if (R > nd->p && fermat2(R, nd->P * R - 1) && verify_R(nd->P, R, nd->p)) good_ref++;
        }
        for (size_t h = 0; h < b->nfh; h++) { const node_t *nd = &t->fn[t->fj[b->fh[h].job].node]; if (verify_R(nd->P, b->fh[h].R, nd->p)) good_k++; }
        if (good_ref != good_k) { fprintf(stderr, "CHECK FAILED: AP kernel %llu vs reference %llu\n", (unsigned long long)good_k, (unsigned long long)good_ref); die("AP mismatch"); }
    }
    double td = now(); t->tm_ap += td - tc;
    // ---- children
    t->st_qhits += t->nqh;
    if (SAMPLE_C > 0) {
        if (!CHECK) qsort(t->qhits, t->nqh, sizeof(qhit_t), cmp_qhit);
        for (size_t h = 0; h < t->nqh;) {
            size_t e = h; while (e < t->nqh && t->qhits[e].job == t->qhits[h].job) e++;
            const node_t *nd = &t->xn[t->qhits[h].job];
            size_t H = e - h;
            double *wq = malloc((H + 1) * sizeof(double));
            for (size_t i = 0; i < H; i++) wq[i] = pow((double)primes[t->qhits[h + i].qidx], -0.7);
            double lam = sample_lambda(wq, H, SAMPLE_C);
            t->ws_hits += nd->w * (double)H;
            for (size_t i = 0; i < H; i++) { double rho = lam * wq[i]; if (rho >= 1 || trnd(t) < rho) { if (rho > 1) rho = 1; make_child(t, nd, t->qhits[h + i].qidx, t->qhits[h + i].R, out, (float)(nd->w / rho)); } }
            free(wq);
            h = e;
        }
    } else
    for (size_t h = 0; h < t->nqh; h++) {
        const node_t *nd = &t->xn[t->qhits[h].job];
        make_child(t, nd, t->qhits[h].qidx, t->qhits[h].R, (double)nd->P < XSPLIT ? gout : out, 1.0f);
    }
    t->tm_child += now() - td;
    return nused;
}

static void *worker(void *arg) {
    tls_t *t = arg;
    node_t *fr = malloc(FRAME * sizeof(node_t));
    nvec_t gout = {0};
    for (;;) {
        size_t n;
        if (t->stack.n) { n = t->stack.n < FRAME ? t->stack.n : FRAME; memcpy(fr, t->stack.a + t->stack.n - n, n * sizeof(node_t)); t->stack.n -= n; }
        else { n = gq_take(fr, 64); if (!n) break; }
        gout.n = 0;
        // nodes are processed from the end of the frame; whatever does not fit goes back on the stack
        size_t used = run_frame(t, fr, n, &t->stack, &gout);
        if (used < n) {
            // children of the processed part were pushed on top of the stack: put the rest underneath by re-pushing it
            // (order is irrelevant for correctness)
            for (size_t i = used; i < n; i++) push_node(&t->stack, &fr[i]);
        }
        if (gout.n) gq_push_many(gout.a, gout.n);
        // other threads are idle and this one has a backlog: hand over the older half of the local stack
        if (nidle > 0 && t->stack.n >= 64) {
            size_t give = t->stack.n / 2;
            gq_push_many(t->stack.a, give);
            memmove(t->stack.a, t->stack.a + give, (t->stack.n - give) * sizeof(node_t));
            t->stack.n -= give;
        }
    }
    free(fr); free(gout.a);
    return NULL;
}

// ------------------------------------------------------------------ work units
// A unit is an independent piece of the search tree, described without reference to machine state:
//   type 0: the roots p1 = primes[i], ia <= i < ib                      (p1 >= X0)
//   type 1: tiny node T = pr[0..k): its own completions (alpha, D-Delta)
//   type 2: tiny node T: its non-tiny children with prime index in [ia, ib)
//   type 3: both 1 and 2
typedef struct { u8 type, k; uint16_t pad; u32 pr[6]; u32 ia, ib; float cost; } unit_t;
typedef struct { char magic[8]; u32 bexp, pad; double x0; u64 nunits; } unit_hdr_t;
static unit_t *units; static size_t nunits, capunits;
#define GENSTEP 16 // granularity (in primes) of the unit boundaries

static void root_node(node_t *nd, size_t i) {
    u32 q = primes[i];
    memset(nd, 0, sizeof *nd);
    nd->P = q; nd->A = BMAX / q; nd->L = q - 1; nd->rs = 1; nd->p = q; nd->pidx = (u32)i; nd->k = 1; nd->pr[0] = q; nd->w = 1;
}
static void node_from_primes(node_t *nd, const u32 *pr, int k) {
    memset(nd, 0, sizeof *nd);
    u128 P = 1; u64 L = 1;
    for (int i = 0; i < k; i++) { P *= pr[i]; u64 m = pr[i] - 1; L = L / gcd64(L, m) * m; nd->pr[i] = pr[i]; }
    nd->P = P; nd->A = BMAX / P; nd->L = L;
    u128 r = L > 1 ? invmod128(P % L, L) : 1; if (!r) die("node_from_primes: not cyclic");
    nd->rs = (u64)r; nd->p = pr[k - 1]; nd->pidx = (u32)(pidx_gt(pr[k - 1]) - 1); nd->k = (u8)k; nd->w = 1;
}
// Rough work estimate (q-loop steps) for the subtree below a node with preproduct M, largest prime q and
// lambda(M) = L: its own q-loop plus the q-loops of the children that certainly exist (q' <= sqrt(A/L));
// a factor 3 stands in for deeper levels.  Only used to cut the tree into units of comparable size.
static double pi_est(double x) { return x < 20 ? x / 3 : x / (log(x) - 1.08); }
static double est_cost(double M, double q, double L) {
    double A = (double)BMAX / M, sA = sqrt(A);
    double own = sA > q ? pi_est(sA) - pi_est(q) : 0; if (own < 1) own = 1;
    double Qc = sqrt(A / L); if (Qc > sA) Qc = sA;
    double sub = 0;
    for (double x = q; x < Qc;) {
        double y = x * 1.5; if (y > Qc) y = Qc;
        double xm = sqrt(x * y), s2 = sqrt(A / xm);
        if (s2 > xm) sub += (pi_est(y) - pi_est(x)) * (pi_est(s2) - pi_est(xm));
        x = y;
    }
    return own + 3 * sub;
}
// estimate for the child of the tiny node T by the prime with index i
static double est_child(const node_t *T, size_t i) {
    u64 m = primes[i] - 1;
    double L = (double)T->L / (double)gcd64(T->L % m, m) * (double)m;
    return est_cost((double)T->P * (double)primes[i], (double)primes[i], L);
}
static void add_unit(int type, const node_t *T, size_t ia, size_t ib, double cost) {
    if (nunits == capunits) { capunits = capunits ? 2 * capunits : 4096; units = realloc(units, capunits * sizeof(unit_t)); if (!units) die("oom"); }
    unit_t *u = &units[nunits++]; memset(u, 0, sizeof *u);
    u->type = (u8)type; u->ia = (u32)ia; u->ib = (u32)ib; u->cost = (float)cost;
    if (T) { if (T->k > 6) die("tiny node with more than 6 primes"); u->k = T->k; for (int i = 0; i < T->k; i++) u->pr[i] = T->pr[i]; }
}
// pass 1: accumulate the total cost; pass 2: emit units of about `target` cost each
static void gen_tiny(const node_t *T, int pass, double target, double *total) {
    size_t i0, ic; tiny_range(T, &i0, &ic);
    size_t i = i0;
    for (; i < ic; i++) {
        if ((double)T->P * (double)primes[i] >= X0) break;
        node_t ch;
        if (tiny_child(T, i, &ch)) gen_tiny(&ch, pass, target, total);
    }
    double self = 1e3 + 30.0 * (double)T->P; // D-Delta steps, small
    if (pass == 1) *total += self;
    double acc = self; size_t start = i; int first = 1;
    for (size_t j = i; j < ic;) {
        size_t e = j + GENSTEP < ic ? j + GENSTEP : ic;
        double cst = (double)(e - j) * est_child(T, (j + e) / 2);
        // heavy stretch (small or smooth preproducts): go prime by prime
        if (e - j > 1 && cst > 0.5 * target && pass == 2) { e = j + 1; cst = est_child(T, j); }
        if (pass == 1) { *total += cst; j = e; continue; }
        acc += cst;
        if (acc >= target) { add_unit(first ? 3 : 2, T, start, e, acc); first = 0; start = e; acc = 0; }
        j = e;
    }
    if (pass == 2) {
        if (start < ic) add_unit(first ? 3 : 2, T, start, ic, acc);
        else if (first) add_unit(1, T, 0, 0, acc);
    }
}
static void gen_units(const char *file, size_t want) {
    u64 c3 = icbrt128(BMAX);
    size_t nroot = pidx_gt(c3);
    double total = 0, target = 0;
    for (int pass = 1; pass <= 2; pass++) {
        size_t i = 1;
        for (; i < nroot && (double)primes[i] < X0; i++) { node_t T; root_node(&T, i); gen_tiny(&T, pass, target, &total); }
        double acc = 0; size_t start = i;
        for (size_t j = i; j < nroot; j += GENSTEP) {
            size_t e = j + GENSTEP < nroot ? j + GENSTEP : nroot;
            double cst = (double)(e - j) * est_cost((double)primes[(j + e) / 2], (double)primes[(j + e) / 2], (double)primes[(j + e) / 2] - 1);
            if (pass == 1) { total += cst; continue; }
            acc += cst;
            if (acc >= target) { add_unit(0, NULL, start, e, acc); start = e; acc = 0; }
        }
        if (pass == 2 && start < nroot) add_unit(0, NULL, start, nroot, acc);
        if (pass == 1) target = total / (double)want;
    }
    unit_hdr_t h; memset(&h, 0, sizeof h); memcpy(h.magic, "CARMUNIT", 8); h.bexp = (u32)BEXP; h.x0 = X0; h.nunits = nunits;
    FILE *f = fopen(file, "wb"); if (!f) die("cannot write unit file");
    fwrite(&h, sizeof h, 1, f); fwrite(units, sizeof(unit_t), nunits, f); fclose(f);
    size_t cnt[4] = {0}; for (size_t u = 0; u < nunits; u++) cnt[units[u].type]++;
    fprintf(stderr, "units: %zu (roots %zu, self %zu, children %zu, self+children %zu), total cost %.4g, target %.4g\n", nunits, cnt[0], cnt[1], cnt[2], cnt[3], total, target);
}
static void load_units(const char *file) {
    FILE *f = fopen(file, "rb"); if (!f) die("cannot read unit file");
    unit_hdr_t h; if (fread(&h, sizeof h, 1, f) != 1 || memcmp(h.magic, "CARMUNIT", 8)) die("bad unit file");
    if ((int)h.bexp != BEXP || h.x0 != X0) die("unit file was made for a different bound / X0");
    nunits = h.nunits; units = malloc(nunits * sizeof(unit_t));
    if (fread(units, sizeof(unit_t), nunits, f) != nunits) die("short unit file");
    fclose(f);
}
static void push_unit(size_t id) {
    if (id >= nunits) die("unit id out of range");
    const unit_t *u = &units[id]; node_t nd;
    if (u->type == 0) { for (size_t i = u->ia; i < u->ib; i++) { root_node(&nd, i); push_node(&gqueue, &nd); } return; }
    if (u->type & 2) { node_from_primes(&nd, u->pr, u->k); nd.mode = 2; nd.ua = u->ia; nd.ub = u->ib; push_node(&gqueue, &nd); }
    if (u->type & 1) { node_from_primes(&nd, u->pr, u->k); nd.mode = 1; push_node(&gqueue, &nd); }
}

// ------------------------------------------------------------------ randomized kernel self-test
// Random genuine nodes (P a product of distinct primes, L = lambda(P), rs = P^-1 mod L) with sizes chosen
// to hit the arithmetic extremes; every kernel is compared with the plain 128-bit CRT of tiny_child().
static u64 strng = 0x9E3779B97F4A7C15ull;
static u64 srnd(void) { strng ^= strng << 13; strng ^= strng >> 7; strng ^= strng << 17; return strng; }
static int selftest(long ntests) {
    tls_t *t = calloc(1, sizeof(tls_t));
    { // integer square roots: random values, perfect squares and their neighbours, both ends of the range
        for (long i = 0; i < 20000000; i++) {
            u64 r = srnd() >> (srnd() % 33), x;
            switch (i % 6) { case 0: x = srnd() >> (srnd() % 64); break; case 1: x = r * r; break; case 2: x = r * r - 1; break; case 3: x = r * r + 1; break; case 4: x = ~(u64)0 - (srnd() % 100000); break; default: x = srnd() % 100000; }
            if (i % 6 >= 1 && i % 6 <= 3 && (r >> 32)) continue;
            u64 s = isqrt64(x);
            if ((u128)s * s > x || (u128)(s + 1) * (s + 1) <= x || s != isqrt128_slow(x)) { fprintf(stderr, "SELFTEST FAILED: isqrt64(%llu) = %llu\n", (unsigned long long)x, (unsigned long long)s); return 1; }
        }
        for (long i = 0; i < 2000000; i++) {
            u128 x = (((u128)srnd() << 64) | srnd()) >> (srnd() % 100);
            u64 s = isqrt128(x);
            if ((u128)s * s > x || (u128)(s + 1) * (s + 1) <= x) { fprintf(stderr, "SELFTEST FAILED: isqrt128\n"); return 1; }
        }
    }
    u64 nq = 0, nhit = 0, kinds[4] = {0};
    for (long it = 0; it < ntests; it++) {
        // --- random preproduct: target size 2^tb, k primes
        int mode = (int)(srnd() % 6);
        double tb = mode == 0 ? 20 + srnd() % 12 : mode == 1 ? 31 + (srnd() % 100) / 100.0 : mode == 2 ? 32 + srnd() % 31 : mode == 3 ? 63 + (srnd() % 100) / 100.0 : mode == 4 ? 64 + srnd() % 18 : 8 + srnd() % 60;
        int k = 1 + (int)(srnd() % 7);
        u32 pr[16]; u128 P = 1; int ok = 1;
        double per = tb / k;
        for (int i = 0; i < k && ok; i++) {
            double lg = per * (0.6 + 0.8 * (double)(srnd() % 1000) / 1000.0);
            if (i == k - 1) lg = tb - log2((double)P);
            if (lg < 1.6) lg = 1.6;
            if (lg > 31.9) lg = 31.9;
            u64 target = (u64)pow(2.0, lg);
            size_t idx = pidx_gt(target); if (idx < 1) idx = 1; if (idx >= nprimes - 1) idx = nprimes - 2;
            u32 p = primes[idx];
            for (int j = 0; j < i; j++) if (pr[j] == p) ok = 0;
            pr[i] = p; P *= p;
            if (P >> 100) ok = 0;
        }
        if (!ok) { it--; continue; }
        // sort primes, check that P is cyclic (gcd(P, lambda) = 1)
        for (int i = 0; i < k; i++) for (int j = i + 1; j < k; j++) if (pr[j] < pr[i]) { u32 x = pr[i]; pr[i] = pr[j]; pr[j] = x; }
        u128 L128 = 1;
        for (int i = 0; i < k; i++) { u64 m = pr[i] - 1; L128 = L128 / gcd64((u64)(L128 % m), m) * m; if (L128 >> 64) break; }
        if (L128 >> 64) { it--; continue; }
        u64 L = (u64)L128;
        for (int i = 0; i < k; i++) if (L % pr[i] == 0) ok = 0;
        if (!ok) { it--; continue; }
        node_t nd; memset(&nd, 0, sizeof nd);
        nd.P = P; nd.L = L; nd.k = (u8)k; nd.p = pr[k - 1]; nd.pidx = (u32)(pidx_gt(pr[k - 1]) - 1); nd.w = 1;
        if (!(P >> 64)) for (int i = 0; i < k; i++) nd.pr[i] = pr[i];
        nd.rs = L > 1 ? (u64)invmod128(P % L, L) : 1;
        // --- random room A (< 2^64) and prime range
        int ab = 8 + (int)(srnd() % 56); u64 A = (srnd() >> (64 - ab)) | ((u64)1 << (ab - 1));
        if (srnd() % 8 == 0) A = ~(u64)0 - srnd() % 1000;
        nd.A = A;
        if (nd.rs > A) { it--; continue; }
        u64 sqA = isqrt64(A);
        size_t i0 = (size_t)nd.pidx + 1, i1 = sqA >= PLIM ? nprimes : pidx_gt(sqA);
        if (i1 <= i0) { it--; continue; }
        size_t len = 1 + srnd() % 3000;
        if (i1 - i0 > len) { size_t off = srnd() % (i1 - i0 - len + 1); if (srnd() % 3 == 0) off = i1 - i0 - len; if (srnd() % 5 == 0) off = 0; i0 += off; i1 = i0 + len; }
        // --- kernels (same splitting rule as run_frame)
        t->nxn = t->ngj = t->nnj = t->nwj = t->nxj = t->nfj = 0; t->nqh = t->nch = 0;
        GROW(t->xn, t->nxn, t->capxn, node_t); t->xn[t->nxn++] = nd;
        u64 qN = A / (L + 1) + 1;
        size_t iN = qN - 1 >= PLIM ? i1 : pidx_gt(qN - 1);
        if (iN < i0) iN = i0;
        if (iN > i1) iN = i1;
        if (!(P >> 32)) { add_wide(t, &nd, 0, i0, iN); if (iN > i0) kinds[1]++; }
        else if (!(P >> 64) && !(L >> 32)) { add_wide64(t, &nd, 0, i0, iN); if (iN > i0) kinds[2]++; }
        else { add_generic(t, &nd, 0, i0, iN); if (iN > i0) kinds[3]++; }
        if (!(L >> 32)) { add_narrow(t, &nd, 0, iN, i1); if (i1 > iN) kinds[0]++; } else { add_generic(t, &nd, 0, iN, i1); if (i1 > iN) kinds[3]++; }
        if (!t->kbp) t->kbp = calloc(1, sizeof(kbatch_t));
        kbatch_t *b = t->kbp;
        b->nj = t->nj; b->nnj = t->nnj; b->wj = t->wj; b->nwj = t->nwj; b->xj = t->xj; b->nxj = t->nxj; b->fj = t->fj; b->fcnt = t->fcnt; b->nfj = 0;
        kbatch_run_cpu(b);
        qloop_generic(t->gj, t->gjn, t->ngj, &t->qhits, &t->nqh, &t->capqh, NULL);
        for (size_t h = 0; h < b->nnh; h++) {
            if (b->nh[h].job & HIT_FLAG) { u64 R; if (generic_one(&nd, primes[b->nh[h].qidx], &R)) qhit_push(&t->qhits, &t->nqh, &t->capqh, 0, b->nh[h].qidx, R); }
            else qhit_push(&t->qhits, &t->nqh, &t->capqh, 0, b->nh[h].qidx, b->nh[h].R);
        }
        for (size_t h = 0; h < b->nwh; h++) qhit_push(&t->qhits, &t->nqh, &t->capqh, 0, b->wh[h].qidx, b->wh[h].R);
        for (size_t h = 0; h < b->nxh; h++) qhit_push(&t->qhits, &t->nqh, &t->capqh, 0, b->xh[h].qidx, b->xh[h].R);
        // --- the reference kernel over the whole range, and the plain CRT
        { qjob_t gj; u32 gn = 0; gj.Plo = (u64)P; gj.Phi = (u64)(P >> 64); gj.A = A; gj.L = L; gj.rs = nd.rs; gj.i0 = (u32)i0; gj.i1 = (u32)i1;
          size_t n2 = 0, c2 = 0; qhit_t *v2 = NULL;
          qloop_generic(&gj, &gn, 1, &v2, &n2, &c2, NULL);
          for (size_t i = i0; i < i1; i++) { node_t ch; if (tiny_child(&nd, i, &ch)) qhit_push(&t->chits, &t->nch, &t->capch, 0, (u32)i, ch.rs); }
          qsort(t->qhits, t->nqh, sizeof(qhit_t), cmp_qhit); qsort(t->chits, t->nch, sizeof(qhit_t), cmp_qhit); qsort(v2, n2, sizeof(qhit_t), cmp_qhit);
          int bad = t->nqh != t->nch || n2 != t->nch;
          for (size_t h = 0; !bad && h < t->nch; h++) bad = cmp_qhit(&t->qhits[h], &t->chits[h]) != 0 || cmp_qhit(&v2[h], &t->chits[h]) != 0;
          if (bad) {
              fprintf(stderr, "SELFTEST FAILED at test %ld: k=%d P=%llu*2^64+%llu L=%llu rs=%llu A=%llu range [%zu,%zu) split %zu: kernels %zu, reference kernel %zu, plain CRT %zu hits\n", it, k,
                      (unsigned long long)(P >> 64), (unsigned long long)P, (unsigned long long)L, (unsigned long long)nd.rs, (unsigned long long)A, i0, i1, iN, t->nqh, n2, t->nch);
              return 1;
          }
          free(v2);
        }
        nq += i1 - i0; nhit += t->nch;
    }
    fprintf(stderr, "selftest: %ld random nodes, %llu primes, %llu hits; ranges by kernel: narrow %llu, wide32 %llu, wide64 %llu, generic %llu -- all kernels agree with the plain CRT\n",
            ntests, (unsigned long long)nq, (unsigned long long)nhit, (unsigned long long)kinds[0], (unsigned long long)kinds[1], (unsigned long long)kinds[2], (unsigned long long)kinds[3]);
    return 0;
}

static int cmp_found(const void *a, const void *b) { u128 x = ((const found_t *)a)->n, y = ((const found_t *)b)->n; return x < y ? -1 : x > y; }
static void print_u128(FILE *f, u128 x) {
    char buf[48]; int i = 47; buf[i] = 0;
    if (x == 0) buf[--i] = '0';
    while (x) { buf[--i] = '0' + (int)(x % 10); x /= 10; }
    fputs(buf + i, f);
}
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }

int main(int argc, char **argv) {
    BEXP = 12;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-e")) BEXP = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-x0")) X0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "-c")) CTHR = atof(argv[++i]);
        else if (!strcmp(argv[i], "-t")) NTHREADS = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-split")) XSPLIT = atof(argv[++i]);
        else if (!strcmp(argv[i], "-o")) OUTFILE = argv[++i];
        else if (!strcmp(argv[i], "-v")) VERBOSE = 1;
        else if (!strcmp(argv[i], "-seed")) SEED = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-primecache")) PRIMECACHE = argv[++i];
        else if (!strcmp(argv[i], "-nodechunk")) NODECHUNK = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "-unitchunk")) UNITCHUNK = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "-unitcap")) UNITCAP = (u64)atof(argv[++i]);
        else if (!strcmp(argv[i], "-hitcap")) HITCAP = (u64)atof(argv[++i]);
        else if (!strcmp(argv[i], "-selftest")) SELFTEST = atol(argv[++i]);
        else if (!strcmp(argv[i], "-genunits")) GENUNITS = argv[++i];
        else if (!strcmp(argv[i], "-nunits")) NUNITS_WANT = (size_t)atof(argv[++i]);
        else if (!strcmp(argv[i], "-units")) UNITFILE = argv[++i];
        else if (!strcmp(argv[i], "-ids")) IDFILE = argv[++i];
        else if (!strcmp(argv[i], "-res")) RESFILE = argv[++i];
        else if (!strcmp(argv[i], "-check")) CHECK = 1;
        else if (!strcmp(argv[i], "-generic")) GENERIC_ONLY = 1;
        else if (!strcmp(argv[i], "-frame")) FRAME = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "-gpu")) USEGPU = 1;
        else if (!strcmp(argv[i], "-sample")) SAMPLE_C = atof(argv[++i]);
        else if (!strcmp(argv[i], "-sampler0")) SAMPLE_R0 = atof(argv[++i]);
        else if (!strcmp(argv[i], "-dump")) DUMP = argv[++i];
        else if (!strcmp(argv[i], "-dumpmax")) DUMPMAX = atof(argv[++i]);
        else if (!strcmp(argv[i], "-ndev")) MAXDEV = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-gpumin")) GPU_MIN_UNITS = (u64)atof(argv[++i]);
        else { fprintf(stderr, "usage: carm -e EXP [-t threads] [-x0 X0] [-c thr] [-split X] [-o file] [-v]\n"); return 1; }
    }
    u128 B = 1; for (int i = 0; i < BEXP; i++) B *= 10;
    BMAX = B - 1;
    double t0 = now();
    // q-loop jobs need A < 2^64 and sqrt(A) inside the prime table
    double x0min = (double)BMAX / 18446744073709551615.0 * 1.0000001 + 2;
    if (X0 < x0min) X0 = x0min;
    u64 need = (u64)sqrtl((long double)BMAX / X0) + 16;
    u64 cb = icbrt128(BMAX) + 16; if (need < cb) need = cb;
    if (need < 1 << 16) need = 1 << 16;
    if (need > 0xFFFFFFFFull) { need = 0xFFFFFFFFull; double x0p = (double)BMAX / ((double)need * (double)need) * 1.0000001 + 2; if (X0 < x0p) X0 = x0p; }
    if (PRIMECACHE) {
        // the table depends only on its limit: reuse it across the many short runs of a distributed job
        FILE *pf = fopen(PRIMECACHE, "rb"); u64 hdr[2]; int ok = 0;
        if (pf && fread(hdr, 8, 2, pf) == 2 && hdr[0] == (need > 0xFFFFFFFFull ? 0xFFFFFFFFull : need)) {
            primes = malloc((hdr[1] + 1) * sizeof(u32));
            if (primes && fread(primes, sizeof(u32), hdr[1], pf) == hdr[1] && hdr[1] > 2 && primes[0] == 2 && primes[1] == 3) {
                nprimes = hdr[1]; PLIM = hdr[0]; ok = 1;
                npblk = (size_t)(PLIM >> PBLK_SHIFT) + 2; pblk = malloc((npblk + 1) * sizeof(u32));
                size_t j = 0;
                for (size_t b = 0; b <= npblk; b++) { u64 v = (u64)b << PBLK_SHIFT; while (j < nprimes && primes[j] < v) j++; pblk[b] = (u32)j; }
            }
        }
        if (pf) fclose(pf);
        if (!ok) {
            make_primes(need);
            char tmp[1024]; snprintf(tmp, sizeof tmp, "%s.%d.tmp", PRIMECACHE, (int)getpid());
            pf = fopen(tmp, "wb");
            if (pf) { hdr[0] = PLIM; hdr[1] = nprimes; fwrite(hdr, 8, 2, pf); fwrite(primes, sizeof(u32), nprimes, pf); if (!fclose(pf)) rename(tmp, PRIMECACHE); }
        }
    } else make_primes(need);
    spf_lim = (u64)(2 * X0) + 16;
    spf = calloc(spf_lim + 1, sizeof(u32));
    for (u64 i = 2; i <= spf_lim; i++) if (!spf[i]) for (u64 j = i; j <= spf_lim; j += i) if (!spf[j]) spf[j] = (u32)i;
#ifdef USE_GPU
    if (USEGPU) { int nd = gpu_backend_init(primes, nprimes, MAXDEV); if (nd <= 0) die("no CUDA device"); fprintf(stderr, "using %d GPU(s)\n", nd); }
#else
    if (USEGPU) die("built without GPU support");
#endif
    if (VERBOSE) fprintf(stderr, "B=1e%d X0=%.0f c=%g threads=%d primes<=%llu (%zu) setup %.1fs\n", BEXP, X0, CTHR, NTHREADS, (unsigned long long)PLIM, nprimes, now() - t0);

    if (SELFTEST) { strng ^= (u64)SEED * 0x2545F4914F6CDD1Dull; return selftest(SELFTEST); }
    if (GENUNITS) { gen_units(GENUNITS, NUNITS_WANT); return 0; }
    u32 *ids = NULL; size_t nids = 0;
    if (UNITFILE) {
        // unit mode: process the listed units only
        load_units(UNITFILE);
        if (!IDFILE) die("-units needs -ids");
        FILE *f = fopen(IDFILE, "r"); if (!f) die("cannot read id file");
        size_t cap = 0; long a2, b2; char line[128];
        while (fgets(line, sizeof line, f)) {
            int nr = sscanf(line, "%ld-%ld", &a2, &b2);
            if (nr < 1) continue;
            if (nr == 1) b2 = a2;
            for (long u = a2; u <= b2; u++) { if (nids == cap) { cap = cap ? 2 * cap : 1024; ids = realloc(ids, cap * sizeof(u32)); } ids[nids++] = (u32)u; }
        }
        fclose(f);
        for (size_t i = nids; i-- > 0;) push_unit(ids[i]);
        if (VERBOSE) fprintf(stderr, "unit mode: %zu units, %zu initial nodes\n", nids, gqueue.n);
    } else {
    // roots: P = p1 over the odd primes up to cbrt(BMAX); pushed so that small p1 are taken first
    u64 c3 = icbrt128(BMAX);
    u64 srng = 0x2545F4914F6CDD1Dull ^ (u64)SEED * 0x9E3779B97F4A7C15ull;
    if (DUMP) { const char *sfx[4] = {"narrow", "wide", "wide64", "fermat"}; char fn[512]; for (int i = 0; i < 4; i++) { snprintf(fn, sizeof fn, "%s.%s", DUMP, sfx[i]); dfile[i] = fopen(fn, "wb"); if (!dfile[i]) die("cannot open dump file"); } }
    size_t nroot = pidx_gt(c3);
    for (size_t i = nroot; i-- > 1;) {
        node_t nd; u32 q = primes[i];
        root_node(&nd, i);
        if (SAMPLE_C > 0) {
            double rho = pow(SAMPLE_R0 / (double)q, 0.7); if (rho > 1) rho = 1;
            srng ^= srng << 13; srng ^= srng >> 7; srng ^= srng << 17;
            if ((srng >> 11) * (1.0 / 9007199254740992.0) >= rho) continue;
            nd.w = (float)(1 / rho);
        }
        push_node(&gqueue, &nd);
    }
    }
    tls_t *T = calloc(NTHREADS, sizeof(tls_t));
    pthread_t *th = malloc(NTHREADS * sizeof(pthread_t));
    for (int i = 0; i < NTHREADS; i++) { T[i].rng = 0x9E3779B97F4A7C15ull * (u64)(i + 1 + 1000 * SEED) | 1; pthread_create(&th[i], NULL, worker, &T[i]); }
    for (int i = 0; i < NTHREADS; i++) pthread_join(th[i], NULL);
    double t1 = now();

    // merge
    size_t tot = 0; for (int i = 0; i < NTHREADS; i++) tot += T[i].nfound;
    found_t *all = malloc((tot + 1) * sizeof(found_t)); size_t k = 0;
    tls_t S; memset(&S, 0, sizeof S);
    for (int i = 0; i < NTHREADS; i++) {
        memcpy(all + k, T[i].found, T[i].nfound * sizeof(found_t)); k += T[i].nfound;
        S.tm_class += T[i].tm_class; S.tm_ap += T[i].tm_ap; S.tm_q += T[i].tm_q; S.tm_child += T[i].tm_child;
        S.st_nodes += T[i].st_nodes; S.st_exp += T[i].st_exp; S.st_qunits += T[i].st_qunits; S.st_qhits += T[i].st_qhits;
        S.st_apnodes += T[i].st_apnodes; S.st_apcand += T[i].st_apcand; S.st_appass += T[i].st_appass;
        S.st_nunits += T[i].st_nunits; S.st_wunits += T[i].st_wunits; S.st_xunits += T[i].st_xunits; S.st_gunits += T[i].st_gunits; S.st_flagged += T[i].st_flagged;
        S.st_alpha += T[i].st_alpha; S.st_alphacalls += T[i].st_alphacalls; S.st_dd += T[i].st_dd; S.st_tiny += T[i].st_tiny; S.st_stage2 += T[i].st_stage2;
        for (int a = 0; a < MAXDIG; a++) for (int b = 0; b < MAXK; b++) S.counts[a][b] += T[i].counts[a][b];
    }
    qsort(all, tot, sizeof(found_t), cmp_found);
    size_t dups = 0; for (size_t i = 1; i < tot; i++) if (all[i].n == all[i - 1].n) dups++;
    fprintf(stderr, "B=1e%d total=%zu dups=%zu time=%.2fs\n", BEXP, tot, dups, t1 - t0);
    fprintf(stderr, "nodes=%llu expanded=%llu qunits=%llu stage2=%llu qhits=%llu apnodes=%llu apcand=%llu appass=%llu alphacalls=%llu alpha=%llu tiny=%llu dd=%llu\n",
            (unsigned long long)S.st_nodes, (unsigned long long)S.st_exp, (unsigned long long)S.st_qunits, (unsigned long long)S.st_stage2, (unsigned long long)S.st_qhits,
            (unsigned long long)S.st_apnodes, (unsigned long long)S.st_apcand, (unsigned long long)S.st_appass,
            (unsigned long long)S.st_alphacalls, (unsigned long long)S.st_alpha, (unsigned long long)S.st_tiny, (unsigned long long)S.st_dd);
#ifdef USE_GPU
    if (USEGPU) { gpu_backend_stats(); gpu_backend_shutdown(); }
#endif
    fprintf(stderr, "q-units: narrow %llu wide %llu wide64 %llu generic %llu flagged %llu\n", (unsigned long long)S.st_nunits, (unsigned long long)S.st_wunits, (unsigned long long)S.st_xunits, (unsigned long long)S.st_gunits, (unsigned long long)S.st_flagged);
    if (SAMPLE_C > 0) {
        double wu[4] = {0}, wj[4] = {0}, whit = 0, wexp = 0;
        for (int i = 0; i < NTHREADS; i++) { for (int k = 0; k < 4; k++) { wu[k] += T[i].ws_units[k]; wj[k] += T[i].ws_jobs[k]; } whit += T[i].ws_hits; wexp += T[i].ws_exp; }
        fprintf(stderr, "SAMPLED ESTIMATE for B=1e%d: expanded %.3g | narrow %.3g units in %.3g jobs | wide32 %.3g in %.3g | wide64 %.3g in %.3g | AP %.3g candidates in %.3g leaves | hits %.3g\n",
                BEXP, wexp, wu[0], wj[0], wu[1], wj[1], wu[2], wj[2], wu[3], wj[3], whit);
    }
    if (DUMP) for (int i = 0; i < 4; i++) fclose(dfile[i]);
    fprintf(stderr, "cpu-seconds: classify+alpha+tiny %.2f | kernels %.2f | verify(+check) %.2f | children %.2f\n", S.tm_class, S.tm_q, S.tm_ap, S.tm_child);
    u64 cum[MAXK]; memset(cum, 0, sizeof cum); u64 ctot = 0;
    printf("# n  C(10^n)  by number of prime factors 3..15\n");
    for (int dig = 1; dig <= BEXP; dig++) {
        for (int d = 0; d < MAXK; d++) { cum[d] += S.counts[dig][d]; ctot += S.counts[dig][d]; }
        printf("%2d %12llu ", dig, (unsigned long long)ctot);
        for (int d = 3; d < 16; d++) printf(" %llu", (unsigned long long)cum[d]);
        printf("\n");
    }
    if (RESFILE) {
        // binary result block: header, unit ids, then (n lo, n hi, d) records; written atomically
        char tmp[1024]; snprintf(tmp, sizeof tmp, "%s.tmp", RESFILE);
        FILE *f = fopen(tmp, "wb"); if (!f) die("cannot write result file");
        u32 hdr[2] = {(u32)BEXP, (u32)nids}; u64 nf = tot;
        fwrite("CARMRES1", 8, 1, f); fwrite(hdr, 4, 2, f); fwrite(ids, 4, nids, f); fwrite(&nf, 8, 1, f);
        for (size_t i = 0; i < tot; i++) { u64 lo = (u64)all[i].n, hi = (u64)(all[i].n >> 64); fwrite(&lo, 8, 1, f); fwrite(&hi, 8, 1, f); fwrite(&all[i].d, 1, 1, f); }
        if (fclose(f)) die("write error on result file");
        if (rename(tmp, RESFILE)) die("cannot rename result file");
    }
    if (OUTFILE) {
        FILE *f = fopen(OUTFILE, "w");
        for (size_t i = 0; i < tot; i++) { print_u128(f, all[i].n); fprintf(f, " %d\n", all[i].d); }
        fclose(f);
    }
    return dups != 0;
}
