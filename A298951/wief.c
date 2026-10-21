// wief.c -- exhaustive search for Wieferich primes to the bases b = 2..30 of OEIS
// A298951 and its CROSSREFS (and, optionally, to every 23-smooth base), CPU version.
//
// ============================================================================
// THE PROBLEM
// ============================================================================
// A prime p is a Wieferich prime to base b if p^2 divides b^(p-1) - 1, i.e. if the
// Fermat quotient q_p(b) = (b^(p-1) - 1)/p is divisible by p.  OEIS has one sequence
// per base (A298951 is b = 22):
//
//     b   2       3       5       6       7       10      12      13      14
//         A001220 A014127 A123692 A212583 A123693 A045616 A111027 A128667 A234810
//     b   15      17      18      19      20      22      23      26      30
//         A242741 A128668 A244260 A090968 A242982 A298951 A128669 A306255 A306256
//
// Heuristically q_p(b) mod p is uniform, so a base has about ln ln y - ln ln x
// solutions with x < p < y (0.042 per base between 2e14 and 2^50).
//
// ============================================================================
// THE KEY FACT: Fermat quotients are logarithms
// ============================================================================
// For p not dividing ab:   q_p(ab) == q_p(a) + q_p(b)  (mod p),   because
//     (ab)^(p-1) = (1 + p q_p(a)) (1 + p q_p(b)) == 1 + p (q_p(a) + q_p(b))  (mod p^2).
// So one exponentiation per PRIME base l in {2,3,5,7,11,13,17,19,23} gives the Fermat
// quotient of every 23-smooth base b = prod l^e_l with a few additions:
//     q_p(b) == sum e_l q_p(l)  (mod p).
// All 18 bases above are 23-smooth, so the cost per prime p > 23 is 9 exponentiations
// l^((p-1)/2) mod p^2.  Everything else (sieving, the checks below) is noise.
// Primes p <= 23 (which may divide b) are evaluated directly, base by base.
//
// ============================================================================
// THE ARITHMETIC: mod p^2 in IEEE doubles, exact for p <= 2^50
// ============================================================================
// A residue x mod p^2 is held as two integer-valued doubles, x == x0 + x1*p, with
// the invariant |x0| <= 0.7p, |x1| <= 2.1p (balanced, lazily reduced).  Products are
// split exactly with FMA (h = fl(a*b), a*b - h = fma(a, b, -h)), and quotients by p
// are estimated as rint(h * (1/p)).  Squaring (13 flops):
//
//     h  = fl(x0*x0)    nl  = h - x0*x0  (exact)    c1 = rint(h/p)
//     x0' = (h - c1*p) - nl                         = x0^2 - c1 p
//     h2 = fl(x0*x1)    nl2 = h2 - x0*x1 (exact)    q2 = rint(h2 * 2/p)
//     x1' = 2*((h2 - q2*p/2) - nl2) + c1            = 2 x0 x1 + c1 - q2 p
//
// so x0' + x1' p = x0^2 + 2 x0 x1 p - q2 p^2 == x^2.  Multiplication by a small
// constant c < 2^35 is the same with x1 in place of 2 x0 (13 flops).
// Error bounds, with u = 2^-53 and p <= 2^50 (so u p <= 1/8): every quotient estimate
// carries relative error <= 3u, so |c1 - x0^2/p| <= 1/2 + 3u(0.49 p^2)/p <= 0.684 and
// |x0'| <= 0.684p; |q2 - 2x0x1/p| <= 1/2 + 3u(2.94 p) <= 1.60, so |x1'| <= 1.60p +
// |c1| <= 2.09p.  All intermediate values are integers or half-integers below 2^52,
// hence every fma/sub above is exact.  For p > 2^50 the bounds fail (x0 no longer
// contracts), so the FP path refuses p > 2^50 and those use the integer path.
// The exponent is (p-1)/2, in 3-bit windows (constants l^d <= 23^7 < 2^32).  Then
// x0 == l^((p-1)/2) == +-1 (mod p) with |x0| <= 0.7p, so x0 must be exactly +-1,
// equal to the Legendre symbol (l/p) -- checked for every prime and base (this
// verifies the low-digit chain) -- and q_p(l) == 2 x0 x1 (mod p).
// The two lanes of a NEON register hold two consecutive primes; one register per
// base, 9 registers in flight.  About 240 ns per prime for all 9 bases on an M4 core.
//
// Independent integer path: 2-limb Montgomery mod p^2 with R = 2^128 (fq_mont),
// valid for p < 2^56.  It recomputes every CHECKth prime (default 1 in 4096) and any
// mismatch aborts the run; it is also the (4x slower) engine for p > 2^50.
//
// ============================================================================
// WORK DECOMPOSITION AND OUTPUT
// ============================================================================
//   unit   U integers (default 1e10); unit k covers [kU, (k+1)U) intersected with
//          [LO, HI).  The unit of scheduling, checkpointing and double-checking:
//          threads take units from an atomic counter; finished units are appended
//          to the log, and units already in the log are skipped on restart.
// Log lines (appended to -o FILE, or stdout):
//   # ...                                 header / comments
//   U k lo hi nprimes psum chk secs        unit done; psum = sum of primes mod 2^64,
//                                         chk = sum over p of H(p, q_p(2..23)) mod 2^64
//   H b p                                 b^(p-1) == 1 (mod p^2)   (a Wieferich prime)
//   N b p A                               b^(p-1) == 1 + A p (mod p^2), 0 < |A| <= NEAR,
//                                         OEIS bases only, p >= 2^32
//   E msg                                 a self-check failed (the run stops)
// chk is order-independent, so any other implementation (GPU) can be compared unit
// by unit.  nprimes can be checked against primecount: pi(hi-1) - pi(lo-1).
//
// Build: make   (= cc -O3 -mcpu=native -ffp-contract=off -Wall -Wextra -o wief wief.c
//               -lprimesieve -lpthread; -ffp-contract=off matters)
// Usage: wief [-t threads] [-u unit] [-o log] [-n near] [-s smoothmax] [-c check] LO HI
//        wief -T    (self-test)          wief -B [p]    (benchmark near p)

#include <arm_neon.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <primesieve.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#ifdef HAVE_GMP
#include <gmp.h>
#endif

typedef uint64_t u64;
typedef int64_t i64;
typedef unsigned __int128 u128;
typedef float64x2_t v2d;

#define NB 9
static const int BASES[NB] = {2, 3, 5, 7, 11, 13, 17, 19, 23};
static double CT[NB][8];                 /* CT[j][d] = BASES[j]^d, d < 8 */
#define FP_MAXP (1ULL << 50)             /* FP path is exact up to here */
#define INT_MAXP (1ULL << 56)            /* integer path up to here */
#define NEAR_MINP (1ULL << 32)           /* near-misses reported only above this */

/* The OEIS bases, as exponent vectors over BASES.  q_p(b) is computed as
 * q_p(TARGETS[par].b) + q_p(BASES[j]) (par = -1: just q_p(BASES[j])). */
typedef struct { int b; const char *oeis; unsigned char e[NB]; int par, j; } target_t;
static target_t TARGETS[] = {
    {2, "A001220", {1}, 0, 0},          {3, "A014127", {0, 1}, 0, 0},       {5, "A123692", {0, 0, 1}, 0, 0},
    {6, "A212583", {1, 1}, 0, 0},       {7, "A123693", {0, 0, 0, 1}, 0, 0}, {10, "A045616", {1, 0, 1}, 0, 0},
    {12, "A111027", {2, 1}, 0, 0},      {13, "A128667", {0, 0, 0, 0, 0, 1}, 0, 0},
    {14, "A234810", {1, 0, 0, 1}, 0, 0}, {15, "A242741", {0, 1, 1}, 0, 0},
    {17, "A128668", {0, 0, 0, 0, 0, 0, 1}, 0, 0}, {18, "A244260", {1, 2}, 0, 0},
    {19, "A090968", {0, 0, 0, 0, 0, 0, 0, 1}, 0, 0}, {20, "A242982", {2, 0, 1}, 0, 0},
    {22, "A298951", {1, 0, 0, 0, 1}, 0, 0}, {23, "A128669", {0, 0, 0, 0, 0, 0, 0, 0, 1}, 0, 0},
    {26, "A306255", {1, 0, 0, 0, 0, 1}, 0, 0}, {30, "A306256", {1, 1, 1}, 0, 0},
};
#define NT ((int)(sizeof TARGETS / sizeof TARGETS[0]))

/* Optional extra bases: every 23-smooth b <= SMAX that is not a perfect power and
 * not an OEIS target.  q of smooth number k is q of par[k] plus q_p(BASES[pj[k]]). */
static int nsm = 0;                       /* smooth numbers <= SMAX, including 1 */
static u64 *smv;                          /* their values, increasing; smv[0] = 1 */
static int *smpar, *smpj;
static unsigned char *smrep;              /* report hits for this one? */

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static inline u64 mix64(u64 z) {          /* splitmix64 finalizer */
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
/* the per-prime checksum term; q[j] = q_p(BASES[j]) in [0, p) */
static const u64 QW[NB] = {0xd6e8feb86659fd93ULL, 0xa0761d6478bd642fULL, 0xe7037ed1a0b428dbULL,
                           0x8ebc6af09c88c6e3ULL, 0x589965cc75374cc3ULL, 0x1d8e4e27c47d124fULL,
                           0xb10ba3a3f7c8a6b5ULL, 0xc6a4a7935bd1e995ULL, 0x9fb21c651e98df25ULL};
static inline u64 qhash(u64 p, const u64 q[NB]) {
    u64 z = p * 0x9E3779B97F4A7C15ULL;
    for (int j = 0; j < NB; j++) z += q[j] * QW[j];
    return mix64(z);
}

/* ---------------------------------------------------------------------------
 * FP path: two primes at once, all 9 bases.  See the header for the bounds.
 * ------------------------------------------------------------------------- */
static inline void fsq(v2d *X0, v2d *X1, v2d p, v2d pinv, v2d ph, v2d p2inv) {
    v2d a = *X0, b = *X1;
    v2d h = vmulq_f64(a, a);
    v2d nl = vfmsq_f64(h, a, a);                       /* h - a*a, exact */
    v2d c1 = vrndnq_f64(vmulq_f64(h, pinv));
    v2d c0 = vsubq_f64(vfmsq_f64(h, c1, p), nl);       /* a*a - c1*p */
    v2d h2 = vmulq_f64(a, b);
    v2d nl2 = vfmsq_f64(h2, a, b);
    v2d q2 = vrndnq_f64(vmulq_f64(h2, p2inv));         /* ~ 2ab/p */
    v2d r2 = vsubq_f64(vfmsq_f64(h2, q2, ph), nl2);    /* ab - q2*p/2 (half-integer) */
    *X1 = vfmaq_f64(c1, r2, vdupq_n_f64(2.0));         /* 2ab + c1 - q2*p */
    *X0 = c0;
}
static inline void fcmul(v2d *X0, v2d *X1, v2d c, v2d p, v2d pinv) {
    v2d a = *X0, b = *X1;
    v2d h = vmulq_f64(a, c);
    v2d nl = vfmsq_f64(h, a, c);
    v2d d1 = vrndnq_f64(vmulq_f64(h, pinv));
    v2d y0 = vsubq_f64(vfmsq_f64(h, d1, p), nl);       /* a*c - d1*p */
    v2d h1 = vmulq_f64(b, c);
    v2d nl1 = vfmsq_f64(h1, b, c);
    v2d e1 = vrndnq_f64(vmulq_f64(h1, pinv));
    *X1 = vaddq_f64(vsubq_f64(vfmsq_f64(h1, e1, p), nl1), d1); /* b*c + d1 - e1*p */
    *X0 = y0;
}

static inline void legendre_all(u64 p, int s[NB]);

/* qa[], qb[] = Fermat quotients of pa, pb (both in (23, 2^50]).  Returns nonzero if
 * some low digit is not +-1 (the sign is checked against the Legendre symbol, and
 * the quotients against the integer path, every CHECKth prime). */
static int fq_pair(u64 pa, u64 pb, u64 qa[NB], u64 qb[NB]) {
    u64 ea = (pa - 1) >> 1, eb = (pb - 1) >> 1;
    int bits = 64 - __builtin_clzll(ea | eb);
    int W = (bits + 2) / 3;
    v2d p = {(double)pa, (double)pb};
    v2d pinv = {1.0 / (double)pa, 1.0 / (double)pb};
    v2d ph = vmulq_f64(p, vdupq_n_f64(0.5)), p2inv = vaddq_f64(pinv, pinv);
    v2d X0[NB], X1[NB];
    int sh = 3 * (W - 1);
    unsigned da = (ea >> sh) & 7, db = (eb >> sh) & 7;
    for (int j = 0; j < NB; j++) {
        v2d c = {CT[j][da], CT[j][db]};
        v2d k = vrndnq_f64(vmulq_f64(c, pinv));
        X0[j] = vfmsq_f64(c, k, p);
        X1[j] = k;
    }
    for (int w = W - 2; w >= 0; w--) {
        sh = 3 * w;
        da = (ea >> sh) & 7;
        db = (eb >> sh) & 7;
        for (int j = 0; j < NB; j++) fsq(&X0[j], &X1[j], p, pinv, ph, p2inv);
        for (int j = 0; j < NB; j++) fsq(&X0[j], &X1[j], p, pinv, ph, p2inv);
        for (int j = 0; j < NB; j++) fsq(&X0[j], &X1[j], p, pinv, ph, p2inv);
        for (int j = 0; j < NB; j++) {
            v2d c = {CT[j][da], CT[j][db]};
            fcmul(&X0[j], &X1[j], c, p, pinv);
        }
    }
    /* x0 must be exactly +-1 = eps; then q = 2*eps*x1 mod p, reduced to [0, p) */
    v2d one = vdupq_n_f64(1.0), two = vdupq_n_f64(2.0);
    uint64x2_t ok = vdupq_n_u64(~0ULL);
    for (int j = 0; j < NB; j++) {
        ok = vandq_u64(ok, vceqq_f64(vabsq_f64(X0[j]), one));
        v2d u = vmulq_f64(vmulq_f64(X1[j], X0[j]), two);       /* |u| < 4.2p: exact */
        v2d r = vfmsq_f64(u, vrndnq_f64(vmulq_f64(u, pinv)), p);  /* |r| <= p/2 + tiny */
        r = vbslq_f64(vcltzq_f64(r), vaddq_f64(r, p), r);
        uint64x2_t qi = vcvtq_u64_f64(r);
        qa[j] = vgetq_lane_u64(qi, 0);
        qb[j] = vgetq_lane_u64(qi, 1);
    }
    return (vgetq_lane_u64(ok, 0) & vgetq_lane_u64(ok, 1)) ? 0 : 1;
}

/* ---------------------------------------------------------------------------
 * Integer path: 2-limb Montgomery mod N = p^2, R = 2^128, for 23 < p < 2^56.
 * Residues are kept lazily below 46N; REDC needs T < N R, i.e. 2116 N < 2^128.
 * ------------------------------------------------------------------------- */
static inline void msqr(u64 *X0, u64 *X1, u64 n0, u64 n1, u64 ninv) {
    u64 x0 = *X0, x1 = *X1;
    u128 a00 = (u128)x0 * x0, a01 = (u128)x0 * x1, a11 = (u128)x1 * x1;
    u64 t0 = (u64)a00;
    u128 mid = (a00 >> 64) + (a01 << 1);
    u64 t1 = (u64)mid;
    u128 hi = (mid >> 64) + a11;
    u64 m = t0 * ninv;
    u128 A = (((u128)m * n0 + t0) >> 64) + t1 + (u128)m * n1;
    u64 a0 = (u64)A;
    u128 B = (A >> 64) + hi;
    u64 m2 = a0 * ninv;
    u128 R = (((u128)m2 * n0 + a0) >> 64) + B + (u128)m2 * n1;
    *X0 = (u64)R;
    *X1 = (u64)(R >> 64);
}
/* q[j] = q_p(BASES[j]); returns the number of lanes failing the Legendre check */
static int fq_mont(u64 P, u64 q[NB]) {
    u128 N = (u128)P * P;
    u64 n0 = (u64)N, n1 = (u64)(N >> 64);
    u64 inv = n0;                                       /* Newton: n0^-1 mod 2^64 */
    for (int i = 0; i < 6; i++) inv *= 2 - n0 * inv;
    u64 ninv = -inv;
    u128 one = (-N) % N;                                /* R mod N */
    u64 e = (P - 1) >> 1;
    int bits = 64 - __builtin_clzll(e);
    u64 X0[NB], X1[NB];
    for (int j = 0; j < NB; j++) X0[j] = (u64)one, X1[j] = (u64)(one >> 64);
    for (int b = bits - 1; b >= 0; b--) {
        for (int j = 0; j < NB; j++) msqr(&X0[j], &X1[j], n0, n1, ninv);
        if ((e >> b) & 1)
            for (int j = 0; j < NB; j++) {
                u128 lo = (u128)X0[j] * (u64)BASES[j];
                X0[j] = (u64)lo;
                X1[j] = X1[j] * (u64)BASES[j] + (u64)(lo >> 64);
            }
    }
    int bad = 0, leg[NB];
    legendre_all(P, leg);
    for (int j = 0; j < NB; j++) {                      /* REDC(x) = x/R mod N */
        u64 x0 = X0[j], x1 = X1[j];
        u64 m = x0 * ninv;
        u128 A = (((u128)m * n0 + x0) >> 64) + x1 + (u128)m * n1;
        u64 a0 = (u64)A;
        u64 m2 = a0 * ninv;
        u128 v = (((u128)m2 * n0 + a0) >> 64) + (A >> 64) + (u128)m2 * n1;
        while (v >= N) v -= N;
        u64 r = (u64)(v % P);                           /* v = eps + t p */
        int eps = r == 1 ? 1 : r == P - 1 ? -1 : 0;
        if (eps != leg[j]) bad++;
        u64 t = (u64)((eps > 0 ? v - 1 : v + 1) / P);
        u64 qq = (u64)(((u128)2 * t) % P);
        q[j] = (eps < 0 && qq) ? P - qq : qq;
    }
    return bad;
}

/* Legendre symbols (l/p) for all l in BASES (p > 23 prime), by quadratic reciprocity:
 * (2/p) = +1 iff p == +-1 (mod 8);  (l/p) = (p/l), negated iff l == p == 3 (mod 4). */
static unsigned QRMASK[24];
static void init_qr(void) {
    for (int j = 1; j < NB; j++) {
        int l = BASES[j];
        for (int x = 1; x < l; x++) QRMASK[l] |= 1u << (x * x % l);
    }
}
static inline void legendre_all(u64 p, int s[NB]) {
    unsigned r[NB] = {0, (unsigned)(p % 3), (unsigned)(p % 5), (unsigned)(p % 7), (unsigned)(p % 11),
                      (unsigned)(p % 13), (unsigned)(p % 17), (unsigned)(p % 19), (unsigned)(p % 23)};
    s[0] = ((p & 7) == 1 || (p & 7) == 7) ? 1 : -1;
    for (int j = 1; j < NB; j++) {
        int l = BASES[j];
        s[j] = (QRMASK[l] >> r[j]) & 1 ? 1 : -1;
        if ((l & 3) == 3 && (p & 3) == 3) s[j] = -s[j];
    }
}

/* b^(p-1) mod p^2 for small p (p^2 < 2^32), directly */
static u64 powmod_small(u64 b, u64 e, u64 m) {
    u64 r = 1 % m;
    b %= m;
    while (e) {
        if (e & 1) r = r * b % m;
        b = b * b % m;
        e >>= 1;
    }
    return r;
}

/* ---------------------------------------------------------------------------
 * Search driver
 * ------------------------------------------------------------------------- */
static u64 parse_num(const char *s);
static u64 LO, HI, UNIT = 10000000000ULL;
static int NTHREADS = 0, NEAR = 100;
static u64 CHECK = 4096;                  /* integer-path cross-check every CHECK primes */
static u64 SMAX = 0;
static FILE *LOG;
static pthread_mutex_t loglock = PTHREAD_MUTEX_INITIALIZER;
static atomic_int failed;
static atomic_ullong tot_primes, tot_units;

static void logf_(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static void logf_(const char *fmt, ...) {
    va_list ap;
    pthread_mutex_lock(&loglock);
    va_start(ap, fmt);
    vfprintf(LOG, fmt, ap);
    va_end(ap);
    fflush(LOG);
    if (LOG != stdout) {                  /* hits and errors also go to the terminal */
        va_start(ap, fmt);
        if (fmt[0] == 'H' || fmt[0] == 'E') vfprintf(stderr, fmt, ap);
        va_end(ap);
    }
    pthread_mutex_unlock(&loglock);
}

typedef struct { u64 n, psum, chk; } ustat_t;

/* everything that happens to one prime p > 23 once its 9 quotients are known */
static inline void consume(u64 p, const u64 q[NB], ustat_t *st) {
    st->n++;
    st->psum += p;
    st->chk += qhash(p, q);
    u64 Q[NT];
    for (int t = 0; t < NT; t++) {
        u64 v = q[TARGETS[t].j];
        if (TARGETS[t].par >= 0) {
            v += Q[TARGETS[t].par];
            if (v >= p) v -= p;
        }
        Q[t] = v;
        u64 d = v + (u64)NEAR;                       /* |A| <= NEAR  <=>  d <= 2 NEAR */
        if (d >= p) d -= p;
        if (d <= 2 * (u64)NEAR) {
            i64 A = v <= p / 2 ? (i64)v : (i64)v - (i64)p;
            if (A == 0)
                logf_("H %d %" PRIu64 "\n", TARGETS[t].b, p);
            else if (p >= NEAR_MINP)
                logf_("N %d %" PRIu64 " %" PRId64 "\n", TARGETS[t].b, p, A);
        }
    }
    if (nsm) {
        u64 Qs[nsm];
        Qs[0] = 0;
        for (int k = 1; k < nsm; k++) {
            u64 s = Qs[smpar[k]] + q[smpj[k]];
            Qs[k] = s >= p ? s - p : s;
            if (!Qs[k] && smrep[k]) logf_("H %" PRIu64 " %" PRIu64 "\n", smv[k], p);
        }
    }
}

/* small primes p <= 23: test every base directly (p may divide b) */
static void small_prime(u64 p, ustat_t *st) {
    st->n++;
    st->psum += p;
    for (int t = 0; t < NT; t++) {
        u64 b = TARGETS[t].b;
        if (b % p && powmod_small(b, p - 1, p * p) == 1) logf_("H %" PRIu64 " %" PRIu64 "\n", b, p);
    }
    for (int k = 1; k < nsm; k++)
        if (smrep[k] && smv[k] % p && powmod_small(smv[k] % (p * p), p - 1, p * p) == 1)
            logf_("H %" PRIu64 " %" PRIu64 "\n", smv[k], p);
}

static int cross_check(u64 p, const u64 q[NB]) {
    u64 r[NB];
    int bad = fq_mont(p, r);
    if (bad || memcmp(q, r, sizeof r)) {
        logf_("E cross-check failed at p=%" PRIu64 " (int path legendre fails %d)\n", p, bad);
        for (int j = 0; j < NB; j++)
            logf_("E   l=%d fp=%" PRIu64 " int=%" PRIu64 "\n", BASES[j], q[j], r[j]);
        return 1;
    }
    return 0;
}

/* process the primes in [lo, hi); returns 0 on success */
static int do_range(u64 lo, u64 hi, ustat_t *st) {
    primesieve_iterator it;
    primesieve_init(&it);
    primesieve_jump_to(&it, lo, hi);
    u64 buf[2], q[2][NB];
    int nb = 0, rc = 0;
    u64 since_check = 0;
    for (;;) {
        u64 p = primesieve_next_prime(&it);
        int last = p >= hi;
        if (!last && p <= 23) { small_prime(p, st); continue; }
        if (!last && p > FP_MAXP) {
            if (p >= INT_MAXP) { logf_("E p=%" PRIu64 " beyond 2^56\n", p); rc = 1; break; }
            u64 r[NB];
            if (fq_mont(p, r)) { logf_("E legendre check failed (int) at p=%" PRIu64 "\n", p); rc = 1; break; }
            consume(p, r, st);
            continue;
        }
        if (!last) buf[nb++] = p;
        if (nb == 2 || (last && nb == 1)) {
            if (nb == 1) buf[1] = buf[0];
            if (fq_pair(buf[0], buf[1], q[0], q[1])) {
                logf_("E legendre check failed (fp) at p=%" PRIu64 " or %" PRIu64 "\n", buf[0], buf[1]);
                rc = 1;
                break;
            }
            for (int i = 0; i < nb; i++) {
                consume(buf[i], q[i], st);
                if (CHECK && ++since_check >= CHECK) {
                    since_check = 0;
                    if (cross_check(buf[i], q[i])) { rc = 1; break; }
                }
            }
            if (rc) break;
            nb = 0;
        }
        if (last) break;
    }
    primesieve_free_iterator(&it);
    return rc;
}

/* ---------------------------------------------------------------------------
 * Work list.  Units come from the command-line range, or (queue mode, -q FILE) from
 * lines "lo hi" appended to FILE by a coordinator, read as they appear; a line
 * "end" means: exit once everything queued is done.  A unit is identified by its
 * exact interval [lo, hi); units already logged as done (U lines) are skipped.
 * ------------------------------------------------------------------------- */
typedef struct { u64 k, lo, hi; } item_t;
typedef struct { u64 *t; size_t cap, n; } hset_t;    /* open addressing, 0 = empty */
static item_t *items;
static size_t n_items, cap_items, next_item;
static hset_t done_set, queued_set;
static const char *QUEUE;
static long qpos;
static int end_seen;
static pthread_mutex_t worklock = PTHREAD_MUTEX_INITIALIZER;

static u64 ukey(u64 lo, u64 hi) { return mix64(lo * 0x9E3779B97F4A7C15ULL ^ mix64(hi)) | 1; }
static int hs_has(const hset_t *h, u64 key) {
    if (!h->cap) return 0;
    for (size_t i = key & (h->cap - 1);; i = (i + 1) & (h->cap - 1)) {
        if (h->t[i] == key) return 1;
        if (!h->t[i]) return 0;
    }
}
static void hs_add(hset_t *h, u64 key) {
    if (2 * (h->n + 1) > h->cap) {                   /* grow, keep load <= 1/2 */
        hset_t g = {calloc(h->cap ? 2 * h->cap : 1024, sizeof(u64)), h->cap ? 2 * h->cap : 1024, 0};
        for (size_t i = 0; i < h->cap; i++)
            if (h->t[i]) hs_add(&g, h->t[i]);
        free(h->t);
        *h = g;
    }
    size_t i = key & (h->cap - 1);
    while (h->t[i] && h->t[i] != key) i = (i + 1) & (h->cap - 1);
    if (!h->t[i]) h->t[i] = key, h->n++;
}

static void add_range(u64 lo, u64 hi) {
    if (hi <= lo || hi > INT_MAXP) { fprintf(stderr, "bad range %" PRIu64 " %" PRIu64 "\n", lo, hi); return; }
    for (u64 k = lo / UNIT; k <= (hi - 1) / UNIT; k++) {
        u64 ulo = k * UNIT, uhi = ulo + UNIT;
        if (ulo < lo) ulo = lo;
        if (uhi > hi) uhi = hi;
        u64 key = ukey(ulo, uhi);
        if (hs_has(&queued_set, key)) continue;
        hs_add(&queued_set, key);
        if (n_items == cap_items) items = realloc(items, (cap_items = cap_items ? 2 * cap_items : 4096) * sizeof *items);
        items[n_items++] = (item_t){k, ulo, uhi};
    }
}

static void read_queue(void) {                       /* new complete lines only */
    FILE *f = fopen(QUEUE, "r");
    if (!f) return;
    char line[256], a[64], b[64];
    if (fseek(f, qpos, SEEK_SET) == 0)
        while (fgets(line, sizeof line, f)) {
            size_t L = strlen(line);
            if (!L || line[L - 1] != '\n') break;
            qpos += (long)L;
            if (!strncmp(line, "end", 3)) end_seen = 1;
            else if (sscanf(line, "%63s %63s", a, b) == 2) add_range(parse_num(a), parse_num(b));
        }
    fclose(f);
}

static int next_work(item_t *it) {
    pthread_mutex_lock(&worklock);
    for (;;) {
        if (atomic_load(&failed)) break;
        while (next_item < n_items) {
            item_t x = items[next_item++];
            if (!hs_has(&done_set, ukey(x.lo, x.hi))) {
                *it = x;
                pthread_mutex_unlock(&worklock);
                return 1;
            }
        }
        if (QUEUE) read_queue();
        if (next_item < n_items) continue;
        if (end_seen) break;
        pthread_mutex_unlock(&worklock);
        sleep(5);
        pthread_mutex_lock(&worklock);
    }
    pthread_mutex_unlock(&worklock);
    return 0;
}

static void *worker(void *arg) {
    (void)arg;
    item_t x;
    while (next_work(&x)) {
        ustat_t st = {0, 0, 0};
        double t0 = now();
        if (do_range(x.lo, x.hi, &st)) { atomic_store(&failed, 1); break; }
        logf_("U %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %016" PRIx64 " %.1f\n",
              x.k, x.lo, x.hi, st.n, st.psum, st.chk, now() - t0);
        atomic_fetch_add(&tot_primes, st.n);
        atomic_fetch_add(&tot_units, 1);
    }
    return NULL;
}

/* ---------------------------------------------------------------------------
 * setup helpers
 * ------------------------------------------------------------------------- */
static u64 parse_num(const char *s) {     /* 123, 1e14, 2.5e14, 2^50 */
    const char *c = strchr(s, '^');
    if (c) {
        u64 b = strtoull(s, NULL, 10), e = strtoull(c + 1, NULL, 10), r = 1;
        while (e--) r *= b;
        return r;
    }
    if (strpbrk(s, "eE.")) return (u64)strtold(s, NULL);
    return strtoull(s, NULL, 10);
}

/* par/j for TARGETS: b / BASES[j] must be 1 or an earlier target */
static void init_targets(void) {
    for (int t = 0; t < NT; t++) {
        int b = TARGETS[t].b, par = -2, j;
        for (j = 0; j < NB && par == -2; j++) {
            if (b % BASES[j]) continue;
            int rest = b / BASES[j];
            if (rest == 1) par = -1;
            for (int u = 0; u < t; u++)
                if (TARGETS[u].b == rest) par = u;
        }
        int v = 1;                                     /* e[] must describe b */
        for (int k = 0; k < NB; k++)
            for (int i = 0; i < TARGETS[t].e[k]; i++) v *= BASES[k];
        if (par == -2 || v != b) { fprintf(stderr, "bad target table at b=%d\n", b); exit(1); }
        TARGETS[t].par = par;
        TARGETS[t].j = j - 1;
    }
}

static void init_tables(void) {
    init_targets();
    for (int j = 0; j < NB; j++) {
        double c = 1;
        for (int d = 0; d < 8; d++) CT[j][d] = c, c *= BASES[j];
    }
    init_qr();
}

static int is_perfect_power(u64 n) {
    for (int k = 2; (1ULL << k) <= n; k++) {
        u64 r = (u64)llround(pow((double)n, 1.0 / k));
        for (u64 s = r ? r - 1 : 0; s <= r + 1; s++) {
            u64 v = 1;
            int i;
            for (i = 0; i < k && v <= n; i++) v *= s;
            if (i == k && v == n && s > 1) return 1;
        }
    }
    return 0;
}

static void init_smooth(u64 smax) {
    nsm = 0;
    if (!smax) return;
    int cap = 1 << 16;
    smv = malloc(cap * sizeof *smv);
    smpar = malloc(cap * sizeof *smpar);
    smpj = malloc(cap * sizeof *smpj);
    smrep = malloc(cap);
    for (u64 n = 1; n <= smax; n++) {
        u64 m = n;
        int spf = -1;
        for (int j = NB - 1; j >= 0; j--)
            while (m % BASES[j] == 0) m /= BASES[j], spf = j;
        if (m != 1) continue;
        if (nsm == cap) { fprintf(stderr, "too many smooth bases\n"); exit(1); }
        smv[nsm] = n;
        smpj[nsm] = spf;
        smpar[nsm] = 0;
        if (n > 1) {                      /* parent = n / smallest prime factor */
            u64 par = n / BASES[spf];
            int lo = 0, hi = nsm - 1;
            while (lo < hi) { int mid = (lo + hi) / 2; if (smv[mid] < par) lo = mid + 1; else hi = mid; }
            smpar[nsm] = lo;
        }
        int is_target = 0;
        for (int t = 0; t < NT; t++) is_target |= (u64)TARGETS[t].b == n;
        smrep[nsm] = n > 1 && !is_target && !is_perfect_power(n);
        nsm++;
    }
}

/* ---------------------------------------------------------------------------
 * self-test and benchmark
 * ------------------------------------------------------------------------- */
#ifdef HAVE_GMP
static void fq_gmp(u64 P, u64 q[NB]) {
    mpz_t r, b, e, N;
    mpz_inits(r, b, e, N, NULL);
    mpz_set_ui(N, P);
    mpz_mul(N, N, N);
    mpz_set_ui(e, P - 1);
    for (int j = 0; j < NB; j++) {
        mpz_set_ui(b, BASES[j]);
        mpz_powm(r, b, e, N);
        mpz_sub_ui(r, r, 1);
        mpz_divexact_ui(r, r, P);
        q[j] = mpz_get_ui(r);
    }
    mpz_clears(r, b, e, N, NULL);
}
#endif

/* compare fp, int (and GMP) on n consecutive primes from start */
static int test_block(u64 start, u64 n, u64 gmp_every) {
    u64 *pr = primesieve_generate_n_primes(n, start, UINT64_PRIMES);
    int fails = 0;
    for (u64 i = 0; i + 1 < n; i += 2) {
        u64 qf[2][NB], qm[NB];
        if (pr[i + 1] > FP_MAXP) break;
        int bad = fq_pair(pr[i], pr[i + 1], qf[0], qf[1]);
        if (bad) { printf("  legendre fail (fp) near %" PRIu64 "\n", pr[i]); fails++; }
        for (int L = 0; L < 2; L++) {
            u64 p = pr[i + L];
            if (fq_mont(p, qm) || memcmp(qm, qf[L], sizeof qm)) {
                if (fails++ < 5) printf("  fp/int mismatch at %" PRIu64 "\n", p);
            }
#ifdef HAVE_GMP
            if (gmp_every && (i / 2) % gmp_every == 0) {
                u64 qg[NB];
                fq_gmp(p, qg);
                if (memcmp(qg, qm, sizeof qm) && fails++ < 5) printf("  int/gmp mismatch at %" PRIu64 "\n", p);
            }
#else
            (void)gmp_every;
#endif
        }
    }
    primesieve_free(pr);
    return fails;
}

static const struct { int b; u64 p; } KNOWN[] = {
    {2, 1093}, {2, 3511}, {3, 11}, {3, 1006003}, {5, 2}, {5, 20771}, {5, 40487}, {5, 53471161},
    {5, 1645333507}, {5, 6692367337}, {5, 188748146801}, {6, 66161}, {6, 534851}, {6, 3152573},
    {7, 5}, {7, 491531}, {10, 3}, {10, 487}, {10, 56598313}, {12, 2693}, {12, 123653},
    {13, 2}, {13, 863}, {13, 1747591}, {14, 29}, {14, 353}, {14, 7596952219},
    {15, 29131}, {15, 119327070011}, {17, 2}, {17, 3}, {17, 46021}, {17, 48947},
    {17, 478225523351}, {18, 5}, {18, 7}, {18, 37}, {18, 331}, {18, 33923}, {18, 1284043},
    {19, 3}, {19, 7}, {19, 13}, {19, 43}, {19, 137}, {19, 63061489}, {20, 281}, {20, 46457},
    {20, 9377747}, {20, 122959073}, {22, 13}, {22, 673}, {22, 1595813}, {22, 492366587},
    {22, 9809862296159}, {23, 13}, {23, 2481757}, {23, 13703077}, {23, 15546404183},
    {23, 2549536629329}, {26, 3}, {26, 5}, {26, 71}, {26, 486999673}, {26, 6695256707},
    {30, 7}, {30, 160541}, {30, 94727075783}, {30, 303632117562967},
};
#define NKNOWN ((int)(sizeof KNOWN / sizeof KNOWN[0]))

static int selftest(void) {
    int fails = 0;
    printf("selftest: fp vs int path%s\n",
#ifdef HAVE_GMP
           " vs GMP"
#else
           " (no GMP)"
#endif
    );
    struct { u64 start, n; } blocks[] = {
        {29, 2000000}, {1ULL << 32, 200000}, {1ULL << 40, 200000}, {1ULL << 45, 200000},
        {1ULL << 48, 200000}, {(1ULL << 49) + (1ULL << 48), 200000}, {FP_MAXP - 20000000000ULL, 400000},
    };
    for (size_t i = 0; i < sizeof blocks / sizeof blocks[0]; i++) {
        int f = test_block(blocks[i].start, blocks[i].n, 16);
        printf("  %8" PRIu64 " primes from %-17" PRIu64 " %s\n", blocks[i].n, blocks[i].start, f ? "FAIL" : "ok");
        fails += f;
    }
    /* every known term must be found by the search pipeline itself */
    FILE *saved = LOG;
    char *buf = NULL;
    size_t len = 0;
    LOG = open_memstream(&buf, &len);
    for (int i = 0; i < NKNOWN; i++) {     /* each distinct p once (KNOWN is sorted by b) */
        int seen = 0;
        for (int k = 0; k < i; k++) seen |= KNOWN[k].p == KNOWN[i].p;
        ustat_t st = {0, 0, 0};
        if (!seen) do_range(KNOWN[i].p, KNOWN[i].p + 1, &st);
    }
    fclose(LOG);
    LOG = saved;
    int found = 0;
    for (int i = 0; i < NKNOWN; i++) {
        char want[64];
        snprintf(want, sizeof want, "H %d %" PRIu64 "\n", KNOWN[i].b, KNOWN[i].p);
        if (strstr(buf, want)) found++;
        else printf("  MISSING known term b=%d p=%" PRIu64 "\n", KNOWN[i].b, KNOWN[i].p);
    }
    int nh = 0;
    for (char *s = buf; (s = strstr(s, "H ")); s++) nh++;
    printf("  known terms found: %d/%d (hit lines %d)\n", found, NKNOWN, nh);
    fails += (found != NKNOWN) + (nh != NKNOWN);
    free(buf);
    printf("selftest %s\n", fails ? "FAILED" : "passed");
    return fails != 0;
}

static void bench(u64 start) {
    u64 n = 1000000;
    u64 *pr = primesieve_generate_n_primes(n, start, UINT64_PRIMES);
    u64 q[2][NB], sink = 0;
    double t = now();
    for (u64 i = 0; i + 1 < n; i += 2) {
        fq_pair(pr[i], pr[i + 1], q[0], q[1]);
        sink += q[0][0] + q[1][8];
    }
    double tf = (now() - t) / n;
    t = now();
    for (u64 i = 0; i < n / 8; i++) { fq_mont(pr[i], q[0]); sink += q[0][3]; }
    double tm = (now() - t) / (n / 8);
    printf("p ~ %.3e: fp %.1f ns/prime, int %.1f ns/prime  (%" PRIu64 ")\n", (double)start, tf * 1e9, tm * 1e9, sink & 1);
    primesieve_free(pr);
}

/* units already in the log are done */
static void read_log(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f) return;
    char line[512];
    while (fgets(line, sizeof line, f)) {
        size_t L = strlen(line);
        if (L == 0 || line[L - 1] != '\n') break;        /* only complete lines */
        u64 k, lo, hi;
        if (line[0] == 'U' && sscanf(line + 1, "%" SCNu64 " %" SCNu64 " %" SCNu64, &k, &lo, &hi) == 3)
            hs_add(&done_set, ukey(lo, hi));
    }
    fclose(f);
}

int main(int argc, char **argv) {
    const char *logfn = NULL;
    int opt;
    init_tables();
    while ((opt = getopt(argc, argv, "t:u:o:q:n:s:c:TB")) != -1) {
        switch (opt) {
        case 't': NTHREADS = atoi(optarg); break;
        case 'u': UNIT = parse_num(optarg); break;
        case 'o': logfn = optarg; break;
        case 'q': QUEUE = optarg; break;
        case 'n': NEAR = atoi(optarg); break;
        case 's': SMAX = parse_num(optarg); break;
        case 'c': CHECK = parse_num(optarg); break;
        case 'T': LOG = stdout; return selftest();
        case 'B': bench(optind < argc ? parse_num(argv[optind]) : 500000000000000ULL); return 0;
        default:
            fprintf(stderr, "usage: wief [-t threads] [-u unit=1e10] [-o log] [-n near=100] [-s smoothmax] [-c check=4096] LO HI\n"
                            "       wief [options] -q QUEUEFILE -o log     (queue mode: lines \"lo hi\", then \"end\")\n"
                            "       wief -T   self-test;   wief -B [p]   benchmark\n");
            return 2;
        }
    }
    if (UNIT == 0 || (!QUEUE && argc - optind != 2) || (QUEUE && argc - optind != 0)) {
        fprintf(stderr, "need LO HI, or -q QUEUEFILE (wief -h for usage)\n");
        return 2;
    }
    if (!QUEUE) {
        LO = parse_num(argv[optind]);
        HI = parse_num(argv[optind + 1]);
        if (HI <= LO || HI > INT_MAXP) { fprintf(stderr, "bad range\n"); return 2; }
    }
    if (NTHREADS <= 0) NTHREADS = (int)sysconf(_SC_NPROCESSORS_ONLN);
    init_smooth(SMAX);
    if (logfn) {
        read_log(logfn);
        LOG = fopen(logfn, "a+");
        if (!LOG) { perror(logfn); return 1; }
        if (fseek(LOG, -1, SEEK_END) == 0 && fgetc(LOG) != '\n') fputc('\n', LOG);   /* torn line */
        fseek(LOG, 0, SEEK_END);
    } else LOG = stdout;
    if (QUEUE) read_queue();
    else add_range(LO, HI), end_seen = 1;
    char host[256] = "?";
    gethostname(host, sizeof host);
    time_t tt = time(NULL);
    char ts[64];
    strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", localtime(&tt));
    if (QUEUE)
        logf_("# wief queue=%s UNIT=%" PRIu64 " done=%zu threads=%d near=%d smooth=%" PRIu64 " (%d) check=%" PRIu64 " host=%s start=%s\n",
              QUEUE, UNIT, done_set.n, NTHREADS, NEAR, SMAX, nsm ? nsm - 1 : 0, CHECK, host, ts);
    else
        logf_("# wief LO=%" PRIu64 " HI=%" PRIu64 " UNIT=%" PRIu64 " units=%zu (done %zu) threads=%d near=%d smooth=%" PRIu64 " (%d) check=%" PRIu64 " host=%s start=%s\n",
              LO, HI, UNIT, n_items, done_set.n, NTHREADS, NEAR, SMAX, nsm ? nsm - 1 : 0, CHECK, host, ts);
    pthread_t th[NTHREADS];
    double t0 = now();
    for (int i = 0; i < NTHREADS; i++) pthread_create(&th[i], NULL, worker, NULL);
    for (int i = 0; i < NTHREADS; i++) pthread_join(th[i], NULL);
    double el = now() - t0;
    tt = time(NULL);
    strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", localtime(&tt));
    if (atomic_load(&failed)) {
        logf_("# FAILED end=%s\n", ts);
        return 1;
    }
    logf_("# finished units=%" PRIu64 " primes=%" PRIu64 " secs=%.1f rate=%.3gM/s end=%s\n", (u64)atomic_load(&tot_units),
          (u64)atomic_load(&tot_primes), el, atomic_load(&tot_primes) / el / 1e6, ts);
    return 0;
}
