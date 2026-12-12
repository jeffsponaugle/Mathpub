/*
 * a248757.c - sieve + PRP search for primes in the pentanacci sequence
 *             (OEIS A248757, and A105756 = the same indices minus 3).
 *
 * WHAT IS SEARCHED
 *   P(n) = Fibonacci 5-step ("pentanacci") numbers, A001591:
 *       P(0) = P(1) = P(2) = P(3) = 0,  P(4) = 1,
 *       P(n) = P(n-1) + P(n-2) + P(n-3) + P(n-4) + P(n-5)      (n >= 5).
 *   A248757 lists the n for which P(n) is prime:
 *       6, 10, 11, 28, 149, 172, 185, 754, 815, 1510, 1594, 3160, 3755,
 *       10654, 12743, 71807, 155957, 642083, ...   (a(19) > 7*10^5)
 *   P(n) ~ c * alpha^n with alpha = 1.9659482366..., i.e. 0.975227*n bits
 *   (0.293572*n decimal digits): every candidate past 7*10^5 is a
 *   200,000+ digit number that needs a full Fermat test.
 *
 * PIPELINE
 *   1. sieve (-S): mark every n in [N1, N2) for which some prime q < B
 *      divides P(n), and write the unmarked n ("survivors") to a file.
 *   2. PRP  (-P): Fermat-test the survivors in increasing n with GMP.
 *      gwprp.c does the same test with gwnum (x86 only), which is several
 *      times faster at these sizes; this GMP path is the portable fallback
 *      and the reference the selftest checks against.
 *
 * SIEVE MATHEMATICS
 *   f(x) = x^5 - x^4 - x^3 - x^2 - x - 1 is the characteristic polynomial.
 *   Since x^n = x^(n-1) + ... + x^(n-5) (mod f), the coefficient of x^4 in
 *   (x^n mod f) obeys the pentanacci recurrence, and for n = 0..4 it is
 *   0,0,0,0,1. Hence
 *           P(n) = [x^4] (x^n mod f)          (Fiduccia's method),
 *   which gives P(N1), ..., P(N1+5) mod q in O(log N1) polynomial squarings.
 *   From there the sieve walks forward with
 *           P(n) = 2 P(n-1) - P(n-6)          (n >= 6)
 *   (the recurrence at n minus the recurrence at n-1): one doubling, one
 *   subtraction and two conditional subtractions per step, no multiplies.
 *   Every prime q costs (N2 - N1) such steps. SIMD lanes run 8 (AVX2) or
 *   4 (NEON) primes side by side, and 2-4 independent lane groups are
 *   interleaved to hide the serial dependency of P(n) on P(n-1). There is
 *   no cheaper way to find the zeros: P(n) mod q is periodic, but the period
 *   is the order of the companion matrix mod q (up to ~q^5), far longer
 *   than the range for all but tiny q.
 *
 *   q = 2 is done in closed form: P(n) = 2P(n-1) - P(n-6) == P(n-6) (mod 2)
 *   so P(n) mod 2 has period 6 (0,0,0,0,1,1) and P(n) is odd iff
 *   n == 4 or 5 (mod 6). Only n = 6 (P(6) = 2) is prime with n == 0.
 *
 *   A mark means q | P(n) with q < B; that proves P(n) composite only when
 *   P(n) > q, which holds for every n >= 32 (P(32) > 2^32), so the sieve
 *   refuses ranges starting below 64.
 *
 * PRP TEST
 *   Base-3 Fermat test 3^(N-1) == 1 (mod N) via mpz_powm; a number that
 *   passes is confirmed with mpz_probab_prime_p (BPSW). P(n) is built with
 *   Fiduccia's method in big integers (~30 n-bit multiplications, under a
 *   second), negligible next to the test itself.
 *
 * USAGE
 *   a248757 -T [-t thr]                         selftest
 *   a248757 -S -s N1 -e N2 -B B [-t thr] [-c ckpt] [-o survivors]
 *   a248757 -P survivors [-s N1] [-e N2] [-t thr] [-c ckpt] [-v]
 *   a248757 -n n [-q | -v]                      print P(n) (-q: size only,
 *                                               -v: base-3 Fermat RES64)
 *
 * Build: see Makefile (needs GMP and primesieve >= 11).
 */
#define _GNU_SOURCE
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include <gmp.h>
#include <primesieve.h>

#if defined(__AVX2__)
#include <immintrin.h>
#define SIMD_NAME "AVX2"
#elif defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#define SIMD_NAME "NEON"
#else
#define SIMD_NAME "scalar"
#endif

typedef unsigned __int128 u128;

/* log(alpha), alpha = real root of f: P(n) has about n*LOG_ALPHA nats. */
#define LOG_ALPHA 0.67597614006480430
#define EULER_GAMMA 0.57721566490153286

static const uint64_t KNOWN[] = {6, 10, 11, 28, 149, 172, 185, 754, 815, 1510,
                                 1594, 3160, 3755, 10654, 12743, 71807,
                                 155957, 642083};
#define NKNOWN (sizeof KNOWN / sizeof KNOWN[0])

static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void die(const char *msg)
{
    fprintf(stderr, "a248757: %s\n", msg);
    exit(1);
}

/* ------------------------------------------------------------------ */
/* Pentanacci numbers modulo a prime q < 2^62 (Fiduccia).              */

/* r <- r^2 mod (f, q); coefficients r[0..4] in [0, q). */
static void poly_sqr_mod(uint64_t r[5], uint64_t q)
{
    uint64_t e[9];
    if (q < (1ull << 32)) {
        /* products < 2^64: reduce each one, sums stay < 10q < 2^36 */
        uint64_t d[9] = {0};
        for (int i = 0; i < 5; i++) {
            d[2 * i] += r[i] * r[i] % q;
            for (int j = i + 1; j < 5; j++)
                d[i + j] += 2 * (r[i] * r[j] % q);
        }
        for (int k = 0; k < 9; k++)
            e[k] = d[k] % q;
    } else {
        /* products < 2^124; a coefficient sums at most 2+2+1 of them */
        u128 d[9] = {0};
        for (int i = 0; i < 5; i++) {
            d[2 * i] += (u128)r[i] * r[i];
            for (int j = i + 1; j < 5; j++)
                d[i + j] += 2 * ((u128)r[i] * r[j]);
        }
        for (int k = 0; k < 9; k++)
            e[k] = (uint64_t)(d[k] % q);
    }
    /* fold x^8..x^5 down with x^5 = x^4 + x^3 + x^2 + x + 1 */
    for (int k = 8; k >= 5; k--) {
        uint64_t t = e[k];
        for (int i = 1; i <= 5; i++) {
            uint64_t s = e[k - i] + t;
            e[k - i] = s >= q ? s - q : s;
        }
    }
    memcpy(r, e, 5 * sizeof *r);
}

/* r <- x * r mod (f, q) */
static void poly_mulx_mod(uint64_t r[5], uint64_t q)
{
    uint64_t t = r[4];
    r[4] = r[3];
    r[3] = r[2];
    r[2] = r[1];
    r[1] = r[0];
    r[0] = 0;
    for (int i = 0; i < 5; i++) {
        uint64_t s = r[i] + t;
        r[i] = s >= q ? s - q : s;
    }
}

/* w[j] = P(n0 + j) mod q for j = 0..5.  q >= 2, q < 2^62. */
static void pent_window(uint64_t n0, uint64_t q, uint64_t w[6])
{
    uint64_t r[5] = {1, 0, 0, 0, 0}; /* x^0 */
    if (n0) {
        r[0] = 0;
        r[1] = 1; /* x^1, then left-to-right binary powering */
        for (int b = 62 - __builtin_clzll(n0); b >= 0; b--) {
            poly_sqr_mod(r, q);
            if ((n0 >> b) & 1)
                poly_mulx_mod(r, q);
        }
    }
    for (int j = 0; j < 6; j++) {
        w[j] = r[4];
        poly_mulx_mod(r, q);
    }
}

/* ------------------------------------------------------------------ */
/* Pentanacci numbers exactly (GMP, Fiduccia).                         */

/* N <- P(n). */
static void pent_mpz(mpz_t N, uint64_t n)
{
    mpz_t r[5], d[9], t;
    for (int i = 0; i < 5; i++)
        mpz_init(r[i]);
    for (int i = 0; i < 9; i++)
        mpz_init(d[i]);
    mpz_init(t);
    mpz_set_ui(r[0], 1); /* x^0 */
    if (n) {
        mpz_set_ui(r[0], 0);
        mpz_set_ui(r[1], 1);
        for (int b = 62 - __builtin_clzll(n); b >= 0; b--) {
            /* square: d[k] = sum_{i+j=k} r_i r_j */
            for (int k = 0; k < 9; k++)
                mpz_set_ui(d[k], 0);
            for (int i = 0; i < 5; i++) {
                mpz_mul(t, r[i], r[i]);
                mpz_add(d[2 * i], d[2 * i], t);
                for (int j = i + 1; j < 5; j++) {
                    mpz_mul(t, r[i], r[j]);
                    mpz_addmul_ui(d[i + j], t, 2);
                }
            }
            for (int k = 8; k >= 5; k--)
                for (int i = 1; i <= 5; i++)
                    mpz_add(d[k - i], d[k - i], d[k]);
            for (int i = 0; i < 5; i++)
                mpz_swap(r[i], d[i]);
            if ((n >> b) & 1) { /* multiply by x */
                mpz_swap(t, r[4]);
                mpz_swap(r[4], r[3]);
                mpz_swap(r[3], r[2]);
                mpz_swap(r[2], r[1]);
                mpz_swap(r[1], r[0]);
                mpz_set_ui(r[0], 0);
                for (int i = 0; i < 5; i++)
                    mpz_add(r[i], r[i], t);
            }
        }
    }
    mpz_set(N, r[4]);
    for (int i = 0; i < 5; i++)
        mpz_clear(r[i]);
    for (int i = 0; i < 9; i++)
        mpz_clear(d[i]);
    mpz_clear(t);
}

/* ------------------------------------------------------------------ */
/* SIMD sieve kernels.                                                  */
/*                                                                      */
/* A batch is K*W primes: K interleaved vectors of W lanes. State per   */
/* vector: s0..s5 = P(n..n+5) mod q. One group of 6 steps advances n    */
/* by 6 in place:  s_j <- 2*s_{j-1} - s_j  (s_{-1} = new s5's          */
/* predecessor, i.e. the old s5 for j = 0).                             */
/*                                                                      */
/* step(e, a) = 2e - a mod q.  32-bit lanes: u = e - a, brought into    */
/* [0, q) by u = min(u, u + q) (unsigned wrap makes the wrong one huge), */
/* then t = u + e in [0, 2q) and t = min(t, t - q); needs 2q <= 2^32,    */
/* i.e. q < 2^31.  64-bit lanes: t = 2e + (q - a) in [1, 3q), then two   */
/* conditional subtractions of q via a signed compare (q < 2^61).        */

#define LIM32 (1ull << 31)
#define LIM64 (1ull << 61)

#if defined(__AVX2__)
#define K32 2
#define W32 8
#define K64 2
#define W64 4
typedef __m256i v32;
typedef __m256i v64;
#define LD(p) _mm256_loadu_si256((const __m256i *)(p))
#define ST(p, v) _mm256_storeu_si256((__m256i *)(p), (v))
static inline v32 step32(v32 e, v32 a, v32 q)
{
    v32 u = _mm256_sub_epi32(e, a);
    u = _mm256_min_epu32(u, _mm256_add_epi32(u, q));
    v32 t = _mm256_add_epi32(u, e);
    return _mm256_min_epu32(t, _mm256_sub_epi32(t, q));
}
static inline v32 min32(v32 a, v32 b) { return _mm256_min_epu32(a, b); }
static inline int anyzero32(v32 m)
{
    return _mm256_movemask_epi8(
               _mm256_cmpeq_epi32(m, _mm256_setzero_si256())) != 0;
}
static inline v64 red64(v64 t, v64 q)
{
    v64 u = _mm256_sub_epi64(t, q); /* negative (as signed) iff t < q */
    v64 neg = _mm256_cmpgt_epi64(_mm256_setzero_si256(), u);
    return _mm256_blendv_epi8(u, t, neg);
}
static inline v64 step64(v64 e, v64 a, v64 q)
{
    v64 t = _mm256_add_epi64(_mm256_add_epi64(e, e), _mm256_sub_epi64(q, a));
    return red64(red64(t, q), q);
}
static inline v64 zacc64(v64 acc, v64 x)
{
    return _mm256_or_si256(acc,
                           _mm256_cmpeq_epi64(x, _mm256_setzero_si256()));
}
static inline v64 zero64(void) { return _mm256_setzero_si256(); }
static inline int anyset64(v64 m) { return !_mm256_testz_si256(m, m); }

#elif defined(__aarch64__) && defined(__ARM_NEON)
#define K32 4
#define W32 4
#define K64 4
#define W64 2
typedef uint32x4_t v32;
typedef uint64x2_t v64;
#define LD32(p) vld1q_u32(p)
#define ST32(p, v) vst1q_u32((p), (v))
#define LD64(p) vld1q_u64(p)
#define ST64(p, v) vst1q_u64((p), (v))
static inline v32 step32(v32 e, v32 a, v32 q)
{
    v32 u = vsubq_u32(e, a);
    u = vminq_u32(u, vaddq_u32(u, q));
    v32 t = vaddq_u32(u, e);
    return vminq_u32(t, vsubq_u32(t, q));
}
static inline v32 min32(v32 a, v32 b) { return vminq_u32(a, b); }
static inline int anyzero32(v32 m) { return vminvq_u32(m) == 0; }
static inline v64 red64(v64 t, v64 q)
{
    return vbslq_u64(vcgtq_u64(q, t), t, vsubq_u64(t, q));
}
static inline v64 step64(v64 e, v64 a, v64 q)
{
    v64 t = vaddq_u64(vaddq_u64(e, e), vsubq_u64(q, a));
    return red64(red64(t, q), q);
}
static inline v64 zacc64(v64 acc, v64 x)
{
    return vorrq_u64(acc, vceqq_u64(x, vdupq_n_u64(0)));
}
static inline v64 zero64(void) { return vdupq_n_u64(0); }
static inline int anyset64(v64 m)
{
    return vmaxvq_u32(vreinterpretq_u32_u64(m)) != 0;
}

#else /* portable scalar fallback */
#define K32 4
#define W32 1
#define K64 4
#define W64 1
typedef uint32_t v32;
typedef uint64_t v64;
static inline v32 step32(v32 e, v32 a, v32 q)
{
    uint32_t u = e - a;
    u = u < u + q ? u : u + q;
    uint32_t t = u + e;
    return t >= q ? t - q : t;
}
static inline v32 min32(v32 a, v32 b) { return a < b ? a : b; }
static inline int anyzero32(v32 m) { return m == 0; }
static inline v64 step64(v64 e, v64 a, v64 q)
{
    uint64_t t = e + e + (q - a);
    t = t >= q ? t - q : t;
    return t >= q ? t - q : t;
}
static inline v64 zacc64(v64 acc, v64 x) { return acc | (x == 0); }
static inline v64 zero64(void) { return 0; }
static inline int anyset64(v64 m) { return m != 0; }
#endif

#if defined(__AVX2__)
#define LD32 LD
#define ST32 ST
#define LD64 LD
#define ST64 ST
#elif !(defined(__aarch64__) && defined(__ARM_NEON))
#define LD32(p) (*(p))
#define ST32(p, v) (*(p) = (v))
#define LD64(p) (*(p))
#define ST64(p, v) (*(p) = (v))
#endif

#define NB32 (K32 * W32)
#define NB64 (K64 * W64)

/* ------------------------------------------------------------------ */
/* Sieve state and driver.                                             */

typedef struct {
    uint64_t N1, N2;           /* range [N1, N2) */
    uint64_t G;                /* 6-step groups: the kernels cover [N1, N1+6G) */
    uint64_t nbits;            /* 6G */
    _Atomic uint64_t *bm;      /* bit i: some sieving prime divides P(N1+i) */
    uint64_t plo, phi;         /* sieve the primes q in [plo, phi] */
    uint64_t width;            /* prime-range width of one work unit */
    uint64_t nchunks;
    _Atomic uint64_t next;     /* next work unit to hand out */
    _Atomic unsigned char *done;
    _Atomic uint64_t nprimes;  /* primes finished (for the status line) */
    _Atomic uint64_t nmarks;   /* zeros found, duplicates included */
} sieve_t;

static inline void mark(sieve_t *S, uint64_t n)
{
    uint64_t i = n - S->N1;
    if (i < S->nbits)
        atomic_fetch_or_explicit(&S->bm[i >> 6], 1ull << (i & 63),
                                 memory_order_relaxed);
    atomic_fetch_add_explicit(&S->nmarks, 1, memory_order_relaxed);
}

/* Sieve NB32 primes, all < LIM32, over the whole range. */
static void batch32(sieve_t *S, const uint64_t *q)
{
    uint32_t qq[NB32], init[6][NB32];
    for (int i = 0; i < NB32; i++) {
        uint64_t w[6];
        pent_window(S->N1, q[i], w);
        qq[i] = (uint32_t)q[i];
        for (int j = 0; j < 6; j++) {
            init[j][i] = (uint32_t)w[j];
            if (w[j] == 0)
                mark(S, S->N1 + j);
        }
    }
    v32 Q[K32], s0[K32], s1[K32], s2[K32], s3[K32], s4[K32], s5[K32];
    for (int c = 0; c < K32; c++) {
        Q[c] = LD32(qq + c * W32);
        s0[c] = LD32(init[0] + c * W32);
        s1[c] = LD32(init[1] + c * W32);
        s2[c] = LD32(init[2] + c * W32);
        s3[c] = LD32(init[3] + c * W32);
        s4[c] = LD32(init[4] + c * W32);
        s5[c] = LD32(init[5] + c * W32);
    }
    uint64_t n = S->N1;
    for (uint64_t g = 1; g < S->G; g++) {
        n += 6;
        for (int c = 0; c < K32; c++) s0[c] = step32(s5[c], s0[c], Q[c]);
        for (int c = 0; c < K32; c++) s1[c] = step32(s0[c], s1[c], Q[c]);
        for (int c = 0; c < K32; c++) s2[c] = step32(s1[c], s2[c], Q[c]);
        for (int c = 0; c < K32; c++) s3[c] = step32(s2[c], s3[c], Q[c]);
        for (int c = 0; c < K32; c++) s4[c] = step32(s3[c], s4[c], Q[c]);
        for (int c = 0; c < K32; c++) s5[c] = step32(s4[c], s5[c], Q[c]);
        v32 m = min32(min32(s0[0], s1[0]), min32(s2[0], s3[0]));
        m = min32(m, min32(s4[0], s5[0]));
        for (int c = 1; c < K32; c++) {
            m = min32(m, min32(s0[c], s1[c]));
            m = min32(m, min32(s2[c], s3[c]));
            m = min32(m, min32(s4[c], s5[c]));
        }
        if (__builtin_expect(anyzero32(m), 0)) {
            uint32_t v[6][NB32];
            for (int c = 0; c < K32; c++) {
                ST32(v[0] + c * W32, s0[c]);
                ST32(v[1] + c * W32, s1[c]);
                ST32(v[2] + c * W32, s2[c]);
                ST32(v[3] + c * W32, s3[c]);
                ST32(v[4] + c * W32, s4[c]);
                ST32(v[5] + c * W32, s5[c]);
            }
            for (int j = 0; j < 6; j++)
                for (int i = 0; i < NB32; i++)
                    if (v[j][i] == 0)
                        mark(S, n + j);
        }
    }
}

/* Sieve NB64 primes, all in [LIM32, LIM64), over the whole range. */
static void batch64(sieve_t *S, const uint64_t *q)
{
    uint64_t qq[NB64], init[6][NB64];
    for (int i = 0; i < NB64; i++) {
        uint64_t w[6];
        pent_window(S->N1, q[i], w);
        qq[i] = q[i];
        for (int j = 0; j < 6; j++) {
            init[j][i] = w[j];
            if (w[j] == 0)
                mark(S, S->N1 + j);
        }
    }
    v64 Q[K64], s0[K64], s1[K64], s2[K64], s3[K64], s4[K64], s5[K64];
    for (int c = 0; c < K64; c++) {
        Q[c] = LD64(qq + c * W64);
        s0[c] = LD64(init[0] + c * W64);
        s1[c] = LD64(init[1] + c * W64);
        s2[c] = LD64(init[2] + c * W64);
        s3[c] = LD64(init[3] + c * W64);
        s4[c] = LD64(init[4] + c * W64);
        s5[c] = LD64(init[5] + c * W64);
    }
    uint64_t n = S->N1;
    for (uint64_t g = 1; g < S->G; g++) {
        n += 6;
        for (int c = 0; c < K64; c++) s0[c] = step64(s5[c], s0[c], Q[c]);
        for (int c = 0; c < K64; c++) s1[c] = step64(s0[c], s1[c], Q[c]);
        for (int c = 0; c < K64; c++) s2[c] = step64(s1[c], s2[c], Q[c]);
        for (int c = 0; c < K64; c++) s3[c] = step64(s2[c], s3[c], Q[c]);
        for (int c = 0; c < K64; c++) s4[c] = step64(s3[c], s4[c], Q[c]);
        for (int c = 0; c < K64; c++) s5[c] = step64(s4[c], s5[c], Q[c]);
        v64 m = zero64();
        for (int c = 0; c < K64; c++) {
            m = zacc64(m, s0[c]);
            m = zacc64(m, s1[c]);
            m = zacc64(m, s2[c]);
            m = zacc64(m, s3[c]);
            m = zacc64(m, s4[c]);
            m = zacc64(m, s5[c]);
        }
        if (__builtin_expect(anyset64(m), 0)) {
            uint64_t v[6][NB64];
            for (int c = 0; c < K64; c++) {
                ST64(v[0] + c * W64, s0[c]);
                ST64(v[1] + c * W64, s1[c]);
                ST64(v[2] + c * W64, s2[c]);
                ST64(v[3] + c * W64, s3[c]);
                ST64(v[4] + c * W64, s4[c]);
                ST64(v[5] + c * W64, s5[c]);
            }
            for (int j = 0; j < 6; j++)
                for (int i = 0; i < NB64; i++)
                    if (v[j][i] == 0)
                        mark(S, n + j);
        }
    }
}

/* Reference: sieve one prime with plain scalar code (selftest only). */
static void sieve_one_scalar(sieve_t *S, uint64_t q)
{
    uint64_t w[6];
    pent_window(S->N1, q, w);
    for (int j = 0; j < 6; j++)
        if (w[j] == 0)
            mark(S, S->N1 + j);
    for (uint64_t i = 6; i < S->nbits; i++) {
        /* P(n) = 2P(n-1) - P(n-6) with w[] as a ring buffer */
        uint64_t e = w[(i - 1) % 6], a = w[i % 6];
        uint64_t t = (uint64_t)(((u128)2 * e + q - a) % q);
        w[i % 6] = t;
        if (t == 0)
            mark(S, S->N1 + i);
    }
}

static void *sieve_worker(void *arg)
{
    sieve_t *S = arg;
    uint64_t b32[NB32], b64[NB64];
    int n32 = 0, n64 = 0;
    primesieve_iterator it;
    primesieve_init(&it);
    for (;;) {
        uint64_t c = atomic_fetch_add(&S->next, 1);
        if (c >= S->nchunks)
            break;
        uint64_t lo = S->plo + c * S->width;
        uint64_t hi = lo + S->width - 1;
        if (hi > S->phi || hi < lo)
            hi = S->phi;
        primesieve_jump_to(&it, lo, hi);
        uint64_t cnt = 0;
        for (;;) {
            uint64_t q = primesieve_next_prime(&it);
            if (q > hi)
                break;
            if (q < 3)
                continue; /* q = 2 is the closed-form mod-6 rule */
            cnt++;
            if (q < LIM32) {
                b32[n32++] = q;
                if (n32 == NB32) {
                    batch32(S, b32);
                    n32 = 0;
                }
            } else {
                b64[n64++] = q;
                if (n64 == NB64) {
                    batch64(S, b64);
                    n64 = 0;
                }
            }
        }
        /* finish this unit before flagging it: pad by repeating a prime */
        if (n32) {
            for (int i = n32; i < NB32; i++)
                b32[i] = b32[n32 - 1];
            batch32(S, b32);
            n32 = 0;
        }
        if (n64) {
            for (int i = n64; i < NB64; i++)
                b64[i] = b64[n64 - 1];
            batch64(S, b64);
            n64 = 0;
        }
        atomic_fetch_add(&S->nprimes, cnt);
        atomic_store(&S->done[c], 1);
    }
    primesieve_free_iterator(&it);
    return NULL;
}

/* Set up S for range [N1, N2), primes [plo, phi]; bitmap zeroed except the
 * closed-form q = 2 marks (P(n) even unless n == 4, 5 mod 6). */
static void sieve_init(sieve_t *S, uint64_t N1, uint64_t N2, uint64_t plo,
                       uint64_t phi, uint64_t width)
{
    memset(S, 0, sizeof *S);
    if (N1 < 64)
        die("sieve ranges must start at n >= 64 (P(n) must exceed q)");
    if (N2 <= N1)
        die("empty range");
    S->N1 = N1;
    S->N2 = N2;
    S->G = (N2 - N1 + 5) / 6;
    S->nbits = 6 * S->G;
    uint64_t words = (S->nbits + 63) / 64;
    S->bm = calloc(words, sizeof *S->bm);
    if (!S->bm)
        die("out of memory");
    for (uint64_t i = 0; i < S->nbits; i++) {
        uint64_t r = (N1 + i) % 6;
        if (r != 4 && r != 5)
            S->bm[i >> 6] |= 1ull << (i & 63);
    }
    S->plo = plo < 3 ? 3 : plo;
    S->phi = phi;
    S->width = width;
    S->nchunks = S->phi >= S->plo ? (S->phi - S->plo) / width + 1 : 0;
    S->done = calloc(S->nchunks ? S->nchunks : 1, 1);
    if (!S->done)
        die("out of memory");
}

static int is_marked(const sieve_t *S, uint64_t n)
{
    uint64_t i = n - S->N1;
    return (S->bm[i >> 6] >> (i & 63)) & 1;
}

/* All primes q < sieved_below are done once units 0..f-1 are done. */
static uint64_t sieve_frontier(sieve_t *S)
{
    uint64_t f = 0;
    while (f < S->nchunks && atomic_load(&S->done[f]))
        f++;
    if (f == S->nchunks)
        return S->phi + 1;
    return S->plo + f * S->width;
}

#define CKPT_MAGIC "a248757-sieve-v1"

static void sieve_save(sieve_t *S, const char *path, uint64_t below)
{
    char tmp[4096];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "wb");
    if (!f) {
        perror(tmp);
        return;
    }
    fprintf(f, "%s %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
            CKPT_MAGIC, S->N1, S->N2, S->nbits, below);
    uint64_t words = (S->nbits + 63) / 64;
    for (uint64_t i = 0; i < words; i++) {
        uint64_t w = atomic_load_explicit(&S->bm[i], memory_order_relaxed);
        fwrite(&w, sizeof w, 1, f);
    }
    if (fflush(f) || fsync(fileno(f)) || fclose(f)) {
        perror(tmp);
        return;
    }
    if (rename(tmp, path))
        perror(path);
}

/* Returns the 'sieved below' bound stored in the checkpoint, or 0 if none. */
static uint64_t sieve_load(sieve_t *S, const char *path)
{
    FILE *f = fopen(path, "rb");
    if (!f)
        return 0;
    char magic[64];
    uint64_t N1, N2, nbits, below;
    if (fscanf(f, "%63s %" SCNu64 " %" SCNu64 " %" SCNu64 " %" SCNu64,
               magic, &N1, &N2, &nbits, &below) != 5 ||
        strcmp(magic, CKPT_MAGIC) || fgetc(f) != '\n')
        die("bad checkpoint header");
    if (N1 != S->N1 || N2 != S->N2 || nbits != S->nbits)
        die("checkpoint is for a different range");
    uint64_t words = (S->nbits + 63) / 64;
    for (uint64_t i = 0; i < words; i++) {
        uint64_t w;
        if (fread(&w, sizeof w, 1, f) != 1)
            die("truncated checkpoint");
        S->bm[i] = w;
    }
    fclose(f);
    return below;
}

/* Heuristic: expected number of primes among the survivors (Mertens:
 * P(no factor < B) ~ e^-gamma / ln B for a random integer). */
static double expected_primes(sieve_t *S, uint64_t below)
{
    double lb = log((double)below), sum = 0;
    for (uint64_t n = S->N1; n < S->N2; n++)
        if (!is_marked(S, n))
            sum += exp(EULER_GAMMA) * lb / (n * LOG_ALPHA);
    return sum;
}

static uint64_t count_survivors(sieve_t *S)
{
    uint64_t c = 0;
    for (uint64_t n = S->N1; n < S->N2; n++)
        c += !is_marked(S, n);
    return c;
}

/* Written to path.tmp and renamed, so a non-empty file is always complete
 * (run_split.sh treats an existing survivor file as a finished sieve). */
static void write_survivors(sieve_t *S, const char *path, uint64_t below)
{
    char tmp[4096];
    int to_stdout = !strcmp(path, "-");
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = to_stdout ? stdout : fopen(tmp, "w");
    if (!f) {
        perror(tmp);
        exit(1);
    }
    fprintf(f, "# A248757 sieve survivors: n in [%" PRIu64 ", %" PRIu64
               "), n == 4,5 (mod 6), no prime q < %" PRIu64
               " divides P(n)\n",
            S->N1, S->N2, below);
    fprintf(f, "# count %" PRIu64 ", expected primes %.3f\n",
            count_survivors(S), expected_primes(S, below));
    for (uint64_t n = S->N1; n < S->N2; n++)
        if (!is_marked(S, n))
            fprintf(f, "%" PRIu64 "\n", n);
    if (to_stdout)
        return;
    if (fflush(f) || fsync(fileno(f)) || fclose(f)) {
        perror(tmp);
        exit(1);
    }
    if (rename(tmp, path)) {
        perror(path);
        exit(1);
    }
}

/* Run the workers until all units are done; status line + checkpoints. */
static void sieve_run(sieve_t *S, int threads, const char *ckpt, int quiet)
{
    pthread_t *tid = malloc(threads * sizeof *tid);
    double t0 = now_sec(), tlast = t0, tsave = t0;
    for (int i = 0; i < threads; i++)
        pthread_create(&tid[i], NULL, sieve_worker, S);
    int tty = isatty(2);
    for (;;) {
        int all = 1;
        for (uint64_t c = 0; c < S->nchunks && all; c++)
            all = atomic_load(&S->done[c]);
        if (all)
            break;
        usleep(200000);
        double t = now_sec();
        if (ckpt && t - tsave >= 60) {
            sieve_save(S, ckpt, sieve_frontier(S));
            tsave = t;
        }
        if (!quiet && t - tlast >= (tty ? 1.0 : 30.0)) {
            tlast = t;
            uint64_t np = atomic_load(&S->nprimes);
            uint64_t fr = sieve_frontier(S);
            double el = t - t0;
            double frac = S->nchunks
                              ? (double)(fr - S->plo) / (S->phi + 1 - S->plo)
                              : 1;
            fprintf(stderr,
                    "%ssieve: q < %.4g done (%.1f%% of range), %" PRIu64
                    " primes, %.3g primes/s, %.3g lane-steps/s, %.0fs%s",
                    tty ? "\r" : "", (double)fr, 100 * frac, np, np / el,
                    np / el * (double)S->nbits, el, tty ? "   " : "\n");
        }
    }
    for (int i = 0; i < threads; i++)
        pthread_join(tid[i], NULL);
    free(tid);
    if (!quiet) {
        double el = now_sec() - t0;
        uint64_t np = atomic_load(&S->nprimes);
        fprintf(stderr,
                "%ssieve: done, %" PRIu64 " primes in %.1fs (%.3g lane-steps/s)\n",
                tty ? "\r" : "", np, el, el > 0 ? np / el * S->nbits : 0);
    }
    if (ckpt)
        sieve_save(S, ckpt, S->phi + 1);
}

/* ------------------------------------------------------------------ */
/* PRP stage (GMP).                                                    */

typedef struct {
    uint64_t *n;              /* candidates, increasing */
    size_t count;
    _Atomic size_t next;
    _Atomic int *state;       /* 0 pending, 1 running, 2 done */
    unsigned char *prp;       /* result: 1 = probable prime */
    double *secs;
    double *tstart;
    int verbose;
} prp_t;

/* Base-3 Fermat test; on a pass (and if confirm), BPSW confirmation.
 * Returns 1 for a (probable) prime. */
static int prp_test(uint64_t n, int confirm, double *secs)
{
    double t0 = now_sec();
    mpz_t N, e, r, b;
    mpz_inits(N, e, r, b, NULL);
    pent_mpz(N, n);
    mpz_sub_ui(e, N, 1);
    mpz_set_ui(b, 3);
    mpz_powm(r, b, e, N);
    int ok = mpz_cmp_ui(r, 1) == 0;
    if (ok && confirm)
        ok = mpz_probab_prime_p(N, 1) > 0;
    mpz_clears(N, e, r, b, NULL);
    *secs = now_sec() - t0;
    return ok;
}

static void *prp_worker(void *arg)
{
    prp_t *T = arg;
    for (;;) {
        size_t i = atomic_fetch_add(&T->next, 1);
        if (i >= T->count)
            break;
        T->tstart[i] = now_sec();
        atomic_store(&T->state[i], 1);
        T->prp[i] = (unsigned char)prp_test(T->n[i], 1, &T->secs[i]);
        atomic_store(&T->state[i], 2);
    }
    return NULL;
}

static uint64_t *read_survivors(const char *path, uint64_t lo, uint64_t hi,
                                size_t *count)
{
    FILE *f = fopen(path, "r");
    if (!f) {
        perror(path);
        exit(1);
    }
    size_t cap = 1024, c = 0;
    uint64_t *v = malloc(cap * sizeof *v);
    char line[256];
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        uint64_t n = strtoull(line, NULL, 10);
        if (n < lo || n >= hi)
            continue;
        if (c && n <= v[c - 1])
            die("survivor file is not strictly increasing");
        if (c == cap)
            v = realloc(v, (cap *= 2) * sizeof *v);
        v[c++] = n;
    }
    fclose(f);
    *count = c;
    return v;
}

/* PRP checkpoint: one line "frontier F" + "hit n" lines. Everything < F
 * (in the survivor list) has been resolved. */
static uint64_t prp_load(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f)
        return 0;
    char line[256];
    uint64_t fr = 0;
    while (fgets(line, sizeof line, f)) {
        uint64_t v;
        if (sscanf(line, "frontier %" SCNu64, &v) == 1)
            fr = v;
    }
    fclose(f);
    return fr;
}

static void prp_save(const char *path, uint64_t frontier, const uint64_t *hits,
                     int nhits)
{
    char tmp[4096];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) {
        perror(tmp);
        return;
    }
    fprintf(f, "frontier %" PRIu64 "\n", frontier);
    for (int i = 0; i < nhits; i++)
        fprintf(f, "hit %" PRIu64 "\n", hits[i]);
    if (fflush(f) || fsync(fileno(f)) || fclose(f)) {
        perror(tmp);
        return;
    }
    rename(tmp, path);
}

/* Test the candidates; returns the number of PRPs. Results go to stdout as
 * "HIT: n" (and "n composite <secs>" lines with -v), in increasing n. */
static int prp_run(uint64_t *cand, size_t count, int threads, const char *ckpt,
                   int verbose, int quiet, uint64_t *hits_out, int maxhits)
{
    prp_t T = {0};
    T.n = cand;
    T.count = count;
    T.state = calloc(count ? count : 1, sizeof *T.state);
    T.prp = calloc(count ? count : 1, 1);
    T.secs = calloc(count ? count : 1, sizeof *T.secs);
    T.tstart = calloc(count ? count : 1, sizeof *T.tstart);
    T.verbose = verbose;
    pthread_t *tid = malloc(threads * sizeof *tid);
    for (int i = 0; i < threads; i++)
        pthread_create(&tid[i], NULL, prp_worker, &T);
    size_t front = 0;
    int nhits = 0;
    uint64_t hits[256];
    double t0 = now_sec(), tlast = t0, tsave = t0, cpu = 0;
    int tty = isatty(2);
    while (front < count) {
        while (front < count && atomic_load(&T.state[front]) == 2) {
            uint64_t n = cand[front];
            cpu += T.secs[front];
            if (T.prp[front]) {
                if (!hits_out) {
                    printf("HIT: %" PRIu64 "\n", n);
                    fflush(stdout);
                }
                if (nhits < 256)
                    hits[nhits++] = n;
                if (hits_out && nhits <= maxhits)
                    hits_out[nhits - 1] = n;
            } else if (verbose) {
                printf("%" PRIu64 " composite %.2fs\n", n, T.secs[front]);
                fflush(stdout);
            }
            front++;
        }
        if (front >= count)
            break;
        usleep(100000);
        double t = now_sec();
        if (ckpt && t - tsave >= 30) {
            prp_save(ckpt, cand[front], hits, nhits);
            tsave = t;
        }
        if (!quiet && t - tlast >= (tty ? 1.0 : 60.0)) {
            tlast = t;
            size_t started = atomic_load(&T.next);
            if (started > count)
                started = count;
            fprintf(stderr,
                    "%sprp: frontier n=%" PRIu64 ", %zu/%zu done, %zu running"
                    ", %d hits, %.0fs%s",
                    tty ? "\r" : "", cand[front], front, count,
                    started - front, nhits, t - t0, tty ? "   " : "\n");
        }
    }
    for (int i = 0; i < threads; i++)
        pthread_join(tid[i], NULL);
    if (ckpt)
        prp_save(ckpt, count ? cand[count - 1] + 1 : 0, hits, nhits);
    if (!quiet)
        fprintf(stderr, "%sprp: %zu tests, %d hits, %.1fs wall, %.1fs cpu\n",
                tty ? "\r" : "", count, nhits, now_sec() - t0, cpu);
    free(tid);
    free((void *)T.state);
    free(T.prp);
    free(T.secs);
    free(T.tstart);
    return nhits;
}

/* ------------------------------------------------------------------ */
/* Selftest.                                                           */

static int selftest(int threads)
{
    int fail = 0;
    double t0 = now_sec();

    /* 1. P(n) exact: Fiduccia vs the plain recurrence, n < 400. */
    {
        mpz_t a[400], x;
        for (int i = 0; i < 400; i++)
            mpz_init(a[i]);
        mpz_init(x);
        mpz_set_ui(a[4], 1);
        for (int i = 5; i < 400; i++)
            for (int j = 1; j <= 5; j++)
                mpz_add(a[i], a[i], a[i - j]);
        for (int i = 0; i < 400; i++) {
            pent_mpz(x, i);
            if (mpz_cmp(x, a[i])) {
                fprintf(stderr, "FAIL: pent_mpz(%d)\n", i);
                fail++;
            }
        }
        /* 2. P(n) mod q windows vs exact values, for q of every size */
        const uint64_t qs[] = {3, 5, 7, 31, 61, 65537, 2147483647ull,
                               1073741789ull, 1073741827ull, 4294967291ull,
                               4294967311ull, 1000000000039ull,
                               2305843009213693951ull, 2305843009213693921ull};
        for (size_t k = 0; k < sizeof qs / sizeof qs[0]; k++)
            for (uint64_t n0 = 0; n0 + 6 < 400; n0 += 37) {
                uint64_t w[6];
                pent_window(n0, qs[k], w);
                for (int j = 0; j < 6; j++)
                    if (mpz_fdiv_ui(a[n0 + j], qs[k]) != w[j]) {
                        fprintf(stderr, "FAIL: window n0=%" PRIu64 " q=%" PRIu64
                                        "\n", n0, qs[k]);
                        fail++;
                    }
            }
        /* known small values of A001591 */
        if (mpz_cmp_ui(a[10], 31) || mpz_cmp_ui(a[11], 61) ||
            mpz_cmp_ui(a[28], 5976577) ||
            mpz_cmp_ui(a[39], 10133171296ull)) {
            fprintf(stderr, "FAIL: A001591 values\n");
            fail++;
        }
        for (int i = 0; i < 400; i++)
            mpz_clear(a[i]);
        mpz_clear(x);
    }
    fprintf(stderr, "selftest: exact/modular values ok (%.1fs)\n",
            now_sec() - t0);

    /* 3. SIMD kernels vs scalar reference on random primes and offsets. */
    {
        srand(12345);
        const uint64_t bases[] = {3, 1000, 1000000, 1073741000ull,
                                  1073741824ull, 2147482000ull,
                                  2147483648ull, 4294966000ull, 5000000000ull,
                                  1000000000000ull, 2305843009213000000ull};
        for (size_t bi = 0; bi < sizeof bases / sizeof bases[0]; bi++) {
            uint64_t N1 = 700000 + (uint64_t)(rand() % 100000);
            uint64_t L = 20000 + rand() % 7;
            /* small primes give many zeros: a strong comparison */
            uint64_t lo = bases[bi], hi = lo + (lo < 1000000 ? 2000 : 400);
            if (hi >= LIM64)
                hi = LIM64 - 1;
            size_t np;
            uint64_t *ps = primesieve_generate_primes(lo, hi, &np, UINT64_PRIMES);
            sieve_t A, B;
            sieve_init(&A, N1, N1 + L, 0, 0, 1);
            sieve_init(&B, N1, N1 + L, 0, 0, 1);
            uint64_t b32[NB32], b64[NB64];
            int n32 = 0, n64 = 0;
            for (size_t i = 0; i < np; i++) {
                uint64_t q = ps[i];
                if (q < 3)
                    continue;
                sieve_one_scalar(&A, q);
                if (q < LIM32) {
                    b32[n32++] = q;
                    if (n32 == NB32) {
                        batch32(&B, b32);
                        n32 = 0;
                    }
                } else {
                    b64[n64++] = q;
                    if (n64 == NB64) {
                        batch64(&B, b64);
                        n64 = 0;
                    }
                }
            }
            if (n32) {
                for (int i = n32; i < NB32; i++)
                    b32[i] = b32[n32 - 1];
                batch32(&B, b32);
            }
            if (n64) {
                for (int i = n64; i < NB64; i++)
                    b64[i] = b64[n64 - 1];
                batch64(&B, b64);
            }
            uint64_t diff = 0, marks = 0;
            for (uint64_t w = 0; w < (A.nbits + 63) / 64; w++) {
                diff += __builtin_popcountll(A.bm[w] ^ B.bm[w]);
                marks += __builtin_popcountll(A.bm[w]);
            }
            if (diff) {
                fprintf(stderr, "FAIL: kernel mismatch q~%" PRIu64 ": %" PRIu64
                                " bits differ\n", lo, diff);
                fail++;
            }
            primesieve_free(ps);
            free(A.bm);
            free(B.bm);
            free(A.done);
            free(B.done);
            (void)marks;
        }
    }
    fprintf(stderr, "selftest: %s kernels match scalar reference (%.1fs)\n",
            SIMD_NAME, now_sec() - t0);

    /* 4. The sieve never removes a known prime index (deep: q < 10^8). */
    for (size_t k = 0; k < NKNOWN; k++) {
        uint64_t n = KNOWN[k];
        if (n < 1000)
            continue;
        sieve_t S;
        sieve_init(&S, n - 3, n + 9, 3, 100000000, 4000000);
        sieve_run(&S, threads, NULL, 1);
        if (is_marked(&S, n)) {
            fprintf(stderr, "FAIL: sieve removed known term %" PRIu64 "\n", n);
            fail++;
        }
        free(S.bm);
        free((void *)S.done);
    }
    fprintf(stderr, "selftest: known terms survive sieving to 1e8 (%.1fs)\n",
            now_sec() - t0);

    /* 5. Full pipeline: all terms below 13000. n < 64 by direct test. */
    {
        uint64_t found[64];
        int nf = 0;
        mpz_t N;
        mpz_init(N);
        for (uint64_t n = 0; n < 64; n++) {
            pent_mpz(N, n);
            if (mpz_probab_prime_p(N, 30))
                found[nf++] = n;
        }
        mpz_clear(N);
        sieve_t S;
        sieve_init(&S, 64, 13000, 3, 1000000, 100000);
        sieve_run(&S, threads, NULL, 1);
        size_t nc = 0;
        uint64_t *cand = malloc(13000 * sizeof *cand);
        for (uint64_t n = 64; n < 13000; n++)
            if (!is_marked(&S, n))
                cand[nc++] = n;
        uint64_t hits[64];
        int nh = prp_run(cand, nc, threads, NULL, 0, 1, hits, 64);
        for (int i = 0; i < nh && nf < 64; i++)
            found[nf++] = hits[i];
        int ok = nf == 15;
        for (int i = 0; ok && i < 15; i++)
            ok = found[i] == KNOWN[i];
        if (!ok) {
            fprintf(stderr, "FAIL: terms below 13000:");
            for (int i = 0; i < nf; i++)
                fprintf(stderr, " %" PRIu64, found[i]);
            fprintf(stderr, "\n");
            fail++;
        }
        fprintf(stderr, "selftest: a(1..15) reproduced from %zu sieve survivors"
                        " of [64, 13000) (%.1fs)\n", nc, now_sec() - t0);
        free(cand);
        free(S.bm);
        free((void *)S.done);
    }

    /* 6. A big known term passes the GMP PRP test, a neighbour fails. */
    {
        double s1, s2;
        int a = prp_test(71807, 0, &s1);
        int b = prp_test(71806, 0, &s2);
        if (!a || b) {
            fprintf(stderr, "FAIL: PRP(71807)=%d PRP(71806)=%d\n", a, b);
            fail++;
        }
        fprintf(stderr, "selftest: P(71807) passes base-3 Fermat (%.1fs), P(71806)"
                        " fails (%.1fs)\n", s1, s2);
    }

    fprintf(stderr, "selftest: %s (%.1fs)\n", fail ? "FAILED" : "all passed",
            now_sec() - t0);
    return fail ? 1 : 0;
}

/* ------------------------------------------------------------------ */

static void usage(void)
{
    fprintf(stderr,
            "usage: a248757 -T [-t threads]\n"
            "       a248757 -S -s N1 -e N2 -B bound [-t thr] [-c ckpt] [-o out] [-w width]\n"
            "       a248757 -P survivors [-s N1] [-e N2] [-t thr] [-c ckpt] [-v]\n"
            "       a248757 -n n [-q | -v]\n");
    exit(2);
}

static uint64_t parse_u64(const char *s)
{
    /* accepts 7e5, 1e10, 2^40 and plain integers */
    char *end;
    if (strchr(s, '^')) {
        uint64_t b = strtoull(s, &end, 10), e = strtoull(end + 1, NULL, 10), r = 1;
        while (e--)
            r *= b;
        return r;
    }
    if (strpbrk(s, "eE.")) {
        long double v = strtold(s, &end);
        return (uint64_t)(v + 0.5L);
    }
    return strtoull(s, &end, 10);
}

int main(int argc, char **argv)
{
    int mode = 0, verbose = 0, quiet = 0;
    int threads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    uint64_t N1 = 0, N2 = UINT64_MAX, bound = 0, width = 1000000, pn = 0;
    const char *ckpt = NULL, *out = NULL, *infile = NULL;
    int opt;
    while ((opt = getopt(argc, argv, "TSP:s:e:B:t:c:o:w:n:vq")) != -1) {
        switch (opt) {
        case 'T': mode = 'T'; break;
        case 'S': mode = 'S'; break;
        case 'P': mode = 'P'; infile = optarg; break;
        case 'n': mode = 'n'; pn = parse_u64(optarg); break;
        case 's': N1 = parse_u64(optarg); break;
        case 'e': N2 = parse_u64(optarg); break;
        case 'B': bound = parse_u64(optarg); break;
        case 't': threads = atoi(optarg); break;
        case 'c': ckpt = optarg; break;
        case 'o': out = optarg; break;
        case 'w': width = parse_u64(optarg); break;
        case 'v': verbose = 1; break;
        case 'q': quiet = 1; break;
        default: usage();
        }
    }
    if (threads < 1)
        threads = 1;
    if (mode == 'T')
        return selftest(threads);
    if (mode == 'n') {
        mpz_t N;
        mpz_init(N);
        pent_mpz(N, pn);
        if (verbose) { /* -v: base-3 Fermat residue, to cross-check gwprp */
            mpz_t e, r, b;
            mpz_inits(e, r, b, NULL);
            mpz_sub_ui(e, N, 1);
            mpz_set_ui(b, 3);
            double t = now_sec();
            mpz_powm(r, b, e, N);
            printf("P(%" PRIu64 "): %zu bits, base 3: %s RES64=%016" PRIx64
                   " %.2fs (GMP)\n", pn, mpz_sizeinbase(N, 2),
                   mpz_cmp_ui(r, 1) ? "composite" : "PRP",
                   mpz_size(r) ? (uint64_t)mpz_getlimbn(r, 0) : 0,
                   now_sec() - t);
            mpz_clears(e, r, b, NULL);
        } else if (quiet)
            printf("P(%" PRIu64 ") has %zu bits, %zu digits\n", pn,
                   mpz_sizeinbase(N, 2), strlen(mpz_get_str(NULL, 10, N)));
        else
            gmp_printf("%Zd\n", N);
        mpz_clear(N);
        return 0;
    }
    if (mode == 'S') {
        if (!N1 || N2 == UINT64_MAX || !bound)
            usage();
        if (bound >= LIM64)
            die("bound must be < 2^61");
        sieve_t S;
        sieve_init(&S, N1, N2, 3, bound - 1, width);
        uint64_t below = ckpt ? sieve_load(&S, ckpt) : 0;
        if (below) {
            fprintf(stderr, "resuming: primes < %" PRIu64 " already done\n",
                    below);
            free((void *)S.done);
            uint64_t plo = below;
            S.plo = plo;
            S.nchunks = bound - 1 >= plo ? (bound - 1 - plo) / width + 1 : 0;
            S.done = calloc(S.nchunks ? S.nchunks : 1, 1);
        }
        fprintf(stderr, "sieve: n in [%" PRIu64 ", %" PRIu64 "), q < %" PRIu64
                        ", %d threads, %s kernels (%dx%d / %dx%d lanes)\n",
                N1, N2, bound, threads, SIMD_NAME, K32, W32, K64, W64);
        if (S.nchunks)
            sieve_run(&S, threads, ckpt, quiet);
        uint64_t done_below = S.nchunks ? bound : (below > bound ? below : bound);
        fprintf(stderr, "sieve: %" PRIu64 " survivors, expected primes %.3f\n",
                count_survivors(&S), expected_primes(&S, done_below));
        if (out)
            write_survivors(&S, out, done_below);
        return 0;
    }
    if (mode == 'P') {
        size_t count;
        uint64_t *cand = read_survivors(infile, N1, N2, &count);
        uint64_t fr = ckpt ? prp_load(ckpt) : 0;
        size_t skip = 0;
        while (skip < count && cand[skip] < fr)
            skip++;
        if (skip)
            fprintf(stderr, "resuming: %zu candidates below %" PRIu64
                            " already tested\n", skip, fr);
        fprintf(stderr, "prp: %zu candidates, %d threads\n", count - skip,
                threads);
        prp_run(cand + skip, count - skip, threads, ckpt, verbose, quiet, NULL, 0);
        free(cand);
        return 0;
    }
    usage();
    return 2;
}
