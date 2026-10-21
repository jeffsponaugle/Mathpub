// numdiv.h -- number of divisors d(n) for 1 <= n < 2^62, as a header-only library.
//
// Used by the GPU host program (gpu/a006558_gpu.m) to verify candidate windows.
// The CPU program (a006558.c) contains an equivalent copy (numdiv, factor_big, ...),
// which takes its trial-division primes from its global prime table instead.
//
// Method: strip factors of 2; trial-divide by every odd prime < 4100 using the
// "multiply by the inverse mod 2^64" divisibility test (no hardware division);
// a remaining cofactor below 4100^2 is 1 or prime; anything larger is factored
// completely with deterministic Miller-Rabin plus Pollard-Brent rho in Montgomery
// arithmetic, and d(n) = prod (e_i + 1) is formed from the multiplicities.
//
// Usage: call nd_init() once (it is cheap and self-contained), then nd_numdiv(n).
// Thread safety: after nd_init() all functions are pure and reentrant.
// Validation: agreed with PARI/GP's numdiv() on 90,576 numbers, random values in
// [2e15, 1.8e16] plus structured cases p^2, p^3, p^4, p^2 q, p^2 q^2, pq, pqr with
// large primes.
// Limits: inputs must be < 2^62, because the Montgomery reduction needs
// t + m*n < 2^128 and results < 2n.  All functions are `static` so the header can
// be included in exactly one translation unit per program without link conflicts.
#ifndef NUMDIV_H
#define NUMDIV_H

#include <stdint.h>
#include <math.h>

typedef unsigned __int128 nd_u128;

/* Montgomery context for an odd modulus n with R = 2^64:
   ninv = -n^-1 mod 2^64, one = R mod n (Montgomery 1), r2 = R^2 mod n. */
typedef struct { uint64_t n, ninv, one, r2; } nd_mont_t;

/*
 * nd_redc -- Montgomery reduction: returns t * 2^-64 mod n, in [0, n).
 *   in : t < n * 2^64 (any product of two residues < n), M from nd_mont_init().
 *   failure modes: wrong results if n is even or n >= 2^62 (not checked).
 */
static inline uint64_t nd_redc(nd_u128 t, const nd_mont_t *M) {
    uint64_t m = (uint64_t)t * M->ninv;
    nd_u128 u = (t + (nd_u128)m * M->n) >> 64;
    uint64_t r = (uint64_t)u;
    return r >= M->n ? r - M->n : r;
}
/* nd_mmul -- Montgomery product of two Montgomery-form residues a, b < n. */
static inline uint64_t nd_mmul(uint64_t a, uint64_t b, const nd_mont_t *M) { return nd_redc((nd_u128)a * b, M); }
/* nd_to_mont -- convert an ordinary integer a (any value) into Montgomery form a*R mod n. */
static inline uint64_t nd_to_mont(uint64_t a, const nd_mont_t *M) { return nd_mmul(a % M->n, M->r2, M); }
/*
 * nd_mont_init -- set up *M for the odd modulus 1 < n < 2^62.
 *   n^-1 mod 2^64 comes from Newton's iteration x <- x(2 - nx), which doubles the
 *   number of correct low bits each step (6 steps suffice starting from x = n).
 *   R mod n is computed as (2^64 - n) mod n without 128-bit division.
 */
static inline void nd_mont_init(nd_mont_t *M, uint64_t n) {   /* n odd, n < 2^62 */
    M->n = n;
    uint64_t x = n;
    for (int i = 0; i < 6; i++) x *= 2 - n * x;
    M->ninv = -x;
    M->one = (uint64_t)(-n) % n;
    M->r2 = (uint64_t)(((nd_u128)M->one * M->one) % n);
}

/*
 * nd_is_prime -- deterministic primality test for n < 2^62.
 *   out: 1 if prime, 0 otherwise (0 and 1 are not prime).
 *   method: trial division by the 12 primes 2..37, then a strong probable-prime
 *   test to each of those 12 bases, which is known to be deterministic for all
 *   n < 3.18e23.
 *   failure modes: none for n < 2^62.
 */
static int nd_is_prime(uint64_t n) {
    if (n < 2) return 0;
    static const uint32_t sp[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    if (n < 1369) return 1;
    nd_mont_t M; nd_mont_init(&M, n);
    uint64_t d = n - 1; int s = __builtin_ctzll(d); d >>= s;
    uint64_t mone = n - M.one;
    for (int i = 0; i < 12; i++) {          /* first 12 prime bases: deterministic below 3.18e23 */
        uint64_t a = nd_to_mont(sp[i], &M), x = M.one, e = d;
        while (e) { if (e & 1) x = nd_mmul(x, a, &M); a = nd_mmul(a, a, &M); e >>= 1; }
        if (x == M.one || x == mone) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) { x = nd_mmul(x, x, &M); if (x == mone) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

/* nd_gcd -- binary (Stein) GCD of two 64-bit values; gcd(0, b) = b. */
static uint64_t nd_gcd(uint64_t a, uint64_t b) {
    if (!a) return b;
    if (!b) return a;
    int sh = __builtin_ctzll(a | b);
    a >>= __builtin_ctzll(a);
    do { b >>= __builtin_ctzll(b); if (a > b) { uint64_t t = a; a = b; b = t; } b -= a; } while (b);
    return a << sh;
}

/*
 * nd_rho -- one attempt of Pollard-Brent rho with polynomial x^2 + c0.
 *   in : n odd, composite, not a perfect square, n < 2^62.
 *   out: a nontrivial factor of n; or n or 1 if this polynomial failed, in which
 *        case the caller retries with another c0.
 *   method: Brent's cycle detection with the products of 64 differences
 *        accumulated before each gcd; if the batch overshoots (gcd = n), the
 *        last batch is replayed one step at a time.
 *   failure modes: iteration counts are capped (r <= 2^26, replay <= 2^27 steps),
 *        so the function always returns; it never reports a wrong factor.
 */
static uint64_t nd_rho(uint64_t n, uint64_t c0) {   /* nontrivial factor, or n/1 on failure */
    nd_mont_t M; nd_mont_init(&M, n);
    uint64_t c = nd_to_mont(c0, &M);
    uint64_t y = nd_to_mont(2, &M), x = y, ys = y, q = M.one, g = 1;
    const uint64_t m = 64;
    uint64_t r = 1;
#define ND_F(v) ({ uint64_t _t = nd_mmul((v), (v), &M) + c; _t >= n ? _t - n : _t; })
    do {
        x = y;
        for (uint64_t i = 0; i < r; i++) y = ND_F(y);
        uint64_t k = 0;
        do {
            ys = y;
            uint64_t lim = (m < r - k) ? m : r - k;
            for (uint64_t i = 0; i < lim; i++) { y = ND_F(y); q = nd_mmul(q, x > y ? x - y : y - x, &M); }
            g = nd_gcd(q, n);
            k += m;
        } while (k < r && g == 1);
        r <<= 1;
        if (r > (1u << 26)) break;
    } while (g == 1);
    if (g == n || g == 0) {
        g = 1;
        uint64_t guard = 0;
        do { ys = ND_F(ys); g = nd_gcd(x > ys ? x - ys : ys - x, n); } while (g == 1 && ++guard < (1u << 27));
    }
#undef ND_F
    return g;
}

/* nd_isqrt -- floor(sqrt(n)) for n < 2^62 (double estimate, then exact integer fix-up). */
static uint64_t nd_isqrt(uint64_t n) {
    uint64_t s = (uint64_t)sqrt((double)n);
    while (s * s > n) s--;
    while ((s + 1) * (s + 1) <= n) s++;
    return s;
}

/* Trial-division table built by nd_init(): the 564 odd primes p < 4100, with
   inv = p^-1 mod 2^64 and lim = floor((2^64-1)/p).  For odd p,
   p | n  <=>  n*inv mod 2^64 <= lim, and then n*inv is exactly n/p. */
#define ND_TDN 600
static uint64_t nd_td_inv[ND_TDN], nd_td_lim[ND_TDN];
static uint32_t nd_td_p[ND_TDN];
static int nd_ntd;

/*
 * nd_init -- build the trial-division table (small sieve of [2, 4100]).
 *   Must be called once before nd_numdiv() / nd_factor_big() callers rely on the
 *   table.  Idempotent; not thread-safe while running (call it before starting threads).
 */
static void nd_init(void) {
    static uint8_t comp[4101];
    nd_ntd = 0;
    for (uint32_t i = 2; i <= 4100; i++) {
        if (comp[i]) continue;
        for (uint32_t j = i * i; j <= 4100; j += i) comp[j] = 1;
        if (i == 2) continue;
        uint64_t x = i;
        for (int k = 0; k < 6; k++) x *= 2 - (uint64_t)i * x;
        nd_td_p[nd_ntd] = i; nd_td_inv[nd_ntd] = x; nd_td_lim[nd_ntd] = UINT64_MAX / i; nd_ntd++;
    }
}

/*
 * nd_factor_big -- append the prime factors of n (with multiplicity) to fac[].
 *   in : 1 <= n < 2^62, intended for n whose prime factors all exceed 4100 (it is
 *        still correct otherwise, only slower); fac with room for 64 entries; nf =
 *        entries already used.
 *   out: new entry count; the factors are appended in no particular order.
 *   method: prime -> append; perfect square -> factor the root and duplicate; else
 *        split with nd_rho (c = 1, 2, ...) and recurse on both cofactors.
 *   failure modes: if nd_rho failed for every c the retry loop would never end; never
 *        observed.  With all factors > 4100 and n < 2^62 there are at most 5 factors.
 */
static int nd_factor_big(uint64_t n, uint64_t *fac, int nf) {
    if (n == 1) return nf;
    if (nd_is_prime(n)) { fac[nf++] = n; return nf; }
    uint64_t s = nd_isqrt(n);
    if (s * s == n) {
        int k = nd_factor_big(s, fac, nf);
        int cnt = k - nf;
        for (int i = 0; i < cnt; i++) fac[k + i] = fac[nf + i];
        return k + cnt;
    }
    uint64_t f = n;
    for (uint64_t c = 1; f == n || f == 1; c++) f = nd_rho(n, c);
    nf = nd_factor_big(f, fac, nf);
    return nd_factor_big(n / f, fac, nf);
}

/*
 * nd_numdiv -- the number of divisors of n.
 *   in : 1 <= n < 2^62; nd_init() must have been called.
 *   out: d(n) = prod (e_i + 1).
 *   cost: about 1-10 microseconds for n near 1e16 (trial division dominates
 *        unless the cofactor needs rho).
 *   failure modes: n == 0 is undefined (__builtin_ctzll(0)); callers never pass 0.
 *        Without nd_init() the table is empty and composite cofactors < 4100^2
 *        would be treated as prime, giving wrong counts.
 */
static uint32_t nd_numdiv(uint64_t n) {
    uint32_t d;
    int e = __builtin_ctzll(n);
    n >>= e; d = e + 1;
    for (int i = 0; i < nd_ntd; i++) {
        uint64_t p = nd_td_p[i];
        if (p * p > n) break;
        if (n * nd_td_inv[i] <= nd_td_lim[i]) {
            e = 0;
            do { n *= nd_td_inv[i]; e++; } while (n * nd_td_inv[i] <= nd_td_lim[i]);
            d *= e + 1;
        }
    }
    if (n == 1) return d;
    if (n < 4100ull * 4100ull) return d * 2;
    uint64_t fac[64];
    int nf = nd_factor_big(n, fac, 0);
    for (int i = 1; i < nf; i++) { uint64_t v = fac[i]; int j = i; while (j > 0 && fac[j - 1] > v) { fac[j] = fac[j - 1]; j--; } fac[j] = v; }
    for (int i = 0; i < nf;) { int j = i; while (j < nf && fac[j] == fac[i]) j++; d *= (j - i) + 1; i = j; }
    return d;
}

#endif
