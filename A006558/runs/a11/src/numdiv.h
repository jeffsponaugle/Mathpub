// numdiv.h -- number of divisors for 1 <= n < 2^62 (trial division to 4100, then
// Miller-Rabin + Pollard-Brent rho in Montgomery arithmetic).  Shared by the CPU and
// GPU search programs.  Call nd_init() once before use.
#ifndef NUMDIV_H
#define NUMDIV_H

#include <stdint.h>
#include <math.h>

typedef unsigned __int128 nd_u128;

typedef struct { uint64_t n, ninv, one, r2; } nd_mont_t;

static inline uint64_t nd_redc(nd_u128 t, const nd_mont_t *M) {
    uint64_t m = (uint64_t)t * M->ninv;
    nd_u128 u = (t + (nd_u128)m * M->n) >> 64;
    uint64_t r = (uint64_t)u;
    return r >= M->n ? r - M->n : r;
}
static inline uint64_t nd_mmul(uint64_t a, uint64_t b, const nd_mont_t *M) { return nd_redc((nd_u128)a * b, M); }
static inline uint64_t nd_to_mont(uint64_t a, const nd_mont_t *M) { return nd_mmul(a % M->n, M->r2, M); }
static inline void nd_mont_init(nd_mont_t *M, uint64_t n) {   /* n odd, n < 2^62 */
    M->n = n;
    uint64_t x = n;
    for (int i = 0; i < 6; i++) x *= 2 - n * x;
    M->ninv = -x;
    M->one = (uint64_t)(-n) % n;
    M->r2 = (uint64_t)(((nd_u128)M->one * M->one) % n);
}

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

static uint64_t nd_gcd(uint64_t a, uint64_t b) {
    if (!a) return b;
    if (!b) return a;
    int sh = __builtin_ctzll(a | b);
    a >>= __builtin_ctzll(a);
    do { b >>= __builtin_ctzll(b); if (a > b) { uint64_t t = a; a = b; b = t; } b -= a; } while (b);
    return a << sh;
}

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

static uint64_t nd_isqrt(uint64_t n) {
    uint64_t s = (uint64_t)sqrt((double)n);
    while (s * s > n) s--;
    while ((s + 1) * (s + 1) <= n) s++;
    return s;
}

#define ND_TDN 600
static uint64_t nd_td_inv[ND_TDN], nd_td_lim[ND_TDN];
static uint32_t nd_td_p[ND_TDN];
static int nd_ntd;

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

/* append prime factors (with multiplicity) of n, all of which exceed 4100 */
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
