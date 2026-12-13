/*
 * a086832.c -- A086832(n): number of n x n 0/1 matrices in which every maximal run of 1s
 * in every row and every column has even length.
 *
 * Equivalent descriptions:
 *   - tilings of the n x n board (black border) with bbbb, bbww, wbbw, bwwb, wwbb
 *     (a cell holding 1 is a two-colour tile, its white edges joining it to its row
 *     partner and its column partner);
 *   - always-turning cycle covers of the n x n grid graph;
 *   - main diagonal of A220614.
 *
 * Method: transfer matrix, cell by cell in row-major order.  Frontier bit b_j = 1 iff the
 * run of 1s in column j is open with odd length (it must continue in the next row).  The
 * horizontal carry h (an open odd run in the current row) equals parity(b) for every
 * reachable state, so it is not stored and the state space is {0,1}^n.
 *
 * Update for the cell in column j, on the pair (b, b + 2^j) with b_j = 0:
 *     parity(b) = 0 :  (x, y) -> (x + y, x)
 *     parity(b) = 1 :  (x, y) -> (y, x)
 * In the last column the carry must be 0 afterwards:
 *     parity(b) = 0 :  (x, y) -> (x + y, 0)
 *     parity(b) = 1 :  (x, y) -> (0, x)
 *
 * Only half of the board is processed:
 *   n = 2k   : after k rows,           a(n) = sum_b u[b]^2
 *   n = 2k+1 : after k rows + k cells, a(n) = sum_b u[b] * (u[rev(b) ^ 2^k]
 *                                               + [b_k = 0 and parity(b) = 0] * u[rev(b)])
 *   (rev = reversal of the n bits; the second half is the 180-degree rotation of the first).
 * With R > 0 the program instead runs R full rows and prints u[0], the number of R x n
 * matrices (= A220614(R, n)); this is used for cross-checks.
 *
 * Arithmetic is modulo the primes given on the command line; the driver does the CRT.
 *
 * Build: clang -O3 -mcpu=native -DW=32 -Xpreprocessor -fopenmp \
 *          -I/opt/homebrew/opt/libomp/include -L/opt/homebrew/opt/libomp/lib -lomp \
 *          -o a086832_32 a086832.c
 *   W=32: moduli < 2^31, 4 bytes per state;  W=16: moduli < 2^15, 2 bytes per state.
 * Usage: a086832_32 n R p1 [p2 ...]      (R = 0: square n x n via the half-board method)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <time.h>
#include <omp.h>

#ifndef W
#define W 32
#endif
#if W == 8
typedef uint8_t E;
#define LG 7 /* 128 lanes x 1 byte */
#define PMAX 256ULL /* any modulus <= 255 (additions detect the 8-bit carry); composites are fine */
#elif W == 16
typedef uint16_t E;
#define LG 6 /* 64 lanes x 2 bytes = one 128-byte cache line per tile row */
#define PMAX 32768ULL
#elif W == 32
typedef uint32_t E;
#define LG 5 /* 32 lanes x 4 bytes */
#define PMAX 2147483648ULL
#else
#error "W must be 8, 16 or 32"
#endif
#define L (1 << LG)
#ifndef GMAX
#define GMAX 10 /* default: columns per strided pass over the array (env A086832_GM) */
#endif
#ifndef G0
#define G0 14 /* default: columns of the first, in-place pass of each row (env A086832_G0) */
#endif

typedef unsigned __int128 u128;
typedef E V __attribute__((vector_size(32), __may_alias__));
#define VL ((int)(32 / sizeof(E)))
#define VLOG (W == 8 ? 5 : W == 16 ? 4 : 3)

static int n;
static uint64_t NS;
static E *v;
static E P;
static int g0max = G0, gmax = GMAX;
static E maskE[L] __attribute__((aligned(128))), maskO[L] __attribute__((aligned(128)));
static V vE, vO, MQ[VLOG][2];

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static uint64_t rev_bits(uint64_t x, int w)
{
    uint64_t r = 0;
    for (int i = 0; i < w; i++)
        r |= ((x >> i) & 1) << (w - 1 - i);
    return r;
}

/* Reference implementation of one cell (column j), used for small n. */
static void stage_scalar(int j, int border)
{
    const uint64_t B = 1ULL << j;
#pragma omp parallel for schedule(static)
    for (uint64_t b = 0; b < NS; b++) {
        if (b & B)
            continue;
        E x = v[b], y = v[b | B];
        int p = __builtin_parityll(b);
        if (!border) {
            uint64_t s = (uint64_t)y + (p ? 0 : x);
            if (s >= P)
                s -= P;
            v[b] = (E)s;
            v[b | B] = x;
        } else {
            uint64_t s = (uint64_t)x + y;
            if (s >= P)
                s -= P;
            v[b] = p ? 0 : (E)s;
            v[b | B] = p ? x : 0;
        }
    }
}

/* (a + b) mod p for a, b < p; in 8-bit lanes the sum may carry out of the byte (p up to 255) */
static inline E addmod(E a, E b, E p)
{
    const E s = (E)(a + b), t = (E)(s - p);
#if W == 8
    return (s < a || s >= p) ? t : s;
#else
    return s < t ? s : t;
#endif
}

/*
 * One pass over the array processing columns j0 .. j0+g-1.  The array is cut into tiles of
 * 2^g rows x L lanes: the g column bits plus LG "lane" bits (bits 0..LG-1, or bits g..g+LG-1
 * when j0 = 0, in which case the tile is contiguous and gets transposed).  Each tile is
 * copied to a buffer, all g cells are applied there, and it is copied back.
 */
static void pass(int j0, int g, int border)
{
    const int tb = g + LG;
    const uint64_t nOuter = 1ULL << (n - tb);
    const int nlow = j0 ? j0 - LG : 0;
    const uint64_t lowmask = (1ULL << nlow) - 1;
    const int G = 1 << g;
    const E p = P;
#pragma omp parallel
    {
        E *buf = aligned_alloc(128, (size_t)G * L * sizeof(E));
#pragma omp for schedule(runtime)
        for (uint64_t o = 0; o < nOuter; o++) {
            const uint64_t base =
                j0 ? (((o & lowmask) << LG) | ((o >> nlow) << (j0 + g))) : (o << tb);
            const int pb = __builtin_parityll(base);
            if (j0) {
                for (int r = 0; r < G; r++)
                    memcpy(buf + (size_t)r * L, v + base + ((uint64_t)r << j0), L * sizeof(E));
            } else {
                const E *src = v + base;
                for (int l = 0; l < L; l++)
                    for (int r = 0; r < G; r++)
                        buf[(size_t)r * L + l] = src[((size_t)l << g) + r];
            }
            for (int q = 0; q < g; q++) {
                const int h = 1 << q;
                const int bord = border && q == g - 1;
                for (int hi = 0; hi < G; hi += 2 * h)
                    for (int lo = 0; lo < h; lo++) {
                        const int r = hi + lo;
                        E *restrict X = buf + (size_t)r * L;
                        E *restrict Y = buf + (size_t)(r + h) * L;
                        const E *m = (pb ^ __builtin_parity(r)) ? maskO : maskE;
                        if (!bord) {
                            for (int l = 0; l < L; l++) {
                                E x = X[l], y = Y[l];
                                X[l] = addmod(y, x & m[l], p);
                                Y[l] = x;
                            }
                        } else {
                            for (int l = 0; l < L; l++) {
                                E x = X[l], y = Y[l];
                                E s = addmod(x, y, p);
                                X[l] = s & m[l];
                                Y[l] = x & (E)~m[l];
                            }
                        }
                    }
            }
            if (j0) {
                for (int r = 0; r < G; r++)
                    memcpy(v + base + ((uint64_t)r << j0), buf + (size_t)r * L, L * sizeof(E));
            } else {
                E *dst = v + base;
                for (int l = 0; l < L; l++)
                    for (int r = 0; r < G; r++)
                        dst[((size_t)l << g) + r] = buf[(size_t)r * L + l];
            }
        }
        free(buf);
    }
}

static inline __attribute__((unused)) V vmod(V s, V pv)
{
    V t = s - pv;
    V lt = (V)(s < t);
    return (s & lt) | (t & ~lt);
}

/* (a + b) mod p lane-wise, a, b < p (8-bit lanes: detect the carry) */
static inline V vaddmod(V a, V b, V pv)
{
#if W == 8
    V s = a + b;
    V c = (V)(s < a) | (V)(s >= pv);
    return ((s - pv) & c) | (s & ~c);
#else
    return vmod(a + b, pv);
#endif
}

/*
 * Columns 0 .. g-1 (no border column): the array is cut into contiguous blocks of 2^g
 * entries, each processed in place.  Columns >= VLOG pair whole vectors; the first VLOG
 * columns pair lanes inside a vector (shuffle with lane ^ 2^q, masked add).
 */
static void pass_low(int g)
{
    const uint64_t nblk = NS >> g;
    const int B = 1 << g;
    const V pv = (V){0} + P;
#define SHUF_STAGE(q, ...)                                                                   \
    for (int r = 0; r < B; r += VL) {                                                        \
        V *zp = (V *)(blk + r);                                                              \
        V z = *zp;                                                                           \
        *zp = vaddmod(__builtin_shufflevector(z, z, __VA_ARGS__),                            \
                      z & MQ[q][pb ^ __builtin_parity(r)], pv);                              \
    }
#pragma omp parallel for schedule(runtime)
    for (uint64_t ib = 0; ib < nblk; ib++) {
        E *blk = v + (ib << g);
        const int pb = __builtin_parityll(ib << g);
#if W == 8
        SHUF_STAGE(0, 1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14, 17, 16, 19, 18, 21, 20, 23, 22, 25, 24, 27, 26, 29, 28, 31, 30)
        SHUF_STAGE(1, 2, 3, 0, 1, 6, 7, 4, 5, 10, 11, 8, 9, 14, 15, 12, 13, 18, 19, 16, 17, 22, 23, 20, 21, 26, 27, 24, 25, 30, 31, 28, 29)
        SHUF_STAGE(2, 4, 5, 6, 7, 0, 1, 2, 3, 12, 13, 14, 15, 8, 9, 10, 11, 20, 21, 22, 23, 16, 17, 18, 19, 28, 29, 30, 31, 24, 25, 26, 27)
        SHUF_STAGE(3, 8, 9, 10, 11, 12, 13, 14, 15, 0, 1, 2, 3, 4, 5, 6, 7, 24, 25, 26, 27, 28, 29, 30, 31, 16, 17, 18, 19, 20, 21, 22, 23)
        SHUF_STAGE(4, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)
#elif W == 16
        SHUF_STAGE(0, 1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14)
        SHUF_STAGE(1, 2, 3, 0, 1, 6, 7, 4, 5, 10, 11, 8, 9, 14, 15, 12, 13)
        SHUF_STAGE(2, 4, 5, 6, 7, 0, 1, 2, 3, 12, 13, 14, 15, 8, 9, 10, 11)
        SHUF_STAGE(3, 8, 9, 10, 11, 12, 13, 14, 15, 0, 1, 2, 3, 4, 5, 6, 7)
#else
        SHUF_STAGE(0, 1, 0, 3, 2, 5, 4, 7, 6)
        SHUF_STAGE(1, 2, 3, 0, 1, 6, 7, 4, 5)
        SHUF_STAGE(2, 4, 5, 6, 7, 0, 1, 2, 3)
#endif
        for (int q = VLOG; q < g; q++) {
            const int h = 1 << q;
            for (int hi = 0; hi < B; hi += 2 * h)
                for (int lo = 0; lo < h; lo += VL) {
                    const int r = hi + lo;
                    V *xp = (V *)(blk + r), *yp = (V *)(blk + r + h);
                    const V x = *xp, y = *yp;
                    const V m = (pb ^ __builtin_parity(r)) ? vO : vE;
                    *xp = vaddmod(y, x & m, pv);
                    *yp = x;
                }
        }
    }
#undef SHUF_STAGE
}

/* Cells js .. je-1 of the current row; border = cell je-1 is in the last column. */
static void cols(int js, int je, int border)
{
    const int gm = gmax > LG ? gmax : LG;
    if (n < 2 * gm + 1 || n <= g0max + LG) {
        for (int j = js; j < je; j++)
            stage_scalar(j, border && j == je - 1);
        return;
    }
    int j0 = js;
    if (j0 == 0) { /* columns 0..g0-1 in place */
        const int g0 = je < g0max ? je : g0max;
        pass_low(g0);
        j0 = g0;
    }
    for (; j0 < je && j0 < LG; j0++) /* the strided tiles need j0 >= LG */
        stage_scalar(j0, border && j0 == je - 1);
    if (j0 >= je)
        return;
    const int ng = (je - j0 + gm - 1) / gm;
    for (int i = 0; i < ng && j0 < je; i++) {
        const int g = (je - j0 + (ng - i) - 1) / (ng - i);
        pass(j0, g, border && j0 + g == je);
        j0 += g;
    }
}

static void row(int ncells, int border)
{
    cols(0, ncells, border);
}

static uint64_t final_even(void)
{
    uint64_t tot = 0;
#pragma omp parallel
    {
        u128 acc = 0;
#pragma omp for schedule(static)
        for (uint64_t b = 0; b < NS; b++)
            acc += (uint64_t)v[b] * v[b];
        uint64_t r = (uint64_t)(acc % P);
#pragma omp critical
        tot = (tot + r) % P;
    }
    return tot;
}

/*
 * Glue the state to its 180-degree rotation, after the first half of a middle row.
 * k >= 0: odd width with centre cell in column k:
 *     sum_b u[b] * (u[rev(b) ^ 2^k] + [b_k = 0, parity(b) = 0] * u[rev(b)])
 * k < 0: even width (no centre cell): sum_b u[b] * u[rev(b)]
 */
static uint64_t final_odd(int k)
{
    const uint64_t ek = k >= 0 ? 1ULL << k : 0;
    int t = 6;
    if (2 * t > n || (k >= 0 && t > k))
        t = 0;
    const int mw = n - 2 * t;
    const uint64_t T = 1ULL << t, M = 1ULL << mw;
    uint64_t revt[64];
    for (uint64_t i = 0; i < T; i++)
        revt[i] = rev_bits(i, t);
    uint64_t tot = 0;
#pragma omp parallel
    {
        u128 acc = 0;
#pragma omp for schedule(dynamic, 256)
        for (uint64_t m = 0; m < M; m++) {
            const uint64_t rm = rev_bits(m, mw) << t;
            for (uint64_t a = 0; a < T; a++)
                for (uint64_t c = 0; c < T; c++) {
                    const uint64_t b = (a << (n - t)) | (m << t) | c;
                    const E x = v[b];
                    if (!x)
                        continue;
                    const uint64_t rb = (revt[c] << (n - t)) | rm | revt[a];
                    uint64_t y;
                    if (k < 0) {
                        y = v[rb];
                    } else {
                        y = v[rb ^ ek];
                        if (!(b & ek) && !__builtin_parityll(b))
                            y += v[rb];
                    }
                    acc += (u128)x * y;
                }
        }
        uint64_t r = (uint64_t)(acc % P);
#pragma omp critical
        tot = (tot + r) % P;
    }
    return tot;
}

/* every run of 1's in x has even length */
static int is_dom(uint64_t x)
{
    while (x) {
        x >>= __builtin_ctzll(x);
        if (!(x & 2))
            return 0;
        x >>= 2;
    }
    return 1;
}

/*
 * Tilings invariant under the half turn (A086832 symmetry counts), from the state u after
 * k = floor(n/2) full rows: the lower half is the rotated upper half.
 *   n even: sum of u[b] over palindromic b
 *   n odd : sum of u[b] over b with b & rev(b) = 0 and b | rev(b) a valid middle row
 */
static uint64_t final_r180(int odd)
{
    int t = 6;
    if (2 * t > n)
        t = 0;
    const int mw = n - 2 * t;
    const uint64_t T = 1ULL << t, M = 1ULL << mw;
    uint64_t revt[64];
    for (uint64_t i = 0; i < T; i++)
        revt[i] = rev_bits(i, t);
    uint64_t tot = 0;
#pragma omp parallel
    {
        u128 acc = 0;
#pragma omp for schedule(dynamic, 256)
        for (uint64_t m = 0; m < M; m++) {
            const uint64_t rm = rev_bits(m, mw) << t;
            for (uint64_t a = 0; a < T; a++)
                for (uint64_t c = 0; c < T; c++) {
                    const uint64_t b = (a << (n - t)) | (m << t) | c;
                    const E x = v[b];
                    if (!x)
                        continue;
                    const uint64_t rb = (revt[c] << (n - t)) | rm | revt[a];
                    if (odd ? (!(b & rb) && is_dom(b | rb)) : rb == b)
                        acc += x;
                }
        }
        uint64_t r = (uint64_t)(acc % P);
#pragma omp critical
        tot = (tot + r) % P;
    }
    return tot;
}

int main(int argc, char **argv)
{
    if (argc < 4) {
        fprintf(stderr, "usage: %s n R p1 [p2 ...]   (R = 0: n x n square, half-board method;\n"
                        "       R > 0: R x n by R full rows; R < 0: R' x n for all R' = 1..-R)\n",
                argv[0]);
        return 1;
    }
    n = atoi(argv[1]);
    const int R = atoi(argv[2]);
    if (n < 1 || n > 40) {
        fprintf(stderr, "bad n or R\n");
        return 1;
    }
    NS = 1ULL << n;
    const size_t bytes = NS * sizeof(E) < 4096 ? 4096 : NS * sizeof(E);
    v = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_ANON | MAP_PRIVATE, -1, 0);
    if (v == MAP_FAILED) {
        perror("mmap");
        return 1;
    }
#ifdef MADV_HUGEPAGE
    madvise(v, bytes, MADV_HUGEPAGE); /* Linux: transparent huge pages (TLB) */
#endif
    for (int l = 0; l < L; l++) {
        maskE[l] = __builtin_parity(l) ? 0 : (E)~0;
        maskO[l] = (E)~maskE[l];
    }
    for (int l = 0; l < VL; l++) {
        vE[l] = __builtin_parity(l) ? 0 : (E)~0;
        vO[l] = (E)~vE[l];
        for (int q = 0; q < VLOG; q++)
            for (int c = 0; c < 2; c++)
                MQ[q][c][l] = (!((l >> q) & 1) && !(__builtin_parity(l) ^ c)) ? (E)~0 : 0;
    }
    const char *env;
    /* tiles are scheduled per OMP_SCHEDULE; default dynamic,64 (P/E cores).  On NUMA machines
       OMP_SCHEDULE=static with OMP_PLACES=cores keeps most traffic node-local (first touch). */
    if (!getenv("OMP_SCHEDULE"))
        omp_set_schedule(omp_sched_dynamic, 64);
    if ((env = getenv("A086832_G0")))
        g0max = atoi(env);
    if ((env = getenv("A086832_GM")))
        gmax = atoi(env);
    /* A086832_SYM=r180: with R = 0, count the tilings invariant under the half turn */
    const int sym_r180 = (env = getenv("A086832_SYM")) && !strcmp(env, "r180");
    int rmin = 1; /* table mode: smallest row count to report (env A086832_RMIN) */
    if ((env = getenv("A086832_RMIN")))
        rmin = atoi(env);
    if (g0max < LG || gmax < 1) { /* the strided passes need j0 >= LG */
        fprintf(stderr, "need A086832_G0 >= %d and A086832_GM >= 1\n", LG);
        return 1;
    }
    for (int ai = 3; ai < argc; ai++) {
        const unsigned long long pp = strtoull(argv[ai], NULL, 10);
        if (pp < 2 || pp >= PMAX) {
            fprintf(stderr, "modulus %llu out of range for W=%d\n", pp, W);
            return 1;
        }
        P = (E)pp;
        const double t0 = now();
#pragma omp parallel for schedule(static)
        for (uint64_t b = 0; b < NS; b++)
            v[b] = 0;
        v[0] = 1 % P;
        uint64_t res;
        if (R < 0) { /* table mode: T(R', n) for R' = rmin..-R, about -R/2 rows */
            const int c = n / 2;
            for (int m = 0;; m++) {
                if (2 * m >= 2 && 2 * m >= rmin && 2 * m <= -R)
                    printf("%d %d %llu %llu %.2f\n", n, 2 * m, pp,
                           (unsigned long long)final_even(), now() - t0);
                if (2 * m + 1 > -R)
                    break;
                cols(0, c, 0);
                if (2 * m + 1 >= rmin)
                    printf("%d %d %llu %llu %.2f\n", n, 2 * m + 1, pp,
                           (unsigned long long)final_odd(n % 2 ? c : -1), now() - t0);
                if (2 * m + 2 > -R)
                    break;
                cols(c, n, 1);
            }
            fflush(stdout);
            continue;
        }
        if (R == 0 && sym_r180) { /* half-turn invariant tilings */
            for (int i = 0; i < n / 2; i++)
                row(n, 1);
            res = final_r180(n % 2);
        } else if (R > 0) {
            for (int i = 0; i < R; i++)
                row(n, 1);
            res = v[0];
        } else {
            const int k = n / 2;
            for (int i = 0; i < k; i++)
                row(n, 1);
            if (n % 2 == 0) {
                res = final_even();
            } else {
                if (k > 0)
                    row(k, 0);
                res = final_odd(k);
            }
        }
        printf("%d %d %llu %llu %.2f\n", n, R, pp, (unsigned long long)res, now() - t0);
        fflush(stdout);
    }
    munmap(v, bytes);
    return 0;
}
