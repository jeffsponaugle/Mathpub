/*
 * a137468.c -- exhaustive search for e-th powers (e odd, default e = 5) whose
 * decimal digits are all odd.
 *
 *   OEIS A137468  Fifth powers whose digits are all odd: 1, 759375, 39135393.
 *                 a(4) > 10^57 if it exists (G. Resta, 2020).
 *   OEIS A030100  Cubes whose digits are all odd (b-file to 10^57) -- used
 *                 here as the validation set (run with -e 3).
 *
 * WHY A FOURTH TERM IS UNLIKELY
 *   A D-digit number has all digits odd with probability ~2^-D, and n^5 has
 *   ~5 log10(n) digits, so the expected number of solutions with n > N is
 *   ~ sum n^(-5 log10 2) = sum n^-1.505 ~ N^-0.505 / 0.505.  For N = 2.5e11
 *   (Resta's bound) that is ~3e-6.  The sequence is almost surely finite and
 *   complete; what a computer can add is a much larger search bound.
 *
 * METHOD (per decade 10^(m-1) <= n < 10^m)
 *   Write n = R*10^K + u with 0 <= u < 10^K.
 *
 *   Bottom: n^e mod 10^K depends only on u, so u must lie in
 *     S_K = { u < 10^K : the K low digits of u^e are all odd }.
 *   For e = 3 and e = 5 every residue in S_j has exactly 5 lifts to S_(j+1)
 *   (digit j of (r + d*10^j)^e is (A + B*d) mod 10 with B odd or B = 5), so
 *   |S_K| = 5^K exactly.  S_K is built once by a digit-by-digit DFS from the
 *   bottom and stored bucketed by u / 10^w (the "leaf" buckets).  For each u
 *   we also store c = digits K..K+H-1 of u^e and d = e*u^(e-1) mod 10^H, so
 *   that digits K..K+H-1 of n^e are (c + d*R) mod 10^H (valid for H <= K,
 *   because the u^(e-2) R^2 10^(2K) term vanishes mod 10^(K+H)).
 *
 *   Top: the leading digits of n^e depend on the leading digits of n.  A DFS
 *   over the digits of n from the top keeps only prefixes for which every
 *   digit of n^e that is already determined is odd:
 *     - over R (the top m-K digits) with exact big-number arithmetic: the
 *       node p covers n in [p*10^s, (p+1)*10^s) and the determined digits
 *       are the common prefix of p^e and (p+1)^e - 1;
 *     - inside one R-block with floating point: n^e / 10^E = I0 + v(u),
 *       where I0 is an exact integer (top digits of (R*10^K)^e) and
 *       v(u) = phi0 + sum_{i>=1} C(e,i) (R*10^K)^(e-i) u^i / 10^E is a
 *       degree-e polynomial evaluated in double (Horner).  E is chosen so
 *       that v grows by <= 1 per leaf (10^w values of u); v stays below
 *       ~10^(K-w+1), so its absolute error is < 1e-5 for K-w <= 9, and every
 *       comparison carries a margin EPS = 1e-3.  Since v is increasing, the
 *       top digits of every n in a node lie between those at its endpoints;
 *       a node is pruned only when all of them must contain an even digit.
 *
 *   Leaves (10^w consecutive u with all determined top digits odd): read
 *   the bucket of S_K for those u and test each candidate
 *     stage 1: digits K..K+H-1 via (c + d*R) mod 10^H        (1 mul)
 *     stage 2: the low top digits and 3 more digits from v(u) (1 Horner)
 *     stage 3: exact n^e in base 10^9 and every digit checked.
 *   Pruning is conservative and stage 3 is exact, so no solution is lost
 *   and nothing false is reported.
 *
 *   Cost: about 1.6 * 5^(m-w) leaves per decade plus 10^w / 2^K candidates
 *   per leaf, i.e. ~5^m / 1.62^K, versus ~5^m for the plain digit tree.
 *   Small decades (m <= 9) are brute-forced.
 *
 * VALIDATION (--selftest): e = 3 reproduces the A030100 terms below 10^45
 * (n < 10^15, 233 terms; summary values embedded below), e = 5 finds exactly
 * 1, 15, 33 for n < 10^12, and the block method matches brute force on the
 * overlapping decades.
 *
 * Build:  cc -O3 -march=native -pthread -o a137468 a137468.c -lm
 * Usage:  ./a137468 [-e 5] [-m lo:hi] [-K 13] [-w 5] [-H 5] [-t threads]
 *         ./a137468 --selftest
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#include <sys/mman.h>

typedef unsigned __int128 u128;

#define EPS 1e-3            /* safety margin on v(u) comparisons          */
#define MAXE 9              /* largest exponent supported                  */

static uint64_t P10[20];    /* 10^0 .. 10^19                               */
static uint8_t  ODD4[10000];/* all 4 digits (leading zeros included) odd  */
static uint8_t  ODDP[10000];/* all digits of x (no leading zeros) odd     */
static const uint32_t PAD[4] = { 1111, 1110, 1100, 1000 };
static int      BINOM[MAXE + 1][MAXE + 1];

static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void init_tables(void)
{
    P10[0] = 1;
    for (int i = 1; i < 20; i++) P10[i] = P10[i - 1] * 10;
    for (int x = 0; x < 10000; x++) {
        int ok = 1, y = x;
        for (int k = 0; k < 4; k++, y /= 10) if (!((y % 10) & 1)) ok = 0;
        ODD4[x] = (uint8_t)ok;
        ok = (x > 0); y = x;
        while (y > 0) { if (!((y % 10) & 1)) ok = 0; y /= 10; }
        ODDP[x] = (uint8_t)ok;
    }
    for (int n = 0; n <= MAXE; n++) {
        BINOM[n][0] = 1;
        for (int k = 1; k <= n; k++)
            BINOM[n][k] = BINOM[n - 1][k - 1] + (k <= n - 1 ? BINOM[n - 1][k] : 0);
    }
}

/* number of decimal digits of x (0 for x = 0) */
static inline int ndig(uint64_t x)
{
    if (!x) return 0;
    int t = ((64 - __builtin_clzll(x)) * 1233) >> 12;
    return t + (x >= P10[t]);
}

/* x < 10^L written with exactly L digits (leading zeros count): all odd? */
static inline int odd_fixed(uint64_t x, int L)
{
    while (L >= 4) {
        if (!ODD4[x % 10000]) return 0;
        x /= 10000;
        L -= 4;
    }
    return L ? ODD4[x + PAD[L]] : 1;
}

/* all digits of x > 0 (no leading zeros) odd? */
static inline int odd_plain(uint64_t x)
{
    while (x >= 10000) {
        if (!ODD4[x % 10000]) return 0;
        x /= 10000;
    }
    return ODDP[x];
}

/* ---------------------------------------------------------------------- */
/* Small decimal big numbers: little-endian base-10^9 limbs.              */
/* ---------------------------------------------------------------------- */
#define BN_LIMBS 40         /* 360 digits: enough for n < 10^36, e <= 9    */
#define BASE9 1000000000u

typedef struct { int n; uint32_t d[BN_LIMBS]; } bn_t;

static void bn_set_u128(bn_t *a, u128 x)
{
    a->n = 0;
    do { a->d[a->n++] = (uint32_t)(x % BASE9); x /= BASE9; } while (x);
}

static void bn_mul(bn_t *r, const bn_t *a, const bn_t *b)
{
    uint64_t t[2 * BN_LIMBS + 1];
    int n = a->n + b->n;
    if (n > BN_LIMBS) { fprintf(stderr, "bn_mul overflow\n"); exit(2); }
    memset(t, 0, sizeof(uint64_t) * (size_t)(n + 1));
    for (int i = 0; i < a->n; i++) {
        uint64_t carry = 0, ai = a->d[i];
        for (int j = 0; j < b->n; j++) {
            uint64_t v = t[i + j] + ai * b->d[j] + carry;
            t[i + j] = v % BASE9;
            carry = v / BASE9;
        }
        t[i + b->n] += carry;
    }
    while (n > 1 && t[n - 1] == 0) n--;
    r->n = n;
    for (int i = 0; i < n; i++) r->d[i] = (uint32_t)t[i];
}

static void bn_pow(bn_t *r, u128 x, int e)
{
    bn_t b, t;
    bn_set_u128(&b, x);
    *r = b;
    for (int i = 1; i < e; i++) { bn_mul(&t, r, &b); *r = t; }
}

static void bn_sub1(bn_t *a)            /* a >= 1 */
{
    for (int i = 0; i < a->n; i++) {
        if (a->d[i]) { a->d[i]--; break; }
        a->d[i] = BASE9 - 1;
    }
    while (a->n > 1 && a->d[a->n - 1] == 0) a->n--;
}

/* decimal string (no leading zeros); returns length */
static int bn_str(const bn_t *a, char *s)
{
    int len = sprintf(s, "%u", a->d[a->n - 1]);
    for (int i = a->n - 2; i >= 0; i--) len += sprintf(s + len, "%09u", a->d[i]);
    return len;
}

static int bn_all_odd(const bn_t *a)
{
    for (int i = 0; i < a->n - 1; i++) if (!odd_fixed(a->d[i], 9)) return 0;
    return odd_plain(a->d[a->n - 1]);
}

static void u128_str(u128 x, char *s)
{
    bn_t b;
    bn_set_u128(&b, x);
    bn_str(&b, s);
}

/* exact test: are all digits of n^e odd? */
static int exact_ok(u128 n, int e)
{
    bn_t p;
    bn_pow(&p, n, e);
    return bn_all_odd(&p);
}

/* ---------------------------------------------------------------------- */
/* Bottom table S_K, bucketed by q = u / 10^w.                            */
/* Node state at level j (r = u mod 10^j):                                 */
/*   T[i] = C(e,i) * r^(e-i) mod 10^L,  i = 0..e,  L = K + H <= 18.        */
/* Lifting r -> r + D, D = d*10^j:  T_i(r+D) = sum_k C(i+k,i) T_(i+k) D^k; */
/* for 2j >= L only k <= 1 survives mod 10^L, so the update is cheap.      */
/* Digit j of (r+D)^e is (floor(T0/10^j) + T1*d) mod 10 for j >= 1.        */
/* ---------------------------------------------------------------------- */
typedef struct {
    int e, K, w, H, L;
    int sb, hb;                 /* bit widths of s and of c, d             */
    uint64_t smask, hmask;
    uint64_t nent;              /* |S_K|                                   */
    uint64_t nbuck;             /* 10^(K-w)                                */
    uint64_t *ent;              /* packed  s | c << sb | d << (sb + hb)    */
    uint32_t *idx;              /* nbuck + 1 bucket starts                 */
    uint32_t *pos;              /* fill cursors (build only)               */
} btab_t;

/* large, 2 MB aligned allocation; ask for transparent huge pages on Linux */
static void *big_alloc(size_t n)
{
    void *p = NULL;
    if (posix_memalign(&p, (size_t)1 << 21, n ? n : 1)) return NULL;
#ifdef MADV_HUGEPAGE
    madvise(p, n, MADV_HUGEPAGE);
#endif
    return p;
}

static int bitsfor(uint64_t x) { return x ? 64 - __builtin_clzll(x) : 1; }

static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m)
{
    return (uint64_t)(((u128)a * b) % m);
}

static void bt_state_direct(const btab_t *B, uint64_t r, uint64_t *T)
{
    uint64_t M = P10[B->L], pw[MAXE + 1], rm = r % M;
    pw[0] = 1;
    for (int i = 1; i <= B->e; i++) pw[i] = mulmod(pw[i - 1], rm, M);
    for (int i = 0; i <= B->e; i++) T[i] = mulmod(pw[B->e - i], (uint64_t)BINOM[B->e][i], M);
}

/* children of node (j, r, T) in S_(j+1); returns their number */
static int bt_children(const btab_t *B, int j, uint64_t r, const uint64_t *T,
                       uint64_t *cr, uint64_t (*cT)[MAXE + 1])
{
    int nc = 0;
    if (j == 0) {
        for (uint64_t dg = 0; dg < 10; dg++) {
            uint64_t p = 1;
            for (int i = 0; i < B->e; i++) p = p * dg % 10;
            if (!(p & 1)) continue;
            cr[nc] = dg;
            bt_state_direct(B, dg, cT[nc]);
            nc++;
        }
        return nc;
    }
    uint64_t A = (T[0] / P10[j]) % 10, B1 = T[1] % 10;
    for (uint64_t dg = 0; dg < 10; dg++) {
        if (!(((A + B1 * dg) % 10) & 1)) continue;
        uint64_t r2 = r + dg * P10[j];
        if (2 * j >= B->L) {
            uint64_t m = P10[B->L - j], M = P10[B->L];
            for (int i = 0; i < B->e; i++) {
                uint64_t add = ((uint64_t)(i + 1) * dg * (T[i + 1] % m)) % m * P10[j];
                uint64_t v = T[i] + add;
                cT[nc][i] = v >= M ? v - M : v;
            }
            cT[nc][B->e] = T[B->e];
        } else {
            bt_state_direct(B, r2, cT[nc]);
        }
        cr[nc++] = r2;
    }
    return nc;
}

static void bt_dfs(btab_t *B, int j, uint64_t r, const uint64_t *T, int fill)
{
    if (j == B->K) {
        uint64_t q = r / P10[B->w];
        if (!fill) {
            __atomic_fetch_add(&B->idx[q], 1u, __ATOMIC_RELAXED);
            return;
        }
        uint64_t s = r % P10[B->w];
        uint64_t c = (T[0] / P10[B->K]) % P10[B->H];
        uint64_t d = T[1] % P10[B->H];
        uint32_t p = __atomic_fetch_add(&B->pos[q], 1u, __ATOMIC_RELAXED);
        B->ent[p] = s | (c << B->sb) | (d << (B->sb + B->hb));
        return;
    }
    uint64_t cr[10], cT[10][MAXE + 1];
    int nc = bt_children(B, j, r, T, cr, cT);
    for (int i = 0; i < nc; i++) bt_dfs(B, j + 1, cr[i], cT[i], fill);
}

typedef struct { uint64_t r; uint64_t T[MAXE + 1]; } btnode_t;

static struct {
    btab_t *B; btnode_t *nodes; int nnodes, j0, fill;
    atomic_int next;
} BTJOB;

static void *bt_worker(void *arg)
{
    (void)arg;
    for (;;) {
        int i = atomic_fetch_add(&BTJOB.next, 1);
        if (i >= BTJOB.nnodes) break;
        bt_dfs(BTJOB.B, BTJOB.j0, BTJOB.nodes[i].r, BTJOB.nodes[i].T, BTJOB.fill);
    }
    return NULL;
}

static void bt_run_pass(btab_t *B, btnode_t *nodes, int nn, int j0, int fill, int nthreads)
{
    BTJOB.B = B; BTJOB.nodes = nodes; BTJOB.nnodes = nn; BTJOB.j0 = j0; BTJOB.fill = fill;
    atomic_store(&BTJOB.next, 0);
    pthread_t th[256];
    for (int i = 0; i < nthreads; i++) pthread_create(&th[i], NULL, bt_worker, NULL);
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);
}

static void bt_free(btab_t *B)
{
    free(B->ent); free(B->idx); free(B->pos);
    memset(B, 0, sizeof *B);
}

static void bt_build(btab_t *B, int e, int K, int w, int H, int nthreads, int verbose)
{
    double t0 = now_sec();
    memset(B, 0, sizeof *B);
    B->e = e; B->K = K; B->w = w; B->H = H; B->L = K + H;
    if (K < 2 || K > 13 || w < 1 || w >= K || H < 1 || H > K || B->L > 18) {
        fprintf(stderr, "bad table parameters K=%d w=%d H=%d\n", K, w, H);
        exit(2);
    }
    B->sb = bitsfor(P10[w] - 1);
    B->hb = bitsfor(P10[H] - 1);
    if (B->sb + 2 * B->hb > 64) { fprintf(stderr, "entry packing overflow\n"); exit(2); }
    B->smask = (1ull << B->sb) - 1;
    B->hmask = (1ull << B->hb) - 1;
    B->nbuck = P10[K - w];
    B->idx = big_alloc(sizeof(uint32_t) * (B->nbuck + 1));
    if (B->idx) memset(B->idx, 0, sizeof(uint32_t) * (B->nbuck + 1));
    if (!B->idx) { fprintf(stderr, "out of memory (index)\n"); exit(2); }

    /* breadth-first to level j0, then parallel DFS below */
    int j0 = K < 5 ? K : 5;
    int cap = 1;
    for (int i = 0; i < j0; i++) cap *= 10;
    btnode_t *cur = malloc(sizeof(btnode_t) * (size_t)cap), *nxt = malloc(sizeof(btnode_t) * (size_t)cap);
    int ncur = 1;
    cur[0].r = 0;
    memset(cur[0].T, 0, sizeof cur[0].T);
    for (int j = 0; j < j0; j++) {
        int nn = 0;
        for (int i = 0; i < ncur; i++) {
            uint64_t cr[10], cT[10][MAXE + 1];
            int nc = bt_children(B, j, cur[i].r, cur[i].T, cr, cT);
            for (int k = 0; k < nc; k++) {
                nxt[nn].r = cr[k];
                memcpy(nxt[nn].T, cT[k], sizeof cT[k]);
                nn++;
            }
        }
        btnode_t *t = cur; cur = nxt; nxt = t; ncur = nn;
    }
    free(nxt);

    bt_run_pass(B, cur, ncur, j0, 0, nthreads);         /* counts */
    uint64_t tot = 0;
    for (uint64_t q = 0; q < B->nbuck; q++) {
        uint64_t c = B->idx[q];
        if (tot > 0xffffffffull) { fprintf(stderr, "table too large for 32-bit index\n"); exit(2); }
        B->idx[q] = (uint32_t)tot;
        tot += c;
    }
    if (tot > 0xffffffffull) { fprintf(stderr, "table too large for 32-bit index\n"); exit(2); }
    B->idx[B->nbuck] = (uint32_t)tot;
    B->nent = tot;
    B->ent = big_alloc(sizeof(uint64_t) * (tot ? tot : 1));
    B->pos = malloc(sizeof(uint32_t) * B->nbuck);
    if (!B->ent || !B->pos) { fprintf(stderr, "out of memory (table, %llu entries)\n", (unsigned long long)tot); exit(2); }
    memcpy(B->pos, B->idx, sizeof(uint32_t) * B->nbuck);
    bt_run_pass(B, cur, ncur, j0, 1, nthreads);         /* fill */
    for (uint64_t q = 0; q < B->nbuck; q++)
        if (B->pos[q] != B->idx[q + 1]) { fprintf(stderr, "table fill mismatch\n"); exit(2); }
    free(B->pos); B->pos = NULL;
    free(cur);
    if (verbose)
        fprintf(stderr, "# table e=%d K=%d w=%d H=%d: %llu residues (5^K = %.0f), %.1f MB, %.1f s\n",
                e, K, w, H, (unsigned long long)tot, pow(5, K),
                (tot * 8.0 + (B->nbuck + 1) * 4.0) / 1e6, now_sec() - t0);
}

/* ---------------------------------------------------------------------- */
/* Search context (one per thread)                                         */
/* ---------------------------------------------------------------------- */
typedef struct {
    uint64_t blocks, nodes, leaves, hits, s1, s2, s3, sols;
} stats_t;

typedef struct {
    const btab_t *B;
    int e, m, K, w, H, G, sb, hb;
    uint64_t smask, hmask, PH, PG;
    /* per block */
    uint64_t R, Rh, Ihi, Ilo;
    int ok0, ok1;
    double a[MAXE + 1], phi0, delta;
    stats_t st;
    /* leaf prefetch queue (see push_leaf) */
    uint64_t lq_ua[16], lq_cnt;
    uint32_t lq_q[16], lq_lo[16], lq_hi[16];
} ctx_t;

static pthread_mutex_t SOL_LOCK = PTHREAD_MUTEX_INITIALIZER;
static u128 *SOLS;
static int NSOLS, CAPSOLS, QUIET;
static uint64_t UNIT_LO = 0, UNIT_HI = UINT64_MAX;   /* -u a:b (one decade only) */

static void report(ctx_t *c, u128 n)
{
    char sn[64], sp[BN_LIMBS * 9 + 16];
    bn_t p;
    bn_pow(&p, n, c->e);
    u128_str(n, sn);
    bn_str(&p, sp);
    pthread_mutex_lock(&SOL_LOCK);
    if (NSOLS == CAPSOLS) {
        CAPSOLS = CAPSOLS ? 2 * CAPSOLS : 1024;
        SOLS = realloc(SOLS, sizeof(u128) * (size_t)CAPSOLS);
    }
    SOLS[NSOLS++] = n;
    if (!QUIET) { printf("FOUND n = %s  n^%d = %s\n", sn, c->e, sp); fflush(stdout); }
    pthread_mutex_unlock(&SOL_LOCK);
    c->st.sols++;
}

/* v(u) = phi0 + sum_{i=1..e} a_i u^i  (Horner) */
static inline double veval(const ctx_t *c, double u)
{
    const double *a = c->a;
    switch (c->e) {
    case 5: return c->phi0 + u * (a[1] + u * (a[2] + u * (a[3] + u * (a[4] + u * a[5]))));
    case 3: return c->phi0 + u * (a[1] + u * (a[2] + u * a[3]));
    default: {
        double acc = a[c->e];
        for (int i = c->e - 1; i >= 1; i--) acc = acc * u + a[i];
        return c->phi0 + acc * u;
    }
    }
}

/* Can a node whose v-values lie in [va, vb] contain a solution?  The top   */
/* digits of n^e there are the digits of I0 + floor(v) = Ihi*10^G + low,   */
/* with a possible carry of 1 into Ihi.                                     */
static inline int node_ok(const ctx_t *c, double va, double vb)
{
    double fa = floor(va - EPS), fb = floor(vb + EPS);
    if (fa < 0) fa = 0;                 /* v >= 0 exactly for u >= 0 */
    uint64_t xa = c->Ilo + (uint64_t)fa, xb = c->Ilo + (uint64_t)fb;
    if (xa >= c->PG) {
        if (!c->ok1) return 0;
        xa -= c->PG; xb -= c->PG;
    } else if (xb >= c->PG) {
        return c->ok0 | c->ok1;         /* carry inside the node */
    } else if (!c->ok0) {
        return 0;
    }
    int k = ndig(xb - xa);              /* xa, xb agree above digit k or k+1 */
    uint64_t pa = xa / P10[k];
    if (pa != xb / P10[k]) { k++; pa /= 10; }
    return odd_fixed(pa, c->G - k);
}

/* stage 2: top digits of n^e for one u, including 3 digits below 10^E */
static inline int stage2(const ctx_t *c, uint64_t u)
{
    double v = veval(c, (double)u);
    double f1 = floor(v - c->delta), f2 = floor(v + c->delta);
    if (f1 != f2 || f1 < 0) return 1;
    uint64_t x = c->Ilo + (uint64_t)f1;
    if (x >= c->PG) {
        if (!c->ok1) return 0;
        x -= c->PG;
    } else if (!c->ok0) {
        return 0;
    }
    if (!odd_fixed(x, c->G)) return 0;
    double fr = v - f1;
    double z1 = floor((fr - c->delta) * 1000.0), z2 = floor((fr + c->delta) * 1000.0);
    if (z1 != z2 || z1 < 0 || z1 > 999) return 1;
    return odd_fixed((uint64_t)z1, 3);
}

/* a candidate that passed stage 1 */
static __attribute__((noinline)) void cand2(ctx_t *c, uint64_t u)
{
    c->st.s1++;
    if (!stage2(c, u)) return;
    c->st.s2++;
    u128 n = (u128)c->R * P10[c->K] + u;
    if (exact_ok(n, c->e)) report(c, n);
}

static const uint64_t P10C[20] = {
    1ull, 10ull, 100ull, 1000ull, 10000ull, 100000ull, 1000000ull, 10000000ull,
    100000000ull, 1000000000ull, 10000000000ull, 100000000000ull, 1000000000000ull,
    10000000000000ull, 100000000000000ull, 1000000000000000ull, 10000000000000000ull,
    100000000000000000ull, 1000000000000000000ull, 10000000000000000000ull };

/* stage 1 over one bucket; H is a literal at the call sites below */
static inline __attribute__((always_inline))
void scan_h(ctx_t *c, uint64_t ua, uint32_t lo, uint32_t hi, const int H)
{
    const uint64_t *ent = c->B->ent;
    const int sb = c->sb, sh = c->sb + c->hb;
    const uint64_t smask = c->smask, hmask = c->hmask, Rh = c->Rh;
    for (uint32_t p = lo; p < hi; p++) {
        uint64_t E = ent[p];
        uint64_t sum = ((E >> sb) & hmask) + (E >> sh) * Rh;
        if (!(sum & 1)) continue;           /* digit K of n^e is even */
        if (odd_fixed(sum % P10C[H], H)) cand2(c, ua + (E & smask));
    }
}

/* Leaves are queued so that the bucket index and the bucket itself can be */
/* prefetched: idx[q] when a leaf is queued, ent[idx[q]] LQD leaves later,  */
/* and the bucket is scanned LQ leaves later.                               */
#define LQ  16
#define LQD 8

static void scan_leaf(ctx_t *c, int s)
{
    uint64_t ua = c->lq_ua[s];
    uint32_t lo = c->lq_lo[s], hi = c->lq_hi[s];
    c->st.leaves++;
    c->st.hits += hi - lo;
    switch (c->H) {
    case 4: scan_h(c, ua, lo, hi, 4); break;
    case 5: scan_h(c, ua, lo, hi, 5); break;
    case 6: scan_h(c, ua, lo, hi, 6); break;
    case 7: scan_h(c, ua, lo, hi, 7); break;
    default: scan_h(c, ua, lo, hi, c->H); break;
    }
}

static inline void lq_resolve(ctx_t *c, int s)
{
    const btab_t *B = c->B;
    uint32_t q = c->lq_q[s], lo = B->idx[q], hi = B->idx[q + 1];
    c->lq_lo[s] = lo;
    c->lq_hi[s] = hi;
    __builtin_prefetch(&B->ent[lo]);
    if (hi - lo > 8) __builtin_prefetch(&B->ent[lo + 8]);
}

static inline void push_leaf(ctx_t *c, uint64_t ua)
{
    uint64_t i = c->lq_cnt++;
    int s = (int)(i % LQ);
    if (i >= LQ) scan_leaf(c, s);       /* leaf i-LQ held this slot */
    c->lq_ua[s] = ua;
    c->lq_q[s] = (uint32_t)(ua / P10[c->w]);
    __builtin_prefetch(&c->B->idx[c->lq_q[s]]);
    if (i >= LQD) lq_resolve(c, (int)((i - LQD) % LQ));
}

static void drain_leaves(ctx_t *c)
{
    uint64_t n = c->lq_cnt;
    for (uint64_t i = n > LQD ? n - LQD : 0; i < n; i++) lq_resolve(c, (int)(i % LQ));
    for (uint64_t i = n > LQ ? n - LQ : 0; i < n; i++) scan_leaf(c, (int)(i % LQ));
    c->lq_cnt = 0;
}

/* node u in [ua, ua + 10^t) with v(ua) = va, v(ua + 10^t) = vb; t > w */
static void bdfs(ctx_t *c, uint64_t ua, int t, double va, double vb)
{
    c->st.nodes++;
    uint64_t h = P10[t - 1];
    double v[11];
    v[0] = va; v[10] = vb;
    for (int i = 1; i < 10; i++) v[i] = veval(c, (double)(ua + (uint64_t)i * h));
    if (t - 1 == c->w) {
        for (int i = 0; i < 10; i++)
            if (node_ok(c, v[i], v[i + 1])) push_leaf(c, ua + (uint64_t)i * h);
    } else {
        for (int i = 0; i < 10; i++)
            if (node_ok(c, v[i], v[i + 1])) bdfs(c, ua + (uint64_t)i * h, t - 1, v[i], v[i + 1]);
    }
}

static uint64_t parse_digits(const char *s, int len)
{
    uint64_t x = 0;
    for (int i = 0; i < len; i++) x = x * 10 + (uint64_t)(s[i] - '0');
    return x;
}

/* one block n in [R*10^K, (R+1)*10^K); Rpow = R^e exactly */
static void process_block(ctx_t *c, uint64_t R, const bn_t *Rpow)
{
    int e = c->e, K = c->K, G = c->G;
    c->st.blocks++;
    c->R = R;
    c->Rh = R % c->PH;
    /* scale: v grows by <= 1 per leaf (slope taken at the block's end) */
    double lg = log10((double)(R + 1)) + K;
    int E = (int)ceil(log10((double)e) + (e - 1) * lg + c->w);
    int S = E - e * K;                  /* F(0)/10^E = R^e / 10^S */
    char s[BN_LIMBS * 9 + 64];
    int len = bn_str(Rpow, s);
    c->phi0 = 0;
    if (S >= 0) {
        int il = len - S;               /* digits of I0 */
        if (il <= G) { fprintf(stderr, "block R=%llu: I0 too short\n", (unsigned long long)R); exit(3); }
        double ph = 0, sc = 0.1;
        for (int i = il; i < len && i < il + 18; i++, sc *= 0.1) ph += (s[i] - '0') * sc;
        c->phi0 = ph;
        len = il;
    } else {
        for (int i = 0; i < -S; i++) s[len++] = '0';
    }
    if (len <= G || len - G > 18) {
        fprintf(stderr, "block R=%llu: I0 has %d digits (G=%d)\n", (unsigned long long)R, len, G);
        exit(3);
    }
    c->Ihi = parse_digits(s, len - G);
    c->Ilo = parse_digits(s + len - G, G);
    c->ok0 = odd_plain(c->Ihi);
    c->ok1 = odd_plain(c->Ihi + 1);
    if (!c->ok0 && !c->ok1) return;
    double Rd = (double)R;
    for (int i = 1; i <= e; i++) {
        double rp = 1;
        for (int k = 0; k < e - i; k++) rp *= Rd;
        c->a[i] = BINOM[e][i] * rp * pow(10.0, (double)((e - i) * K - E));
    }
    double vb = veval(c, (double)P10[K]);
    c->delta = 4e-15 * (vb > 1 ? vb : 1);
    if (c->delta > EPS / 10) { fprintf(stderr, "precision too low (K-w too large)\n"); exit(3); }
    if (node_ok(c, c->phi0, vb)) {
        bdfs(c, 0, K, c->phi0, vb);
        drain_leaves(c);
    }
}

/* exact top-digit test for n in [p*10^s, (p+1)*10^s): A = p^e, B = (p+1)^e */
static int prefix_ok(const bn_t *A, const bn_t *B)
{
    char sa[BN_LIMBS * 9 + 16], sb[BN_LIMBS * 9 + 16];
    bn_t B1 = *B;
    bn_sub1(&B1);
    int la = bn_str(A, sa), lb = bn_str(&B1, sb);
    if (la != lb) return 1;
    for (int i = 0; i < la && sa[i] == sb[i]; i++)
        if (!((sa[i] - '0') & 1)) return 0;
    return 1;
}

/* DFS over the top digits of n; p has t digits and pp = p^e */
static void rdfs(ctx_t *c, uint64_t p, int t, const bn_t *pp)
{
    if (t == c->m - c->K) { process_block(c, p, pp); return; }
    bn_t pw[11];
    for (int d = 0; d <= 10; d++) bn_pow(&pw[d], (u128)(p * 10 + (uint64_t)d), c->e);
    for (int d = 0; d < 10; d++)
        if (prefix_ok(&pw[d], &pw[d + 1])) rdfs(c, p * 10 + (uint64_t)d, t + 1, &pw[d]);
}

/* ---------------------------------------------------------------------- */
/* Driver: work units are the valid top-digit prefixes at depth t0.        */
/* ---------------------------------------------------------------------- */
static struct {
    int e, m, K, w, H, t0, brute;
    const btab_t *B;
    uint64_t *units, nunits;            /* block mode: prefixes; brute: chunk count */
    uint64_t blo, bhi, bchunk;          /* brute mode range */
    atomic_ullong next, done;
    stats_t st;
    pthread_mutex_t lock;
} JOB = { .lock = PTHREAD_MUTEX_INITIALIZER };

static void stats_add(stats_t *a, const stats_t *b)
{
    a->blocks += b->blocks; a->nodes += b->nodes; a->leaves += b->leaves;
    a->hits += b->hits; a->s1 += b->s1; a->s2 += b->s2; a->s3 += b->s3;
    a->sols += b->sols;
}

static void collect_units(int e, uint64_t p, int t, int t0, uint64_t **arr, uint64_t *n, uint64_t *cap)
{
    if (t == t0) {
        if (*n == *cap) { *cap = *cap ? 2 * *cap : 4096; *arr = realloc(*arr, sizeof(uint64_t) * *cap); }
        (*arr)[(*n)++] = p;
        return;
    }
    bn_t pw[11];
    for (int d = 0; d <= 10; d++) bn_pow(&pw[d], (u128)(p * 10 + (uint64_t)d), e);
    for (int d = (t == 0); d < 10; d++)
        if (prefix_ok(&pw[d], &pw[d + 1])) collect_units(e, p * 10 + (uint64_t)d, t + 1, t0, arr, n, cap);
}

static void brute_range(ctx_t *c, uint64_t lo, uint64_t hi)   /* n in [lo, hi) */
{
    for (uint64_t n = lo | 1; n < hi; n += 2) {
        if (n >= 100000) {              /* n^e has >= 9 digits: test the low 9 first */
            uint64_t x = n % 1000000000ull, y = x;
            for (int i = 1; i < c->e; i++) y = y * x % 1000000000ull;
            if (!odd_fixed(y, 9)) continue;
        }
        c->st.s3++;
        if (exact_ok(n, c->e)) report(c, n);
    }
}

static void *search_worker(void *arg)
{
    (void)arg;
    ctx_t c;
    memset(&c, 0, sizeof c);
    c.e = JOB.e; c.m = JOB.m;
    if (!JOB.brute) {
        c.B = JOB.B; c.K = JOB.K; c.w = JOB.w; c.H = JOB.H; c.G = JOB.K - JOB.w + 1;
        c.sb = JOB.B->sb; c.hb = JOB.B->hb; c.smask = JOB.B->smask; c.hmask = JOB.B->hmask;
        c.PH = P10[JOB.H]; c.PG = P10[c.G];
    }
    for (;;) {
        uint64_t i = atomic_fetch_add(&JOB.next, 1);
        if (i >= JOB.nunits) break;
        if (JOB.brute) {
            uint64_t lo = JOB.blo + i * JOB.bchunk, hi = lo + JOB.bchunk;
            brute_range(&c, lo, hi < JOB.bhi ? hi : JOB.bhi);
        } else {
            bn_t pp;
            bn_pow(&pp, JOB.units[i], c.e);
            rdfs(&c, JOB.units[i], JOB.t0, &pp);
        }
        atomic_fetch_add(&JOB.done, 1);
    }
    pthread_mutex_lock(&JOB.lock);
    stats_add(&JOB.st, &c.st);
    pthread_mutex_unlock(&JOB.lock);
    return NULL;
}

static void run_threads(int nthreads, const char *tag)
{
    pthread_t th[256];
    double t0 = now_sec(), last = t0;
    atomic_store(&JOB.next, 0);
    atomic_store(&JOB.done, 0);
    memset(&JOB.st, 0, sizeof JOB.st);
    for (int i = 0; i < nthreads; i++) pthread_create(&th[i], NULL, search_worker, NULL);
    while (!QUIET) {
        uint64_t d = atomic_load(&JOB.done);
        if (d >= JOB.nunits) break;
        usleep(200000);
        double t = now_sec();
        if (t - last >= 5 && t - t0 >= 5) {
            last = t;
            double f = (double)atomic_load(&JOB.done) / (double)JOB.nunits;
            fprintf(stderr, "\r# %s: %.2f%% of %llu units, %.0f s elapsed, ETA %.0f s   ", tag, 100 * f,
                    (unsigned long long)JOB.nunits, t - t0, f > 0 ? (t - t0) * (1 - f) / f : 0.0);
        }
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);
    if (!QUIET && now_sec() - t0 >= 5) fprintf(stderr, "\r%80s\r", "");
}

/* search one decade 10^(m-1) <= n < 10^m; mode 0 auto, 1 brute, 2 block */
static stats_t run_decade(int e, int m, int Kmax, int wmax, int Hmax, int nthreads, int mode,
                          btab_t *B, int verbose)
{
    JOB.e = e; JOB.m = m;
    char tag[64];
    snprintf(tag, sizeof tag, "e=%d m=%d", e, m);
    if (mode == 1 || (mode == 0 && m <= 9)) {
        JOB.brute = 1;
        JOB.blo = m == 1 ? 1 : P10[m - 1];
        JOB.bhi = P10[m];
        JOB.bchunk = 1 << 20;
        JOB.nunits = (JOB.bhi - JOB.blo + JOB.bchunk - 1) / JOB.bchunk;
        run_threads(nthreads, tag);
        return JOB.st;
    }
    if (m < 6) { fprintf(stderr, "block method needs m >= 6\n"); exit(2); }
    int K = Kmax < m - 4 ? Kmax : m - 4;
    int w = K == Kmax ? wmax : (int)lround(K * (double)wmax / Kmax);
    if (w > K - 1) w = K - 1;
    if (w < 1) w = 1;
    if (K - w > 9) w = K - 9;
    int H = Hmax;
    if (H > K) H = K;
    if (H > 18 - K) H = 18 - K;
    if (!B->ent || B->e != e || B->K != K || B->w != w || B->H != H) {
        bt_free(B);
        bt_build(B, e, K, w, H, nthreads, verbose);
    }
    JOB.brute = 0;
    JOB.B = B; JOB.K = K; JOB.w = w; JOB.H = H;
    JOB.t0 = m - K < 7 ? m - K : 7;
    uint64_t cap = 0;
    JOB.nunits = 0;
    free(JOB.units);
    JOB.units = NULL;
    collect_units(e, 0, 0, JOB.t0, &JOB.units, &JOB.nunits, &cap);
    if (UNIT_LO || UNIT_HI < JOB.nunits) {       /* -u a:b: only units [a, b) */
        uint64_t a = UNIT_LO < JOB.nunits ? UNIT_LO : JOB.nunits;
        uint64_t b = UNIT_HI < JOB.nunits ? UNIT_HI : JOB.nunits;
        if (b < a) b = a;
        printf("# e=%d m=%d: units [%llu, %llu) of %llu (prefixes of %d digits)\n", e, m,
               (unsigned long long)a, (unsigned long long)b, (unsigned long long)JOB.nunits, JOB.t0);
        fflush(stdout);
        memmove(JOB.units, JOB.units + a, sizeof(uint64_t) * (size_t)(b - a));
        JOB.nunits = b - a;
    } else if (verbose) {
        printf("# e=%d m=%d: %llu units (prefixes of %d digits), table K=%d w=%d H=%d\n", e, m,
               (unsigned long long)JOB.nunits, JOB.t0, K, w, H);
        fflush(stdout);
    }
    if (JOB.nunits) run_threads(nthreads, tag);
    else memset(&JOB.st, 0, sizeof JOB.st);
    return JOB.st;
}

static int sol_cmp(const void *a, const void *b)
{
    u128 x = *(const u128 *)a, y = *(const u128 *)b;
    return x < y ? -1 : x > y;
}

static void print_stats(int e, int m, const stats_t *s, double secs)
{
    printf("# e=%d m=%2d (n < 10^%d): blocks %llu nodes %llu leaves %llu cand %llu s1 %llu s2 %llu "
           "found %llu  %.2f s\n", e, m, m, (unsigned long long)s->blocks, (unsigned long long)s->nodes,
           (unsigned long long)s->leaves, (unsigned long long)s->hits, (unsigned long long)s->s1,
           (unsigned long long)s->s2, (unsigned long long)s->sols, secs);
    fflush(stdout);
}

/* A030100 (cubes with all odd digits), b-file by G. Resta: cube roots per */
/* decade m = 1..19, and sum / xor of all cube roots below 10^15.           */
static const int A030100_DEC[20] = { 0, 1, 6, 6, 4, 5, 8, 7, 7, 9, 11, 25, 35, 27, 38, 44,
                                     65, 71, 75, 119 };
#define A030100_SUM15 19502607139233227ull
#define A030100_XOR15 1013078088743379ull

static int check_decades(const char *what, int e, int mlo, int mhi, int K, int w, int H,
                         int nthreads, int mode, const int *expect, btab_t *B)
{
    int fails = 0;
    for (int m = mlo; m <= mhi; m++) {
        int before = NSOLS;
        double t0 = now_sec();
        stats_t st = run_decade(e, m, K, w, H, nthreads, mode, B, 0);
        int got = NSOLS - before;
        int ok = expect ? got == expect[m] : 1;
        printf("  %-28s m=%2d: %3d found%s (leaves %llu, %.2f s)\n", what, m, got,
               ok ? "" : "  <-- MISMATCH", (unsigned long long)st.leaves, now_sec() - t0);
        fflush(stdout);
        fails += !ok;
    }
    return fails;
}

static int run_selftest(int nthreads)
{
    int fails = 0;
    btab_t B = { 0 };
    QUIET = 1;
    printf("selftest (%d threads)\n", nthreads);

    /* 1. fifth powers, n < 10^12: exactly 1, 15, 33 */
    NSOLS = 0;
    check_decades("e=5 auto", 5, 1, 12, 9, 3, 6, nthreads, 0, NULL, &B);
    qsort(SOLS, (size_t)NSOLS, sizeof(u128), sol_cmp);
    int ok5 = NSOLS == 3 && SOLS[0] == 1 && SOLS[1] == 15 && SOLS[2] == 33;
    printf("  e=5, n < 10^12: %d solutions %s\n", NSOLS, ok5 ? "= {1, 15, 33}  OK" : "  <-- FAIL");
    fails += !ok5;

    /* 2. cubes, n < 10^15, against the A030100 b-file */
    NSOLS = 0;
    fails += check_decades("e=3 auto (K<=11)", 3, 1, 15, 11, 4, 7, nthreads, 0, A030100_DEC, &B);
    uint64_t sum = 0, x = 0;
    for (int i = 0; i < NSOLS; i++) { sum += (uint64_t)SOLS[i]; x ^= (uint64_t)SOLS[i]; }
    int ok3 = NSOLS == 233 && sum == A030100_SUM15 && x == A030100_XOR15;
    printf("  e=3, n < 10^15: %d solutions, sum %llu, xor %llu %s\n", NSOLS, (unsigned long long)sum,
           (unsigned long long)x, ok3 ? " OK (A030100)" : "  <-- FAIL");
    fails += !ok3;

    /* 3. block method on small decades (tiny tables) vs the b-file */
    NSOLS = 0;
    fails += check_decades("e=3 block, K=m-4", 3, 6, 9, 11, 4, 7, nthreads, 2, A030100_DEC, &B);

    /* 4. other table parameters on the same decades */
    NSOLS = 0;
    fails += check_decades("e=3 block K=7 w=2 H=7", 3, 12, 14, 7, 2, 7, nthreads, 2, A030100_DEC, &B);
    NSOLS = 0;
    fails += check_decades("e=3 block K=9 w=5 H=4", 3, 14, 15, 9, 5, 4, nthreads, 2, A030100_DEC, &B);

    bt_free(&B);
    printf("selftest %s (%d failure%s)\n", fails ? "FAILED" : "passed", fails, fails == 1 ? "" : "s");
    return fails ? 1 : 0;
}

static void usage(void)
{
    fprintf(stderr,
            "usage: a137468 [-e exp] [-m lo:hi] [-K k] [-w w] [-H h] [-t threads] [-u a:b] [--brute|--block] [-q]\n"
            "       a137468 --selftest [-t threads]\n"
            "  searches n with 10^(lo-1) <= n < 10^hi for n^exp having only odd digits\n"
            "  defaults: -e 5 -m 1:16 -K 12 -w 5 -H 6 (table of 5^K entries, 8 bytes each)\n"
            "  -u a:b  search only work units [a, b) of the single decade given by -m m:m\n");
    exit(2);
}

int main(int argc, char **argv)
{
    int e = 5, mlo = 1, mhi = 16, K = 12, w = 5, H = 6, mode = 0, selftest = 0;
    int nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "--selftest")) selftest = 1;
        else if (!strcmp(a, "--brute")) mode = 1;
        else if (!strcmp(a, "--block")) mode = 2;
        else if (!strcmp(a, "-q")) QUIET = 1;
        else if (i + 1 < argc && !strcmp(a, "-e")) e = atoi(argv[++i]);
        else if (i + 1 < argc && !strcmp(a, "-K")) K = atoi(argv[++i]);
        else if (i + 1 < argc && !strcmp(a, "-w")) w = atoi(argv[++i]);
        else if (i + 1 < argc && !strcmp(a, "-H")) H = atoi(argv[++i]);
        else if (i + 1 < argc && !strcmp(a, "-t")) nthreads = atoi(argv[++i]);
        else if (i + 1 < argc && !strcmp(a, "-u")) {
            const char *s = argv[++i], *c = strchr(s, ':');
            if (!c) usage();
            UNIT_LO = strtoull(s, NULL, 10);
            UNIT_HI = c[1] ? strtoull(c + 1, NULL, 10) : UINT64_MAX;
        }
        else if (i + 1 < argc && !strcmp(a, "-m")) {
            const char *s = argv[++i], *c = strchr(s, ':');
            if (c) { mlo = atoi(s); mhi = atoi(c + 1); } else { mlo = 1; mhi = atoi(s); }
        } else usage();
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 256) nthreads = 256;
    init_tables();
    if (selftest) return run_selftest(nthreads);
    if (e < 3 || e > MAXE || !(e & 1) || mlo < 1 || mhi < mlo || mhi > 26) usage();
    if ((UNIT_LO || UNIT_HI != UINT64_MAX) && mlo != mhi) { fprintf(stderr, "-u needs a single decade (-m m:m)\n"); return 2; }
    if (e * mhi > (BN_LIMBS - 2) * 9) { fprintf(stderr, "n^e too large for BN_LIMBS\n"); return 2; }

    btab_t B = { 0 };
    double t0 = now_sec();
    printf("# a137468: e=%d, decades m=%d..%d, K=%d w=%d H=%d, %d threads\n", e, mlo, mhi, K, w, H, nthreads);
    fflush(stdout);
    for (int m = mlo; m <= mhi; m++) {
        double t1 = now_sec();
        stats_t st = run_decade(e, m, K, w, H, nthreads, mode, &B, 1);
        print_stats(e, m, &st, now_sec() - t1);
    }
    qsort(SOLS, (size_t)NSOLS, sizeof(u128), sol_cmp);
    printf("# done: %s n < 10^%d searched (n^%d < 10^%d), %.1f s; %d solution%s:",
           mlo == 1 ? "all" : "decades of", mhi, e, e * mhi, now_sec() - t0, NSOLS, NSOLS == 1 ? "" : "s");
    for (int i = 0; i < NSOLS; i++) {
        char s[64];
        u128_str(SOLS[i], s);
        printf(" %s", s);
    }
    printf("\n");
    bt_free(&B);
    return 0;
}
