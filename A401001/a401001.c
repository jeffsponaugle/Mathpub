/*
 * a401001.c — fast multithreaded search for terms of OEIS A401001.
 *
 * A401001: numbers k such that the digit sum s_b(k) of k in base b is not prime
 * for every base b with 2 <= b <= floor(sqrt(k)).
 * Known terms: 1, 2, 3, 4, 8, 16, 64, 114, 190, 204, 294, 366, 378, 390, 554, 1470, 1650.
 *
 * Method
 * ------
 * Integers are processed in chunks of 2^18, held as 4096 64-bit words: bit i of
 * word w stands for k = c0 + 64w + i (c0 = chunk start, a multiple of 2^18). For
 * each base b = 2, 3, ..., BM we compute, for every still-live word, the 64-bit
 * mask of positions whose base-b digit sum is prime and clear those bits. The
 * mask costs O(1) per word (no per-number work):
 *
 *   b = 2^j, j <= 5   s_b(c0 + 64w + i) = s_b(c0) + s_b(64w) + s_b(i)  (disjoint
 *                     bits), so mask = MP_j[s_b(c0) + s_b(64w)].
 *   b = 2^j, j >= 6   the same with s_b(i) = i: mask = 64-bit window of the prime
 *                     bitmap starting at s_b(c0) + s_b(64w).
 *   b in {3,5,6,7}    B = b^m >= 64. With K0 = qB + lo, s_b(K0 + i) = s_b(q) +
 *                     s_b(lo + i) until lo + i reaches B, so
 *                     mask = TAB[s_b(q)][lo] | TAB[s_b(q+1)][0] << (B - lo).
 *   9 <= b < 64       B = b^2, lo = l1*b + l0: s_b(K0 + i) = s_b(q) + l1 +
 *                     (l0+i)/b + (l0+i)%b before the crossing, so
 *                     mask = G[s_b(q) + l1][l0] (cut at the crossing) | G[s_b(q+1)][0] << t.
 *   b >= 64           B = b: a word spans at most two runs of consecutive digit
 *                     sums, s_b(q) + lo + i and s_b(q+1) + (i - (b - lo)), so the
 *                     mask is two 64-bit windows of the prime bitmap.
 *
 * s_b(q) for the consecutive q values touched by a chunk is filled incrementally.
 * Words whose bits are all dead leave the live list. Because s_b(k) == k (mod b-1),
 * for odd b and even k the digit sum is even (prime only if it equals 2); so odd
 * bases are applied only to words that still have odd k alive. This is only a
 * filter: every number that survives the bitmask stage — and the last few live
 * words of each chunk — is decided by an exact check of all bases
 * 2..floor(sqrt(k)), so no skipped base can hide a term or create a false one.
 *
 * Integers below max(2^18, (BM+1)^2) are checked directly.
 *
 * usage: a401001 [options] START END      (searches START <= k < END)
 *   numbers may be written 123, 1e12, 10^12, 2^40, or sums like 10^12+5
 */
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <signal.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#include <time.h>
#include <unistd.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef int32_t i32;
typedef uint16_t u16;
typedef uint8_t u8;

#define LOGW 12
#define NW (1u << LOGW)          /* words per chunk */
#define CHUNK ((u64)NW << 6)     /* integers per chunk = 2^18 */
#define ODD 0xAAAAAAAAAAAAAAAAull /* odd bit positions = odd k (word starts are even) */
#define MAXBM 1024
#define PAD 2048 /* zero bits below index 0 of the prime window bitmap */
#define TOPN 24
#define SMAX 4160 /* >= max over classes of CHUNK/B + 3 */

/* ------------------------------------------------------------ options --- */
static u64 gL, gR;           /* search [gL, gR) */
static u64 gStart;           /* original START (for reporting when resuming) */
static int BM = 256;         /* largest base handled by the bitmask stage */
static u32 SLOW_T = 2;       /* finish a chunk exactly once <= SLOW_T live words remain */
static int skip_odd = 1;
static int nthreads = 0;
static int quiet = 0;
static const char *ckpt_path = NULL;

/* --------------------------------------------------------- primality --- */
static u64 *sv; /* bitset, bit n = n is prime, n < SVN */
#define SVN ((u64)1 << 26)

static inline u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((unsigned __int128)a * b % m); }
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod(r, a, m);
        a = mulmod(a, a, m);
        e >>= 1;
    }
    return r;
}
static int isprime_big(u64 n) { /* deterministic Miller-Rabin for 64-bit n */
    static const u64 P[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++)
        if (n % P[i] == 0) return n == P[i];
    u64 d = n - 1;
    int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod(P[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int r = 1; r < s && !ok; r++) {
            x = mulmod(x, x, n);
            ok = x == n - 1;
        }
        if (!ok) return 0;
    }
    return 1;
}
static inline int isprime_s(u64 n) { return n < SVN ? (int)((sv[n >> 6] >> (n & 63)) & 1) : isprime_big(n); }

static void build_sieve(void) {
    u8 *c = calloc(SVN, 1);
    for (u64 i = 2; i * i < SVN; i++)
        if (!c[i]) for (u64 j = i * i; j < SVN; j += i) c[j] = 1;
    sv = calloc(SVN / 64, 8);
    for (u64 i = 2; i < SVN; i++)
        if (!c[i]) sv[i >> 6] |= 1ull << (i & 63);
    free(c);
}

/* ------------------------------------------------------- digit sums --- */
static inline u64 dsum(u64 k, u64 b) {
    u64 s = 0;
    while (k) {
        u64 q = k / b;
        s += k - q * b;
        k = q;
    }
    return s;
}
static inline u64 dsum_any(u64 k, u64 b) {
    if ((b & (b - 1)) == 0) { /* power of two: sum of j-bit fields */
        u32 j = (u32)__builtin_ctzll(b);
        u64 s = 0, m = b - 1;
        while (k) { s += k & m; k >>= j; }
        return s;
    }
    return dsum(k, b);
}
static u64 isqrt64(u64 n) {
    u64 r = (u64)sqrtl((long double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}
/* least base b in [2, isqrt(k)] with prime digit sum; 0 if none (k is a term) */
static u64 exact_w(u64 k) {
    u64 r = isqrt64(k);
    for (u64 b = 2; b <= r; b++)
        if (isprime_s(dsum_any(k, b))) return b;
    return 0;
}
static u32 ndig(u64 x, u32 b) {
    u32 n = 0;
    do { n++; x /= b; } while (x);
    return n;
}
/* floor(x / D) == (x * mag(D)) >> 40 whenever x * D < 2^40 */
static u64 mag(u32 D) { return ((u64)1 << 40) / D + 1; }

/* ------------------------------------------- prime window bitmap ------ */
/* 8 bit-shifted byte copies so that a 64-bit window at any bit offset is one load */
static u8 *pwin;
static u32 PWL;
static inline u64 WND(i32 x) {
    u32 xp = (u32)(x + PAD);
    u64 v;
    memcpy(&v, pwin + (size_t)(xp & 7) * PWL + (xp >> 3), 8);
    return v;
}
static void build_pwin(u32 pmax) {
    u32 nbits = PAD + pmax + 256;
    PWL = nbits / 8 + 16;
    pwin = calloc(8 * (size_t)PWL, 1);
    for (u32 s = 0; s < 8; s++)
        for (u32 p = 0; p + s < nbits; p++) {
            i32 v = (i32)(p + s) - PAD;
            if (v >= 2 && isprime_s((u64)v)) pwin[(size_t)s * PWL + (p >> 3)] |= (u8)(1u << (p & 7));
        }
}

/* ---------------------------------------------------- base tables ----- */
enum { C_P, C_PW, C_TAB, C_G, C_W };
typedef struct {
    u32 b, cls, j, B;
    u64 magb, magB;
    u64 *tab;
    u16 *sp;
    u32 rows;
    u32 sblk; /* fill_S block size b^e >= 32 */
    u16 *ts;  /* s_b(x) for x < sblk */
} BInfo;
static BInfo BI[MAXBM + 1];

static u32 s2j(u64 x, u32 j) {
    u32 s = 0;
    u64 m = ((u64)1 << j) - 1;
    while (x) { s += (u32)(x & m); x >>= j; }
    return s;
}

static size_t build_tables(u64 Rmax) {
    size_t bytes = 0;
    for (u32 b = 2; b <= (u32)BM; b++) {
        BInfo *bi = &BI[b];
        bi->b = b;
        bi->magb = mag(b);
        bi->sblk = 1;
        while (bi->sblk < 32) bi->sblk *= b;
        bi->ts = malloc(bi->sblk * sizeof(u16));
        for (u32 x = 0; x < bi->sblk; x++) bi->ts[x] = (u16)dsum(x, b);
        if ((b & (b - 1)) == 0) {
            u32 j = (u32)__builtin_ctz(b);
            bi->j = j;
            bi->sp = malloc(NW * sizeof(u16));
            for (u32 w = 0; w < NW; w++) bi->sp[w] = (u16)s2j((u64)w << 6, j);
            bytes += NW * sizeof(u16);
            if (j < 6) {
                bi->cls = C_P;
                u32 rows = (b - 1) * (64 / j + 2) + 64;
                bi->rows = rows;
                bi->tab = malloc(rows * 8ull);
                for (u32 c = 0; c < rows; c++) {
                    u64 m = 0;
                    for (u32 i = 0; i < 64; i++)
                        if (isprime_s(c + s2j(i, j))) m |= 1ull << i;
                    bi->tab[c] = m;
                }
                bytes += rows * 8ull;
            } else bi->cls = C_PW;
        } else if (b < 8) {
            bi->cls = C_TAB;
            u32 B = 1;
            while (B < 64) B *= b;
            bi->B = B;
            bi->magB = mag(B);
            u32 cmax = (b - 1) * ndig(Rmax / B + 2, b);
            u32 rows = cmax + 2;
            bi->rows = rows;
            bi->tab = calloc((size_t)rows * B, 8);
            for (u32 c = 0; c < rows; c++)
                for (u32 lo = 0; lo < B; lo++) {
                    u64 m = 0;
                    for (u32 i = 0; i < 64 && lo + i < B; i++)
                        if (isprime_s(c + dsum(lo + i, b))) m |= 1ull << i;
                    bi->tab[(size_t)c * B + lo] = m;
                }
            bytes += (size_t)rows * B * 8;
        } else if (b < 64) {
            bi->cls = C_G;
            u32 B = b * b;
            bi->B = B;
            bi->magB = mag(B);
            u32 cmax = (b - 1) * ndig(Rmax / B + 2, b);
            u32 rows = cmax + b + 1;
            bi->rows = rows;
            bi->tab = calloc((size_t)rows * b, 8);
            for (u32 y = 0; y < rows; y++)
                for (u32 l0 = 0; l0 < b; l0++) {
                    u64 m = 0;
                    for (u32 i = 0; i < 64; i++) {
                        u32 z = l0 + i;
                        if (isprime_s(y + z / b + z % b)) m |= 1ull << i;
                    }
                    bi->tab[(size_t)y * b + l0] = m;
                }
            bytes += (size_t)rows * b * 8;
        } else {
            bi->cls = C_W;
            bi->B = b;
            bi->magB = mag(b);
        }
    }
    return bytes;
}

/* S[d] = scale * s_b(q0 + d) for d = 0..cnt-1. Uses s_b(qh*BL + x) = s_b(qh) + s_b(x) for
 * x < BL = b^e: each block of BL values is a vector op on the small table TS = s_b(0..BL-1). */
static void fill_S(u32 *restrict S, u64 q0, u32 cnt, const BInfo *bi, u32 scale) {
    const u32 b = bi->b, BL = bi->sblk;
    const u16 *restrict TS = bi->ts;
    u64 qh = q0 / BL;
    u32 r = (u32)(q0 - qh * BL);
    u32 dg[72], nd = 0, sh = 0;
    for (u64 q = qh; q;) {
        u64 nq = q / b;
        dg[nd] = (u32)(q - nq * b);
        sh += dg[nd++];
        q = nq;
    }
    for (u32 i = nd; i < 72; i++) dg[i] = 0;
    for (u32 d = 0;;) {
        u32 len = BL - r;
        if (len > cnt - d) len = cnt - d;
        const u32 base = sh;
        for (u32 i = 0; i < len; i++) S[d + i] = (base + TS[r + i]) * scale;
        d += len;
        if (d >= cnt) break;
        r = 0;
        u32 i = 0; /* qh++ */
        dg[0]++;
        sh++;
        while (dg[i] == b) {
            dg[i] = 0;
            sh -= b;
            i++;
            dg[i]++;
            sh++;
        }
    }
}

/* ---------------------------------------------------------- passes ---- */
typedef struct {
    u64 alive[NW];
    u64 prevA[NW], prevO[NW];
    u16 LA[2][NW], LO[2][NW];
    u32 S[SMAX];
    u16 *wk; /* check mode only: CHUNK entries */
} Scratch;

/* Apply base bi to the words listed in in[0..n): clear prime-digit-sum bits, record the
 * pre-pass value in prev[], and write the words that still have (alive & keep) to out[]. */
#define PASS_LOOP(MASKEXPR)                                                                                \
    u32 m = 0;                                                                                             \
    for (u32 i = 0; i < n; i++) {                                                                          \
        u32 w = in[i];                                                                                     \
        u64 a = alive[w];                                                                                  \
        prev[i] = a;                                                                                       \
        u64 mk;                                                                                            \
        MASKEXPR;                                                                                          \
        u64 na = a & ~mk;                                                                                  \
        alive[w] = na;                                                                                     \
        out[m] = (u16)w;                                                                                   \
        m += (na & keep) != 0;                                                                             \
    }                                                                                                      \
    return m;

#define PASS_ARGS                                                                                          \
    const BInfo *restrict bi, u64 c0, u64 *restrict alive, const u16 *restrict in, u32 n, u16 *restrict out, \
        u64 *restrict prev, u64 keep, u32 *restrict S

static u32 pass_P(PASS_ARGS) {
    (void)S;
    const u64 *MP = bi->tab;
    const u16 *SP = bi->sp;
    u32 pc = s2j(c0, bi->j);
    PASS_LOOP(mk = MP[pc + SP[w]])
}

static u32 pass_PW(PASS_ARGS) {
    (void)S;
    const u16 *SP = bi->sp;
    i32 pc = (i32)s2j(c0, bi->j);
    PASS_LOOP(mk = WND(pc + SP[w]))
}

static u32 pass_TAB(PASS_ARGS) {
    const u32 B = bi->B;
    const u64 q0 = c0 / B, mg = bi->magB;
    const u32 lo0 = (u32)(c0 - q0 * B);
    fill_S(S, q0, (lo0 + ((u32)in[n - 1] << 6)) / B + 2, bi, B);
    const u64 *T = bi->tab;
    PASS_LOOP(u32 off = lo0 + (w << 6); u32 d = (u32)((off * mg) >> 40); u32 lo = off - d * B; u32 t = B - lo;
              u64 m1 = T[S[d] + lo]; u64 m2 = T[S[d + 1]] << (t & 63);
              mk = m1 | (m2 & ((u64)0 - (u64)(t < 64))))
}

static u32 pass_G(PASS_ARGS) {
    const u32 b = bi->b, B = bi->B;
    const u64 q0 = c0 / B, mg = bi->magB;
    const u32 lo0 = (u32)(c0 - q0 * B);
    fill_S(S, q0, (lo0 + ((u32)in[n - 1] << 6)) / B + 2, bi, b);
    const u64 *G = bi->tab;
    /* row y = s_b(q) + l1, column l0, with lo = l1*b + l0: index (s_b(q) + l1)*b + l0 = S[d] + lo */
    PASS_LOOP(u32 off = lo0 + (w << 6); u32 d = (u32)((off * mg) >> 40); u32 lo = off - d * B; u32 t = B - lo;
              u64 m1 = G[S[d] + lo]; u64 m2 = G[S[d + 1]]; u32 ts = t & 63;
              u64 big = (u64)0 - (u64)(t >= 64); u64 lm = ((1ull << ts) - 1) | big;
              mk = (m1 & lm) | ((m2 << ts) & ~big))
}

static u32 pass_W(PASS_ARGS) {
    const u32 b = bi->b;
    const u64 q0 = c0 / b, mg = bi->magb;
    const u32 lo0 = (u32)(c0 - q0 * b);
    fill_S(S, q0, (lo0 + ((u32)in[n - 1] << 6)) / b + 2, bi, 1);
    /* positions i < r = b - lo: s = S[d] + lo + i;  i >= r: s = S[d+1] + (i - r) */
    PASS_LOOP(u32 off = lo0 + (w << 6); u32 d = (u32)((off * mg) >> 40); u32 lo = off - d * b; u32 r = b - lo;
              u64 w1 = WND((i32)(S[d] + lo)); u64 w2 = WND((i32)S[d + 1] - (i32)r);
              u64 lm = ((1ull << (r & 63)) - 1) | ((u64)0 - (u64)(r >= 64)); mk = (w1 & lm) | (w2 & ~lm))
}

#ifdef PROF
#include <mach/mach_time.h>
static _Atomic u64 prof_t[MAXBM + 1], prof_n[MAXBM + 1], prof_p[MAXBM + 1];
#endif
static inline u32 run_pass_(const BInfo *bi, u64 c0, Scratch *sc, const u16 *in, u32 n, u16 *out, u64 *prev,
                           u64 keep) {
    switch (bi->cls) {
    case C_P: return pass_P(bi, c0, sc->alive, in, n, out, prev, keep, sc->S);
    case C_PW: return pass_PW(bi, c0, sc->alive, in, n, out, prev, keep, sc->S);
    case C_TAB: return pass_TAB(bi, c0, sc->alive, in, n, out, prev, keep, sc->S);
    case C_G: return pass_G(bi, c0, sc->alive, in, n, out, prev, keep, sc->S);
    default: return pass_W(bi, c0, sc->alive, in, n, out, prev, keep, sc->S);
    }
}
static inline u32 run_pass(const BInfo *bi, u64 c0, Scratch *sc, const u16 *in, u32 n, u16 *out, u64 *prev,
                           u64 keep) {
#ifdef PROF
    u64 t = mach_absolute_time();
    u32 r = run_pass_(bi, c0, sc, in, n, out, prev, keep);
    atomic_fetch_add_explicit(&prof_t[bi->b], mach_absolute_time() - t, memory_order_relaxed);
    atomic_fetch_add_explicit(&prof_n[bi->b], n, memory_order_relaxed);
    atomic_fetch_add_explicit(&prof_p[bi->b], 1, memory_order_relaxed);
    return r;
#else
    return run_pass_(bi, c0, sc, in, n, out, prev, keep);
#endif
}

/* ----------------------------------------------------------- results ---- */
typedef struct { u64 w, k; } Rec;
static Rec gtop[TOPN];
static int gntop;
static _Atomic u64 gtop_thresh; /* candidates with w < this cannot enter the full list */
static u64 *gterms;
static int gnterms;
static pthread_mutex_t gmu = PTHREAD_MUTEX_INITIALIZER;
static _Atomic u64 g_nslow, g_survivors;

static void top_insert(Rec *t, int *n, u64 w, u64 k) {
    for (int i = 0; i < *n; i++)
        if (t[i].k == k) return;
    if (*n == TOPN && (w < t[TOPN - 1].w || (w == t[TOPN - 1].w && k > t[TOPN - 1].k))) return;
    int i = *n < TOPN ? (*n)++ : TOPN - 1;
    while (i > 0 && (t[i - 1].w < w || (t[i - 1].w == w && t[i - 1].k > k))) {
        t[i] = t[i - 1];
        i--;
    }
    t[i].w = w;
    t[i].k = k;
}
static void add_top(u64 w, u64 k) {
    if (w < atomic_load_explicit(&gtop_thresh, memory_order_relaxed)) return;
    pthread_mutex_lock(&gmu);
    top_insert(gtop, &gntop, w, k);
    if (gntop == TOPN) atomic_store(&gtop_thresh, gtop[TOPN - 1].w);
    pthread_mutex_unlock(&gmu);
}
static void add_term(u64 k) {
    pthread_mutex_lock(&gmu);
    for (int i = 0; i < gnterms; i++)
        if (gterms[i] == k) { pthread_mutex_unlock(&gmu); return; }
    gterms = realloc(gterms, (gnterms + 1) * sizeof *gterms);
    gterms[gnterms++] = k;
    printf("TERM %" PRIu64 "\n", k);
    fflush(stdout);
    pthread_mutex_unlock(&gmu);
}
static FILE *logf_;          /* -L: every exactly-decided k with w(k) > BM */
static void decide(u64 k) { /* exact verdict for one k */
    u64 w = exact_w(k);
    if (w == 0) add_term(k);
    else add_top(w, k);
    if (logf_ && (w == 0 || w > (u64)BM)) {
        pthread_mutex_lock(&gmu);
        fprintf(logf_, "%" PRIu64 " %" PRIu64 "\n", k, w);
        pthread_mutex_unlock(&gmu);
    }
}

/* ------------------------------------------------------- base order ---- */
/* Bases with gcd(b-1, 6) = 1 (b = 0, 2 mod 6) can kill every residue class, while
 * b = 4 (mod 6) cannot kill multiples of 3 and odd b cannot kill even k. The numbers
 * that survive longest are multiples of 6, so trying the b = 0, 2 (mod 6) bases first
 * empties words sooner. Order: [b<=X: b=0,2 mod 6; then the rest], then the same for
 * X < b <= BM. X = 0 gives natural order. Any order is correct: a number leaves the
 * bitmask stage only with a prime digit sum in some base b <= BM <= isqrt(k). */
static u32 order[MAXBM], norder;
static int order_x = 40;
static void build_order(void) {
    norder = 0;
    if (order_x <= 0) {
        for (u32 b = 2; b <= (u32)BM; b++) order[norder++] = b;
        return;
    }
    u32 lo = 2, hi = (u32)order_x < (u32)BM ? (u32)order_x : (u32)BM;
    for (int blk = 0; blk < 2; blk++) {
        for (u32 b = lo; b <= hi; b++)
            if (b % 6 == 0 || b % 6 == 2) order[norder++] = b;
        for (u32 b = lo; b <= hi; b++)
            if (!(b % 6 == 0 || b % 6 == 2)) order[norder++] = b;
        lo = hi + 1;
        hi = (u32)BM;
    }
}

/* ------------------------------------------------------ chunk driver ---- */
static void init_alive(u64 c0, u64 *alive) {
    u64 klo = c0 > gL ? c0 : gL, khi = c0 + CHUNK < gR ? c0 + CHUNK : gR;
    if (klo == c0 && khi == c0 + CHUNK) {
        for (u32 w = 0; w < NW; w++) alive[w] = ~0ull;
        return;
    }
    for (u32 w = 0; w < NW; w++) {
        u64 K0 = c0 + ((u64)w << 6), m = 0;
        if (K0 + 64 > klo && K0 < khi) {
            u64 a = klo > K0 ? klo - K0 : 0, e = khi < K0 + 64 ? khi - K0 : 64;
            m = (e == 64 ? ~0ull : ((1ull << e) - 1)) & ~((1ull << a) - 1);
        }
        alive[w] = m;
    }
}

static void decide_bits(u64 c0, u32 w, u64 a, u64 *nbits) {
    while (a) {
        int i = __builtin_ctzll(a);
        a &= a - 1;
        decide(c0 + ((u64)w << 6) + (u64)i);
        (*nbits)++;
    }
}

static void process_chunk(u64 ci, Scratch *sc) {
    const u64 c0 = ci * CHUNK;
    u64 *alive = sc->alive;
    init_alive(c0, alive);
    u16 *LA = sc->LA[0], *LAx = sc->LA[1], *LO = sc->LO[0], *LOx = sc->LO[1];
    u32 nA = 0, nO = 0, nOin = 0;
    for (u32 w = 0; w < NW; w++) { LA[nA] = (u16)w; nA += alive[w] != 0; }
    for (u32 w = 0; w < NW; w++) { LO[nO] = (u16)w; nO += (alive[w] & ODD) != 0; }
    u64 nbits = 0;
    int finished = 0;
    u32 oi;
    for (oi = 0; oi < norder && nA; oi++) {
        const u32 b = order[oi];
        const BInfo *bi = &BI[b];
        if (skip_odd && (b & 1)) {
            if (!nO) continue;
            u32 m = run_pass(bi, c0, sc, LO, nO, LOx, sc->prevO, ODD);
            u16 *t = LO; LO = LOx; LOx = t; /* LOx keeps this pass's input list */
            nOin = nO;
            nO = m;
        } else {
            u32 nin = nA;
            u32 m = run_pass(bi, c0, sc, LA, nA, LAx, sc->prevA, ~0ull);
            u16 *t = LA; LA = LAx; LAx = t;
            nA = m;
            if (nA == 0) {
                /* Every word died in this pass (or in the last odd pass before it). Decide the
                 * bits that were alive going in exactly: they are the chunk's last survivors. */
                int any = 0;
                for (u32 i = 0; i < nin; i++)
                    if (sc->prevA[i]) { decide_bits(c0, LAx[i], sc->prevA[i], &nbits); any = 1; }
                if (!any && skip_odd)
                    for (u32 i = 0; i < nOin; i++)
                        if (sc->prevO[i] && !alive[LOx[i]]) decide_bits(c0, LOx[i], sc->prevO[i], &nbits);
                finished = 1;
                break;
            }
            if (nA <= SLOW_T) break;
        }
    }
    if (!finished) { /* few live words left, or survivors of all bases <= BM: decide exactly */
        u64 before = nbits;
        for (u32 i = 0; i < nA; i++) decide_bits(c0, LA[i], alive[LA[i]], &nbits);
        if (oi == norder) atomic_fetch_add(&g_survivors, nbits - before); /* survived every base <= BM */
    }
    atomic_fetch_add_explicit(&g_nslow, nbits, memory_order_relaxed);
}

/* Check mode: no skipping, all bases; after every pass compare each word with the
 * directly computed set {k : no base <= b gives a prime digit sum}. */
static u64 check_chunk(u64 ci, Scratch *sc) {
    const u64 c0 = ci * CHUNK;
    u64 *alive = sc->alive, bad = 0;
    init_alive(c0, alive);
    u64 init[NW];
    memcpy(init, alive, sizeof init);
    for (u32 j = 0; j < CHUNK; j++) {
        u64 k = c0 + j, w = (u64)BM + 1;
        for (u64 b = 2; b <= (u64)BM; b++)
            if (isprime_s(dsum_any(k, b))) { w = b; break; }
        sc->wk[j] = (u16)w;
    }
    u16 *LA = sc->LA[0], *LAx = sc->LA[1];
    u32 nA = 0;
    for (u32 w = 0; w < NW; w++) { LA[nA] = (u16)w; nA += alive[w] != 0; }
    for (u32 b = 2; b <= (u32)BM; b++) {
        if (nA) {
            u32 m = run_pass(&BI[b], c0, sc, LA, nA, LAx, sc->prevA, ~0ull);
            u16 *t = LA; LA = LAx; LAx = t;
            nA = m;
        }
        for (u32 w = 0; w < NW; w++) {
            u64 exp = 0;
            for (u32 i = 0; i < 64; i++)
                if (sc->wk[(w << 6) + i] > b) exp |= 1ull << i;
            exp &= init[w];
            if (exp != alive[w]) {
                if (bad < 10)
                    fprintf(stderr, "MISMATCH base %u chunk %" PRIu64 " word %u: got %016" PRIx64 " want %016" PRIx64 "\n",
                            b, ci, w, alive[w], exp);
                bad++;
            }
        }
    }
    return bad;
}

/* ------------------------------------------------------------ threads ---- */
static _Atomic u64 next_chunk, chunks_done;
static u64 first_chunk, end_chunk;
static _Atomic u64 inprog[512];
static volatile sig_atomic_t stop_flag;
static int check_mode;
static _Atomic u64 check_bad;

static void *worker(void *arg) {
    int tid = (int)(intptr_t)arg;
    Scratch *sc = aligned_alloc(128, (sizeof(Scratch) + 127) & ~(size_t)127);
    sc->wk = check_mode ? malloc(CHUNK * sizeof(u16)) : NULL;
    for (;;) {
        if (stop_flag) break;
        u64 ci = atomic_fetch_add(&next_chunk, 1);
        if (ci >= end_chunk) break;
        atomic_store(&inprog[tid], ci);
        if (check_mode) atomic_fetch_add(&check_bad, check_chunk(ci, sc));
        else process_chunk(ci, sc);
        atomic_fetch_add(&chunks_done, 1);
    }
    atomic_store(&inprog[tid], UINT64_MAX);
    free(sc->wk);
    free(sc);
    return NULL;
}

static double now(void) {
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return tv.tv_sec + tv.tv_usec * 1e-6;
}

static u64 safe_point(void) { /* all k below this value are finished */
    u64 s = atomic_load(&next_chunk);
    for (int t = 0; t < nthreads; t++) {
        u64 v = atomic_load(&inprog[t]);
        if (v < s) s = v;
    }
    if (s >= end_chunk) return gR;
    u64 k = s * CHUNK;
    return k < gL ? gL : k;
}

static void write_ckpt(u64 done_below, double elapsed) {
    if (!ckpt_path) return;
    char tmp[4096];
    snprintf(tmp, sizeof tmp, "%s.tmp", ckpt_path);
    FILE *f = fopen(tmp, "w");
    if (!f) { perror("checkpoint"); return; }
    pthread_mutex_lock(&gmu);
    fprintf(f, "A401001-checkpoint 1\nstart %" PRIu64 "\nend %" PRIu64 "\nbm %d\ndone_below %" PRIu64 "\nelapsed %.1f\n",
            gStart, gR, BM, done_below, elapsed);
    for (int i = 0; i < gnterms; i++) fprintf(f, "term %" PRIu64 "\n", gterms[i]);
    for (int i = 0; i < gntop; i++) fprintf(f, "top %" PRIu64 " %" PRIu64 "\n", gtop[i].w, gtop[i].k);
    pthread_mutex_unlock(&gmu);
    fclose(f);
    rename(tmp, ckpt_path);
    if (logf_) fflush(logf_);
}

static int read_ckpt(u64 *start, u64 *end, u64 *done_below, double *elapsed) {
    FILE *f = fopen(ckpt_path, "r");
    if (!f) return 0;
    char line[256];
    int ok = 0;
    while (fgets(line, sizeof line, f)) {
        u64 a, b;
        if (sscanf(line, "start %" SCNu64, &a) == 1) *start = a;
        else if (sscanf(line, "end %" SCNu64, &a) == 1) *end = a;
        else if (sscanf(line, "done_below %" SCNu64, &a) == 1) { *done_below = a; ok = 1; }
        else if (sscanf(line, "elapsed %lf", elapsed) == 1) {}
        else if (sscanf(line, "term %" SCNu64, &a) == 1) {
            gterms = realloc(gterms, (gnterms + 1) * sizeof *gterms);
            gterms[gnterms++] = a;
        } else if (sscanf(line, "top %" SCNu64 " %" SCNu64, &a, &b) == 2) top_insert(gtop, &gntop, a, b);
    }
    fclose(f);
    return ok;
}

static void on_signal(int sig) { (void)sig; stop_flag = 1; }

static int cmpu64(const void *a, const void *b) {
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : x > y;
}

/* "123", "1e12", "10^12", "2^40", "10^12+5", "2^40-1" */
static u64 parse_num(const char *s) {
    u64 total = 0;
    int sign = 1;
    const char *p = s;
    while (*p) {
        char *e;
        errno = 0;
        unsigned long long a = strtoull(p, &e, 10);
        if (e == p) { fprintf(stderr, "bad number: %s\n", s); exit(1); }
        u64 v = a;
        p = e;
        if (*p == '^') {
            unsigned long long x = strtoull(p + 1, &e, 10);
            p = e;
            v = 1;
            for (unsigned long long i = 0; i < x; i++) v *= a;
        } else if (*p == 'e' || *p == 'E') {
            unsigned long long x = strtoull(p + 1, &e, 10);
            p = e;
            for (unsigned long long i = 0; i < x; i++) v *= 10;
        }
        total = sign > 0 ? total + v : total - v;
        if (*p == '+') { sign = 1; p++; }
        else if (*p == '-') { sign = -1; p++; }
        else if (*p) { fprintf(stderr, "bad number: %s\n", s); exit(1); }
    }
    return total;
}

static void usage(void) {
    fprintf(stderr,
            "usage: a401001 [options] START END   (search START <= k < END)\n"
            "  -t N     threads (default: all cores)\n"
            "  -B N     largest base for the bitmask stage, 16..%d (default 256)\n"
            "  -T N     decide a chunk exactly once <= N live words remain (default 2)\n"
            "  -O X     base order: b=0,2 (mod 6) first within b<=X, then within X<b<=BM\n"
            "           (default 40; 0 = natural order 2,3,4,...)\n"
            "  -n       do not skip odd bases for even k\n"
            "  -c FILE  checkpoint file (written every minute and on exit; resumes if present)\n"
            "  -L FILE  append \"k w\" for every k with w(k) > BM (complete: all such k are decided exactly)\n"
            "  -C       check mode: validate every bitmask pass against direct computation (slow)\n"
            "  -q       quiet\n",
            MAXBM);
    exit(1);
}

int main(int argc, char **argv) {
    int opt;
    while ((opt = getopt(argc, argv, "t:B:T:O:nc:L:Cq")) != -1) {
        switch (opt) {
        case 't': nthreads = atoi(optarg); break;
        case 'B': BM = atoi(optarg); break;
        case 'T': SLOW_T = (u32)atoi(optarg); break;
        case 'O': order_x = atoi(optarg); break;
        case 'n': skip_odd = 0; break;
        case 'c': ckpt_path = optarg; break;
        case 'L':
            logf_ = fopen(optarg, "a");
            if (!logf_) { perror(optarg); return 1; }
            break;
        case 'C': check_mode = 1; break;
        case 'q': quiet = 1; break;
        default: usage();
        }
    }
    if (argc - optind != 2) usage();
    gL = parse_num(argv[optind]);
    gR = parse_num(argv[optind + 1]);
    if (BM < 16 || BM > MAXBM) usage();
    if (gL < 1) gL = 1;
    if (gR > ((u64)1 << 62)) { fprintf(stderr, "END must be <= 2^62\n"); return 1; }
    if (nthreads <= 0) nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (nthreads > 512) nthreads = 512;
    gStart = gL;
    double prior = 0;
    if (ckpt_path) {
        u64 s = gL, e = gR, d = 0;
        if (read_ckpt(&s, &e, &d, &prior)) {
            if (s != gL || e != gR) { fprintf(stderr, "checkpoint is for [%" PRIu64 ", %" PRIu64 ")\n", s, e); return 1; }
            fprintf(stderr, "resuming: [%" PRIu64 ", %" PRIu64 ") done\n", gL, d);
            gL = d;
        }
    }

    double t0 = now();
    build_sieve();
    build_pwin(64 * (u32)BM + 4096);
    size_t tb = build_tables(gR + 2 * CHUNK);
    build_order();
    if (!quiet)
        fprintf(stderr, "tables: %.1f MB, BM=%d, threads=%d, odd-skip=%s, setup %.2fs\n", tb / 1e6, BM, nthreads,
                skip_odd ? "on" : "off", now() - t0);

    /* small k: direct */
    u64 KD = (u64)(BM + 1) * (u64)(BM + 1);
    KD = (KD + CHUNK - 1) / CHUNK * CHUNK;
    if (KD < CHUNK) KD = CHUNK;
    if (!check_mode)
        for (u64 k = gL; k < gR && k < KD; k++) decide(k);
    u64 lo = gL > KD ? gL : KD;
    if (lo < gR) {
        first_chunk = lo / CHUNK;
        end_chunk = (gR + CHUNK - 1) / CHUNK;
        u64 save = gL;
        gL = lo;
        atomic_store(&next_chunk, first_chunk);
        for (int t = 0; t < nthreads; t++) atomic_store(&inprog[t], first_chunk);
        signal(SIGINT, on_signal);
        signal(SIGTERM, on_signal);
        pthread_t th[512];
        double ts = now(), last_p = ts, last_c = ts;
        for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, worker, (void *)(intptr_t)t);
        u64 total = end_chunk - first_chunk;
        for (;;) {
            usleep(200000);
            u64 d = atomic_load(&chunks_done);
            double tn = now();
            if (d >= total || stop_flag) break;
            if (!quiet && tn - last_p >= 10) {
                double rate = (double)d * CHUNK / (tn - ts);
                fprintf(stderr, "  %6.2f%%  k~%.4g  %.3g k/s  max w %" PRIu64 "  eta %.0fs\n", 100.0 * d / total,
                        (double)safe_point(), rate, gntop ? gtop[0].w : 0, (double)(total - d) * CHUNK / rate);
                last_p = tn;
            }
            if (tn - last_c >= 60) { write_ckpt(safe_point(), prior + tn - t0); last_c = tn; }
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        double el = now() - ts;
        u64 done_below = safe_point();
        write_ckpt(done_below, prior + now() - t0);
        gL = save;
        if (!quiet)
            fprintf(stderr, "bitmask stage: %.4g integers in %.2fs = %.4g k/s\n", (double)(done_below - lo), el,
                    (double)(done_below - lo) / el);
        if (stop_flag) fprintf(stderr, "interrupted; finished below %" PRIu64 "\n", done_below);
    }

    if (logf_) fclose(logf_);
    if (check_mode) {
        printf("check mode: %" PRIu64 " mismatching words\n", atomic_load(&check_bad));
        return atomic_load(&check_bad) != 0;
    }
    qsort(gterms, gnterms, sizeof *gterms, cmpu64);
    printf("range [%" PRIu64 ", %" PRIu64 ")  terms: %d\n", gStart, gR, gnterms);
    for (int i = 0; i < gnterms; i++) printf("term %" PRIu64 "\n", gterms[i]);
    for (int i = 0; i < gntop; i++) printf("top %" PRIu64 " %" PRIu64 "\n", gtop[i].w, gtop[i].k);
    printf("exactly decided: %" PRIu64 " (bitmask survivors %" PRIu64 ")  total time %.2fs\n", atomic_load(&g_nslow),
           atomic_load(&g_survivors), prior + now() - t0);
#ifdef PROF
    {
        mach_timebase_info_data_t tb;
        mach_timebase_info(&tb);
        double tot = 0, cls_t[5] = {0}, cls_n[5] = {0};
        u64 nchunks = end_chunk - first_chunk;
        for (int b = 2; b <= BM; b++) tot += prof_t[b];
        for (int b = 2; b <= BM; b++) { cls_t[BI[b].cls] += prof_t[b]; cls_n[BI[b].cls] += prof_n[b]; }
        const char *cn[5] = {"P", "PW", "TAB", "G", "W"};
        fprintf(stderr, "class   time%%   word-apps/chunk   ns/word-app\n");
        for (int c = 0; c < 5; c++)
            fprintf(stderr, "%-5s %6.1f%% %12.1f %10.2f\n", cn[c], 100 * cls_t[c] / tot, cls_n[c] / nchunks,
                    cls_n[c] ? cls_t[c] * tb.numer / tb.denom / cls_n[c] : 0);
        double apps = 0; for (int b = 2; b <= BM; b++) apps += prof_n[b];
        fprintf(stderr, "word-applications per word: %.2f\n", apps / nchunks / NW);
        fprintf(stderr, "base: apps/word  time%%  ns/app\n");
        for (int b = 2; b <= BM; b++)
            if (b <= 70 || b % 32 == 0)
                fprintf(stderr, "%3d: %6.3f %5.2f%% %6.2f\n", b, (double)prof_n[b] / nchunks / NW, 100 * prof_t[b] / tot,
                        prof_n[b] ? (double)prof_t[b] * tb.numer / tb.denom / prof_n[b] : 0);
    }
#endif
    return 0;
}
