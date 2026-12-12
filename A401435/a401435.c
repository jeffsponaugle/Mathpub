/*
 * a401435.c  --  OEIS A401435
 *
 *   a(n) = number of ways to tile an n X n square with rectangles of integer
 *          side lengths so that the widths weakly decrease from left to right
 *          along every row and the heights weakly decrease from bottom to top
 *          along every column.
 *
 *   Known (S. Manyama, Nov 2026): 1, 8, 101, 4495, 301564, 60167097,
 *                                 18762622110                       (n = 1..7)
 *
 * ---------------------------------------------------------------------------
 * THE CONDITION
 *
 * Cut the tiling along a row: the pieces are "blocks", and their widths must be
 * weakly decreasing from left to right, so every row is a partition of n
 * written in decreasing order.  In the same way every column, read from the
 * bottom, is a partition of n into heights.  A left neighbour constrains only
 * the width and a lower neighbour only the height, and nothing links the two.
 *
 * ---------------------------------------------------------------------------
 * THE COUNT: a row-by-row transfer matrix over the WIDE rectangles only
 *
 * Call a rectangle of width 1 a "bar", one of width >= 2 "wide", and one of
 * height 1 "flat".  In every row the bars are at the right end.  Two facts
 * keep the state small:
 *
 *  (1) Bars are not tracked.  A bar constrains nothing outside its own column.
 *      So if column x is covered by bars in L consecutive rows, between a wide
 *      rectangle of height hb below and one of height c above, the bars can be
 *      chosen in p(L; c..hb) ways, the number of partitions of L into parts
 *      between c and hb, whatever happens elsewhere.  The state only keeps
 *      (L, hb) for groups of adjacent columns, and the factor is applied when
 *      a wide rectangle lands on the column (or at the top edge, with c = 1).
 *
 *  (2) Flat rectangles are not enumerated.  A maximal run of flat wide
 *      rectangles in a row, between non-flat rectangles of widths wl (left)
 *      and wr (right), can be cut in p(len; wr..wl) ways, and whatever the
 *      cut, every column under it gets cap 1.
 *
 * State below a cut with R rows above it, left to right:
 *
 *     open block (w, s, hi)    a wide rectangle that crosses the cut: s rows so
 *                              far, 1..hi rows still to come ("lazy" height:
 *                              the top is decided when it is reached)
 *     run (g, L, hb)           g adjacent columns.  L = 0: the rectangle below
 *                              the cut is wide, has ended, and had height hb,
 *                              so whatever starts here is at most hb tall.
 *                              L >= 1: the columns have been bars for L rows,
 *                              on top of a wide rectangle of height hb.
 *
 * Going up one row: open blocks continue (and then end or stay open); the runs
 * are covered by new wide rectangles, by flat ones, or - a suffix of the row
 * only - by bars.  A new rectangle of height >= 2 that lands on columns X gets
 * the cap c (it may reach final height c but not c + 1) with weight
 * prod P_x(c) - prod P_x(c + 1), where P_x(c) is the number of ways to fill
 * the run below column x so that a rectangle of height c may sit on it.
 *
 * States are kept in a canonical form (canon()): caps and counters that the
 * remaining R rows cannot distinguish are clamped, equal neighbouring runs are
 * merged.  The generator builds every new state in that form directly.  The
 * last row is not enumerated: the number of ways to finish above a state with
 * one row left is a closed formula (lastrow()).
 *
 * ---------------------------------------------------------------------------
 * HOW THE COUNT IS ORGANISED
 *
 * Forward, one row at a time: a "layer" maps every state with R rows left to
 * the number of ways to reach it (hash tables in many shards, all threads
 * working on the same layer; a thread collects the new states in a small
 * buffer per shard and inserts them a buffer at a time).  Two layers are in
 * memory at a time.  "-p i/k" keeps only slice i of k of an early layer
 * (sorted, contiguous), so the work can be shared out; the k results add up
 * to a(n).
 *
 * Checks:
 *   -b       brute force straight from the definition (threads)
 *   -B ROW   fix the bottom row; works for the transfer matrix and for the
 *            brute force, so the two can be compared at sizes where the full
 *            brute force is hopeless
 *   -P       a plain transfer matrix: every rectangle explicit, heights chosen
 *            when a rectangle starts, neither (1) nor (2).  It shares only the
 *            hash tables with the main engine.  n = 8 takes under a minute.
 *   -S       transposing a tiling gives a tiling, so the number of tilings
 *            whose bottom-left rectangle is w x h must equal the number for
 *            h x w.  The sweep treats rows and columns completely differently
 *            (bars are products of partition numbers, flat rectangles are
 *            enumerated nowhere), so this would catch almost any mistake.  It
 *            keeps all layers, computes the number of completions of every
 *            state backwards (a second way of summing the same matrix), and
 *            then counts each of the n^2 classes.
 *   -T       the same symmetry in one ordinary run, for sizes where -S needs
 *            too much memory: a tiling is counted twice if its bottom-left
 *            rectangle is lower than wide, once if it is a square, and not at
 *            all if it is taller than wide.  Only the bottom row is treated
 *            differently.  The result is a(n) again exactly if "lower than
 *            wide" and "taller than wide" are equally many.
 *   n m      boards of n columns and m rows: T(n,m) must equal T(m,n), and
 *            the two runs have nothing in common but the code
 *
 * Counts are 128-bit, and a count that does not fit stops the run.  a(14) is
 * the last term that fits.  Beyond it the same run is made in a ring instead:
 * modulo a prime below 2^63 (-M), modulo 2^64 (-W 64), or with the 128-bit
 * counts left to wrap around (-W 128), and the residues are put together with
 * the Chinese remainder theorem (verify/crt.py).  See RING_EXACT below.
 *
 * Build:   cc -O3 -o a401435 a401435.c -lpthread        (or: make)
 * Usage:   ./a401435 [-t threads] [-m GB] [-p i/k] [-v] n     see usage() for the rest
 *          ./a401435 -M 2305843009213693951 [...] n           a(n) modulo a prime
 *          ./a401435 -s                                       selftest
 */
#define _DEFAULT_SOURCE
#define _DARWIN_C_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#include <sched.h>
#include <sys/resource.h>

typedef unsigned __int128 u128;
typedef u128 cnt_t;                 /* a count of tilings or a weight */

#define MAXN 24                     /* largest board side the data layout supports */
#define HB_INF 0                    /* run: nothing limits the bars from below */
#define HB_TAG 0x40                 /* run: its largest (lowest) bar is exactly hb & 0x3f tall (prescribed bottom rows) */
#define KEYMAX (4 * (MAXN + 2) + 8)

/* ------------------------------------------------------------------------- */
/* globals fixed for one run                                                 */

static int N, NR;                   /* board: N columns, NR rows */
static int FB;                      /* bits per key field */
static int VERBOSE;
static int FW, FH;                  /* only tilings whose bottom-left rectangle is FW x FH (0 = any) */
static int NB, BRW[MAXN], BRH[MAXN];/* a bottom row fixed in advance (-B) */
static int CW;                      /* -T: count a tiling twice if its bottom-left rectangle is lower than wide,
                                       once if it is a square, not at all if it is taller than wide */
static _Atomic int OVERFLOWED;

/* What a count is.  Counts and weights are only ever added and multiplied, weights are subtracted in one place
 * (caps()), and nothing is done with their values except to skip a term that is zero.  All of that is valid in
 * any ring, so the same run can be made in
 *   RING_EXACT   the integers below 2^128; a count that does not fit stops the run        (the default)
 *   RING_W128    the same arithmetic carried on past 2^128: the result is a(n) mod 2^128  (-W 128)
 *   RING_W64     the integers modulo 2^64                                                 (-W 64)
 *   RING_MOD     the integers modulo MODP, 2^32 < MODP < 2^63                             (-M MODP)
 * and runs with coprime moduli are put together by the Chinese remainder theorem (verify/crt.py).  This is how
 * terms beyond 128 bits are counted.  The rings with a modulus below 2^64 also keep 8 bytes per count in the
 * tables instead of 16. */
enum { RING_EXACT, RING_W128, RING_W64, RING_MOD };
static int RING = RING_EXACT;
static uint64_t MODP;
static int CB = 16;                 /* bytes of a count in a table record */

static void set_ring(int ring, uint64_t p)      /* not while a layer exists */
{
    RING = ring; MODP = ring == RING_MOD ? p : 0; CB = ring >= RING_W64 ? 8 : 16;
}

static const char *OEIS[] = { "1", "8", "101", "4495", "301564", "60167097", "18762622110" };
#define NOEIS 7
/* a(8)..a(14), computed with this program and checked as described in README.md; the selftest uses them as regression values */
static const char *MORE[] = { "14256856133161", "18622601145153885", "50757998060446538011", "234290761453902144267966",
                              "2184419880707497739179895589", "33150987365510857612264841069117",
                              "944268584093373443654401083211677823" };
#define NMORE 7
#define STMAX 11                    /* the selftest counts up to this n */

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

static void die(const char *msg) { fprintf(stderr, "a401435: %s\n", msg); exit(1); }

static char *u128str(u128 v, char *buf)       /* buf must hold 40 chars */
{
    char tmp[40]; int k = 0, j = 0;
    if (!v) tmp[k++] = '0';
    while (v) { tmp[k++] = (char)('0' + (int)(v % 10)); v /= 10; }
    while (k) buf[j++] = tmp[--k];
    buf[j] = 0;
    return buf;
}

static inline int bitsfor(int nvals) { int b = 0; while ((1 << b) < nvals) b++; return b; }

static inline void overflowed(void)
{
    if (!atomic_load_explicit(&OVERFLOWED, memory_order_relaxed)) atomic_store_explicit(&OVERFLOWED, 1, memory_order_relaxed);
}
static inline cnt_t cmul(cnt_t a, cnt_t b)
{
    cnt_t r;
    if (RING >= RING_W64) {
        if (RING == RING_W64) return (cnt_t)((uint64_t)a * (uint64_t)b);
        if (!((a | b) >> 32)) { const uint64_t s = (uint64_t)a * (uint64_t)b; return s < MODP ? s : s % MODP; }
        return (a * b) % MODP;                              /* a, b < MODP < 2^63 */
    }
    if (__builtin_mul_overflow(a, b, &r)) overflowed();    /* r is the product modulo 2^128 */
    return r;
}
static inline cnt_t cadd(cnt_t a, cnt_t b)
{
    cnt_t r;
    if (RING >= RING_W64) {
        if (RING == RING_W64) return (cnt_t)((uint64_t)a + (uint64_t)b);
        r = a + b;
        return r >= MODP ? r - MODP : r;
    }
    if (__builtin_add_overflow(a, b, &r)) overflowed();
    return r;
}
static inline cnt_t csub(cnt_t a, cnt_t b)                  /* a - b, where a >= b as integers */
{
    if (RING == RING_W64) return (cnt_t)((uint64_t)a - (uint64_t)b);
    if (RING == RING_MOD) return a >= b ? a - b : a + MODP - b;
    return a - b;
}

/* a count in a table record: CB bytes */
static inline cnt_t getcnt(const uint8_t *p)
{
    if (CB == 16) { cnt_t v; memcpy(&v, p, 16); return v; }
    else { uint64_t v; memcpy(&v, p, 8); return v; }
}
static inline void putcnt(uint8_t *p, cnt_t v)
{
    if (CB == 16) memcpy(p, &v, 16);
    else { const uint64_t w = (uint64_t)v; memcpy(p, &w, 8); }
}

/* a decimal number as an element of the ring */
static cnt_t ring_dec(const char *s)
{
    cnt_t v = 0;
    for (; *s >= '0' && *s <= '9'; s++) v = cadd(cmul(v, 10), (cnt_t)(*s - '0'));
    return v;
}

/* ------------------------------------------------------------------------- */
/* partition numbers                                                         */

/* PCT[len][lo][hi] = number of partitions of len into parts between lo and hi */
static uint32_t PCT[MAXN + 2][MAXN + 3][MAXN + 2];
/* PT[L][hb][c] = number of ways to cut a run of L bars standing on a rectangle
 * of height hb so that a rectangle of height c may sit on top.  L = 0: no bars,
 * just the test c <= hb. */
static uint32_t PT[MAXN + 2][128][MAXN + 3];

static inline uint32_t pc(int len, int lo, int hi)
{
    if (lo < 1) lo = 1;
    if (lo > MAXN + 2) lo = MAXN + 2;
    if (hi > MAXN + 1) hi = MAXN + 1;
    return PCT[len][lo][hi];
}

static void tables(void)
{
    static int done; int len, lo, hi, j, L, hb, c;
    if (done) return;
    done = 1;
    for (lo = 1; lo <= MAXN + 2; lo++) for (hi = 0; hi <= MAXN + 1; hi++) PCT[0][lo][hi] = 1;
    for (len = 1; len <= MAXN + 1; len++)
        for (lo = 1; lo <= MAXN + 2; lo++)
            for (hi = 0; hi <= MAXN + 1; hi++) {
                uint32_t t = 0;
                for (j = lo; j <= hi && j <= len; j++) t += PCT[len - j][lo][j];   /* j = largest part */
                PCT[len][lo][hi] = t;
            }
    for (L = 0; L <= MAXN + 1; L++)
        for (hb = 0; hb < 128; hb++)
            for (c = 1; c <= MAXN + 2; c++) {
                uint32_t v;
                if (hb & HB_TAG) { const int h = hb & 0x3f; v = (L >= h && c <= h && h >= 1) ? pc(L - h, c, h) : 0; }
                else if (hb == HB_INF) v = L ? pc(L, c, MAXN + 1) : 1;
                else if (hb > MAXN + 1) v = 0;
                else v = L ? pc(L, c, hb) : (uint32_t)(c <= hb);
                PT[L][hb][c] = v;
            }
}

/* ------------------------------------------------------------------------- */
/* states of the main engine                                                 */

typedef struct {
    uint8_t open;                   /* 1 = open wide block, 0 = run of columns */
    uint8_t w;                      /* width of the block / number of columns of the run */
    uint8_t a;                      /* open: s, rows so far (clamped)    run: L */
    uint8_t b;                      /* open: hi, most rows still to come run: hb (HB_INF, a height, or HB_TAG | height) */
    uint8_t x;                      /* open: exactly hi more rows (prescribed bottom rows only) */
} Item;

typedef struct { int m; Item it[MAXN + 2]; } State;

/* The same item in 32 bits, the form in which new states are built:
 * bit 31 open, bit 30 x, bits 16..21 w - 1, bits 8..15 a, bits 0..7 b. */
#define PI_OPEN  0x80000000u
#define PI_WMASK 0x003f0000u
#define PI_WONE  0x00010000u
#define PI_DEAD  0xffffffffu        /* no such item: the state would have no completion */
#define PI_MAKE(open, x, w, a, b) (((uint32_t)(open) << 31) | ((uint32_t)(x) << 30) | ((uint32_t)((w) - 1) << 16) | ((uint32_t)(a) << 8) | (uint32_t)(b))

static inline uint32_t pack(const Item *it) { return PI_MAKE(it->open, it->x, it->w, it->a, it->b); }

static inline void unpack(uint32_t p, Item *it)
{
    it->open = (uint8_t)(p >> 31); it->x = (uint8_t)((p >> 30) & 1); it->w = (uint8_t)(((p >> 16) & 0x3f) + 1);
    it->a = (uint8_t)(p >> 8); it->b = (uint8_t)p;
}

/* Key of a state: its items from left to right, 2 bytes each ([open:1][w-1:5][a:5][b:5]).  "Wide" keys take 4 bytes
 * per item (the packed item) and have room for the flags and tags that only occur when a bottom row or a bottom-left
 * rectangle is prescribed.  High byte first, so that keys sort in the same order on every machine (-p). */
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#define KEY16(v) ((uint16_t)(v))
#define KEY32(v) ((uint32_t)(v))
#else
#define KEY16(v) __builtin_bswap16((uint16_t)(v))
#define KEY32(v) __builtin_bswap32((uint32_t)(v))
#endif

static inline uint16_t pi16(uint32_t p) { return (uint16_t)(((p >> 16) & 0x8000u) | ((p >> 6) & 0x7c00u) | ((p >> 3) & 0x03e0u) | (p & 0x1fu)); }

static int encode(const State *st, int wide, uint8_t *out)
{
    int i;
    for (i = 0; i < st->m; i++) {
        const uint32_t p = pack(&st->it[i]);
        if (wide) { const uint32_t v = KEY32(p); memcpy(out + 4 * i, &v, 4); }
        else { const uint16_t v = KEY16(pi16(p)); memcpy(out + 2 * i, &v, 2); }
    }
    return st->m * (wide ? 4 : 2);
}

static void decode(const uint8_t *in, int len, int wide, State *st)
{
    int i;
    st->m = len / (wide ? 4 : 2);
    for (i = 0; i < st->m; i++) {
        Item *it = &st->it[i];
        if (wide) { uint32_t v; memcpy(&v, in + 4 * i, 4); unpack(KEY32(v), it); }
        else {
            uint16_t v; memcpy(&v, in + 2 * i, 2); v = KEY16(v);
            it->open = (uint8_t)(v >> 15); it->x = 0; it->w = (uint8_t)(((v >> 10) & 31) + 1); it->a = (uint8_t)((v >> 5) & 31); it->b = (uint8_t)(v & 31);
        }
    }
}

/* bit packing, for the keys of the plain engine */
#define PUTBITS(val, nbits) do { acc = (acc << (nbits)) | (uint64_t)(val); nb += (nbits); \
        while (nb >= 8) { out[len++] = (uint8_t)(acc >> (nb - 8)); nb -= 8; } \
        acc &= (((uint64_t)1 << nb) - 1); } while (0)
#define GETBITS(var, nbits) do { while (nb < (nbits)) { acc = (acc << 8) | *in++; nb += 8; } \
        (var) = (int)((acc >> (nb - (nbits))) & (((uint64_t)1 << (nbits)) - 1)); nb -= (nbits); \
        acc &= (((uint64_t)1 << nb) - 1); } while (0)

static inline uint64_t hashkey(const uint8_t *k, int len)
{
    uint64_t h = 0x9E3779B97F4A7C15ull * (uint64_t)(len + 1), v;
    while (len >= 8) { memcpy(&v, k, 8); h = (h ^ v) * 0xff51afd7ed558ccdull; h ^= h >> 29; k += 8; len -= 8; }
    if (len) {
        v = 0;
        if (len & 4) { uint32_t t; memcpy(&t, k, 4); v = t; k += 4; }
        if (len & 2) { uint16_t t; memcpy(&t, k, 2); v = (v << 16) | t; k += 2; }
        if (len & 1) v = (v << 8) | *k;
        h = (h ^ v) * 0xc4ceb9fe1a85ec53ull; h ^= h >> 31;
    }
    h *= 0x9E3779B97F4A7C15ull; h ^= h >> 32;
    return h;
}

static inline int keyeq(const uint8_t *a, const uint8_t *b, int len)
{
    while (len >= 8) { uint64_t x, y; memcpy(&x, a, 8); memcpy(&y, b, 8); if (x != y) return 0; a += 8; b += 8; len -= 8; }
    if (len & 4) { uint32_t x, y; memcpy(&x, a, 4); memcpy(&y, b, 4); if (x != y) return 0; a += 4; b += 4; }
    if (len & 2) { uint16_t x, y; memcpy(&x, a, 2); memcpy(&y, b, 2); if (x != y) return 0; a += 2; b += 2; }
    return !(len & 1) || *a == *b;
}

/* Canonical form of a state below a cut with R2 rows above it.  Returns 0 if
 * the state has no completion (only possible with prescribed heights).
 *
 *   open block  hi <= R2.  s only matters as the cap s + e of the columns once
 *               the block has ended after e more rows, and a cap of at least
 *               the R2 - e rows then left is no cap: s is clamped to R2 - 2.
 *   run, L = 0  a cap of R2 or more is no cap.
 *   run, L >= 1 the bars go on for at most R2 more rows, so hb >= L + R2 is no
 *               bound; with hb = 1 the bars are unit squares, which is the
 *               same as a cap of 1 without bars.
 *   Neighbouring runs with the same (L, hb) are one run. */
static int canon(State *t, int R2)
{
    const int smax = R2 > 3 ? R2 - 2 : 1, capmax = R2 > 1 ? R2 : 1;
    int i, k = 0;
    for (i = 0; i < t->m; i++) {
        Item it = t->it[i];
        if (it.open) {
            if (it.b > R2) { if (it.x) return 0; it.b = (uint8_t)R2; }
            if (it.b < 1) return 0;
            if (it.a > smax) it.a = (uint8_t)smax;
        } else {
            if (it.b & HB_TAG) { if (it.a + R2 < (it.b & 0x3f)) return 0; }
            else if (it.a == 0) { if (it.b == HB_INF || it.b > capmax) it.b = (uint8_t)capmax; }
            else if (it.b == 1) it.a = 0;
            else if (it.b != HB_INF && it.b >= it.a + R2) it.b = HB_INF;
            if (k && !t->it[k-1].open && t->it[k-1].a == it.a && t->it[k-1].b == it.b) { t->it[k-1].w = (uint8_t)(t->it[k-1].w + it.w); continue; }
        }
        t->it[k++] = it;
    }
    t->m = k;
    return 1;
}

static int has_tag(const State *t)
{
    int i;
    for (i = 0; i < t->m; i++) if (t->it[i].open ? t->it[i].x : (t->it[i].b & HB_TAG)) return 1;
    return 0;
}

/* Number of ways to finish above a state with one row left.  Open blocks end.
 * The columns between them are covered by flat rectangles.  Right of the last
 * open block the first j columns are covered by flat rectangles and the rest
 * by one more bar each, for every j. */
static cnt_t lastrow(const State *s)
{
    cnt_t res = 1, gapw = 1, sum = 0, pre, suf[MAXN + 2]; uint32_t A[MAXN + 1], B[MAXN + 1];
    int gap = 0, wl = N, i, q, last, g = 0, j;
    for (last = s->m - 1; last >= 0 && !s->it[last].open; last--) ;
    for (i = 0; i <= last; i++) {
        const Item *it = &s->it[i];
        if (it->open) {
            if (it->x && it->b != 1) return 0;
            if (it->w > wl) return 0;
            res = cmul(res, cmul(gapw, pc(gap, it->w, wl)));
            if (!res) return 0;
            wl = it->w; gap = 0; gapw = 1;
        } else {
            const uint32_t p = PT[it->a][it->b][1];
            for (q = 0; q < it->w; q++) gapw = cmul(gapw, p);
            gap += it->w;
        }
    }
    for (i = last + 1; i < s->m; i++) {
        const Item *it = &s->it[i];
        for (q = 0; q < it->w; q++) { A[g] = PT[it->a][it->b][1]; B[g] = PT[it->a + 1][it->b][1]; g++; }
    }
    suf[g] = 1;
    for (j = g - 1; j >= 0; j--) suf[j] = cmul(suf[j+1], B[j]);
    pre = 1;
    for (j = 0; j <= g; j++) {
        const uint32_t f = pc(j, 2, wl);
        if (f) sum = cadd(sum, cmul(cmul(pre, f), suf[j]));
        if (j < g) { pre = cmul(pre, A[j]); if (!pre) break; }
    }
    return cmul(res, sum);
}

/* Weight of a state at the top edge of the board: every run of bars is closed off. */
static cnt_t finalweight(const State *s)
{
    cnt_t res = 1; int i, q;
    for (i = 0; i < s->m; i++) {
        const Item *it = &s->it[i];
        if (it->open) return 0;
        for (q = 0; q < it->w; q++) res = cmul(res, PT[it->a][it->b][1]);
    }
    return res;
}

/* ------------------------------------------------------------------------- */
/* layers: state -> count, in shards with a spin lock each                    */

typedef struct {
    atomic_flag lk;
    uint32_t used, cap, nslot, nrec;
    uint8_t *buf;                   /* records [len][key][count] */
    uint32_t *slot;                 /* open addressing: 8 hash bits (to avoid most key comparisons) and, in the
                                       low 24 bits, record offset + 1; 0 = empty */
} Shard;
#define SHARDMAX (1u << 24)         /* so a shard holds at most 16 MB of records */
static uint32_t SHARDCAP = 1u << 16;/* most shards a layer may have (-k); up to n = 14 a layer has at most 2^14 */
#ifndef SHARD_EXPECT
#define SHARD_EXPECT 366211         /* more than 2^14 shards once a layer is expected to have 2^14 times this many states (6e9) */
#endif

typedef struct Layer {
    Shard *sh; uint32_t nsh;
    int R;                          /* rows left for the states of this layer */
    int wide;                       /* key format */
} Layer;

static _Atomic int64_t MEMUSE, MEMPEAK; static int64_t MEMLIMIT = (int64_t)8e9;

static inline void mem_add(int64_t d)
{
    const int64_t v = atomic_fetch_add_explicit(&MEMUSE, d, memory_order_relaxed) + d;
    if (d > 0) {
        int64_t p = atomic_load_explicit(&MEMPEAK, memory_order_relaxed);
        while (v > p && !atomic_compare_exchange_weak(&MEMPEAK, &p, v)) ;
        if (v > MEMLIMIT) die("the tables would exceed the memory limit (-m); raise it or split the work with -p");
    }
}

static inline void lk_lock(atomic_flag *f)
{
    int spins = 0;
    while (atomic_flag_test_and_set_explicit(f, memory_order_acquire)) {
        if (++spins > 200) { sched_yield(); spins = 0; }
#if defined(__x86_64__) || defined(__i386__)
        __builtin_ia32_pause();
#elif defined(__aarch64__)
        __asm__ __volatile__("yield");
#endif
    }
}
static inline void lk_unlock(atomic_flag *f) { atomic_flag_clear_explicit(f, memory_order_release); }

static Layer *layer_new(int R, uint64_t expect, int wide)
{
    Layer *L = calloc(1, sizeof *L); uint32_t i, nsh = 64;
    if (!L) die("out of memory");
    while (nsh < (1u << 14) && (uint64_t)nsh * 65536 < expect) nsh <<= 1;
    /* n >= 15: layers of billions of states get more shards, so that a shard stays well below SHARDMAX
     * (twice the shards for an expected 6e9 states, four times for 1.2e10, ...) */
    while (nsh < SHARDCAP && (uint64_t)nsh * SHARD_EXPECT < expect) nsh <<= 1;
    L->nsh = nsh; L->R = R; L->wide = wide;
    L->sh = calloc(nsh, sizeof(Shard));
    if (!L->sh) die("out of memory");
    for (i = 0; i < nsh; i++) atomic_flag_clear(&L->sh[i].lk);
    mem_add((int64_t)nsh * (int64_t)sizeof(Shard));
    return L;
}

static void shard_free(Shard *s)
{
    if (s->buf || s->slot) mem_add(-((int64_t)s->cap + 4 * (int64_t)s->nslot));
    free(s->buf); free(s->slot);
    s->buf = NULL; s->slot = NULL; s->used = s->cap = s->nslot = s->nrec = 0;
}

static void layer_free(Layer *L)
{
    uint32_t i;
    if (!L) return;
    for (i = 0; i < L->nsh; i++) shard_free(&L->sh[i]);
    mem_add(-(int64_t)L->nsh * (int64_t)sizeof(Shard));
    free(L->sh); free(L);
}

static uint64_t layer_count(const Layer *L)
{
    uint64_t n = 0; uint32_t i;
    for (i = 0; i < L->nsh; i++) n += L->sh[i].nrec;
    return n;
}

static void shard_grow(Shard *s)
{
    const uint32_t old = s->nslot, nslot = old ? old * 2 : 64, mask = nslot - 1; uint32_t pos = 0;
    free(s->slot);
    s->slot = calloc(nslot, 4);
    if (!s->slot) die("out of memory");
    s->nslot = nslot;
    mem_add(4 * ((int64_t)nslot - (int64_t)old));
    while (pos < s->used) {
        const uint8_t *r = s->buf + pos; const int len = r[0];
        const uint64_t h = hashkey(r + 1, len); uint32_t idx = (uint32_t)h & mask;
        while (s->slot[idx]) idx = (idx + 1) & mask;
        s->slot[idx] = ((uint32_t)(uint8_t)(h >> 32) << 24) | (pos + 1);
        pos += (uint32_t)len + 1 + CB;
    }
}

static inline Shard *shard_of(const Layer *L, uint64_t h) { return &L->sh[(uint32_t)(h >> 40) & (L->nsh - 1)]; }

/* count of the state `key` += cnt; h is its hash and the caller holds the shard's lock */
static inline void shard_put(Shard *s, const uint8_t *key, int len, uint64_t h, cnt_t cnt)
{
    const uint32_t tg = (uint32_t)(uint8_t)(h >> 32) << 24; uint32_t idx, o, mask; uint8_t *r;
    if (((uint64_t)s->nrec + 1) * 4 > (uint64_t)s->nslot * 3) shard_grow(s);
    mask = s->nslot - 1; idx = (uint32_t)h & mask;
    while ((o = s->slot[idx]) != 0) {
        if ((o & 0xff000000u) == tg) {
            r = s->buf + (o & 0xffffffu) - 1;
            if (r[0] == len && keyeq(r + 1, key, len)) {
                putcnt(r + 1 + len, cadd(getcnt(r + 1 + len), cnt));
                return;
            }
        }
        idx = (idx + 1) & mask;
    }
    if ((uint64_t)s->used + (uint64_t)len + 1 + CB > s->cap) {
        const uint32_t ncap = s->cap ? s->cap + s->cap / 2 : 1024;
        if (s->used + (uint32_t)len + 1 + CB >= SHARDMAX) die("a layer has more states than the tables are laid out for (16 MB per shard)");
        s->buf = realloc(s->buf, ncap);
        if (!s->buf) die("out of memory");
        mem_add((int64_t)ncap - (int64_t)s->cap);
        s->cap = ncap;
    }
    r = s->buf + s->used; r[0] = (uint8_t)len; memcpy(r + 1, key, (size_t)len); putcnt(r + 1 + len, cnt);
    s->slot[idx] = tg | (s->used + 1);
    s->used += (uint32_t)len + 1 + CB; s->nrec++;
}

static void layer_add(Layer *L, const uint8_t *key, int len, cnt_t cnt)
{
    const uint64_t h = hashkey(key, len); Shard *s = shard_of(L, h);
    lk_lock(&s->lk);
    shard_put(s, key, len, h, cnt);
    lk_unlock(&s->lk);
}

/* The threads that fill a layer do not insert state by state: each collects new states in a small buffer per
 * shard and inserts a full buffer in one go.  With an insertion per state, the header of every shard would move
 * from one CPU's cache to another's each time, and that costs more than all the rest. */
#define WBUFSIZE 1024
typedef struct { uint16_t used; uint8_t data[WBUFSIZE - 2]; } WBuf;    /* records [len][key][count], as in a shard */
#define WBUFCAP ((int)sizeof(((WBuf *)0)->data) - 16)                 /* wbuf_add() copies 16 key bytes whatever the length */

static void wbuf_flush(Shard *s, WBuf *b)
{
    uint64_t hs[WBUFSIZE / (3 + 8) + 1]; const uint8_t *q, *end = b->data + b->used; int n = 0, i;     /* a record is at least 3 + CB bytes */
    if (!b->used) return;
    lk_lock(&s->lk);
    for (q = b->data; q < end; q += q[0] + 1 + CB) {       /* fetch the places in the table ahead of time */
        const uint64_t h = hashkey(q + 1, q[0]);
        hs[n++] = h;
        if (s->nslot) __builtin_prefetch(&s->slot[(uint32_t)h & (s->nslot - 1)]);
    }
    for (i = 0; i < n && s->nslot; i++) { const uint32_t o = s->slot[(uint32_t)hs[i] & (s->nslot - 1)] & 0xffffffu; if (o) __builtin_prefetch(s->buf + o - 1, 1); }
    for (q = b->data, i = 0; q < end; q += q[0] + 1 + CB, i++) shard_put(s, q + 1, q[0], hs[i], getcnt(q + 1 + q[0]));
    lk_unlock(&s->lk);
    b->used = 0;
}

/* key must be readable for 16 bytes at least */
static inline void wbuf_add(Layer *L, WBuf *wb, const uint8_t *key, int len, cnt_t cnt)
{
    const uint32_t si = (uint32_t)(hashkey(key, len) >> 40) & (L->nsh - 1); WBuf *b = &wb[si]; uint8_t *p;
    if ((int)b->used + len + 1 + CB > WBUFCAP) wbuf_flush(&L->sh[si], b);
    p = b->data + b->used; p[0] = (uint8_t)len;
    memcpy(p + 1, key, 16);
    if (len > 16) memcpy(p + 17, key + 16, (size_t)len - 16);
    putcnt(p + 1 + len, cnt);
    b->used = (uint16_t)(b->used + len + 1 + CB);
}

/* read-only lookup (nobody is writing to the layer) */
static int layer_get(const Layer *L, const uint8_t *key, int len, cnt_t *out)
{
    const uint64_t h = hashkey(key, len); const Shard *s = shard_of(L, h); const uint32_t tg = (uint32_t)(uint8_t)(h >> 32) << 24;
    uint32_t idx, o, mask;
    if (!s->nslot) return 0;
    mask = s->nslot - 1; idx = (uint32_t)h & mask;
    while ((o = s->slot[idx]) != 0) {
        if ((o & 0xff000000u) == tg) {
            const uint8_t *r = s->buf + (o & 0xffffffu) - 1;
            if (r[0] == len && keyeq(r + 1, key, len)) { *out = getcnt(r + 1 + len); return 1; }
        }
        idx = (idx + 1) & mask;
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* per-thread context                                                        */

enum { MODE_PUSH, MODE_LAST, MODE_LASTC, MODE_COMP, MODE_TAG, MODE_LEAVES, MODE_PLAIN };

/* The caps a new rectangle of height >= 2 on some columns can get, with their weights (see caps()). */
typedef struct { uint8_t n, cc[MAXN + 1]; cnt_t wt[MAXN + 1]; } CapList;

typedef struct Ctx {
    int id, mode;
    int R, R2;                      /* rows above the current cut, and above the next one */
    int smax, capmax;               /* the clamps of the canonical form for R2 rows (see canon()) */
    int fastpush;                   /* the usual case: every new state goes into a layer with 2-byte items */
    cnt_t cur;                      /* number of ways to reach the state being expanded */
    cnt_t total;                    /* what this thread has finished */
    cnt_t sum;                      /* MODE_COMP, MODE_LEAVES: completions of the current state */
    Layer *dest; const Layer *look; int srcwide;
    WBuf *wb;                       /* fastpush: one buffer per shard of dest */
    uint64_t emits, states;
    /* main engine: the state being expanded, by column */
    const State *src; int lastopen, first;
    uint8_t colL[MAXN + 1], colH[MAXN + 1];
    int8_t bst[MAXN + 1];           /* index of the open block that starts at this column, or -1 */
    uint8_t inopen[MAXN + 1];       /* column belongs to an open block */
    const uint32_t *pp[MAXN + 1];   /* pp[x][c] = P_x(c) */
    uint32_t sclose[MAXN + 2], scont[MAXN + 2];     /* what open block i becomes if it ends in the new row / if it goes on (PI_DEAD: it cannot) */
    /* the new row as items of the next state, already in canonical form: packed, and as they go into a key */
    uint32_t ns[MAXN + 2]; uint16_t nk[MAXN + 2];
    /* what the columns right of the last open block become if each gets one more bar: nt items; item tix[x]
     * contains column x and ends before column tend[tix[x]].  A row of bars cannot start left of column tdead. */
    int nt, tdead; uint32_t tl[MAXN + 1]; uint16_t tlk[MAXN + 1]; uint8_t tix[MAXN + 1], tend[MAXN + 1];
    /* cap weights of new rectangles, worked out when first needed (caps()) */
    uint64_t serial, cstamp[MAXN + 1]; int8_t cwn[MAXN + 1], cwstop[MAXN + 1], ctop[MAXN + 1];
    cnt_t cT[MAXN + 1][MAXN + 3]; CapList cl[MAXN + 1][MAXN + 1];
    /* plain engine */
    uint8_t pw[MAXN], prem[MAXN], ph[MAXN];     /* the new row */
    uint8_t pcolb[MAXN + 1], pcolcap[MAXN + 1], pstart[MAXN + 1], psw[MAXN], psrem[MAXN], psh[MAXN];
} Ctx;

static Ctx *ctx_new(int id)
{
    Ctx *c = malloc(sizeof *c);
    if (!c) die("out of memory");
    c->id = id; c->cur = c->total = c->sum = 0; c->emits = c->states = 0; c->first = 0; c->srcwide = 0; c->wb = NULL;
    c->serial = 0; memset(c->cstamp, 0, sizeof c->cstamp);
    return c;
}

/* The context expands states with R rows above the cut. */
static void ctx_set(Ctx *c, int mode, int R, Layer *dest, const Layer *look)
{
    const int R2 = R - 1;
    c->mode = mode; c->R = R; c->R2 = R2; c->dest = dest; c->look = look;
    c->smax = R2 > 3 ? R2 - 2 : 1; c->capmax = R2 > 1 ? R2 : 1;
    c->fastpush = (mode == MODE_PUSH && dest && !dest->wide);
}

/* ------------------------------------------------------------------------- */
/* main engine: successor generation                                         */

static const Layer *LAYERS[MAXN + 2];         /* -S: all layers, counts replaced by completions */

/* Items of the next state, in canonical form for R2 rows above it (the same rules as canon()). */
static inline uint32_t mk_closed(const Ctx *c, int w, int cap)              /* wide columns that have ended: cap */
{
    return PI_MAKE(0, 0, w, 0, cap > c->capmax ? c->capmax : cap);
}
static inline uint32_t mk_open(const Ctx *c, int w, int s, int hi, int x)   /* a wide rectangle that goes on */
{
    if (hi > c->R2) { if (x) return PI_DEAD; hi = c->R2; }
    if (hi < 1) return PI_DEAD;
    return PI_MAKE(1, x, w, s > c->smax ? c->smax : s, hi);
}
static inline uint32_t mk_bars(const Ctx *c, int w, int L, int hb)          /* columns with L >= 1 rows of bars */
{
    if (hb & HB_TAG) { if (L + c->R2 < (hb & 0x3f)) return PI_DEAD; }
    else if (hb == 1) L = 0;
    else if (hb != HB_INF && hb >= L + c->R2) hb = HB_INF;
    return PI_MAKE(0, 0, w, L, hb);
}

/* Append an item to the row being built (k items so far); returns the new number of items.  A run that equals
 * the run before it is merged into that one: the caller has to put item k - 1 back before it tries anything else. */
static inline int push(Ctx *c, int k, uint32_t it)
{
    if (k && !((c->ns[k-1] | it) & PI_OPEN) && !((c->ns[k-1] ^ it) & 0xffffu)) {
        c->ns[k-1] += (it & PI_WMASK) + PI_WONE;
        c->nk[k-1] = KEY16(pi16(c->ns[k-1]));
        return k;
    }
    c->ns[k] = it; c->nk[k] = KEY16(pi16(it));
    return k + 1;
}

/* A complete new row is in c->ns (k items); weight = number of ways the bars and flat rectangles involved can
 * be chosen.  Everything except the usual case, which is in finish(). */
static void finish_other(Ctx *c, int k, cnt_t weight)
{
    State t; uint8_t key[KEYMAX]; cnt_t v; int i;
    for (i = 0; i < k; i++) unpack(c->ns[i], &t.it[i]);
    t.m = k;
    switch (c->mode) {
    case MODE_PUSH:                                         /* keys with flags and tags */
        if (!c->dest) die("internal error: nowhere to put the new states");
        layer_add(c->dest, key, encode(&t, 1, key), cmul(c->cur, weight));
        break;
    case MODE_LEAVES:
        c->sum = cadd(c->sum, cmul(weight, finalweight(&t)));
        break;
    case MODE_COMP:
        if (!layer_get(c->look, (const uint8_t *)c->nk, 2 * k, &v)) die("internal error: successor state not in the next layer");
        c->sum = cadd(c->sum, cmul(weight, v));
        break;
    case MODE_TAG:
        if (c->R2 == 0) c->total = cadd(c->total, cmul(cmul(c->cur, weight), finalweight(&t)));
        else if (c->R2 == 1) c->total = cadd(c->total, cmul(cmul(c->cur, weight), lastrow(&t)));
        else if (has_tag(&t)) layer_add(c->dest, key, encode(&t, 1, key), cmul(c->cur, weight));
        else {
            if (!layer_get(c->look, (const uint8_t *)c->nk, 2 * k, &v)) die("internal error: state not in the stored layer");
            c->total = cadd(c->total, cmul(cmul(c->cur, weight), v));
        }
        break;
    }
}

static inline void finish(Ctx *c, int k, cnt_t weight)
{
    c->emits++;
#ifdef CHECK                                                /* the items must be what canon() would have made of them */
    {   State t, u; uint8_t k1[KEYMAX]; int i, tot = 0;
        for (i = 0; i < k; i++) { unpack(c->ns[i], &t.it[i]); tot += t.it[i].w; }
        t.m = k; u = t;
        if (tot != N || !canon(&u, c->R2) || u.m != k || memcmp(u.it, t.it, (size_t)k * sizeof(Item))) die("CHECK: a new state is not in canonical form");
        if (c->fastpush && (encode(&t, 0, k1) != 2 * k || memcmp(k1, c->nk, (size_t)(2 * k)))) die("CHECK: key items out of step");
    }
#endif
    if (c->fastpush) wbuf_add(c->dest, c->wb, (const uint8_t *)c->nk, 2 * k, cmul(c->cur, weight));
    else finish_other(c, k, weight);
}

/* Number of ways to cut `flat` columns into flat rectangles of widths between
 * lo and wl.  If the run starts in the bottom-left corner and that rectangle is
 * prescribed, the first of them has width FW. */
static inline uint32_t flatways(const Ctx *c, int flat, int lo, int wl, int start)
{
    if (!flat) return 1;
    if (c->first && start == 0) {
        if (CW) return 2 * pc(flat, lo, wl);                /* a flat rectangle in the corner is lower than wide */
        if (FH >= 2 || FW == 1) return 0;
        if (FW >= 2) return (flat >= FW && lo <= FW && FW <= wl) ? pc(flat - FW, lo, FW) : 0;
    }
    return pc(flat, lo, wl);
}

/* The bars of the new row start at column x: finish the row. */
static void emit_tail(Ctx *c, int x, int wl, int flat, cnt_t weight, int k)
{
    const uint32_t wf = flatways(c, flat, 2, wl, x - flat); int y, j;
    if (!wf) return;
    if (c->first) {                                         /* bottom row with a prescribed corner: column by column */
        if (x == 0 && FW >= 2) return;
        if (flat) k = push(c, k, PI_MAKE(0, 0, flat, 0, 1));
        for (y = x; y < N; y++) {                           /* a bar in the corner: its height is FH; -T: a unit square */
            const uint32_t e = (CW && y == 0) ? mk_closed(c, 1, 1) : mk_bars(c, 1, c->colL[y] + 1, (y == 0 && FH) ? (HB_TAG | FH) : c->colH[y]);
            if (e == PI_DEAD) return;
            k = push(c, k, e);
        }
    } else {
        if (x < c->tdead) return;
        if (flat) k = push(c, k, PI_MAKE(0, 0, flat, 0, 1));
        if (x < N) {
            j = c->tix[x];
            k = push(c, k, (c->tl[j] & ~PI_WMASK) | ((uint32_t)(c->tend[j] - x - 1) << 16));
            for (j++; j < c->nt; j++) { c->ns[k] = c->tl[j]; c->nk[k] = c->tlk[j]; k++; }
        }
    }
    finish(c, k, cmul(weight, wf));
}

/* A new rectangle of height >= 2 on columns x .. x + w - 1 gets a cap cc in 2..R: it may become cc tall but not
 * cc + 1 (cc = R: at least R).  The weight of cc is T(cc) - T(cc + 1), where T(cc) = product of P_y(cc) over the
 * columns is the number of ways to close off the runs below so that height cc fits.  Returns the caps with
 * non-zero weight, or NULL if no such rectangle exists for this or any larger w.  Worked out once per state. */
static const CapList *caps(Ctx *c, int x, int w)
{
    cnt_t *T = c->cT[x]; int cc, top;
    if (c->cstamp[x] != c->serial) {                        /* first call for this column: width 1 */
        c->cstamp[x] = c->serial; c->cwn[x] = 1; c->cwstop[x] = (int8_t)(N - x + 1);
        for (cc = 2; cc <= c->R; cc++) T[cc] = c->pp[x][cc];
        T[c->R + 1] = 0;
        for (top = c->R; top >= 2 && !T[top]; top--) ;      /* T decreases with cc */
        c->ctop[x] = (int8_t)top;
        if (top < 2) c->cwstop[x] = 2;
    }
    while (c->cwn[x] < w) {                                 /* one more column */
        const int v = c->cwn[x] + 1; const uint32_t *p; CapList *cl;
        if (v >= c->cwstop[x]) return NULL;
        if (c->inopen[x + v - 1]) { c->cwstop[x] = (int8_t)v; return NULL; }
        p = c->pp[x + v - 1]; top = c->ctop[x];
        for (cc = 2; cc <= top; cc++) T[cc] = cmul(T[cc], p[cc]);
        while (top >= 2 && !T[top]) top--;
        c->ctop[x] = (int8_t)top;
        if (top < 2) { c->cwstop[x] = (int8_t)v; return NULL; }     /* some column allows no rectangle taller than 1 */
        cl = &c->cl[x][v]; cl->n = 0;
        for (cc = 2; cc <= top; cc++) {
            const cnt_t wt = csub(T[cc], T[cc + 1]);
            if (wt) { cl->cc[cl->n] = (uint8_t)cc; cl->wt[cl->n] = wt; cl->n++; }
        }
        c->cwn[x] = (int8_t)v;
    }
    return w < c->cwstop[x] ? &c->cl[x][w] : NULL;
}

/* Build the new row from column x on.
 *   wl      width of the last non-flat wide rectangle placed in this row (N if none)
 *   flat    number of columns just left of x that are covered by flat rectangles,
 *           not yet cut into rectangles
 *   weight  ways so far
 *   k       items of the next state written so far (the pending flat columns not included) */
static void gen(Ctx *c, int x, int wl, int flat, cnt_t weight, int k)
{
    const uint32_t save = k ? c->ns[k-1] : 0; const uint16_t savek = k ? c->nk[k-1] : 0;
    const int corner = c->first && x == 0;                  /* what starts here is the prescribed bottom-left rectangle */
    int i, w, j, kk;
/* start one way to go on: item k - 1 as it was, then the pending flat columns */
#define BRANCH() do { if (k) { c->ns[k-1] = save; c->nk[k-1] = savek; } kk = k; if (flat) kk = push(c, kk, PI_MAKE(0, 0, flat, 0, 1)); } while (0)
    if (x >= c->lastopen) {
        emit_tail(c, x, wl, flat, weight, k);
        if (k) { c->ns[k-1] = save; c->nk[k-1] = savek; }
    }
    if (x == N) return;
    if (corner && FW == 1) return;
    i = c->bst[x];
    if (i >= 0) {                                           /* an open block continues */
        const Item *it = &c->src->it[i]; uint32_t wf; cnt_t w2;
        if (it->w > wl) return;
        wf = flatways(c, flat, it->w, wl, x - flat);
        if (!wf) return;
        w2 = cmul(weight, wf);
        if (c->sclose[i] != PI_DEAD) {                      /* it ends in this row: its columns get the cap s + 1 */
            BRANCH(); kk = push(c, kk, c->sclose[i]);
            gen(c, x + it->w, it->w, 0, w2, kk);
        }
        if (c->scont[i] != PI_DEAD) {                       /* it goes on */
            BRANCH(); c->ns[kk] = c->scont[i]; c->nk[kk] = KEY16(pi16(c->scont[i]));
            gen(c, x + it->w, it->w, 0, w2, kk + 1);
        }
        return;
    }
    /* column x under a flat rectangle */
    if (!(corner && FH >= 2) && c->pp[x][1])
        gen(c, x + 1, wl, flat + 1, cmul(weight, c->pp[x][1]), k);
    /* a new rectangle of height >= 2 and width w >= 2 starts at column x */
    if (c->R >= 2 && !(corner && FH == 1)) {
        const int wmax = wl < N - x ? wl : N - x;
        for (w = 2; w <= wmax; w++) {
            const CapList *cl = caps(c, x, w); uint32_t wf; cnt_t w2;
            if (!cl) break;
            if (corner && FW >= 2 && w != FW) continue;
            wf = flatways(c, flat, w, wl, x - flat);
            if (!wf) continue;
            w2 = cmul(weight, wf);
            BRANCH();
            if (corner && FH >= 2) {                        /* prescribed height: exactly FH - 1 more rows */
                cnt_t t = 0;
                for (j = 0; j < cl->n; j++) if (cl->cc[j] >= FH) t = cadd(t, cl->wt[j]);       /* = T(FH) */
                if (t) {
                    const uint32_t o = PI_MAKE(1, 1, w, 1, FH - 1);
                    c->ns[kk] = o; c->nk[kk] = KEY16(pi16(o));
                    gen(c, x + w, w, 0, cmul(w2, t), kk + 1);
                }
                continue;
            }
            if (corner && CW) {                             /* once with height <= w, once more with height < w */
                for (j = 0; j < cl->n; j++) {
                    const int hi = cl->cc[j] - 1; int t;
                    for (t = w - 1; t >= w - 2 && t >= 1; t--) {            /* at most t more rows */
                        const uint32_t o = PI_MAKE(1, 0, w, 1, hi < t ? hi : t);
                        c->ns[kk] = o; c->nk[kk] = KEY16(pi16(o));
                        gen(c, x + w, w, 0, cmul(w2, cl->wt[j]), kk + 1);
                    }
                }
                continue;
            }
            for (j = 0; j < cl->n; j++) {
                const uint32_t o = PI_MAKE(1, 0, w, 1, cl->cc[j] - 1);
                c->ns[kk] = o; c->nk[kk] = KEY16(pi16(o));
                gen(c, x + w, w, 0, cmul(w2, cl->wt[j]), kk + 1);
            }
        }
    }
#undef BRANCH
}

/* All rows that can be placed on state st (c->R rows above the cut). */
static void generate(Ctx *c, const State *st)
{
    int i, x = 0, q, lasti = -1;
    c->serial++;
    c->lastopen = 0;
    for (i = 0; i < st->m; i++) {
        const Item *it = &st->it[i];
        if (it->open) {
            for (q = 0; q < it->w; q++) { c->bst[x + q] = -1; c->inopen[x + q] = 1; }
            c->bst[x] = (int8_t)i;
            c->sclose[i] = (!it->x || it->b == 1) ? mk_closed(c, it->w, it->a + 1) : PI_DEAD;
            c->scont[i] = (it->b >= 2 && c->R2 >= 1) ? mk_open(c, it->w, it->a + 1, it->b - 1, it->x) : PI_DEAD;
            x += it->w; c->lastopen = x; lasti = i;
        } else
            for (q = 0; q < it->w; q++) { c->bst[x] = -1; c->inopen[x] = 0; c->colL[x] = it->a; c->colH[x] = it->b; c->pp[x] = PT[it->a][it->b]; x++; }
    }
    c->bst[N] = -1; c->inopen[N] = 1;
    /* the columns right of the last open block, with one more bar each */
    c->nt = 0; c->tdead = 0; x = c->lastopen;
    for (i = lasti + 1; i < st->m; i++) {
        const Item *it = &st->it[i]; const uint32_t e = mk_bars(c, it->w, it->a + 1, it->b);
        x += it->w;
        if (e == PI_DEAD) { c->tdead = x; c->nt = 0; continue; }
        if (c->nt && !((c->tl[c->nt-1] ^ e) & 0xffffu)) c->tl[c->nt-1] += (e & PI_WMASK) + PI_WONE;
        else c->tl[c->nt++] = e;
        for (q = x - it->w; q < x; q++) c->tix[q] = (uint8_t)(c->nt - 1);
        c->tend[c->nt-1] = (uint8_t)x;
    }
    for (i = 0; i < c->nt; i++) c->tlk[i] = KEY16(pi16(c->tl[i]));
    c->src = st; c->first = (c->R == NR && (FW || FH || CW));
    gen(c, 0, N, 0, 1, 0);
}

static void fast_expand(Ctx *c, const uint8_t *key, int len, uint8_t *cntfield)
{
    State st; cnt_t v;
    decode(key, len, c->srcwide, &st);
    c->cur = getcnt(cntfield);
    switch (c->mode) {
    case MODE_LAST:                                         /* one row left: by formula */
        c->total = cadd(c->total, cmul(c->cur, lastrow(&st)));
        break;
    case MODE_LASTC:                                        /* the same, and keep the number of completions */
        v = lastrow(&st);
        c->total = cadd(c->total, cmul(c->cur, v));
        putcnt(cntfield, v);
        break;
    case MODE_COMP:
        c->sum = 0; generate(c, &st);
        c->total = cadd(c->total, cmul(c->cur, c->sum));    /* sum over the layer of ways * completions */
        putcnt(cntfield, c->sum);
        break;
    default:
        generate(c, &st);
    }
}

/* ------------------------------------------------------------------------- */
/* plain engine (-P): every rectangle explicit, heights chosen at the start   */
/*                                                                           */
/* State: the blocks of the row below the cut, each (w, rem, h): rem rows of  */
/* the rectangle are still to come (0: it ended at the cut), h is its height. */
/* A new block may span several ended blocks and is at most as tall as the    */
/* lowest of them.  Only two clamps: a height that exceeds the rows left      */
/* above the rectangle cannot matter.                                         */

static int penc(const uint8_t *w, const uint8_t *rem, const uint8_t *h, int m, uint8_t *out)
{
    uint64_t acc = 0; int nb = 0, len = 0, i;
    for (i = 0; i < m; i++) { PUTBITS(w[i] - 1, FB); PUTBITS(rem[i], FB); PUTBITS(h[i], FB); }
    if (nb) out[len++] = (uint8_t)(acc << (8 - nb));
    return len;
}

static void pgen(Ctx *c, int x, int wprev, int k)
{
    int w, h, i, cap;
    if (x == N) {
        uint8_t hh[MAXN], key[KEYMAX]; int len;
        c->emits++;
        for (i = 0; i < k; i++) {
            const int left = c->R2 - c->prem[i];            /* rows above the rectangle */
            if (left < 0) return;
            hh[i] = (uint8_t)(c->ph[i] > left ? (left > 1 ? left : 1) : c->ph[i]);
        }
        if (c->R2 == 0) { c->total = cadd(c->total, c->cur); return; }
        len = penc(c->pw, c->prem, hh, k, key);
        layer_add(c->dest, key, len, c->cur);
        return;
    }
    if (c->pstart[x] && c->psrem[c->pcolb[x]]) {            /* a rectangle that crosses the cut */
        i = c->pcolb[x]; w = c->psw[i];
        if (w > wprev) return;
        c->pw[k] = (uint8_t)w; c->prem[k] = (uint8_t)(c->psrem[i] - 1); c->ph[k] = c->psh[i];
        pgen(c, x + w, w, k + 1);
        return;
    }
    cap = c->R;
    for (w = 1; w <= wprev && x + w <= N; w++) {
        i = c->pcolb[x + w - 1];
        if (c->psrem[i]) break;                             /* would run into a rectangle that crosses the cut */
        if (c->pcolcap[x + w - 1] < cap) cap = c->pcolcap[x + w - 1];
        for (h = 1; h <= cap; h++) {
            c->pw[k] = (uint8_t)w; c->prem[k] = (uint8_t)(h - 1); c->ph[k] = (uint8_t)h;
            pgen(c, x + w, w, k + 1);
        }
    }
}

static void plain_expand(Ctx *c, const uint8_t *key, int len, uint8_t *cntfield)
{
    const uint8_t *in = key; uint64_t acc = 0; int nb = 0, i = 0, x = 0, v, q;
    (void)len;
    c->cur = getcnt(cntfield);
    while (x < N) {
        GETBITS(v, FB); c->psw[i] = (uint8_t)(v + 1); GETBITS(v, FB); c->psrem[i] = (uint8_t)v; GETBITS(v, FB); c->psh[i] = (uint8_t)v;
        for (q = 0; q < c->psw[i]; q++) { c->pcolb[x] = (uint8_t)i; c->pcolcap[x] = c->psh[i]; c->pstart[x] = (uint8_t)(q == 0); x++; }
        i++;
    }
    pgen(c, 0, N, 0);
}

/* ------------------------------------------------------------------------- */
/* expanding a layer with all threads                                        */

typedef void (*ExpandFn)(Ctx *, const uint8_t *, int, uint8_t *);

static struct { Layer *src; int R, mode, freesrc; Layer *dest; const Layer *look; ExpandFn fn; _Atomic uint32_t next;
                _Atomic uint32_t done; _Atomic int64_t report; double t0; } JOB;     /* the last three: progress with -v */

static void *expand_worker(void *arg)
{
    Ctx *c = arg;
    uint32_t j;
    ctx_set(c, JOB.mode, JOB.R, JOB.dest, JOB.look); c->srcwide = JOB.src->wide;
    if (c->fastpush) {
        c->wb = malloc((size_t)c->dest->nsh * sizeof(WBuf));
        if (!c->wb) die("out of memory");
        mem_add((int64_t)c->dest->nsh * (int64_t)sizeof(WBuf));
        for (j = 0; j < c->dest->nsh; j++) c->wb[j].used = 0;
    }
    for (;;) {
        const uint32_t i = atomic_fetch_add(&JOB.next, 1); Shard *s; uint32_t pos;
        if (i >= JOB.src->nsh) break;
        s = &JOB.src->sh[i];
        for (pos = 0; pos < s->used; ) {
            uint8_t *rec = s->buf + pos; const int len = rec[0];
            JOB.fn(c, rec + 1, len, rec + 1 + len);
            pos += (uint32_t)len + 1 + CB; c->states++;
        }
        if (JOB.freesrc) shard_free(s);
        if (VERBOSE) {                                      /* a line a minute while a layer is being expanded */
            const uint32_t d = atomic_fetch_add(&JOB.done, 1) + 1; const double t = now() - JOB.t0; int64_t due = atomic_load(&JOB.report);
            if (t >= (double)due && atomic_compare_exchange_strong(&JOB.report, &due, (int64_t)t + 60))
                fprintf(stderr, "             %2d rows left: %u of %u parts done after %.0f s, tables %.2f GB\n", JOB.R, d, JOB.src->nsh, t, 1e-9 * (double)atomic_load(&MEMUSE));
        }
    }
    if (c->wb) {
        for (j = 0; j < c->dest->nsh; j++) wbuf_flush(&c->dest->sh[j], &c->wb[j]);
        free(c->wb); c->wb = NULL;
        mem_add(-(int64_t)c->dest->nsh * (int64_t)sizeof(WBuf));
    }
    return NULL;
}

/* Returns the sum of the threads' totals for this layer (what it means depends on the mode). */
static cnt_t expand(Layer *src, int R, int mode, Layer *dest, const Layer *look, int freesrc, int threads, uint64_t *emits)
{
    pthread_t th[256]; Ctx *cs[256]; int t; cnt_t tot = 0;
    if (threads < 1) threads = 1;
    if (threads > 256) threads = 256;
    if (src->nsh < 64 || layer_count(src) < 2000) threads = 1;         /* not worth starting threads */
    JOB.src = src; JOB.R = R; JOB.mode = mode; JOB.dest = dest; JOB.look = look; JOB.freesrc = freesrc;
    JOB.fn = mode == MODE_PLAIN ? plain_expand : fast_expand;
    atomic_store(&JOB.next, 0); atomic_store(&JOB.done, 0); JOB.t0 = now(); atomic_store(&JOB.report, 60);
    for (t = 0; t < threads; t++) cs[t] = ctx_new(t);
    if (threads == 1) expand_worker(cs[0]);
    else {
        for (t = 0; t < threads; t++) pthread_create(&th[t], NULL, expand_worker, cs[t]);
        for (t = 0; t < threads; t++) pthread_join(th[t], NULL);
    }
    for (t = 0; t < threads; t++) { tot = cadd(tot, cs[t]->total); if (emits) *emits += cs[t]->emits; free(cs[t]); }
    return tot;
}

/* ------------------------------------------------------------------------- */
/* one run                                                                   */

typedef struct {
    /* in */
    int threads; uint64_t cut; int part_i, part_j, part_k; int plain, keep;
    /* out */
    cnt_t total; double secs; uint64_t states, emits, maxlayer; int rcut; uint64_t ncut; int64_t peak;
    uint64_t lay[MAXN + 2];
} Run;

static int cmp_rec(const void *a, const void *b)
{
    const uint8_t *x = *(const uint8_t *const *)a, *y = *(const uint8_t *const *)b;
    const int lx = x[0], ly = y[0]; const int c = memcmp(x + 1, y + 1, (size_t)(lx < ly ? lx : ly));
    return c ? c : lx - ly;
}

/* Keep slices i..j of k of a layer (sorted by key, so a slice is a set of similar states). */
static Layer *slice_layer(Layer *L, int pi, int pj, int pk, uint64_t *ncut)
{
    const uint64_t n = layer_count(L); const uint8_t **v = malloc((size_t)(n + 1) * sizeof *v); uint64_t k = 0, lo, hi, q; uint32_t i, pos;
    Layer *M = layer_new(L->R, n * (uint64_t)(pj - pi + 1) / (uint64_t)pk, L->wide);
    if (!v) die("out of memory");
    for (i = 0; i < L->nsh; i++) for (pos = 0; pos < L->sh[i].used; pos += (uint32_t)L->sh[i].buf[pos] + 1 + CB) v[k++] = L->sh[i].buf + pos;
    qsort(v, (size_t)n, sizeof *v, cmp_rec);
    lo = n * (uint64_t)(pi - 1) / (uint64_t)pk; hi = n * (uint64_t)pj / (uint64_t)pk;
    for (q = lo; q < hi; q++) layer_add(M, v[q] + 1, v[q][0], getcnt(v[q] + 1 + v[q][0]));
    free(v); layer_free(L);
    *ncut = n;
    return M;
}

static void setup(int cols, int rows)
{
    tables();
    N = cols; NR = rows;
    FB = bitsfor((N > NR ? N : NR) + 1);
}

/* Count the tilings of the N x NR board (setup() first).  With FW/FH or a
 * bottom row set, only those tilings. */
static void run(Run *r)
{
    const double t0 = now(); Layer *cur; uint8_t key[KEYMAX]; int len, R, sliced = 0, i;
    const int wide = (FW || FH || NB) && !r->plain;
    r->total = 0; r->states = r->emits = r->maxlayer = 0; r->rcut = 0; r->ncut = 0; memset(r->lay, 0, sizeof r->lay);
    atomic_store(&MEMPEAK, atomic_load(&MEMUSE));
    if (r->plain) {
        const uint8_t w = (uint8_t)N, rem = 0, h = (uint8_t)NR;
        if (FW || FH || NB || CW) die("-P: not with -B, -F or -T");
        R = NR; cur = layer_new(R, 1, 0);
        len = penc(&w, &rem, &h, 1, key); layer_add(cur, key, len, 1);
    } else {
        State st; Ctx *c;
        if (NB) {                                           /* the state after the prescribed bottom row */
            st.m = 0;
            for (i = 0; i < NB; i++) {
                Item *it = &st.it[st.m++]; it->x = 0; it->w = (uint8_t)BRW[i];
                if (BRW[i] == 1) { it->open = 0; it->a = 1; it->b = (uint8_t)(HB_TAG | BRH[i]); }
                else if (BRH[i] == 1) { it->open = 0; it->a = 0; it->b = 1; }
                else { it->open = 1; it->x = 1; it->a = 1; it->b = (uint8_t)(BRH[i] - 1); }
            }
            R = NR - 1;
            if (!canon(&st, R)) { r->secs = now() - t0; return; }
            if (R == 0) { r->total = finalweight(&st); r->secs = now() - t0; return; }
        } else {
            st.m = 1; st.it[0].open = 0; st.it[0].x = 0; st.it[0].w = (uint8_t)N; st.it[0].a = 0; st.it[0].b = HB_INF;
            R = NR; canon(&st, R);
        }
        if (R == 1) {                                       /* a single row is left */
            if (FW || FH || CW) {
                c = ctx_new(0); ctx_set(c, MODE_LEAVES, 1, NULL, NULL);
                generate(c, &st); r->total = c->sum; free(c);
            } else r->total = lastrow(&st);
            r->secs = now() - t0;
            return;
        }
        cur = layer_new(R, 1, wide);
        len = encode(&st, wide, key); layer_add(cur, key, len, 1);
    }
    for (;;) {
        const int last = (R == 1);                          /* main engine: the last row by formula, state by state */
        const uint64_t ns = layer_count(cur); Layer *dest; uint64_t em = 0; double t1 = now();
        if (r->part_k > 1 && !sliced && (ns >= r->cut || R <= 2)) {
            cur = slice_layer(cur, r->part_i, r->part_j, r->part_k, &r->ncut); sliced = 1; r->rcut = R;
        }
        if (r->keep && R == 1) { LAYERS[1] = cur; break; }
        dest = last ? NULL : layer_new(R - 1, ns * 6, wide);
        r->lay[R] = layer_count(cur); r->states += r->lay[R];
        if (r->lay[R] > r->maxlayer) r->maxlayer = r->lay[R];
        r->total = cadd(r->total, expand(cur, R, r->plain ? MODE_PLAIN : last ? MODE_LAST : MODE_PUSH, dest, NULL, !r->keep, r->threads, &em));
        r->emits += em;
        if (VERBOSE) {
            char b[48];
            fprintf(stderr, "  [%7.1fs] %2d rows left: %12llu states, %14llu rows placed on them (%.1fs), tables %.2f GB%s%s\n", now() - t0, R,
                    (unsigned long long)r->lay[R], (unsigned long long)em, now() - t1, 1e-9 * (double)atomic_load(&MEMUSE),
                    last ? ", total " : "", last ? u128str(r->total, b) : "");
        }
        if (r->keep) LAYERS[R] = cur; else layer_free(cur);
        if (last) break;
        cur = dest; R--;
        if (r->keep && R == 1) { LAYERS[1] = cur; break; }
    }
    r->peak = atomic_load(&MEMPEAK);
    r->secs = now() - t0;
    if (atomic_load(&OVERFLOWED) && RING == RING_EXACT) die("a count exceeded 128 bits; count in a ring instead (-W 128, -W 64, -M)");
}

/* ------------------------------------------------------------------------- */
/* brute force                                                               */

/* (a) literally from the definition: enumerate ALL tilings by rectangles, then
 *     look at every row and every column.  n <= 5. */
static int LN, LM; static uint8_t LW[MAXN][MAXN], LH[MAXN][MAXN], LID[MAXN][MAXN]; static uint64_t LALL;

static int literal_ok(void)
{
    int x, y;
    for (y = 0; y < LM; y++) for (x = 1; x < LN; x++) if (LW[y][x] > LW[y][x-1]) return 0;     /* widths along the row */
    for (x = 0; x < LN; x++) for (y = 1; y < LM; y++) if (LH[y][x] > LH[y-1][x]) return 0;     /* heights up the column */
    return 1;
}

static uint64_t literal_rec(int pos)
{
    int x, y, w, h, xx, yy; uint64_t tot = 0;
    while (pos < LN * LM && LID[pos / LN][pos % LN]) pos++;
    if (pos == LN * LM) { LALL++; return (uint64_t)literal_ok(); }
    y = pos / LN; x = pos % LN;
    for (w = 1; x + w <= LN && !LID[y][x + w - 1]; w++)
        for (h = 1; y + h <= LM; h++) {
            for (yy = y; yy < y + h; yy++) for (xx = x; xx < x + w; xx++) { LID[yy][xx] = 1; LW[yy][xx] = (uint8_t)w; LH[yy][xx] = (uint8_t)h; }
            tot += literal_rec(pos + w);
            for (yy = y; yy < y + h; yy++) for (xx = x; xx < x + w; xx++) LID[yy][xx] = 0;
        }
    return tot;
}
static uint64_t literal(int cols, int rows, uint64_t *all) { uint64_t v; LN = cols; LM = rows; LALL = 0; memset(LID, 0, sizeof LID); v = literal_rec(0); if (all) *all = LALL; return v; }

/* (b) the same count with the conditions tested as rectangles are placed, shared
 *     out to threads.  The lowest, then leftmost, free cell is filled next. */
typedef struct {
    int n, m, id, plen;
    int ht[MAXN + 1];                       /* filled height of each column */
    uint8_t W[MAXN][MAXN], H[MAXN][MAXN];   /* [y][x]: width and height of the rectangle on that cell */
    uint8_t path[4 * MAXN];                 /* placements made so far while splitting */
    uint64_t total;
} BF;

static uint8_t *BFTASK; static size_t BFNTASK, BFCAP; static int BFLEN;
static _Atomic size_t BFNEXT;

static void bf_place(BF *c, int w, int h)
{
    int x = 0, xx, yy, y;
    for (xx = 1; xx < c->n; xx++) if (c->ht[xx] < c->ht[x]) x = xx;
    y = c->ht[x];
    for (yy = y; yy < y + h; yy++) for (xx = x; xx < x + w; xx++) { c->W[yy][xx] = (uint8_t)w; c->H[yy][xx] = (uint8_t)h; }
    for (xx = x; xx < x + w; xx++) c->ht[xx] += h;
}

/* Number of ways to complete the board.  left > 0: stop after that many more
 * placements and store the path as a task instead (those are not counted). */
static uint64_t bf_rec(BF *c, int left)
{
    const int n = c->n;
    int x = 0, xx, yy, y2, y, w, h, maxw, hmax, ltop;
    uint64_t tot = 0;
    for (xx = 1; xx < n; xx++) if (c->ht[xx] < c->ht[x]) x = xx;
    y = c->ht[x];
    if (y == c->m) return 1;                                /* board full */
    if (left == 0) {
        if (BFNTASK * (size_t)BFLEN + (size_t)BFLEN > BFCAP) {
            BFCAP = BFCAP ? BFCAP * 2 : 1 << 16; BFTASK = realloc(BFTASK, BFCAP);
            if (!BFTASK) die("out of memory");
        }
        memcpy(BFTASK + BFNTASK * (size_t)BFLEN, c->path, (size_t)BFLEN); BFNTASK++;
        return 0;
    }
    for (maxw = 1; x + maxw < n && c->ht[x + maxw] == y; maxw++) ;
    ltop = x > 0 ? c->ht[x-1] : 0;                          /* rows below ltop are filled in the column on the left */
    hmax = c->m - y;
    for (w = 1; w <= maxw; w++) {
        const int rtop = (w == maxw && x + w < n) ? c->ht[x+w] : 0;    /* same for the column on the right */
        if (y > 0 && c->H[y-1][x+w-1] < hmax) hmax = c->H[y-1][x+w-1];  /* no taller than anything below it */
        for (h = 1; h <= hmax; h++) {
            yy = y + h - 1;
            if (yy < ltop && c->W[yy][x-1] < w) break;      /* the block on the left is narrower: taller ones fail too */
            if (yy < rtop && c->W[yy][x+w] > w) break;      /* the block on the right is wider */
            for (y2 = y; y2 <= yy; y2++) for (xx = x; xx < x + w; xx++) { c->W[y2][xx] = (uint8_t)w; c->H[y2][xx] = (uint8_t)h; }
            for (xx = x; xx < x + w; xx++) c->ht[xx] += h;
            if (left > 0) { c->path[c->plen++] = (uint8_t)w; c->path[c->plen++] = (uint8_t)h; }
            tot += bf_rec(c, left > 0 ? left - 1 : left);
            if (left > 0) c->plen -= 2;
            for (xx = x; xx < x + w; xx++) c->ht[xx] -= h;
        }
    }
    return tot;
}

static void *bf_worker(void *arg)
{
    BF *c = arg; int base[MAXN + 1], j; size_t i;
    memcpy(base, c->ht, sizeof base);
    for (;;) {
        const uint8_t *t;
        i = atomic_fetch_add(&BFNEXT, 1);
        if (i >= BFNTASK) break;
        t = BFTASK + i * (size_t)BFLEN;
        memcpy(c->ht, base, sizeof base);
        for (j = 0; j < BFLEN; j += 2) bf_place(c, t[j], t[j+1]);
        c->total += bf_rec(c, -1);
    }
    return NULL;
}

/* Brute force for the N x NR board, bottom row prescribed if NB > 0. */
static u128 bf_run(int threads)
{
    BF *c0 = calloc(1, sizeof(BF)), **cs; pthread_t *th; uint64_t pre; u128 total; int depth, t, i;
    if (!c0) die("out of memory");
    if (threads < 1) threads = 1;
    c0->n = N; c0->m = NR;
    for (i = 0; i < NB; i++) {                              /* the prescribed row must itself be legal */
        if (BRH[i] > NR || (i && BRW[i] > BRW[i-1])) { free(c0); return 0; }
        bf_place(c0, BRW[i], BRH[i]);
    }
    for (depth = 1; ; depth++) {                            /* split deep enough for an even load */
        BFNTASK = 0; BFLEN = 2 * depth; c0->plen = 0;
        pre = bf_rec(c0, depth);
        if (BFNTASK == 0 || BFNTASK >= 20000 || depth >= 2 * MAXN - 1 || threads == 1) break;
    }
    atomic_store(&BFNEXT, 0);
    th = malloc((size_t)threads * sizeof *th); cs = malloc((size_t)threads * sizeof *cs);
    if (!th || !cs) die("out of memory");
    for (t = 0; t < threads; t++) {
        cs[t] = malloc(sizeof(BF));
        if (!cs[t]) die("out of memory");
        *cs[t] = *c0; cs[t]->id = t; cs[t]->total = 0;
    }
    if (threads == 1) bf_worker(cs[0]);
    else {
        for (t = 0; t < threads; t++) pthread_create(&th[t], NULL, bf_worker, cs[t]);
        for (t = 0; t < threads; t++) pthread_join(th[t], NULL);
    }
    total = pre;                                            /* tilings finished while splitting */
    for (t = 0; t < threads; t++) { total += cs[t]->total; free(cs[t]); }
    free(th); free(cs); free(c0); free(BFTASK); BFTASK = NULL; BFCAP = 0;
    return total;
}

/* ------------------------------------------------------------------------- */
/* the transpose check (-S)                                                  */

static void free_kept(void) { int R; for (R = 0; R <= MAXN + 1; R++) if (LAYERS[R]) { layer_free((Layer *)LAYERS[R]); LAYERS[R] = NULL; } }

/* Number of tilings whose bottom-left rectangle is w x h, using the stored
 * completion counts: only states that still contain the prescribed rectangle
 * (or the run of bars that begins with it) are carried forward. */
static cnt_t corner_count(int w, int h, int threads)
{
    State st; uint8_t key[KEYMAX]; int len, R; Layer *cur; cnt_t total = 0;
    FW = w; FH = h;
    st.m = 1; st.it[0].open = 0; st.it[0].x = 0; st.it[0].w = (uint8_t)N; st.it[0].a = 0; st.it[0].b = HB_INF;
    canon(&st, NR);
    cur = layer_new(NR, 1, 1); len = encode(&st, 1, key); layer_add(cur, key, len, 1);
    for (R = NR; R >= 2 && layer_count(cur); R--) {
        Layer *dest = R > 2 ? layer_new(R - 1, layer_count(cur) * 4, 1) : NULL;
        total = cadd(total, expand(cur, R, MODE_TAG, dest, R > 2 ? LAYERS[R-1] : NULL, 1, threads, NULL));
        layer_free(cur); cur = dest;
        if (!cur) break;
    }
    if (cur) layer_free(cur);
    FW = FH = 0;
    return total;
}

/* Returns 1 if everything agrees; *sum gets the total of the matrix, which is a(n) again. */
static int symmetry(const Run *r0, cnt_t *sum, int show, double *secs)
{
    static cnt_t M[MAXN + 1][MAXN + 1]; Run r = *r0; int w, h, R, ok = 1; char b1[48], b2[48]; cnt_t a, chk; const double t0 = now();
    if (N != NR || N < 2) die("-S needs a square board with n >= 2");
    r.keep = 1; r.part_i = r.part_j = r.part_k = 1; r.plain = 0;
    run(&r); a = r.total;                                   /* forward; all layers kept (a is still 0: nothing was finished) */
    /* backward: completions of every state; on the way, sum of ways * completions over each layer */
    for (R = 1; R <= NR; R++) {
        chk = expand((Layer *)LAYERS[R], R, R == 1 ? MODE_LASTC : MODE_COMP, NULL, R > 1 ? LAYERS[R-1] : NULL, 0, r.threads, NULL);
        if (R == 1) a = chk;
        else if (chk != a) { ok = 0; printf("  layer with %d rows left: ways * completions add up to %s, not %s\n", R, u128str(chk, b1), u128str(a, b2)); }
        if (VERBOSE) fprintf(stderr, "  [%7.1fs] completions for the layer with %d rows left: sum of ways * completions = %s\n", now() - t0, R, u128str(chk, b1));
    }
    *sum = 0;
    for (w = 1; w <= N; w++) {
        for (h = 1; h <= NR; h++) { M[w][h] = corner_count(w, h, r.threads); *sum = cadd(*sum, M[w][h]); }
        if (VERBOSE) fprintf(stderr, "  [%7.1fs] bottom-left rectangles of width %d done\n", now() - t0, w);
    }
    free_kept();
    if (*sum != a) { ok = 0; printf("  the %d classes add up to %s, the layers to %s\n", N * N, u128str(*sum, b1), u128str(a, b2)); }
    for (w = 1; w <= N; w++) for (h = 1; h < w; h++) if (M[w][h] != M[h][w]) {
        ok = 0;
        printf("  NOT SYMMETRIC: %d x %d: %s, %d x %d: %s\n", w, h, u128str(M[w][h], b1), h, w, u128str(M[h][w], b2));
    }
    if (show) for (w = 1; w <= N; w++) for (h = 1; h <= w; h++) printf("  bottom-left %2d x %-2d (and %2d x %-2d): %s\n", w, h, h, w, u128str(M[w][h], b1));
    if (secs) *secs = now() - t0;
    if (atomic_load(&OVERFLOWED) && RING == RING_EXACT) die("a count exceeded 128 bits; count in a ring instead (-W 128, -W 64, -M)");
    return ok;
}

/* ------------------------------------------------------------------------- */
/* selftest                                                                  */

static cnt_t count_board(int cols, int rows, int threads, int plain)
{
    Run r; memset(&r, 0, sizeof r);
    setup(cols, rows); r.threads = threads; r.cut = 500; r.part_i = r.part_j = r.part_k = 1; r.plain = plain;
    run(&r);
    return r.total;
}

/* lastrow() against the generator, for every state with one row left */
static int lastrow_check(int n)
{
    Run r; Layer *L; uint32_t i, pos; int ok = 1; Ctx *c = ctx_new(0);
    memset(&r, 0, sizeof r); setup(n, n); r.threads = 1; r.keep = 1; r.part_k = 1; run(&r);
    L = (Layer *)LAYERS[1];
    for (i = 0; L && i < L->nsh; i++) for (pos = 0; pos < L->sh[i].used; pos += (uint32_t)L->sh[i].buf[pos] + 1 + CB) {
        State st; decode(L->sh[i].buf + pos + 1, L->sh[i].buf[pos], 0, &st);
        ctx_set(c, MODE_LEAVES, 1, NULL, NULL); c->sum = 0; generate(c, &st);
        if (c->sum != lastrow(&st)) ok = 0;
    }
    free(c); free_kept();
    return ok;
}

static int selftest(int threads)
{
    char buf[48], buf2[48]; int n, m, ok = 1; Run r; double t0;
    printf("selftest\n");
    {   int good = 1; uint64_t all;
        for (n = 1; n <= 5; n++) {
            snprintf(buf, sizeof buf, "%llu", (unsigned long long)literal(n, n, &all));
            if (strcmp(buf, OEIS[n-1])) { good = 0; printf("  literal enumeration n=%d: %s  MISMATCH (OEIS %s)\n", n, buf, OEIS[n-1]); }
            if (n == 3 && all != 322) { good = 0; printf("  3 X 3 has %llu tilings by rectangles, expected 322\n", (unsigned long long)all); }
        }
        printf("  all tilings by rectangles, filtered by the definition, n = 1..5: %s\n", good ? "ok" : "FAILED");
        if (!good) ok = 0;
    }
    {   int good = 1; t0 = now();
        for (n = 1; n <= 6; n++) { setup(n, n); if (strcmp(u128str(bf_run(threads), buf), OEIS[n-1])) { good = 0; printf("  brute force n=%d: %s  MISMATCH\n", n, buf); } }
        for (n = 1; n <= 5; n++) for (m = 1; m <= 5; m++) {
            setup(n, m);
            if (bf_run(1 + (n + m) % 3) != (u128)literal(n, m, NULL)) { good = 0; printf("  brute force %d x %d differs from the literal enumeration\n", n, m); }
        }
        printf("  brute force with early tests, n = 1..6 and all boards up to 5 x 5: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; t0 = now();
        for (n = 1; n <= STMAX; n++) {
            const char *want = n <= NOEIS ? OEIS[n-1] : MORE[n-1-NOEIS];
            if (strcmp(u128str(count_board(n, n, n % 2 || n > 9 ? threads : 1, 0), buf), want)) { good = 0; printf("  transfer matrix n=%d: %s, expected %s  MISMATCH\n", n, buf, want); }
        }
        printf("  transfer matrix, n = 1..%d (OEIS for n <= %d): %s  (%.1fs)\n", STMAX, NOEIS, good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; t0 = now();
        for (n = 1; n <= 7; n++) if (strcmp(u128str(count_board(n, n, threads, 1), buf), OEIS[n-1])) { good = 0; printf("  plain transfer matrix n=%d: %s  MISMATCH\n", n, buf); }
        printf("  plain transfer matrix (no shortcuts), n = 1..7: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; t0 = now();
        for (n = 1; n <= 8; n++) for (m = 1; m <= 8; m++) {
            const cnt_t a = count_board(n, m, 1 + (n * m) % 4, 0);
            if (a != count_board(m, n, 1, 0)) { good = 0; printf("  %d x %d and %d x %d boards differ\n", n, m, m, n); }
            if (n <= 6 && m <= 6 && n * m <= 30) { setup(n, m); if (bf_run(threads) != a) { good = 0; printf("  %d x %d board: transfer matrix %s, brute force differs\n", n, m, u128str(a, buf)); } }
            if (n <= 6 && m <= 6 && count_board(n, m, 1, 1) != a) { good = 0; printf("  %d x %d board: plain transfer matrix differs\n", n, m); }
        }
        printf("  n x m boards up to 8 x 8: T(n,m) = T(m,n), = brute force (area <= 30), = plain (up to 6 x 6): %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   /* fix the bottom row in every possible way: transfer matrix = brute force, and the parts add up to a(n) */
        int good = 1, rows = 0; t0 = now();
        for (n = 1; n <= 5; n++) {
            cnt_t sum = 0; int sw[MAXN], sh[MAXN], depth = 0, used = 0, back, q;
            setup(n, n);
            for (;;) {
                back = 0;
                if (used == n) {
                    cnt_t a; u128 b;
                    NB = depth; for (q = 0; q < depth; q++) { BRW[q] = sw[q]; BRH[q] = sh[q]; }
                    memset(&r, 0, sizeof r); r.threads = 1; r.part_k = 1; run(&r); a = r.total;
                    b = bf_run(1);
                    NB = 0; rows++;
                    if (a != b) { if (good) printf("  bottom row check n=%d: transfer matrix %s, brute force %s  MISMATCH\n", n, u128str(a, buf), u128str(b, buf2)); good = 0; }
                    sum += a; back = 1;
                } else {
                    sw[depth] = depth && sw[depth-1] < n - used ? sw[depth-1] : n - used; sh[depth] = n; used += sw[depth]; depth++;
                    continue;
                }
                while (back) {                              /* advance the last block: lower h, then lower w */
                    if (depth == 0) break;
                    depth--; used -= sw[depth];
                    if (sh[depth] > 1) { sh[depth]--; used += sw[depth]; depth++; back = 0; }
                    else if (sw[depth] > 1) { sw[depth]--; sh[depth] = n; used += sw[depth]; depth++; back = 0; }
                }
                if (back) break;
            }
            if (strcmp(u128str(sum, buf), OEIS[n-1])) { good = 0; printf("  bottom rows of n=%d add up to %s  MISMATCH\n", n, buf); }
        }
        printf("  every bottom row for n = 1..5 (%d rows): transfer matrix = brute force, sums = a(n): %s  (%.1fs)\n", rows, good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1;
        for (n = 2; n <= 8; n++) if (!lastrow_check(n)) { good = 0; printf("  last-row formula differs from the enumeration at n=%d\n", n); }
        printf("  last-row formula against enumeration, n = 2..8: %s\n", good ? "ok" : "FAILED");
        if (!good) ok = 0;
    }
    {   int good = 1; cnt_t sum; t0 = now();
        for (n = 2; n <= 9; n++) {
            const char *want = n <= NOEIS ? OEIS[n-1] : MORE[n-1-NOEIS];
            memset(&r, 0, sizeof r); setup(n, n); r.threads = n % 2 ? threads : 1;
            if (!symmetry(&r, &sum, 0, NULL)) good = 0;
            if (strcmp(u128str(sum, buf), want)) { good = 0; printf("  transpose check n=%d: classes add up to %s  MISMATCH\n", n, buf); }
        }
        printf("  bottom-left rectangle w x h versus h x w, completions, n = 2..9: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1, w, h; t0 = now();
        for (n = 2; n <= 6; n++) {                          /* -F by itself (no stored completions), against brute force */
            cnt_t byw = 0, byh = 0, all = 0;
            setup(n, n);
            for (w = 0; w <= n; w++) for (h = 0; h <= n; h++) {
                if (!w && !h) continue;
                memset(&r, 0, sizeof r); r.threads = 1; r.part_k = 1; FW = w; FH = h; run(&r); FW = FH = 0;
                if (w && h) all += r.total; else if (w) byw += r.total; else byh += r.total;
            }
            if (strcmp(u128str(all, buf), OEIS[n-1]) || byw != all || byh != all) { good = 0; printf("  -F classes for n=%d do not add up\n", n); }
        }
        printf("  prescribed bottom-left rectangle, width, or height, n = 2..6: sums = a(n): %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1, w, h; t0 = now();                     /* -T against the classes it is made of, and against a(n) */
        for (n = 1; n <= STMAX; n++) {
            const char *want = n <= NOEIS ? OEIS[n-1] : MORE[n-1-NOEIS]; cnt_t z, byclass = 0;
            setup(n, n);
            memset(&r, 0, sizeof r); r.threads = n % 2 && n < 9 ? 1 : threads; r.cut = 500; r.part_i = r.part_j = r.part_k = 1; CW = 1; run(&r); CW = 0; z = r.total;
            if (strcmp(u128str(z, buf), want)) { good = 0; printf("  -T count for n=%d: %s, expected %s  MISMATCH\n", n, buf, want); }
            if (n > 7) continue;
            for (w = 1; w <= n; w++) for (h = 1; h <= w; h++) {
                memset(&r, 0, sizeof r); r.threads = 1; r.part_k = 1; FW = w; FH = h; run(&r); FW = FH = 0;
                byclass += h < w ? 2 * r.total : r.total;
            }
            if (byclass != z) { good = 0; printf("  -T count for n=%d differs from 2 * (lower than wide) + (square)\n", n); }
        }
        printf("  transpose count (-T) = a(n) for n = 1..%d, = 2 * (w x h, h < w) + (w x w) for n <= 7: %s  (%.1fs)\n", STMAX, good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1, k, i; t0 = now();
        for (k = 2; k <= 7; k += 5) {
            cnt_t sum = 0;
            for (i = 1; i <= k; i++) { memset(&r, 0, sizeof r); setup(9, 9); r.threads = threads; r.cut = 300; r.part_i = r.part_j = i; r.part_k = k; run(&r); sum += r.total; }
            if (strcmp(u128str(sum, buf), MORE[1])) { good = 0; printf("  %d slices of n=9 add up to %s  MISMATCH\n", k, buf); }
        }
        { cnt_t sum = 0; static const int a[3] = { 1, 2, 6 }, b[3] = { 1, 5, 7 };
          for (i = 0; i < 3; i++) { memset(&r, 0, sizeof r); setup(9, 9); r.threads = threads; r.cut = 3000; r.part_i = a[i]; r.part_j = b[i]; r.part_k = 7; run(&r); sum += r.total; }
          if (strcmp(u128str(sum, buf), MORE[1])) { good = 0; printf("  slices 1/7 + 2-5/7 + 6-7/7 of n=9 add up to %s  MISMATCH\n", buf); } }
        printf("  slices of n = 9 add up (2, 7, and 1/7 + 2-5/7 + 6-7/7): %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   /* the same counts in the rings: modulo two primes and modulo 2^64 (a(10) is above 2^64) */
        static const uint64_t P[2] = { 2305843009213693951ull, 9223372036854775783ull }; int good = 1, k; cnt_t sum; t0 = now();
        for (k = 0; k < 3; k++) {
            if (k < 2) set_ring(RING_MOD, P[k]); else set_ring(RING_W64, 0);
            for (n = 1; n <= 10; n++) {
                const cnt_t want = ring_dec(n <= NOEIS ? OEIS[n-1] : MORE[n-1-NOEIS]);
                if (count_board(n, n, n % 2 ? threads : 1, 0) != want) { good = 0; printf("  ring %d: count for n=%d is not a(n) in the ring\n", k, n); }
                memset(&r, 0, sizeof r); r.threads = n % 2 ? 1 : threads; r.cut = 500; r.part_i = r.part_j = r.part_k = 1; CW = 1; run(&r); CW = 0;
                if (r.total != want) { good = 0; printf("  ring %d: -T count for n=%d is not a(n) in the ring\n", k, n); }
                if (n < 2 || n > 8) continue;
                memset(&r, 0, sizeof r); r.threads = threads;
                if (!symmetry(&r, &sum, 0, NULL) || sum != want) { good = 0; printf("  ring %d: transpose check for n=%d fails\n", k, n); }
            }
            if (k == 2 && ring_dec("18446744073709551617") != 1) good = 0;        /* 2^64 + 1 */
        }
        set_ring(RING_EXACT, 0);
        if (ring_dec("340282366920938463463374607431768211455") + 1 != 0 || atomic_load(&OVERFLOWED)) { good = 0; printf("  2^128 - 1 is not read exactly\n"); }
        printf("  counts modulo two primes and modulo 2^64 (-M, -W 64), n = 1..10: a(n), -T, and -S for n <= 8: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    printf(ok ? "selftest PASSED\n" : "selftest FAILED\n");
    return ok ? 0 : 1;
}

/* ------------------------------------------------------------------------- */

static void usage(void)
{
    fprintf(stderr,
        "usage: a401435 [options] n        a(n): tilings of the n X n square\n"
        "       a401435 [options] n m      the same for a board of n columns and m rows\n"
        "  -t T     threads (default: online CPUs)\n"
        "  -m GB    stop if the tables need more than this (default 8); the process takes about 1.6 times as much\n"
        "           (as much as the tables with MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000 on Linux)\n"
        "  -M P     count modulo P (2^32 < P < 2^63, e.g. the primes 2305843009213693951, 4611686018427387847,\n"
        "           9223372036854775783); 8 bytes per count in the tables instead of 16\n"
        "  -W B     count modulo 2^B, B = 64 or 128; -W 128 is the ordinary run carried on past 2^128\n"
        "           (a(15) and later terms need more than 128 bits: combine such runs with verify/crt.py)\n"
        "  -k K     at most 2^K shards per layer (default 16; each thread buffers 1 KB per shard)\n"
        "  -p i/k   only slice i of k of the work (run the k slices anywhere and add the results);\n"
        "           -p i-j/k does slices i to j in one go\n"
        "  -c K     slice the first layer that has at least K states (default 20000)\n"
        "  -v       progress and statistics on stderr\n"
        "  -s       selftest\n"
        "  -b       count by brute force from the definition instead (independent check)\n"
        "  -P       count with the plain transfer matrix instead (independent check; n <= 8 or so)\n"
        "  -S       transpose check: count by bottom-left rectangle, w x h must equal h x w, classes must add up to a(n);\n"
        "           keeps all layers in memory\n"
        "  -T       transpose check in one ordinary run: every tiling is counted twice, once or not at all, as its\n"
        "           bottom-left rectangle is lower than wide, square or taller than wide; the result must be a(n) again\n"
        "  -B ROW   count only the tilings whose bottom row is ROW = w1xh1,w2xh2,... (testing; with or without -b)\n"
        "  -F wxh   count only the tilings whose bottom-left rectangle is w x h (testing; 0 = any)\n");
    exit(2);
}

int main(int argc, char **argv)
{
    Run r; int opt, n, m, dotest = 0, dobrute = 0, dosym = 0, tw = 0; char buf[48], what[160], slice[48] = "", ring[48] = ""; struct rusage ru; const char *rowspec = NULL;
    memset(&r, 0, sizeof r);
    r.threads = (int)sysconf(_SC_NPROCESSORS_ONLN); r.cut = 20000; r.part_i = r.part_j = 1; r.part_k = 1;
    while ((opt = getopt(argc, argv, "t:m:c:p:vsbPSTB:F:M:W:k:")) != -1) {
        switch (opt) {
        case 't': r.threads = atoi(optarg); break;
        case 'm': MEMLIMIT = (int64_t)(atof(optarg) * 1e9); break;
        case 'c': r.cut = (uint64_t)atoll(optarg); break;
        case 'p':
            if (sscanf(optarg, "%d-%d/%d", &r.part_i, &r.part_j, &r.part_k) != 3) {
                if (sscanf(optarg, "%d/%d", &r.part_i, &r.part_k) != 2) usage();
                r.part_j = r.part_i;
            }
            if (r.part_i < 1 || r.part_j < r.part_i || r.part_j > r.part_k) usage();
            if (r.part_j > r.part_i) snprintf(slice, sizeof slice, " slices %d-%d/%d", r.part_i, r.part_j, r.part_k);
            else snprintf(slice, sizeof slice, " slice %d/%d", r.part_i, r.part_k);
            break;
        case 'v': VERBOSE = 1; break;
        case 's': dotest = 1; break;
        case 'b': dobrute = 1; break;
        case 'P': r.plain = 1; break;
        case 'S': dosym = 1; break;
        case 'T': CW = 1; break;
        case 'B': rowspec = optarg; break;
        case 'F': if (sscanf(optarg, "%dx%d", &FW, &FH) != 2 || FW < 0 || FH < 0 || FW + FH == 0) usage(); break;
        case 'M': {
            const unsigned long long p = strtoull(optarg, NULL, 10);
            if (p <= (1ull << 32) || p >= (1ull << 63) || !(p & 1)) die("-M: the modulus must be odd, above 2^32 and below 2^63");
            set_ring(RING_MOD, p); snprintf(ring, sizeof ring, " mod %llu", p);
            break;
        }
        case 'W':
            if (atoi(optarg) == 64) { set_ring(RING_W64, 0); snprintf(ring, sizeof ring, " mod 2^64"); }
            else if (atoi(optarg) == 128) { set_ring(RING_W128, 0); snprintf(ring, sizeof ring, " mod 2^128"); }
            else die("-W: 64 or 128");
            break;
        case 'k': { const int k = atoi(optarg); if (k < 14 || k > 20) die("-k: 14 to 20"); SHARDCAP = 1u << k; break; }
        default: usage();
        }
    }
    if (r.threads < 1) r.threads = 1;
    tables();
    if (dotest) { if (RING != RING_EXACT) die("-s: without -M and -W"); return selftest(r.threads); }
    if (RING != RING_EXACT && (dobrute || r.plain)) die("-M, -W: not with -b or -P");
    if (optind >= argc) usage();
    n = atoi(argv[optind]); m = optind + 1 < argc ? atoi(argv[optind + 1]) : n;
    if (n < 1 || n > MAXN - 2 || m < 1 || m > MAXN - 2) die("board size out of range");
    setup(n, m);
    if (n == m) snprintf(what, sizeof what, "a(%d)", n);
    else snprintf(what, sizeof what, "T(%d,%d)", n, m);
    if (rowspec) {
        const char *q = rowspec; int w, h, used;
        while (*q) {
            if (NB >= MAXN || sscanf(q, "%dx%d%n", &w, &h, &used) != 2 || w < 1 || h < 1 || h > m) die("bad -B row");
            if (NB && w > BRW[NB-1]) die("-B row: widths must not increase from left to right");
            BRW[NB] = w; BRH[NB] = h; NB++; tw += w; q += used;
            if (*q == ',') q++;
        }
        if (tw != n) die("-B row: the widths must add up to n");
        snprintf(what, sizeof what, "tilings of %d X %d with bottom row %.60s", n, m, rowspec);
    }
    if (FW || FH) {
        if (FW > n || FH > m || rowspec || dobrute || dosym || r.plain) die("-F: w and h must fit the board; not with -B, -b, -S or -P");
        if (FW && FH) snprintf(what, sizeof what, "tilings of %d X %d with bottom-left rectangle %d x %d", n, m, FW, FH);
        else if (FW) snprintf(what, sizeof what, "tilings of %d X %d with bottom-left rectangle of width %d", n, m, FW);
        else snprintf(what, sizeof what, "tilings of %d X %d with bottom-left rectangle of height %d", n, m, FH);
    }
    if (CW) {
        if (n != m || rowspec || dobrute || dosym || r.plain || FW || FH) die("-T needs a square board; not with -B, -b, -F, -P or -S");
        snprintf(what, sizeof what, "a(%d) by the transpose count (-T)", n);
    }
    if (dosym) {
        cnt_t sum; int ok; double secs;
        if (rowspec || dobrute || r.plain) die("-S: not with -B, -b or -P");
        ok = symmetry(&r, &sum, VERBOSE, &secs);
        printf("a(%d)%s = %s   (sum over the %d bottom-left rectangles; w x h and h x w counts %s; %.1fs, tables %.2f GB)\n",
               n, ring, u128str(sum, buf), n * n, ok ? "agree, layers consistent" : "DISAGREE", secs, 1e-9 * (double)atomic_load(&MEMPEAK));
        if (RING == RING_W128) printf(atomic_load(&OVERFLOWED) ? "  counts passed 2^128: this is the residue only\n" : "  no count passed 2^128: this is the number itself\n");
        return ok ? 0 : 1;
    }
    if (dobrute) {
        const double t0 = now(); const u128 b = bf_run(r.threads);
        printf("%s = %s   (brute force, %.1fs, %d threads)\n", what, u128str(b, buf), now() - t0, r.threads);
        return 0;
    }
    run(&r);
    getrusage(RUSAGE_SELF, &ru);
    printf("%s%s%s = %s\n", what, slice, ring, u128str(r.total, buf));
    if (RING == RING_W128) printf(atomic_load(&OVERFLOWED) ? "  counts passed 2^128: this is the residue only\n" : "  no count passed 2^128: this is the number itself\n");
    if (RING != RING_EXACT) {                               /* a known term: compare in the ring */
        if (n == m && n <= NOEIS + NMORE && r.part_k == 1 && !NB && !FW && !FH) {
            const char *known = n <= NOEIS ? OEIS[n-1] : MORE[n-1-NOEIS];
            printf("  a(%d) = %s is known, and this is %s\n", n, known, r.total == ring_dec(known) ? "its residue (matches)" : "NOT its residue: MISMATCH");
        }
    }
    else if (n == m && n <= NOEIS && r.part_k == 1 && !NB && !FW && !FH) printf("  OEIS: %s  %s\n", OEIS[n-1], strcmp(buf, OEIS[n-1]) ? "MISMATCH" : "(matches)");
    else if (n == m && n <= NOEIS + NMORE && r.part_k == 1 && !NB && !FW && !FH)
        printf("  value found before (see README.md): %s  %s\n", MORE[n-1-NOEIS], strcmp(buf, MORE[n-1-NOEIS]) ? "MISMATCH" : "(matches)");
    if (CW) printf("  every tiling counted 0, 1 or 2 times: bottom-left rectangle taller than wide, square, lower than wide;\n"
                   "  this is a(%d) again exactly if the first and the last kind are equally many, as transposing says\n", n);
    printf("  %s, time %.1fs, %d threads\n", r.plain ? "plain transfer matrix" : "transfer matrix", r.secs, r.threads);
    printf("  states %llu (largest layer %llu), rows placed on them %llu, tables peaked at %.2f GB\n",
           (unsigned long long)r.states, (unsigned long long)r.maxlayer, (unsigned long long)r.emits, 1e-9 * (double)r.peak);
    if (r.part_k > 1) printf("  sliced a layer of %llu states with %d rows left\n", (unsigned long long)r.ncut, r.rcut);
#ifdef __APPLE__
    printf("  peak memory of the process %.2f GB\n", (double)ru.ru_maxrss / 1e9);
#else
    printf("  peak memory of the process %.2f GB\n", (double)ru.ru_maxrss / 1e6);
#endif
    return 0;
}
