/*
 * a402657.c  --  OEIS A402657
 *
 *   a(n) = number of ways to tile an n X n square with rectangles of integer
 *          side lengths so that both the widths and the heights weakly decrease
 *          from left to right along every row and from bottom to top along
 *          every column.
 *
 *   Known (S. Manyama, Nov 2026): 1, 6, 30, 294, 2263, 31579, 333719, 5560499,
 *                                 79559303, 1481486670, 25328894911   (n = 1..11)
 *
 * ---------------------------------------------------------------------------
 * THE CONDITION, SIMPLIFIED
 *
 * Give every cell the width W and height H of the rectangle that covers it.
 * The condition says W and H are both weakly decreasing in x and in y.  That is
 * equivalent to a statement about each rectangle B and just two neighbours:
 *
 *     L(B) = rectangle covering the cell left of B's TOP-LEFT cell
 *     D(B) = rectangle covering the cell below B's BOTTOM-RIGHT cell
 *
 *     the tiling is valid  <=>  for every B:  L(B) and D(B) (when they exist)
 *                               are at least as wide and at least as tall as B.
 *
 * (All other left neighbours of B are reached from L(B) by D-steps and all other
 * lower neighbours from D(B) by L-steps, so they dominate B as well.)
 *
 * ---------------------------------------------------------------------------
 * THE COUNT: a row-by-row transfer matrix with "lazy" heights
 *
 * Sweep a horizontal cut upward.  A rectangle crossing the cut is "open": its
 * top is not decided yet.  The state below a cut with R rows still above it is
 * the list of blocks of the row just below the cut, left to right:
 *
 *     closed block  (w, c)            its rectangle ended at the cut; c is the
 *                                     cap on the height of whatever starts on it
 *     open block    (w, s, lo, hi, d) s = rows used so far; it will extend by
 *                                     e more rows with lo <= e <= hi; d is the
 *                                     difference s_left - s when the left
 *                                     neighbour is open too (final heights must
 *                                     satisfy s_left + e_left >= s + e)
 *
 * Going up one row: open blocks continue, runs of closed blocks are re-covered
 * by new blocks (widths weakly decreasing along the row, each new block no
 * wider than the closed block under its right end, no taller than that block's
 * cap), and every block of the new row either closes there or stays open.  The
 * L-condition on heights is applied in the row where the right-hand block
 * closes: its left neighbour either closes in the same row (compare heights) or
 * stays open (raise that neighbour's lower bound).
 *
 * States are put in a canonical form (canon()) that removes everything the
 * future cannot see: bounds are tightened by constraint propagation including
 * "there are only R rows left" look-ahead, and counters that can no longer
 * matter are clamped.  Dead states (no completion possible) are dropped as soon
 * as the propagation detects them.  Every rule in canon() is either a necessary
 * condition or an exact equivalence, so the count is exact; "-r 0" switches all
 * optional rules off and the selftest checks both ways give the same numbers.
 *
 * ---------------------------------------------------------------------------
 * HOW THE COUNT IS ORGANISED
 *
 * Write R for the number of rows still above the cut.  The states with a given
 * R form a "layer"; ways(S) is the number of partial tilings that lead to the
 * state S and completions(S) the number of ways to finish from it, so that for
 * every R
 *
 *       a(n) = sum over the layer of ways(S) * completions(S).
 *
 *   phase 1    one thread, breadth first from the empty board, until a layer
 *              has at least CUT states (-c).  That "cut layer" is sorted; a
 *              slice "-p i/k" is a contiguous piece of it, and the results of
 *              the k slices add up to a(n), so slices can go to other machines.
 *              "-p i-j/k" does slices i to j as one piece: states reached from
 *              two slices are handled once per run, so one run over a range
 *              costs less than the same slices run one by one.
 *
 *   streaming  the default engine carries ways() forward one row at a time, in
 *   engine     tables that are split by key range and consumed in key order.
 *              When memory (-m) runs short while a layer is being built, the
 *              part built so far is carried through to the end by itself and
 *              building then resumes with an empty table: states reached from
 *              two such batches are handled twice, which costs time but not
 *              correctness.  At 4 rows left (-M) the sweep stops; the remaining
 *              layers are small, and completions() of every state reached is
 *              taken from the depth-first code with a cache big enough for them.
 *              For machines with many cores: the threads read neighbouring key
 *              ranges and therefore write to the same few key ranges, so a
 *              thread never waits for a busy table (it puts the update aside
 *              and retries later), the sampling that picks the key ranges is
 *              shared out too, and cache lookups take no lock.
 *
 *   depth-     "-D": completions() of every state of the cut layer by memoised
 *   first      depth-first search; the cache of -m GB drops old entries when it
 *   engine     is full and recomputes them when needed.  Slower when memory is
 *              short, but it shares nothing with the streaming tables except
 *              the transition code, so the two engines check each other.
 *
 * Checks that do not depend on the transition code at all:
 *   -b         brute force straight from the definition (threads; n <= 10 or so)
 *   -B ROW     fix the bottom row; works for both the transfer matrix and the
 *              brute force, so the two can be compared far beyond n = 10
 *   -S         transposing a tiling gives a tiling, so the number of tilings
 *              whose bottom-left rectangle is w x h must equal the number for
 *              h x w.  The transfer matrix treats widths and heights completely
 *              differently, so this would catch almost any mistake in it.
 *   -T         the same idea in 2n runs that need no more memory than a normal
 *              one: for every k there are as many tilings whose bottom-left
 *              rectangle has width k as tilings where it has height k, and
 *              either family adds up to a(n).  The two runs for one k share
 *              nothing (width k: no rectangle is wider than k; height k: none
 *              is taller than k).
 *
 * THE MIRROR SYMMETRY AS A SHORTCUT (-W)
 *
 * Write T(w,h) for the number of tilings whose bottom-left rectangle is w x h.
 * No rectangle of such a tiling is wider than w or taller than h, and
 * T(w,h) = T(h,w), so
 *
 *       a(n) = 2 * sum over w > h of T(w,h)  +  sum over k of T(k,k).
 *
 * For a sweep by rows the "wide" classes (w >= h) are the cheap ones, because
 * rectangles that are not tall cross few cuts: at n = 14 all of them together
 * take 0.28 times the work of one unrestricted count and 2% of its memory (at
 * n = 16: 0.13 times), while the "tall" classes (w < h) take about twice the
 * work of an unrestricted count.  So -W gives a(n) several times faster, and
 * the tall classes turn into the check: every T(w,h) with w < h, counted by
 * itself, must equal the T(h,w) that was used (-WW counts both and compares).
 * Each class is an ordinary run with "-F wxh", so the classes can be shared
 * out to any number of machines and added up afterwards.
 *
 * Build:   cc -O3 -o a402657 a402657.c -lpthread -lm        (or: make)
 *          add -DPROFILE on x86-64 to have -v report the time spent in the shared tables
 * Usage:   ./a402657 [-t threads] [-m GB] [-p i/k] [-v] n      see usage() for the rest
 *          ./a402657 -s                                        selftest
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
#include <math.h>
#include <sys/resource.h>

typedef unsigned __int128 u128;

#define MAXN 32                 /* largest board the data layout supports */
#define INFV 1000

/* ------------------------------------------------------------------------- */
/* globals fixed for one run                                                 */

static int N;                   /* board size */
static unsigned RULES = 0xff;   /* optional canonicalisation rules (bit mask) */
static int WIDEKEY = 0;         /* roomy key fields; needed when rules are off */
static int BW[MAXN + 2];        /* BW[p] = bits for (width-1) after a block of width p */
static int BRT[MAXN + 2];       /* bits for a value 0..R-1 */
static int BDT[MAXN + 2];       /* bits for d + (R-1), 0..2R-2 */
static int CW = 8;              /* bytes per cached count: 8 or 16 */
static u128 START = 1;          /* number of ways to reach the empty board; -X sets 2^k to test the 128-bit counts (result = 2^k * a(n)) */
static int VERBOSE = 0;

static const char *OEIS[] = { "1", "6", "30", "294", "2263", "31579", "333719", "5560499",
                              "79559303", "1481486670", "25328894911" };
#define NOEIS 11

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

static void die(const char *msg) { fprintf(stderr, "a402657: %s\n", msg); exit(1); }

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

/* ------------------------------------------------------------------------- */
/* states                                                                    */

typedef struct {
    int m;                      /* number of blocks in the row */
    uint8_t w[MAXN];            /* width */
    uint8_t open[MAXN];         /* 1 = crosses the cut */
    uint8_t s[MAXN];            /* open: rows used so far (clamped); closed: cap c */
    uint8_t lo[MAXN], hi[MAXN]; /* open: bounds on the number of further rows */
    int8_t d[MAXN];             /* open with open left neighbour: s_left - s (clamped) */
} State;

/* Bit-packed key, fields most significant first so that memcmp order is the
 * left-to-right order of the blocks (states that agree on their left part sort
 * together; that locality is what makes the cache effective). */
#define PUTBITS(val, nbits) do { acc = (acc << (nbits)) | (uint64_t)(val); nb += (nbits); \
        while (nb >= 8) { out[len++] = (uint8_t)(acc >> (nb - 8)); nb -= 8; } \
        acc &= (((uint64_t)1 << nb) - 1); } while (0)

static int encode(const State *st, int R, uint8_t *out)
{
    uint64_t acc = 0; int nb = 0, len = 0, i, wprev = N;
    const int bR = WIDEKEY ? 6 : BRT[R], bD = WIDEKEY ? 8 : BDT[R], dofs = WIDEKEY ? 128 : R - 1;
    for (i = 0; i < st->m; i++) {
        PUTBITS(st->w[i] - 1, BW[wprev]); wprev = st->w[i];
        PUTBITS(st->open[i], 1);
        PUTBITS(st->s[i] - 1, bR);
        if (st->open[i]) {
            PUTBITS(st->lo[i] - 1, bR);
            PUTBITS(st->hi[i] - st->lo[i], bR);
            if (i > 0 && st->open[i-1]) PUTBITS(st->d[i] + dofs, bD);
        }
    }
    if (nb) out[len++] = (uint8_t)(acc << (8 - nb));
    return len;
}

#define GETBITS(var, nbits) do { while (nb < (nbits)) { acc = (acc << 8) | *in++; nb += 8; } \
        (var) = (int)((acc >> (nb - (nbits))) & (((uint64_t)1 << (nbits)) - 1)); nb -= (nbits); \
        acc &= (((uint64_t)1 << nb) - 1); } while (0)

static void decode(const uint8_t *in, int R, State *st)
{
    uint64_t acc = 0; int nb = 0, i = 0, wprev = N, tot = 0, v;
    const int bR = WIDEKEY ? 6 : BRT[R], bD = WIDEKEY ? 8 : BDT[R], dofs = WIDEKEY ? 128 : R - 1;
    while (tot < N) {
        GETBITS(v, BW[wprev]); st->w[i] = (uint8_t)(v + 1); wprev = v + 1; tot += v + 1;
        GETBITS(v, 1); st->open[i] = (uint8_t)v;
        GETBITS(v, bR); st->s[i] = (uint8_t)(v + 1);
        st->lo[i] = st->hi[i] = 0; st->d[i] = 0;
        if (st->open[i]) {
            GETBITS(v, bR); st->lo[i] = (uint8_t)(v + 1);
            GETBITS(v, bR); st->hi[i] = (uint8_t)(st->lo[i] + v);
            if (i > 0 && st->open[i-1]) { GETBITS(v, bD); st->d[i] = (int8_t)(v - dofs); }
        }
        i++;
    }
    st->m = i;
}

static inline uint64_t hashkey(const uint8_t *k, int len, int R)
{
    uint64_t h = 0x9E3779B97F4A7C15ull * (uint64_t)(len + 64 * R + 1), v;
    while (len >= 8) { memcpy(&v, k, 8); h = (h ^ v) * 0xff51afd7ed558ccdull; h ^= h >> 29; k += 8; len -= 8; }
    if (len) { v = 0; memcpy(&v, k, (size_t)len); h = (h ^ v) * 0xc4ceb9fe1a85ec53ull; h ^= h >> 31; }
    h *= 0x9E3779B97F4A7C15ull; h ^= h >> 32;
    return h;
}

/* ------------------------------------------------------------------------- */
/* canonical form                                                            */

/* phi(s,e,R): an open block with s rows so far extends e more rows.  A NEW
 * block starting in the next row immediately to its right can be at most this
 * tall: either it fits beside the open block (height <= e), or it outlasts it,
 * and then the block that starts on top of the open block must be at least as
 * tall as the new one, must fit in the R-e rows that are left, and is capped by
 * the open block's final height s+e. */
static inline int phi(int s, int e, int R)
{
    int a = R - e, b = s + e;
    if (b < a) a = b;
    return e > a ? e : a;
}

/* psi(eA,d,sB,R): open blocks A (left) and B (right) are adjacent, d = sA - sB.
 * If A extends eA rows, B can extend at most this many: final heights need
 * eB <= eA + d; and if B outlasts A, the block that starts on top of A must be
 * at least as tall as B's final height sB+eB and fit in R-eA rows. */
static inline int psi(int eA, int d, int sB, int R)
{
    int a = R - sB - eA, b = eA + d;
    if (a < eA) a = eA;
    return b < a ? b : a;
}

/* Canonicalise the state below a cut with R rows above it.
 * Returns 0 if the state provably has no completion.
 *
 * rule bits (all on by default; "-r 0" leaves only the range clamps that are
 * needed for the state to make sense):
 *    1  cap of a closed block <= ceiling coming from the left
 *    2  open block right of a closed block: its left neighbour will be a new
 *       block, which must reach its final height:  hi <= cap - s
 *    4  floors: everything left of an open block is at least as tall as it
 *    8  d clamped to the largest value at which it still constrains anything
 *   16  s clamped once it is too large to matter
 *   32  psi look-ahead between adjacent open blocks
 *   64  phi look-ahead between an open block and the new blocks right of it
 *  128  sharper, role-based clamp for s
 */
static int canon(State *b, int R)
{
    const int m = b->m; const unsigned rules = RULES;
    int i, e, changed;

    if (R == 0) {                                        /* top edge of the board: nothing may stick out */
        for (i = 0; i < m; i++) if (b->open[i]) return 0;
        return 1;
    }
    for (i = 0; i < m; i++) {
        if (!b->open[i]) { if (b->s[i] > R) b->s[i] = (uint8_t)R; b->lo[i] = b->hi[i] = 0; b->d[i] = 0; }
        else {
            if (b->hi[i] > R) b->hi[i] = (uint8_t)R;
            if (b->lo[i] < 1) b->lo[i] = 1;
            if (b->lo[i] > b->hi[i]) return 0;
            if (!(i > 0 && b->open[i-1])) b->d[i] = 0;
        }
    }
    if (!rules) return 1;

    do {
        changed = 0;

        /* ceilings, left to right.  Cv = tallest new block possible at this point of the next row */
        int Cv = INFV;
        for (i = 0; i < m; i++) {
            if (!b->open[i]) {
                int c = b->s[i];
                if ((rules & 1) && c > Cv) c = Cv;
                if (c < 1) return 0;
                if (c != b->s[i]) { b->s[i] = (uint8_t)c; changed = 1; }
                Cv = c;
            } else {
                int h = b->hi[i];
                if (i > 0 && b->open[i-1]) {
                    int mx = 0;
                    if (rules & 32) { for (e = b->lo[i-1]; e <= b->hi[i-1]; e++) { int v = psi(e, b->d[i], b->s[i], R); if (v > mx) mx = v; } }
                    else mx = b->hi[i-1] + b->d[i];
                    if (h > mx) h = mx;
                } else if (i > 0 && (rules & 2)) {
                    int v = (int)b->s[i-1] - (int)b->s[i];
                    if (h > v) h = v;
                }
                if (h < b->lo[i]) return 0;
                if (h != b->hi[i]) { b->hi[i] = (uint8_t)h; changed = 1; }
                if (rules & 64) { int mx = 0; for (e = b->lo[i]; e <= b->hi[i]; e++) { int v = phi(b->s[i], e, R); if (v > mx) mx = v; } Cv = mx; }
                else Cv = b->s[i] + b->hi[i];
            }
        }

        /* floors, right to left.  F = least final height of the nearest open block on the right */
        int F = 0;
        for (i = m - 1; i >= 0; i--) {
            if (!b->open[i]) { if ((rules & 4) && b->s[i] < F) return 0; }
            else {
                int l = b->lo[i], h = b->hi[i];
                if (i + 1 < m && b->open[i+1]) {
                    if (rules & 32) {
                        while (l <= h && psi(l, b->d[i+1], b->s[i+1], R) < b->lo[i+1]) l++;
                        while (h >= l && psi(h, b->d[i+1], b->s[i+1], R) < b->lo[i+1]) h--;
                    } else { int v = (int)b->lo[i+1] - b->d[i+1]; if (l < v) l = v; }
                } else if ((rules & 4) && F > 0) {
                    if (rules & 64) {
                        while (l <= h && phi(b->s[i], l, R) < F) l++;
                        while (h >= l && phi(b->s[i], h, R) < F) h--;
                    } else { int v = F - (int)b->s[i]; if (l < v) l = v; }
                }
                if (l > h) return 0;
                if (l != b->lo[i] || h != b->hi[i]) { b->lo[i] = (uint8_t)l; b->hi[i] = (uint8_t)h; changed = 1; }
                F = b->s[i] + l;
            }
        }

        /* clamps: forget what can no longer influence anything */
        for (i = 0; i < m; i++) if (b->open[i]) {
            const int lopen = (i > 0 && b->open[i-1]);
            if (lopen && (rules & 8)) {
                int v = (int)b->hi[i] - (int)b->lo[i-1];          /* at or above this, d never binds */
                if (b->d[i] > v) { b->d[i] = (int8_t)v; changed = 1; }
            }
            if (rules & 16) {
                int T;
                if (rules & 128) {
                    /* s matters (a) as the cap s+e for what is built on top once the block closes,
                     * which is vacuous as soon as s >= R - 2*lo, and (b) through "a NEW left
                     * neighbour must reach height s+e", which is impossible once s > t1. */
                    const int r2 = R - 2 * (int)b->lo[i];
                    if (i == 0) T = r2;
                    else if (!lopen) T = R + 1 - (int)b->lo[i];
                    else {
                        const int la = b->lo[i-1], lb = b->lo[i];
                        int t1 = 0;
                        if (b->hi[i] >= la + 1) t1 = R - la - (lb > la + 1 ? lb : la + 1);
                        T = t1 + 1 > r2 ? t1 + 1 : r2;
                    }
                    if (T < 1) T = 1;
                } else T = R + 1 - (int)b->lo[i];
                if (b->s[i] > T) { b->s[i] = (uint8_t)T; changed = 1; }
            }
        }
    } while (changed);
    return 1;
}

/* ------------------------------------------------------------------------- */
/* phase-1 table: exact map  state -> number of ways (private to one thread)  */

typedef struct {
    uint8_t *buf; size_t used, cap;         /* records: [len][key][16-byte count] */
    uint32_t *off; uint8_t *tag;            /* open addressing, off = record offset + 1 */
    size_t nslot, nrec;
} Table;

static void table_init(Table *t)
{
    t->cap = 1 << 16; t->buf = malloc(t->cap); t->used = 0;
    t->nslot = 1 << 12; t->off = calloc(t->nslot, 4); t->tag = malloc(t->nslot); t->nrec = 0;
    if (!t->buf || !t->off || !t->tag) die("out of memory");
}
static void table_free(Table *t) { free(t->buf); free(t->off); free(t->tag); memset(t, 0, sizeof *t); }

static void table_grow(Table *t)
{
    size_t pos = 0, mask;
    free(t->off); free(t->tag);
    t->nslot *= 2; mask = t->nslot - 1;
    t->off = calloc(t->nslot, 4); t->tag = malloc(t->nslot);
    if (!t->off || !t->tag) die("out of memory");
    while (pos < t->used) {
        const uint8_t *r = t->buf + pos; int len = r[0];
        uint64_t h = hashkey(r + 1, len, 0); size_t idx = (size_t)h & mask;
        while (t->off[idx]) idx = (idx + 1) & mask;
        t->off[idx] = (uint32_t)(pos + 1); t->tag[idx] = (uint8_t)(h >> 56);
        pos += (size_t)(1 + len + 16);
    }
}

static void table_add(Table *t, const uint8_t *key, int len, u128 cnt)
{
    uint64_t h; size_t idx, mask; uint32_t o; uint8_t tg; u128 old; uint8_t *r;
    if ((t->nrec + 1) * 10 > t->nslot * 7) table_grow(t);
    h = hashkey(key, len, 0); mask = t->nslot - 1; idx = (size_t)h & mask; tg = (uint8_t)(h >> 56);
    while ((o = t->off[idx]) != 0) {
        if (t->tag[idx] == tg) {
            r = t->buf + o - 1;
            if (r[0] == len && !memcmp(r + 1, key, (size_t)len)) {
                memcpy(&old, r + 1 + len, 16); old += cnt; memcpy(r + 1 + len, &old, 16);
                return;
            }
        }
        idx = (idx + 1) & mask;
    }
    if (t->used + (size_t)len + 17 > t->cap) {
        t->cap *= 2; t->buf = realloc(t->buf, t->cap);
        if (!t->buf) die("out of memory");
        if (t->cap > 0xfff00000ull) die("phase-1 layer too large; use a smaller -c");
    }
    r = t->buf + t->used; r[0] = (uint8_t)len; memcpy(r + 1, key, (size_t)len); memcpy(r + 1 + len, &cnt, 16);
    t->off[idx] = (uint32_t)(t->used + 1); t->tag[idx] = tg;
    t->used += (size_t)len + 17; t->nrec++;
}

/* ------------------------------------------------------------------------- */
/* spin locks                                                                */

static inline void cpu_relax(void)
{
#if defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#elif defined(__aarch64__)
    __asm__ __volatile__("yield");
#endif
}

/* spin locks; a waiting thread only reads the flag until it looks free */
static inline int lk_try(_Atomic unsigned char *f) { return !atomic_exchange_explicit(f, 1, memory_order_acquire); }
static inline void lk_lock(_Atomic unsigned char *f)
{
    int spins = 0;
    while (atomic_exchange_explicit(f, 1, memory_order_acquire))
        do { cpu_relax(); if (++spins > 200) { sched_yield(); spins = 0; } } while (atomic_load_explicit(f, memory_order_relaxed));
}
static inline void lk_unlock(_Atomic unsigned char *f) { atomic_store_explicit(f, 0, memory_order_release); }

/* ------------------------------------------------------------------------- */
/* phase-2 cache: (rows left, state) -> number of completions.  Shared by all */
/* threads, split into shards with a spin lock each.  Each shard keeps two    */
/* generations; when the current one fills up the older one is dropped, and   */
/* an entry found in the older one is copied forward (so entries that are     */
/* still being used survive).  Keys are compared in full: the cache is exact, */
/* losing an entry only costs the time to compute it again.                   */
/*                                                                           */
/* Lookups vastly outnumber insertions, and a lock taken for every lookup     */
/* makes the shard's cache line travel between all the cores.  So a lookup    */
/* in the current generation takes no lock and writes nothing: an insertion   */
/* completes the record before it publishes the slot and never changes a      */
/* record afterwards, and a switch of generations - the only thing that       */
/* overwrites records - changes the shard's sequence number, which the reader */
/* checks before it believes what it read (a seqlock around the switch only). */

#define OFFBITS 21                      /* a slot is (11-bit tag << 21) | (record offset + 1) */

typedef struct {
    /* read by every lookup, written only when the generations are switched */
    _Atomic uint32_t seq;               /* odd while they are being switched */
    _Atomic int cur;
    _Atomic int rotated;                /* the older generation is not empty */
    uint8_t *buf[2];                    /* records: [len][rows left][key][count] */
    _Atomic uint32_t *slot[2];          /* open addressing; 0 = empty */
    char pad0[16];
    /* written by every insertion */
    _Atomic unsigned char lk;
    uint32_t used[2], nrec[2];
    char pad1[44];
} Shard;
typedef char shard_is_two_cache_lines[sizeof(Shard) == 128 ? 1 : -1];

static Shard *SH; static void *SHRAW; static uint32_t NSHARD, ACAP, NSLOT, NRECMAX;
static _Atomic uint64_t ROTATIONS, CACHED, CACHEDBYTES;

/* bytes: total memory to use; avgrec: expected bytes per record */
static void cache_alloc(double bytes, double avgrec)
{
    uint32_t i; int g; double per, n;
    NSLOT = 65536;
    for (;;) {
        NRECMAX = (uint32_t)(NSLOT * 0.8);
        per = NRECMAX * avgrec * 1.03 + 256;
        if (per > (double)((1u << OFFBITS) - 2)) { NSLOT >>= 1; continue; }
        ACAP = (uint32_t)per;
        n = bytes / (2.0 * ((double)ACAP + 4.0 * NSLOT) + sizeof(Shard));
        if (n >= 512.0 || NSLOT <= 256) break;          /* many shards: threads rarely wait for each other */
        NSLOT >>= 1;
    }
    NSHARD = n < 1.0 ? 1 : (n > 4.0e9 ? 4000000000u : (uint32_t)n);
    SHRAW = calloc((size_t)NSHARD + 1, sizeof(Shard));
    if (!SHRAW) die("out of memory (cache)");
    SH = (Shard *)(((uintptr_t)SHRAW + 63) & ~(uintptr_t)63);
    for (i = 0; i < NSHARD; i++)
        for (g = 0; g < 2; g++) {
            SH[i].buf[g] = malloc((size_t)ACAP + 512);  /* a lookup racing with a switch may read up to a record's length past any offset */
            SH[i].slot[g] = calloc(NSLOT, 4);
            if (!SH[i].buf[g] || !SH[i].slot[g]) die("out of memory (cache)");
        }
    atomic_store(&ROTATIONS, 0); atomic_store(&CACHED, 0); atomic_store(&CACHEDBYTES, 0);
}

static void cache_free(void)
{
    uint32_t i; int g;
    if (!SH) return;
    for (i = 0; i < NSHARD; i++) for (g = 0; g < 2; g++) { free(SH[i].buf[g]); free(SH[i].slot[g]); }
    free(SHRAW); SH = NULL; SHRAW = NULL;
}

static inline Shard *shard_of(uint64_t h) { return &SH[(uint32_t)(((h >> 32) * (uint64_t)NSHARD) >> 32)]; }
static inline uint32_t tag_of(uint64_t h) { return (uint32_t)(h >> 16) & 0x7ff; }

/* the caller holds the shard's lock */
static void shard_insert(Shard *s, uint64_t h, const uint8_t *key, int len, int R, u128 v)
{
    const uint32_t rl = (uint32_t)(2 + len + CW), mask = NSLOT - 1;
    int g = s->cur; uint32_t idx; uint8_t *r;
    if (s->used[g] + rl > ACAP || s->nrec[g] >= NRECMAX) {      /* current generation full: drop the old one */
        atomic_fetch_add_explicit(&CACHED, s->nrec[g], memory_order_relaxed);
        atomic_fetch_add_explicit(&CACHEDBYTES, s->used[g], memory_order_relaxed);
        g = 1 - g;
        atomic_fetch_add(&s->seq, 1);                           /* odd: lookups without the lock must not trust what they see */
        atomic_thread_fence(memory_order_seq_cst);
        memset((void *)s->slot[g], 0, (size_t)NSLOT * 4); s->used[g] = 0; s->nrec[g] = 0; s->cur = g; s->rotated = 1;
        atomic_fetch_add(&s->seq, 1);
        atomic_fetch_add_explicit(&ROTATIONS, 1, memory_order_relaxed);
    }
    r = s->buf[g] + s->used[g];
    r[0] = (uint8_t)len; r[1] = (uint8_t)R; memcpy(r + 2, key, (size_t)len);
    if (CW == 8) { uint64_t x = (uint64_t)v; memcpy(r + 2 + len, &x, 8); } else memcpy(r + 2 + len, &v, 16);
    idx = (uint32_t)h & mask;
    while (atomic_load_explicit(&s->slot[g][idx], memory_order_relaxed)) idx = (idx + 1) & mask;
    atomic_store_explicit(&s->slot[g][idx], (tag_of(h) << OFFBITS) | (s->used[g] + 1), memory_order_release);     /* the record is complete */
    s->used[g] += rl; s->nrec[g]++;
}

static int cache_get(uint64_t h, const uint8_t *key, int len, int R, u128 *val)
{
    Shard *s = shard_of(h);
    const uint32_t mask = NSLOT - 1, tg = tag_of(h);
    int pass;
    /* without the lock: the current generation only */
    {
        const uint32_t seq0 = atomic_load_explicit(&s->seq, memory_order_acquire);
        if (!(seq0 & 1)) {
            const int g = atomic_load_explicit(&s->cur, memory_order_relaxed), rot = atomic_load_explicit(&s->rotated, memory_order_relaxed);
            const _Atomic uint32_t *sl = s->slot[g]; const uint8_t *bf = s->buf[g];
            uint32_t idx = (uint32_t)h & mask, o; int found = 0; u128 v = 0;
            while ((o = atomic_load_explicit(&sl[idx], memory_order_acquire)) != 0) {
                if ((o >> OFFBITS) == tg) {
                    const uint8_t *r = bf + (o & ((1u << OFFBITS) - 1)) - 1;
                    if (r[0] == len && r[1] == R && !memcmp(r + 2, key, (size_t)len)) {
                        if (CW == 8) { uint64_t x; memcpy(&x, r + 2 + len, 8); v = x; } else memcpy(&v, r + 2 + len, 16);
                        found = 1; break;
                    }
                }
                idx = (idx + 1) & mask;
            }
            atomic_thread_fence(memory_order_acquire);
            if (atomic_load_explicit(&s->seq, memory_order_acquire) == seq0) {      /* no switch meanwhile: what was read is real */
                if (found) { *val = v; return 1; }
                if (!rot) return 0;                                               /* and there is no older generation */
            }
        }
    }
    lk_lock(&s->lk);
    for (pass = 0; pass < 2; pass++) {
        const int g = pass ? 1 - s->cur : s->cur;
        uint32_t idx = (uint32_t)h & mask, o;
        if (!s->nrec[g]) continue;
        while ((o = atomic_load_explicit(&s->slot[g][idx], memory_order_relaxed)) != 0) {
            if ((o >> OFFBITS) == tg) {
                const uint8_t *r = s->buf[g] + (o & ((1u << OFFBITS) - 1)) - 1;
                if (r[0] == len && r[1] == R && !memcmp(r + 2, key, (size_t)len)) {
                    if (CW == 8) { uint64_t x; memcpy(&x, r + 2 + len, 8); *val = x; } else memcpy(val, r + 2 + len, 16);
                    if (pass) shard_insert(s, h, key, len, R, *val);      /* keep it alive */
                    lk_unlock(&s->lk);
                    return 1;
                }
            }
            idx = (idx + 1) & mask;
        }
    }
    lk_unlock(&s->lk);
    return 0;
}

static void cache_put(uint64_t h, const uint8_t *key, int len, int R, u128 v)
{
    Shard *s = shard_of(h);
    const uint32_t mask = NSLOT - 1, tg = tag_of(h);
    uint32_t idx = (uint32_t)h & mask, o; int g;
    if (CW == 8 && (v >> 64)) die("a count exceeded 64 bits; rerun with -w");
    lk_lock(&s->lk);
    g = s->cur;
    while ((o = atomic_load_explicit(&s->slot[g][idx], memory_order_relaxed)) != 0) {      /* another thread may have stored it meanwhile */
        if ((o >> OFFBITS) == tg) {
            const uint8_t *r = s->buf[g] + (o & ((1u << OFFBITS) - 1)) - 1;
            if (r[0] == len && r[1] == R && !memcmp(r + 2, key, (size_t)len)) { lk_unlock(&s->lk); return; }
        }
        idx = (idx + 1) & mask;
    }
    shard_insert(s, h, key, len, R, v);
    lk_unlock(&s->lk);
}

/* ------------------------------------------------------------------------- */
/* successor generation                                                      */

typedef struct { uint64_t rows, dead, trans, expand, hits, lookups; } Stats;

typedef struct {
    State src;                  /* canonical state below the current cut */
    State ns;                   /* the row above it, being built (values relative to the next cut) */
    uint8_t cont[MAXN];         /* item k of the new row continues a source block */
    uint8_t col0[MAXN + 1];     /* first column of each source block */
    uint8_t colblk[MAXN];       /* column -> source block */
    int R, R2;                  /* rows above the current cut, and above the next one */
    u128 sum;                   /* phase 2: completions found so far */
    uint8_t *miss; size_t missused, misscap; int nmiss;     /* successors not in the cache */
} Gen;

enum { MODE_BFS, MODE_DFS, MODE_LEAVES, MODE_PUSH, MODE_SAMPLE };
#define BW64 4                          /* a key-range bound is the first 8 * BW64 bytes of a key */

struct Layer; struct LShard;
static inline void bound32(const uint8_t *k, int len, uint64_t *w);

/* streaming engine: an update whose table was busy when its turn came, see layer_push() */
typedef struct { struct LShard *s; uint32_t h32; int len; u128 cnt; uint8_t key[2 * MAXN * 4]; } Pending;
#define NPEND 32

typedef struct Ctx {
    int id, mode;
    Gen *gen;                   /* one workspace per value of R (recursion depth) */
    Table *next; u128 curcount; /* phase 1; the number of ways to reach the state being expanded */
    struct Layer *dest;         /* streaming engine: the layer being built */
    Pending *pend; int npend;   /* streaming engine: updates put aside */
    uint64_t *sample; size_t nsample, capsample;        /* MODE_SAMPLE: the first 32 bytes of each key, BW64 words each */
    u128 total;
    Stats st;
    uint64_t lvl[MAXN + 2];     /* states expanded, by rows left */
    uint64_t lvlrows[MAXN + 2]; /* rows tried while expanding them */
    uint64_t lvlmax[MAXN + 2];  /* most rows tried for one state */
    uint64_t f[MAXN + 1][MAXN + 1];
} Ctx;

static void layer_push(Ctx *c, const uint8_t *key, int len);

/* Number of ways to lay the LAST row on a canonical state with one row left:
 * the open blocks (a prefix of the row) end there, and the closed part is
 * re-covered by height-1 blocks of weakly decreasing width, each no wider than
 * the closed block under its right end. */
static u128 nfill(Ctx *c, const State *st)
{
    int p0 = 0, x0 = 0, x, i, w, wp, wmax; uint8_t wcol[MAXN];
    while (p0 < st->m && st->open[p0]) {
        if (p0 && st->d[p0] < 0) return 0;               /* both end in the last row: left one must be as tall */
        x0 += st->w[p0]; p0++;
    }
    wmax = p0 ? st->w[p0-1] : N;
    for (i = p0, x = x0; i < st->m; i++) {
        if (st->open[i]) return 0;                       /* open right of closed: dead (canon catches it unless rules are off) */
        for (w = 0; w < st->w[i]; w++) wcol[x++] = st->w[i];
    }
    if (x0 == N) return 1;
    for (wp = 1; wp <= N; wp++) c->f[N][wp] = 1;
    for (x = N - 1; x >= x0; x--)
        for (wp = 1; wp <= N; wp++) {
            uint64_t t = 0; int mw = N - x < wp ? N - x : wp;
            for (w = 1; w <= mw; w++) if (w <= wcol[x + w - 1]) t += c->f[x + w][w];
            c->f[x][wp] = t;
        }
    return c->f[x0][wmax];
}

static int FW, FH;              /* testing: only tilings whose bottom-left rectangle is FW x FH (0 = any) */

static void emit(Ctx *c, Gen *g, int k)
{
    State t; uint8_t key[2 * MAXN * 4]; int len; uint64_t h; u128 v;
    c->st.rows++;
    t = g->ns; t.m = k;
    if ((FW || FH) && g->R == N) {                       /* bottom row with a prescribed first block (0 = any) */
        if (FW && t.w[0] != FW) return;
        if (FH && t.open[0] != (FH > 1)) return;
        if (FH > 1) { if (FH - 1 > t.hi[0]) return; t.lo[0] = t.hi[0] = (uint8_t)(FH - 1); }
    }
    if (!canon(&t, g->R2)) { c->st.dead++; return; }
    c->st.trans++;
    if (c->mode == MODE_PUSH) {
        len = encode(&t, g->R2, key);
        layer_push(c, key, len);
        return;
    }
    if (c->mode == MODE_BFS) {
        len = encode(&t, g->R2, key);
        table_add(c->next, key, len, c->curcount);
        return;
    }
    if (c->mode == MODE_SAMPLE) {
        len = encode(&t, g->R2, key);
        if (c->nsample == c->capsample) {
            c->capsample = c->capsample ? c->capsample * 2 : 512;      /* small start: tiny layers are planned by the thousand */
            c->sample = realloc(c->sample, c->capsample * 8 * BW64);
            if (!c->sample) die("out of memory");
        }
        bound32(key, len, c->sample + BW64 * c->nsample++);
        return;
    }
    if (g->R2 == 0) { g->sum += 1; return; }             /* MODE_LEAVES on the last row */
    if (g->R2 == 1 && c->mode == MODE_DFS) { g->sum += nfill(c, &t); return; }
    len = encode(&t, g->R2, key);
    if (c->mode == MODE_DFS) {
        h = hashkey(key, len, g->R2);
        c->st.lookups++;
        if (cache_get(h, key, len, g->R2, &v)) { c->st.hits++; g->sum += v; return; }
    }
    if (g->missused + (size_t)len + 1 > g->misscap) {
        g->misscap = g->misscap ? g->misscap * 2 : 4096;
        g->miss = realloc(g->miss, g->misscap);
        if (!g->miss) die("out of memory");
    }
    g->miss[g->missused] = (uint8_t)len; memcpy(g->miss + g->missused + 1, key, (size_t)len);
    g->missused += (size_t)len + 1; g->nmiss++;
}

static void gen_blocks(Ctx *c, Gen *g, int i, int k);

/* Cover the run of closed source blocks spanning columns [x, xend) with new
 * blocks; j is the source block that follows the run. */
static void gen_gap(Ctx *c, Gen *g, int x, int xend, int j, int k)
{
    const State *src = &g->src; State *ns = &g->ns;
    int wprev, maxw, w, popen, delta;
    if (x == xend) { gen_blocks(c, g, j, k); return; }
    wprev = k ? ns->w[k-1] : N; maxw = xend - x;
    if (maxw > wprev) maxw = wprev;
    popen = k && ns->open[k-1];
    delta = k ? (int)ns->s[k-1] - 1 : 0;                 /* (rows of the left neighbour) - (rows of a new block = 1) */
    g->cont[k] = 0;
    for (w = 1; w <= maxw; w++) {
        const int X = g->colblk[x + w - 1];
        int cap;
        if (w > src->w[X]) continue;                     /* no wider than the block under its right end */
        cap = src->s[X];
        ns->w[k] = (uint8_t)w; ns->lo[k] = ns->hi[k] = 0; ns->d[k] = 0;
        /* height 1: closes at once.  Pointless directly left of a continuing block, which is taller. */
        if (!(x + w == xend && j < src->m)) {
            ns->open[k] = 0; ns->s[k] = 1;
            gen_gap(c, g, x + w, xend, j, k + 1);
        }
        /* height >= 2: stays open */
        if (cap >= 2) {
            int h = cap - 1;
            if (k && !popen && h > delta) h = delta;     /* left neighbour ended in this row with height delta+1 */
            if (h >= 1) {
                ns->open[k] = 1; ns->s[k] = 1; ns->lo[k] = 1; ns->hi[k] = (uint8_t)h; ns->d[k] = (int8_t)(popen ? delta : 0);
                gen_gap(c, g, x + w, xend, j, k + 1);
                ns->lo[k] = ns->hi[k] = 0; ns->d[k] = 0;
            }
        }
    }
}

/* Extend the new row with source block i (k items placed so far). */
static void gen_blocks(Ctx *c, Gen *g, int i, int k)
{
    const State *src = &g->src; State *ns = &g->ns;
    int w, s2, lo2, hi2, popen, delta = 0;
    if (i == src->m) { emit(c, g, k); return; }
    if (!src->open[i]) {
        int j = i;
        while (j < src->m && !src->open[j]) j++;
        gen_gap(c, g, g->col0[i], g->col0[j], j, k);
        return;
    }
    w = src->w[i];
    if (k && w > ns->w[k-1]) return;                     /* widths must not increase along the row */
    s2 = src->s[i] + 1; lo2 = (int)src->lo[i] - 1; hi2 = (int)src->hi[i] - 1;
    popen = k && ns->open[k-1];
    if (k) delta = (g->cont[k-1] && src->open[i-1]) ? src->d[i] : (int)ns->s[k-1] - s2;
    g->cont[k] = 1;
    ns->w[k] = (uint8_t)w; ns->d[k] = 0;
    if (lo2 <= 0) {                                      /* it may end in this row, with final height s2 */
        ns->open[k] = 0; ns->s[k] = (uint8_t)s2; ns->lo[k] = ns->hi[k] = 0;
        if (!k) gen_blocks(c, g, i + 1, k + 1);
        else if (!popen) { if (delta >= 0) gen_blocks(c, g, i + 1, k + 1); }     /* left neighbour ended too: compare */
        else {                                           /* left neighbour goes on: it must reach height s2 */
            const int save = ns->lo[k-1], nl = save > -delta ? save : -delta;
            if (nl <= ns->hi[k-1]) { ns->lo[k-1] = (uint8_t)nl; gen_blocks(c, g, i + 1, k + 1); ns->lo[k-1] = (uint8_t)save; }
        }
    }
    if (hi2 >= 1) {                                      /* it may go on */
        int h = hi2, l = lo2 < 1 ? 1 : lo2;
        if (k && !popen && h > delta) h = delta;         /* left neighbour ended: this block may not become taller */
        if (h >= l) {
            ns->open[k] = 1; ns->s[k] = (uint8_t)s2; ns->lo[k] = (uint8_t)l; ns->hi[k] = (uint8_t)h; ns->d[k] = (int8_t)(popen ? delta : 0);
            gen_blocks(c, g, i + 1, k + 1);
        }
    }
}

/* Enumerate all rows that can be placed on state g->src (cut with R rows above). */
static void generate(Ctx *c, Gen *g, int R)
{
    int i, x = 0, q;
    g->R = R; g->R2 = R - 1; g->sum = 0; g->missused = 0; g->nmiss = 0;
    for (i = 0; i < g->src.m; i++) { g->col0[i] = (uint8_t)x; for (q = 0; q < g->src.w[i]; q++) g->colblk[x++] = (uint8_t)i; }
    g->col0[g->src.m] = (uint8_t)x;
    gen_blocks(c, g, 0, 0);
}

/* G: number of ways to complete the tiling above a canonical state with R rows left. */
static u128 completions(Ctx *c, const State *st, int R)
{
    Gen *g = &c->gen[R]; size_t pos = 0; int i;
    if (R == 1) return nfill(c, st);
    g->src = *st;
    { const uint64_t r0 = c->st.rows; uint64_t d; generate(c, g, R); d = c->st.rows - r0; c->lvlrows[R] += d; if (d > c->lvlmax[R]) c->lvlmax[R] = d; }
    c->st.expand++; c->lvl[R]++;
    for (i = 0; i < g->nmiss; i++) {
        const int len = g->miss[pos]; const uint8_t *key = g->miss + pos + 1;
        const uint64_t h = hashkey(key, len, R - 1); u128 v; State t;
        pos += (size_t)len + 1;
        if (cache_get(h, key, len, R - 1, &v)) { g->sum += v; continue; }     /* computed meanwhile */
        decode(key, R - 1, &t);
        v = completions(c, &t, R - 1);
        cache_put(h, key, len, R - 1, v);
        g->sum += v;
    }
    return g->sum;
}

static Ctx *ctx_new(int id)
{
    Ctx *c = calloc(1, sizeof(Ctx));
    if (!c) die("out of memory");
    c->id = id; c->gen = calloc((size_t)N + 2, sizeof(Gen)); c->pend = malloc(NPEND * sizeof(Pending));
    if (!c->gen || !c->pend) die("out of memory");
    return c;
}
static void ctx_free(Ctx *c) { int i; for (i = 0; i <= N + 1; i++) free(c->gen[i].miss); free(c->gen); free(c->sample); free(c->pend); free(c); }

/* ------------------------------------------------------------------------- */
/* phase 2 work sharing                                                      */

static const uint8_t **CUT; static size_t NCUT; static int RCUT;
static pthread_mutex_t WM = PTHREAD_MUTEX_INITIALIZER;
static size_t *WA, *WB; static int NTHREADS;
static _Atomic size_t DONE;
static u128 GRAND; static Stats GSTATS;
static double T0;

/* Each thread works through a contiguous range of the sorted cut layer (so that
 * consecutive states are similar and reuse each other's cached results); a
 * thread that runs out takes the upper half of the largest remaining range. */
static int take(int t, size_t *out)
{
    int v, best = -1; size_t bl = 0;
    pthread_mutex_lock(&WM);
    if (WA[t] >= WB[t]) {
        for (v = 0; v < NTHREADS; v++) if (WB[v] > WA[v] && WB[v] - WA[v] > bl) { bl = WB[v] - WA[v]; best = v; }
        if (best < 0) { pthread_mutex_unlock(&WM); return 0; }
        if (bl == 1) { WA[t] = WA[best]; WB[t] = WB[best]; WB[best] = WA[best]; }
        else { size_t mid = WA[best] + (bl + 1) / 2; WA[t] = mid; WB[t] = WB[best]; WB[best] = mid; }
    }
    *out = WA[t]++;
    pthread_mutex_unlock(&WM);
    return 1;
}

static void *worker(void *arg)
{
    Ctx *c = arg; size_t i; State st;
    c->mode = MODE_DFS;
    while (take(c->id, &i)) {
        const uint8_t *r = CUT[i]; const int len = r[0]; u128 cnt;
        memcpy(&cnt, r + 1 + len, 16);
        decode(r + 1, RCUT, &st);
        c->total += cnt * completions(c, &st, RCUT);
        atomic_fetch_add_explicit(&DONE, 1, memory_order_relaxed);
    }
    pthread_mutex_lock(&WM);
    GRAND += c->total;
    GSTATS.rows += c->st.rows; GSTATS.dead += c->st.dead; GSTATS.trans += c->st.trans;
    GSTATS.expand += c->st.expand; GSTATS.hits += c->st.hits; GSTATS.lookups += c->st.lookups;
    pthread_mutex_unlock(&WM);
    return NULL;
}

static _Atomic int MONSTOP;
static void *monitor(void *arg)
{
    double last = now(); (void)arg;
    while (!atomic_load(&MONSTOP)) {
        usleep(200000);
        if (now() - last >= 30.0) {
            size_t d = atomic_load(&DONE);
            last = now();
            fprintf(stderr, "  [%8.0fs] cut states done %zu / %zu (%.2f%%), cache rotations %llu\n",
                    last - T0, d, NCUT, 100.0 * (double)d / (double)(NCUT ? NCUT : 1), (unsigned long long)atomic_load(&ROTATIONS));
        }
    }
    return NULL;
}

static int cmp_rec(const void *a, const void *b)
{
    const uint8_t *x = *(const uint8_t *const *)a, *y = *(const uint8_t *const *)b;
    const int lx = x[0], ly = y[0]; const int c = memcmp(x + 1, y + 1, (size_t)(lx < ly ? lx : ly));
    return c ? c : lx - ly;
}

/* ------------------------------------------------------------------------- */
/* the streaming engine (default)                                            */
/*                                                                           */
/* Forward counting, one row at a time.  A "layer" maps every state with R    */
/* rows left to the number of ways to reach it; pushing each state of a layer */
/* through generate() builds the next layer.  A layer lives in a table that   */
/* is split BY KEY RANGE into many small shards (the ranges are taken from a  */
/* sample of the keys to come and compare the first 32 key bytes: with 8      */
/* bytes, states with many blocks shared their prefix with thousands of       */
/* others, a few tables held half a layer and most threads had nothing to     */
/* do), so that                                                               */
/*   - threads rarely meet in the same shard,                                 */
/*   - a finished layer is consumed in key order, each shard being freed as   */
/*     soon as it has been pushed, so only about two layers are in memory,    */
/*   - when the memory limit is reached while a layer is being built, the     */
/*     part built so far - the successors of a contiguous key range of the    */
/*     layer above - is carried all the way to the top row on its own, and    */
/*     building then resumes with an empty table.  A state reached from two   */
/*     different batches is handled twice; the counts simply add up.  So      */
/*     less memory costs time, never correctness, and because neighbouring    */
/*     key ranges have neighbouring successors the overlap stays small.       */
/*                                                                           */
/* Because the threads read neighbouring key ranges, they also write to the   */
/* same few ranges of the next layer at any one time.  A thread that finds a  */
/* table busy therefore does not wait: it puts the update aside and carries   */
/* on (layer_push).  When they waited, 48 threads spent a fifth of their time */
/* on these locks and 96 threads half of it; now about 2% of the updates are  */
/* put aside and the locks cost next to nothing.  A key range can also be     */
/* split into 2^subbits tables by hash (-K), each with its own lock and cache */
/* line; that turned out slower (more scattered memory), so the default is    */
/* one table per range.                                                       */

typedef struct LShard {                 /* one table */
    _Atomic unsigned char lk;
    uint32_t used, cap, nslot, nrec;
    uint32_t pos;                       /* consumed up to here (when the layer is being read) */
    uint8_t *buf;                       /* records [len][key][count, CW bytes] */
    uint32_t *slot;                     /* open addressing: record offset + 1, 0 = empty */
    char pad[24];
} LShard;
typedef char lshard_is_one_cache_line[sizeof(LShard) == 64 ? 1 : -1];

typedef struct Layer {
    LShard *sh; void *shraw;
    uint32_t nsh;                       /* tables: nrange << subbits; the tables of a key range are neighbours */
    uint32_t nrange; int subbits;
    uint64_t *split;                    /* nrange-1 ascending bounds: the first 8 key bytes ... */
    uint64_t *tail;                     /* ... and bytes 8..31 (3 words per bound), looked at when the first 8 tie */
    int R;                              /* rows left for the states of this layer */
    uint32_t cursor;                    /* next table nobody has started on */
    uint32_t *left; int nleft;          /* tables somebody stopped in the middle of, or took and did not start */
} Layer;

static _Atomic int64_t MEMUSE, MEMPEAK; static int64_t MEMLIMIT;
static double ALPHA = 0.5;              /* share of the free memory one batch may take */
static int SUBBITS = 0;                 /* 2^SUBBITS tables per key range (-K) */
static double CFRAC = 0.25;             /* at most this share of the memory goes to the cache */
static int MEET, MEETOPT;               /* rows left at which the streaming stops and cached completion counts take over */
static _Atomic uint64_t EXPANDED[MAXN + 2]; static uint64_t BATCHES[MAXN + 2];
static double TPHASE1, TPLAN[MAXN + 2], TPUSH[MAXN + 2];    /* wall time: phase 1; per level, choosing the key ranges below it and expanding it */
static Layer *LEVELS;                   /* for the progress display */

/* -DPROFILE (x86-64): time stamps around the table updates of the streaming engine, see the -v output */
#if defined(PROFILE) && defined(__x86_64__)
#define PF(...) __VA_ARGS__
static __thread uint64_t PFT[5];                /* ticks finding the table, getting its lock, in the table; updates; updates put aside */
static _Atomic uint64_t PFG[5], PFWORK;         /* the same over all threads; ticks spent in the workers */
static inline uint64_t pf_now(void) { return __builtin_ia32_rdtsc(); }
#else
#define PF(...)
#endif

static inline void mem_add(int64_t d)
{
    const int64_t v = atomic_fetch_add_explicit(&MEMUSE, d, memory_order_relaxed) + d;
    if (d > 0) { int64_t p = atomic_load_explicit(&MEMPEAK, memory_order_relaxed); while (v > p && !atomic_compare_exchange_weak(&MEMPEAK, &p, v)) ; }
}

/* first 8 key bytes as a number that orders like memcmp (little-endian hosts: arm64, x86-64) */
static inline uint64_t prefix64(const uint8_t *k, int len)
{
    uint64_t v = 0;
    memcpy(&v, k, len < 8 ? (size_t)len : 8);
    return __builtin_bswap64(v);
}

/* the first 32 key bytes (zero padded) as BW64 numbers that order like memcmp */
static inline void bound32(const uint8_t *k, int len, uint64_t *w)
{
    uint8_t b[8 * BW64]; int j;
    if (len >= 8 * BW64) memcpy(b, k, 8 * BW64); else { memset(b, 0, sizeof b); memcpy(b, k, (size_t)len); }
    for (j = 0; j < BW64; j++) { uint64_t v; memcpy(&v, b + 8 * j, 8); w[j] = __builtin_bswap64(v); }
}

static inline int tail_cmp(const uint64_t *a, const uint64_t *b)       /* words 1..BW64-1 of two bounds */
{
    int j;
    for (j = 0; j < BW64 - 1; j++) if (a[j] != b[j]) return a[j] < b[j] ? -1 : 1;
    return 0;
}

/* The table for a key: its range is the number of bounds that are <= the key (bounds and key cut
 * to 32 bytes); the table within the range by hash bits the slots do not use. */
static inline LShard *layer_find(const Layer *L, const uint8_t *key, int len, uint64_t h)
{
    uint32_t lo = 0, n = L->nrange - 1;
    if (n) {
        const uint64_t p = prefix64(key, len), *sp = L->split;
        while (n) { const uint32_t half = n >> 1; if (sp[lo + half] < p) { lo += half + 1; n -= half + 1; } else n = half; }
        if (lo < L->nrange - 1 && sp[lo] == p) {            /* bounds lo.. begin with the same 8 bytes as the key */
            uint64_t w[BW64]; const uint64_t *tl = L->tail;
            bound32(key, len, w);
            n = L->nrange - 1 - lo;
            while (n) {
                const uint32_t half = n >> 1, i = lo + half;
                if (sp[i] == p && tail_cmp(tl + (size_t)(BW64 - 1) * i, w + 1) <= 0) { lo += half + 1; n -= half + 1; } else n = half;
            }
        }
    }
    return &L->sh[(lo << L->subbits) | ((uint32_t)(h >> 32) & ((1u << L->subbits) - 1))];
}

static void lshard_rehash(LShard *s, uint32_t newn)
{
    uint32_t *ns = calloc(newn, 4), pos = 0;
    if (!ns) die("out of memory");
    while (pos < s->used) {
        const uint8_t *r = s->buf + pos; const int len = r[0];
        uint32_t idx = (uint32_t)(((uint64_t)(uint32_t)hashkey(r + 1, len, 0) * newn) >> 32);
        while (ns[idx]) if (++idx == newn) idx = 0;
        ns[idx] = pos + 1;
        pos += (uint32_t)(1 + len + CW);
    }
    free(s->slot); mem_add(((int64_t)newn - (int64_t)s->nslot) * 4);
    s->slot = ns; s->nslot = newn;
}

/* count[key] += cnt in table s, which the caller has locked; h32: low half of the key's hash */
static void shard_add(LShard *s, uint32_t h32, const uint8_t *key, int len, u128 cnt)
{
    const uint32_t rl = (uint32_t)(1 + len + CW);
    uint32_t idx = 0, o; uint8_t *r;
    if (CW == 8 && (cnt >> 64)) die("a count exceeded 64 bits; rerun with -w");
    if (s->nslot) {
        idx = (uint32_t)(((uint64_t)h32 * s->nslot) >> 32);
        while ((o = s->slot[idx]) != 0) {
            r = s->buf + o - 1;
            if (r[0] == len && !memcmp(r + 1, key, (size_t)len)) {
                if (CW == 8) {
                    uint64_t x; memcpy(&x, r + 1 + len, 8);
                    if (__builtin_add_overflow(x, (uint64_t)cnt, &x)) die("a count exceeded 64 bits; rerun with -w");
                    memcpy(r + 1 + len, &x, 8);
                } else { u128 x; memcpy(&x, r + 1 + len, 16); x += cnt; memcpy(r + 1 + len, &x, 16); }
                return;
            }
            if (++idx == s->nslot) idx = 0;
        }
    }
    if ((uint64_t)(s->nrec + 1) * 5 > (uint64_t)s->nslot * 4) {             /* keep the load under 80% */
        lshard_rehash(s, s->nslot ? s->nslot + s->nslot / 4 + 16 : 16);
        idx = (uint32_t)(((uint64_t)h32 * s->nslot) >> 32);
        while (s->slot[idx]) if (++idx == s->nslot) idx = 0;
    }
    if (s->used + rl > s->cap) {
        uint64_t nc = s->cap ? (uint64_t)s->cap + s->cap / 8 + 128 : 256;      /* small steps keep the unused part small */
        while (nc < (uint64_t)s->used + rl) nc += nc / 8 + 128;
        if (nc > 0xfffffff0ull) die("a layer table exceeded 4 GB");
        s->buf = realloc(s->buf, (size_t)nc);
        if (!s->buf) die("out of memory");
        mem_add((int64_t)nc - (int64_t)s->cap); s->cap = (uint32_t)nc;
    }
    r = s->buf + s->used; r[0] = (uint8_t)len; memcpy(r + 1, key, (size_t)len);
    if (CW == 8) { const uint64_t x = (uint64_t)cnt; memcpy(r + 1 + len, &x, 8); } else memcpy(r + 1 + len, &cnt, 16);
    s->slot[idx] = s->used + 1; s->used += rl; s->nrec++;
}

/* count[key] += cnt in layer L, one thread only (the cut layer) */
static void layer_add(Layer *L, const uint8_t *key, int len, u128 cnt)
{
    const uint64_t h = hashkey(key, len, 0);
    shard_add(layer_find(L, key, len, h), (uint32_t)h, key, len, cnt);
}

/* the updates put aside: first those whose table is free by now, then wait for the others */
static void pending_flush(Ctx *c)
{
    int i, n = 0;
    PF(const uint64_t p0 = pf_now();)
    for (i = 0; i < c->npend; i++) {
        Pending *p = &c->pend[i];
        if (lk_try(&p->s->lk)) { shard_add(p->s, p->h32, p->key, p->len, p->cnt); lk_unlock(&p->s->lk); }
        else { if (n != i) c->pend[n] = *p; n++; }
    }
    for (i = 0; i < n; i++) {
        Pending *p = &c->pend[i];
        lk_lock(&p->s->lk); shard_add(p->s, p->h32, p->key, p->len, p->cnt); lk_unlock(&p->s->lk);
    }
    c->npend = 0;
    PF(PFT[1] += pf_now() - p0;)
}

/* count[key] += c->curcount in the layer c->dest, many threads at once */
static void layer_push(Ctx *c, const uint8_t *key, int len)
{
    PF(const uint64_t p0 = pf_now(); uint64_t p1, p2;)
    const uint64_t h = hashkey(key, len, 0);
    LShard *s = layer_find(c->dest, key, len, h);
    Pending *p;
    PF(p1 = pf_now();)
    if (lk_try(&s->lk)) {
        PF(p2 = pf_now();)
        shard_add(s, (uint32_t)h, key, len, c->curcount);
        lk_unlock(&s->lk);
        PF(PFT[0] += p1 - p0; PFT[1] += p2 - p1; PFT[2] += pf_now() - p2; PFT[3]++;)
        return;
    }
    if (c->npend == NPEND) pending_flush(c);              /* busy: do not wait for it */
    p = &c->pend[c->npend++];
    p->s = s; p->h32 = (uint32_t)h; p->len = len; p->cnt = c->curcount; memcpy(p->key, key, (size_t)len);
    PF(PFT[0] += p1 - p0; PFT[1] += pf_now() - p1; PFT[3]++; PFT[4]++;)
}

static void layer_init(Layer *L, int R, uint32_t nrange, int subbits, int nthreads)
{
    memset(L, 0, sizeof *L);
    L->R = R; L->nrange = nrange ? nrange : 1; L->subbits = subbits; L->nsh = L->nrange << subbits;
    L->shraw = calloc((size_t)L->nsh + 1, sizeof(LShard));                  /* all zero: empty and unlocked */
    L->split = malloc((size_t)L->nrange * 8); L->tail = malloc((size_t)L->nrange * 8 * (BW64 - 1));
    L->left = malloc((size_t)(nthreads + 1) * ((size_t)(1u << subbits) + 1) * 4);
    if (!L->shraw || !L->split || !L->tail || !L->left) die("out of memory");
    L->sh = (LShard *)(((uintptr_t)L->shraw + 63) & ~(uintptr_t)63);
    mem_add((int64_t)L->nsh * (int64_t)sizeof(LShard) + (int64_t)L->nrange * 8 * BW64);
}

static void lshard_free(LShard *s)
{
    mem_add(-((int64_t)s->cap + 4 * (int64_t)s->nslot));
    free(s->buf); free(s->slot); s->buf = NULL; s->slot = NULL; s->cap = s->used = s->nslot = s->nrec = s->pos = 0;
}

static void layer_free(Layer *L)
{
    uint32_t i;
    if (!L->sh) return;
    for (i = 0; i < L->nsh; i++) if (L->sh[i].buf || L->sh[i].slot) lshard_free(&L->sh[i]);
    mem_add(-((int64_t)L->nsh * (int64_t)sizeof(LShard) + (int64_t)L->nrange * 8 * BW64));
    free(L->shraw); free(L->split); free(L->tail); free(L->left); memset(L, 0, sizeof *L);
}

/* a finished layer is only read: its hash slots can go */
static void layer_drop_slots(Layer *L)
{
    uint32_t i;
    for (i = 0; i < L->nsh; i++) { LShard *s = &L->sh[i]; if (s->slot) { mem_add(-4 * (int64_t)s->nslot); free(s->slot); s->slot = NULL; s->nslot = 0; } }
}

static inline int layer_pending(const Layer *L) { return L->nleft > 0 || L->cursor < L->nsh; }

static int cmp_bound(const void *a, const void *b)
{
    const uint64_t *x = a, *y = b;
    return x[0] != y[0] ? (x[0] < y[0] ? -1 : 1) : tail_cmp(x + 1, y + 1);
}

/* The sampling behind layer_plan() is about 0.6% of all the work, which is too
 * much to leave to one thread on a machine with many cores: the shards to
 * sample are shared out, every thread sorts the key prefixes it found, and the
 * range bounds are read off while the sorted lists are merged. */
static struct { const Layer *S; uint32_t *list; uint32_t n; _Atomic uint32_t next; } SJOB;
typedef struct { uint64_t v[BW64]; uint32_t t; } MergeHead;

static void *sample_worker(void *arg)
{
    Ctx *c = arg; const Layer *S = SJOB.S; Gen *g = &c->gen[0];
    c->mode = MODE_SAMPLE; c->nsample = 0;
    for (;;) {
        const uint32_t q = atomic_fetch_add_explicit(&SJOB.next, 1, memory_order_relaxed);
        const LShard *s; uint32_t pos, k = 0, rstride;
        if (q >= SJOB.n) break;
        s = &S->sh[SJOB.list[q]];
        rstride = s->nrec / 16; if (rstride < 1) rstride = 1;                   /* ~16 records per sampled shard */
        for (pos = s->pos; pos < s->used; k++) {
            const uint8_t *rec = s->buf + pos; const int len = rec[0];
            if (k % rstride == 0) { decode(rec + 1, S->R, &g->src); generate(c, g, S->R); }
            pos += (uint32_t)(1 + len + CW);
        }
    }
    qsort(c->sample, c->nsample, 8 * BW64, cmp_bound);
    return NULL;
}

static inline void merge_down(MergeHead *h, int n, int i)
{
    for (;;) {
        const int l = 2 * i + 1, r = l + 1; int m = i; MergeHead x;
        if (l < n && cmp_bound(h[l].v, h[m].v) < 0) m = l;
        if (r < n && cmp_bound(h[r].v, h[m].v) < 0) m = r;
        if (m == i) return;
        x = h[i]; h[i] = h[m]; h[m] = x; i = m;
    }
}

/* Set up the empty layer D below S: pick its key ranges from the successors of
 * a sample of what is left of S.  room: bytes D may grow to. */
static void layer_plan(Ctx **cs, Layer *S, Layer *D, int64_t room, int nthreads, pthread_t *th)
{
    uint64_t rem = 0, expect, nshards_rem = 0, want, total = 0; uint32_t i, nsh, sstride; int q, t, nt = 0;
    for (i = S->cursor; i < S->nsh; i++) if (S->sh[i].nrec) { rem += S->sh[i].nrec; nshards_rem++; }
    for (q = 0; q < S->nleft; q++) { rem += S->sh[S->left[q]].nrec; nshards_rem++; }
    expect = rem * 4;
    if (room > 0 && expect > (uint64_t)room / 32) expect = (uint64_t)room / 32;
    nsh = (uint32_t)(expect / 2048 > (1u << 22) ? (1u << 22) : expect / 2048);
    if (nsh > 1) {
        /* about 3 source records per shard of D, from evenly spaced shards of S, evenly spaced inside each */
        want = 3ull * nsh; if (want > rem) want = rem;
        sstride = (uint32_t)(nshards_rem * 16 / (want + 1)); if (sstride < 1) sstride = 1;
        SJOB.list = malloc(((size_t)(S->nsh - S->cursor) / sstride + (size_t)S->nleft + 2) * 4);
        if (!SJOB.list) die("out of memory");
        SJOB.S = S; SJOB.n = 0; atomic_store(&SJOB.next, 0);
        for (q = 0; q < S->nleft; q++) if (S->sh[S->left[q]].nrec) SJOB.list[SJOB.n++] = S->left[q];
        for (i = S->cursor; i < S->nsh; i += sstride) if (S->sh[i].nrec) SJOB.list[SJOB.n++] = i;
        nt = nthreads; if ((uint32_t)nt > SJOB.n / 4 + 1) nt = (int)(SJOB.n / 4 + 1);
        if (nt <= 1) { nt = 1; sample_worker(cs[0]); }
        else {
            for (t = 0; t < nt; t++) pthread_create(&th[t], NULL, sample_worker, cs[t]);
            for (t = 0; t < nt; t++) pthread_join(th[t], NULL);
        }
        free(SJOB.list); SJOB.list = NULL;
        for (t = 0; t < nt; t++) total += cs[t]->nsample;
        if (total < 8ull * nsh) nsh = (uint32_t)(total / 8);
    }
    layer_init(D, S->R - 1, nsh, SUBBITS, nthreads);
    if (D->nrange > 1) {
        /* bound i is the sample of rank (i + 1) * total / nrange in the merged, sorted samples; the ranks are at least 8 apart */
        MergeHead *h = malloc((size_t)nt * sizeof *h); size_t *ip = calloc((size_t)nt, sizeof *ip); int hn = 0; uint64_t j, target;
        if (!h || !ip) die("out of memory");
        for (t = 0; t < nt; t++) if (cs[t]->nsample) { memcpy(h[hn].v, cs[t]->sample, 8 * BW64); h[hn].t = (uint32_t)t; ip[t] = 1; hn++; }
        for (q = hn / 2 - 1; q >= 0; q--) merge_down(h, hn, q);
        target = total / D->nrange;
        for (j = 0, i = 0; i + 1 < D->nrange; j++) {
            if (j == target) {
                D->split[i] = h[0].v[0]; memcpy(D->tail + (size_t)(BW64 - 1) * i, h[0].v + 1, 8 * (BW64 - 1));
                i++; target = (uint64_t)(i + 1) * total / D->nrange;
            }
            t = (int)h[0].t;
            if (ip[t] < cs[t]->nsample) memcpy(h[0].v, cs[t]->sample + BW64 * ip[t]++, 8 * BW64); else h[0] = h[--hn];
            merge_down(h, hn, 0);
        }
        free(h); free(ip);
    }
    for (t = 0; t < nt; t++) { free(cs[t]->sample); cs[t]->sample = NULL; cs[t]->nsample = cs[t]->capsample = 0; }
}

typedef struct { Layer *src, *dst; int64_t cap; _Atomic int stop; int final; } Job;
static Job JOB;
static pthread_mutex_t JM = PTHREAD_MUTEX_INITIALIZER;

/* Push (or, on the last level, finish) records of JOB.src until it is used up or memory runs short.
 * A thread takes one key range (all its tables) at a time. */
static void *push_worker(void *arg)
{
    Ctx *c = arg; Layer *S = JOB.src; Gen *g = &c->gen[0]; const int R = S->R, final = JOB.final;
    PF(const uint64_t w0 = pf_now(); int pq;)
    c->mode = final ? MODE_DFS : MODE_PUSH; c->dest = JOB.dst; c->npend = 0;
    for (;;) {
        uint32_t i, i0, i1; uint64_t done = 0; int stopped = 0;
        pthread_mutex_lock(&JM);
        if (atomic_load_explicit(&JOB.stop, memory_order_relaxed)) { pthread_mutex_unlock(&JM); break; }
        if (S->nleft) { i0 = S->left[--S->nleft]; i1 = i0 + 1; }
        else if (S->cursor < S->nsh) {
            i0 = S->cursor; i1 = (i0 | ((1u << S->subbits) - 1)) + 1; if (i1 > S->nsh) i1 = S->nsh;
            S->cursor = i1;
        }
        else { pthread_mutex_unlock(&JM); break; }
        pthread_mutex_unlock(&JM);
        for (i = i0; i < i1; i++) {
            LShard *s = &S->sh[i]; uint32_t pos;
            for (pos = s->pos; pos < s->used; ) {
                const uint8_t *rec = s->buf + pos; const int len = rec[0]; u128 cnt;
                if (CW == 8) { uint64_t x; memcpy(&x, rec + 1 + len, 8); cnt = x; } else memcpy(&cnt, rec + 1 + len, 16);
                decode(rec + 1, R, &g->src);
                if (final) c->total += cnt * completions(c, &g->src, R);      /* finish through the cache */
                else {
                    const uint64_t r0 = c->st.rows; uint64_t d;
                    c->curcount = cnt; generate(c, g, R); d = c->st.rows - r0;
                    c->lvl[R]++; c->lvlrows[R] += d; if (d > c->lvlmax[R]) c->lvlmax[R] = d;
                }
                pos += (uint32_t)(1 + len + CW); done++;
                if (!final && (done & 15) == 0) {
                    if (atomic_load_explicit(&MEMUSE, memory_order_relaxed) >= JOB.cap) atomic_store(&JOB.stop, 1);
                    if (atomic_load_explicit(&JOB.stop, memory_order_relaxed) && pos < s->used) { stopped = 1; break; }
                }
            }
            if (stopped) { s->pos = pos; break; }
            lshard_free(s);
        }
        if (!final) { c->st.expand += done; pending_flush(c); }
        atomic_fetch_add_explicit(&EXPANDED[R], done, memory_order_relaxed);
        if (stopped) {                                              /* table i is half done, the ones after it not started */
            pthread_mutex_lock(&JM); for (; i < i1; i++) S->left[S->nleft++] = i; pthread_mutex_unlock(&JM);
            break;
        }
        if (!final && atomic_load_explicit(&MEMUSE, memory_order_relaxed) >= JOB.cap) atomic_store(&JOB.stop, 1);
    }
    PF(if (!final) { atomic_fetch_add(&PFWORK, pf_now() - w0); for (pq = 0; pq < 5; pq++) { atomic_fetch_add(&PFG[pq], PFT[pq]); PFT[pq] = 0; } })
    return NULL;
}

static void run_job(Ctx **cs, int nthreads, pthread_t *th)
{
    const Layer *S = JOB.src; uint64_t rem = (uint64_t)((S->nsh - S->cursor) >> S->subbits) + (uint64_t)S->nleft + 1; int t, nt = nthreads;
    if ((uint64_t)nt > rem) nt = (int)rem;
    if (nt <= 1) { push_worker(cs[0]); return; }
    for (t = 0; t < nt; t++) pthread_create(&th[t], NULL, push_worker, cs[t]);
    for (t = 0; t < nt; t++) pthread_join(th[t], NULL);
}

/* Carry a complete batch S (at level S->R) to the top row.  S is consumed. */
static void engine(Layer *S, Layer *LV, Ctx **cs, int nthreads, pthread_t *th)
{
    const int R = S->R;
    if (R <= MEET) {                                        /* the rest is done backwards, see run() */
        const double t0 = now();
        JOB.src = S; JOB.dst = NULL; JOB.final = 1; atomic_store(&JOB.stop, 0);
        run_job(cs, nthreads, th);
        layer_free(S);
        TPUSH[R] += now() - t0;
        return;
    }
    while (layer_pending(S)) {
        Layer *D = &LV[R - 1];
        const int64_t use = atomic_load(&MEMUSE);
        int64_t room = (int64_t)((double)(MEMLIMIT - use) * (R - 1 <= MEET ? 0.95 : ALPHA));       /* the last table needs no room below it */
        double t0 = now(), t1;
        if (room < 0) room = 0;
        layer_plan(cs, S, D, room, nthreads, th);
        t1 = now(); TPLAN[R] += t1 - t0;
        JOB.src = S; JOB.dst = D; JOB.final = 0; JOB.cap = use + room; atomic_store(&JOB.stop, 0);
        run_job(cs, nthreads, th);
        layer_drop_slots(D);
        TPUSH[R] += now() - t1;
        BATCHES[R - 1]++;
        engine(D, LV, cs, nthreads, th);
    }
    layer_free(S);
}

/* ------------------------------------------------------------------------- */
/* one complete run                                                          */

static int NB, BRW[MAXN], BRH[MAXN];     /* optional fixed bottom row (testing), see bf_run */
static int KEEPCACHE;                    /* keep the cache for the next run (same n, same rules) */

typedef struct {
    int threads; double cache_bytes; size_t cut; int part_i, part_j, part_k; int wide;   /* slices part_i..part_j of part_k */
    /* results */
    u128 total; Stats st; size_t ncut; int rcut; double secs, peak; size_t phase1_states;
} Run;

static void setup(int n)
{
    int p;
    N = n;
    WIDEKEY = (RULES != 0xff);
    for (p = 0; p <= MAXN + 1; p++) { BW[p] = p ? bitsfor(p) : 0; BRT[p] = p ? bitsfor(p) : 0; BDT[p] = p ? bitsfor(2 * p - 1) : 0; }
}

static void *engine_monitor(void *arg)
{
    double last = now(); (void)arg;
    while (!atomic_load(&MONSTOP)) {
        usleep(200000);
        if (now() - last >= 30.0) {
            char line[512]; int R, o = 0; uint64_t ex = 0;
            last = now();
            for (R = 1; R <= N; R++) ex += atomic_load(&EXPANDED[R]);
            for (R = RCUT; R >= 2 && o < 440; R--) {            /* how far each level's current batch has been pushed */
                const Layer *L = &LEVELS[R]; const uint32_t nsh = L->nsh, cur = L->cursor;
                if (!L->sh || !nsh) continue;
                o += snprintf(line + o, sizeof line - (size_t)o, " %d:%.0f%%", R, 100.0 * (double)(cur > nsh ? nsh : cur) / (double)nsh);
            }
            line[o] = 0;
            fprintf(stderr, "  [%8.0fs] %.2f GB in tables, %.3e states pushed; rows left:done%s\n", last - T0, 1e-9 * (double)atomic_load(&MEMUSE), (double)ex, line);
        }
    }
    return NULL;
}

static int ENGINE_DFS;                   /* 1: depth-first with a cache instead of the streaming engine */

static void run(int n, Run *r)
{
    Table A, B; Ctx *c0; State st; uint8_t key[2 * MAXN * 4]; int len, R, t; size_t pos, i, lo, hi;
    pthread_t *th, mon; Ctx **cs;

    if (n < 1 || n > MAXN - 2) die("n out of range");
    T0 = now();
    setup(n);
    CW = (r->wide || n >= 18) ? 16 : 8;

    /* phase 1: breadth first, one thread, until the layer is big enough to share out */
    c0 = ctx_new(0); c0->mode = MODE_BFS;
    table_init(&A);
    memset(&st, 0, sizeof st);
    if (NB) {                                               /* fixed bottom row: the state above row 1 */
        int alive, q;
        st.m = NB; R = n - 1;
        for (q = 0; q < NB; q++) {
            st.w[q] = (uint8_t)BRW[q]; st.s[q] = 1;
            if (BRH[q] > 1) { st.open[q] = 1; st.lo[q] = st.hi[q] = (uint8_t)(BRH[q] - 1); }
        }
        alive = canon(&st, R);
        if (!alive || R == 0) {
            memset(&r->st, 0, sizeof r->st); r->total = alive ? START : 0; r->ncut = 0; r->rcut = R; r->phase1_states = 0; r->peak = 0;
            table_free(&A); ctx_free(c0); r->secs = now() - T0;
            return;
        }
    } else {
        st.m = 1; st.w[0] = (uint8_t)n; st.open[0] = 0; st.s[0] = (uint8_t)n;  /* "row 0": one closed block, cap n */
        canon(&st, n); R = n;
    }
    len = encode(&st, R, key); table_add(&A, key, len, START);
    r->phase1_states = 1;
    while (R > 1 && A.nrec < r->cut) {
        Gen *g = &c0->gen[R];
        table_init(&B); c0->next = &B;
        for (pos = 0; pos < A.used; ) {
            const uint8_t *rec = A.buf + pos; const int l = rec[0];
            memcpy(&c0->curcount, rec + 1 + l, 16);
            decode(rec + 1, R, &g->src);
            generate(c0, g, R);
            pos += (size_t)l + 17;
        }
        table_free(&A); A = B; R--;
        r->phase1_states += A.nrec;
        if (VERBOSE) fprintf(stderr, "  phase 1: %2d rows left, %zu states\n", R, A.nrec);
    }

    TPHASE1 = now() - T0;

    /* the cut layer, sorted; a slice (-p) is a contiguous piece of it */
    NCUT = A.nrec; RCUT = R;
    CUT = malloc((NCUT + 1) * sizeof *CUT);
    if (!CUT) die("out of memory");
    for (pos = 0, i = 0; pos < A.used; i++) { CUT[i] = A.buf + pos; pos += (size_t)A.buf[pos] + 17; }
    qsort(CUT, NCUT, sizeof *CUT, cmp_rec);
    lo = 0; hi = NCUT;
    if (r->part_k > 1) { lo = NCUT * (size_t)(r->part_i - 1) / (size_t)r->part_k; hi = NCUT * (size_t)(r->part_j < r->part_i ? r->part_i : r->part_j) / (size_t)r->part_k; }

    NTHREADS = r->threads; if (NTHREADS < 1) NTHREADS = 1;
    th = malloc((size_t)NTHREADS * sizeof *th); cs = malloc((size_t)NTHREADS * sizeof *cs);
    if (!th || !cs) die("out of memory");
    for (t = 0; t < NTHREADS; t++) cs[t] = ctx_new(t);
    GRAND = 0; memset(&GSTATS, 0, sizeof GSTATS); atomic_store(&DONE, 0); atomic_store(&MONSTOP, 0);

    if (ENGINE_DFS) {
        /* phase 2, depth first: completions of every cut state, through a shared cache */
        if (!SH) {
            double avg = 0;
            for (i = 0; i < NCUT; i++) avg += CUT[i][0];
            avg = NCUT ? avg / (double)NCUT : 8.0;
            cache_alloc(r->cache_bytes, 2.0 + CW + avg + 1.0);       /* keys of later rows are about this long too */
        }
        WA = malloc((size_t)NTHREADS * sizeof *WA); WB = malloc((size_t)NTHREADS * sizeof *WB);
        for (t = 0; t < NTHREADS; t++) { WA[t] = lo + (hi - lo) * (size_t)t / (size_t)NTHREADS; WB[t] = lo + (hi - lo) * (size_t)(t + 1) / (size_t)NTHREADS; }
        if (VERBOSE) {
            fprintf(stderr, "  cut: %zu states with %d rows left; cache %u shards x 2 x (%u bytes + %u slots) = %.2f GB; %d threads; %d-bit counts\n",
                    NCUT, RCUT, NSHARD, ACAP, NSLOT, 2.0e-9 * NSHARD * ((double)ACAP + 4.0 * NSLOT), NTHREADS, CW * 8);
            pthread_create(&mon, NULL, monitor, NULL);
        }
        for (t = 0; t < NTHREADS; t++) pthread_create(&th[t], NULL, worker, cs[t]);
        for (t = 0; t < NTHREADS; t++) pthread_join(th[t], NULL);
        if (VERBOSE) { atomic_store(&MONSTOP, 1); pthread_join(mon, NULL); }
        if (VERBOSE && atomic_load(&CACHED))
            fprintf(stderr, "  cache: %.1f bytes per record on average when a generation filled up\n", (double)atomic_load(&CACHEDBYTES) / (double)atomic_load(&CACHED));
        r->peak = 2.0 * NSHARD * ((double)ACAP + 4.0 * NSLOT);
        if (!KEEPCACHE) cache_free();
        free(WA); free(WB);
        table_free(&A);
    } else {
        /* phase 2, streaming: push the cut layer (or the slice of it) up row by row */
        /* The layers with 3 or fewer rows left are small (the look-ahead rules leave few states there),
         * while the ones just above are the largest.  So the forward sweep stops at MEET rows left and
         * every state S reached there contributes ways(S) * completions(S), the completions coming from
         * the depth-first code with a cache big enough for all states of the small layers below. */
        Layer *LV = calloc((size_t)n + 2, sizeof(Layer)), *L0; uint32_t nsh; int q;
        const double rec = 23.0 + CW, e3 = 5.4e6 * pow(2.6, n - 14), e2 = 1.1e5 * pow(2.0, n - 14);     /* sizes of those layers, roughly */
        const double need4 = 2.3 * rec * (e3 + e2) + 2e5, need3 = 2.3 * rec * e2 + 1e5;
        double cbytes;
        if (!LV) die("out of memory");
        MEET = MEETOPT ? MEETOPT : 4;
        if (MEET > RCUT) MEET = RCUT;
        cbytes = MEET >= 4 ? need4 * pow(4.0, MEET - 4) : MEET == 3 ? need3 : 0;
        if (cbytes > CFRAC * r->cache_bytes) cbytes = CFRAC * r->cache_bytes;
        if (MEET >= 3) cache_alloc(cbytes, 2.0 + CW + 15.0);
        atomic_store(&MEMUSE, 0); atomic_store(&MEMPEAK, 0); MEMLIMIT = (int64_t)(r->cache_bytes - (MEET >= 3 ? cbytes : 0));
        for (q = 0; q <= n + 1; q++) { atomic_store(&EXPANDED[q], 0); BATCHES[q] = 0; TPLAN[q] = TPUSH[q] = 0; }
        L0 = &LV[RCUT];
        nsh = (uint32_t)((hi - lo) / 256); if (nsh > 65536) nsh = 65536;
        layer_init(L0, RCUT, nsh, 0, NTHREADS);              /* nobody writes to it at the same time: one table per range */
        for (i = 0; i + 1 < L0->nrange; i++) {
            const uint8_t *rec = CUT[lo + (size_t)(i + 1) * (hi - lo) / L0->nrange]; uint64_t w[BW64];
            bound32(rec + 1, rec[0], w); L0->split[i] = w[0]; memcpy(L0->tail + (size_t)(BW64 - 1) * i, w + 1, 8 * (BW64 - 1));
        }
        for (i = lo; i < hi; i++) { u128 cnt; memcpy(&cnt, CUT[i] + 1 + CUT[i][0], 16); layer_add(L0, CUT[i] + 1, CUT[i][0], cnt); }
        layer_drop_slots(L0);
        table_free(&A);
        LEVELS = LV;
        if (VERBOSE) {
            fprintf(stderr, "  cut: %zu states with %d rows left (%.1fs on one thread); streaming down to %d rows left with %.3f GB for tables, then a %.3f GB cache; %d threads; %d-bit counts\n",
                    NCUT, RCUT, TPHASE1, MEET, 1e-9 * (double)MEMLIMIT, MEET >= 3 ? 1e-9 * cbytes : 0.0, NTHREADS, CW * 8);
            pthread_create(&mon, NULL, engine_monitor, NULL);
        }
        engine(L0, LV, cs, NTHREADS, th);
        if (VERBOSE) {
            atomic_store(&MONSTOP, 1); pthread_join(mon, NULL);
            for (q = RCUT; q >= 2; q--) {
                uint64_t e = 0, rw = 0, mx = 0;
                for (t = 0; t < NTHREADS; t++) { e += cs[t]->lvl[q]; rw += cs[t]->lvlrows[q]; if (cs[t]->lvlmax[q] > mx) mx = cs[t]->lvlmax[q]; }
                fprintf(stderr, "  rows left %2d: %14llu states expanded (%5.1f rows each, at most %llu), ", q, (unsigned long long)e, e ? (double)rw / (double)e : 0.0, (unsigned long long)mx);
                if (q > MEET) fprintf(stderr, "streamed in %llu batch%s; %.1fs, and %.1fs choosing key ranges\n",
                                      (unsigned long long)(q == RCUT ? 1 : BATCHES[q]), (q == RCUT || BATCHES[q] == 1) ? "" : "es", TPUSH[q], TPLAN[q]);
                else if (q == MEET) fprintf(stderr, "streamed in %llu batch%s; %.1fs including the rows above it\n",
                                            (unsigned long long)(q == RCUT ? 1 : BATCHES[q]), (q == RCUT || BATCHES[q] == 1) ? "" : "es", TPUSH[q]);
                else fprintf(stderr, "through the cache\n");
            }
            if (MEET >= 3) fprintf(stderr, "  cache: %llu rotations (0 = nothing was ever dropped)\n", (unsigned long long)atomic_load(&ROTATIONS));
            PF({ const double a = (double)atomic_load(&PFG[3]) + 1e-9, w = (double)atomic_load(&PFWORK) + 1e-9;
                 fprintf(stderr, "  profile: %.3e table updates, %.2f%% put aside; ticks each: %.0f finding the table, %.0f getting its lock, %.0f in the table; that is %.1f%% + %.1f%% + %.1f%% of the streaming threads' time (%.3e ticks)\n",
                         a, 100.0 * (double)atomic_load(&PFG[4]) / a, (double)atomic_load(&PFG[0]) / a, (double)atomic_load(&PFG[1]) / a, (double)atomic_load(&PFG[2]) / a,
                         100.0 * (double)atomic_load(&PFG[0]) / w, 100.0 * (double)atomic_load(&PFG[1]) / w, 100.0 * (double)atomic_load(&PFG[2]) / w, w);
                 for (q = 0; q < 5; q++) atomic_store(&PFG[q], 0);
                 atomic_store(&PFWORK, 0); })
        }
        LEVELS = NULL; free(LV);
        for (t = 0; t < NTHREADS; t++) {
            GRAND += cs[t]->total;
            GSTATS.rows += cs[t]->st.rows; GSTATS.dead += cs[t]->st.dead; GSTATS.trans += cs[t]->st.trans; GSTATS.expand += cs[t]->st.expand;
            GSTATS.hits += cs[t]->st.hits; GSTATS.lookups += cs[t]->st.lookups;
        }
        r->peak = (double)atomic_load(&MEMPEAK) + (MEET >= 3 ? cbytes : 0);
        if (MEET >= 3) cache_free();
    }

    r->total = GRAND; r->st = GSTATS; r->ncut = NCUT; r->rcut = RCUT;
    r->st.rows += c0->st.rows; r->st.dead += c0->st.dead; r->st.trans += c0->st.trans;
    for (t = 0; t < NTHREADS; t++) ctx_free(cs[t]);
    free(th); free(cs); free(CUT); CUT = NULL;
    ctx_free(c0);
    r->secs = now() - T0;
}

/* ------------------------------------------------------------------------- */
/* brute force straight from the definition                                  */
/*                                                                           */
/* Shares nothing with the transfer matrix above.  Rectangles are placed one */
/* at a time at the lowest (then leftmost) empty cell; a new rectangle is     */
/* compared with every cell that touches it from below, from the left and    */
/* (where already filled) from the right.  Every pair of adjacent cells of   */
/* different rectangles is compared exactly once, when the later of the two   */
/* is placed, so the tilings counted are exactly those of the definition.    */

/* reference version, as plain as possible (selftest only) */
static int BN; static uint8_t BWg[MAXN][MAXN], BHg[MAXN][MAXN]; static int BHT[MAXN];

static uint64_t brute_rec(void)
{
    int x = 0, y, xx, yy, w, h, maxw; uint64_t tot = 0;
    for (xx = 1; xx < BN; xx++) if (BHT[xx] < BHT[x]) x = xx;       /* lowest, then leftmost, empty cell */
    y = BHT[x];
    if (y == BN) return 1;
    for (maxw = 1; x + maxw < BN && BHT[x + maxw] == y; maxw++) ;
    for (w = 1; w <= maxw; w++)
        for (h = 1; y + h <= BN; h++) {
            int ok = 1;
            if (y > 0) for (xx = x; xx < x + w && ok; xx++) if (BWg[y-1][xx] < w || BHg[y-1][xx] < h) ok = 0;
            if (x > 0) for (yy = y; yy < y + h && ok; yy++) if (BHT[x-1] > yy && (BWg[yy][x-1] < w || BHg[yy][x-1] < h)) ok = 0;
            if (x + w < BN) for (yy = y; yy < y + h && ok; yy++) if (BHT[x+w] > yy && (BWg[yy][x+w] > w || BHg[yy][x+w] > h)) ok = 0;
            if (!ok) continue;
            for (yy = y; yy < y + h; yy++) for (xx = x; xx < x + w; xx++) { BWg[yy][xx] = (uint8_t)w; BHg[yy][xx] = (uint8_t)h; }
            for (xx = x; xx < x + w; xx++) BHT[xx] += h;
            tot += brute_rec();
            for (xx = x; xx < x + w; xx++) BHT[xx] -= h;
        }
    return tot;
}
static uint64_t brute(int n) { BN = n; memset(BHT, 0, sizeof BHT); return brute_rec(); }

/* fast version: the same enumeration with early exits, shared out to threads.
 * The first few placements are enumerated once and stored as tasks. */
typedef struct {
    int n, id, plen;
    int ht[MAXN + 1];                       /* filled height of each column */
    uint8_t W[MAXN][MAXN], H[MAXN][MAXN];   /* [y][x]: width and height of the rectangle on that cell */
    uint8_t path[2 * MAXN * MAXN];          /* placements made so far while splitting */
    uint64_t total;
} BF;

static uint8_t *BFTASK; static size_t BFNTASK, BFCAP; static int BFLEN, BFPI = 1, BFPJ = 1, BFPK = 1;
static _Atomic size_t BFNEXT, BFDONE;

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
    int x = 0, xx, yy, y2, y, w, h, maxw, minWb = 255, minHb = 255, ltop;
    uint64_t tot = 0;
    for (xx = 1; xx < n; xx++) if (c->ht[xx] < c->ht[x]) x = xx;
    y = c->ht[x];
    if (y == n) return 1;                                   /* board full */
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
    for (w = 1; w <= maxw; w++) {
        int hmax = n - y, minHl = 255, maxHr = 0;
        const int rtop = (w == maxw && x + w < n) ? c->ht[x+w] : 0;    /* same for the column on the right */
        if (y > 0) {                                        /* cells below: at least as wide and as tall */
            const int cw = c->W[y-1][x+w-1], ch = c->H[y-1][x+w-1];
            if (cw < minWb) minWb = cw;
            if (ch < minHb) minHb = ch;
            if (w > minWb) break;                           /* wider ones fail too */
            if (hmax > minHb) hmax = minHb;
        }
        for (h = 1; h <= hmax; h++) {
            yy = y + h - 1;
            if (yy < ltop) {                                /* cell on the left: at least as wide and as tall */
                if (c->W[yy][x-1] < w) break;
                if (c->H[yy][x-1] < minHl) minHl = c->H[yy][x-1];
            }
            if (h > minHl) break;                           /* taller ones fail too */
            if (yy < rtop) {                                /* cell on the right: at most as wide and as tall */
                if (c->W[yy][x+w] > w) break;
                if (c->H[yy][x+w] > maxHr) maxHr = c->H[yy][x+w];
            }
            if (h < maxHr) continue;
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
        if ((int)(i % (size_t)BFPK) < BFPI - 1 || (int)(i % (size_t)BFPK) > BFPJ - 1) continue;
        t = BFTASK + i * (size_t)BFLEN;
        memcpy(c->ht, base, sizeof base);
        for (j = 0; j < BFLEN; j += 2) bf_place(c, t[j], t[j+1]);
        c->total += bf_rec(c, -1);
        atomic_fetch_add(&BFDONE, 1);
    }
    return NULL;
}

static void *bf_monitor(void *arg)
{
    double last = now(); (void)arg;
    while (!atomic_load(&MONSTOP)) {
        usleep(200000);
        if (now() - last >= 30.0) {
            size_t d = atomic_load(&BFDONE) * (size_t)BFPK / (size_t)(BFPJ - BFPI + 1);
            last = now();
            fprintf(stderr, "  [%8.0fs] brute force: about %zu of %zu tasks done (%.2f%%)\n", last - T0, d, BFNTASK, 100.0 * (double)d / (double)(BFNTASK ? BFNTASK : 1));
        }
    }
    return NULL;
}

/* (NB, BRW, BRH: a bottom row fixed in advance, for testing) */
static u128 bf_run(int n, int threads, int part_i, int part_j, int part_k)
{
    BF *c0 = calloc(1, sizeof(BF)), **cs; pthread_t *th, mon; uint64_t pre; u128 total; int depth, t, i;
    if (!c0) die("out of memory");
    if (threads < 1) threads = 1;
    T0 = now();
    c0->n = n;
    for (i = 0; i < NB; i++) bf_place(c0, BRW[i], BRH[i]);
    for (depth = 1; ; depth++) {                            /* split deep enough for an even load */
        BFNTASK = 0; BFLEN = 2 * depth; c0->plen = 0;
        pre = bf_rec(c0, depth);
        if (BFNTASK == 0 || BFNTASK >= 200000 || depth >= 10) break;
    }
    BFPK = part_k < 1 ? 1 : part_k; BFPI = part_i < 1 ? 1 : part_i; BFPJ = part_j < BFPI ? BFPI : part_j;
    atomic_store(&BFNEXT, 0); atomic_store(&BFDONE, 0); atomic_store(&MONSTOP, 0);
    th = malloc((size_t)threads * sizeof *th); cs = malloc((size_t)threads * sizeof *cs);
    for (t = 0; t < threads; t++) {
        cs[t] = malloc(sizeof(BF));
        if (!cs[t]) die("out of memory");
        *cs[t] = *c0; cs[t]->id = t; cs[t]->total = 0;
    }
    if (VERBOSE) { fprintf(stderr, "  brute force: %zu tasks of %d placements, %d threads\n", BFNTASK, depth, threads); pthread_create(&mon, NULL, bf_monitor, NULL); }
    for (t = 0; t < threads; t++) pthread_create(&th[t], NULL, bf_worker, cs[t]);
    total = (BFPI == 1) ? pre : 0;                          /* tilings finished while splitting */
    for (t = 0; t < threads; t++) { pthread_join(th[t], NULL); total += cs[t]->total; free(cs[t]); }
    if (VERBOSE) { atomic_store(&MONSTOP, 1); pthread_join(mon, NULL); }
    free(th); free(cs); free(c0); free(BFTASK); BFTASK = NULL; BFCAP = 0;
    return total;
}

/* Count the last row by plain enumeration (checks nfill). */
static u128 leaves_check(int n)
{
    /* run phase 1 down to one row left, then compare nfill with the generator for every state */
    Table A, B; Ctx *c0; State st; uint8_t key[2 * MAXN * 4]; int len, R; size_t pos; u128 total = 0;
    setup(n); c0 = ctx_new(0); c0->mode = MODE_BFS; table_init(&A);
    memset(&st, 0, sizeof st); st.m = 1; st.w[0] = (uint8_t)n; st.s[0] = (uint8_t)n; canon(&st, n);
    len = encode(&st, n, key); table_add(&A, key, len, 1);
    for (R = n; R > 1; R--) {
        Gen *g = &c0->gen[R];
        table_init(&B); c0->next = &B;
        for (pos = 0; pos < A.used; ) {
            const uint8_t *rec = A.buf + pos; const int l = rec[0];
            memcpy(&c0->curcount, rec + 1 + l, 16); decode(rec + 1, R, &g->src); generate(c0, g, R);
            pos += (size_t)l + 17;
        }
        table_free(&A); A = B;
    }
    c0->mode = MODE_LEAVES;
    for (pos = 0; pos < A.used; ) {
        const uint8_t *rec = A.buf + pos; const int l = rec[0]; u128 cnt, a, b; Gen *g = &c0->gen[1];
        memcpy(&cnt, rec + 1 + l, 16); decode(rec + 1, 1, &g->src);
        a = nfill(c0, &g->src);
        generate(c0, g, 1); b = g->sum;
        if (a != b) { fprintf(stderr, "nfill mismatch at n=%d\n", n); exit(1); }
        total += cnt * a;
        pos += (size_t)l + 17;
    }
    table_free(&A); ctx_free(c0);
    return total;
}

/* Transposing a tiling gives a tiling, so the number of tilings whose bottom-left
 * rectangle is w x h must equal the number with h x w.  The transfer matrix
 * treats widths and heights completely differently, which makes this a sharp
 * test of it at sizes far beyond the reach of brute force.  Returns 1 if the
 * matrix is symmetric; *sum gets the total, which is a(n) again. */
static int symmetry(int n, const Run *r0, u128 *sum, int show)
{
    static u128 M[MAXN + 1][MAXN + 1]; int w, h, ok = 1, verbose = VERBOSE; char buf[48], buf2[48]; double t0 = now();
    const int engine = ENGINE_DFS;
    VERBOSE = 0; KEEPCACHE = 1; ENGINE_DFS = 1; *sum = 0;            /* depth first: the cache serves all the runs */
    for (w = 1; w <= n; w++) {
        for (h = 1; h <= n; h++) {
            Run r = *r0;
            FW = w; FH = h; r.part_i = r.part_j = r.part_k = 1;
            run(n, &r);
            M[w][h] = r.total; *sum += r.total;
        }
        if (verbose) fprintf(stderr, "  [%8.0fs] bottom-left rectangles of width %d done\n", now() - t0, w);
    }
    FW = FH = 0; KEEPCACHE = 0; cache_free(); VERBOSE = verbose; ENGINE_DFS = engine;
    for (w = 1; w <= n; w++) for (h = 1; h < w; h++) if (M[w][h] != M[h][w]) {
        ok = 0;
        printf("  NOT SYMMETRIC: %d x %d: %s, %d x %d: %s\n", w, h, u128str(M[w][h], buf), h, w, u128str(M[h][w], buf2));
    }
    if (show) for (w = 1; w <= n; w++) for (h = 1; h <= w; h++) if (M[w][h]) printf("  bottom-left %2d x %-2d (and %2d x %-2d): %s\n", w, h, h, w, u128str(M[w][h], buf));
    return ok;
}

/* The transpose check for when memory is short (-T): 2n ordinary runs, see the top of the file. */
static int marginals(int n, const Run *r0, u128 *sum, int show)
{
    u128 gw, gh, sw = 0; int k, ok = 1; char buf[48], buf2[48];
    for (k = 1; k <= n; k++) {
        Run r = *r0; double tw, th;
        r.part_i = r.part_j = r.part_k = 1;
        FW = k; FH = 0; run(n, &r); gw = r.total; tw = r.secs;
        r = *r0; r.part_i = r.part_j = r.part_k = 1;
        FW = 0; FH = k; run(n, &r); gh = r.total; th = r.secs;
        sw += gw;
        if (gw != gh) ok = 0;
        if (show || gw != gh) {
            printf("  bottom-left width %2d: %s (%.1fs)   height %2d: %s (%.1fs)%s\n", k, u128str(gw, buf), tw, k, u128str(gh, buf2), th, gw == gh ? "" : "   DIFFERENT");
            fflush(stdout);
        }
    }
    FW = FH = 0;
    *sum = sw;
    return ok;
}

/* a(n) from the classes of the bottom-left rectangle (-W), see the top of the file.
 * all = 0: only the classes with w >= h; a(n) = twice those with w > h plus those with w = h.
 * all = 1: the classes with w < h as well, and each must equal its mirror image.
 * Every class is one ordinary run.  Returns 1 unless a pair disagrees. */
static int wideclasses(int n, const Run *r0, u128 *sum, int all, int show)
{
    static u128 M[MAXN + 1][MAXN + 1]; int w, h, ok = 1; const int verbose = VERBOSE; char buf[48], buf2[48]; u128 s = 0;
    VERBOSE = 0;
    for (h = 1; h <= n; h++)
        for (w = all ? 1 : h; w <= n; w++) {
            Run r = *r0;
            r.part_i = r.part_j = r.part_k = 1;
            FW = w; FH = h; run(n, &r); M[w][h] = r.total;
            if (show) { printf("  bottom-left %2d x %-2d: %s  (%.1fs)\n", w, h, u128str(r.total, buf), r.secs); fflush(stdout); }
        }
    FW = FH = 0; VERBOSE = verbose;
    for (w = 1; w <= n; w++) for (h = 1; h <= w; h++) s += (w > h ? 2 : 1) * M[w][h];
    if (all)
        for (w = 1; w <= n; w++) for (h = 1; h < w; h++) if (M[w][h] != M[h][w]) {
            ok = 0;
            printf("  NOT SYMMETRIC: %d x %d: %s, %d x %d: %s\n", w, h, u128str(M[w][h], buf), h, w, u128str(M[h][w], buf2));
        }
    *sum = s;
    return ok;
}

static int selftest(int threads)
{
    char buf[48], buf2[48]; int n, ok = 1, k; Run r;
    static const struct { unsigned rules; size_t cut; double cache; int th; int maxn; int dfs; int meet; const char *name; } cfg[] = {
        { 0xff, 20000, 256e6, 0, 11, 0, 0, "streaming engine" },
        { 0xff, 1,     256e6, 1, 10, 0, 0, "streaming from the first row, 1 thread" },
        { 0xff, 300,   3e5,   0, 10, 0, 0, "streaming, 300 KB (many batches)" },
        { 0xff, 300,   3e4,   3, 9,  0, 0, "streaming, 30 KB (tiny batches)" },
        { 0xff, 300,   2e5,   0, 10, 0, 1, "streaming to the last row, 200 KB" },
        { 0xff, 300,   2e5,   0, 10, 0, 2, "streaming, completions from 2 rows left" },
        { 0xff, 300,   2e5,   0, 10, 0, 3, "streaming, completions from 3 rows left" },
        { 0xff, 300,   4e5,   0, 10, 0, 6, "streaming, completions from 6 rows left" },
        { 0xff, 20000, 256e6, 0, 11, 1, 0, "depth-first engine" },
        { 0xff, 1,     256e6, 1, 10, 1, 0, "depth-first from the first row, 1 thread" },
        { 0xff, 300,   2e5,   0, 10, 1, 0, "depth-first, tiny cache (evictions)" },
        { 0xff, 1u << 30, 16e6, 1, 10, 0, 0, "phase 1 only" },
        { 0x00, 20000, 256e6, 0, 9,  0, 0, "no optional rules" },
        { 0x1f, 20000, 256e6, 0, 10, 0, 0, "no look-ahead rules" },
        { 0x7f, 20000, 256e6, 0, 10, 1, 0, "simple s clamp (depth-first)" },
    };
    printf("selftest\n");
    for (n = 1; n <= 8; n++) {
        uint64_t b = brute(n);
        snprintf(buf, sizeof buf, "%llu", (unsigned long long)b);
        if (strcmp(buf, OEIS[n-1])) { ok = 0; printf("  brute force n=%d: %s  MISMATCH (OEIS %s)\n", n, buf, OEIS[n-1]); }
    }
    printf("  brute force from the definition, n = 1..8: %s\n", ok ? "ok" : "FAILED");
    {   int good = 1; double t0 = now();
        for (n = 1; n <= 9; n++) if (strcmp(u128str(bf_run(n, threads, 1, 1, 1), buf), OEIS[n-1])) { good = 0; printf("  threaded brute force n=%d: %s  MISMATCH\n", n, buf); }
        { u128 sum = 0; int i; for (i = 1; i <= 3; i++) sum += bf_run(8, threads, i, i, 3); if (strcmp(u128str(sum, buf), OEIS[7])) { good = 0; printf("  brute force slices n=8: %s MISMATCH\n", buf); } }
        printf("  threaded brute force, n = 1..9, and in three slices: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   /* fix the bottom row in every possible way: transfer matrix = brute force, and the parts add up to a(n) */
        int good = 1, rows = 0; double t0 = now();
        for (n = 1; n <= 7; n++) {
            u128 sum = 0; int stack_w[MAXN], stack_h[MAXN], depth = 0, used = 0, w, h, back;
            /* depth-first over rows of blocks with weakly decreasing widths and heights */
            stack_w[0] = 0; stack_h[0] = 0;
            for (;;) {
                back = 0;
                if (used == n) {
                    u128 a, b; int q;
                    NB = depth; for (q = 0; q < depth; q++) { BRW[q] = stack_w[q]; BRH[q] = stack_h[q]; }
                    memset(&r, 0, sizeof r); r.threads = 1; r.cache_bytes = 4e6; r.cut = 20; run(n, &r); a = r.total;
                    b = bf_run(n, 1, 1, 1, 1);
                    NB = 0; rows++;
                    if (a != b) { if (good) printf("  bottom row check n=%d: transfer matrix %s, brute force %s  MISMATCH\n", n, u128str(a, buf), u128str(b, buf2)); good = 0; }
                    sum += a; back = 1;
                } else {
                    /* next candidate for position `depth`: first try (wmax, hmax), then count down */
                    w = depth ? stack_w[depth-1] : n; h = depth ? stack_h[depth-1] : n;
                    if (w > n - used) w = n - used;
                    stack_w[depth] = w; stack_h[depth] = h; used += w; depth++;
                    continue;
                }
                while (back) {                              /* advance the last block: lower h, then lower w */
                    if (depth == 0) break;
                    depth--; used -= stack_w[depth];
                    if (stack_h[depth] > 1) { stack_h[depth]--; used += stack_w[depth]; depth++; back = 0; }
                    else if (stack_w[depth] > 1) { stack_w[depth]--; stack_h[depth] = depth ? stack_h[depth-1] : n; used += stack_w[depth]; depth++; back = 0; }
                }
                if (back) break;
            }
            if (strcmp(u128str(sum, buf), OEIS[n-1])) { good = 0; printf("  bottom rows of n=%d add up to %s  MISMATCH\n", n, buf); }
        }
        printf("  every bottom row for n = 1..7 (%d rows): transfer matrix = brute force, sums = a(n): %s  (%.1fs)\n", rows, good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    for (n = 1; n <= 9; n++) { RULES = 0xff; if (strcmp(u128str(leaves_check(n), buf), OEIS[n-1])) { ok = 0; printf("  last-row check n=%d MISMATCH\n", n); } }
    for (n = 1; n <= 8; n++) { RULES = 0; if (strcmp(u128str(leaves_check(n), buf), OEIS[n-1])) { ok = 0; printf("  last-row check (rules off) n=%d MISMATCH\n", n); } }
    RULES = 0xff;
    printf("  last-row formula against enumeration, n = 1..9: %s\n", ok ? "ok" : "FAILED");
    {   /* every subset of the optional rules must give the same numbers */
        unsigned mask; int good = 1; double t0 = now();
        for (mask = 0; mask < 256; mask++)
            for (n = 1; n <= 8; n++) {
                memset(&r, 0, sizeof r);
                RULES = mask; r.threads = 1 + (int)(mask % 3); r.cache_bytes = (mask & 1) ? 8e6 : 2e5; r.cut = 50;
                ENGINE_DFS = (int)((mask >> 1) & 1) ^ (int)((mask >> 6) & 1); MEETOPT = 1 + (int)(mask % 5);
                run(n, &r);
                ENGINE_DFS = 0; MEETOPT = 0;
                if (strcmp(u128str(r.total, buf), OEIS[n-1])) { if (good) printf("  rule mask %u: n=%d gives %s, OEIS %s  MISMATCH\n", mask, n, buf, OEIS[n-1]); good = 0; }
            }
        RULES = 0xff;
        printf("  all 256 rule masks (both engines), n = 1..8: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    for (k = 0; k < (int)(sizeof cfg / sizeof cfg[0]); k++) {
        int good = 1; double t0 = now();
        for (n = 1; n <= cfg[k].maxn; n++) {
            memset(&r, 0, sizeof r);
            RULES = cfg[k].rules; r.threads = cfg[k].th ? cfg[k].th : threads; r.cache_bytes = cfg[k].cache; r.cut = cfg[k].cut;
            ENGINE_DFS = cfg[k].dfs; MEETOPT = cfg[k].meet;
            run(n, &r);
            ENGINE_DFS = 0; MEETOPT = 0;
            if (strcmp(u128str(r.total, buf), OEIS[n-1])) { good = 0; printf("  %s: n=%d gives %s, OEIS %s  MISMATCH\n", cfg[k].name, n, buf, OEIS[n-1]); }
        }
        RULES = 0xff;
        printf("  %-42s n = 1..%-2d %s  (%.1fs)\n", cfg[k].name, cfg[k].maxn, good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; double t0 = now(); u128 sum;
        for (n = 1; n <= 10; n++) {
            memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = 64e6; r.cut = 200;
            if (!symmetry(n, &r, &sum, 0)) good = 0;
            if (strcmp(u128str(sum, buf), OEIS[n-1])) { good = 0; printf("  symmetry check n=%d: parts add up to %s  MISMATCH\n", n, buf); }
        }
        printf("  bottom-left rectangle w x h versus h x w, n = 1..10: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; double t0 = now(); u128 sum;
        for (n = 1; n <= 10; n++) {                         /* alternating engines, plenty of memory and very little */
            memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = (n & 1) ? 64e6 : 3e5; r.cut = (n & 1) ? 200 : 2000;
            ENGINE_DFS = (n % 3 == 0);
            if (!marginals(n, &r, &sum, 0)) good = 0;
            ENGINE_DFS = 0;
            if (strcmp(u128str(sum, buf), OEIS[n-1])) { good = 0; printf("  width/height check n=%d: widths add up to %s  MISMATCH\n", n, buf); }
        }
        printf("  bottom-left width k versus height k, n = 1..10: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; double t0 = now(); u128 sum;
        for (n = 1; n <= 10; n++) {                         /* every class as a run of its own, alternating engines */
            memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = (n & 1) ? 3e5 : 64e6; r.cut = (n & 1) ? 2000 : 200;
            ENGINE_DFS = (n % 3 == 1);
            if (!wideclasses(n, &r, &sum, n <= 9, 0)) good = 0;
            ENGINE_DFS = 0;
            if (strcmp(u128str(sum, buf), OEIS[n-1])) { good = 0; printf("  wide classes n=%d: 2 * (w > h) + (w = h) = %s  MISMATCH\n", n, buf); }
        }
        printf("  twice the wide classes plus the square ones, n = 1..10: %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    {   int good = 1; double t0 = now();
        for (n = 1; n <= 11; n++) {                         /* 128-bit counts (what n >= 18 uses), both engines, memory short and not */
            memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = (n & 1) ? 64e6 : 3e5; r.cut = (n & 2) ? 2000 : 200; r.part_i = r.part_j = r.part_k = 1; r.wide = 1;
            ENGINE_DFS = (n % 3 == 2);
            run(n, &r);
            ENGINE_DFS = 0;
            if (strcmp(u128str(r.total, buf), OEIS[n-1])) { good = 0; printf("  128-bit counts: n=%d gives %s, OEIS %s  MISMATCH\n", n, buf, OEIS[n-1]); }
        }
        for (n = 5; n <= 11; n++) {                         /* the same with 2^k ways to reach the empty board: every count is a
                                                             * multiple of 2^k and needs the high half; k = 80 - 2n keeps a(n) * 2^k
                                                             * between 2^92 and 2^93 */
            const int k = 80 - 2 * n; const u128 lowmask = ((u128)1 << k) - 1;
            memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = (n == 7 || n == 9) ? 3e5 : 64e6; r.cut = (n & 2) ? 200 : 2000; r.part_i = r.part_j = r.part_k = 1; r.wide = 1;
            ENGINE_DFS = (n == 6 || n == 8); START = (u128)1 << k;
            run(n, &r);
            ENGINE_DFS = 0; START = 1;
            if ((r.total & lowmask) || strcmp(u128str(r.total >> k, buf), OEIS[n-1])) { good = 0; printf("  128-bit counts: n=%d with 2^%d starting ways gives %s * 2^%d (+ %s), OEIS %s  MISMATCH\n", n, k, buf, k, (r.total & lowmask) ? "a remainder" : "0", OEIS[n-1]); }
        }
        printf("  128-bit counts, also scaled by 2^k         n = 1..11 %s  (%.1fs)\n", good ? "ok" : "FAILED", now() - t0);
        if (!good) ok = 0;
    }
    /* slices must add up */
    { u128 sum = 0; int i; for (i = 1; i <= 3; i++) { memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = 64e6; r.cut = 5000; r.part_i = r.part_j = i; r.part_k = 3; run(10, &r); sum += r.total; }
      if (strcmp(u128str(sum, buf), OEIS[9])) { ok = 0; printf("  slices 1/3+2/3+3/3 for n=10: %s MISMATCH\n", buf); } else printf("  three slices of n=10 add up: ok\n"); }
    { u128 sum = 0; int i; for (i = 0; i < 3; i++) {                           /* 1/7 + 2-5/7 + 6-7/7, alternating engines */
          static const int a[3] = { 1, 2, 6 }, b[3] = { 1, 5, 7 };
          memset(&r, 0, sizeof r); r.threads = threads; r.cache_bytes = 64e6; r.cut = 5000; r.part_i = a[i]; r.part_j = b[i]; r.part_k = 7;
          ENGINE_DFS = i & 1; run(10, &r); ENGINE_DFS = 0; sum += r.total; }
      if (strcmp(u128str(sum, buf), OEIS[9])) { ok = 0; printf("  slices 1/7 + 2-5/7 + 6-7/7 for n=10: %s MISMATCH\n", buf); } else printf("  slice ranges of n=10 add up: ok\n"); }
    printf(ok ? "selftest PASSED\n" : "selftest FAILED\n");
    return ok ? 0 : 1;
}

/* ------------------------------------------------------------------------- */

static void usage(void)
{
    fprintf(stderr,
        "usage: a402657 [options] n\n"
        "  -t T     threads (default: online CPUs)\n"
        "  -m GB    memory for the tables (default 4); less memory = more batches = more time, same answer\n"
        "  -D       depth-first engine with a cache of -m GB instead of the streaming engine (cross-check)\n"
        "  -c K     size of the phase-1 layer that is shared out to the threads (default 200000)\n"
        "  -p i/k   only slice i of k of the work (run the k slices anywhere and add the results);\n"
        "           -p i-j/k does slices i to j in one go, which costs less than doing them one by one\n"
        "  -w       128-bit counts (automatic for n >= 18)\n"
        "  -X k     start with 2^k ways to reach the empty board (testing the 128-bit counts: the result is 2^k * a(n))\n"
        "  -v       progress and statistics on stderr\n"
        "  -s       selftest\n"
        "  -b       count by brute force from the definition instead (independent check; hours beyond n = 12)\n"
        "  -S       transpose check: count by bottom-left rectangle, w x h must equal h x w, parts must add up to a(n)\n"
        "  -T       the same check in 2n runs that need no more memory than a normal one: bottom-left width k and\n"
        "           bottom-left height k must be equally frequent for every k, and the widths must add up to a(n)\n"
        "  -W       a(n) from the tilings whose bottom-left rectangle is at least as wide as tall (mirror symmetry):\n"
        "           several times faster and far less memory; n(n+1)/2 runs, -v lists them.  -WW counts the other\n"
        "           classes too and checks that every w x h count equals the h x w count (about 8 times the work of -W)\n"
        "  -B ROW   count only the tilings whose bottom row is ROW = w1xh1,w2xh2,... (testing; with or without -b)\n"
        "  -F wxh   count only the tilings whose bottom-left rectangle is w x h (testing); 0 = any, so\n"
        "           -F kx0 (width k) and -F 0xk (height k) must give the same number\n"
        "  -r MASK  canonicalisation rule mask (testing; default 255)\n"
        "  -M R     streaming engine: switch to cached completion counts at R rows left (default 4)\n"
        "  -C f     at most this share of -m for that cache (default 0.25);  -a f  share of free memory per batch (default 0.5)\n"
        "  -K b     streaming engine: 2^b tables, each with its own lock, per key range (default 0; more was slower)\n");
    exit(2);
}

int main(int argc, char **argv)
{
    Run r; int opt, n, dotest = 0, dobrute = 0, dosym = 0, dotrans = 0, dowide = 0, cutset = 0, tw = 0; char buf[48], what[96], slice[48] = ""; struct rusage ru; const char *rowspec = NULL;
    memset(&r, 0, sizeof r);
    r.threads = (int)sysconf(_SC_NPROCESSORS_ONLN); r.cache_bytes = 4e9; r.cut = 200000; r.part_i = r.part_j = 1; r.part_k = 1;
    while ((opt = getopt(argc, argv, "t:m:c:p:wr:vsbB:F:STWDa:M:C:K:X:")) != -1) {
        switch (opt) {
        case 't': r.threads = atoi(optarg); break;
        case 'm': r.cache_bytes = atof(optarg) * 1e9; break;
        case 'c': r.cut = (size_t)atoll(optarg); cutset = 1; break;
        case 'p':
            if (sscanf(optarg, "%d-%d/%d", &r.part_i, &r.part_j, &r.part_k) != 3) {
                if (sscanf(optarg, "%d/%d", &r.part_i, &r.part_k) != 2) usage();
                r.part_j = r.part_i;
            }
            if (r.part_i < 1 || r.part_j < r.part_i || r.part_j > r.part_k) usage();
            if (r.part_j > r.part_i) snprintf(slice, sizeof slice, "slices %d-%d/%d", r.part_i, r.part_j, r.part_k);
            else snprintf(slice, sizeof slice, "slice %d/%d", r.part_i, r.part_k);
            break;
        case 'w': r.wide = 1; break;
        case 'X': { const int k = atoi(optarg); if (k < 0 || k > 100) die("-X: 0..100"); START = (u128)1 << k; r.wide = 1; } break;
        case 'r': RULES = (unsigned)strtoul(optarg, NULL, 0); break;
        case 'v': VERBOSE = 1; break;
        case 's': dotest = 1; break;
        case 'b': dobrute = 1; break;
        case 'B': rowspec = optarg; break;
        case 'F': if (sscanf(optarg, "%dx%d", &FW, &FH) != 2 || FW < 0 || FH < 0 || FW + FH == 0) usage(); break;
        case 'S': dosym = 1; break;
        case 'T': dotrans = 1; break;
        case 'W': dowide++; break;
        case 'D': ENGINE_DFS = 1; break;
        case 'a': ALPHA = atof(optarg); if (ALPHA <= 0 || ALPHA > 1) usage(); break;
        case 'C': CFRAC = atof(optarg); if (CFRAC <= 0 || CFRAC > 0.9) usage(); break;
        case 'M': MEETOPT = atoi(optarg); if (MEETOPT < 1 || MEETOPT > MAXN) usage(); break;
        case 'K': SUBBITS = atoi(optarg); if (SUBBITS < 0 || SUBBITS > 8) usage(); break;
        default: usage();
        }
    }
    if (dotest) return selftest(r.threads);
    if (optind >= argc) usage();
    n = atoi(argv[optind]);
    if (n < 1 || n > MAXN - 2) die("n out of range");
    snprintf(what, sizeof what, "a(%d)", n);
    if (rowspec) {
        const char *q = rowspec; int w, h, used;
        while (*q) {
            if (NB >= MAXN || sscanf(q, "%dx%d%n", &w, &h, &used) != 2 || w < 1 || h < 1 || h > n) die("bad -B row");
            if (NB && (w > BRW[NB-1] || h > BRH[NB-1])) die("-B row: widths and heights must not increase from left to right");
            BRW[NB] = w; BRH[NB] = h; NB++; tw += w; q += used;
            if (*q == ',') q++;
        }
        if (tw != n) die("-B row: the widths must add up to n");
        snprintf(what, sizeof what, "tilings of %d X %d with bottom row %.30s", n, n, rowspec);
    }
    if (FW || FH) {
        if (FW > n || FH > n || rowspec || dobrute || dosym || dotrans || dowide) die("-F: w and h must be at most n; not with -B, -b, -S, -T or -W");
        if (FW && FH) snprintf(what, sizeof what, "tilings of %d X %d with bottom-left rectangle %d x %d", n, n, FW, FH);
        else if (FW) snprintf(what, sizeof what, "tilings of %d X %d with bottom-left rectangle of width %d", n, n, FW);
        else snprintf(what, sizeof what, "tilings of %d X %d with bottom-left rectangle of height %d", n, n, FH);
    }
    if (dowide) {
        u128 sum; int ok; double t0 = now();
        if (rowspec || dobrute || dosym || dotrans || r.part_k > 1) die("-W: not with -B, -b, -S, -T or -p");
        if (!cutset) r.cut = 2000;                          /* most classes are small: keep the one-thread phase short */
        ok = wideclasses(n, &r, &sum, dowide > 1, VERBOSE);
        if (dowide > 1) printf("a(%d) = %s   (2 * (w > h) + (w = h) over the bottom-left rectangles w x h; the %d mirrored classes %s; %.1fs)\n",
                               n, u128str(sum, buf), n * (n - 1) / 2, ok ? "agree" : "DISAGREE", now() - t0);
        else printf("a(%d) = %s   (2 * (w > h) + (w = h) over the bottom-left rectangles w x h; %d runs, %.1fs)\n", n, u128str(sum, buf), n * (n + 1) / 2, now() - t0);
        if (n <= NOEIS) printf("  OEIS: %s  %s\n", OEIS[n-1], strcmp(buf, OEIS[n-1]) ? "MISMATCH" : "(matches)");
        return ok ? 0 : 1;
    }
    if (dotrans) {
        u128 sum; int ok; double t0 = now();
        if (rowspec || dobrute || dosym) die("-T: not with -B, -b or -S");
        ok = marginals(n, &r, &sum, 1);
        printf("a(%d) = %s   (sum over the widths of the bottom-left rectangle; width k and height k counts %s; %.1fs)\n",
               n, u128str(sum, buf), ok ? "agree for every k" : "DISAGREE", now() - t0);
        return ok ? 0 : 1;
    }
    if (dosym) {
        u128 sum; int ok; double t0 = now();
        if (rowspec || dobrute) die("-S: not with -B or -b");
        if (!cutset) r.cut = 2000;
        ok = symmetry(n, &r, &sum, VERBOSE);
        printf("a(%d) = %s   (sum over the %d bottom-left rectangles; w x h and h x w counts %s; %.1fs)\n", n, u128str(sum, buf), n * n, ok ? "agree" : "DISAGREE", now() - t0);
        return ok ? 0 : 1;
    }
    if (dobrute) {
        double t0 = now(); u128 b = bf_run(n, r.threads, r.part_i, r.part_j, r.part_k);
        if (r.part_k > 1) printf("%s %s = %s   (brute force, %.1fs, %d threads)\n", what, slice, u128str(b, buf), now() - t0, r.threads);
        else printf("%s = %s   (brute force, %.1fs, %d threads)\n", what, u128str(b, buf), now() - t0, r.threads);
        return 0;
    }
    run(n, &r);
    getrusage(RUSAGE_SELF, &ru);
    if (r.part_k > 1) printf("%s %s = %s\n", what, slice, u128str(r.total, buf));
    else printf("%s = %s\n", what, u128str(r.total, buf));
    if (n <= NOEIS && r.part_k == 1 && !NB && !FW && !FH) printf("  OEIS: %s  %s\n", OEIS[n-1], strcmp(buf, OEIS[n-1]) ? "MISMATCH" : "(matches)");
    printf("  time %.1fs, %d threads, cut %zu states at %d rows left, phase-1 states %zu\n", r.secs, r.threads, r.ncut, r.rcut, r.phase1_states);
    printf("  states expanded %llu, rows tried %llu, dead %llu, transitions %llu\n",
           (unsigned long long)r.st.expand, (unsigned long long)r.st.rows, (unsigned long long)r.st.dead, (unsigned long long)r.st.trans);
    if (ENGINE_DFS) printf("  depth-first engine: cache %.2f GB, lookups %llu (%.1f%% hits), rotations %llu\n", 1e-9 * r.peak,
           (unsigned long long)r.st.lookups, r.st.lookups ? 100.0 * (double)r.st.hits / (double)r.st.lookups : 0.0, (unsigned long long)atomic_load(&ROTATIONS));
    else printf("  streaming engine: tables + cache peaked at %.2f GB (limit %.2f GB); meet at %d rows left\n", 1e-9 * r.peak, 1e-9 * r.cache_bytes, MEET);
#ifdef __APPLE__
    printf("  peak memory of the process %.2f GB\n", (double)ru.ru_maxrss / 1e9);
#else
    printf("  peak memory of the process %.2f GB\n", (double)ru.ru_maxrss / 1e6);
#endif
    return 0;
}
