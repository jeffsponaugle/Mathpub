/*
 * passwalk_par.c -- parallel / distributed search for multi-pass points of the
 * prime walk "rule d".
 *
 * Walk: start at the origin heading up; every n = 1, 2, 3, ... moves n units, a
 * prime n first turns 90 degrees clockwise.  Step n covers the lattice points
 * from its start (excluded) to its end (included); the start is not counted.
 * a(k) = first step n that passes over a point already passed k times.
 *
 * The path is a chain of straight runs (one per prime).  A point's pass count is
 * H + V (horizontal + vertical runs through it); H >= 2 or V >= 2 only on
 * same-line overlaps, so a point with >= CMIN+2 passes lies on a "piece" covered
 * by >= CMIN collinear runs (CMIN = 3 for 5 or 6 passes, 4 for 7 or 8).
 *
 * Pass A (per chunk of n, any order, any machine): chunk c = [lo_c, hi_c) is
 *   walked in its own frame from lb_c = lo_c - LB (lookback).  Same-line pairs
 *   are found either with a hash window over the last W runs (-d window; fast
 *   when W is small enough to stay in cache) or by storing every run and radix-
 *   partitioning line fingerprints (-d sort; finds every pair inside chunk +
 *   lookback, at any distance).  A pair is reported by the chunk in which its
 *   later run ends.  The chunk also records its frame state after steps
 *   lo_c - 1 (T1) and hi_c - 1 (T3), and for every block of 2^LOGB steps the
 *   bounding box of the path and its start state.  Nothing depends on other
 *   chunks, so chunks can be computed on different machines and saved to files.
 * Join: chaining T1/T3 gives every chunk's absolute frame (A_c with
 *   A_c(T1_c) = S_c, S_{c+1} = A_c(T3_c)); runs and blocks are mapped to
 *   absolute coordinates, merged into pieces, and the candidates (c >= CMIN)
 *   selected.
 * Pass B: only blocks whose bounding box touches a candidate piece are walked
 *   again (from their absolute start state); every crossing of a candidate is
 *   recorded with its exact step.  Then every crossing point, and the first
 *   point each collinear run reaches on a piece, is evaluated.
 *
 * Modes:
 *   ./passwalk_par [opts] N [CMIN [log2W [threads [log2chunk [log2lookback [log2block]]]]]]
 *        monolithic run up to N
 *   ./passwalk_par -A DIR [-f FROM] [-T TO] [opts] N CMIN ...
 *        pass A only for chunks FROM <= c < TO (default: all complete chunks
 *        up to N), one file DIR/chunk_<c>.pwc per chunk; existing files are
 *        skipped, so the run can be resumed or split between machines
 *   ./passwalk_par -J DIR [opts] N CMIN ...
 *        join the chunk files covering the complete chunks up to N, then pass B
 *        and evaluation (searched range: up to the last complete chunk)
 *   -d window|sort   same-line detection (default sort)
 *   -S FILE -k K   (with -J) sample the walk for plotting instead of searching:
 *          every chunk is walked again from its absolute start (chained from
 *          the chunk files), plus the tail up to the N given on the command
 *          line; every K-th run end of each chunk and each chunk's end are
 *          written to FILE as (u64 step, f64 x, f64 y), in order.
 *   -K K   target pass count (K >= CMIN+2, CMIN <= 3): pass B only for pieces with
 *          c >= max(CMIN, K-2); a point with >= K passes and H, V <= K-3 has
 *          H >= 3 and V >= 3 (CMIN <= 3), i.e. lies where two perpendicular
 *          pieces with c >= 3 meet, and every run through it is on one of
 *          them, so those points are evaluated directly from the pieces.
 *          Exhaustive for points with >= K passes, i.e. a(k) for k >= K-1.
 *
 * Build (macOS): clang -O3 -mcpu=native -pthread -DUSE_PRIMESIEVE -I/opt/homebrew/include \
 *          passwalk_par.c -L/opt/homebrew/lib -lprimesieve -o passwalk_par
 * Build (Linux): gcc -O3 -march=native -pthread -DUSE_PRIMESIEVE passwalk_par.c -lprimesieve -lm -o passwalk_par
 * On Linux, thread i is pinned to CPU i and allocates its own tables (NUMA).
 */
#ifdef __linux__
#define _GNU_SOURCE                       /* pthread_setaffinity_np */
#include <sched.h>
#include <sys/mman.h>                     /* madvise(MADV_HUGEPAGE) */
#endif
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#include <errno.h>
#include <sys/stat.h>
#ifdef USE_PRIMESIEVE
#include <primesieve.h>
#endif

typedef __int128 i128;
typedef int64_t i64;
typedef uint64_t u64;
typedef uint32_t u32;

static double t0;
static double now(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}
static const char *s128(i128 v, char *buf) {
    char tmp[48]; int i = 0, neg = v < 0;
    unsigned __int128 u = neg ? -(unsigned __int128)v : (unsigned __int128)v;
    do { tmp[i++] = '0' + (int)(u % 10); u /= 10; } while (u);
    int j = 0; if (neg) buf[j++] = '-';
    while (i) buf[j++] = tmp[--i];
    buf[j] = 0; return buf;
}
static void *xmalloc(size_t n) {
    void *p = malloc(n);
    if (!p) { fprintf(stderr, "out of memory (%zu bytes)\n", n); exit(1); }
    return p;
}
static void *xrealloc(void *q, size_t n) {
    void *p = realloc(q, n);
    if (!p) { fprintf(stderr, "out of memory (%zu bytes)\n", n); exit(1); }
    return p;
}

/* ------------------------------------------------------------------ parameters */
static u64 N;                         /* the walk is searched up to step N */
static int CMIN = 2, LOGW = 20, NTHREADS, LOGC = 30, LOGLB = 27, LOGB = 22, MINMATCH = 1;
static int DEDUP = 1;                 /* 0 = hash window, 1 = sort */
static int MODE = 0;                  /* 0 = monolithic, 1 = pass A to files, 2 = join files */
static int KTARGET = 0;               /* -K: target pass count (0 = off) */
static const char *SAMPLEFILE; static u64 SAMPLEK = 1000, NTARGET;   /* -S / -k sampling */
typedef struct { u64 n; double x, y; } spt_t;
static spt_t **spts; static size_t *nspt;                          /* sample points per task */
static const char *DIRNAME;
static u64 CFROM, CTO;                /* pass-A chunk range for MODE 1 */
static int END_EXCEPTION = 1;         /* monolithic: a run ending at N counts as complete */
static u64 W, HMASK, CH, LB, NCH, SB, NB, BPC;
#define SEGN (1u << 24)               /* built-in sieve segment, numbers (even) */
static u32 *bp; static size_t nbp;    /* odd base primes up to sqrt(N+1) */

/* ------------------------------------------------------------------ built-in sieve */
static void sieve_seg(u64 lo, u64 hi, u64 *bits, void (*f)(void *, u64), void *ctx, u64 from) {
    /* primes p in [lo, hi), p >= from, in order; lo even */
    u64 nodd = (hi - lo) / 2;
    u64 nw = (nodd + 63) / 64;
    memset(bits, 0, nw * 8);
    for (size_t k = 0; k < nbp; k++) {
        u64 p = bp[k];
        if (p * p >= hi) break;
        u64 m = p * p;
        if (m < lo) { m = ((lo + p - 1) / p) * p; if (!(m & 1)) m += p; }
        for (u64 i = (m - lo - 1) / 2; i < nodd; i += p) bits[i >> 6] |= 1ull << (i & 63);
    }
    if (lo == 0) { bits[0] |= 1; if (hi > 2 && 2 >= from) f(ctx, 2); }
    for (u64 w = 0; w < nw; w++) {
        u64 x = ~bits[w];
        if (w == nw - 1 && (nodd & 63)) x &= (1ull << (nodd & 63)) - 1;
        while (x) {
            int b = __builtin_ctzll(x); x &= x - 1;
            u64 p = lo + 2 * (w * 64 + b) + 1;
            if (p >= from) f(ctx, p);
        }
    }
}
__attribute__((unused)) static void primes_in(u64 a, u64 b, u64 *bits, void (*f)(void *, u64), void *ctx) {
    /* all primes in [a, b] (inclusive), in order */
    for (u64 s = a & ~1ull; s <= b; s += SEGN) {
        u64 e = s + SEGN; if (e > b + 1) e = b + 1;
        sieve_seg(s, e, bits, f, ctx, a);
    }
}

/* ------------------------------------------------------------------ runs and frames */
typedef struct {
    i128 line, lo, hi, s;     /* fixed coordinate; covered interval of the moving one; its start */
    i64 n0, n1;               /* steps n0 .. n1 */
    u64 id;
    int8_t o, dir;            /* o: 1 horizontal, 0 vertical; dir +1 / -1 */
} run_t;
static const int UX[4] = {0, 1, 0, -1}, UY[4] = {1, 0, -1, 0};

static i64 pass_time(const run_t *r, i128 t) {      /* step of run r that covers coordinate t */
    i128 d = t - r->s; if (d < 0) d = -d;
    i128 a = r->n0;
    long double B = 2.0L * (long double)a + 1, C = 2.0L * (long double)a - 2.0L * (long double)d;
    long double jj = (-B + sqrtl(B * B - 4 * C)) / 2;
    i128 j = jj > 0 ? (i128)jj : 0;
    while ((j + 1) * a + j * (j + 1) / 2 < d) j++;
    while (j > 0 && j * a + (j - 1) * j / 2 >= d) j--;
    return (i64)(a + j);
}
static void make_run(run_t *r, i128 X, i128 Y, int H, u64 a, u64 b) {
    i128 L = (i128)(b - a + 1) * (i128)(a + b) / 2;
    r->o = H & 1; r->n0 = a; r->n1 = b;
    r->dir = r->o ? UX[H] : UY[H];
    r->line = r->o ? Y : X;
    r->s = r->o ? X : Y;
    i128 e = r->s + r->dir * L;
    if (r->dir > 0) { r->lo = r->s + 1; r->hi = e; } else { r->lo = e; r->hi = r->s - 1; }
}
static int run_heading(const run_t *r) { return r->o ? (r->dir > 0 ? 1 : 3) : (r->dir > 0 ? 0 : 2); }

/* a frame: absolute = P + R^k(relative), heading_abs = k + heading_rel; R = 90 deg clockwise */
typedef struct { i128 x, y; int k; } frame_t;
static void rot(int k, i128 x, i128 y, i128 *ox, i128 *oy) {
    switch (k & 3) {
    case 0: *ox = x; *oy = y; break;
    case 1: *ox = y; *oy = -x; break;
    case 2: *ox = -x; *oy = -y; break;
    default: *ox = -y; *oy = x; break;
    }
}
static frame_t compose(frame_t A, frame_t T) {
    i128 rx, ry; rot(A.k, T.x, T.y, &rx, &ry);
    return (frame_t){A.x + rx, A.y + ry, (A.k + T.k) & 3};
}
static frame_t frame_for(frame_t S, frame_t T) {    /* the frame A with compose(A, T) == S */
    frame_t A; A.k = (S.k - T.k) & 3;
    i128 rx, ry; rot(A.k, T.x, T.y, &rx, &ry);
    A.x = S.x - rx; A.y = S.y - ry; return A;
}
static void run_to_abs(const run_t *r, frame_t A, run_t *out) {
    i128 sx = r->o ? r->s : r->line, sy = r->o ? r->line : r->s;
    i128 ax, ay; rot(A.k, sx, sy, &ax, &ay);
    make_run(out, A.x + ax, A.y + ay, (run_heading(r) + A.k) & 3, r->n0, r->n1);
    out->id = r->id;
}

/* ------------------------------------------------------------------ global data */
typedef struct { i128 line, a, b; int o, c; u32 r0; } piece_t;
static piece_t *pc; static size_t npc, cappc;
static u32 *pidx; static size_t npidx, cappidx;
static run_t *part; static size_t npart;            /* absolute runs in same-line overlaps */
static u32 *cand[2]; static i128 *cline[2]; static size_t ncand[2];
typedef struct { u32 piece; i128 coord; i64 t; } cross_t;
typedef struct { run_t r; u32 task; } prun_t;        /* a run in its chunk's frame, with the chunk */
typedef struct { i128 x0, x1, y0, y1; } box_t;
static frame_t *T1s, *T3s, *Aframe;                  /* per chunk */
static frame_t *Sstart;                              /* per chunk (+ tail), sampling: state after lo - 1 */
static box_t *bbox; static frame_t *bstart;          /* per block (chunk frame, then absolute) */
static u64 *sel; static u64 nsel;                    /* blocks walked in pass B */
static u64 *todo; static u64 ntodo;                  /* chunks of a pass-A run */
static prun_t *rel; static size_t nrel, caprel;      /* collected pass-A runs (join) */
static u64 gapmax_all, gaphist_all[64];

static u64 blk_lo(u64 j) { return j == 0 ? 1 : j * SB; }
static u64 blk_hi(u64 j) { u64 h = (j + 1) * SB; return h > N + 1 ? N + 1 : h; }
static u64 chunk_lo(u64 c) { return c == 0 ? 1 : c * CH; }
static u64 chunk_hi(u64 c) { u64 h = (c + 1) * CH; return h > N + 1 ? N + 1 : h; }
static void box_init(box_t *b, i128 x, i128 y) { b->x0 = b->x1 = x; b->y0 = b->y1 = y; }
static void box_add(box_t *b, i128 x, i128 y) {
    if (x < b->x0) b->x0 = x;
    if (x > b->x1) b->x1 = x;
    if (y < b->y0) b->y0 = y;
    if (y > b->y1) b->y1 = y;
}

/* ------------------------------------------------------------------ per-thread context */
typedef struct { u64 fp, prev; } slim_t;
typedef struct { i128 x, y; u64 n0; u32 h, partial; } geo_t;   /* start state of a run */
#define NONE 0xFFFFFFFFu
#define BATCH 64
#define IDXBITS 30
#define IDXMASK ((1ull << IDXBITS) - 1)
typedef struct {
    u64 *bits;
    /* window dedup */
    run_t *ring; slim_t *sring; u64 *head; u64 nid;
    run_t batch[BATCH]; u64 bfp[BATCH]; int nb;
    /* sort dedup: every run of the task, records fingerprint(34 bits) | run index(30 bits) */
    geo_t *geo; u64 *fp, *tk, *tk2; u32 *prv; u32 *tab; size_t ng, capg, captab; u64 last_n1;
    /* pass-A results of the current task */
    prun_t *pr; size_t npr, cappr, pr0;
    u64 gapmax, gaphist[64];                  /* this task */
    u64 tgapmax, tgaphist[64];                /* all tasks of this thread (monolithic) */
    box_t *tbox; frame_t *tbst; u64 j0;       /* blocks of the current chunk */
    frame_t T1, T3;
    /* pass B */
    cross_t *cr; size_t ncr, capcr;
    /* walk state */
    int mode; u32 task; u64 lo, hi, start;
    i128 X, Y; int h; u64 n0; int first, hiprime;
    u64 nextB; i64 curblk;
    spt_t *sp; size_t nsp, capsp; u64 nrun;   /* sampling (mode 2) */
#ifdef USE_PRIMESIEVE
    primesieve_iterator it;
#endif
} ctx_t;

static inline u64 hkey(int o, i128 line) {
    u64 a = (u64)line, b = (u64)((unsigned __int128)line >> 64);
    u64 h = a * 0x9E3779B97F4A7C15ull ^ (b + (u64)o * 0xC2B2AE3D27D4EB4Full);
    h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 32;
    return h;
}
static void add_pr(ctx_t *c, const run_t *r) {
    if (c->npr == c->cappr) { c->cappr = c->cappr ? 2 * c->cappr : 1 << 12; c->pr = xrealloc(c->pr, c->cappr * sizeof(prun_t)); }
    c->pr[c->npr++] = (prun_t){*r, c->task};
}
/* a run is reported (owned) by the chunk in which it ends, if it is complete there:
   a run cut off at hi - 1 is complete only if hi is prime (or, in a monolithic run,
   if hi - 1 is the end of the walk) */
static int owned_run(const ctx_t *c, const run_t *r) {
    return (u64)r->n1 >= c->lo && (u64)r->n1 < c->hi &&
           ((u64)r->n1 < c->hi - 1 || c->hiprime || (END_EXCEPTION && c->hi - 1 == N));
}
static void note_pair(ctx_t *c, u64 g) {
    if (g > c->gapmax) c->gapmax = g;
    c->gaphist[63 - __builtin_clzll(g)]++;
}

/* ---- window dedup: hash table over the last W runs, batched with prefetch */
static void flushA(ctx_t *c) {
    for (int i = 0; i < c->nb; i++) __builtin_prefetch(&c->head[c->bfp[i] & HMASK], 1);
    for (int i = 0; i < c->nb; i++) {
        const run_t *r = &c->batch[i];
        u64 fp = c->bfp[i], b = fp & HMASK;
        const run_t *m[64]; int found = 0;
        if (owned_run(c, r)) for (u64 id1 = c->head[b]; id1; ) {
            u64 id = id1 - 1;
            if (r->id - id >= W) break;
            const slim_t *sl = &c->sring[id & (W - 1)];
            if (sl->fp == fp) {
                const run_t *e = &c->ring[id & (W - 1)];
                if (e->o == r->o && e->line == r->line && e->lo <= r->hi && r->lo <= e->hi) {
                    if (found < 64) m[found++] = e;
                    note_pair(c, r->id - id);
                }
            }
            id1 = sl->prev;
        }
        if (found >= MINMATCH) { for (int q = 0; q < found; q++) add_pr(c, m[q]); add_pr(c, r); }
        c->ring[r->id & (W - 1)] = *r;
        c->sring[r->id & (W - 1)] = (slim_t){fp, c->head[b]};
        c->head[b] = r->id + 1;
    }
    c->nb = 0;
}

/* ---- sort dedup: store every run, radix-partition fingerprints, hash small groups */
static void *big_realloc(void *p, size_t n) {
    p = xrealloc(p, n);
#ifdef __linux__
    madvise((void *)(((uintptr_t)p + 4095) & ~(uintptr_t)4095), n > 8192 ? n - 8192 : 0, MADV_HUGEPAGE);
#endif
    return p;
}
static void grow_arrays(ctx_t *c, size_t cap) {
    if (cap <= c->capg) return;
    if (cap > IDXMASK) { fprintf(stderr, "too many runs in one task (%zu); use smaller chunks\n", cap); exit(1); }
    c->capg = cap;
    c->geo = big_realloc(c->geo, sizeof(geo_t) * cap); c->fp = big_realloc(c->fp, sizeof(u64) * cap);
    c->tk = big_realloc(c->tk, sizeof(u64) * cap); c->tk2 = big_realloc(c->tk2, sizeof(u64) * cap);
    c->prv = big_realloc(c->prv, sizeof(u32) * cap);
}
static void geo_run(const ctx_t *c, size_t i, run_t *r) {
    u64 n1 = i + 1 < c->ng ? c->geo[i + 1].n0 - 1 : c->last_n1;
    make_run(r, c->geo[i].x, c->geo[i].y, (int)c->geo[i].h, c->geo[i].n0, n1);
    r->id = i;
}
static void check_run(ctx_t *c, u32 j) {     /* run at sorted slot j vs the earlier runs with its fingerprint */
    run_t r; size_t ri = c->tk[j] & IDXMASK; geo_run(c, ri, &r);
    if (!owned_run(c, &r)) return;
    run_t m[64]; int found = 0;
    for (u32 k = c->prv[j]; k != NONE; k = c->prv[k]) {
        size_t ei = c->tk[k] & IDXMASK;
        if (c->geo[ei].partial) continue;            /* first run of the task, cut at lb */
        run_t e; geo_run(c, ei, &e);
        if (e.o == r.o && e.line == r.line && e.lo <= r.hi && r.lo <= e.hi) {
            if (found < 64) m[found++] = e;
            note_pair(c, ri - ei);
        }
    }
    if (found >= MINMATCH) { for (int q = 0; q < found; q++) add_pr(c, &m[q]); add_pr(c, &r); }
}
static void dedupA(ctx_t *c) {
    size_t n = c->ng;
    if (n < 2) return;
    u32 h1[256] = {0}, h2[256] = {0};
    for (size_t i = 0; i < n; i++) { u64 f = c->fp[i]; h1[(f >> 48) & 255]++; h2[f >> 56]++; }
    u32 o1[256], o2[256], a = 0, b = 0;
    for (int d = 0; d < 256; d++) { o1[d] = a; a += h1[d]; o2[d] = b; b += h2[d]; }
    for (size_t i = 0; i < n; i++) { u64 f = c->fp[i]; c->tk2[o1[(f >> 48) & 255]++] = f; }   /* bits 48..55 */
    for (size_t i = 0; i < n; i++) { u64 f = c->tk2[i]; c->tk[o2[f >> 56]++] = f; }          /* bits 56..63 */
    for (size_t s0 = 0, s1; s0 < n; s0 = s1) {                                             /* equal top 16 bits */
        u64 top = c->tk[s0] >> 48;
        for (s1 = s0 + 1; s1 < n && (c->tk[s1] >> 48) == top; s1++) ;
        size_t m = s1 - s0;
        if (m < 2) continue;
        int tl = 1; while (((size_t)1 << tl) < 2 * m) tl++;
        size_t ts = (size_t)1 << tl;
        if (c->captab < ts) { c->captab = ts; c->tab = xrealloc(c->tab, sizeof(u32) * ts); }
        memset(c->tab, 0xFF, sizeof(u32) * ts);
        for (size_t j = s0; j < s1; j++) {
            u64 key = c->tk[j] >> IDXBITS;
            size_t slot = (size_t)((key * 0xD6E8FEB86659FD93ull) >> (64 - tl));
            while (c->tab[slot] != NONE && (c->tk[c->tab[slot]] >> IDXBITS) != key) slot = (slot + 1) & (ts - 1);
            c->prv[j] = c->tab[slot];
            c->tab[slot] = (u32)j;
            if (c->prv[j] != NONE) check_run(c, (u32)j);
        }
    }
}

/* ---- pass B: crossings of candidate pieces */
static void testB(ctx_t *c, const run_t *r) {
    int o = !r->o;
    const u32 *C = cand[o]; const i128 *Lq = cline[o]; size_t n = ncand[o];
    size_t lo = 0, hi = n;
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (Lq[mid] < r->lo) lo = mid + 1; else hi = mid; }
    for (size_t i = lo; i < n && Lq[i] <= r->hi; i++) {
        piece_t *P = &pc[C[i]];
        if (r->line < P->a || r->line > P->b) continue;
        if (c->ncr == c->capcr) { c->capcr = c->capcr ? 2 * c->capcr : 1 << 12; c->cr = xrealloc(c->cr, c->capcr * sizeof(cross_t)); }
        c->cr[c->ncr++] = (cross_t){C[i], r->line, pass_time(r, P->line)};
    }
}

/* ---- the walk */
/* state after step m, where the current run [a, b] starts at (X, Y) heading h */
static void checkpoint(ctx_t *c, u64 m, u64 a, u64 b, frame_t *T) {
    if (m + 1 < a || m > b) return;
    i128 d = m >= a ? (i128)(m - a + 1) * (i128)(a + m) / 2 : 0;
    int hc = c->h;
    if (m + 1 == a && !c->first) hc = (c->h + 3) & 3;     /* before the turning prime a */
    *T = (frame_t){c->X + UX[c->h] * d, c->Y + UY[c->h] * d, hc};
}
static void emit(ctx_t *c, u64 a, u64 b) {           /* run of steps a..b with heading c->h from (X, Y) */
    if (c->mode == 0) {
        checkpoint(c, c->lo - 1, a, b, &c->T1);
        checkpoint(c, c->hi - 1, a, b, &c->T3);
        while (c->nextB <= b + 1) {                   /* block boundaries B with a <= B <= b+1 */
            u64 B = c->nextB; frame_t P = {0, 0, 0};
            checkpoint(c, B - 1, a, b, &P);
            if (c->curblk >= 0) box_add(&c->tbox[c->curblk], P.x, P.y);
            if (B < c->hi) {
                u64 j = B / SB; c->curblk = (i64)(j - c->j0);
                c->tbst[c->curblk] = P; box_init(&c->tbox[c->curblk], P.x, P.y);
                c->nextB = blk_hi(j) < c->hi ? blk_hi(j) : c->hi;
            } else { c->curblk = -1; c->nextB = UINT64_MAX; }
        }
        if (c->curblk >= 0) {
            i128 L = (i128)(b - a + 1) * (i128)(a + b) / 2;
            box_add(&c->tbox[c->curblk], c->X + UX[c->h] * L, c->Y + UY[c->h] * L);
        }
        if (DEDUP == 0) {
            run_t *r = &c->batch[c->nb];
            make_run(r, c->X, c->Y, c->h, a, b); r->id = c->nid++;
            c->bfp[c->nb] = hkey(r->o, r->line);
            if (++c->nb == BATCH) flushA(c);
        } else {
            if (c->ng == c->capg) grow_arrays(c, c->capg ? 2 * c->capg : 1 << 20);
            c->geo[c->ng] = (geo_t){c->X, c->Y, a, (u32)c->h, (u32)(c->first && c->start != 1)};
            c->fp[c->ng] = (hkey(c->h & 1, (c->h & 1) ? c->Y : c->X) & ~IDXMASK) | c->ng;
            c->ng++;
            c->last_n1 = b;
        }
    } else if (c->mode == 1) {
        run_t r; make_run(&r, c->X, c->Y, c->h, a, b);
        testB(c, &r);
    }
    i128 L = (i128)(b - a + 1) * (i128)(a + b) / 2;
    c->X += UX[c->h] * L; c->Y += UY[c->h] * L;
    if (c->mode == 2 && (++c->nrun % SAMPLEK == 0 || b == c->hi - 1)) {
        if (c->nsp == c->capsp) { c->capsp = c->capsp ? 2 * c->capsp : 1 << 12; c->sp = xrealloc(c->sp, c->capsp * sizeof(spt_t)); }
        c->sp[c->nsp++] = (spt_t){b, (double)c->X, (double)c->Y};
    }
}
static void on_prime(void *vc, u64 p) {
    ctx_t *c = vc;
    if (p >= c->hi) {                                 /* p == hi: closes the last run */
        c->hiprime = 1;
        if (c->n0 <= c->hi - 1) emit(c, c->n0, c->hi - 1);
        c->n0 = c->hi; return;
    }
    if (p == c->start) { c->h = (c->h + 1) & 3; c->first = 0; return; }   /* walk segment starts at a prime */
    emit(c, c->n0, p - 1);
    c->first = 0;
    c->h = (c->h + 1) & 3; c->n0 = p;
}
static void run_task(ctx_t *c, u64 start, u64 lo, u64 hi, frame_t S) {
    /* walk steps start..hi-1 from state S (state after step start-1) */
    c->start = start; c->lo = lo; c->hi = hi;
    c->X = S.x; c->Y = S.y; c->h = S.k; c->n0 = start; c->first = 1; c->hiprime = 0;
    if (c->mode == 0) {
        c->nextB = lo; c->curblk = -1; c->j0 = lo / SB;
        c->gapmax = 0; memset(c->gaphist, 0, sizeof c->gaphist); c->pr0 = c->npr;
        if (DEDUP == 0) c->nid += W;                  /* nothing from an earlier task is in the window */
        else {
            c->ng = 0;
            /* runs ~ primes in [start, hi): (hi - start) / ln(midpoint), with margin (grown if ever exceeded) */
            grow_arrays(c, (size_t)((double)(hi - start) / log((double)start + (double)(hi - start) / 2 + 3) * 1.3) + 4096);
        }
    }
#ifdef USE_PRIMESIEVE
    primesieve_jump_to(&c->it, start, hi);
    for (u64 p; (p = primesieve_next_prime(&c->it)) <= hi; ) on_prime(c, p);
#else
    primes_in(start, hi, c->bits, on_prime, c);
#endif
    if (c->n0 <= hi - 1) emit(c, c->n0, hi - 1);     /* hi not prime: final partial run */
    if (c->mode == 0) { if (DEDUP == 0) flushA(c); else dedupA(c); }
}

/* ------------------------------------------------------------------ chunk files */
static void wr(FILE *f, const void *p, size_t n) { if (fwrite(p, 1, n, f) != n) { perror("write"); exit(1); } }
static void rd(FILE *f, void *p, size_t n, const char *fn) {
    if (fread(p, 1, n, f) != n) { fprintf(stderr, "short read in %s\n", fn); exit(1); }
}
static void wr_frame(FILE *f, const frame_t *F) { int32_t k = F->k; wr(f, &F->x, 16); wr(f, &F->y, 16); wr(f, &k, 4); }
static void rd_frame(FILE *f, frame_t *F, const char *fn) { int32_t k; rd(f, &F->x, 16, fn); rd(f, &F->y, 16, fn); rd(f, &k, 4, fn); F->k = k; }
static void chunk_path(char *buf, size_t n, u64 ci) { snprintf(buf, n, "%s/chunk_%07llu.pwc", DIRNAME, (unsigned long long)ci); }
#define FILEVERSION 1
static void write_chunk(ctx_t *c, u64 ci, u64 lo, u64 hi, u64 lb, u64 nbk) {
    char fn[1024], tmp[1100];
    chunk_path(fn, sizeof fn, ci); snprintf(tmp, sizeof tmp, "%s.tmp", fn);
    FILE *f = fopen(tmp, "wb"); if (!f) { perror(tmp); exit(1); }
    u64 hdr[12] = {FILEVERSION, (u64)DEDUP, CH, LB, SB, W, (u64)MINMATCH, ci, lo, hi, lb, 0};
    wr(f, "PWCHUNK1", 8); wr(f, hdr, sizeof hdr);
    wr_frame(f, &c->T1); wr_frame(f, &c->T3);
    wr(f, &c->gapmax, 8); wr(f, c->gaphist, sizeof c->gaphist);
    u64 np = c->npr - c->pr0; wr(f, &np, 8);
    for (size_t i = c->pr0; i < c->npr; i++) {
        const run_t *r = &c->pr[i].r;
        i128 sx = r->o ? r->s : r->line, sy = r->o ? r->line : r->s;
        int32_t h = run_heading(r);
        wr(f, &sx, 16); wr(f, &sy, 16); wr(f, &r->n0, 8); wr(f, &r->n1, 8); wr(f, &h, 4);
    }
    wr(f, &c->j0, 8); wr(f, &nbk, 8);
    for (u64 b = 0; b < nbk; b++) { wr(f, &c->tbox[b], sizeof(box_t)); wr_frame(f, &c->tbst[b]); }
    wr(f, "PWEND!!!", 8);
    if (fclose(f)) { perror(tmp); exit(1); }
    if (rename(tmp, fn)) { perror(fn); exit(1); }
}
static void read_chunk(u64 ci) {
    char fn[1024]; chunk_path(fn, sizeof fn, ci);
    FILE *f = fopen(fn, "rb"); if (!f) { fprintf(stderr, "missing chunk file %s\n", fn); exit(1); }
    char mg[8]; u64 hdr[12];
    rd(f, mg, 8, fn); rd(f, hdr, sizeof hdr, fn);
    if (memcmp(mg, "PWCHUNK1", 8) || hdr[0] != FILEVERSION) { fprintf(stderr, "%s: not a chunk file of this version\n", fn); exit(1); }
    if (hdr[2] != CH || hdr[3] != LB || hdr[4] != SB) { fprintf(stderr, "%s: chunk/lookback/block parameters differ\n", fn); exit(1); }
    if ((int)hdr[6] > MINMATCH) { fprintf(stderr, "%s: written with MINMATCH %d, need <= %d (lower CMIN)\n", fn, (int)hdr[6], MINMATCH); exit(1); }
    if (hdr[7] != ci || hdr[8] != chunk_lo(ci) || hdr[9] != chunk_hi(ci)) { fprintf(stderr, "%s: wrong chunk range\n", fn); exit(1); }
    rd_frame(f, &T1s[ci], fn); rd_frame(f, &T3s[ci], fn);
    u64 gm, gh[64]; rd(f, &gm, 8, fn); rd(f, gh, sizeof gh, fn);
    if (gm > gapmax_all) gapmax_all = gm;
    for (int k = 0; k < 64; k++) gaphist_all[k] += gh[k];
    u64 np; rd(f, &np, 8, fn);
    for (u64 i = 0; i < np; i++) {
        i128 sx, sy; i64 n0, n1; int32_t h;
        rd(f, &sx, 16, fn); rd(f, &sy, 16, fn); rd(f, &n0, 8, fn); rd(f, &n1, 8, fn); rd(f, &h, 4, fn);
        if (nrel == caprel) { caprel = caprel ? 2 * caprel : 1 << 16; rel = xrealloc(rel, caprel * sizeof(prun_t)); }
        make_run(&rel[nrel].r, sx, sy, h, (u64)n0, (u64)n1); rel[nrel].r.id = 0; rel[nrel].task = (u32)ci;
        nrel++;
    }
    u64 j0, nbk; rd(f, &j0, 8, fn); rd(f, &nbk, 8, fn);
    if (j0 != chunk_lo(ci) / SB || j0 + nbk > NB) { fprintf(stderr, "%s: bad block range\n", fn); exit(1); }
    for (u64 b = 0; b < nbk; b++) { rd(f, &bbox[j0 + b], sizeof(box_t), fn); rd_frame(f, &bstart[j0 + b], fn); }
    rd(f, mg, 8, fn);
    if (memcmp(mg, "PWEND!!!", 8)) { fprintf(stderr, "%s: truncated\n", fn); exit(1); }
    fclose(f);
}
static int chunk_exists(u64 ci) { char fn[1024]; struct stat st; chunk_path(fn, sizeof fn, ci); return stat(fn, &st) == 0; }

/* ------------------------------------------------------------------ thread pool */
static ctx_t *ctxs;
static atomic_ullong next_task, done_tasks;
static int pass_mode, ncpu_online;
static void *worker(void *arg) {
    ctx_t *c = arg;
#ifdef __linux__
    {   /* PW_CPU_OFFSET shifts the pinning, e.g. to run on the hyperthread siblings of another job */
        const char *off = getenv("PW_CPU_OFFSET");
        cpu_set_t set; CPU_ZERO(&set); CPU_SET(((int)(c - ctxs) + (off ? atoi(off) : 0)) % ncpu_online, &set);
        pthread_setaffinity_np(pthread_self(), sizeof set, &set); }
#endif
    if (!c->bits) {                         /* everything is allocated by the thread itself (NUMA) */
        c->bits = xmalloc((SEGN / 2 / 64 + 1) * 8);
        c->tbox = xmalloc(sizeof(box_t) * (BPC + 1)); c->tbst = xmalloc(sizeof(frame_t) * (BPC + 1));
#ifdef USE_PRIMESIEVE
        primesieve_init(&c->it);
#endif
    }
    if (pass_mode == 0 && DEDUP == 0 && !c->ring) {
        c->ring = xmalloc(sizeof(run_t) * W); memset(c->ring, 0, sizeof(run_t) * W);
        c->sring = xmalloc(sizeof(slim_t) * W); memset(c->sring, 0, sizeof(slim_t) * W);
        c->head = xmalloc(sizeof(u64) * (HMASK + 1)); memset(c->head, 0, sizeof(u64) * (HMASK + 1));
    }
    u64 tot = pass_mode == 0 ? ntodo : pass_mode == 2 ? NCH + (NTARGET > N) : nsel;
    for (;;) {
        u64 t = atomic_fetch_add(&next_task, 1);
        if (t >= tot) break;
        if (pass_mode == 2) {                         /* sampling: chunk t, or the tail past the last chunk */
            u64 lo = t < NCH ? chunk_lo(t) : NCH * CH, hi = t < NCH ? chunk_hi(t) : NTARGET + 1;
            c->mode = 2; c->nsp = 0; c->capsp = 0; c->sp = NULL; c->nrun = 0;
            run_task(c, lo, lo, hi, Sstart[t]);
            spts[t] = c->sp; nspt[t] = c->nsp; c->sp = NULL;
        } else if (pass_mode == 0) {
            u64 ci = todo[t];
            u64 lo = chunk_lo(ci), hi = chunk_hi(ci), lb = ci == 0 ? 1 : lo - LB;
            c->task = (u32)ci; c->mode = 0;
            c->T1 = c->T3 = (frame_t){0, 0, 0};
            run_task(c, lb, lo, hi, (frame_t){0, 0, 0});
            u64 nbk = (hi - 1) / SB - lo / SB + 1;
            if (MODE == 1) { write_chunk(c, ci, lo, hi, lb, nbk); c->npr = c->pr0; }
            else {
                T1s[ci] = c->T1; T3s[ci] = c->T3;
                memcpy(&bbox[c->j0], c->tbox, nbk * sizeof(box_t));
                memcpy(&bstart[c->j0], c->tbst, nbk * sizeof(frame_t));
                if (c->gapmax > c->tgapmax) c->tgapmax = c->gapmax;
                for (int k = 0; k < 64; k++) c->tgaphist[k] += c->gaphist[k];
            }
        } else {
            u64 j = sel[t];
            c->mode = 1;
            run_task(c, blk_lo(j), blk_lo(j), blk_hi(j), bstart[j]);
        }
        u64 d = atomic_fetch_add(&done_tasks, 1) + 1;
        u64 step = MODE == 1 ? tot / 200 : tot / 10;
        if (tot >= 20 && step && d % step == 0) {
            double el = now() - t0;
            fprintf(stderr, "  pass %c: %llu/%llu %s  [%.0fs, eta %.0fs]\n", pass_mode ? 'B' : 'A',
                    (unsigned long long)d, (unsigned long long)tot, pass_mode ? "blocks" : "chunks", el, el * (tot - d) / d);
        }
    }
    return NULL;
}
static void run_pass(int mode) {
    pass_mode = mode; atomic_store(&next_task, 0); atomic_store(&done_tasks, 0);
    pthread_t th[512];
    for (int i = 0; i < NTHREADS; i++) pthread_create(&th[i], NULL, worker, &ctxs[i]);
    for (int i = 0; i < NTHREADS; i++) pthread_join(th[i], NULL);
}

/* ------------------------------------------------------------------ pieces / evaluation */
static int cmp_part(const void *A, const void *B) {
    const run_t *a = A, *b = B;
    if (a->o != b->o) return a->o - b->o;
    if (a->line != b->line) return a->line < b->line ? -1 : 1;
    return a->n0 < b->n0 ? -1 : a->n0 > b->n0;
}
typedef struct { i128 pos; int typ; u32 k; } ev_t;
static int cmp_ev(const void *A, const void *B) {
    const ev_t *a = A, *b = B;
    if (a->pos != b->pos) return a->pos < b->pos ? -1 : 1;
    return b->typ - a->typ;
}
static void build_pieces(void) {
    qsort(part, npart, sizeof(run_t), cmp_part);
    size_t m = 0;
    for (size_t i = 0; i < npart; i++)
        if (!m || part[i].n0 != part[m - 1].n0 || part[i].o != part[m - 1].o || part[i].line != part[m - 1].line) part[m++] = part[i];
    npart = m;
    ev_t *ev = xmalloc(sizeof(ev_t) * 2 * (npart + 1));
    u32 *act = xmalloc(sizeof(u32) * (npart + 1));
    for (size_t g = 0; g < npart; ) {
        size_t h = g;
        while (h < npart && part[h].o == part[g].o && part[h].line == part[g].line) h++;
        size_t ne = 0;
        for (size_t i = g; i < h; i++) {
            ev[ne++] = (ev_t){part[i].lo, 0, (u32)i};
            ev[ne++] = (ev_t){part[i].hi + 1, 1, (u32)i};
        }
        qsort(ev, ne, sizeof(ev_t), cmp_ev);
        size_t na = 0;
        for (size_t i = 0; i < ne; ) {
            i128 pos = ev[i].pos;
            while (i < ne && ev[i].pos == pos) {
                if (ev[i].typ == 1) { for (size_t q = 0; q < na; q++) if (act[q] == ev[i].k) { act[q] = act[--na]; break; } }
                else act[na++] = ev[i].k;
                i++;
            }
            if (na >= 2 && i < ne) {
                if (npc == cappc) { cappc = cappc ? 2 * cappc : 1024; pc = xrealloc(pc, cappc * sizeof(piece_t)); }
                if (npidx + na > cappidx) { cappidx = 2 * (npidx + na) + 1024; pidx = xrealloc(pidx, cappidx * sizeof(u32)); }
                piece_t *P = &pc[npc++];
                P->line = part[g].line; P->o = part[g].o; P->a = pos; P->b = ev[i].pos - 1;
                P->c = (int)na; P->r0 = (u32)npidx;
                for (size_t q = 0; q < na; q++) pidx[npidx++] = act[q];
            }
        }
        g = h;
    }
    free(ev); free(act);
}
static int cmp_cand(const void *A, const void *B) {
    i128 a = pc[*(const u32 *)A].line, b = pc[*(const u32 *)B].line;
    return a < b ? -1 : a > b;
}
#define KMAX 64
static i64 best[KMAX]; static i128 bestx[KMAX], besty[KMAX];
static long long hist[KMAX];
static FILE *fpts;
static cross_t *cr; static size_t ncr;
static int cmp_cr(const void *A, const void *B) {
    const cross_t *a = A, *b = B;
    if (a->piece != b->piece) return a->piece < b->piece ? -1 : 1;
    if (a->coord != b->coord) return a->coord < b->coord ? -1 : 1;
    return a->t < b->t ? -1 : a->t > b->t;
}
static int cmp_i64(const void *A, const void *B) { i64 a = *(const i64 *)A, b = *(const i64 *)B; return a < b ? -1 : a > b; }
static void record_point(i128 x, i128 y, i64 *t, int m);
static void evaluate_point(const piece_t *P, i128 coord, const cross_t *xs, size_t nx) {
    i64 t[KMAX]; int m = 0;
    for (int q = 0; q < P->c && m < KMAX; q++) t[m++] = pass_time(&part[pidx[P->r0 + q]], coord);
    for (size_t q = 0; q < nx && m < KMAX; q++) t[m++] = xs[q].t;
    record_point(P->o ? coord : P->line, P->o ? P->line : coord, t, m);
}
static void record_point(i128 x, i128 y, i64 *t, int m) {
    qsort(t, m, sizeof(i64), cmp_i64);
    hist[m]++;
    for (int j = 1; j < m; j++)
        if (!best[j] || t[j] < best[j]) { best[j] = t[j]; bestx[j] = x; besty[j] = y; }
    if (m >= 4) {
        char bx[48], by[48];
        fprintf(fpts, "%d %s %s", m, s128(x, bx), s128(y, by));
        for (int j = 0; j < m; j++) fprintf(fpts, " %lld", (long long)t[j]);
        fprintf(fpts, "\n");
        if (m >= 5) {
            printf("  %d passes at (%s, %s): steps", m, bx, by);
            for (int j = 0; j < m; j++) printf(" %lld", (long long)t[j]);
            printf("\n");
        }
    }
}
/* where a horizontal piece H and a vertical piece V meet: every run through that
   point lies on H's row or V's column, so its passes are exactly H's and V's runs */
static long long nmeet;
static void evaluate_meetings(int cmeet, int cskip) {
    u32 *hs = xmalloc(sizeof(u32) * (npc + 1)), *vs = xmalloc(sizeof(u32) * (npc + 1)); size_t nh = 0, nv = 0;
    for (size_t i = 0; i < npc; i++) if (pc[i].c >= cmeet && pc[i].c < cskip) { if (pc[i].o) hs[nh++] = (u32)i; else vs[nv++] = (u32)i; }
    qsort(vs, nv, sizeof(u32), cmp_cand);                    /* vertical pieces by column */
    for (size_t i = 0; i < nh; i++) {
        const piece_t *H = &pc[hs[i]];
        size_t lo = 0, hi = nv;
        while (lo < hi) { size_t mid = (lo + hi) / 2; if (pc[vs[mid]].line < H->a) lo = mid + 1; else hi = mid; }
        for (size_t k = lo; k < nv && pc[vs[k]].line <= H->b; k++) {
            const piece_t *V = &pc[vs[k]];
            if (H->line < V->a || H->line > V->b) continue;
            i128 x = V->line, y = H->line;
            i64 t[KMAX]; int m = 0;
            for (int q = 0; q < H->c && m < KMAX; q++) t[m++] = pass_time(&part[pidx[H->r0 + q]], x);
            for (int q = 0; q < V->c && m < KMAX; q++) t[m++] = pass_time(&part[pidx[V->r0 + q]], y);
            record_point(x, y, t, m); nmeet++;
        }
    }
    free(hs); free(vs);
}
static void evaluate(void) {
    qsort(cr, ncr, sizeof(cross_t), cmp_cr);
    for (int o = 0; o < 2; o++) for (size_t ci = 0; ci < ncand[o]; ci++) {
        u32 p = cand[o][ci]; const piece_t *P = &pc[p];
        size_t lo = 0, hi = ncr;
        while (lo < hi) { size_t mid = (lo + hi) / 2; if (cr[mid].piece < p) lo = mid + 1; else hi = mid; }
        size_t s0 = lo, s1 = lo; while (s1 < ncr && cr[s1].piece == p) s1++;
        for (size_t i = s0; i < s1; ) {
            size_t j = i; while (j < s1 && cr[j].coord == cr[i].coord) j++;
            evaluate_point(P, cr[i].coord, &cr[i], j - i);
            i = j;
        }
        for (int q = 0; q < P->c; q++) {
            const run_t *R = &part[pidx[P->r0 + q]];
            i128 t = R->dir > 0 ? P->a : P->b;
            for (;;) {
                size_t a = s0, b = s1;
                while (a < b) { size_t mid = (a + b) / 2; if (cr[mid].coord < t) a = mid + 1; else b = mid; }
                if (a < s1 && cr[a].coord == t) t += R->dir; else break;
            }
            if (t >= P->a && t <= P->b) evaluate_point(P, t, NULL, 0);
        }
    }
}

/* ------------------------------------------------------------------ main */
static void usage(const char *p) {
    fprintf(stderr, "usage: %s [-d window|sort] [-A DIR [-f FROM] [-T TO] | -J DIR] N [CMIN=2] [log2W=20] [threads] "
                    "[log2chunk=30] [log2lookback=27] [log2block=22]\n", p);
    exit(1);
}
int main(int argc, char **argv) {
    int opt, have_to = 0;
    while ((opt = getopt(argc, argv, "d:A:J:f:T:K:S:k:")) != -1) {
        switch (opt) {
        case 'd': DEDUP = !strcmp(optarg, "window") ? 0 : !strcmp(optarg, "sort") ? 1 : -1; if (DEDUP < 0) usage(argv[0]); break;
        case 'A': MODE = 1; DIRNAME = optarg; break;
        case 'J': MODE = 2; DIRNAME = optarg; break;
        case 'f': CFROM = strtoull(optarg, NULL, 10); break;
        case 'T': CTO = strtoull(optarg, NULL, 10); have_to = 1; break;
        case 'K': KTARGET = atoi(optarg); break;
        case 'S': SAMPLEFILE = optarg; break;
        case 'k': SAMPLEK = strtoull(optarg, NULL, 10); break;
        default: usage(argv[0]);
        }
    }
    int na = argc - optind; char **av = argv + optind;
    if (na < 1) usage(argv[0]);
    N = (u64)strtod(av[0], NULL); NTARGET = N;
    if (na > 1) CMIN = atoi(av[1]);
    if (na > 2) LOGW = atoi(av[2]);
    NTHREADS = na > 3 && atoi(av[3]) > 0 ? atoi(av[3]) : (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (na > 4) LOGC = atoi(av[4]);
    if (na > 5) LOGLB = atoi(av[5]);
    if (na > 6) LOGB = atoi(av[6]);
    W = 1ull << LOGW; HMASK = (W << 2) - 1;
    CH = 1ull << LOGC; LB = 1ull << LOGLB; SB = 1ull << LOGB; BPC = CH / SB;
    MINMATCH = CMIN >= 3 ? CMIN - 1 : 1;
    if (KTARGET && (CMIN > 3 || KTARGET < CMIN + 2)) { fprintf(stderr, "-K needs CMIN <= 3 and K >= CMIN + 2\n"); return 1; }
    if (SB > CH) { fprintf(stderr, "block must not be larger than the chunk\n"); return 1; }
    if (LB >= CH) { fprintf(stderr, "lookback must be smaller than the chunk\n"); return 1; }
    if (MODE != 0) {                       /* files hold complete chunks only */
        END_EXCEPTION = 0;
        u64 K = (N + 1) / CH;
        if (MODE == 1) { if (!have_to) CTO = K; K = CTO; }
        if (K == 0) { fprintf(stderr, "N is smaller than one chunk\n"); return 1; }
        N = K * CH - 1;
    }
    if ((double)((long double)LB / logl((long double)N + 2)) < (double)W) {
        fprintf(stderr, "lookback 2^%d numbers holds only ~%.3g runs near N, fewer than W = 2^%d;\n"
                        "increase the lookback (and chunk) or decrease W\n", LOGLB, (double)((long double)LB / logl((long double)N + 2)), LOGW);
        return 1;
    }
    NCH = N / CH + 1;
    NB = N / SB + 1;
    t0 = now();

    u64 r = (u64)sqrtl((long double)N + 1) + 2;
    uint8_t *sm = calloc(r + 1, 1);
    bp = xmalloc(sizeof(u32) * (r / 2 + 16));
    for (u64 i = 2; i <= r; i++) if (!sm[i]) { if (i > 2) bp[nbp++] = (u32)i; for (u64 j = i * i; j <= r; j += i) sm[j] = 1; }
    free(sm);
    if (DEDUP == 0)
        printf("pass-A window tables: %.3f GB per thread\n", ((sizeof(run_t) + sizeof(slim_t)) * (double)W + 32.0 * W) / 1e9);
    else {
        double rpc = (double)(CH + LB) / log((double)N + 2) * 1.15, bpr = sizeof(geo_t) + 3 * sizeof(u64) + sizeof(u32);
        printf("pass-A arrays: ~%.0f bytes/run, ~%.2f GB per thread, ~%.1f GB total\n", bpr, bpr * rpc / 1e9, bpr * rpc * NTHREADS / 1e9);
    }
    const char *modes[] = {"monolithic", "pass A to files", "join files"};
    printf("passwalk_par %s N=%llu CMIN=%d dedup=%s W=2^%d threads=%d chunk=2^%d lookback=2^%d block=2^%d (%llu chunks, %llu blocks) primes: %s\n",
           modes[MODE], (unsigned long long)N, CMIN, DEDUP ? "sort" : "window", LOGW, NTHREADS, LOGC, LOGLB, LOGB,
           (unsigned long long)NCH, (unsigned long long)NB,
#ifdef USE_PRIMESIEVE
           "primesieve " PRIMESIEVE_VERSION
#else
           "built-in sieve"
#endif
           );
    fflush(stdout);
    ncpu_online = (int)sysconf(_SC_NPROCESSORS_ONLN);
    ctxs = calloc(NTHREADS, sizeof(ctx_t));

    if (MODE == 1) {                                   /* pass A to files */
        if (mkdir(DIRNAME, 0775) && errno != EEXIST) { perror(DIRNAME); return 1; }
        if (CFROM > CTO) CFROM = CTO;
        todo = xmalloc(sizeof(u64) * (CTO - CFROM + 1));
        for (u64 c = CFROM; c < CTO; c++) if (!chunk_exists(c)) todo[ntodo++] = c;
        printf("chunks %llu..%llu: %llu to compute (%llu already done)\n", (unsigned long long)CFROM,
               (unsigned long long)CTO, (unsigned long long)ntodo, (unsigned long long)(CTO - CFROM - ntodo));
        fflush(stdout);
        run_pass(0);
        printf("pass A done: %llu chunks in %.0fs\n", (unsigned long long)ntodo, now() - t0);
        return 0;
    }

    T1s = calloc(NCH, sizeof(frame_t)); T3s = calloc(NCH, sizeof(frame_t)); Aframe = calloc(NCH, sizeof(frame_t));
    bbox = xmalloc(sizeof(box_t) * NB); bstart = xmalloc(sizeof(frame_t) * NB);
    if (MODE == 0) {
        todo = xmalloc(sizeof(u64) * NCH);
        for (u64 c = 0; c < NCH; c++) todo[ntodo++] = c;
        run_pass(0);
        for (int i = 0; i < NTHREADS; i++) {
            if (ctxs[i].tgapmax > gapmax_all) gapmax_all = ctxs[i].tgapmax;
            for (int k = 0; k < 64; k++) gaphist_all[k] += ctxs[i].tgaphist[k];
            for (size_t j = 0; j < ctxs[i].npr; j++) {
                if (nrel == caprel) { caprel = caprel ? 2 * caprel : 1 << 16; rel = xrealloc(rel, caprel * sizeof(prun_t)); }
                rel[nrel++] = ctxs[i].pr[j];
            }
            free(ctxs[i].pr); ctxs[i].pr = NULL; ctxs[i].npr = ctxs[i].cappr = 0;
            free(ctxs[i].geo); free(ctxs[i].fp); free(ctxs[i].tk); free(ctxs[i].tk2); free(ctxs[i].prv); free(ctxs[i].tab);
            free(ctxs[i].ring); free(ctxs[i].sring); free(ctxs[i].head);
            ctxs[i].ring = NULL; ctxs[i].sring = NULL; ctxs[i].head = NULL;
        }
    } else {                                           /* join chunk files */
        for (u64 c = 0; c < NCH; c++) read_chunk(c);
        printf("read %llu chunk files  [%.0fs]\n", (unsigned long long)NCH, now() - t0);
    }

    /* join: absolute frames, blocks and runs */
    frame_t S = {0, 0, 0};
    for (u64 c = 0; c < NCH; c++) { Aframe[c] = frame_for(S, T1s[c]); S = compose(Aframe[c], T3s[c]); }
    frame_t E = S;
    if (SAMPLEFILE) {                                  /* sampling instead of searching */
        if (MODE != 2) { fprintf(stderr, "-S needs -J\n"); return 1; }
        Sstart = xmalloc(sizeof(frame_t) * (NCH + 1));
        for (u64 c = 0; c < NCH; c++) Sstart[c] = compose(Aframe[c], T1s[c]);
        Sstart[NCH] = E;
        u64 ntask = NCH + (NTARGET > N);
        spts = calloc(ntask, sizeof(spt_t *)); nspt = calloc(ntask, sizeof(size_t));
        run_pass(2);
        FILE *f = fopen(SAMPLEFILE, "wb"); if (!f) { perror(SAMPLEFILE); return 1; }
        spt_t z = {0, 0, 0}; size_t tot = 1; wr(f, &z, sizeof z);
        for (u64 t = 0; t < ntask; t++) { wr(f, spts[t], nspt[t] * sizeof(spt_t)); tot += nspt[t]; }
        fclose(f);
        spt_t last = spts[ntask - 1][nspt[ntask - 1] - 1];
        printf("sampled %zu points (every %llu runs per chunk) to %s; last point: step %llu at (%.17g, %.17g)  [%.0fs]\n",
               tot, (unsigned long long)SAMPLEK, SAMPLEFILE, (unsigned long long)last.n, last.x, last.y, now() - t0);
        return 0;
    }
    for (u64 j = 0; j < NB; j++) {
        if (blk_lo(j) >= blk_hi(j)) continue;
        frame_t A = Aframe[blk_lo(j) / CH];
        bstart[j] = compose(A, bstart[j]);
        i128 ax, ay, bx, by; box_t *q = &bbox[j];
        rot(A.k, q->x0, q->y0, &ax, &ay); rot(A.k, q->x1, q->y1, &bx, &by);
        q->x0 = A.x + (ax < bx ? ax : bx); q->x1 = A.x + (ax < bx ? bx : ax);
        q->y0 = A.y + (ay < by ? ay : by); q->y1 = A.y + (ay < by ? by : ay);
    }
    part = xmalloc(sizeof(run_t) * (nrel + 1));
    for (size_t j = 0; j < nrel; j++) run_to_abs(&rel[j].r, Aframe[rel[j].task], &part[npart++]);
    free(rel);
    char b1[48], b2[48], b3[48];
    u64 npairs = 0; for (int k = 0; k < 64; k++) npairs += gaphist_all[k];
    printf("pass A: end (%s, %s) heading %d, %llu same-line overlap pairs, %zu runs kept (overlapping >= %d earlier runs)  [%.0fs]\n",
           s128(E.x, b1), s128(E.y, b2), E.k, (unsigned long long)npairs, npart, MINMATCH, now() - t0);
    printf("same-line overlap pairs by run distance (2^k..2^(k+1)-1):");
    for (int k = 0; k < 64; k++) if (gaphist_all[k]) printf(" 2^%d:%llu", k, (unsigned long long)gaphist_all[k]);
    if (DEDUP == 0) printf("   max distance %llu runs (window %llu runs)\n", (unsigned long long)gapmax_all, (unsigned long long)W);
    else printf("   max distance %llu runs (lookback holds >= ~%.3g runs)\n", (unsigned long long)gapmax_all,
                (double)((long double)LB / logl((long double)N + 2)));

    build_pieces();
    long long byc[KMAX] = {0};
    for (size_t i = 0; i < npc; i++) byc[pc[i].c < KMAX ? pc[i].c : KMAX - 1]++;
    printf("pieces (same-line overlaps, constant run set): %zu  by collinear count:", npc);
    for (int c = 2; c < KMAX; c++) if (byc[c]) printf(" c=%d:%lld", c, byc[c]);
    printf("%s\n", MINMATCH > 1 ? "   (pieces with c < CMIN only partly collected)" : "");
    char fn[256];
    snprintf(fn, sizeof fn, "pieces_c3_%.0e.txt", (double)N);
    FILE *fp = fopen(fn, "w");
    fprintf(fp, "# c orientation line a b  start-prime-of-each-run   (pieces covered by >= 3 runs on one line)\n");
    for (size_t i = 0; i < npc; i++) if (pc[i].c >= 3) {
        const piece_t *P = &pc[i];
        fprintf(fp, "%d %s %s %s %s", P->c, P->o ? "row" : "column", s128(P->line, b1), s128(P->a, b2), s128(P->b, b3));
        for (int q = 0; q < P->c; q++) fprintf(fp, " %lld", (long long)part[pidx[P->r0 + q]].n0);
        fprintf(fp, "\n");
    }
    fclose(fp);
    printf("pieces with c >= 3 written to %s\n", fn);
    int CB = KTARGET && KTARGET - 2 > CMIN ? KTARGET - 2 : CMIN;    /* pass-B candidates: c >= CB */
    if (KTARGET) printf("target %d passes: pass B for pieces with c >= %d, meetings of pieces with %d <= c < %d evaluated directly\n",
                        KTARGET, CB, CMIN, CB);
    for (int o = 0; o < 2; o++) {
        cand[o] = xmalloc(sizeof(u32) * (npc + 1));
        for (size_t i = 0; i < npc; i++) if (pc[i].o == o && pc[i].c >= CB) cand[o][ncand[o]++] = (u32)i;
        qsort(cand[o], ncand[o], sizeof(u32), cmp_cand);
        cline[o] = xmalloc(sizeof(i128) * (ncand[o] + 1));
        for (size_t i = 0; i < ncand[o]; i++) cline[o][i] = pc[cand[o][i]].line;
    }
    snprintf(fn, sizeof fn, "points4_%.0e_cmin%d%s.txt", (double)N, CMIN, KTARGET ? "_K" : "");
    fpts = fopen(fn, "w");
    fprintf(fpts, "# passes x y  step-of-each-pass   (points with >= 4 passes among those evaluated)\n");
    if (KTARGET && CB > CMIN) {
        evaluate_meetings(CMIN, CB);
        printf("meetings of perpendicular pieces with %d <= c < %d: %lld evaluated\n", CMIN, CB, nmeet);
    }

    /* pass B: only blocks whose bounding box touches a candidate piece */
    sel = xmalloc(sizeof(u64) * NB);
    for (u64 j = 0; j < NB; j++) {
        if (blk_lo(j) >= blk_hi(j)) continue;
        const box_t *q = &bbox[j]; int hit = 0;
        for (int o = 0; o < 2 && !hit; o++) {
            i128 l0 = o ? q->y0 : q->x0, l1 = o ? q->y1 : q->x1;     /* piece lines: rows (o=1) or columns */
            i128 m0 = o ? q->x0 : q->y0, m1 = o ? q->x1 : q->y1;
            size_t lo = 0, hi = ncand[o];
            while (lo < hi) { size_t mid = (lo + hi) / 2; if (cline[o][mid] < l0) lo = mid + 1; else hi = mid; }
            for (size_t i = lo; i < ncand[o] && cline[o][i] <= l1; i++) {
                const piece_t *P = &pc[cand[o][i]];
                if (P->a <= m1 && m0 <= P->b) { hit = 1; break; }
            }
        }
        if (hit) sel[nsel++] = j;
    }
    printf("pass B: %llu of %llu blocks touch a candidate piece\n", (unsigned long long)nsel, (unsigned long long)NB);
    fflush(stdout);
    if (nsel) run_pass(1);
    for (int i = 0; i < NTHREADS; i++) ncr += ctxs[i].ncr;
    cr = xmalloc(sizeof(cross_t) * (ncr + 1)); ncr = 0;
    for (int i = 0; i < NTHREADS; i++) { memcpy(cr + ncr, ctxs[i].cr, ctxs[i].ncr * sizeof(cross_t)); ncr += ctxs[i].ncr; free(ctxs[i].cr); }
    printf("pass B: %zu crossings of candidate pieces  [%.0fs]\n", ncr, now() - t0);

    evaluate();
    fclose(fpts);
    printf("points with >= 4 passes written to %s\n", fn);
    printf("points evaluated by pass count:");
    for (int m = 1; m < KMAX; m++) if (hist[m]) printf(" %d:%lld", m, hist[m]);
    printf("\n");
    /* a point with >= 2*CMIN-1 passes has H >= CMIN or V >= CMIN, so it lies on a
       candidate piece: the search is exhaustive for a(k) with k >= 2*CMIN-2 */
    int kfrom = CMIN >= 2 ? 2 * CMIN - 2 : 2;
    if (KTARGET) kfrom = KTARGET - 1;
    for (int k = kfrom; k < KMAX; k++) if (best[k])
        printf("a(%d) = %lld   at (%s, %s)\n", k, (long long)best[k], s128(bestx[k], b1), s128(besty[k], b2));
    int top = 0; for (int k = 1; k < KMAX; k++) if (best[k]) top = k;
    if (top + 1 < kfrom) top = kfrom - 1;
    printf("no point passed %d times up to N = %llu (so a(%d) > N)\n", top + 2, (unsigned long long)N, top + 1);
    printf("total %.0fs\n", now() - t0);
    return 0;
}
