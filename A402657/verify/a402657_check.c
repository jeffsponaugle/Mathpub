/*
 * a402657_check.c -- independent verification program for OEIS A402657.
 *
 * a(n) = number of ways to tile an n X n square with rectangles of integer side lengths such
 * that, when every cell is labelled with the width W and the height H of the rectangle covering
 * it, both W and H are weakly decreasing from left to right along every row and weakly
 * decreasing from bottom to top along every column.  Tilings are counted as placed (no
 * symmetry reduction).
 *
 * The program works on general boards with NC columns and NR rows (the sequence is NC = NR = n)
 * and contains three counters that share no counting code (brute force, plain DP, reduced DP):
 *
 *   brute0   enumerate ALL rectangle tilings and test each finished tiling against the
 *            definition.  No pruning at all.  Practical up to 5 x 5.
 *   brute    same enumeration, but a rectangle is rejected at once when it already violates the
 *            definition against a cell that is filled.  Every finished tiling is still tested
 *            against the full definition.  Practical up to 8 x 8.
 *   plain    row-by-row transfer ("plain DP").  The state is the complete list of rectangles
 *            met by the last finished row.  Simple, used up to 12 x 12.
 *   plainsplit, plainsplit2
 *            the plain DP run separately for every choice of the first rectangle (or the first
 *            two rectangles) of the bottom row, and added up.  Same method, far less memory per
 *            run; this is how the plain DP fits 13 x 13.
 *   reduced  the same sweep with a per-column state that forgets everything the rows above can
 *            no longer depend on, and drops states that provably cannot be completed.  Much
 *            smaller, used for 13 x 13.  It is checked against plain, brute and the mirror
 *            symmetry T(NC,NR) = T(NR,NC) (which neither DP uses or "knows").
 *
 * Build:   cc -O2 -o a402657_check a402657_check.c -lpthread
 * Usage:   a402657_check selftest
 *          a402657_check brute0|brute|plain|plainsplit|plainsplit2|reduced NC [NR] [-t threads] [-v]
 *          a402657_check reducedclass N W H [W2 H2] [-t threads] [-v]
 *          -w       128-bit counts (automatic for boards of 19 x 19 and more)
 *          -x K     start with 2^K instead of 1 way to reach the empty board (tests the 128-bit
 *                   counts: the result must be 2^K times the count)
 *
 * Coordinates: columns x = 0..NC-1 from left to right, rows y = 0..NR-1 from bottom to top.
 * "Old" rectangle (relative to a row y): one that has a cell in a row below y.
 * "New" rectangle: one whose bottom row is y or higher.
 */
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/resource.h>
#include <time.h>

typedef unsigned __int128 u128;

#define MAXN 20                 /* reduced DP: widths, heights and row counts in 5-bit fields */
#define MAXN_PLAIN 15           /* plain DP: 4-bit fields */

static int NC, NR;              /* board: NC columns, NR rows */

static void die(const char *msg)
{
    fprintf(stderr, "FATAL: %s\n", msg);
    exit(1);
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static double peak_rss_mb(void)
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    return (double)ru.ru_maxrss / 1048576.0;      /* bytes on macOS */
#else
    return (double)ru.ru_maxrss / 1024.0;         /* kilobytes elsewhere */
#endif
}

static const char *u128str(u128 v)
{
    static char buf[4][48];
    static int which;
    char *p = buf[which = (which + 1) & 3] + 47;
    *p = 0;
    do { *--p = (char)('0' + (int)(v % 10)); v /= 10; } while (v);
    return p;
}

/* ============================================================================================
 * Part 1.  Brute force, straight from the definition.
 * ============================================================================================ */

static int bf_w[MAXN + 1][MAXN + 1];    /* bf_w[y][x] = width of the rectangle covering (x,y), 0 = empty */
static int bf_h[MAXN + 1][MAXN + 1];    /* bf_h[y][x] = its height */
static int bf_prune;
static uint64_t bf_count, bf_leaves;

/* The definition, tested on a completely filled board: along every row W and H are weakly
 * decreasing from left to right, along every column weakly decreasing from bottom to top. */
static int bf_valid(void)
{
    for (int y = 0; y < NR; y++)
        for (int x = 0; x < NC; x++) {
            if (x + 1 < NC && (bf_w[y][x + 1] > bf_w[y][x] || bf_h[y][x + 1] > bf_h[y][x])) return 0;
            if (y + 1 < NR && (bf_w[y + 1][x] > bf_w[y][x] || bf_h[y + 1][x] > bf_h[y][x])) return 0;
        }
    return 1;
}

/* Would a w x h rectangle with lower left cell (x0,y0) contradict the definition against a
 * cell that is already filled?  (A contradiction between two filled cells can never be
 * repaired, so rejecting it loses no valid tiling.) */
static int bf_clash(int x0, int y0, int w, int h)
{
    for (int y = y0; y < y0 + h; y++) {
        if (x0 > 0 && bf_w[y][x0 - 1] && (bf_w[y][x0 - 1] < w || bf_h[y][x0 - 1] < h)) return 1;
        if (x0 + w < NC && bf_w[y][x0 + w] && (bf_w[y][x0 + w] > w || bf_h[y][x0 + w] > h)) return 1;
    }
    for (int x = x0; x < x0 + w; x++) {
        if (y0 > 0 && bf_w[y0 - 1][x] && (bf_w[y0 - 1][x] < w || bf_h[y0 - 1][x] < h)) return 1;
        if (y0 + h < NR && bf_w[y0 + h][x] && (bf_w[y0 + h][x] > w || bf_h[y0 + h][x] > h)) return 1;
    }
    return 0;
}

static void bf_search(void)
{
    int x0 = -1, y0 = -1;
    for (int y = 0; y < NR && x0 < 0; y++)          /* first empty cell, bottom row first */
        for (int x = 0; x < NC; x++)
            if (!bf_w[y][x]) { x0 = x; y0 = y; break; }
    if (x0 < 0) {                                   /* board full: one rectangle tiling */
        bf_leaves++;
        if (bf_valid()) bf_count++;
        else if (bf_prune) die("brute: a pruned search produced an invalid tiling");
        return;
    }
    /* the rectangle covering the first empty cell has that cell as its lower left corner */
    for (int w = 1; x0 + w <= NC; w++) {
        if (bf_w[y0][x0 + w - 1]) break;
        for (int h = 1; y0 + h <= NR; h++) {
            int empty = 1;
            for (int x = x0; x < x0 + w; x++) if (bf_w[y0 + h - 1][x]) empty = 0;
            if (!empty) break;
            if (bf_prune && bf_clash(x0, y0, w, h)) continue;
            for (int y = y0; y < y0 + h; y++) for (int x = x0; x < x0 + w; x++) { bf_w[y][x] = w; bf_h[y][x] = h; }
            bf_search();
            for (int y = y0; y < y0 + h; y++) for (int x = x0; x < x0 + w; x++) { bf_w[y][x] = 0; bf_h[y][x] = 0; }
        }
    }
}

static uint64_t brute(int nc, int nr, int prune)
{
    NC = nc; NR = nr;
    memset(bf_w, 0, sizeof bf_w);
    memset(bf_h, 0, sizeof bf_h);
    bf_prune = prune; bf_count = 0; bf_leaves = 0;
    bf_search();
    return bf_count;
}

/* ============================================================================================
 * Part 2.  Machinery shared by the two row-by-row counters.
 *
 * A level is a set of (state, count) pairs: count = number of ways to fill rows 0..y-1 (with
 * some rectangles sticking out above) that lead to the state.  Level y+1 is produced from level
 * y by expanding every state into all ways of filling row y.  Successors go into a hash table
 * that is split into independently locked and independently growing parts ("shards", chosen by
 * the top bits of the hash of the state).  A finished level is squeezed into plain arrays, one
 * per shard, and each array is released as soon as its states have been expanded.  All of this
 * memory comes straight from mmap, so releasing it really returns it to the system.  Counts are
 * unsigned 64-bit, every addition is overflow checked, the final total is 128-bit.  With WIDE
 * set (added Dec 2026 for 19 x 19, where single counts pass 2^64) a count is two words, low word
 * first, and its additions are overflow checked as 128-bit numbers.
 * ============================================================================================ */

enum { PLAIN = 0, REDUCED = 1 };

static int METHOD;
static int KW;                  /* 64-bit words per state key */
static int STRIDE;              /* words per entry: KW key words, then the count (never 0) */
static int WIDE;                /* 1: the count is two words (128 bits) */
static u128 UNIT = 1;           /* the count of the start state */
static int VERBOSE;

#define MAX_SHARD_BITS 12
#define MAX_NSHARD (1 << MAX_SHARD_BITS)
#define BATCH 32                /* successors a thread collects per shard before taking its lock */
#define MIN_CAP 1024            /* smallest shard table (slots) */

typedef struct {
    uint64_t *tab;              /* open addressing, linear probing; count word 0 = empty slot */
    uint64_t cap, used;
    pthread_mutex_t mu;
} Shard;

typedef struct {
    int nsh;                    /* number of arrays in use */
    uint64_t *ent[MAX_NSHARD];
    uint64_t n[MAX_NSHARD];
    uint64_t total;
} Level;

static Shard shards[MAX_NSHARD];
static int dbits;               /* the level being built has 1 << dbits shards */
static Level level_a, level_b;

static atomic_size_t mem_now, mem_peak;         /* bytes of state storage: current, maximum */

static inline size_t entry_bytes(uint64_t n) { return (size_t)n * (size_t)STRIDE * sizeof(uint64_t); }

static uint64_t *ent_alloc(uint64_t n)          /* zero-filled room for n entries */
{
    size_t bytes = entry_bytes(n);
    size_t cur = atomic_fetch_add(&mem_now, bytes) + bytes, old = atomic_load(&mem_peak);
    while (cur > old && !atomic_compare_exchange_weak(&mem_peak, &old, cur)) { }
    void *p = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
    if (p == MAP_FAILED) die("out of memory");
    return p;
}

static void ent_free(uint64_t *p, uint64_t n)
{
    if (!p) return;
    atomic_fetch_sub(&mem_now, entry_bytes(n));
    if (munmap(p, entry_bytes(n))) die("munmap failed");
}

static inline uint64_t mix64(uint64_t x)
{
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

static inline uint64_t hash_key(const uint64_t *k)
{
    uint64_t h = 0;
    for (int i = 0; i < KW; i++) h = mix64(h + k[i] + 0x9e3779b97f4a7c15ULL);
    return h;
}

static inline unsigned shard_of(uint64_t h) { return dbits ? (unsigned)(h >> (64 - dbits)) : 0; }

static inline uint64_t slot_of(uint64_t h, uint64_t cap)       /* uses the bits below the shard bits */
{
    return (uint64_t)(((u128)(h << dbits) * cap) >> 64);
}

static inline int cnt_empty(const uint64_t *e) { return !e[KW] && !(WIDE && e[KW + 1]); }       /* a free slot */

static inline int key_equal(const uint64_t *a, const uint64_t *b)
{
    for (int i = 0; i < KW; i++) if (a[i] != b[i]) return 0;
    return 1;
}

static void shard_grow(Shard *s, uint64_t need)
{
    uint64_t ncap = need + need / 2 + need / 16;                /* load about 0.64 after growing */
    if (ncap < MIN_CAP) ncap = MIN_CAP;
    uint64_t *nt = ent_alloc(ncap);
    for (uint64_t i = 0; i < s->cap; i++) {
        const uint64_t *e = s->tab + i * STRIDE;
        if (cnt_empty(e)) continue;
        uint64_t pos = slot_of(hash_key(e), ncap);
        while (!cnt_empty(nt + pos * STRIDE)) if (++pos == ncap) pos = 0;
        memcpy(nt + pos * STRIDE, e, (size_t)STRIDE * sizeof(uint64_t));
    }
    ent_free(s->tab, s->cap);
    s->tab = nt; s->cap = ncap;
}

/* add n entries (key, count) to a shard, merging equal keys */
static void shard_insert(Shard *s, const uint64_t *ent, int n)
{
    pthread_mutex_lock(&s->mu);
    if ((s->used + (uint64_t)n) * 5 > s->cap * 4) shard_grow(s, s->used + (uint64_t)n);     /* keep load <= 0.8 */
    for (int i = 0; i < n; i++, ent += STRIDE) {
        uint64_t pos = slot_of(hash_key(ent), s->cap);
        for (;;) {
            uint64_t *t = s->tab + pos * STRIDE;
            if (cnt_empty(t)) { memcpy(t, ent, (size_t)STRIDE * sizeof(uint64_t)); s->used++; break; }
            if (key_equal(t, ent)) {
                if (!WIDE) { if (__builtin_add_overflow(t[KW], ent[KW], &t[KW])) die("64-bit count overflow (use -w)"); }
                else {
                    u128 a = ((u128)t[KW + 1] << 64) | t[KW], b = ((u128)ent[KW + 1] << 64) | ent[KW], c;
                    if (__builtin_add_overflow(a, b, &c)) die("128-bit count overflow");
                    t[KW] = (uint64_t)c; t[KW + 1] = (uint64_t)(c >> 64);
                }
                break;
            }
            if (++pos == s->cap) pos = 0;
        }
    }
    pthread_mutex_unlock(&s->mu);
}

/* per-thread working storage */
typedef struct {
    int y;                                      /* the row being filled */
    uint64_t cnt, cnt_hi;                       /* count of the state being expanded (cnt_hi: its high word if WIDE) */
    int br[MAXN + 1], bw[MAXN + 1], bh[MAXN + 1];   /* the state, per column (meaning depends on METHOD) */
    int nr[MAXN + 1], nw[MAXN + 1], nh[MAXN + 1];   /* reduced: the row under construction, per column */
    uint64_t key[4];                            /* plain: key of the row under construction */
    uint64_t *buf;                              /* MAX_NSHARD * BATCH pending entries */
    uint16_t fill[MAX_NSHARD];
    uint64_t emitted;
    Level *src;
    pthread_t tid;
} Worker;

static atomic_int next_part;

static void emit(Worker *w, const uint64_t *key)
{
    unsigned s = shard_of(hash_key(key));
    uint64_t *e = w->buf + ((size_t)s * BATCH + w->fill[s]) * (size_t)STRIDE;
    for (int i = 0; i < KW; i++) e[i] = key[i];
    e[KW] = w->cnt;
    if (WIDE) e[KW + 1] = w->cnt_hi;
    if (++w->fill[s] == BATCH) {
        shard_insert(&shards[s], w->buf + (size_t)s * BATCH * (size_t)STRIDE, BATCH);
        w->fill[s] = 0;
    }
    w->emitted++;
}

static void plain_expand(Worker *w, const uint64_t *key);
static void reduced_expand(Worker *w, const uint64_t *key);

static void *worker_main(void *arg)
{
    Worker *w = arg;
    for (;;) {
        int p = atomic_fetch_add(&next_part, 1);        /* next array of the source level */
        if (p >= w->src->nsh) break;
        const uint64_t *e = w->src->ent[p];
        for (uint64_t i = 0; i < w->src->n[p]; i++, e += STRIDE) {
            w->cnt = e[KW];
            if (WIDE) w->cnt_hi = e[KW + 1];
            if (METHOD == PLAIN) plain_expand(w, e); else reduced_expand(w, e);
        }
        ent_free(w->src->ent[p], w->src->n[p]);         /* these states are done */
        w->src->ent[p] = NULL; w->src->n[p] = 0;
    }
    for (int s = 0; s < (1 << dbits); s++)
        if (w->fill[s]) { shard_insert(&shards[s], w->buf + (size_t)s * BATCH * (size_t)STRIDE, w->fill[s]); w->fill[s] = 0; }
    return NULL;
}

typedef struct {
    uint64_t peak_states;       /* largest level */
    uint64_t sum_states;        /* all levels together */
    uint64_t transitions;       /* successors generated (after dropping dead ones in the reduced method) */
    double seconds;
    double table_mb;            /* largest amount of state storage in use at one time */
} Stats;

/* Count the tilings of the nc x nr board with the given method. */
static u128 count_dp(int method, int nc, int nr, int nthreads, Stats *st)
{
    if (nc < 1 || nr < 1 || nc > MAXN || nr > MAXN) die("board size out of range");
    if (method == PLAIN && (nc > MAXN_PLAIN || nr > MAXN_PLAIN)) die("the plain DP handles boards up to 15 x 15");
    double t0 = now();
    NC = nc; NR = nr; METHOD = method;
    KW = method == PLAIN ? (8 * NC + 63) / 64 : (NC + 3) / 4;
    if (nc >= 19 || nr >= 19) WIDE = 1;
    if (!WIDE && (UNIT >> 64)) die("-x beyond 63 needs -w");
    STRIDE = KW + 1 + WIDE;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;
    atomic_store(&mem_now, 0); atomic_store(&mem_peak, 0);

    Level *src = &level_a, *dst = &level_b;
    memset(src, 0, sizeof *src);
    memset(dst, 0, sizeof *dst);
    for (int s = 0; s < MAX_NSHARD; s++) { shards[s].tab = NULL; shards[s].cap = shards[s].used = 0; pthread_mutex_init(&shards[s].mu, NULL); }

    /* Level 0: one state, an imaginary finished row under the board that restricts nothing.
     * plain:   one finished rectangle of width NC, height 15, in column 0 (byte 0xF0).
     * reduced: every column finished with caps 31 (15-bit field 0x7FE0).                       */
    src->nsh = 1;
    src->ent[0] = ent_alloc(1);
    if (method == PLAIN) src->ent[0][0] = 0xF0;
    else for (int c = 0; c < NC; c++) src->ent[0][c / 4] |= (uint64_t)0x7FE0 << (15 * (c % 4));
    src->ent[0][KW] = (uint64_t)UNIT;
    if (WIDE) src->ent[0][KW + 1] = (uint64_t)(UNIT >> 64);
    src->n[0] = 1; src->total = 1;

    Worker *wk = calloc((size_t)nthreads, sizeof(Worker));
    if (!wk) die("out of memory");
    for (int t = 0; t < nthreads; t++) {
        wk[t].buf = malloc((size_t)MAX_NSHARD * BATCH * (size_t)STRIDE * sizeof(uint64_t));
        if (!wk[t].buf) die("out of memory");
    }
    if (st) memset(st, 0, sizeof *st);

    for (int y = 0; y < NR; y++) {
        /* Number of shards for the level to be built: about one per 2048 source states (the
         * first level is sized from the board width).  This only affects speed and memory. */
        if (y == 0) dbits = 2 * NC - 14;
        else { dbits = 0; while (dbits < MAX_SHARD_BITS && (src->total >> (dbits + 12)) != 0) dbits++; }
        int nt = src->total < 4096 ? 1 : nthreads;
        if (nt > 1 && dbits < 6) dbits = 6;
        if (dbits < 0) dbits = 0;
        if (dbits > MAX_SHARD_BITS) dbits = MAX_SHARD_BITS;
        atomic_store(&next_part, 0);
        for (int t = 0; t < nt; t++) { wk[t].y = y; wk[t].src = src; wk[t].emitted = 0; memset(wk[t].fill, 0, sizeof wk[t].fill); }
        if (nt == 1) worker_main(&wk[0]);
        else {
            for (int t = 0; t < nt; t++) if (pthread_create(&wk[t].tid, NULL, worker_main, &wk[t])) die("pthread_create failed");
            for (int t = 0; t < nt; t++) pthread_join(wk[t].tid, NULL);
        }
        uint64_t trans = 0;
        for (int t = 0; t < nt; t++) trans += wk[t].emitted;
        /* squeeze the shard tables into the arrays of the next level */
        dst->nsh = 1 << dbits;
        dst->total = 0;
        for (int s = 0; s < dst->nsh; s++) {
            Shard *sh = &shards[s];
            dst->n[s] = sh->used;
            dst->ent[s] = NULL;
            if (sh->used) {
                uint64_t *out = ent_alloc(sh->used);
                uint64_t k = 0;
                for (uint64_t i = 0; i < sh->cap; i++)
                    if (!cnt_empty(sh->tab + i * STRIDE)) { memcpy(out + k * STRIDE, sh->tab + i * STRIDE, (size_t)STRIDE * sizeof(uint64_t)); k++; }
                if (k != sh->used) die("internal: shard count mismatch");
                dst->ent[s] = out;
                dst->total += k;
            }
            ent_free(sh->tab, sh->cap); sh->tab = NULL; sh->cap = sh->used = 0;
        }
        if (st) {
            if (dst->total > st->peak_states) st->peak_states = dst->total;
            st->sum_states += dst->total;
            st->transitions += trans;
        }
        if (VERBOSE)
            fprintf(stderr, "  %s %dx%d: after row %2d: %12llu states, %13llu transitions, %7.1f s, state storage peak %.0f MB, peak RSS %.0f MB\n",
                    method == PLAIN ? "plain" : "reduced", NC, NR, y, (unsigned long long)dst->total,
                    (unsigned long long)trans, now() - t0, (double)atomic_load(&mem_peak) / 1048576.0, peak_rss_mb());
        Level *tmp = src; src = dst; dst = tmp;
    }

    u128 total = 0;
    for (int s = 0; s < src->nsh; s++) {
        for (uint64_t i = 0; i < src->n[s]; i++) {
            const uint64_t *e = src->ent[s] + i * STRIDE;
            if (__builtin_add_overflow(total, WIDE ? (((u128)e[KW + 1] << 64) | e[KW]) : (u128)e[KW], &total)) die("128-bit count overflow");
        }
        ent_free(src->ent[s], src->n[s]); src->ent[s] = NULL; src->n[s] = 0;
    }
    if (atomic_load(&mem_now) != 0) die("internal: state storage not released");
    for (int t = 0; t < nthreads; t++) free(wk[t].buf);
    free(wk);
    for (int s = 0; s < MAX_NSHARD; s++) pthread_mutex_destroy(&shards[s].mu);
    if (st) { st->seconds = now() - t0; st->table_mb = (double)atomic_load(&mem_peak) / 1048576.0; }
    return total;
}

/* ============================================================================================
 * Part 3.  The plain row-by-row counter.
 *
 * State after rows 0..y-1 are filled: the rectangles met by row y-1, from left to right, each
 * as (w, h, r) = (width, height, number of its rows that lie above row y-1).
 *
 * Why two partial tilings with the same state have the same number of completions: the cells
 * of rows >= y that are still free are the same (the rectangles with r > 0 cover the same
 * cells), every condition of the definition that involves a cell in a row >= y compares labels
 * of cells in rows >= y-1, and all labels in row y-1 and of the rectangles sticking out of it
 * are given by the state.  Conditions inside rows < y were verified when those rows were built.
 *
 * Key: one byte per column; the first column of a rectangle holds (h << 4) | r, the others 0.
 * ============================================================================================ */

/* Splitting ("plainsplit").  If FIRST_W is not 0, only tilings whose bottom left rectangle is
 * FIRST_W x FIRST_H are counted; if SECOND_W is not 0 as well, the next rectangle of the bottom
 * row (the one on the cell (FIRST_W, 0)) must be SECOND_W x SECOND_H.  Every tiling has exactly
 * one rectangle on the bottom left cell and, unless that one spans the whole width, exactly one
 * on the bottom cell to its right, so the counts for all choices add up to the full count.
 * Each part needs far less memory than the whole. */
static int FIRST_W, FIRST_H, SECOND_W, SECOND_H;

static inline void key_set8(uint64_t *k, int x, unsigned v) { k[x >> 3] |= (uint64_t)v << (8 * (x & 7)); }
static inline void key_clr8(uint64_t *k, int x) { k[x >> 3] &= ~((uint64_t)255 << (8 * (x & 7))); }

/* Fill row y from column x on.  (pw, ph) = label of the cell (x-1, y), or (99, 99) at the left
 * border.  bw/bh/br describe, for every column, the rectangle covering the cell below. */
static void plain_dfs(Worker *w, int x, int pw, int ph)
{
    if (x == NC) { emit(w, w->key); return; }
    if (w->br[x] > 0) {
        /* The rectangle below continues into row y (x is its first column, because rectangles
         * of this row never overlap a continuing one).  Row condition against its left neighbour. */
        int wd = w->bw[x], ht = w->bh[x];
        if (wd > pw || ht > ph) return;
        key_set8(w->key, x, (unsigned)((ht << 4) | (w->br[x] - 1)));
        plain_dfs(w, x + wd, wd, ht);
        key_clr8(w->key, x);
        return;
    }
    /* The cell below is the top of a finished rectangle, so a new rectangle starts at (x, y). */
    int maxh = NR - w->y;                        /* it has to fit into the board */
    if (ph < maxh) maxh = ph;                    /* row condition: not taller than its left neighbour */
    int minw = 99;
    for (int wd = 1; x + wd <= NC && wd <= pw; wd++) {        /* row condition: not wider than its left neighbour */
        int c = x + wd - 1;
        if (w->br[c] > 0) break;                 /* cell (c, y) belongs to a continuing rectangle */
        if (w->bw[c] < minw) minw = w->bw[c];
        if (wd > minw) break;                    /* column condition: not wider than any rectangle below it */
        if (w->bh[c] < maxh) maxh = w->bh[c];    /* column condition: not taller than any rectangle below it */
        for (int ht = 1; ht <= maxh; ht++) {
            if (FIRST_W && w->y == 0) {
                if (x == 0 && (wd != FIRST_W || ht != FIRST_H)) continue;
                if (SECOND_W && x == FIRST_W && (wd != SECOND_W || ht != SECOND_H)) continue;
            }
            key_set8(w->key, x, (unsigned)((ht << 4) | (ht - 1)));
            plain_dfs(w, x + wd, wd, ht);
            key_clr8(w->key, x);
        }
    }
    /* (The row condition between a rectangle and its right neighbour is tested when the right
     * neighbour is placed or continued.) */
}

static void plain_expand(Worker *w, const uint64_t *key)
{
    int start = 0;
    for (int x = 0; x < NC; x++) {
        int b = (int)(key[x >> 3] >> (8 * (x & 7))) & 255;
        if (b) { start = x; w->bh[x] = b >> 4; w->br[x] = b & 15; w->bw[x] = 1; }
        else { w->bh[x] = w->bh[start]; w->br[x] = w->br[start]; w->bw[start]++; }
    }
    for (int x = 0; x < NC; ) {
        int wd = w->bw[x];
        for (int k = 1; k < wd; k++) w->bw[x + k] = wd;
        x += wd;
    }
    w->key[0] = w->key[1] = 0;
    plain_dfs(w, 0, 99, 99);
}

/* ============================================================================================
 * Part 4.  The reduced row-by-row counter.
 *
 * Same sweep, but the state keeps, per column c, only three small numbers (r, w, h):
 *
 *   r    = number of rows (>= y) still covered in column c by the old rectangle O(c) that
 *          covers the cell (c, y-1).
 *   w, h = if c is an "ascent" (c > 0 and r[c-1] < r[c]): the exact width and height of O(c).
 *          Otherwise: caps for the next rectangle D(c), the new rectangle that will start
 *          directly above O(c) at row y + r[c]:  D(c) is at most h tall, and if c is the
 *          rightmost column of D(c) it is at most w wide.
 *
 * Which conditions of the definition can involve an old rectangle and a new rectangle D?
 *  (V)  D directly above the old one.  All cells under D lie in the finished row just below it,
 *       where W and H are weakly decreasing, so the cell under D's rightmost column is the
 *       strictest: D must be no wider and no taller than the rectangle below its right end.
 *  (L)  D to the left of an old rectangle O.  This happens only at an ascent: D is the next
 *       rectangle of column c-1, O = O(c), and D must be at least as wide and as tall as O.
 *       This is why ascents keep exact sizes.  (D then ends above the top of O, so the column
 *       stops being an ascent once D is placed.  A column that is not an ascent never becomes
 *       one while its old rectangle lives, because its left neighbour column stays old at
 *       least as long.)
 *  (R)  D to the right of an old rectangle O, in a row t >= y.  Nothing to test: let P be the
 *       rectangle of D's column in row y-1.  O and P were neighbours in row y-1, so P is no
 *       wider/taller than O, and going up the column from P to D never increases W or H.
 * Old against old was settled in earlier rows.  New against new is tested with exact sizes.
 *
 * Caps may be lowered to any value that no valid completion can exceed; that changes nothing
 * for valid completions and makes different pasts collide.  With M = number of rows above the
 * row just filled and t(c) = (that row) + 1 + r[c] the row where D(c) starts, for H(D(c)):
 *  (B1) at most M - r[c]             (it has to fit under the top edge);
 *  (B2) at most the stored h         (old cap, or exact height of O(c));
 *  (B3) for k < c, r[k] <= r[c] < M: the cell (k, t(c)) lies in D(k) or above it in column k,
 *       so its H is at most H(D(k)), and it is to the left of D(c) in the same row:
 *       H(D(c)) <= hi[k];
 *  (B4) for k < c, r[c] < r[k] < M:  either D(c) ends below row t(k), i.e. H(D(c)) <= r[k]-r[c],
 *       or it is to the right of D(k) in row t(k):  H(D(c)) <= max(r[k]-r[c], hi[k]).
 * hi[c] is the minimum of these.  At an ascent c the next rectangle of column c-1 needs
 * H >= h[c] by (L); if h[c] > hi[c-1] the state has no completion and is dropped.
 * For W: D(c) with rightmost column c only uses columns that are free in row t(c), so it is at
 * most L = number of consecutive columns c, c-1, ... with r <= r[c] wide.  A column with
 * r = M is covered up to the top edge and gets w = h = 0.
 *
 * Key: 15 bits per column, r | w << 5 | h << 10, four columns per 64-bit word.
 * ============================================================================================ */

static void reduced_emit(Worker *w)
{
    int M = NR - w->y - 1;
    int r[MAXN + 1], cw[MAXN + 1], ch[MAXN + 1], hi[MAXN + 1];
    for (int c = 0; c < NC; c++) { r[c] = w->nr[c]; cw[c] = w->nw[c]; ch[c] = w->nh[c]; }
    for (int c = 0; c < NC; c++) {
        int v = M - r[c];                                           /* (B1) */
        if (ch[c] < v) v = ch[c];                                   /* (B2) */
        for (int k = 0; k < c; k++) {
            if (r[k] == M) continue;                                /* nothing ever starts above column k */
            int b = hi[k];                                          /* (B3) */
            if (r[k] > r[c] && r[k] - r[c] > b) b = r[k] - r[c];    /* (B4) */
            if (b < v) v = b;
        }
        hi[c] = v;
        if (c > 0 && r[c - 1] < r[c] && ch[c] > hi[c - 1]) return;  /* no completion possible */
    }
    uint64_t key[(MAXN + 3) / 4] = {0};
    for (int c = 0; c < NC; c++) {
        if (!(c > 0 && r[c - 1] < r[c])) {                          /* not an ascent: store caps */
            ch[c] = hi[c];
            if (r[c] == M) cw[c] = 0;
            else {
                int L = 1;
                while (c - L >= 0 && r[c - L] <= r[c]) L++;
                if (cw[c] > L) cw[c] = L;
            }
        }
        key[c / 4] |= (uint64_t)(r[c] | (cw[c] << 5) | (ch[c] << 10)) << (15 * (c % 4));
    }
    emit(w, key);
}

/* Fill row y from column x on.  lnew = 1 if the cell (x-1, y) belongs to a rectangle that
 * starts in row y; (pw, ph) is then its size. */
static void reduced_dfs(Worker *w, int x, int lnew, int pw, int ph)
{
    if (x == NC) { reduced_emit(w); return; }
    if (w->br[x] > 0) {
        /* The old rectangle continues in column x.  If its left neighbour in this row is new,
         * column x was an ascent, (bw, bh) is the exact size, and (L) must hold. */
        if (lnew && (w->bw[x] > pw || w->bh[x] > ph)) return;
        w->nr[x] = w->br[x] - 1; w->nw[x] = w->bw[x]; w->nh[x] = w->bh[x];
        reduced_dfs(w, x + 1, 0, 0, 0);
        return;
    }
    /* A new rectangle starts at (x, y). */
    int maxw = NC - x, maxh = NR - w->y;
    if (lnew) {                                  /* new against new: exact row condition */
        if (pw < maxw) maxw = pw;
        if (ph < maxh) maxh = ph;
    }                                            /* old left neighbour: nothing to test, see (R) */
    for (int wd = 1; wd <= maxw; wd++) {
        int c = x + wd - 1;                      /* rightmost column of the new rectangle */
        if (w->br[c] > 0) break;                 /* occupied by a continuing rectangle */
        if (wd > w->bw[c]) continue;             /* (V): width cap of the column under its right end */
        int mh = maxh < w->bh[c] ? maxh : w->bh[c];      /* (V): height cap of that column */
        for (int ht = 1; ht <= mh; ht++) {
            if (FIRST_W && w->y == 0) {
                if (x == 0 && (wd != FIRST_W || ht != FIRST_H)) continue;                        /* "reducedclass" */
                if (SECOND_W && x == FIRST_W && (wd != SECOND_W || ht != SECOND_H)) continue;   /* ... W H W2 H2 */
            }
            for (int k = x; k <= c; k++) { w->nr[k] = ht - 1; w->nw[k] = wd; w->nh[k] = ht; }
            reduced_dfs(w, x + wd, 1, wd, ht);
        }
    }
}

static void reduced_expand(Worker *w, const uint64_t *key)
{
    for (int c = 0; c < NC; c++) {
        int v = (int)(key[c / 4] >> (15 * (c % 4))) & 32767;
        w->br[c] = v & 31; w->bw[c] = (v >> 5) & 31; w->bh[c] = v >> 10;
    }
    reduced_dfs(w, 0, 0, 0, 0);
}

/* ============================================================================================
 * Part 5.  Self test and command line.
 * ============================================================================================ */

/* The plain counter, run once for every choice of the first rectangle (depth 1) or of the
 * first two rectangles (depth 2) of the bottom row; see FIRST_W above. */
static u128 plain_split(int nc, int nr, int depth, int nthreads, Stats *sum)
{
    u128 total = 0;
    int verbose = VERBOSE;
    double t0 = now();
    VERBOSE = 0;
    memset(sum, 0, sizeof *sum);
    for (int w0 = 1; w0 <= nc; w0++)
        for (int h0 = 1; h0 <= nr; h0++) {
            u128 sub = 0;
            uint64_t big = 0;
            /* second rectangle: none if the first spans the whole width or depth is 1 */
            int nw1 = (depth >= 2 && w0 < nc) ? nc - w0 : 0;
            for (int w1 = (nw1 ? 1 : 0); w1 <= nw1; w1++)
                for (int h1 = (nw1 ? 1 : 0); h1 <= (nw1 ? nr : 0); h1++) {
                    Stats st;
                    FIRST_W = w0; FIRST_H = h0; SECOND_W = w1; SECOND_H = h1;
                    sub += count_dp(PLAIN, nc, nr, nthreads, &st);
                    if (st.peak_states > big) big = st.peak_states;
                    if (st.peak_states > sum->peak_states) sum->peak_states = st.peak_states;
                    if (st.table_mb > sum->table_mb) sum->table_mb = st.table_mb;
                    sum->sum_states += st.sum_states;
                    sum->transitions += st.transitions;
                }
            total += sub;
            if (verbose)
                fprintf(stderr, "  bottom left rectangle %2d x %2d: %16s tilings, largest level %10llu states, total so far %s, %.1f s, peak RSS %.0f MB\n",
                        w0, h0, u128str(sub), (unsigned long long)big, u128str(total), now() - t0, peak_rss_mb());
        }
    FIRST_W = FIRST_H = SECOND_W = SECOND_H = 0;
    VERBOSE = verbose;
    sum->seconds = now() - t0;
    return total;
}

static const char *KNOWN[12] = { "", "1", "6", "30", "294", "2263", "31579", "333719", "5560499",
                                 "79559303", "1481486670", "25328894911" };

static int selftest(int nthreads)
{
    int bad = 0;
    double t0 = now();
    static u128 T[MAXN + 1][MAXN + 1];

    /* 1. brute force without any pruning (all boards up to 5 x 5), against the pruned brute force */
    for (int a = 1; a <= 5; a++)
        for (int b = 1; b <= 5; b++) {
            uint64_t v0 = brute(a, b, 0), all = bf_leaves, v1 = brute(a, b, 1);
            if (v0 != v1) { printf("MISMATCH brute0/brute %dx%d: %llu %llu\n", a, b, (unsigned long long)v0, (unsigned long long)v1); bad++; }
            if (a == b) printf("  %d x %d: %llu of %llu rectangle tilings are valid (unpruned brute force)\n", a, b, (unsigned long long)v0, (unsigned long long)all);
        }
    printf("selftest 1 done: unpruned vs pruned brute force, all boards up to 5 x 5   [%.1f s]\n", now() - t0);

    /* 2. pruned brute force vs both DPs, all boards up to 8 x 8 */
    for (int a = 1; a <= 8; a++)
        for (int b = 1; b <= 8; b++) {
            u128 v = brute(a, b, 1);
            u128 p = count_dp(PLAIN, a, b, nthreads, NULL);
            u128 r = count_dp(REDUCED, a, b, nthreads, NULL);
            T[a][b] = v;
            if (v != p || v != r) { printf("MISMATCH %dx%d: brute %s plain %s reduced %s\n", a, b, u128str(v), u128str(p), u128str(r)); bad++; }
        }
    printf("selftest 2 done: brute force = plain DP = reduced DP, all boards up to 8 x 8   [%.1f s]\n", now() - t0);

    /* 3. plain DP vs reduced DP on all boards up to 10 x 10 */
    for (int a = 1; a <= 10; a++)
        for (int b = 1; b <= 10; b++) {
            if (a <= 8 && b <= 8) continue;
            u128 p = count_dp(PLAIN, a, b, nthreads, NULL);
            u128 r = count_dp(REDUCED, a, b, nthreads, NULL);
            T[a][b] = p;
            if (p != r) { printf("MISMATCH %dx%d: plain %s reduced %s\n", a, b, u128str(p), u128str(r)); bad++; }
        }
    printf("selftest 3 done: plain DP = reduced DP, all boards up to 10 x 10   [%.1f s]\n", now() - t0);

    /* 3b. the plain DP split by the first one or two rectangles of the bottom row adds up to the unsplit count */
    for (int a = 1; a <= 9; a++)
        for (int b = 1; b <= 9; b++) {
            Stats st;
            u128 v1 = plain_split(a, b, 1, nthreads, &st);
            u128 v2 = (a <= 7 && b <= 7) || a == b ? plain_split(a, b, 2, nthreads, &st) : v1;
            if (v1 != T[a][b] || v2 != T[a][b]) { printf("MISMATCH plainsplit %dx%d: %s %s vs %s\n", a, b, u128str(v1), u128str(v2), u128str(T[a][b])); bad++; }
        }
    printf("selftest 3b done: split plain DP = unsplit plain DP, all boards up to 9 x 9   [%.1f s]\n", now() - t0);

    /* 4. mirror symmetry in the diagonal: T(a,b) = T(b,a) */
    for (int a = 1; a <= 10; a++)
        for (int b = 1; b < a; b++)
            if (T[a][b] != T[b][a]) { printf("ASYMMETRY %dx%d: %s vs %s\n", a, b, u128str(T[a][b]), u128str(T[b][a])); bad++; }
    printf("selftest 4 done: T(a,b) = T(b,a) for all a, b <= 10\n");

    /* 5. the known terms a(1..11) */
    for (int n = 1; n <= 11; n++) {
        u128 p = n <= 10 ? T[n][n] : count_dp(PLAIN, n, n, nthreads, NULL);
        u128 r = n <= 10 ? T[n][n] : count_dp(REDUCED, n, n, nthreads, NULL);
        int ok = !strcmp(u128str(p), KNOWN[n]) && !strcmp(u128str(r), KNOWN[n]);
        printf("  a(%d) = %s  %s\n", n, u128str(p), ok ? "ok" : "MISMATCH with the known term");
        if (!ok) bad++;
    }
    printf("selftest 5 done: a(1..11) against the listed terms   [%.1f s]\n", now() - t0);

    /* 6. the 128-bit counts: with 2^70 ways to reach the empty board every count is a multiple of
     *    2^70, so all of them use the high word; the results must be 2^70 times those above */
    WIDE = 1; UNIT = (u128)1 << 70;
    for (int a = 1; a <= 9; a++)
        for (int b = 1; b <= 9; b++) {
            u128 r = count_dp(REDUCED, a, b, nthreads, NULL);
            u128 p = a <= 7 && b <= 7 ? count_dp(PLAIN, a, b, nthreads, NULL) : r;
            if (r != T[a][b] << 70 || p != T[a][b] << 70) { printf("MISMATCH 128-bit counts %dx%d: %s / 2^70 is not %s\n", a, b, u128str(r), u128str(T[a][b])); bad++; }
        }
    WIDE = 0; UNIT = 1;
    printf("selftest 6 done: 128-bit counts, scaled by 2^70, all boards up to 9 x 9   [%.1f s]\n", now() - t0);
    printf(bad ? "SELFTEST FAILED (%d problems)\n" : "SELFTEST PASSED\n", bad);
    return bad;
}

int main(int argc, char **argv)
{
    int nthreads = 6;
    const char *cmd = NULL;
    int dims[5], nd = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-v")) VERBOSE = 1;
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-w")) WIDE = 1;
        else if (!strcmp(argv[i], "-x") && i + 1 < argc) { int k = atoi(argv[++i]); if (k < 0 || k > 100) die("-x: 0..100"); UNIT = (u128)1 << k; }
        else if (!cmd) cmd = argv[i];
        else if (nd < 5) dims[nd++] = atoi(argv[i]);
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;            /* the default of 6 suits a shared laptop */
    if (cmd && !strcmp(cmd, "selftest")) return selftest(nthreads) ? 1 : 0;
    if (!cmd || nd < 1) {
        fprintf(stderr, "usage: %s selftest [-t threads]\n"
                        "       %s brute0|brute|plain|plainsplit|plainsplit2|reduced NC [NR] [-t threads] [-v]\n"
                        "       %s reducedclass N W H [W2 H2] [-t threads] [-v]    N x N tilings whose bottom left rectangle is W x H\n"
                        "                    (and, with W2 H2, whose next rectangle of the bottom row is W2 x H2)\n"
                        "       -w: 128-bit counts (automatic from 19 x 19);  -x K: start from 2^K ways (test of the counts)\n", argv[0], argv[0], argv[0]);
        return 2;
    }
    if (!strcmp(cmd, "reducedclass")) {
        /* The reduced DP restricted to one choice of the bottom left rectangle (added Dec 2026 for
         * boards beyond 15 x 15, where a whole count no longer fits in memory).  The counts of all
         * N * N choices add up to the full count.
         * With W2 H2 the second rectangle of the bottom row (the one on the cell (W, 0)) is
         * prescribed as well, as in "plainsplit2".  It exists when W < N, and it is at most W wide
         * and H tall, so for W < N the counts of all W2 <= min(W, N - W), H2 <= H add up to the
         * count of the class W x H.  Other values of W2, H2 are refused rather than counted as 0. */
        Stats st;
        if ((nd != 3 && nd != 5) || dims[0] < 1 || dims[0] > MAXN || dims[1] < 1 || dims[1] > dims[0] || dims[2] < 1 || dims[2] > dims[0]) die("usage: reducedclass N W H [W2 H2]");
        FIRST_W = dims[1]; FIRST_H = dims[2];
        if (nd == 5) {
            if (dims[3] < 1 || dims[3] > dims[1] || dims[1] + dims[3] > dims[0] || dims[4] < 1 || dims[4] > dims[2]) die("reducedclass N W H W2 H2: need 1 <= W2 <= W, W + W2 <= N, 1 <= H2 <= H");
            SECOND_W = dims[3]; SECOND_H = dims[4];
        }
        u128 v = count_dp(REDUCED, dims[0], dims[0], nthreads, &st);
        if (SECOND_W) printf("second %d x %d  ", SECOND_W, SECOND_H);
        printf("reducedclass %dx%d, bottom left %d x %d: %s   (largest level %llu states, %llu states in all levels, %llu transitions, %d threads, %.2f s, state storage peak %.0f MB, peak RSS %.0f MB)\n",
               dims[0], dims[0], FIRST_W, FIRST_H, u128str(v), (unsigned long long)st.peak_states, (unsigned long long)st.sum_states,
               (unsigned long long)st.transitions, nthreads, st.seconds, st.table_mb, peak_rss_mb());
        return 0;
    }
    int nc = dims[0], nr = nd > 1 ? dims[1] : dims[0];
    if (nc < 1 || nr < 1 || nc > MAXN || nr > MAXN) die("board size out of range (1..20; plain DP and brute force 1..15)");
    double t0 = now();
    if (!strcmp(cmd, "brute0") || !strcmp(cmd, "brute")) {
        uint64_t v = brute(nc, nr, !strcmp(cmd, "brute"));
        printf("%s %dx%d: %llu   (%llu finished tilings examined, %.2f s)\n", cmd, nc, nr,
               (unsigned long long)v, (unsigned long long)bf_leaves, now() - t0);
    } else if (!strcmp(cmd, "plain") || !strcmp(cmd, "reduced")) {
        Stats st;
        u128 v = count_dp(!strcmp(cmd, "plain") ? PLAIN : REDUCED, nc, nr, nthreads, &st);
        printf("%s %dx%d: %s   (largest level %llu states, %llu states in all levels, %llu transitions, %d threads, %.2f s, state storage peak %.0f MB, peak RSS %.0f MB)\n",
               cmd, nc, nr, u128str(v), (unsigned long long)st.peak_states, (unsigned long long)st.sum_states,
               (unsigned long long)st.transitions, nthreads, st.seconds, st.table_mb, peak_rss_mb());
    } else if (!strcmp(cmd, "plainsplit") || !strcmp(cmd, "plainsplit2")) {
        Stats st;
        u128 v = plain_split(nc, nr, !strcmp(cmd, "plainsplit") ? 1 : 2, nthreads, &st);
        printf("%s %dx%d: %s   (largest level of any part %llu states, %llu transitions in all parts, %d threads, %.2f s, state storage peak %.0f MB, peak RSS %.0f MB)\n",
               cmd, nc, nr, u128str(v), (unsigned long long)st.peak_states, (unsigned long long)st.transitions,
               nthreads, st.seconds, st.table_mb, peak_rss_mb());
    } else die("unknown command");
    return 0;
}
