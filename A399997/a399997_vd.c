/*
 * a399997_vd.c -- independent check of A399997 terms by a value-driven search
 * ===========================================================================
 *
 * A399997: a(n) = max number of distinct positive differences of an n-subset of
 * {0..M}, M = n(n-1)/2.  With D distinct differences, R = M - D is both the number
 * of repeated pairs and the number of holes in 1..M (see a399997.c).
 *
 * This program shares no search code with a399997.c / a399997_cuda.cu and branches
 * differently: a399997.c places marks from the ends inward, this one branches on
 * difference VALUES.  For a span L (first mark 0, last mark L, L >= M - K) the
 * largest value v in 1..L that is neither a difference yet nor declared a hole is
 * resolved, in this order of disjoint cases:
 *   (a) v is a hole: it is added to the forbidden set F, and every position that
 *       would create v with a placed mark is removed from the allowed positions A;
 *   (b) v is the difference of a placed mark s and a new mark y = s +- v: one branch
 *       per such y in A, each branch also removing the earlier y's from A;
 *   (c) v is the difference of two new marks y, y+v (none of the y's of (b) used).
 * A new mark may never create a forbidden value.  A node is cut when
 *   - its collisions exceed K, or
 *   - |F| plus the uncovered values that no pair with a mark in A can still create
 *     exceeds K - (M - L), or
 *   - (collisions) + (sum of the r smallest collision counts of the positions in A
 *     against the current difference set) exceeds K, r = marks still to place.
 * There is no reflection symmetry breaking: every ruler is found in both
 * orientations, and solutions are reported once per reflection class (the
 * orientation whose gap sequence is lexicographically smaller).  Case (c) can find
 * the same ruler more than once; reported rulers are de-duplicated.
 *
 * USAGE
 *   a399997_vd N K [-t THREADS] [-s SPLIT] [-p i/m] [-o LOG]
 *     Every ruler with R <= K (n = N <= 16, or N <= 20 in the 192-bit build), one
 *     line each, then counts by R.
 *     SPLIT = depth at which the tree is cut into tasks (default 6).  -p i/m runs only
 *     the tasks with index = i (mod m), so the check can be spread over machines.
 *     -o LOG appends every finished task (its rulers, then "T index nodes") to LOG;
 *     rerunning the same command skips the tasks already in the log.
 *   a399997_vd merge LOG [LOG ...]
 *     Combine the logs of a partitioned check: rulers and counts, and whether every
 *     task is done.
 *
 * Build: cc -O3 -march=native -pthread -o a399997_vd a399997_vd.c
 *   Bit sets are unsigned __int128 (n <= 16).  -DWORDS=3 gives 192-bit sets (n <= 20),
 *   with the same tasks, node counts and logs for n <= 16.
 */
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#ifndef WORDS
#define WORDS 2       /* 64-bit words per bit set: 2 -> n <= 16 (unsigned __int128), 3 -> n <= 20 */
#endif
#define TOPB (64 * WORDS - 1)   /* highest bit; rev() maps bit i to bit TOPB - i */

static inline uint64_t rev64(uint64_t x)
{
#if defined(__aarch64__)
    __asm__("rbit %0, %1" : "=r"(x) : "r"(x));
    return x;
#else
    x = ((x >> 1) & 0x5555555555555555ULL) | ((x & 0x5555555555555555ULL) << 1);
    x = ((x >> 2) & 0x3333333333333333ULL) | ((x & 0x3333333333333333ULL) << 2);
    x = ((x >> 4) & 0x0F0F0F0F0F0F0F0FULL) | ((x & 0x0F0F0F0F0F0F0F0FULL) << 4);
    return __builtin_bswap64(x);
#endif
}

#if WORDS == 2
typedef unsigned __int128 bits_t;
static inline bits_t none(void) { return 0; }
static inline bits_t bor(bits_t a, bits_t b) { return a | b; }
static inline bits_t band(bits_t a, bits_t b) { return a & b; }
static inline bits_t bandn(bits_t a, bits_t b) { return a & ~b; }   /* a & ~b */
static inline bits_t shl(bits_t a, int k) { return a << k; }
static inline bits_t shr(bits_t a, int k) { return a >> k; }
static inline int any(bits_t x) { return x != 0; }
static inline bits_t droplow(bits_t x) { return x & (x - 1); }      /* clear the lowest bit */
static inline int test(bits_t x, int i) { return (int)(x >> i) & 1; }
static inline int pc(bits_t x) { return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64)); }
static inline bits_t B(int i) { return (bits_t)1 << i; }
static inline bits_t range(int lo, int hi)
{
    if (hi < lo) return 0;
    bits_t m = (hi >= TOPB) ? ~(bits_t)0 : (B(hi + 1) - 1);
    return m & ~(B(lo) - 1);
}
static inline int hibit(bits_t x)
{
    uint64_t h = (uint64_t)(x >> 64);
    return h ? 127 - __builtin_clzll(h) : 63 - __builtin_clzll((uint64_t)x);
}
static inline int lobit(bits_t x)
{
    uint64_t l = (uint64_t)x;
    return l ? __builtin_ctzll(l) : 64 + __builtin_ctzll((uint64_t)(x >> 64));
}
static inline bits_t rev(bits_t x) { return ((bits_t)rev64((uint64_t)x) << 64) | rev64((uint64_t)(x >> 64)); }
static inline uint64_t word(bits_t x, int i) { return (uint64_t)(x >> (64 * i)); }
static inline int cmpbits(bits_t a, bits_t b) { return (a > b) - (a < b); }
#else
typedef struct { uint64_t w[WORDS]; } bits_t;
static inline bits_t none(void) { bits_t r = {{0}}; return r; }
static inline bits_t bor(bits_t a, bits_t b) { for (int i = 0; i < WORDS; i++) a.w[i] |= b.w[i]; return a; }
static inline bits_t band(bits_t a, bits_t b) { for (int i = 0; i < WORDS; i++) a.w[i] &= b.w[i]; return a; }
static inline bits_t bandn(bits_t a, bits_t b) { for (int i = 0; i < WORDS; i++) a.w[i] &= ~b.w[i]; return a; }
/* the shifts pick their source words by compare-and-select instead of a variable index,
   which keeps the words in registers (1.4x faster overall on the GB10) */
static inline bits_t shl(bits_t a, int k)   /* 0 <= k <= TOPB */
{
    bits_t r;
    int q = k >> 6, s = k & 63;
    for (int i = 0; i < WORDS; i++) {
        uint64_t hi = 0, lo = 0;
        for (int j = 0; j < WORDS; j++) {
            hi = (j == i - q) ? a.w[j] : hi;
            lo = (j == i - q - 1) ? a.w[j] : lo;
        }
        r.w[i] = (hi << s) | ((lo >> 1) >> (63 - s));
    }
    return r;
}
static inline bits_t shr(bits_t a, int k)   /* 0 <= k <= TOPB */
{
    bits_t r;
    int q = k >> 6, s = k & 63;
    for (int i = 0; i < WORDS; i++) {
        uint64_t lo = 0, hi = 0;
        for (int j = 0; j < WORDS; j++) {
            lo = (j == i + q) ? a.w[j] : lo;
            hi = (j == i + q + 1) ? a.w[j] : hi;
        }
        r.w[i] = (lo >> s) | ((hi << 1) << (63 - s));
    }
    return r;
}
static inline int any(bits_t x)
{
    uint64_t o = 0;
    for (int i = 0; i < WORDS; i++) o |= x.w[i];
    return o != 0;
}
static inline bits_t droplow(bits_t x)
{
    for (int i = 0; i < WORDS; i++) if (x.w[i]) { x.w[i] &= x.w[i] - 1; break; }
    return x;
}
static inline int test(bits_t x, int i) { return (int)(x.w[i >> 6] >> (i & 63)) & 1; }
static inline int pc(bits_t x)
{
    int c = 0;
    for (int i = 0; i < WORDS; i++) c += __builtin_popcountll(x.w[i]);
    return c;
}
static inline bits_t B(int k)
{
    bits_t r;
    for (int i = 0; i < WORDS; i++) r.w[i] = (i == (k >> 6)) ? (uint64_t)1 << (k & 63) : 0;
    return r;
}
static inline bits_t range(int lo, int hi)   /* bits lo..hi, none if hi < lo */
{
    bits_t r;
    for (int i = 0; i < WORDS; i++) {
        int b0 = 64 * i, l = lo > b0 ? lo : b0, h = hi < b0 + 63 ? hi : b0 + 63;
        if (h < l) { r.w[i] = 0; continue; }
        uint64_t m = (h - b0 == 63) ? ~(uint64_t)0 : (((uint64_t)1 << (h - b0 + 1)) - 1);
        r.w[i] = m & ~(((uint64_t)1 << (l - b0)) - 1);
    }
    return r;
}
static inline int hibit(bits_t x)
{
    for (int i = WORDS - 1; i > 0; i--) if (x.w[i]) return 64 * i + 63 - __builtin_clzll(x.w[i]);
    return 63 - __builtin_clzll(x.w[0]);
}
static inline int lobit(bits_t x)
{
    for (int i = 0; i < WORDS - 1; i++) if (x.w[i]) return 64 * i + __builtin_ctzll(x.w[i]);
    return 64 * (WORDS - 1) + __builtin_ctzll(x.w[WORDS - 1]);
}
static inline bits_t rev(bits_t x)
{
    bits_t r;
    for (int i = 0; i < WORDS; i++) r.w[i] = rev64(x.w[WORDS - 1 - i]);
    return r;
}
static inline uint64_t word(bits_t x, int i) { return x.w[i]; }
static inline int cmpbits(bits_t a, bits_t b)
{
    for (int i = WORDS - 1; i >= 0; i--) if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
    return 0;
}
#endif

typedef struct {
    bits_t S, A, cov, F;   /* marks, allowed positions, differences, forbidden values */
    int nf, c, r, L;
} node_t;

static int N, M, K;
static int SPLIT = 6;

/* collected tasks */
static node_t *tasks;
static size_t ntask, tcap;

/* solutions (deduplicated at the end) */
typedef struct { bits_t S; int L, R; } sol_t;
static sol_t *sols;
static size_t nsol, scap;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static atomic_size_t next_task, tasks_done;
static atomic_uint_fast64_t total_nodes;
static int PI = 0, PM = 1;          /* partition: tasks with index % PM == PI */
static FILE *logfp;
static uint8_t *tdone;

typedef struct {
    uint64_t nodes;
    int collect;
    sol_t *buf;                     /* rulers found in the current task */
    size_t nb, cb;
} wctx_t;

static void add_sol(sol_t x)        /* caller holds lock (or is single-threaded) */
{
    if (nsol == scap) { scap = scap ? 2 * scap : 256; sols = realloc(sols, scap * sizeof *sols); }
    sols[nsol++] = x;
}

static void found(wctx_t *X, node_t *s)
{
    if (X->nb == X->cb) { X->cb = X->cb ? 2 * X->cb : 16; X->buf = realloc(X->buf, X->cb * sizeof *X->buf); }
    X->buf[X->nb].S = s->S;
    X->buf[X->nb].L = s->L;
    X->buf[X->nb].R = s->c;
    X->nb++;
}

static void rec(wctx_t *X, node_t s, int depth);

/* add mark y to s (y in s.A); returns 0 if that is impossible within the budget */
static int place(node_t *s, int y)
{
    bits_t SR = rev(s->S);
    bits_t dl = shr(SR, TOPB - y), dr = shr(s->S, y);   /* y - m (m < y), m - y (m > y) */
    bits_t nw = bor(dl, dr);
    if (any(band(nw, s->F))) return 0;
    s->c += pc(band(dl, dr)) + pc(band(nw, s->cov));
    if (s->c > K) return 0;
    s->cov = bor(s->cov, nw);
    s->S = bor(s->S, B(y));
    s->A = bandn(s->A, B(y));
    /* positions that would now create a forbidden value with y */
    bits_t FR = rev(s->F);
    s->A = bandn(s->A, bor(shl(s->F, y), shr(FR, TOPB - y)));
    s->r--;
    return 1;
}

static void emit_task(node_t *s)
{
    pthread_mutex_lock(&lock);
    if (ntask == tcap) { tcap = tcap ? 2 * tcap : 4096; tasks = realloc(tasks, tcap * sizeof *tasks); }
    tasks[ntask++] = *s;
    pthread_mutex_unlock(&lock);
}

static void rec(wctx_t *X, node_t s, int depth)
{
    X->nodes++;
    if (X->collect && depth == SPLIT) { emit_task(&s); return; }
    if (s.r == 0) { found(X, &s); return; }
    const int L = s.L, Kp = K - (M - L);
    bits_t A = s.A;
    if (pc(A) < s.r) return;
    /* values a future mark could still create (with a mark in S or another future mark) */
    bits_t AR = rev(A), reach = none();
    for (bits_t t = s.S; any(t); t = droplow(t)) {
        int m = lobit(t);
        reach = bor(reach, bor(shr(A, m), shr(AR, TOPB - m)));
    }
    if (s.r >= 2) reach = bor(reach, range(1, hibit(A) - lobit(A)));
    bits_t U = bandn(bandn(range(1, L), s.cov), s.F);
    const int lost = pc(bandn(U, reach));   /* uncovered values nothing can create any more */
    if (s.nf + lost > Kp) return;
    /* collision lookahead */
    {
        int H[64] = {0};
        bits_t SR = rev(s.S);
        for (bits_t t = A; any(t); t = droplow(t)) {
            int y = lobit(t);
            bits_t dl = shr(SR, TOPB - y), dr = shr(s.S, y);
            int cc = pc(band(dl, dr)) + pc(band(bor(dl, dr), s.cov));
            H[cc < 63 ? cc : 63]++;
        }
        int need = s.r, sum = 0;
        for (int v = 0; v < 64 && need > 0; v++) {
            int t = H[v] < need ? H[v] : need;
            sum += t * v;
            need -= t;
        }
        if (need > 0 || s.c + sum > K) return;
    }
    bits_t Uc = band(U, reach);
    if (!any(Uc)) {
        /* nothing left to cover: place the remaining marks in increasing order */
        for (bits_t t = A; any(t); t = droplow(t)) {
            int y = lobit(t);
            node_t q = s;
            q.A = bor(bandn(q.A, range(0, y)), B(y));
            if (place(&q, y)) rec(X, q, depth + 1);
        }
        return;
    }
    int v = hibit(Uc);
    /* (a) v is a hole */
    if (s.nf + 1 + lost <= Kp) {
        node_t q = s;
        q.F = bor(q.F, B(v));
        q.nf++;
        q.A = bandn(bandn(q.A, shl(s.S, v)), shr(s.S, v));
        rec(X, q, depth + 1);
    }
    /* (b) v = |y - m| with m placed */
    bits_t P = band(A, bor(shl(s.S, v), shr(s.S, v)));
    bits_t Aex = A;
    for (bits_t t = P; any(t); t = droplow(t)) {
        int y = lobit(t);
        node_t q = s;
        q.A = Aex;
        if (place(&q, y)) rec(X, q, depth + 1);
        Aex = bandn(Aex, B(y));
    }
    /* (c) v = (y+v) - y with both new */
    if (s.r >= 2) {
        bits_t Q = band(Aex, shr(Aex, v));
        for (bits_t t = Q; any(t); t = droplow(t)) {
            int y = lobit(t);
            node_t q = s;
            q.A = Aex;
            if (!place(&q, y)) continue;
            if (!test(q.A, y + v)) continue;
            if (place(&q, y + v)) rec(X, q, depth + 1);
        }
    }
}

static void *worker(void *arg)
{
    (void)arg;
    wctx_t X;
    memset(&X, 0, sizeof X);
    for (;;) {
        size_t k = atomic_fetch_add(&next_task, 1);
        if (k >= ntask) break;
        size_t i = ntask - 1 - k;       /* largest spans first: those tasks are the heaviest */
        if ((int)(i % (size_t)PM) != PI || tdone[i]) continue;
        uint64_t before = X.nodes;
        X.nb = 0;
        rec(&X, tasks[i], SPLIT + 1);   /* depth > SPLIT: no collecting */
        pthread_mutex_lock(&lock);
        for (size_t j = 0; j < X.nb; j++) {
            add_sol(X.buf[j]);
            if (logfp) {
                fprintf(logfp, "S %zu %d %d", i, X.buf[j].R, X.buf[j].L);
                for (int b = 0; b <= X.buf[j].L; b++) if (test(X.buf[j].S, b)) fprintf(logfp, " %d", b);
                fprintf(logfp, "\n");
            }
        }
        if (logfp) {
            fprintf(logfp, "T %zu %llu\n", i, (unsigned long long)(X.nodes - before));
            fflush(logfp);
        }
        tdone[i] = 1;
        pthread_mutex_unlock(&lock);
        atomic_fetch_add(&tasks_done, 1);
    }
    atomic_fetch_add(&total_nodes, X.nodes);
    free(X.buf);
    return NULL;
}

static int cmp_sol(const void *a, const void *b)
{
    const sol_t *x = a, *y = b;
    if (x->L != y->L) return x->L - y->L;
    return cmpbits(x->S, y->S);
}

static uint64_t tasks_hash(void)
{
    /* the words holding bits 0..M, at least two: for n <= 16 both builds give the same hash */
    const int nw = M / 64 + 1 > 2 ? M / 64 + 1 : 2;
    uint64_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < ntask; i++) {
        const node_t *t = &tasks[i];
        const bits_t *b[4] = { &t->S, &t->A, &t->cov, &t->F };
        for (int k = 0; k < 4; k++)
            for (int j = 0; j < nw; j++) h = (h ^ word(*b[k], j)) * 1099511628211ULL;
        uint64_t f[4] = { (uint64_t)t->nf, (uint64_t)t->c, (uint64_t)t->r, (uint64_t)t->L };
        for (int k = 0; k < 4; k++) h = (h ^ f[k]) * 1099511628211ULL;
    }
    return h;
}

/*
 * Read a log: header, then per finished task its "S idx R L marks" lines and a
 * "T idx nodes" line.  Only S lines directly followed by the T line of their task
 * count (a crash can leave a partial block at the end).  Marks tasks in done[],
 * adds the rulers to sols; returns the number of tasks newly marked.
 */
static size_t read_log(const char *name, uint8_t *done, size_t total, uint64_t *nodes)
{
    FILE *f = fopen(name, "r");
    if (!f) return 0;
    char line[4096];
    if (!fgets(line, sizeof line, f)) { fclose(f); return 0; }
    sol_t pend[4096];
    size_t np = 0, nd = 0, pidx = (size_t)-1;
    while (fgets(line, sizeof line, f)) {
        size_t idx;
        int R, L, off;
        if (line[0] == 'S' && sscanf(line + 1, "%zu %d %d%n", &idx, &R, &L, &off) == 3) {
            if (idx != pidx) np = 0;
            pidx = idx;
            sol_t x = { .L = L, .R = R };
            char *p = line + 1 + off;
            int m, k;
            while (sscanf(p, "%d%n", &m, &k) == 1 && m >= 0 && m <= TOPB) { x.S = bor(x.S, B(m)); p += k; }
            if (np < 4096) pend[np++] = x;
            continue;
        }
        unsigned long long cnt;
        if (line[0] == 'T' && sscanf(line + 1, "%zu %llu", &idx, &cnt) == 2 && idx < total && !done[idx]) {
            done[idx] = 1;
            nd++;
            if (nodes) *nodes += cnt;
            if (idx == pidx) for (size_t j = 0; j < np; j++) add_sol(pend[j]);
        }
        np = 0;
        pidx = (size_t)-1;
    }
    fclose(f);
    return nd;
}

/* print the rulers in sols (canonical orientation, de-duplicated) and the counts by R */
static void report(int any_missing)
{
    size_t k = 0;
    for (size_t i = 0; i < nsol; i++) {
        int a[64], m = 0;
        for (int b = 0; b <= sols[i].L; b++) if (test(sols[i].S, b)) a[m++] = b;
        int cmp = 0;
        for (int j = 0; j < m - 1 && !cmp; j++) {
            int g1 = a[j + 1] - a[j], g2 = a[m - 1 - j] - a[m - 2 - j];
            cmp = (g1 > g2) - (g1 < g2);
        }
        if (cmp <= 0) sols[k++] = sols[i];
    }
    qsort(sols, k, sizeof *sols, cmp_sol);
    size_t u = 0;
    for (size_t i = 0; i < k; i++) if (!u || cmp_sol(&sols[i], &sols[u - 1])) sols[u++] = sols[i];
    long cnt[256] = {0};
    for (size_t i = 0; i < u; i++) {
        printf("R=%d L=%d:", sols[i].R, sols[i].L);
        for (int b = 0; b <= sols[i].L; b++) if (test(sols[i].S, b)) printf(" %d", b);
        printf("\n");
        cnt[sols[i].R]++;
    }
    int any = 0;
    for (int r = 0; r <= K; r++) if (cnt[r]) { printf("  R=%d (D=%d): %ld rulers\n", r, M - r, cnt[r]); any = 1; }
    if (any_missing) printf("  INCOMPLETE: not every task is done\n");
    else if (!any) printf("  no ruler with R <= %d: a(%d) <= %d\n", K, N, M - K - 1);
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static int cmd_merge(int argc, char **argv)
{
    char hdr0[256] = "";
    size_t total = 0, nd = 0;
    uint64_t nodes = 0;
    uint8_t *done = NULL;
    for (int i = 0; i < argc; i++) {
        FILE *f = fopen(argv[i], "r");
        char line[256];
        if (!f || !fgets(line, sizeof line, f)) { fprintf(stderr, "cannot read %s\n", argv[i]); return 1; }
        fclose(f);
        line[strcspn(line, "\n")] = 0;
        if (!hdr0[0]) {
            snprintf(hdr0, sizeof hdr0, "%s", line);
            char *p;
            if (sscanf(line, "# a399997_vd v1 n=%d K=%d", &N, &K) != 2 || !(p = strstr(line, "tasks="))) {
                fprintf(stderr, "bad header in %s\n", argv[i]);
                return 1;
            }
            total = strtoull(p + 6, NULL, 10);
            done = calloc(total ? total : 1, 1);
            M = N * (N - 1) / 2;
        } else if (strcmp(hdr0, line) != 0) {
            fprintf(stderr, "%s is from a different check\n", argv[i]);
            return 1;
        }
        nd += read_log(argv[i], done, total, &nodes);
    }
    printf("%s\n%zu of %zu tasks done, %.4g nodes\n", hdr0, nd, total, (double)nodes);
    report(nd < total);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 3 && !strcmp(argv[1], "merge")) return cmd_merge(argc - 2, argv + 2);
    if (argc < 3) {
        fprintf(stderr, "usage: a399997_vd N K [-t THREADS] [-s SPLIT] [-p i/m] [-o LOG]\n"
                        "       a399997_vd merge LOG [LOG ...]\n");
        return 2;
    }
    N = atoi(argv[1]);
    K = atoi(argv[2]);
    int T = (int)sysconf(_SC_NPROCESSORS_ONLN);
    const char *logname = NULL;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "-t") && i + 1 < argc) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-s") && i + 1 < argc) SPLIT = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) logname = argv[++i];
        else if (!strcmp(argv[i], "-p") && i + 1 < argc) {
            if (sscanf(argv[++i], "%d/%d", &PI, &PM) != 2 || PM < 1 || PI < 0 || PI >= PM) {
                fprintf(stderr, "bad -p\n");
                return 2;
            }
        }
    }
    M = N * (N - 1) / 2;
    if (N < 3 || M > TOPB || K < 0 || K > 255) {
        fprintf(stderr, "need 3 <= N <= %d and 0 <= K <= 255%s\n", WORDS == 2 ? 16 : 20,
                WORDS == 2 ? " (N <= 20 with -DWORDS=3)" : "");
        return 2;
    }
    double t0 = now();
    /* phase 1: the top of the tree, cut at depth SPLIT into tasks */
    wctx_t X;
    memset(&X, 0, sizeof X);
    X.collect = 1;
    for (int L = M - K; L <= M; L++) {
        if (L < N - 1) continue;
        node_t s;
        memset(&s, 0, sizeof s);
        s.L = L;
        s.S = bor(B(0), B(L));
        s.A = range(1, L - 1);
        s.cov = B(L);
        s.r = N - 2;
        rec(&X, s, 0);
    }
    for (size_t j = 0; j < X.nb; j++) add_sol(X.buf[j]);   /* rulers above the cut (small n) */
    atomic_store(&total_nodes, X.nodes);
    char header[256];
    snprintf(header, sizeof header, "# a399997_vd v1 n=%d K=%d split=%d tasks=%zu hash=%016llx",
             N, K, SPLIT, ntask, (unsigned long long)tasks_hash());
    tdone = calloc(ntask ? ntask : 1, 1);
    size_t mine = 0;
    for (size_t i = 0; i < ntask; i++) if ((int)(i % (size_t)PM) == PI) mine++;
    size_t already = 0;
    if (logname) {
        FILE *f = fopen(logname, "r");
        if (f) {
            char line[256] = "";
            if (fgets(line, sizeof line, f)) line[strcspn(line, "\n")] = 0;
            int last = '\n';
            if (fseek(f, -1, SEEK_END) == 0) last = fgetc(f);
            fclose(f);
            if (strcmp(line, header) != 0) {
                fprintf(stderr, "log %s belongs to a different check:\n  %s\n  expected %s\n", logname, line, header);
                return 1;
            }
            uint64_t nd0 = 0;
            already = read_log(logname, tdone, ntask, &nd0);
            atomic_fetch_add(&total_nodes, nd0);
            logfp = fopen(logname, "a");
            if (logfp && last != '\n') fputc('\n', logfp);
        } else {
            logfp = fopen(logname, "w");
            if (logfp) { fprintf(logfp, "%s\n", header); fflush(logfp); }
        }
        if (!logfp) { perror(logname); return 1; }
    }
    atomic_store(&tasks_done, already);
    fprintf(stderr, "n=%d M=%d K=%d: %zu tasks at depth %d (%zu in partition %d/%d, %zu already done)\n",
            N, M, K, ntask, SPLIT, mine, PI, PM, already);
    pthread_t *th = malloc(T * sizeof *th);
    for (int i = 0; i < T; i++) pthread_create(&th[i], NULL, worker, NULL);
    /* progress: tasks done (tasks differ a lot in size, so this is only a rough guide) */
    double last = 0;
    while (atomic_load(&tasks_done) < mine) {
        usleep(200000);
        double el = now() - t0;
        if (el - last >= (isatty(2) ? 1.0 : 60.0)) {
            last = el;
            fprintf(stderr, "%s%zu/%zu tasks  %zu rulers  %.0fs%s", isatty(2) ? "\r" : "",
                    (size_t)atomic_load(&tasks_done), mine, nsol, el, isatty(2) ? "   " : "\n");
        }
    }
    for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
    if (isatty(2)) fprintf(stderr, "\n");
    if (logfp) fclose(logfp);
    printf("n=%d M=%d K=%d: %.4g nodes, %.1fs%s\n", N, M, K, (double)atomic_load(&total_nodes), now() - t0,
           PM > 1 ? "  (one partition: combine the logs with `a399997_vd merge`)" : "");
    report(0);
    return 0;
}
