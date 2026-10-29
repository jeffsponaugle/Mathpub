/*
 * a399997.c -- exhaustive search for OEIS A399997
 * ================================================
 *
 * A399997: a(n) is the maximum number of distinct positive differences of an
 * n-element subset of {0, 1, ..., M}, M = n(n-1)/2.
 *
 *     n     3  4  5   6   7   8   9  10  11  12  13  14
 *     a(n)  3  6  9  13  19  26  32  40  49  58  68  79      (Gu 2026; a(13) Irvine)
 *
 * Reformulation
 * -------------
 * An n-set has exactly M pairs, and the container offers exactly M difference
 * values 1..M, so with D distinct differences
 *
 *     R = M - D = (number of pairs repeating an earlier difference)  "collisions"
 *               = (number of values in 1..M that are not a difference) "holes"
 *
 * and a(n) = M - min R.  We translate the set to start at 0; if it ends at L <= M,
 * the values L+1..M are holes, so L >= M - R.  Reflection x -> L - x preserves R.
 *
 * Search (outside-in branch and bound)
 * ------------------------------------
 * For each span L in [M-K, M] the program enumerates every ruler 0 = p0 < ... <
 * p(n-1) = L with R <= K.  Marks are placed from both ends inward: the state is a
 * set of left marks (max a) and right marks (min b), and the r marks still to be
 * placed lie in the open gap (a, b).  The next mark is the smallest remaining one
 * (a "left step") when a <= L - b, otherwise the largest (a "right step"), i.e. the
 * shallower side is extended; every position for it is tried.  Reflection is broken
 * by requiring p1 <= L - p(n-2) (ties are resolved at the leaf by comparing the gap
 * sequence with its reverse), so each ruler is counted once up to reflection.
 *
 * Difference sets are bit masks of WORDS 64-bit words: unsigned __int128 for the
 * default WORDS=2 (M <= 127, n <= 16), a word array for WORDS=3 (n <= 20, about 1.7x
 * slower).  Left marks are kept reversed (bit TOPB-s, TOPB = 64*WORDS-1) and right
 * marks plain (bit s); the differences of a new mark x with all placed marks are
 * then (LR >> (TOPB-x)) | (RM >> x).
 *
 * A node is pruned when one of these lower bounds on the final R exceeds K
 * (each is proved in the comments at the point of use):
 *   1. collisions so far;
 *   2. holes that no future mark can fill.  Future marks lie in (a, b), so the
 *      values they can still create are a union of intervals: (a-s)+[1, g] for a
 *      left mark s and (s-b)+[1, g] for a right mark s, g = b - a - 1.  This union
 *      is the set of offsets dilated by g, computed with log g shift-ors;
 *   3. collisions forced on the future marks: a future mark at y collides with
 *      the current difference set at least col(y) times, and these pairs are
 *      disjoint for different marks, so the final R >= R_now + (sum of the r
 *      smallest col(y) over the positions still available).
 *
 * Work is split into tasks (all nodes after SPLIT inner marks, found with a fixed
 * cheap pruning so the task list does not depend on the full bounds), which the
 * threads take from an atomic counter.  Every finished task and every solution is
 * appended to a log file, which is also the checkpoint: rerunning the same command
 * skips the finished tasks.  -p i/m runs the tasks with index = i (mod m), and
 * -p i-j/m those with i <= index mod m <= j, so a run can be spread over machines
 * (and over a399997_cuda) in any proportion and the logs combined with `summary`.
 *
 * USAGE
 * -----
 *   a399997 search N K [-t T] [-s SPLIT] [-p i[-j]/m] [-o LOG] [-d] [-q]
 *       Find every ruler with n = N marks and R <= K (canonical up to reflection).
 *       Prints each solution as it is found and a table by R at the end.  With no
 *       solution, a(N) <= M - K - 1.  -d lowers K to the best R found so far (finds
 *       the optimum and all optimal rulers with less work).  -o LOG keeps the
 *       log/checkpoint (default a399997_N_K.log); rerunning resumes.
 *   a399997 summary LOG [LOG ...]
 *       Combine logs of a partitioned run (-p) and print the totals.
 *   a399997 lb N [-t T] [-S SECONDS] [-r SEED]
 *       Simulated annealing for a lower bound on a(N) (any N, M <= 4000).
 *   a399997 brute N K
 *       Independent plain enumeration (left to right, counting bound only), N <= 11.
 *   a399997 rescore m0 m1 ... m(n-1)
 *       Distinct differences, R and the holes of a given set.
 *   a399997 selftest [NMAX]
 *       a(3..NMAX) and the number of optimal rulers against the known values
 *       (default NMAX = 12; 13 and 14 take about 1 and 20 CPU-minutes).
 *
 * Build: make   (cc -O3 -march=native -pthread -o a399997 a399997.c -lm; on the Sparks
 *        gcc wants -mcpu=native instead of -march=native); make a399997_w3 for n >= 17
 */
#define _GNU_SOURCE
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#ifndef WORDS
#define WORDS 2       /* 64-bit words per difference set: 2 -> n <= 16 (fast path), 3 -> n <= 20 */
#endif
#define TOPB (64 * WORDS - 1)   /* left marks are stored reversed, at bit TOPB - s */
#define MAXM TOPB               /* largest container */
#define MAXN 20
#define NB 32         /* histogram bins for col(y) */
/* col(y) <= n-1; the histogram caps it at 15 (only lowers the bound, and only for n >= 17),
   as the GPU program does, so both give the same node counts for every n */
#define HB(cc) ((cc) > 15 ? 15 : (cc))

#if WORDS == 2
typedef unsigned __int128 bs_t;
static inline bs_t bs_or(bs_t a, bs_t b) { return a | b; }
static inline bs_t bs_and(bs_t a, bs_t b) { return a & b; }
static inline bs_t bs_andn(bs_t a, bs_t b) { return a & ~b; }   /* a & ~b */
static inline bs_t bs_shr(bs_t a, int k) { return a >> k; }
static inline bs_t bs_shl(bs_t a, int k) { return a << k; }
static inline int bs_pc(bs_t x)
{
    return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64));
}
static inline bs_t bit(int i) { return (bs_t)1 << i; }
/* bits lo..hi inclusive (empty if hi < lo); hi <= TOPB */
static inline bs_t range(int lo, int hi)
{
    if (hi < lo) return 0;
    bs_t m = (hi >= TOPB) ? ~(bs_t)0 : (bit(hi + 1) - 1);
    return m & ~(bit(lo) - 1);
}
#else
typedef struct { uint64_t w[WORDS]; } bs_t;
static inline bs_t bs_or(bs_t a, bs_t b) { for (int i = 0; i < WORDS; i++) a.w[i] |= b.w[i]; return a; }
static inline bs_t bs_and(bs_t a, bs_t b) { for (int i = 0; i < WORDS; i++) a.w[i] &= b.w[i]; return a; }
static inline bs_t bs_andn(bs_t a, bs_t b) { for (int i = 0; i < WORDS; i++) a.w[i] &= ~b.w[i]; return a; }
static inline bs_t bs_shr(bs_t a, int k)   /* 0 <= k <= TOPB */
{
    bs_t r;
    int q = k >> 6, s = k & 63;
    for (int i = 0; i < WORDS; i++) {
        uint64_t lo = (i + q < WORDS) ? a.w[i + q] : 0, hi = (i + q + 1 < WORDS) ? a.w[i + q + 1] : 0;
        r.w[i] = s ? (lo >> s) | (hi << (64 - s)) : lo;
    }
    return r;
}
static inline bs_t bs_shl(bs_t a, int k)
{
    bs_t r;
    int q = k >> 6, s = k & 63;
    for (int i = 0; i < WORDS; i++) {
        uint64_t hi = (i - q >= 0) ? a.w[i - q] : 0, lo = (i - q - 1 >= 0) ? a.w[i - q - 1] : 0;
        r.w[i] = s ? (hi << s) | (lo >> (64 - s)) : hi;
    }
    return r;
}
static inline int bs_pc(bs_t x)
{
    int c = 0;
    for (int i = 0; i < WORDS; i++) c += __builtin_popcountll(x.w[i]);
    return c;
}
static inline bs_t bit(int k)
{
    bs_t r;
    for (int i = 0; i < WORDS; i++) r.w[i] = (i == (k >> 6)) ? (uint64_t)1 << (k & 63) : 0;
    return r;
}
static inline bs_t range(int lo, int hi)
{
    bs_t r;
    for (int i = 0; i < WORDS; i++) {
        int b0 = 64 * i, l = lo > b0 ? lo : b0, h = hi < b0 + 63 ? hi : b0 + 63;
        if (h < l) { r.w[i] = 0; continue; }
        uint64_t m = (h - b0 == 63) ? ~(uint64_t)0 : (((uint64_t)1 << (h - b0 + 1)) - 1);
        r.w[i] = m & ~(((uint64_t)1 << (l - b0)) - 1);
    }
    return r;
}
#endif
/* P | P<<1 | ... | P<<(g-1), g >= 1 */
static inline bs_t dilate(bs_t P, int g)
{
    bs_t D = P;
    int w = 1;
    while (2 * w <= g) { D = bs_or(D, bs_shl(D, w)); w *= 2; }
    if (w < g) D = bs_or(D, bs_shl(D, g - w));
    return D;
}
static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* ------------------------------------------------------------------------- */
/* Known values used by selftest                                             */
/* ------------------------------------------------------------------------- */

static const int KNOWN_A[] = { [3] = 3, [4] = 6, [5] = 9, [6] = 13, [7] = 19, [8] = 26,
                               [9] = 32, [10] = 40, [11] = 49, [12] = 58, [13] = 68, [14] = 79 };
/* number of optimal sets up to reflection and translation (Ed Pegg Jr, A399997 discussion,
   Oct 26 2026; n <= 12 also reproduced by an independent value-driven search) */
static const int KNOWN_CNT[] = { [3] = 1, [4] = 1, [5] = 9, [6] = 75, [7] = 14, [8] = 1,
                                 [9] = 38, [10] = 18, [11] = 3, [12] = 16, [13] = 25, [14] = 19 };

/* ------------------------------------------------------------------------- */
/* Run parameters and shared state                                           */
/* ------------------------------------------------------------------------- */

typedef struct {
    int n, M, K0;          /* marks, container, initial budget */
    int split;
    int pi, pj, pm;        /* partition: tasks with pi <= idx % pm <= pj */
    int dynamic;           /* -d: lower K to the best R found */
    int quiet, threads;
    const char *logname;
} params_t;

typedef struct {           /* a task: span L and the first `split` inner marks in placement order */
    uint8_t L, len;
    uint8_t m[MAXN];
} task_t;

static params_t P;
static task_t *tasks;
static size_t ntasks, tcap;
static uint8_t *tdone;
static atomic_size_t tnext;
static atomic_int Kglob;                    /* current budget (decreases with -d) */
static atomic_uint_fast64_t g_calls, g_nodes, g_sols, g_tasks_done;
static uint64_t solsR[MAXM + 1];            /* solutions by R (under log lock) */
static pthread_mutex_t loglock = PTHREAD_MUTEX_INITIALIZER;
static FILE *logfp;
static int minR_found = 1 << 30;

/* ------------------------------------------------------------------------- */
/* Search core                                                               */
/* ------------------------------------------------------------------------- */

typedef struct {
    int n, M, L, K, Kp;    /* K = budget on R, Kp = K - (M - L) = budget on holes in 1..L */
    bs_t mask1L;
    uint64_t calls, nodes, nsol;
    int lm[MAXN], rm[MAXN], nl, nr;   /* left marks (increasing), right marks (decreasing) */
    size_t task;
    char *sbuf;            /* this task's "S" log lines, written together with its "T" line */
    size_t slen, scap;
} ctx_t;

static void set_budget(ctx_t *X, int K)
{
    X->K = K;
    X->Kp = K - (X->M - X->L);
}

/* sum of the k smallest values in histogram H (k positions needed) */
static inline int ksmall(const int *H, int k)
{
    int s = 0;
    for (int v = 0; v < NB && k > 0; v++) {
        int t = H[v] < k ? H[v] : k;
        s += t * v;
        k -= t;
    }
    return k > 0 ? (1 << 20) : s;
}

static void report_solution(ctx_t *X, const int *a, int k, int R)
{
    char line[512];
    int len = snprintf(line, sizeof line, "S %zu %d %d", X->task, R, X->L);
    for (int i = 0; i < k; i++) len += snprintf(line + len, sizeof line - len, " %d", a[i]);
    len += snprintf(line + len, sizeof line - len, "\n");
    if (X->slen + len + 1 > X->scap) {
        X->scap = 2 * (X->scap + len + 1);
        X->sbuf = realloc(X->sbuf, X->scap);
        if (!X->sbuf) { perror("realloc"); exit(1); }
    }
    memcpy(X->sbuf + X->slen, line, len + 1);
    X->slen += len;
    pthread_mutex_lock(&loglock);
    if (R <= MAXM) solsR[R]++;
    if (R < minR_found) minR_found = R;
    if (!P.quiet) {
        printf("R=%d D=%d L=%d:", R, X->M - R, X->L);
        for (int i = 0; i < k; i++) printf(" %d", a[i]);
        printf("\n");
        fflush(stdout);
    }
    if (P.dynamic) {
        int cur = atomic_load(&Kglob);
        while (R < cur && !atomic_compare_exchange_weak(&Kglob, &cur, R)) { }
    }
    pthread_mutex_unlock(&loglock);
}

/* all n marks placed with R collisions (R <= K); count it if it is the canonical
   orientation (gap sequence <= its reverse; only ties p1 = L - p(n-2) reach here twice) */
static void leaf(ctx_t *X, int R)
{
    int a[MAXN], k = 0;
    for (int i = 0; i < X->nl; i++) a[k++] = X->lm[i];
    for (int i = X->nr - 1; i >= 0; i--) a[k++] = X->rm[i];
    int cmp = 0;
    for (int i = 0; i < k - 1 && !cmp; i++) {
        int g1 = a[i + 1] - a[i], g2 = a[k - 1 - i] - a[k - 2 - i];
        cmp = (g1 > g2) - (g1 < g2);
    }
    if (cmp > 0) return;
    X->nsol++;
    atomic_fetch_add(&g_sols, 1);
    report_solution(X, a, k, R);
    if (P.dynamic && R < X->K) set_budget(X, R);
}

/*
 * Node: placed marks given by LR (left, reversed) and RM (right), difference set
 * cov, c collisions so far, r >= 1 marks still to place in the open gap (a, b).
 */
static void rec(ctx_t *X, bs_t cov, bs_t LR, bs_t RM, int a, int b, int c, int r)
{
    X->calls++;
    const int L = X->L;
    int col[MAXM + 1];
    int H[NB];
    memset(H, 0, sizeof H);

    /* Bound 3.  col(y) = collisions a mark at y would make with the placed marks now:
       the left differences y-s are distinct, so are the right ones s-y; a value in
       both is one collision (y is a midpoint), and each copy of a value already in
       cov is one more.  Later marks only add pairs, so the r future marks make at
       least the sum of their col(y), which is >= the sum of the r smallest. */
    for (int y = a + 1; y < b; y++) {
        bs_t dl = bs_shr(LR, TOPB - y), dr = bs_shr(RM, y);
        int cc = bs_pc(bs_and(dl, dr)) + bs_pc(bs_and(bs_or(dl, dr), cov));
        col[y] = cc;
        H[HB(cc)]++;
    }
    if (c + ksmall(H, r) > X->K) return;

    if (a <= L - b) {
        /* left step: x = smallest remaining mark; the other r-1 lie in (x, b) */
        for (int x = a + 1; x <= b - r; x++) {
            H[HB(col[x])]--;                         /* H now covers (x, b) */
            /* x and every later mark create only differences <= max(b-1, L-x) (y - s <= y <= b-1,
               s - y <= L - y <= L - x), so uncovered values above that are holes for good; the
               range only grows with x, so this ends the loop */
            int hi = (b - 1 > L - x) ? b - 1 : L - x;
            if (bs_pc(bs_andn(range(hi + 1, L), cov)) > X->Kp) break;
            int rest = ksmall(H, r - 1);             /* nondecreasing in x */
            if (c + rest > X->K) break;
            X->nodes++;
            int nc = c + col[x];
            if (nc + rest > X->K) continue;
            bs_t dl = bs_shr(LR, TOPB - x), dr = bs_shr(RM, x);
            bs_t cov2 = bs_or(cov, bs_or(dl, dr));
            X->lm[X->nl++] = x;
            if (r == 1) {
                leaf(X, nc);
            } else {
                /* Bound 2 for the child: gap (x, b) */
                bs_t LR2 = bs_or(LR, bit(TOPB - x));
                int g = b - x - 1;
                bs_t off = bs_or(bs_shr(LR2, TOPB - x), bs_shr(RM, b));
                bs_t reach = bs_shl(dilate(off, g), 1);
                if (bs_pc(bs_andn(bs_andn(X->mask1L, cov2), reach)) <= X->Kp)
                    rec(X, cov2, LR2, RM, x, b, nc, r - 1);
            }
            X->nl--;
        }
    } else {
        /* right step: x = largest remaining mark; the other r-1 lie in (a, x) */
        int xmax = b - 1;
        if (b == L && xmax > L - a) xmax = L - a;   /* reflection: p1 <= L - p(n-2) */
        for (int y = xmax + 1; y < b; y++) H[HB(col[y])]--;
        for (int x = xmax; x >= a + r; x--) {
            H[HB(col[x])]--;                         /* H now covers (a, x) */
            /* new differences are <= max(x, L-a-1) for x and all later marks */
            int hi = (x > L - a - 1) ? x : L - a - 1;
            if (bs_pc(bs_andn(range(hi + 1, L), cov)) > X->Kp) break;
            int rest = ksmall(H, r - 1);
            if (c + rest > X->K) break;
            X->nodes++;
            int nc = c + col[x];
            if (nc + rest > X->K) continue;
            bs_t dl = bs_shr(LR, TOPB - x), dr = bs_shr(RM, x);
            bs_t cov2 = bs_or(cov, bs_or(dl, dr));
            X->rm[X->nr++] = x;
            if (r == 1) {
                leaf(X, nc);
            } else {
                bs_t RM2 = bs_or(RM, bit(x));
                int g = x - a - 1;
                bs_t off = bs_or(bs_shr(LR, TOPB - a), bs_shr(RM2, x));
                bs_t reach = bs_shl(dilate(off, g), 1);
                if (bs_pc(bs_andn(bs_andn(X->mask1L, cov2), reach)) <= X->Kp)
                    rec(X, cov2, LR, RM2, a, x, nc, r - 1);
            }
            X->nr--;
        }
    }
}

/* ------------------------------------------------------------------------- */
/* Tasks                                                                      */
/* ------------------------------------------------------------------------- */

static void add_task(int L, const int *path, int len)
{
    if (ntasks == tcap) {
        tcap = tcap ? 2 * tcap : 4096;
        tasks = realloc(tasks, tcap * sizeof *tasks);
        if (!tasks) { perror("realloc"); exit(1); }
    }
    task_t *t = &tasks[ntasks++];
    t->L = (uint8_t)L;
    t->len = (uint8_t)len;
    for (int i = 0; i < len; i++) t->m[i] = (uint8_t)path[i];
}

/* Task generation: the same tree as rec(), cut at depth `split`, with only the cheap
   bounds 1 and 2 (fixed, so the task list stays the same when the search improves). */
static void gen(int n, int M, int K, int L, int split, bs_t cov, bs_t LR, bs_t RM,
                int a, int b, int c, int r, int *path, int depth)
{
    if (depth == split) { add_task(L, path, depth); return; }
    int Kp = K - (M - L);
    bs_t mask1L = range(1, L);
    int left = (a <= L - b);
    int lo, hi, step;
    if (left) { lo = a + 1; hi = b - r; step = 1; }
    else {
        hi = b - 1;
        if (b == L && hi > L - a) hi = L - a;
        lo = a + r;
        step = -1;
    }
    for (int i = 0; i <= hi - lo; i++) {
        int x = (step > 0) ? lo + i : hi - i;
        int top = left ? ((b - 1 > L - x) ? b - 1 : L - x) : ((x > L - a - 1) ? x : L - a - 1);
        if (bs_pc(bs_andn(range(top + 1, L), cov)) > Kp) break;
        bs_t dl = bs_shr(LR, TOPB - x), dr = bs_shr(RM, x);
        int nc = c + bs_pc(bs_and(dl, dr)) + bs_pc(bs_and(bs_or(dl, dr), cov));
        if (nc > K) continue;
        bs_t cov2 = bs_or(cov, bs_or(dl, dr));
        bs_t LR2 = left ? bs_or(LR, bit(TOPB - x)) : LR, RM2 = left ? RM : bs_or(RM, bit(x));
        int a2 = left ? x : a, b2 = left ? b : x;
        int g = b2 - a2 - 1;
        bs_t off = bs_or(bs_shr(LR2, TOPB - a2), bs_shr(RM2, b2));
        if (bs_pc(bs_andn(bs_andn(mask1L, cov2), bs_shl(dilate(off, g), 1))) > Kp) continue;
        path[depth] = x;
        gen(n, M, K, L, split, cov2, LR2, RM2, a2, b2, nc, r - 1, path, depth + 1);
    }
}

static uint64_t tasks_hash(void)
{
    uint64_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < ntasks; i++) {
        h = (h ^ tasks[i].L) * 1099511628211ULL;
        for (int j = 0; j < tasks[i].len; j++) h = (h ^ tasks[i].m[j]) * 1099511628211ULL;
        h = (h ^ 0xff) * 1099511628211ULL;
    }
    return h;
}

static void make_tasks(int n, int K, int split)
{
    int M = n * (n - 1) / 2;
    ntasks = 0;
    int path[MAXN];
    for (int L = M - K; L <= M; L++) {
        if (L < n - 1) continue;
        gen(n, M, K, L, split, bit(L), bit(TOPB), bit(L), 0, L, 0, n - 2, path, 0);
    }
}

/* rebuild the node of task t and search it */
static void run_task(ctx_t *X, size_t idx)
{
    const task_t *t = &tasks[idx];
    int n = P.n, M = P.M, L = t->L;
    X->L = L;
    X->mask1L = range(1, L);
    set_budget(X, atomic_load(&Kglob));
    X->task = idx;
    X->nl = X->nr = 0;
    X->lm[X->nl++] = 0;
    X->rm[X->nr++] = L;
    bs_t cov = bit(L), LR = bit(TOPB), RM = bit(L);
    int a = 0, b = L, c = 0, r = n - 2;
    (void)M;
    for (int i = 0; i < t->len; i++) {
        int x = t->m[i];
        bs_t dl = bs_shr(LR, TOPB - x), dr = bs_shr(RM, x);
        c += bs_pc(bs_and(dl, dr)) + bs_pc(bs_and(bs_or(dl, dr), cov));
        cov = bs_or(cov, bs_or(dl, dr));
        if (a <= L - b) { LR = bs_or(LR, bit(TOPB - x)); a = x; X->lm[X->nl++] = x; }
        else { RM = bs_or(RM, bit(x)); b = x; X->rm[X->nr++] = x; }
        r--;
    }
    if (c > X->K) return;   /* possible after -d lowered K */
    if (r == 0) { leaf(X, c); return; }
    int g = b - a - 1;
    bs_t off = bs_or(bs_shr(LR, TOPB - a), bs_shr(RM, b));
    if (bs_pc(bs_andn(bs_andn(X->mask1L, cov), bs_shl(dilate(off, g), 1))) > X->Kp) return;
    rec(X, cov, LR, RM, a, b, c, r);
}

/* ------------------------------------------------------------------------- */
/* Log / checkpoint                                                           */
/* ------------------------------------------------------------------------- */

static char header[256];

static void make_header(uint64_t h)
{
    snprintf(header, sizeof header, "# a399997 v1 n=%d K=%d split=%d tasks=%zu hash=%016" PRIx64,
             P.n, P.K0, P.split, ntasks, h);
}

/*
 * Log format: a header line, then one block per finished task: its "S idx R L marks"
 * solution lines followed by "T idx calls nodes nsol".  A block is written under one
 * lock and flushed, so only the end of the file can hold a partial block (after a
 * crash); S lines count only when the T line of the same task follows them.
 */
typedef struct {
    uint8_t *done;
    size_t total;
    uint64_t calls, nodes, ntask, nsol;
    uint64_t sR[MAXM + 1];
    int minR;
} logsum_t;

static int parse_log(const char *name, const char *expect, logsum_t *S, int print_sols, char *hdr_out, size_t hdr_len)
{
    FILE *f = fopen(name, "r");
    if (!f) return 0;
    char line[4096];
    if (!fgets(line, sizeof line, f)) { fclose(f); return 0; }
    line[strcspn(line, "\n")] = 0;
    if (hdr_out) { strncpy(hdr_out, line, hdr_len - 1); hdr_out[hdr_len - 1] = 0; }
    if (expect && strcmp(line, expect) != 0) {
        fprintf(stderr, "log %s belongs to a different run:\n  %s\n  expected %s\n", name, line, expect);
        exit(1);
    }
    if (!S->done) {
        char *p = strstr(line, "tasks=");
        if (!p) { fprintf(stderr, "bad header in %s\n", name); exit(1); }
        S->total = strtoull(p + 6, NULL, 10);
        S->done = calloc(S->total ? S->total : 1, 1);
    }
    /* pending S lines of the current block */
    char **pend = NULL;
    size_t np = 0, cp = 0;
    while (fgets(line, sizeof line, f)) {
        size_t idx;
        if (line[0] == 'S' && sscanf(line + 1, "%zu", &idx) == 1) {
            if (np == cp) { cp = cp ? 2 * cp : 16; pend = realloc(pend, cp * sizeof *pend); }
            pend[np++] = strdup(line);
            continue;
        }
        uint64_t c, nd, ns;
        if (line[0] == 'T' && sscanf(line + 1, "%zu %" SCNu64 " %" SCNu64 " %" SCNu64, &idx, &c, &nd, &ns) == 4 &&
            idx < S->total && !S->done[idx]) {
            S->done[idx] = 1;
            S->calls += c;
            S->nodes += nd;
            S->ntask++;
            for (size_t i = 0; i < np; i++) {
                size_t sidx;
                int R, L;
                if (sscanf(pend[i] + 1, "%zu %d %d", &sidx, &R, &L) == 3 && sidx == idx && R >= 0 && R <= MAXM) {
                    S->sR[R]++;
                    S->nsol++;
                    if (R < S->minR) S->minR = R;
                    if (print_sols) printf("%s", pend[i] + 2);
                }
            }
        }
        for (size_t i = 0; i < np; i++) free(pend[i]);
        np = 0;
    }
    for (size_t i = 0; i < np; i++) free(pend[i]);
    free(pend);
    fclose(f);
    return 1;
}

/* read an existing log of this run into the run state; returns 1 if there was one */
static int load_log(const char *name, int verbose)
{
    logsum_t S;
    memset(&S, 0, sizeof S);
    S.minR = 1 << 30;
    S.done = tdone;
    S.total = ntasks;
    if (!parse_log(name, header, &S, 0, NULL, 0)) return 0;
    atomic_fetch_add(&g_calls, S.calls);
    atomic_fetch_add(&g_nodes, S.nodes);
    atomic_fetch_add(&g_tasks_done, S.ntask);
    atomic_fetch_add(&g_sols, S.nsol);
    for (int R = 0; R <= MAXM; R++) solsR[R] += S.sR[R];
    if (S.minR < minR_found) minR_found = S.minR;
    if (verbose) fprintf(stderr, "resuming from %s: %" PRIu64 " of %zu tasks already done, %" PRIu64 " solutions\n",
                         name, S.ntask, ntasks, S.nsol);
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Workers                                                                    */
/* ------------------------------------------------------------------------- */

static void *worker(void *arg)
{
    (void)arg;
    ctx_t X;
    memset(&X, 0, sizeof X);
    X.n = P.n;
    X.M = P.M;
    for (;;) {
        /* largest spans (the heaviest tasks) first, so the run does not end on a few big tasks */
        size_t k = atomic_fetch_add(&tnext, 1);
        if (k >= ntasks) break;
        size_t idx = ntasks - 1 - k;
        int res = (int)(idx % (size_t)P.pm);
        if (tdone[idx] || res < P.pi || res > P.pj) continue;
        X.calls = X.nodes = X.nsol = 0;
        X.slen = 0;
        run_task(&X, idx);
        atomic_fetch_add(&g_calls, X.calls);
        atomic_fetch_add(&g_nodes, X.nodes);
        atomic_fetch_add(&g_tasks_done, 1);
        pthread_mutex_lock(&loglock);
        tdone[idx] = 1;
        if (logfp) {
            if (X.slen) fputs(X.sbuf, logfp);
            fprintf(logfp, "T %zu %" PRIu64 " %" PRIu64 " %" PRIu64 "\n", idx, X.calls, X.nodes, X.nsol);
            fflush(logfp);
        }
        pthread_mutex_unlock(&loglock);
        X.slen = 0;
        if (X.sbuf) X.sbuf[0] = 0;
    }
    free(X.sbuf);
    return NULL;
}

static atomic_int workers_running;

static void *worker_wrap(void *arg)
{
    worker(arg);
    atomic_fetch_sub(&workers_running, 1);
    return NULL;
}

/* run the whole search with the current P; returns min R found (or 1<<30) */
static int run_search(int status)
{
    P.M = P.n * (P.n - 1) / 2;
    if (P.M > MAXM) { fprintf(stderr, "n = %d needs M = %d > %d: use the 192-bit build (make a399997_w3)\n", P.n, P.M, MAXM); exit(1); }
    if (P.split > P.n - 3) P.split = P.n - 3 > 0 ? P.n - 3 : 0;
    double t0 = now();
    make_tasks(P.n, P.K0, P.split);
    uint64_t h = tasks_hash();
    make_header(h);
    free(tdone);
    tdone = calloc(ntasks ? ntasks : 1, 1);
    memset(solsR, 0, sizeof solsR);
    minR_found = 1 << 30;
    atomic_store(&g_calls, 0);
    atomic_store(&g_nodes, 0);
    atomic_store(&g_sols, 0);
    atomic_store(&g_tasks_done, 0);
    atomic_store(&tnext, 0);
    atomic_store(&Kglob, P.K0);
    size_t mine = 0;
    for (size_t i = 0; i < ntasks; i++) {
        int res = (int)(i % (size_t)P.pm);
        if (res >= P.pi && res <= P.pj) mine++;
    }
    if (status)
        fprintf(stderr, "n=%d M=%d K=%d: %zu tasks at split %d (%zu in partition %d-%d/%d), %.2fs to generate\n",
                P.n, P.M, P.K0, ntasks, P.split, mine, P.pi, P.pj, P.pm, now() - t0);
    logfp = NULL;
    if (P.logname) {
        load_log(P.logname, status);
        if (P.dynamic && minR_found < P.K0) atomic_store(&Kglob, minR_found);
        FILE *chk = fopen(P.logname, "r");
        int exists = chk != NULL;
        if (chk) fclose(chk);
        if (exists) {   /* a crash may have left a partial last line */
            FILE *g = fopen(P.logname, "r");
            int last = '\n';
            if (g && fseek(g, -1, SEEK_END) == 0) last = fgetc(g);
            if (g) fclose(g);
            logfp = fopen(P.logname, "a");
            if (logfp && last != '\n') fputc('\n', logfp);
        } else {
            logfp = fopen(P.logname, "a");
        }
        if (!logfp) { perror(P.logname); exit(1); }
        if (!exists) { fprintf(logfp, "%s\n", header); fflush(logfp); }
    }
    uint64_t nodes0 = atomic_load(&g_nodes);
    int T = P.threads;
    pthread_t *th = malloc(T * sizeof *th);
    atomic_store(&workers_running, T);
    for (int i = 0; i < T; i++) pthread_create(&th[i], NULL, worker_wrap, NULL);
    double ts = now(), last = 0;
    while (atomic_load(&workers_running) > 0) {
        usleep(status ? 200000 : 2000);
        double el = now() - ts;
        if (status && el - last >= (isatty(2) ? 1.0 : 60.0)) {
            last = el;
            uint64_t d = atomic_load(&g_tasks_done), nd = atomic_load(&g_nodes) - nodes0;
            fprintf(stderr, "%s%" PRIu64 "/%zu tasks  %.3g nodes  %.3g nodes/s  %" PRIu64 " sols  K=%d  %.0fs%s",
                    isatty(2) ? "\r" : "", d, mine, (double)atomic_load(&g_nodes),
                    nd / el, (uint64_t)atomic_load(&g_sols), atomic_load(&Kglob), el, isatty(2) ? "   " : "\n");
        }
    }
    for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
    free(th);
    if (status && isatty(2)) fprintf(stderr, "\n");
    if (logfp) { fclose(logfp); logfp = NULL; }
    if (status)
        fprintf(stderr, "done: %.4g calls, %.4g nodes, %.1fs\n", (double)atomic_load(&g_calls),
                (double)atomic_load(&g_nodes), now() - ts);
    return minR_found;
}

static void print_table(int K)
{
    int M = P.M;
    printf("n=%d M=%d, all rulers with R <= %d (up to reflection and translation):\n", P.n, M, K);
    int any = 0;
    for (int R = 0; R <= K && R <= MAXM; R++)
        if (solsR[R]) { printf("  R=%d (D=%d): %" PRIu64 "\n", R, M - R, solsR[R]); any = 1; }
    if (any) {
        int R0 = 0;
        while (!solsR[R0]) R0++;
        printf("a(%d) = %d  (R = %d, %" PRIu64 " optimal rulers)\n", P.n, M - R0, R0, solsR[R0]);
    } else {
        printf("none: a(%d) <= %d\n", P.n, M - K - 1);
    }
}

/* ------------------------------------------------------------------------- */
/* Independent checks                                                         */
/* ------------------------------------------------------------------------- */

/* plain left-to-right enumeration with the counting bound only */
static int B_n, B_M, B_K, B_pos[64], B_cnt[512];
static uint64_t B_sols[512];
static void brute_rec(int d, int have)
{
    if (d == B_n) {
        int R = B_M - have;
        if (R > B_K) return;
        int k = B_n, cmp = 0;
        for (int i = 0; i < k - 1 && !cmp; i++) {
            int g1 = B_pos[i + 1] - B_pos[i], g2 = B_pos[k - 1 - i] - B_pos[k - 2 - i];
            cmp = (g1 > g2) - (g1 < g2);
        }
        if (cmp <= 0) B_sols[R]++;
        return;
    }
    int rem = (B_n - d) * (B_n - d - 1) / 2 + d * (B_n - d);
    if (have + rem < B_M - B_K) return;
    for (int v = B_pos[d - 1] + 1; v <= B_M - (B_n - 1 - d); v++) {
        int h = have;
        for (int i = 0; i < d; i++) if (B_cnt[v - B_pos[i]]++ == 0) h++;
        B_pos[d] = v;
        brute_rec(d + 1, h);
        for (int i = 0; i < d; i++) B_cnt[v - B_pos[i]]--;
    }
}

static void brute(int n, int K, uint64_t *out)
{
    B_n = n; B_M = n * (n - 1) / 2; B_K = K;
    memset(B_cnt, 0, sizeof B_cnt);
    memset(B_sols, 0, sizeof B_sols);
    B_pos[0] = 0;
    brute_rec(1, 0);
    memcpy(out, B_sols, sizeof B_sols);
}

static int rescore(const int *a, int n, int verbose)
{
    static int cnt[8192];
    int mx = 0;
    for (int i = 0; i < n; i++) if (a[i] > mx) mx = a[i];
    memset(cnt, 0, sizeof(int) * (mx + 1));
    int D = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            if (a[j] > a[i] && cnt[a[j] - a[i]]++ == 0) D++;
    if (verbose) {
        int M = n * (n - 1) / 2, mn = a[0];
        for (int i = 0; i < n; i++) if (a[i] < mn) mn = a[i];
        printf("n=%d M=%d span=%d D=%d R=%d%s\nholes in 1..%d:", n, M, mx - mn, D, M - D,
               (mx - mn > M) ? "  (span exceeds M!)" : "", M);
        for (int v = 1; v <= M; v++) if (v > mx || !cnt[v]) printf(" %d", v);
        printf("\n");
    }
    return D;
}

/* ------------------------------------------------------------------------- */
/* Simulated annealing lower bound                                            */
/* ------------------------------------------------------------------------- */

typedef struct { int n, M; double secs; uint64_t seed; int best; int bestset[256]; } lbarg_t;
static pthread_mutex_t lblock = PTHREAD_MUTEX_INITIALIZER;
static int lb_best = 0, lb_bestset[256];

static uint64_t rng_next(uint64_t *s)
{
    uint64_t x = (*s += 0x9E3779B97F4A7C15ULL);
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

static void *lb_worker(void *arg)
{
    lbarg_t *A = arg;
    int n = A->n, M = A->M;
    uint64_t s = A->seed;
    int *cnt = calloc(M + 1, sizeof *cnt);
    uint8_t *in = calloc(M + 1, 1);
    int set[256];
    double t0 = now();
    while (now() - t0 < A->secs) {
        /* random start */
        memset(cnt, 0, (M + 1) * sizeof *cnt);
        memset(in, 0, M + 1);
        int k = 0;
        while (k < n) { int y = rng_next(&s) % (M + 1); if (!in[y]) { in[y] = 1; set[k++] = y; } }
        int D = 0;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) { int v = abs(set[i] - set[j]); if (cnt[v]++ == 0) D++; }
        double T = 2.0;
        long iters = 4000000;
        int best = D;
        for (long it = 0; it < iters; it++) {
            T = 2.0 * (1.0 - (double)it / iters) + 0.05;
            int i = rng_next(&s) % n;
            int y = rng_next(&s) % (M + 1);
            if (in[y]) continue;
            int x = set[i], d = 0;
            for (int j = 0; j < n; j++) if (j != i) { int v = abs(x - set[j]); if (--cnt[v] == 0) d--; }
            for (int j = 0; j < n; j++) if (j != i) { int v = abs(y - set[j]); if (cnt[v]++ == 0) d++; }
            double u = (rng_next(&s) >> 11) * (1.0 / 9007199254740992.0);
            if (d >= 0 || u < exp(d / T)) {
                set[i] = y; in[x] = 0; in[y] = 1; D += d;
                if (D > best) best = D;
                if (D > lb_best) {
                    pthread_mutex_lock(&lblock);
                    if (D > lb_best) {
                        lb_best = D;
                        memcpy(lb_bestset, set, n * sizeof(int));
                        fprintf(stderr, "  D=%d (R=%d) at %.1fs\n", D, M - D, now() - t0);
                    }
                    pthread_mutex_unlock(&lblock);
                }
            } else {
                for (int j = 0; j < n; j++) if (j != i) { int v = abs(y - set[j]); --cnt[v]; }
                for (int j = 0; j < n; j++) if (j != i) { int v = abs(x - set[j]); ++cnt[v]; }
            }
        }
    }
    free(cnt);
    free(in);
    return NULL;
}

static int cmpint(const void *a, const void *b) { return *(const int *)a - *(const int *)b; }

/* ------------------------------------------------------------------------- */
/* Commands                                                                   */
/* ------------------------------------------------------------------------- */

static int ncpu(void)
{
    long c = sysconf(_SC_NPROCESSORS_ONLN);
    return c > 0 ? (int)c : 1;
}

static void usage(void)
{
    fprintf(stderr,
            "usage: a399997 search N K [-t T] [-s SPLIT] [-p i[-j]/m] [-o LOG] [-d] [-q]\n"
            "       a399997 summary LOG [LOG ...]\n"
            "       a399997 lb N [-t T] [-S SECONDS] [-r SEED]\n"
            "       a399997 brute N K\n"
            "       a399997 rescore m0 m1 ...\n"
            "       a399997 selftest [NMAX]\n");
    exit(2);
}

static int cmd_selftest(int nmax)
{
    int ok = 1;
    P.threads = ncpu();
    P.quiet = 1;
    P.pi = P.pj = 0; P.pm = 1;
    P.logname = NULL;
    P.dynamic = 0;
    /* brute force vs search for small n, all R <= R_opt + 1 */
    for (int n = 4; n <= 9; n++) {
        int M = n * (n - 1) / 2, R0 = M - KNOWN_A[n];
        uint64_t bs[512];
        brute(n, R0 + 1, bs);
        P.n = n; P.K0 = R0 + 1; P.split = 2;
        run_search(0);
        int same = 1;
        for (int R = 0; R <= R0 + 1; R++) if (bs[R] != solsR[R]) same = 0;
        printf("n=%2d  brute vs search, R <= %d: %s\n", n, R0 + 1, same ? "agree" : "DISAGREE");
        if (!same) ok = 0;
    }
    for (int n = 3; n <= nmax && n <= 14; n++) {
        int M = n * (n - 1) / 2, R0 = M - KNOWN_A[n];
        double t0 = now();
        P.n = n; P.K0 = R0; P.split = 4;
        run_search(0);
        uint64_t cnt = solsR[R0];
        int below = 0;
        for (int R = 0; R < R0; R++) if (solsR[R]) below = 1;
        int good = !below && cnt == (uint64_t)KNOWN_CNT[n];
        printf("n=%2d  a(n)=%2d  optimal rulers %4" PRIu64 " (expected %d), none better: %s  [%.1fs] %s\n",
               n, M - R0, cnt, KNOWN_CNT[n], below ? "NO" : "yes", now() - t0, good ? "ok" : "FAIL");
        if (!good) ok = 0;
    }
    printf("%s\n", ok ? "selftest passed" : "SELFTEST FAILED");
    return ok ? 0 : 1;
}

static int cmd_summary(int argc, char **argv)
{
    logsum_t S;
    memset(&S, 0, sizeof S);
    S.minR = 1 << 30;
    char hdr0[256] = "", hdr[256];
    for (int i = 0; i < argc; i++) {
        if (!parse_log(argv[i], hdr0[0] ? hdr0 : NULL, &S, 1, hdr, sizeof hdr)) {
            fprintf(stderr, "cannot read %s\n", argv[i]);
            return 1;
        }
        if (!hdr0[0]) snprintf(hdr0, sizeof hdr0, "%s", hdr);
    }
    int n = 0, K = 0;
    char *p = strstr(hdr0, "n=");
    if (p) n = atoi(p + 2);
    p = strstr(hdr0, "K=");
    if (p) K = atoi(p + 2);
    int M = n * (n - 1) / 2;
    printf("%s\n%" PRIu64 " of %zu tasks done, %.4g calls, %.4g nodes\n", hdr0, S.ntask, S.total,
           (double)S.calls, (double)S.nodes);
    for (int R = 0; R <= MAXM; R++)
        if (S.sR[R]) printf("  R=%d (D=%d): %" PRIu64 " rulers\n", R, M - R, S.sR[R]);
    if (S.ntask < S.total) printf("INCOMPLETE: %zu tasks missing\n", S.total - (size_t)S.ntask);
    else if (S.nsol) printf("a(%d) = %d\n", n, M - S.minR);
    else printf("complete, no ruler with R <= %d: a(%d) <= %d\n", K, n, M - K - 1);
    free(S.done);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) usage();
    const char *cmd = argv[1];
    P.threads = ncpu();
    P.pm = 1;
    P.split = 4;
    if (!strcmp(cmd, "search")) {
        if (argc < 4) usage();
        P.n = atoi(argv[2]);
        P.K0 = atoi(argv[3]);
        static char defname[64];
        snprintf(defname, sizeof defname, "a399997_%d_%d.log", P.n, P.K0);
        P.logname = defname;
        for (int i = 4; i < argc; i++) {
            if (!strcmp(argv[i], "-t") && i + 1 < argc) P.threads = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-s") && i + 1 < argc) P.split = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-p") && i + 1 < argc) {
                const char *spec = argv[++i];
                if (sscanf(spec, "%d-%d/%d", &P.pi, &P.pj, &P.pm) != 3) {
                    if (sscanf(spec, "%d/%d", &P.pi, &P.pm) != 2) usage();
                    P.pj = P.pi;
                }
                if (P.pm < 1 || P.pi < 0 || P.pj < P.pi || P.pj >= P.pm) usage();
            } else if (!strcmp(argv[i], "-o") && i + 1 < argc) P.logname = argv[++i];
            else if (!strcmp(argv[i], "-d")) P.dynamic = 1;
            else if (!strcmp(argv[i], "-q")) P.quiet = 1;
            else usage();
        }
        if (P.n < 3 || P.n > MAXN || P.K0 < 0) usage();
        run_search(1);
        print_table(atomic_load(&Kglob));
        if (P.pm > 1) printf("(partition %d-%d/%d only: combine the logs with `a399997 summary`)\n", P.pi, P.pj, P.pm);
        return 0;
    }
    if (!strcmp(cmd, "summary")) {
        if (argc < 3) usage();
        return cmd_summary(argc - 2, argv + 2);
    }
    if (!strcmp(cmd, "selftest")) {
        int nmax = argc > 2 ? atoi(argv[2]) : 12;
        return cmd_selftest(nmax);
    }
    if (!strcmp(cmd, "brute")) {
        if (argc < 4) usage();
        int n = atoi(argv[2]), K = atoi(argv[3]);
        if (n < 3 || n > 12) usage();
        uint64_t bs[512];
        double t0 = now();
        brute(n, K, bs);
        int M = n * (n - 1) / 2;
        for (int R = 0; R <= K; R++) if (bs[R]) printf("  R=%d (D=%d): %" PRIu64 "\n", R, M - R, bs[R]);
        printf("brute n=%d K=%d: %.1fs\n", n, K, now() - t0);
        return 0;
    }
    if (!strcmp(cmd, "rescore")) {
        int a[256], n = 0;
        for (int i = 2; i < argc && n < 256; i++) a[n++] = atoi(argv[i]);
        if (n < 2) usage();
        qsort(a, n, sizeof *a, cmpint);
        rescore(a, n, 1);
        return 0;
    }
    if (!strcmp(cmd, "lb")) {
        if (argc < 3) usage();
        int n = atoi(argv[2]);
        double secs = 30;
        uint64_t seed = 12345;
        for (int i = 3; i < argc; i++) {
            if (!strcmp(argv[i], "-t") && i + 1 < argc) P.threads = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-S") && i + 1 < argc) secs = atof(argv[++i]);
            else if (!strcmp(argv[i], "-r") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
            else usage();
        }
        int M = n * (n - 1) / 2;
        if (n < 3 || n > 256 || M > 4000) usage();
        int T = P.threads;
        pthread_t *th = malloc(T * sizeof *th);
        lbarg_t *args = calloc(T, sizeof *args);
        for (int i = 0; i < T; i++) {
            args[i].n = n; args[i].M = M; args[i].secs = secs; args[i].seed = seed * 1000003ULL + i;
            pthread_create(&th[i], NULL, lb_worker, &args[i]);
        }
        for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
        int a[256];
        memcpy(a, lb_bestset, n * sizeof(int));
        qsort(a, n, sizeof *a, cmpint);
        int mn = a[0];
        for (int i = 0; i < n; i++) a[i] -= mn;
        printf("a(%d) >= %d:", n, lb_best);
        for (int i = 0; i < n; i++) printf(" %d", a[i]);
        printf("\n");
        rescore(a, n, 1);
        return 0;
    }
    usage();
    return 2;
}
