// ppcheck128.c - independent check for pp, 128-bit and multithreaded: enumerate every set of S distinct
// primes whose E-th power sum is <= X, sort the sums and report every value that occurs more than once,
// plus the full multiplicity histogram over [0, X] (comparable with pp's .sum for the range [0, X+1)).
// The range [0, X] is split into K equal value slices (a value lies in exactly one slice), handed out to
// T threads.  Each slice reruns a plain recursion that picks the primes largest first and prunes with the
// smallest and largest possible completion, so it touches little outside its own slice.  No A/B split,
// no windows: shares no code or method with pp.c.
// usage: ppcheck128 S E X [K] [T]        (X decimal, < 2^120)
// build: cc -O3 -pthread -o ppcheck128 ppcheck128.c
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
#define MAXP 4096
#define MAXM 64
static u128 W[MAXP], PS[MAXP + 1];                         // W[i] = p_i^E ascending, PS = prefix sums
static int np, S, E, K, T;
static u128 X;
static int next_slice, n_done;                              // progress (stderr only)
static double t_start;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
static u64 g_total, g_hist[MAXM + 1];
static u128 g_min[MAXM + 1];
typedef struct { u128 v; u64 m; } Dup;
static Dup *g_dup;
static size_t g_ndup, g_capdup;

static void put(u128 x) {
    char b[48]; int i = 47; b[i] = 0;
    if (!x) b[--i] = '0';
    while (x) { b[--i] = '0' + (int)(x % 10); x /= 10; }
    fputs(b + i, stdout);
}

static u128 parse(const char *s) {
    u128 x = 0;
    for (; *s; s++) {
        if (*s < '0' || *s > '9') { fprintf(stderr, "X must be a plain decimal integer\n"); exit(1); }
        x = 10 * x + (u128)(*s - '0');
    }
    return x;
}

typedef struct { u128 *v, *t; size_t n, cap; u128 lo, hi; u64 total; } Ctx;

// choose `left` more primes, all with index < top, current sum s
static void rec(Ctx *c, int left, int top, u128 s) {
    if (!left) {
        c->total++;
        if (s < c->lo || s > c->hi) return;               // cannot happen (exact at the last level)
        if (c->n == c->cap) {
            c->cap = c->cap ? 2 * c->cap : (size_t)1 << 20;
            c->v = realloc(c->v, c->cap * sizeof(u128));
            if (!c->v) { fprintf(stderr, "out of memory\n"); exit(1); }
        }
        c->v[c->n++] = s;
        return;
    }
    // candidate i (index of the largest remaining prime) needs i >= left-1 and i < top.
    // min completion: s + W[i] + PS[left-1]  (the left-1 smallest primes)
    // max completion: s + W[i] + PS[i] - PS[i-left+1]  (the left-1 primes just below p_i)
    // both increase with i: find the largest i with min completion <= hi, then walk down until max < lo
    int a = left - 1, b = top - 1;
    if (a > b) return;
    if (s + W[a] + PS[left - 1] > c->hi) return;
    while (a < b) {                                      // largest i in [a, b] with min completion <= hi
        int m = (a + b + 1) / 2;
        if (s + W[m] + PS[left - 1] <= c->hi) a = m; else b = m - 1;
    }
    for (int i = a; i >= left - 1; i--) {
        if (s + W[i] + PS[i] - PS[i - left + 1] < c->lo) break;
        rec(c, left - 1, i, s + W[i]);
    }
}

// LSD radix sort of a[0..n) (all in [base, base + 2^bits)), 16-bit digits, t = scratch; result in a
static void rsort(u128 *a, u128 *t, size_t n, u128 base, int bits) {
    size_t *cnt = malloc(65537 * sizeof(size_t));
    u128 *src = a, *dst = t;
    for (int sh = 0; sh < bits; sh += 16) {
        memset(cnt, 0, 65537 * sizeof(size_t));
        for (size_t i = 0; i < n; i++) cnt[(size_t)(((src[i] - base) >> sh) & 0xffff) + 1]++;
        for (int d = 0; d < 65536; d++) cnt[d + 1] += cnt[d];
        for (size_t i = 0; i < n; i++) dst[cnt[(size_t)(((src[i] - base) >> sh) & 0xffff)]++] = src[i];
        u128 *q = src; src = dst; dst = q;
    }
    if (src != a) memcpy(a, src, n * sizeof(u128));
    free(cnt);
}

static void *worker(void *arg) {
    (void)arg;
    Ctx c = {0};
    for (;;) {
        pthread_mutex_lock(&mu);
        int k = next_slice++;
        pthread_mutex_unlock(&mu);
        if (k >= K) break;
        c.lo = k ? X * (u128)k / (u128)K + 1 : 0;
        c.hi = X * (u128)(k + 1) / (u128)K;
        c.n = 0; c.total = 0;
        if (c.lo <= c.hi) rec(&c, S, np, 0);
        size_t n = c.n;
        if (n) {
            c.t = realloc(c.t, n * sizeof(u128));
            if (!c.t) { fprintf(stderr, "out of memory\n"); exit(1); }
            int bits = 0;
            for (u128 w = c.hi - c.lo; w; w >>= 1) bits++;
            rsort(c.v, c.t, n, c.lo, bits);
            for (size_t i = 1; i < n; i++)
                if (c.v[i] < c.v[i - 1]) { fprintf(stderr, "sort failed\n"); exit(1); }
        }
        u64 hist[MAXM + 1] = {0};
        u128 mn[MAXM + 1];
        int seen[MAXM + 1] = {0};
        Dup *d = NULL; size_t nd = 0, cd = 0;
        for (size_t i = 0; i < n;) {
            size_t e = i + 1;
            while (e < n && c.v[e] == c.v[i]) e++;
            u64 m = e - i;
            int mm = m > MAXM ? MAXM : (int)m;
            hist[mm]++;
            if (!seen[mm]) { seen[mm] = 1; mn[mm] = c.v[i]; }
            if (m > 1) {
                if (nd == cd) { cd = cd ? 2 * cd : 64; d = realloc(d, cd * sizeof(Dup)); }
                d[nd].v = c.v[i]; d[nd].m = m; nd++;
            }
            i = e;
        }
        pthread_mutex_lock(&mu);
        g_total += c.total;
        for (int m = 1; m <= MAXM; m++) {
            g_hist[m] += hist[m];
            if (seen[m] && (g_min[m] == 0 || mn[m] < g_min[m])) g_min[m] = mn[m];
        }
        if (g_ndup + nd > g_capdup) {
            while (g_ndup + nd > g_capdup) g_capdup = g_capdup ? 2 * g_capdup : 1024;
            g_dup = realloc(g_dup, g_capdup * sizeof(Dup));
        }
        if (nd) memcpy(g_dup + g_ndup, d, nd * sizeof(Dup));
        g_ndup += nd;
        n_done++;
        if (n_done % (K >= 64 ? K / 64 : 1) == 0 || n_done == K)
            fprintf(stderr, "  %d/%d slices  %.0fs  %llu sets  %zu repeated values\n", n_done, K, now() - t_start,
                    (unsigned long long)g_total, g_ndup);
        pthread_mutex_unlock(&mu);
        free(d);
    }
    free(c.v); free(c.t);
    return NULL;
}

static int cmpdup(const void *a, const void *b) {
    u128 x = ((const Dup *)a)->v, y = ((const Dup *)b)->v;
    return x < y ? -1 : x > y;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: ppcheck128 S E X [K] [T]\n"); return 1; }
    S = atoi(argv[1]); E = atoi(argv[2]); X = parse(argv[3]);
    K = argc > 4 ? atoi(argv[4]) : 64;
    T = argc > 5 ? atoi(argv[5]) : 8;
    if (S < 1 || E < 1 || K < 1 || T < 1 || (X >> 120)) { fprintf(stderr, "bad arguments\n"); return 1; }
    for (u64 p = 2;; p++) {
        int pr = 1;
        for (u64 q = 2; q * q <= p; q++) if (p % q == 0) { pr = 0; break; }
        if (!pr) continue;
        u128 w = 1;
        int big = 0;
        for (int k = 0; k < E; k++) { if (w > X / p) { big = 1; break; } w *= p; }
        if (big || w > X) break;
        if (np == MAXP) { fprintf(stderr, "too many primes\n"); return 1; }
        W[np++] = w;
    }
    for (int i = 0; i < np; i++) PS[i + 1] = PS[i] + W[i];
    pthread_t th[1024];
    if (T > 1024) T = 1024;
    t_start = now();
    for (int i = 0; i < T; i++) pthread_create(&th[i], NULL, worker, NULL);
    for (int i = 0; i < T; i++) pthread_join(th[i], NULL);
    qsort(g_dup, g_ndup, sizeof(Dup), cmpdup);
    for (size_t i = 0; i < g_ndup; i++) { put(g_dup[i].v); printf(" %llu\n", (unsigned long long)g_dup[i].m); }
    printf("# ppcheck128 S=%d E=%d X=", S, E); put(X);
    printf(": %d primes, %llu sets with sum <= X, %zu repeated values\n", np, (unsigned long long)g_total, g_ndup);
    printf("# m  count  smallest value <= X with exactly m representations\n");
    for (int m = 1; m <= MAXM; m++)
        if (g_hist[m]) { printf("# %d %llu ", m, (unsigned long long)g_hist[m]); put(g_min[m]); printf("\n"); }
    return 0;
}
