/*
 * ref.c — straightforward reference search for OEIS A401001, used to validate a401001.c.
 *
 * A401001: numbers k such that the sum of digits of k in base b is not prime for
 * every base b with 2 <= b <= floor(sqrt(k)).
 *
 * For every k in [START, END) this computes w(k) = least base b in [2, isqrt(k)]
 * with prime digit sum (w(k) = 0 means k is a term) by plain repeated division.
 * Prints the terms, then the TOPN numbers with the largest w(k) as "top w k".
 *
 * usage: ref START END [threads]
 */
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
#define TOPN 24
#define SVN (1u << 24)

static uint8_t *isp;
static u64 L, R;
static _Atomic u64 next_blk;
#define BLK 65536

typedef struct { u64 w, k; } Rec;
static Rec top[TOPN];
static int ntop;
static u64 *terms;
static int nterms;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;

static int isprime(u64 n) {
    if (n < SVN) return isp[n];
    if (n % 2 == 0) return 0;
    for (u64 d = 3; d * d <= n; d += 2)
        if (n % d == 0) return 0;
    return 1;
}

static u64 dsum(u64 k, u64 b) {
    u64 s = 0;
    while (k) { s += k % b; k /= b; }
    return s;
}

static u64 isqrt64(u64 n) {
    u64 r = (u64)sqrtl((long double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static u64 witness(u64 k) {
    u64 r = isqrt64(k);
    for (u64 b = 2; b <= r; b++)
        if (isprime(dsum(k, b))) return b;
    return 0;
}

static void add_top(Rec *t, int *n, u64 w, u64 k) {
    if (*n == TOPN && (w < t[TOPN - 1].w || (w == t[TOPN - 1].w && k > t[TOPN - 1].k))) return;
    int i = *n < TOPN ? (*n)++ : TOPN - 1;
    while (i > 0 && (t[i - 1].w < w || (t[i - 1].w == w && t[i - 1].k > k))) { t[i] = t[i - 1]; i--; }
    t[i].w = w; t[i].k = k;
}

static void *worker(void *arg) {
    (void)arg;
    Rec lt[TOPN]; int ln = 0;
    for (;;) {
        u64 bi = atomic_fetch_add(&next_blk, 1);
        u64 a = L + bi * BLK;
        if (a >= R) break;
        u64 e = a + BLK < R ? a + BLK : R;
        for (u64 k = a; k < e; k++) {
            u64 w = witness(k);
            if (w == 0) {
                pthread_mutex_lock(&mu);
                terms = realloc(terms, (nterms + 1) * sizeof *terms);
                terms[nterms++] = k;
                pthread_mutex_unlock(&mu);
            } else add_top(lt, &ln, w, k);
        }
    }
    pthread_mutex_lock(&mu);
    for (int i = 0; i < ln; i++) add_top(top, &ntop, lt[i].w, lt[i].k);
    pthread_mutex_unlock(&mu);
    return NULL;
}

static int cmpu64(const void *a, const void *b) {
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : x > y;
}

/* least base b >= 2 with prime digit sum, no upper limit (OEIS A355034); <= n-1 for n >= 3 */
static u64 a355034(u64 n) {
    u64 b = witness(n);
    if (b) return b;
    for (b = isqrt64(n) + 1; b < 2 || !isprime(dsum(n, b)); b++) {}
    return b;
}

/* ref -R N: records of A355034 for 2 <= n < N as "record n a(n)", sequentially */
static int records_a355034(u64 n) {
    u64 best = 0;
    for (u64 k = 2; k < n; k++) {
        u64 w = a355034(k);
        if (w > best) {
            best = w;
            printf("record %" PRIu64 " %" PRIu64 "\n", k, w);
            fflush(stdout);
        }
    }
    return 0;
}

/* ref -r N: print each record of w(k) (k > 1650, k < N) as "record k w", sequentially */
static int records(u64 n) {
    u64 best = 0;
    for (u64 k = 1651; k < n; k++) {
        u64 w = witness(k);
        if (w > best) {
            best = w;
            printf("record %" PRIu64 " %" PRIu64 "\n", k, w);
            fflush(stdout);
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "-r")) {
        isp = calloc(SVN, 1);
        for (u64 i = 2; i < SVN; i++) isp[i] = 1;
        for (u64 i = 2; i * i < SVN; i++)
            if (isp[i]) for (u64 j = i * i; j < SVN; j += i) isp[j] = 0;
        return records((u64)strtold(argv[2], 0));
    }
    if (argc == 3 && !strcmp(argv[1], "-R")) {
        isp = calloc(SVN, 1);
        for (u64 i = 2; i < SVN; i++) isp[i] = 1;
        for (u64 i = 2; i * i < SVN; i++)
            if (isp[i]) for (u64 j = i * i; j < SVN; j += i) isp[j] = 0;
        return records_a355034((u64)strtold(argv[2], 0));
    }
    if (argc < 3) { fprintf(stderr, "usage: ref START END [threads]  |  ref -r N  |  ref -R N\n"); return 1; }
    L = (u64)strtold(argv[1], 0);
    R = (u64)strtold(argv[2], 0);
    if (L < 1) L = 1;
    int nt = argc > 3 ? atoi(argv[3]) : 14;
    isp = calloc(SVN, 1);
    for (u64 i = 2; i < SVN; i++) isp[i] = 1;
    for (u64 i = 2; i * i < SVN; i++)
        if (isp[i]) for (u64 j = i * i; j < SVN; j += i) isp[j] = 0;
    pthread_t th[256];
    for (int i = 0; i < nt; i++) pthread_create(&th[i], 0, worker, 0);
    for (int i = 0; i < nt; i++) pthread_join(th[i], 0);
    qsort(terms, nterms, sizeof *terms, cmpu64);
    printf("range [%" PRIu64 ", %" PRIu64 ")  terms: %d\n", L, R, nterms);
    for (int i = 0; i < nterms; i++) printf("term %" PRIu64 "\n", terms[i]);
    for (int i = 0; i < ntop; i++) printf("top %" PRIu64 " %" PRIu64 "\n", top[i].w, top[i].k);
    return 0;
}
