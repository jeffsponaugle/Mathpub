/*
 * a111750.c -- search for terms of OEIS A111750:
 *   primes p such that f(p+j) = (p+j)^3 - (p+j)^2 + 1 is prime for j = 0..3.
 *
 * Method
 *   - Wheel: for each small prime w <= WHEEL_MAX, keep only residues k mod w with
 *     k != 0 (k prime) and f(k+j) != 0 (mod w) for j = 0..3.  The admissible
 *     classes mod W = prod(w) are enumerated; k = W*m + c.
 *   - Sieve: for every other prime q <= B (B >= sqrt(N)), precompute the roots r
 *     of f mod q (brute force); then m is removed when k = 0 or k = r - j (mod q).
 *     Because B >= sqrt(N), survivors k are exactly prime (no test needed, but we
 *     test anyway).
 *   - Survivors: f(k+j) checked with a base-2 Fermat test, then GMP
 *     mpz_probab_prime_p (BPSW in GMP >= 6.2) on all five numbers.
 *   - Small k (< B) are tested directly, since the sieve could wrongly remove
 *     k = q or f(k+j) = q there.
 *
 * Output: one term per line, in increasing order, on stdout.
 *
 * Usage: a111750 N [threads] [start]
 *   finds all terms k with start <= k <= N.
 */
#include <gmp.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define WHEEL_MAX 13
#define SEG 262144 /* sieve indices per class per work item */

typedef uint64_t u64;
typedef uint32_t u32;

static u64 N, START;
static int NTHREADS;

static u64 W;           /* wheel modulus */
static u64 *classes;    /* admissible residues mod W */
static int nclasses;

/* sieving primes */
static u32 *sp;         /* prime q */
static u32 *swinv;      /* W^{-1} mod q */
static u32 *sbase;      /* offsets: bad residues t times W^{-1} mod q, packed */
static uint8_t *snb;    /* number of bad residues */
static u32 *soff;       /* start index into sbase */
static int nsp;
static u64 B;

/* work items */
static u64 m_lo, m_hi;  /* m range covering [START, N] */
static u64 nitems;
static u64 next_item = 0;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t cv = PTHREAD_COND_INITIALIZER;

typedef struct {
    u64 *v;
    size_t n, cap;
    int done;
} result_t;
static result_t *results;

static u64 powmod64(u64 a, u64 e, u64 m) {
    unsigned __int128 r = 1, b = a % m;
    while (e) {
        if (e & 1) r = r * b % m;
        b = b * b % m;
        e >>= 1;
    }
    return (u64)r;
}

static u64 f_mod(u64 x, u64 q) {
    unsigned __int128 xx = x % q;
    unsigned __int128 v = (xx * xx % q) * xx % q;
    v = (v + q - xx * xx % q + 1) % q;
    return (u64)v;
}

/* roots of x^3 - x^2 + 1 mod q, by finite differences; returns count */
static int cubic_roots(u32 q, u32 *roots) {
    /* f(0)=1, d1(0)=f(1)-f(0)=0, d2(0)=f(2)-2f(1)+f(0)=4, d3=6 */
    u64 f = 1 % q, d1 = 0, d2 = 4 % q, d3 = 6 % q;
    int n = 0;
    for (u32 x = 0; x < q; x++) {
        if (f == 0 && n < 3) roots[n++] = x;
        f += d1; if (f >= q) f -= q;
        d1 += d2; if (d1 >= q) d1 -= q;
        d2 += d3; if (d2 >= q) d2 -= q;
    }
    return n;
}

typedef struct { int lo, hi; u32 (*roots)[3]; uint8_t *nr; } rootjob_t;
static u32 *rp_all; /* all primes 17..B */
static void *root_worker(void *arg) {
    rootjob_t *j = arg;
    for (int i = j->lo; i < j->hi; i++) j->nr[i] = (uint8_t)cubic_roots(rp_all[i], j->roots[i]);
    return NULL;
}

static int is_term(u64 k, mpz_t t, mpz_t two, mpz_t r) {
    /* quick Fermat base 2 on f(k+j), then BPSW on everything */
    for (int j = 0; j < 4; j++) {
        mpz_set_ui(t, k + j);
        mpz_mul_ui(r, t, k + j);
        mpz_mul_ui(t, r, k + j);
        mpz_sub(t, t, r);
        mpz_add_ui(t, t, 1);
        mpz_sub_ui(r, t, 1);
        mpz_powm(r, two, r, t);
        if (mpz_cmp_ui(r, 1) != 0) return 0;
    }
    mpz_set_ui(t, k);
    if (!mpz_probab_prime_p(t, 25)) return 0;
    for (int j = 0; j < 4; j++) {
        mpz_set_ui(t, k + j);
        mpz_mul_ui(r, t, k + j);
        mpz_mul_ui(t, r, k + j);
        mpz_sub(t, t, r);
        mpz_add_ui(t, t, 1);
        if (!mpz_probab_prime_p(t, 25)) return 0;
    }
    return 1;
}

static void push(result_t *res, u64 v) {
    if (res->n == res->cap) {
        res->cap = res->cap ? 2 * res->cap : 16;
        res->v = realloc(res->v, res->cap * sizeof(u64));
    }
    res->v[res->n++] = v;
}

static int cmp64(const void *a, const void *b) {
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : x > y;
}

static void *worker(void *arg) {
    (void)arg;
    uint8_t *s = malloc(SEG);
    mpz_t t, two, r;
    mpz_inits(t, two, r, NULL);
    mpz_set_ui(two, 2);
    for (;;) {
        pthread_mutex_lock(&mtx);
        u64 it = next_item++;
        pthread_mutex_unlock(&mtx);
        if (it >= nitems) break;
        u64 m0 = m_lo + it * SEG;
        u64 len = SEG;
        if (m0 + len > m_hi) len = m_hi - m0;
        result_t *res = &results[it];
        for (int ci = 0; ci < nclasses; ci++) {
            u64 c = classes[ci];
            memset(s, 1, len);
            for (int i = 0; i < nsp; i++) {
                u64 q = sp[i];
                /* index i in segment <-> m = m0 + i; k = W*m + c.
                   m_t = base_t - c*Winv (mod q); offset = (m_t - m0) mod q */
                u64 sh = ((unsigned __int128)c * swinv[i] + m0) % q;
                u32 *bt = sbase + soff[i];
                for (int b = 0; b < snb[i]; b++) {
                    u64 o = bt[b] >= sh ? bt[b] - sh : bt[b] + q - sh;
                    for (; o < len; o += q) s[o] = 0;
                }
            }
            for (u64 i = 0; i < len; i++) {
                if (!s[i]) continue;
                u64 k = W * (m0 + i) + c;
                if (k < START || k > N || k < B) continue;
                if (is_term(k, t, two, r)) push(res, k);
            }
        }
        qsort(res->v, res->n, sizeof(u64), cmp64);
        pthread_mutex_lock(&mtx);
        res->done = 1;
        pthread_cond_signal(&cv);
        pthread_mutex_unlock(&mtx);
    }
    mpz_clears(t, two, r, NULL);
    free(s);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: %s N [threads] [start]\n", argv[0]);
        return 1;
    }
    N = strtoull(argv[1], NULL, 10);
    NTHREADS = argc > 2 ? atoi(argv[2]) : 14;
    START = argc > 3 ? strtoull(argv[3], NULL, 10) : 0;

    B = (u64)sqrtl((long double)N) + 2;
    if (B < 65536) B = 65536;

    /* primes up to B */
    uint8_t *comp = calloc(B + 1, 1);
    for (u64 i = 2; i * i <= B; i++)
        if (!comp[i]) for (u64 j = i * i; j <= B; j += i) comp[j] = 1;

    /* wheel */
    W = 1;
    nclasses = 1;
    classes = malloc(sizeof(u64));
    classes[0] = 0;
    for (u32 w = 2; w <= WHEEL_MAX; w++) {
        if (comp[w]) continue;
        uint8_t ok[WHEEL_MAX + 1];
        int nok = 0;
        for (u32 x = 0; x < w; x++) {
            ok[x] = x % w != 0;
            for (int j = 0; j < 4 && ok[x]; j++) if (f_mod(x + j, w) == 0) ok[x] = 0;
            nok += ok[x];
        }
        u64 *nc = malloc((size_t)nclasses * nok * sizeof(u64));
        int n = 0;
        for (int i = 0; i < nclasses; i++)
            for (u64 a = 0; a < w; a++) {
                u64 v = classes[i] + a * W; /* runs over all lifts mod W*w */
                if (ok[v % w]) nc[n++] = v;
            }
        free(classes);
        classes = nc;
        nclasses = n;
        W *= w;
    }
    qsort(classes, nclasses, sizeof(u64), cmp64);

    /* sieving primes > WHEEL_MAX up to B, with cubic roots */
    int np = 0;
    for (u64 i = WHEEL_MAX + 1; i <= B; i++) if (!comp[i]) np++;
    rp_all = malloc(np * sizeof(u32));
    np = 0;
    for (u64 i = WHEEL_MAX + 1; i <= B; i++) if (!comp[i]) rp_all[np++] = (u32)i;
    u32 (*roots)[3] = malloc(np * sizeof *roots);
    uint8_t *nr = malloc(np);
    {
        pthread_t th[64];
        rootjob_t jb[64];
        int nt = NTHREADS > 64 ? 64 : NTHREADS;
        /* balance by sum of q: split the index range so later chunks are smaller */
        double total = 0;
        for (int i = 0; i < np; i++) total += rp_all[i];
        int lo = 0;
        double acc = 0;
        for (int t = 0; t < nt; t++) {
            int hi = lo;
            double target = total * (t + 1) / nt;
            while (hi < np && (acc < target || t == nt - 1)) acc += rp_all[hi++];
            jb[t] = (rootjob_t){lo, hi, roots, nr};
            pthread_create(&th[t], NULL, root_worker, &jb[t]);
            lo = hi;
        }
        for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
    }

    nsp = np;
    sp = rp_all;
    swinv = malloc(np * sizeof(u32));
    snb = malloc(np);
    soff = malloc(np * sizeof(u32));
    sbase = malloc((size_t)np * 13 * sizeof(u32));
    u64 tot = 0;
    for (int i = 0; i < np; i++) {
        u64 q = sp[i];
        u64 wi = powmod64(W % q, q - 2, q);
        swinv[i] = (u32)wi;
        u64 bad[13];
        int nb = 0;
        bad[nb++] = 0;
        for (int r = 0; r < nr[i]; r++)
            for (u64 j = 0; j < 4; j++) {
                u64 t = (roots[i][r] + q - j) % q;
                int dup = 0;
                for (int b = 0; b < nb; b++) dup |= bad[b] == t;
                if (!dup) bad[nb++] = t;
            }
        soff[i] = (u32)tot;
        snb[i] = (uint8_t)nb;
        for (int b = 0; b < nb; b++)
            sbase[tot++] = (u32)((unsigned __int128)bad[b] * wi % q);
    }

    fprintf(stderr, "N=%llu B=%llu W=%llu classes=%d (density %.5f) sieve primes=%d\n",
            (unsigned long long)N, (unsigned long long)B, (unsigned long long)W, nclasses,
            (double)nclasses / W, nsp);

    /* small k: direct */
    {
        mpz_t t, two, r;
        mpz_inits(t, two, r, NULL);
        mpz_set_ui(two, 2);
        for (u64 k = START < 2 ? 2 : START; k < B && k <= N; k++)
            if (!comp[k] && is_term(k, t, two, r)) printf("%llu\n", (unsigned long long)k);
        mpz_clears(t, two, r, NULL);
        fflush(stdout);
    }

    u64 kstart = START > B ? START : B;
    m_lo = kstart / W;
    m_hi = N / W + 1;
    if (m_hi < m_lo) m_hi = m_lo;
    nitems = (m_hi - m_lo + SEG - 1) / SEG;
    results = calloc(nitems ? nitems : 1, sizeof(result_t));

    pthread_t th[256];
    int nt = NTHREADS > 256 ? 256 : NTHREADS;
    for (int i = 0; i < nt; i++) pthread_create(&th[i], NULL, worker, NULL);

    time_t t0 = time(NULL), tlast = t0;
    u64 printed = 0, found = 0;
    pthread_mutex_lock(&mtx);
    while (printed < nitems) {
        while (!results[printed].done) pthread_cond_wait(&cv, &mtx);
        result_t *res = &results[printed];
        for (size_t i = 0; i < res->n; i++) printf("%llu\n", (unsigned long long)res->v[i]);
        found += res->n;
        free(res->v);
        res->v = NULL;
        printed++;
        fflush(stdout);
        time_t now = time(NULL);
        if (now - tlast >= 10) {
            tlast = now;
            u64 kdone = W * (m_lo + printed * SEG);
            fprintf(stderr, "  k <= %llu  (%.2f%%)  found %llu  %lds\n", (unsigned long long)kdone,
                    100.0 * printed / nitems, (unsigned long long)found, (long)(now - t0));
        }
    }
    pthread_mutex_unlock(&mtx);
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
    fprintf(stderr, "done: %llu terms > B in %lds\n", (unsigned long long)found, (long)(time(NULL) - t0));
    return 0;
}
