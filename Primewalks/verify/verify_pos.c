/* verify_pos.c - independent recomputation of the prime walk's position, to check the frames
 * that passwalk_par3 composes from its chunk files.  Shares no code with passwalk.
 *
 * Walk: start at the origin heading up; for n = 1, 2, ...: if n is prime, first turn 90 deg
 * clockwise; then move n units.  So the position after step N is
 *     sum_{n <= N} n * u(pi(n) mod 4),   u(0..3) = up, right, down, left.
 * [START, NMAX] is cut at multiples of 2^LOG2P and after each requested step.  Threads sum
 * the pieces with primesieve, each piece in its own frame (heading 0 = the heading in force
 * before the piece's first step, sums kept per heading); the pieces are then composed in order.
 *
 * Usage: verify_pos [-s START] THREADS LOG2P N1 [N2 ...]
 *   prints, after each step Ni: the position, the heading (0 = up, clockwise) and the number
 *   of primes in [START, Ni].  With START > 1 everything is relative to the start of step
 *   START, with heading 0 = the heading during step START - 1.
 * Build: gcc -O3 -march=native -pthread verify_pos.c -lprimesieve -o verify_pos
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <primesieve.h>

typedef unsigned __int128 u128;
typedef __int128 i128;
typedef struct { uint64_t a, b; u128 s[4]; uint64_t np; } piece_t;   /* steps a .. b-1 */

static piece_t *pc;
static size_t npc;
static atomic_size_t nextpc, donepc;

static u128 tri(uint64_t lo, uint64_t hi) {          /* lo + (lo + 1) + ... + (hi - 1) */
    if (hi <= lo) return 0;
    u128 c = hi - lo, s = (u128)lo + hi - 1;         /* c * s is even */
    return c * s / 2;
}

static void *worker(void *arg) {
    (void)arg;
    primesieve_iterator it;
    primesieve_init(&it);
    for (;;) {
        size_t i = atomic_fetch_add(&nextpc, 1);
        if (i >= npc) break;
        piece_t *p = &pc[i];
        primesieve_jump_to(&it, p->a, p->b);         /* next_prime() returns primes >= a */
        uint64_t n = p->a, np = 0;
        u128 s[4] = {0, 0, 0, 0};
        for (;;) {
            uint64_t q = primesieve_next_prime(&it);
            if (q >= p->b) break;
            s[np & 3] += tri(n, q);                  /* steps n .. q-1 come before the turn at q */
            np++;
            n = q;
        }
        s[np & 3] += tri(n, p->b);
        memcpy(p->s, s, sizeof s);
        p->np = np;
        atomic_fetch_add(&donepc, 1);
    }
    primesieve_free_iterator(&it);
    return NULL;
}

static const char *i128s(i128 v, char *buf) {        /* buf: at least 48 bytes */
    char t[48];
    int k = 0, j = 0;
    u128 u = v < 0 ? -(u128)v : (u128)v;
    do { t[k++] = (char)('0' + (int)(u % 10)); u /= 10; } while (u);
    if (v < 0) buf[j++] = '-';
    while (k) buf[j++] = t[--k];
    buf[j] = 0;
    return buf;
}

static uint64_t parse(const char *s) {               /* integer, or e.g. 8e15 */
    if (strpbrk(s, "eE.")) return (uint64_t)strtold(s, NULL);
    return strtoull(s, NULL, 10);
}

static int cmpu64(const void *a, const void *b) {
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

int main(int argc, char **argv) {
    uint64_t start = 1;
    int ai = 1;
    if (argc > 2 && !strcmp(argv[1], "-s")) { start = parse(argv[2]); ai = 3; }
    if (argc - ai < 3 || start < 1) {
        fprintf(stderr, "usage: %s [-s START] THREADS LOG2P N1 [N2 ...]\n", argv[0]);
        return 1;
    }
    int nth = atoi(argv[ai]), lp = atoi(argv[ai + 1]);
    size_t nreq = (size_t)(argc - ai - 2);
    uint64_t *req = malloc(nreq * sizeof *req);
    for (size_t i = 0; i < nreq; i++) {
        req[i] = parse(argv[ai + 2 + i]);
        if (req[i] < start) { fprintf(stderr, "step %llu is before START\n", (unsigned long long)req[i]); return 1; }
    }
    qsort(req, nreq, sizeof *req, cmpu64);
    uint64_t nmax = req[nreq - 1], P = 1ull << lp;

    /* cut points: START, multiples of 2^LOG2P, Ni + 1 */
    size_t ncut = (size_t)((nmax + 1) / P - start / P) + nreq + 2;
    uint64_t *cut = malloc(ncut * sizeof *cut);
    size_t m = 0;
    cut[m++] = start;
    for (uint64_t c = (start / P + 1) * P; c <= nmax; c += P) cut[m++] = c;
    for (size_t i = 0; i < nreq; i++) cut[m++] = req[i] + 1;
    qsort(cut, m, sizeof *cut, cmpu64);
    size_t u = 0;
    for (size_t i = 0; i < m; i++) if (u == 0 || cut[i] != cut[u - 1]) cut[u++] = cut[i];
    npc = u - 1;
    pc = calloc(npc, sizeof *pc);
    for (size_t i = 0; i < npc; i++) { pc[i].a = cut[i]; pc[i].b = cut[i + 1]; }
    fprintf(stderr, "verify_pos: steps %llu..%llu in %zu pieces, %d threads, primesieve %s\n",
            (unsigned long long)start, (unsigned long long)nmax, npc, nth, primesieve_version());

    double t0 = now();
    pthread_t *th = malloc((size_t)nth * sizeof *th);
    for (int i = 0; i < nth; i++) pthread_create(&th[i], NULL, worker, NULL);
    double last = t0;
    while (atomic_load(&donepc) < npc) {
        struct timespec ts = {0, 200000000};
        nanosleep(&ts, NULL);
        double t = now();
        if (t - last >= 600) {
            size_t d = atomic_load(&donepc);
            fprintf(stderr, "  %zu/%zu pieces  [%.0fs, eta %.0fs]\n", d, npc, t - t0,
                    d ? (t - t0) * (double)(npc - d) / (double)d : 0.0);
            last = t;
        }
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
    fprintf(stderr, "sums done  [%.0fs]\n", now() - t0);

    i128 x = 0, y = 0;
    uint64_t np = 0;
    char bx[48], by[48];
    for (size_t i = 0; i < npc; i++) {
        for (int k = 0; k < 4; k++) {
            i128 v = (i128)pc[i].s[k];
            switch ((np + (uint64_t)k) & 3) {
                case 0: y += v; break;
                case 1: x += v; break;
                case 2: y -= v; break;
                default: x -= v; break;
            }
        }
        np += pc[i].np;
        uint64_t n = pc[i].b - 1;
        if (bsearch(&n, req, nreq, sizeof *req, cmpu64))
            printf("after step %llu: (%s, %s) heading %llu, primes %llu\n", (unsigned long long)n,
                   i128s(x, bx), i128s(y, by), (unsigned long long)(np & 3), (unsigned long long)np);
    }
    return 0;
}
