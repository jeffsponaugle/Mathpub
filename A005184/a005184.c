/*
 * a005184.c - exhaustive search for self-contained numbers (OEIS A005184)
 *
 *   A005184: odd numbers k whose Collatz (3x+1) trajectory contains a higher multiple of k.
 *   Known: 31, 83, 293, 347, 671, 19151, 2025797; "no more terms < 10^15" (Alun Stokes, 2021).
 *
 * Reductions (all exact):
 *  - Work with the shortcut map T(x) = (3x+1)/2 (x odd), x/2 (x even).  A value and its double have
 *    the same divisibility by odd k, so the 3x+1 sequence contains a multiple of k > k iff some
 *    T^i(k), i >= 1, is a multiple of k.
 *  - The first multiple z = m*k is reached by an odd step (if it were reached by halving, 2z would be
 *    an earlier, larger multiple).  m = 1 or 2 would mean a cycle through k, so m >= 3: only odd-step
 *    arrivals x >= 3k need to be tested.
 *  - 3 | k is impossible: after the first odd step no value of a trajectory is divisible by 3.
 *  - Termination: if the trajectory reaches a value y whose own trajectory never reaches 3k, nothing
 *    after y can be a multiple >= 3k.  A precomputed "danger set" DS = { odd y < B, 3 !| y :
 *    max T-trajectory of y >= Tds } with Tds = 3*K0 <= 3k is used: the first time the trajectory is
 *    below B at a value whose odd part is not in DS, k is finished.  Values in DS are followed further.
 *  - Jumps: from x = 2^16 q + r the trajectory after 16 steps is 3^a(r) q + T^16(r).  A jump is taken
 *    only when no arrival within those 16 steps can reach 3k (per-residue growth bound gm(r)).
 *  - Divisibility of a 128-bit x by odd k: x*k^-1 mod 2^128 <= (2^128-1)/k.
 *
 *  DS is built bottom-up: for odd y in [2^j, 2^(j+1)), follow T until the value drops below 2^j (or
 *  reaches Tds); y is dangerous iff it reached Tds or the odd part of the first value below 2^j is in DS.
 *
 * Usage:
 *   a005184 -s START -e END [-t threads] [-B log2B] [-c ckpt] [-C chunk]   search odd k in [START,END)
 *   a005184 -T                                                              selftest
 *   a005184 -s S -e E -N                                                    naive full trajectories
 *   a005184 -s S -e E -R r [-N]          relaxed event count ((x mod k) = 0 mod 2^r at arrivals x >= 3k)
 * Hits go to stdout ("HIT k i a m"), status to stderr.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#include <math.h>

typedef unsigned __int128 u128;
#define U128MAX (~(u128)0)

static inline int ctz128(u128 x) {
    uint64_t lo = (uint64_t)x;
    return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((uint64_t)(x >> 64));
}
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void u128str(u128 x, char *buf) {
    char t[64]; int n = 0;
    if (!x) { strcpy(buf, "0"); return; }
    while (x) { t[n++] = '0' + (int)(x % 10); x /= 10; }
    for (int i = 0; i < n; i++) buf[i] = t[n - 1 - i];
    buf[n] = 0;
}

/* ---------------- 16-step jump table ---------------- */
#define JB 16
#define JN (1u << JB)
typedef struct { uint32_t t, p3, gm, a; } jent;   /* T^16(r), 3^a, ceil(2^16*max_j 3^a_j/2^j), a */
static jent *J;
static void build_jump(void) {
    J = malloc(sizeof(jent) * JN);
    for (uint32_t r = 0; r < JN; r++) {
        uint64_t x = r; uint32_t a = 0; double g = 0, p = 1;
        for (int j = 1; j <= JB; j++) {
            if (x & 1) { x = (3 * x + 1) / 2; a++; p *= 1.5; } else { x /= 2; p *= 0.5; }
            if (p > g) g = p;
        }
        uint64_t p3 = 1; for (uint32_t i = 0; i < a; i++) p3 *= 3;
        J[r].t = (uint32_t)x; J[r].p3 = (uint32_t)p3; J[r].a = a;
        J[r].gm = (uint32_t)ceil(g * JN * (1 + 1e-12)) + 1;
    }
}
/* Jump safety: for j <= 16, T^j(x) = (3^a_j x + S_j)/2^j <= (3^a_j/2^j)(x + 2^14) <= g*2^16*(q+2)
   with q = x>>16.  So (q+2)*gm(r) < 3k guarantees no value >= 3k inside the jump. */

/* ---------------- danger set ---------------- */
static uint64_t B = 0;          /* DS covers odd y < B */
static u128 Tds = 0;            /* danger threshold */
static uint64_t *H = NULL; static uint64_t Hcap = 0, Hn = 0;   /* open addressing, key 0 = empty */
static uint64_t *coarse = NULL; /* 1 bit per 2^CS-wide bucket of y */
#define CS 12
static inline uint64_t hmix(uint64_t x) { x ^= x >> 31; x *= 0x7fb5d329728ea185ull; x ^= x >> 27; x *= 0x81dadef4bc2dd44dull; x ^= x >> 33; return x; }
static inline int ds_has(uint64_t y) {
    uint64_t b = y >> CS;
    if (!((coarse[b >> 6] >> (b & 63)) & 1)) return 0;
    uint64_t m = Hcap - 1, h = hmix(y) & m;
    for (;;) { uint64_t v = H[h]; if (v == y) return 1; if (!v) return 0; h = (h + 1) & m; }
}
static void ds_insert(uint64_t y) {
    if (2 * (Hn + 1) > Hcap) {
        uint64_t oc = Hcap, *oh = H; Hcap = oc ? 2 * oc : 1024; H = calloc(Hcap, 8);
        for (uint64_t i = 0; i < oc; i++) if (oh[i]) { uint64_t h = hmix(oh[i]) & (Hcap - 1); while (H[h]) h = (h + 1) & (Hcap - 1); H[h] = oh[i]; }
        free(oh);
    }
    uint64_t h = hmix(y) & (Hcap - 1);
    while (H[h]) { if (H[h] == y) return; h = (h + 1) & (Hcap - 1); }
    H[h] = y; Hn++;
    uint64_t b = y >> CS; coarse[b >> 6] |= 1ull << (b & 63);
}

typedef struct { uint64_t lo, hi, bound; uint64_t *v; size_t n, cap; } dsjob;
static atomic_uint_fast64_t ds_next;
static uint64_t ds_lo, ds_hi, ds_step;
static void *ds_worker(void *arg) {
    dsjob *jb = arg;
    for (;;) {
        uint64_t s = atomic_fetch_add(&ds_next, ds_step);
        if (s >= ds_hi) break;
        uint64_t e = s + ds_step; if (e > ds_hi) e = ds_hi;
        for (uint64_t y = s | 1; y < e; y += 2) {
            if (y % 3 == 0) continue;
            u128 x = y; int dang = 0;
            while (x >= ds_lo) {
                if (x & 1) { x = x + (x >> 1) + 1; if (x >= Tds) { dang = 1; break; } }
                else x >>= ctz128(x);
            }
            if (!dang) { uint64_t u = (uint64_t)x; u >>= __builtin_ctzll(u); if (u > 1 && ds_has(u)) dang = 1; }
            if (dang) { if (jb->n == jb->cap) { jb->cap = jb->cap ? 2 * jb->cap : 1024; jb->v = realloc(jb->v, 8 * jb->cap); } jb->v[jb->n++] = y; }
        }
    }
    return NULL;
}
static void build_ds(int logB, int nth, int quiet) {
    B = 1ull << logB;
    coarse = calloc((B >> CS) / 64 + 1, 8);
    Hcap = 1024; H = calloc(Hcap, 8); Hn = 0;
    double t0 = now();
    /* y < 8 directly: 1 (max 2), 5 (max 8), 7 (max 26) */
    { uint64_t ys[2] = {5, 7}; u128 mx[2] = {8, 26}; for (int i = 0; i < 2; i++) if (mx[i] >= Tds) ds_insert(ys[i]); }
    pthread_t th[256]; dsjob jobs[256];
    for (int j = 3; j < logB; j++) {
        ds_lo = 1ull << j; ds_hi = 2ull << j;
        ds_step = (ds_hi - ds_lo) / (64 * (uint64_t)nth); if (ds_step < 4096) ds_step = 4096; ds_step &= ~1ull;
        atomic_store(&ds_next, ds_lo);
        int nt = (j < 16) ? 1 : nth;
        for (int t = 0; t < nt; t++) { memset(&jobs[t], 0, sizeof(dsjob)); pthread_create(&th[t], NULL, ds_worker, &jobs[t]); }
        for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);   /* all readers done before H may be resized */
        for (int t = 0; t < nt; t++) { for (size_t i = 0; i < jobs[t].n; i++) ds_insert(jobs[t].v[i]); free(jobs[t].v); }
    }
    if (!quiet) fprintf(stderr, "danger set: B=2^%d, Tds=%.4g, |DS|=%llu (hash %llu MB), built in %.1f s\n",
                        logB, (double)Tds, (unsigned long long)Hn, (unsigned long long)(Hcap * 8 >> 20), now() - t0);
}

/* ---------------- per-k test ---------------- */
static int relaxR = 0;          /* >0: relaxed event mode (count arrivals x>=3k with (x mod k) = 0 mod 2^R) */
static int naive = 0;           /* full trajectories to 1, no jumps, no DS */
typedef struct { uint64_t k; unsigned i, a; u128 m; } hit_t;

/* returns number of events (hits) for k; first hit info in *h */
/* exact test k | x for an arrival x >= 3k: if x = m*k with m < 2^50, rounding x*(1/k) recovers m
   exactly (relative error < 2^-50), and the product check then decides; huge quotients use x % k. */
static inline int divides(u128 x, uint64_t k, double invk) {
    double xd = (x >> 64) ? (double)x : (double)(uint64_t)x;
    double md = xd * invk;
    if (md < 1e15) { uint64_t m = (uint64_t)(md + 0.5); return (u128)m * k == x; }
    return x % k == 0;
}
static inline unsigned test_k(uint64_t k, hit_t *h) {
    u128 x = k, K3 = (u128)3 * k;
    double invk = 1.0 / (double)k;
    unsigned i = 0, a = 0, ev = 0;
    for (;;) {
        if (naive) { if (x == 1) return ev; }
        else if (x < B) {
            uint64_t u = (uint64_t)x; u >>= __builtin_ctzll(u);
            if (u == 1 || !ds_has(u)) return ev;
            goto single;
        } else if ((x >> 100) == 0) {
            uint32_t r = (uint32_t)x & (JN - 1); u128 q = x >> JB;
            if ((q + 2) * J[r].gm < K3) { x = q * J[r].p3 + J[r].t; i += JB; a += J[r].a; continue; }
        }
    single:
        if (x & 1) {
            x = x + (x >> 1) + 1; a++; i++;
            if (x >= K3) {
                int e = relaxR ? ((((uint64_t)(x % k)) & ((1ull << relaxR) - 1)) == 0) : divides(x, k, invk);
                if (e) { if (!ev) { h->k = k; h->i = i; h->a = a; h->m = x / k; } ev++; if (!relaxR) return ev; }
            }
        } else { int t = ctz128(x); x >>= t; i += t; }
    }
}

/* ---------------- driver ---------------- */
static uint64_t S0, E0, CH = 1ull << 26;
static atomic_uint_fast64_t next_chunk, done_k, events, nhits;
static uint64_t nchunks; static unsigned char *cdone; static const char *ckpt = NULL;
static pthread_mutex_t outmx = PTHREAD_MUTEX_INITIALIZER;
static hit_t hits[1024];
static int printhits = 1;

static void *worker(void *arg) {
    (void)arg;
    for (;;) {
        uint64_t c = atomic_fetch_add(&next_chunk, 1);
        if (c >= nchunks) break;
        uint64_t s = S0 + c * CH, e = s + CH; if (e > E0 || e < s) e = E0;
        uint64_t k = s; while (k % 6 != 1 && k % 6 != 5) k++;
        uint64_t cnt = 0, ev = 0;
        while (k < e) {
            hit_t h; unsigned r = test_k(k, &h);
            if (r) {
                ev += r;
                if (!relaxR) {
                    char mb[64]; u128str(h.m, mb);
                    pthread_mutex_lock(&outmx);
                    if (printhits) { printf("HIT %llu i=%u a=%u m=%s\n", (unsigned long long)h.k, h.i, h.a, mb); fflush(stdout); }
                    uint64_t n = atomic_fetch_add(&nhits, 1); if (n < 1024) hits[n] = h;
                    pthread_mutex_unlock(&outmx);
                }
            }
            cnt++;
            k += (k % 6 == 1) ? 4 : 2;
        }
        atomic_fetch_add(&done_k, cnt); atomic_fetch_add(&events, ev);
        pthread_mutex_lock(&outmx); cdone[c] = 1; pthread_mutex_unlock(&outmx);
    }
    return NULL;
}
static uint64_t frontier(void) { uint64_t c = 0; while (c < nchunks && cdone[c]) c++; return c == nchunks ? E0 : S0 + c * CH; }

static int run(uint64_t s, uint64_t e, int nth, int logB, int quiet) {
    S0 = s; E0 = e;
    if (!naive) { Tds = (u128)3 * S0; build_ds(logB, nth, quiet); }
    nchunks = (E0 - S0 + CH - 1) / CH; cdone = calloc(nchunks, 1);
    atomic_store(&next_chunk, 0); atomic_store(&done_k, 0); atomic_store(&events, 0); atomic_store(&nhits, 0);
    pthread_t th[256]; double t0 = now(), tl = t0;
    for (int t = 0; t < nth; t++) pthread_create(&th[t], NULL, worker, NULL);
    if (!quiet) {
        for (;;) {
            sleep(1);
            uint64_t c = atomic_load(&next_chunk);
            double t = now();
            if (t - tl >= 10 || c >= nchunks + nth) {
                tl = t; uint64_t d = atomic_load(&done_k), f;
                pthread_mutex_lock(&outmx); f = frontier(); pthread_mutex_unlock(&outmx);
                double rate = d / (t - t0), frac = (double)d / ((E0 - S0) / 3.0);
                fprintf(stderr, "\r[%.0fs] %.3e k/s, %.2f%%, frontier %llu, hits %llu, ETA %.2f h   ", t - t0, rate, 100 * frac,
                        (unsigned long long)f, (unsigned long long)atomic_load(&nhits), frac > 0 ? (t - t0) * (1 / frac - 1) / 3600 : 0);
                if (ckpt) { FILE *fp = fopen(ckpt, "w"); if (fp) { fprintf(fp, "%llu %llu\n", (unsigned long long)f, (unsigned long long)E0); fclose(fp); } }
            }
            if (c >= nchunks + (uint64_t)nth) break;
        }
    }
    for (int t = 0; t < nth; t++) pthread_join(th[t], NULL);
    double t = now();
    if (ckpt) { FILE *fp = fopen(ckpt, "w"); if (fp) { fprintf(fp, "%llu %llu\n", (unsigned long long)E0, (unsigned long long)E0); fclose(fp); } }
    if (!quiet) fprintf(stderr, "\ndone [%llu,%llu): %llu k tested in %.1f s (%.3e k/s), hits %llu, events %llu\n",
                        (unsigned long long)S0, (unsigned long long)E0, (unsigned long long)atomic_load(&done_k), t - t0,
                        atomic_load(&done_k) / (t - t0), (unsigned long long)atomic_load(&nhits), (unsigned long long)atomic_load(&events));
    free(cdone);
    return 0;
}

static int selftest(int nth) {
    int ok = 1;
    static const uint64_t known[] = {31, 83, 293, 347, 671, 19151, 2025797};
    /* 1: naive and fast over [3, 2^22) must give exactly the 7 known terms */
    for (int mode = 0; mode < 2; mode++) {
        naive = mode; relaxR = 0;
        printhits = 0; run(3, 1ull << 22, nth, 10, 1); printhits = 1;
        uint64_t n = atomic_load(&nhits);
        uint64_t got[1024]; for (uint64_t i = 0; i < n; i++) got[i] = hits[i].k;
        for (uint64_t i = 0; i < n; i++) for (uint64_t j = i + 1; j < n; j++) if (got[j] < got[i]) { uint64_t t = got[i]; got[i] = got[j]; got[j] = t; }
        int good = (n == 7); for (uint64_t i = 0; good && i < 7; i++) good = (got[i] == known[i]);
        fprintf(stderr, "selftest %s [3,2^22): %llu hits %s\n", mode ? "naive" : "fast ", (unsigned long long)n, good ? "OK" : "FAIL");
        ok &= good;
        if (!mode) { free(H); free(coarse); }
    }
    /* 2: fast with DS threshold 3*2^21 on [2^21, 2^22): only 2025797 */
    {
        naive = 0; printhits = 0; run(1ull << 20, 1ull << 21, nth, 18, 1); printhits = 1;
        int good = atomic_load(&nhits) == 1 && hits[0].k == 2025797 && hits[0].i == 46 && hits[0].a == 33 && hits[0].m == 79;
        fprintf(stderr, "selftest fast [2^20,2^21) B=2^18, |DS|=%llu: %s\n", (unsigned long long)Hn, good ? "OK" : "FAIL");
        ok &= good; free(H); free(coarse);
    }
    /* 3: relaxed event counts, fast vs naive, on several ranges */
    static const struct { uint64_t s, e; int logB, R; } rr[] = {
        {1ull << 24, (1ull << 24) + 4000000, 22, 6}, {1000000000000ull, 1000000000000ull + 3000000, 30, 8},
        {123456789012345ull, 123456789012345ull + 3000000, 34, 10}, {1ull << 50, (1ull << 50) + 3000000, 34, 12},
    };
    for (unsigned t = 0; t < sizeof rr / sizeof rr[0]; t++) {
        uint64_t ev[2];
        for (int mode = 0; mode < 2; mode++) {
            naive = mode; relaxR = rr[t].R;
            run(rr[t].s, rr[t].e, nth, rr[t].logB, 1);
            ev[mode] = atomic_load(&events);
            if (!mode) { free(H); free(coarse); }
        }
        int good = ev[0] == ev[1] && ev[0] > 0;
        fprintf(stderr, "selftest relaxed R=%d [%llu,+%llu): fast %llu naive %llu %s\n", rr[t].R, (unsigned long long)rr[t].s,
                (unsigned long long)(rr[t].e - rr[t].s), (unsigned long long)ev[0], (unsigned long long)ev[1], good ? "OK" : "FAIL");
        ok &= good;
    }
    relaxR = 0; naive = 0;
    fprintf(stderr, "SELFTEST %s\n", ok ? "PASSED" : "FAILED");
    return ok ? 0 : 1;
}

int main(int argc, char **argv) {
    uint64_t s = 0, e = 0; int nth = (int)sysconf(_SC_NPROCESSORS_ONLN), logB = 34, T = 0, opt;
    while ((opt = getopt(argc, argv, "s:e:t:B:c:C:TNR:")) != -1) {
        switch (opt) {
        case 's': s = strtoull(optarg, NULL, 0); break;
        case 'e': e = strtoull(optarg, NULL, 0); break;
        case 't': nth = atoi(optarg); break;
        case 'B': logB = atoi(optarg); break;
        case 'c': ckpt = optarg; break;
        case 'C': CH = strtoull(optarg, NULL, 0); break;
        case 'T': T = 1; break;
        case 'N': naive = 1; break;
        case 'R': relaxR = atoi(optarg); break;
        default: fprintf(stderr, "see header for usage\n"); return 2;
        }
    }
    if (nth > 256) nth = 256;
    build_jump();
    if (T) return selftest(nth);
    if (ckpt && !s) { FILE *fp = fopen(ckpt, "r"); unsigned long long f, ee; if (fp && fscanf(fp, "%llu %llu", &f, &ee) == 2) { s = f; if (!e) e = ee; fclose(fp); } }
    if (!s || e <= s) { fprintf(stderr, "need -s START -e END\n"); return 2; }
    if (!naive && (1ull << logB) > s) { while (logB > 3 && (1ull << logB) > s) logB--; }
    return run(s, e, nth, logB, 0);
}
