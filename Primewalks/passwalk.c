/*
 * passwalk.c -- multi-pass points of the prime walk "rule d".
 *
 * Walk: start at the origin heading up.  Every n = 1, 2, 3, ... moves n units
 * forward; a prime n first turns 90 degrees clockwise, then moves.  So the
 * path is a chain of straight runs, one per prime: run k covers the steps
 * p_k .. p_{k+1}-1 (run 0 is n = 1) in direction k mod 4 (up, right, down,
 * left).  Step n covers the lattice points from its start (excluded) to its
 * end (included); the start of the walk is not counted.
 *
 * a(k) = first step n that passes over a point already passed k times.
 * Known: a(1) = 34, a(2) = 46, a(3) = 895944.
 *
 * A point's pass count is H + V, the number of horizontal plus vertical runs
 * through it.  Different runs in one orientation lie on different lines unless
 * a coordinate returns exactly, so H >= 2 or V >= 2 only on "same-line
 * overlaps", and any point with >= 5 passes has H >= 3 or V >= 3.
 *
 * Pass A: stream the walk; a hash table over the last W runs (keyed by the
 *   run's line) finds every run that overlaps an earlier run on the same line
 *   within W runs.  Overlaps found are merged per line and split into "pieces"
 *   with a constant set of covering runs (c = number of runs).
 * Pass B: stream the walk again; every run is tested against all pieces with
 *   c >= CMIN of the other orientation, recording each crossing point and the
 *   step at which it is crossed (exact, any distance in time).
 * Finally every crossing point and the first point each covering run reaches
 * on a piece are evaluated: pass list = collinear passes + crossings, sorted.
 * With CMIN = 2 this gives a(k) for all k >= 2; with CMIN = 3, for k >= 4.
 * Only assumption: same-line overlaps are between runs fewer than W apart.
 *
 * Coordinates are exact 128-bit integers.  Sieving is done by worker threads
 * on blocks of BLK numbers; the walk consumes primes in order.
 *
 * Build: clang -O3 -mcpu=native -pthread passwalk.c -o passwalk
 * Usage: ./passwalk N [CMIN=2] [log2 W=18] [threads]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>

typedef __int128 i128;
typedef int64_t i64;
typedef uint64_t u64;
typedef uint32_t u32;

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

/* ------------------------------------------------------------------ sieve */
#define BLK (1u << 24)          /* numbers per block (even) */
#define QSLOTS 64
#define SLOTCAP (1u << 21)      /* > max primes in any block */

static u64 N;
static u32 *bp; static size_t nbp;  /* odd base primes up to sqrt(N) */
static u64 nblk;
static atomic_ullong next_blk;

typedef struct {
    u64 idx; u32 *pr; u32 cnt; int full;
    pthread_mutex_t m; pthread_cond_t c;
} slot_t;
static slot_t slots[QSLOTS];

static void sieve_block(u64 lo, u64 hi, u64 *bits, u32 *out, u32 *cnt) {
    u64 nodd = (hi - lo) / 2;                 /* index i <-> lo + 2i + 1 */
    u64 nw = (nodd + 63) / 64;
    memset(bits, 0, nw * 8);
    for (size_t k = 0; k < nbp; k++) {
        u64 p = bp[k];
        if (p * p >= hi) break;
        u64 m = p * p;
        if (m < lo) { m = ((lo + p - 1) / p) * p; if (!(m & 1)) m += p; }
        for (u64 i = (m - lo - 1) / 2; i < nodd; i += p) bits[i >> 6] |= 1ull << (i & 63);
    }
    u32 c = 0;
    if (lo == 0) { bits[0] |= 1; if (hi > 2) out[c++] = 2; }   /* 1 is not prime; 2 is */
    for (u64 w = 0; w < nw; w++) {
        u64 x = ~bits[w];
        if (w == nw - 1 && (nodd & 63)) x &= (1ull << (nodd & 63)) - 1;
        while (x) {
            int b = __builtin_ctzll(x); x &= x - 1;
            out[c++] = (u32)(2 * (w * 64 + b) + 1);
        }
    }
    *cnt = c;
}

static void *worker(void *arg) {
    (void)arg;
    u64 *bits = xmalloc((BLK / 2 / 64 + 1) * 8);
    for (;;) {
        u64 b = atomic_fetch_add(&next_blk, 1);
        if (b >= nblk) break;
        slot_t *s = &slots[b % QSLOTS];
        pthread_mutex_lock(&s->m);
        while (s->full || s->idx != b) pthread_cond_wait(&s->c, &s->m);
        pthread_mutex_unlock(&s->m);
        u64 lo = b * (u64)BLK, hi = lo + BLK; if (hi > N + 1) hi = N + 1;
        u32 cnt; sieve_block(lo, hi, bits, s->pr, &cnt);
        pthread_mutex_lock(&s->m); s->cnt = cnt; s->full = 1;
        pthread_cond_broadcast(&s->c); pthread_mutex_unlock(&s->m);
    }
    free(bits); return NULL;
}

static int nthreads;
static void run_sieve(void (*on_prime)(u64), double t0, const char *tag) {
    nblk = N / BLK + 1;
    atomic_store(&next_blk, 0);
    for (int i = 0; i < QSLOTS; i++) { slots[i].idx = i; slots[i].full = 0; }
    pthread_t th[64];
    for (int i = 0; i < nthreads; i++) pthread_create(&th[i], NULL, worker, NULL);
    u64 report = 1;
    while (report < N / 20) report *= 10;
    for (u64 b = 0; b < nblk; b++) {
        slot_t *s = &slots[b % QSLOTS];
        pthread_mutex_lock(&s->m);
        while (!s->full || s->idx != b) pthread_cond_wait(&s->c, &s->m);
        pthread_mutex_unlock(&s->m);
        u64 lo = b * (u64)BLK;
        for (u32 i = 0; i < s->cnt; i++) on_prime(lo + s->pr[i]);
        pthread_mutex_lock(&s->m); s->full = 0; s->idx = b + QSLOTS;
        pthread_cond_broadcast(&s->c); pthread_mutex_unlock(&s->m);
        u64 hi = lo + BLK;
        if (hi / report != lo / report && hi <= N)
            fprintf(stderr, "  %s: n = %.3g  [%.0fs]\n", tag, (double)hi, now() - t0);
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);
}

/* ------------------------------------------------------------------ walk */
typedef struct {            /* a straight run of the walk */
    i128 line;              /* fixed coordinate: x for vertical, y for horizontal */
    i128 lo, hi;            /* covered moving coordinate, closed interval */
    i128 s;                 /* moving coordinate at the run's start (not covered) */
    i64 n0, n1;             /* steps n0 .. n1 */
    u64 id;                 /* run index (0 = the step n = 1) */
    int8_t o, dir;          /* o: 1 horizontal, 0 vertical; dir: +1 / -1 */
} run_t;

static i128 X, Y;            /* position at the start of the current run */
static int H;                /* heading of the current run */
static u64 n0cur, rid;
static void (*on_run)(const run_t *);

static void emit_run(u64 a, u64 b) {
    static const int UX[4] = {0, 1, 0, -1}, UY[4] = {1, 0, -1, 0};
    i128 L = (i128)(b - a + 1) * (i128)(a + b) / 2;
    run_t r;
    r.o = H & 1; r.n0 = a; r.n1 = b; r.id = rid;
    r.dir = r.o ? UX[H] : UY[H];
    r.line = r.o ? Y : X;
    r.s = r.o ? X : Y;
    i128 e = r.s + r.dir * L;
    if (r.dir > 0) { r.lo = r.s + 1; r.hi = e; } else { r.lo = e; r.hi = r.s - 1; }
    on_run(&r);
    X += UX[H] * L; Y += UY[H] * L;
}
static void walk_prime(u64 p) {
    if (p == 0) return;
    emit_run(n0cur, p - 1);          /* the run that ends just before this prime */
    rid++; H = (H + 1) & 3; n0cur = p;
}
static void walk_reset(void) { X = Y = 0; H = 0; n0cur = 1; rid = 0; }
static void walk_finish(void) { emit_run(n0cur, N); }

/* step of run r that covers moving coordinate t */
static i64 pass_time(const run_t *r, i128 t) {
    i128 d = t - r->s; if (d < 0) d = -d;
    i128 a = r->n0;
    long double B = 2.0L * (long double)a + 1, C = 2.0L * (long double)a - 2.0L * (long double)d;
    long double jj = (-B + sqrtl(B * B - 4 * C)) / 2;
    i128 j = jj > 0 ? (i128)jj : 0;
    while ((j + 1) * a + j * (j + 1) / 2 < d) j++;
    while (j > 0 && j * a + (j - 1) * j / 2 >= d) j--;
    return (i64)(a + j);
}

/* ------------------------------------------------------------------ pass A */
static int LOGW = 18;
static u64 W, HMASK;
static run_t *ring;           /* full run records, read only when a fingerprint matches */
typedef struct { u64 fp, prev; } slim_t;   /* 64-bit fingerprint of (o, line); previous run id (+1) in the bucket */
static slim_t *sring;
static u64 *head;            /* bucket -> last run id (+1) */
static run_t *part; static size_t npart, cappart;
static u64 gapmax, gaphist[64];               /* run-index distance of overlapping same-line pairs */

static inline u64 hkey(int o, i128 line) {
    u64 a = (u64)line, b = (u64)((unsigned __int128)line >> 64);
    u64 h = a * 0x9E3779B97F4A7C15ull ^ (b + (u64)o * 0xC2B2AE3D27D4EB4Full);
    h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ull; h ^= h >> 32;
    return h;
}
static void add_part(const run_t *r) {
    if (npart == cappart) { cappart = cappart ? 2 * cappart : 1 << 16; part = realloc(part, cappart * sizeof(run_t)); }
    part[npart++] = *r;
}
/* runs are processed in batches so the hash buckets can be prefetched */
#define BATCH 64
static run_t batch[BATCH]; static u64 bfp[BATCH]; static int nbatch;
static void passA_flush(void) {
    for (int i = 0; i < nbatch; i++) __builtin_prefetch(&head[bfp[i] & HMASK], 1);
    for (int i = 0; i < nbatch; i++) {
        const run_t *r = &batch[i];
        u64 fp = bfp[i], b = fp & HMASK;
        int found = 0;
        for (u64 id1 = head[b]; id1; ) {
            u64 id = id1 - 1;
            if (r->id - id >= W) break;
            const slim_t *sl = &sring[id & (W - 1)];
            if (sl->fp == fp) {
                const run_t *e = &ring[id & (W - 1)];
                if (e->o == r->o && e->line == r->line && e->lo <= r->hi && r->lo <= e->hi) {
                    add_part(e); found = 1;
                    u64 g = r->id - id; if (g > gapmax) gapmax = g;
                    gaphist[63 - __builtin_clzll(g)]++;
                }
            }
            id1 = sl->prev;
        }
        if (found) add_part(r);
        ring[r->id & (W - 1)] = *r;
        sring[r->id & (W - 1)] = (slim_t){fp, head[b]};
        head[b] = r->id + 1;
    }
    nbatch = 0;
}
static void passA_run(const run_t *r) {
    batch[nbatch] = *r; bfp[nbatch] = hkey(r->o, r->line);
    if (++nbatch == BATCH) passA_flush();
}

/* ------------------------------------------------------------------ pieces */
typedef struct {
    i128 line, a, b;         /* piece [a, b] on this line */
    int o, c;                /* orientation, number of collinear runs covering it */
    u32 r0;                  /* runs: pidx[r0 .. r0+c) index into part[] */
} piece_t;
static piece_t *pc; static size_t npc, cappc;
static u32 *pidx; static size_t npidx, cappidx;

static int cmp_part(const void *A, const void *B) {
    const run_t *a = A, *b = B;
    if (a->o != b->o) return a->o - b->o;
    if (a->line != b->line) return a->line < b->line ? -1 : 1;
    return a->id < b->id ? -1 : a->id > b->id;
}
typedef struct { i128 pos; int typ; u32 k; } ev_t;   /* typ 0 = start, 1 = end+1 */
static int cmp_ev(const void *A, const void *B) {
    const ev_t *a = A, *b = B;
    if (a->pos != b->pos) return a->pos < b->pos ? -1 : 1;
    return b->typ - a->typ;                    /* ends before starts at the same position */
}
static void build_pieces(int cmin_store) {
    qsort(part, npart, sizeof(run_t), cmp_part);
    size_t m = 0;
    for (size_t i = 0; i < npart; i++)
        if (!m || part[i].id != part[m - 1].id) part[m++] = part[i];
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
            if ((int)na >= cmin_store && i < ne) {
                if (npc == cappc) { cappc = cappc ? 2 * cappc : 1024; pc = realloc(pc, cappc * sizeof(piece_t)); }
                if (npidx + na > cappidx) { cappidx = 2 * (npidx + na) + 1024; pidx = realloc(pidx, cappidx * sizeof(u32)); }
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

/* ------------------------------------------------------------------ pass B */
static int CMIN = 2;
static u32 *cand[2]; static size_t ncand[2];   /* piece indices with c >= CMIN, by orientation, sorted by line */
static i128 *cline[2];                          /* their lines, contiguous for the binary search */
typedef struct { u32 piece; i128 coord; i64 t; } cross_t;
static cross_t *cr; static size_t ncr, capcr;

static int cmp_cand(const void *A, const void *B) {
    i128 a = pc[*(const u32 *)A].line, b = pc[*(const u32 *)B].line;
    return a < b ? -1 : a > b;
}
static void passB_run(const run_t *r) {
    int o = !r->o;                              /* pieces of the other orientation */
    u32 *C = cand[o]; const i128 *Lq = cline[o]; size_t n = ncand[o];
    size_t lo = 0, hi = n;                      /* first piece with line >= r->lo */
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (Lq[mid] < r->lo) lo = mid + 1; else hi = mid; }
    for (size_t i = lo; i < n && Lq[i] <= r->hi; i++) {
        piece_t *P = &pc[C[i]];
        if (r->line < P->a || r->line > P->b) continue;
        if (ncr == capcr) { capcr = capcr ? 2 * capcr : 1 << 16; cr = realloc(cr, capcr * sizeof(cross_t)); }
        cr[ncr++] = (cross_t){C[i], r->line, pass_time(r, P->line)};
    }
}

/* ------------------------------------------------------------------ evaluation */
#define KMAX 64
static i64 best[KMAX]; static i128 bestx[KMAX], besty[KMAX];
static long long hist[KMAX];                  /* evaluated points by pass count */
static FILE *fpts;                            /* points with >= 4 passes */

static int cmp_cr(const void *A, const void *B) {
    const cross_t *a = A, *b = B;
    if (a->piece != b->piece) return a->piece < b->piece ? -1 : 1;
    if (a->coord != b->coord) return a->coord < b->coord ? -1 : 1;
    return a->t < b->t ? -1 : a->t > b->t;
}
static int cmp_i64(const void *A, const void *B) { i64 a = *(const i64 *)A, b = *(const i64 *)B; return a < b ? -1 : a > b; }

static void evaluate_point(const piece_t *P, i128 coord, const cross_t *xs, size_t nx) {
    i64 t[KMAX]; int m = 0;
    for (int q = 0; q < P->c && m < KMAX; q++) t[m++] = pass_time(&part[pidx[P->r0 + q]], coord);
    for (size_t q = 0; q < nx && m < KMAX; q++) t[m++] = xs[q].t;
    qsort(t, m, sizeof(i64), cmp_i64);
    hist[m]++;
    i128 x = P->o ? coord : P->line, y = P->o ? P->line : coord;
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
static void evaluate(void) {
    qsort(cr, ncr, sizeof(cross_t), cmp_cr);
    size_t i = 0;
    for (int o = 0; o < 2; o++) for (size_t ci = 0; ci < ncand[o]; ci++) {
        u32 p = cand[o][ci]; const piece_t *P = &pc[p];
        /* crossings of this piece: binary search the sorted list */
        size_t lo = 0, hi = ncr;
        while (lo < hi) { size_t mid = (lo + hi) / 2; if (cr[mid].piece < p) lo = mid + 1; else hi = mid; }
        size_t s0 = lo, s1 = lo; while (s1 < ncr && cr[s1].piece == p) s1++;
        for (i = s0; i < s1; ) {
            size_t j = i; while (j < s1 && cr[j].coord == cr[i].coord) j++;
            evaluate_point(P, cr[i].coord, &cr[i], j - i);
            i = j;
        }
        /* first non-crossing point each collinear run reaches */
        for (int q = 0; q < P->c; q++) {
            const run_t *R = &part[pidx[P->r0 + q]];
            i128 t = R->dir > 0 ? P->a : P->b;
            for (;;) {
                size_t a = s0, b = s1;              /* is t a crossing coordinate? */
                while (a < b) { size_t mid = (a + b) / 2; if (cr[mid].coord < t) a = mid + 1; else b = mid; }
                if (a < s1 && cr[a].coord == t) t += R->dir; else break;
            }
            if (t >= P->a && t <= P->b) evaluate_point(P, t, NULL, 0);
        }
    }
}

/* ------------------------------------------------------------------ main */
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s N [CMIN=2] [log2W=18] [threads]\n", argv[0]); return 1; }
    N = (u64)strtod(argv[1], NULL);
    if (argc > 2) CMIN = atoi(argv[2]);
    if (argc > 3) LOGW = atoi(argv[3]);
    nthreads = argc > 4 ? atoi(argv[4]) : (int)sysconf(_SC_NPROCESSORS_ONLN) - 1;
    if (nthreads < 1) nthreads = 1;
    W = 1ull << LOGW; HMASK = (W << 2) - 1;
    double t0 = now();

    u64 r = (u64)sqrtl((long double)N) + 2;
    uint8_t *sm = calloc(r + 1, 1);
    bp = xmalloc(sizeof(u32) * (r / 2 + 16));
    for (u64 i = 2; i <= r; i++) if (!sm[i]) { if (i > 2) bp[nbp++] = (u32)i; for (u64 j = i * i; j <= r; j += i) sm[j] = 1; }
    free(sm);
    for (int i = 0; i < QSLOTS; i++) {
        slots[i].pr = xmalloc(sizeof(u32) * SLOTCAP);
        pthread_mutex_init(&slots[i].m, NULL); pthread_cond_init(&slots[i].c, NULL);
    }
    printf("passwalk N=%llu CMIN=%d W=2^%d threads=%d\n", (unsigned long long)N, CMIN, LOGW, nthreads);

    /* pass A */
    ring = xmalloc(sizeof(run_t) * W); sring = xmalloc(sizeof(slim_t) * W);
    head = calloc(HMASK + 1, sizeof(u64));
    walk_reset(); on_run = passA_run;
    run_sieve(walk_prime, t0, "pass A");
    walk_finish(); passA_flush();
    u64 nruns = rid + 1;
    char b1[48], b2[48];
    printf("pass A: %llu runs, end (%s, %s), %zu runs in same-line overlaps  [%.0fs]\n",
           (unsigned long long)nruns, s128(X, b1), s128(Y, b2), npart, now() - t0);
    free(ring); free(sring); free(head);
    printf("same-line overlap pairs by run distance (2^k..2^(k+1)-1):");
    for (int k = 0; k < 64; k++) if (gaphist[k]) printf(" 2^%d:%llu", k, (unsigned long long)gaphist[k]);
    printf("   max distance %llu runs\n", (unsigned long long)gapmax);

    build_pieces(2);
    long long byc[KMAX] = {0};
    for (size_t i = 0; i < npc; i++) byc[pc[i].c < KMAX ? pc[i].c : KMAX - 1]++;
    printf("pieces (same-line overlaps, constant run set): %zu  by collinear count:", npc);
    for (int c = 2; c < KMAX; c++) if (byc[c]) printf(" c=%d:%lld", c, byc[c]);
    printf("\n");
    for (int o = 0; o < 2; o++) {
        cand[o] = xmalloc(sizeof(u32) * (npc + 1));
        for (size_t i = 0; i < npc; i++) if (pc[i].o == o && pc[i].c >= CMIN) cand[o][ncand[o]++] = (u32)i;
        qsort(cand[o], ncand[o], sizeof(u32), cmp_cand);
        cline[o] = xmalloc(sizeof(i128) * (ncand[o] + 1));
        for (size_t i = 0; i < ncand[o]; i++) cline[o][i] = pc[cand[o][i]].line;
    }
    char fn[256];
    snprintf(fn, sizeof fn, "pieces_c3_%.0e.txt", (double)N);
    FILE *fp = fopen(fn, "w");
    fprintf(fp, "# c orientation line a b  start-prime-of-each-run   (pieces covered by >= 3 runs on one line)\n");
    for (size_t i = 0; i < npc; i++) if (pc[i].c >= 3) {
        const piece_t *P = &pc[i]; char b3[48];
        fprintf(fp, "%d %s %s %s %s", P->c, P->o ? "row" : "column", s128(P->line, b1), s128(P->a, b2), s128(P->b, b3));
        for (int q = 0; q < P->c; q++) fprintf(fp, " %lld", (long long)part[pidx[P->r0 + q]].n0);
        fprintf(fp, "\n");
    }
    fclose(fp);
    printf("pieces with c >= 3 written to %s\n", fn);
    snprintf(fn, sizeof fn, "points4_%.0e_cmin%d.txt", (double)N, CMIN);
    fpts = fopen(fn, "w");
    fprintf(fpts, "# passes x y  step-of-each-pass   (points with >= 4 passes among those evaluated)\n");
    if (ncand[0] + ncand[1] == 0) { printf("no pieces with c >= %d: nothing to evaluate\n", CMIN); return 0; }

    /* pass B */
    walk_reset(); on_run = passB_run;
    run_sieve(walk_prime, t0, "pass B");
    walk_finish();
    printf("pass B: %zu crossings of candidate pieces  [%.0fs]\n", ncr, now() - t0);

    evaluate();
    fclose(fpts);
    printf("points with >= 4 passes written to %s\n", fn);
    printf("points evaluated by pass count:");
    for (int m = 1; m < KMAX; m++) if (hist[m]) printf(" %d:%lld", m, hist[m]);
    printf("\n");
    int kfrom = CMIN >= 3 ? 4 : 2;           /* CMIN=3 is exact only for >= 5 passes */
    for (int k = kfrom; k < KMAX; k++) if (best[k])
        printf("a(%d) = %lld   at (%s, %s)\n", k, (long long)best[k], s128(bestx[k], b1), s128(besty[k], b2));
    int top = 0; for (int k = 1; k < KMAX; k++) if (best[k]) top = k;
    if (top < KMAX - 1) printf("no point passed %d times up to N (so a(%d) > N)\n", top + 2, top + 1);
    printf("total %.0fs\n", now() - t0);
    return 0;
}
