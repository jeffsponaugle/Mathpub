// Steps of a 3D prime walk with a periodic heading cycle that pass over an already-passed point.
//
// Walk: start at the origin; run k (k >= 0) covers steps p_k .. p_(k+1) - 1 (run 0 is step 1) and
// heads CYCLE[k mod L]; step n moves n units.  Step n covers the lattice points from its start
// (excluded) to its end (included); the origin is not counted.  Output: every step n that passes
// over a point some earlier step already passed over, i.e. the sequence a(k) of crossings.py.
//
// Method (exact, no assumption on how far apart in time two runs are): runs that do not move along
// axis c keep coordinate c fixed.  A "c-layer" is the block of runs between two consecutive c-runs;
// all its runs share one value of c.  With 90-degree turns and at most two runs per layer, two runs
// of one layer meet only at their common corner, which the convention excludes.  So two runs that
// share a point (a crossing, or a retrace along one line) lie in different c-layers with equal
// values of c, where c is an axis neither run moves along.
//   Pass 1 walks the runs and collects every layer value per axis; equal values are found by a
//   radix sort.  (log2passes > 0 splits this by a hash of the value, to bound memory.)
//   Pass 2 walks again and keeps the runs of layers whose value repeats; every pair of runs from
//   two such layers is then tested exactly.
// Build: clang -O3 -mcpu=native -I/opt/homebrew/include crossings3d.c -L/opt/homebrew/lib -lprimesieve -o crossings3d
// Usage: ./crossings3d N CYCLE [log2passes] [name]     e.g. ./crossings3d 1e10 +y+x-z-y-x+z 0 RD
// Writes b_crossings_<name>_<N>.txt (k a(k)) and crossings_<name>_<N>.txt (one line per event).
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <primesieve.h>

static int L, AX[64], SG[64];
static uint64_t N;

typedef struct { int64_t s[3], n0, n1, len; uint64_t k; int ax, sg; } run_t;
typedef struct { int64_t v; uint64_t id; int c, nr; run_t r[2]; } layer_t;
typedef struct { int64_t *a; size_t n, cap; } vec;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void *xrealloc(void *p, size_t n) { p = realloc(p, n); if (!p) { perror("realloc"); exit(1); } return p; }
static void push(vec *v, int64_t x) {
    if (v->n == v->cap) { v->cap = v->cap ? 2 * v->cap : 1 << 16; v->a = xrealloc(v->a, v->cap * sizeof *v->a); }
    v->a[v->n++] = x;
}
static inline uint64_t mix(uint64_t h) {
    h ^= h >> 31; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 29; h *= 0x94D049BB133111EBULL; h ^= h >> 32;
    return h;
}
static int cmp_i64(const void *x, const void *y) { int64_t a = *(const int64_t *)x, b = *(const int64_t *)y; return (a > b) - (a < b); }
static int in_sorted(const int64_t *a, size_t n, int64_t x) {
    size_t lo = 0, hi = n;
    while (lo < hi) { size_t m = (lo + hi) / 2; if (a[m] < x) lo = m + 1; else hi = m; }
    return lo < n && a[lo] == x;
}
// LSD radix sort as unsigned keys: equal values end up adjacent, which is all pass 1 needs
static void radix_sort(uint64_t *a, uint64_t *tmp, size_t n) {
    static size_t cnt[65536];
    for (int pass = 0; pass < 4; pass++) {
        const int sh = 16 * pass;
        memset(cnt, 0, sizeof cnt);
        for (size_t i = 0; i < n; i++) cnt[(a[i] >> sh) & 0xFFFF]++;
        size_t s = 0;
        for (int d = 0; d < 65536; d++) { size_t t = cnt[d]; cnt[d] = s; s += t; }
        for (size_t i = 0; i < n; i++) tmp[cnt[(a[i] >> sh) & 0xFFFF]++] = a[i];
        uint64_t *t = a; a = tmp; tmp = t;
    }
}

static layer_t *LY; static size_t nLY, capLY;

// mode 1: collect the value of every c-layer whose hash falls in partition q.
// mode 2: keep the runs of every c-layer whose value is in dup[c].
static uint64_t walk(int mode, int bits, uint64_t q, vec vals[3], const vec dup[3]) {
    primesieve_iterator it; primesieve_init(&it);
    uint64_t p = primesieve_next_prime(&it), n0 = 1, k = 0;
    int64_t cur[3] = {0, 0, 0};
    uint64_t lid[3] = {0, 0, 0};
    int open[3] = {0, 0, 0};
    long keep[3] = {-1, -1, -1};
    for (;;) {
        const uint64_t n1 = p - 1 < N ? p - 1 : N;
        const int h = (int)(k % (uint64_t)L), a = AX[h], sg = SG[h];
        const int64_t len = (int64_t)((n0 + n1) * (n1 - n0 + 1) / 2);
        for (int c = 0; c < 3; c++) {
            if (c == a) { if (open[c]) lid[c]++; open[c] = 0; keep[c] = -1; continue; }
            if (!open[c]) {                       // first run of a new c-layer: its value is cur[c]
                open[c] = 1;
                if (mode == 1) {
                    if (!bits || (mix((uint64_t)cur[c] * 0x9E3779B97F4A7C15ULL + (uint64_t)c) >> (64 - bits)) == q)
                        push(&vals[c], cur[c]);
                } else if (in_sorted(dup[c].a, dup[c].n, cur[c])) {
                    if (nLY == capLY) { capLY = capLY ? 2 * capLY : 4096; LY = xrealloc(LY, capLY * sizeof *LY); }
                    LY[nLY] = (layer_t){ .v = cur[c], .id = lid[c], .c = c, .nr = 0 };
                    keep[c] = (long)nLY++;
                }
            }
            if (keep[c] >= 0) {
                layer_t *ly = &LY[keep[c]];
                if (ly->nr == 2) { fprintf(stderr, "a layer holds more than two runs; this cycle is not supported\n"); exit(1); }
                run_t *r = &ly->r[ly->nr++];
                memcpy(r->s, cur, sizeof cur);
                r->n0 = (int64_t)n0; r->n1 = (int64_t)n1; r->len = len; r->k = k; r->ax = a; r->sg = sg;
            }
        }
        cur[a] += sg > 0 ? len : -len;
        k++;
        if (n1 >= N) break;
        n0 = p;
        p = primesieve_next_prime(&it);
    }
    primesieve_free_iterator(&it);
    return k;
}

// the step of run r that covers the point t units past the run's start (1 <= t <= len)
static int64_t step_at(const run_t *r, int64_t t) {
    int64_t lo = r->n0, hi = r->n1;
    while (lo < hi) { int64_t m = lo + (hi - lo) / 2; if ((r->n0 + m) * (m - r->n0 + 1) / 2 >= t) hi = m; else lo = m + 1; }
    return lo;
}
static void covered(const run_t *r, int64_t *lo, int64_t *hi) {
    const int64_t s = r->s[r->ax];
    if (r->sg > 0) { *lo = s + 1; *hi = s + r->len; } else { *lo = s - r->len; *hi = s - 1; }
}

typedef struct { int64_t P[3]; uint64_t k; int64_t n; } pass_t;          // run k passes P at step n
typedef struct { uint64_t i, k; int a; int64_t P0[3]; int64_t lo, hi, nlo, nhi, m; } retr_t;
static pass_t *PS; static size_t nPS, capPS;
static retr_t *RT; static size_t nRT, capRT;
static void add_pass(const int64_t P[3], const run_t *r, int64_t n) {
    if (nPS == capPS) { capPS = capPS ? 2 * capPS : 4096; PS = xrealloc(PS, capPS * sizeof *PS); }
    memcpy(PS[nPS].P, P, sizeof PS[nPS].P); PS[nPS].k = r->k; PS[nPS].n = n; nPS++;
}

static int cmp_layer(const void *x, const void *y) {
    const layer_t *a = x, *b = y;
    if (a->c != b->c) return a->c - b->c;
    if (a->v != b->v) return a->v < b->v ? -1 : 1;
    return (a->id > b->id) - (a->id < b->id);
}
static int cmp_pass(const void *x, const void *y) {
    const pass_t *a = x, *b = y;
    for (int i = 0; i < 3; i++) if (a->P[i] != b->P[i]) return a->P[i] < b->P[i] ? -1 : 1;
    return (a->k > b->k) - (a->k < b->k);
}
static int cmp_retr(const void *x, const void *y) {
    const retr_t *a = x, *b = y;
    if (a->i != b->i) return a->i < b->i ? -1 : 1;
    return (a->k > b->k) - (a->k < b->k);
}
typedef struct { int64_t n, m; int64_t P[3]; uint64_t i, k; int retrace; } event_t;
static int cmp_event(const void *x, const void *y) {
    const event_t *a = x, *b = y;
    return (a->n > b->n) - (a->n < b->n);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s N CYCLE [log2passes] [name]   (CYCLE like +y+x-z-y-x+z)\n", argv[0]); return 1; }
    N = (uint64_t)strtod(argv[1], NULL);
    const char *cyc = argv[2];
    const int bits = argc > 3 ? atoi(argv[3]) : 0;
    const char *name = argc > 4 ? argv[4] : "out";
    for (size_t i = 0; cyc[i]; i += 2) {
        if ((cyc[i] != '+' && cyc[i] != '-') || cyc[i + 1] < 'x' || cyc[i + 1] > 'z' || L == 64) { fprintf(stderr, "bad cycle %s\n", cyc); return 1; }
        SG[L] = cyc[i] == '-' ? -1 : 1; AX[L] = cyc[i + 1] - 'x'; L++;
    }
    // the method needs perpendicular consecutive headings and at most two runs between c-runs
    for (int i = 0; i < L; i++)
        if (AX[i] == AX[(i + 1) % L]) { fprintf(stderr, "consecutive headings must be perpendicular\n"); return 1; }
    for (int c = 0; c < 3; c++) {
        int any = 0, gap = 0, worst = 0;
        for (int i = 0; i < 2 * L; i++) { if (AX[i % L] == c) { any = 1; gap = 0; } else if (++gap > worst) worst = gap; }
        if (!any || worst > 2) { fprintf(stderr, "every axis must recur with at most two runs in between (axis %c)\n", 'x' + c); return 1; }
    }
    const double t0 = now();
    // pass 1: repeated layer values per axis
    const double est = N > 100 ? (double)N / (log((double)N) - 1.1) : 64;    // ~ pi(N)
    vec vals[3] = {{0}}, dup[3] = {{0}};
    uint64_t *tmp = NULL; size_t tmpcap = 0, nlayers = 0;
    uint64_t runs = 0;
    for (uint64_t q = 0; q < (1ULL << bits); q++) {
        for (int c = 0; c < 3; c++) {
            vals[c].n = 0;
            size_t want = (size_t)(est / 3 / (double)(1ULL << bits) * 1.1) + 4096;
            if (vals[c].cap < want) { vals[c].cap = want; vals[c].a = xrealloc(vals[c].a, want * sizeof *vals[c].a); }
        }
        runs = walk(1, bits, q, vals, NULL);
        for (int c = 0; c < 3; c++) {
            vec *v = &vals[c];
            if (v->n > tmpcap) { tmpcap = v->n; tmp = xrealloc(tmp, tmpcap * sizeof *tmp); }
            radix_sort((uint64_t *)v->a, tmp, v->n);
            for (size_t i = 1; i < v->n; i++)
                if (v->a[i] == v->a[i - 1] && (i < 2 || v->a[i - 1] != v->a[i - 2])) push(&dup[c], v->a[i]);
            nlayers += v->n;
        }
        fprintf(stderr, "pass 1 part %llu/%llu: %llu runs, repeated layer values x %zu, y %zu, z %zu [%.0fs]\n",
                (unsigned long long)q + 1, 1ULL << bits, (unsigned long long)runs, dup[0].n, dup[1].n, dup[2].n, now() - t0);
    }
    for (int c = 0; c < 3; c++) { free(vals[c].a); qsort(dup[c].a, dup[c].n, sizeof *dup[c].a, cmp_i64); }
    free(tmp);
    // pass 2: runs of the layers whose value repeats, then exact tests of every pair
    walk(2, 0, 0, NULL, dup);
    qsort(LY, nLY, sizeof *LY, cmp_layer);
    size_t pairs = 0;
    for (size_t g = 0; g < nLY;) {
        size_t e = g;
        while (e < nLY && LY[e].c == LY[g].c && LY[e].v == LY[g].v) e++;
        for (size_t A = g; A < e; A++) for (size_t B = A + 1; B < e; B++) {
            const int c = LY[A].c;
            for (int u = 0; u < LY[A].nr; u++) for (int w = 0; w < LY[B].nr; w++) {
                const run_t *r1 = &LY[A].r[u], *r2 = &LY[B].r[w];      // r1 is the earlier run
                int64_t lo1, hi1, lo2, hi2;
                covered(r1, &lo1, &hi1); covered(r2, &lo2, &hi2);
                pairs++;
                if (r1->ax != r2->ax) {                                 // perpendicular: a crossing?
                    const int a1 = r1->ax, a2 = r2->ax;
                    int64_t P[3]; P[a1] = r2->s[a1]; P[a2] = r1->s[a2]; P[c] = LY[A].v;
                    if (lo1 <= P[a1] && P[a1] <= hi1 && lo2 <= P[a2] && P[a2] <= hi2) {
                        add_pass(P, r1, step_at(r1, llabs(P[a1] - r1->s[a1])));
                        add_pass(P, r2, step_at(r2, llabs(P[a2] - r2->s[a2])));
                    }
                } else {                                                // parallel: the same line?
                    const int a = r1->ax, b = 3 - a - c;
                    const int64_t lo = lo1 > lo2 ? lo1 : lo2, hi = hi1 < hi2 ? hi1 : hi2;
                    if (r1->s[b] == r2->s[b] && lo <= hi) {
                        if (nRT == capRT) { capRT = capRT ? 2 * capRT : 64; RT = xrealloc(RT, capRT * sizeof *RT); }
                        retr_t *t = &RT[nRT++];
                        t->i = r1->k; t->k = r2->k; t->a = a; t->lo = lo; t->hi = hi;
                        memcpy(t->P0, r2->s, sizeof t->P0); t->P0[a] = lo;
                        const int64_t na = step_at(r2, llabs(lo - r2->s[a])), nb = step_at(r2, llabs(hi - r2->s[a]));
                        t->nlo = na < nb ? na : nb; t->nhi = na < nb ? nb : na;
                        t->m = step_at(r1, llabs((r1->sg > 0 ? lo : hi) - r1->s[a]));
                    }
                }
            }
        }
        g = e;
    }
    // a retrace is seen from both of its fixed coordinates: keep one copy
    qsort(RT, nRT, sizeof *RT, cmp_retr);
    size_t nr = 0;
    for (size_t i = 0; i < nRT; i++) if (!nr || RT[nr - 1].i != RT[i].i || RT[nr - 1].k != RT[i].k) RT[nr++] = RT[i];
    nRT = nr;
    // passes per point: every pass after the first is a crossing step
    qsort(PS, nPS, sizeof *PS, cmp_pass);
    event_t *EV = NULL; size_t nEV = 0, capEV = 0, npoints = 0, triple = 0;
    for (size_t g = 0; g < nPS;) {
        size_t e = g;
        while (e < nPS && !memcmp(PS[e].P, PS[g].P, sizeof PS[g].P)) e++;
        size_t first = g, cnt = 0;                        // distinct runs; earliest step first
        for (size_t i = g; i < e; i++) if (i == g || PS[i].k != PS[i - 1].k) { cnt++; if (PS[i].n < PS[first].n) first = i; }
        npoints++;
        if (cnt > 2) triple++;
        for (size_t i = g; i < e; i++) {
            if (i == first || (i > g && PS[i].k == PS[i - 1].k)) continue;
            if (nEV == capEV) { capEV = capEV ? 2 * capEV : 4096; EV = xrealloc(EV, capEV * sizeof *EV); }
            EV[nEV++] = (event_t){ .n = PS[i].n, .m = PS[first].n, .P = {PS[i].P[0], PS[i].P[1], PS[i].P[2]},
                                   .i = PS[first].k, .k = PS[i].k, .retrace = 0 };
        }
        g = e;
    }
    for (size_t r = 0; r < nRT; r++) for (int64_t n = RT[r].nlo; n <= RT[r].nhi; n++) {
        if (nEV == capEV) { capEV = capEV ? 2 * capEV : 4096; EV = xrealloc(EV, capEV * sizeof *EV); }
        EV[nEV++] = (event_t){ .n = n, .m = RT[r].m, .P = {RT[r].P0[0], RT[r].P0[1], RT[r].P0[2]}, .i = RT[r].i, .k = RT[r].k, .retrace = 1 };
    }
    qsort(EV, nEV, sizeof *EV, cmp_event);
    // output
    char fb[256], fd[256];
    snprintf(fb, sizeof fb, "b_crossings_%s_%s.txt", name, argv[1]);
    snprintf(fd, sizeof fd, "crossings_%s_%s.txt", name, argv[1]);
    FILE *B = fopen(fb, "w"), *D = fopen(fd, "w");
    if (!B || !D) { perror("fopen"); return 1; }
    fprintf(D, "# cycle %s, steps n <= %llu; step n passes over a point first passed by step m\n", cyc, (unsigned long long)N);
    fprintf(D, "# n  m  point  runs(earlier,later)  runs_apart   (retrace: the later run runs back along the earlier run's line)\n");
    size_t terms = 0, dec[24] = {0}, apart_max = 0, apart_min = (size_t)-1;
    int64_t last = -1;
    for (size_t i = 0; i < nEV; i++) {
        const event_t *v = &EV[i];
        fprintf(D, "%lld %lld (%lld, %lld, %lld) %llu,%llu %llu%s\n", (long long)v->n, (long long)v->m,
                (long long)v->P[0], (long long)v->P[1], (long long)v->P[2], (unsigned long long)v->i,
                (unsigned long long)v->k, (unsigned long long)(v->k - v->i), v->retrace ? " retrace" : "");
        if (!v->retrace) { size_t ap = v->k - v->i; if (ap > apart_max) apart_max = ap; if (ap < apart_min) apart_min = ap; }
        if (v->n != last) {
            terms++; last = v->n;
            fprintf(B, "%zu %lld\n", terms, (long long)v->n);
            int d = 0;                                                       // smallest d with n <= 10^d
            for (int64_t pw = 1; pw < v->n; pw *= 10) d++;
            dec[d]++;
        }
    }
    fclose(B); fclose(D);
    printf("cycle %s, N = %s: %llu runs, %zu layer values, %zu candidate layers, %zu run pairs tested\n",
           cyc, argv[1], (unsigned long long)runs, nlayers, nLY, pairs);
    printf("%zu crossing points (%zu passed 3+ times), %zu retraced lines, %zu terms; runs apart at crossings %zu..%zu\n",
           npoints, triple, nRT, terms, nEV ? apart_min : 0, apart_max);
    size_t cum = 0;
    for (int d = 0; d < 24; d++) if (dec[d] || cum) { cum += dec[d]; printf("  n <= 10^%d: %zu terms (+%zu)\n", d, cum, dec[d]); if (cum == terms) break; }
    for (size_t r = 0; r < nRT; r++)
        printf("  retrace: runs %llu,%llu on a line along %c, steps %lld..%lld\n", (unsigned long long)RT[r].i,
               (unsigned long long)RT[r].k, 'x' + RT[r].a, (long long)RT[r].nlo, (long long)RT[r].nhi);
    printf("wrote %s and %s [%.0fs]\n", fb, fd, now() - t0);
    return 0;
}
