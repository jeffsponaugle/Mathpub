// p3s2.c -- exhaustive multiplicity count of n = p^3 + q^3 + r^3, p<=q<=r prime.
//
// The sum range [Nlo, Nhi) is cut into windows of width W = 2^wbits.  Each
// thread takes a chunk of consecutive windows.  For a window it enumerates
// every triple whose sum lands in it (k = largest prime index outer, j middle,
// i = smallest prime inner, so the inner run is over the densest cubes),
// scatters the 32-bit offsets into B = 2^bbits buckets, then finds repeated
// values in each bucket with a two-bitmap filter and an exact check of the
// candidates.
//
// v2: within a chunk, every active (j,k) pair keeps the index of its next i
// (the first i whose sum is >= the current window's lo).  The next window
// resumes each run where the previous one stopped, so no per-window search
// for the start of the i range is needed.
//
// usage: p3s2 Nlo Nhi [-w wbits] [-b bbits] [-t threads] [-r recm] [-o prefix] [-c chunk]
//   writes <prefix>.win  one line per window: W idx lo hi ntrip c2 c3 ... | minvals
//          <prefix>.rec  every value with multiplicity >= recm:  s m
//   existing <prefix>.win lines are read on start-up and those windows skipped.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#ifdef __APPLE__
#include <pthread/qos.h>
#endif

typedef uint64_t u64;
typedef uint32_t u32;
typedef int64_t i64;

#define MAXM 32

#ifdef DUMPSEQ
u32 *dumpseq; size_t ndump;
#endif
static u64 *C;   // prime cubes, C[np] = sentinel
static int np;

static u64 Nlo, Nhi, W;
static int wbits = 40, bbits = 12, vbits, nthreads = 0, recm = 3, chunk = 0;
static u64 wfirst, wlast;      // window index range [wfirst, wlast]
static atomic_ullong next_w;
static unsigned char *wdone;   // windows already in the log
static FILE *fwin, *frec;
static pthread_mutex_t out_mu = PTHREAD_MUTEX_INITIALIZER;
static atomic_ullong g_trip, g_done_w;
static double t_start;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

// first index i in [a, b) with C[i] >= x  (C sorted)
static inline int lb(u64 x, int a, int b) {
    while (a < b) {
        int m = (a + b) >> 1;
        if (C[m] < x) a = m + 1; else b = m;
    }
    return a;
}

typedef struct {
    u32 *buf;          // bucket storage
    size_t bufcap;
    u64 *bstart, *bpos, *bend;  // per bucket
    u64 *bcnt;         // exact per-bucket counts (for retry)
    u32 *cnt32;        // bucket fill counters for the state generator
    u64 *stage;        // staging buffer between generation and scatter
    u64 *seen1, *seen2; // filter bitmaps
    int mbits;
    u32 *cand, *ctmp;
    size_t candcap;
    u64 est_density;   // triples per 2^20 of width, from the previous window (fixed point)
    // per window results
    u64 cnt[MAXM + 1], minv[MAXM + 1];
    u64 *rec; u32 *recmv; size_t nrec, caprec;
    double t_gen, t_proc, t_scat;
    // chunk state (v2)
    int K0, K1, kact;            // k range of the chunk; first k not exhausted
    int *jbase, *jtop, *jlo, *jend;  // per k - K0
    u64 *soff;                   // state offset per k - K0
    u32 *inext;                  // next i per active pair
    size_t kcap, scap;
    int have_state;
} tctx;

// Enumerate all triples with sum in [lo, hi) and scatter offsets (s - L).
// Returns the total number of triples.  If a bucket overflows, the value is
// dropped but counted (bcnt) and *ovf is set.
static inline __attribute__((always_inline)) u64 gen_core(tctx *T, u64 L, u64 lo, u64 hi, int *ovf, const int count_only) {
    const u64 *Cc = C;
    u64 *bpos = T->bpos, *bend = T->bend;
    u32 *buf = T->buf;
    const int vb = vbits;
    u64 total = 0;
    int k0 = lb((lo + 2) / 3, 0, np);           // 3*C[k] >= lo
    int k1 = lb(hi > 16 ? hi - 16 : 0, 0, np);  // C[k] + 16 < hi
    if (k1 > np) k1 = np;
    int ovfl = 0;
    int jlo = -1, jend_raw = -1;
    for (int k = k0; k < k1; k++) {
        u64 ck = Cc[k];
        // jlo: first j with 2*C[j] + ck >= lo
        if (jlo < 0) {
            u64 need = lo > ck ? (lo - ck + 1) / 2 : 0;
            jlo = lb(need, 0, np);
        } else {
            while (jlo > 0 && 2 * Cc[jlo - 1] + ck >= lo) jlo--;
        }
        // jend_raw: first j with C[j] + ck + 8 >= hi
        if (jend_raw < 0) {
            u64 need = hi > ck + 8 ? hi - ck - 8 : 0;
            jend_raw = lb(need, 0, np);
        } else {
            while (jend_raw > 0 && Cc[jend_raw - 1] + ck + 8 >= hi) jend_raw--;
        }
        int jend = jend_raw < k + 1 ? jend_raw : k + 1;
        if (jlo >= jend) continue;
        // initial i pointers for j = jlo
        u64 t = Cc[jlo] + ck;
        int ilo = t >= lo ? 0 : lb(lo - t, 0, jlo + 1);
        int ihi = lb(hi - t, 0, np);
        for (int j = jlo; j < jend; j++) {
            t = Cc[j] + ck;
            while (ilo > 0 && Cc[ilo - 1] + t >= lo) ilo--;
            while (ihi > 0 && Cc[ihi - 1] + t >= hi) ihi--;
            int e = ihi < j + 1 ? ihi : j + 1;
            total += (u64)(e > ilo ? e - ilo : 0);
            if (count_only) continue;
            for (int i = ilo; i < e; i++) {
                u64 off = t + Cc[i] - L;
                u64 b = off >> vb;
                u64 p = bpos[b]++;
                if (p < bend[b]) buf[p] = (u32)off;
                else ovfl = 1;
            }
        }
    }
    *ovf = ovfl;
    return total;
}
static u64 gen_window(tctx *T, u64 L, u64 lo, u64 hi, int *ovf) { return gen_core(T, L, lo, hi, ovf, 0); }
static u64 count_window(tctx *T, u64 L, u64 lo, u64 hi) { int o; return gen_core(T, L, lo, hi, &o, 1); }


// Set up per-pair state for a chunk whose windows cover [lo_a, hi_b).
static void chunk_init(tctx *T, u64 lo_a, u64 hi_b) {
    const u64 *Cc = C;
    int K0 = lb((lo_a + 2) / 3, 0, np);
    int K1 = lb(hi_b > 16 ? hi_b - 16 : 0, 0, np);
    T->K0 = K0; T->K1 = K1; T->kact = K0;
    size_t nk = K1 > K0 ? (size_t)(K1 - K0) : 0;
    if (nk + 1 > T->kcap) {
        T->kcap = nk + 1 + nk / 4;
        free(T->jbase); free(T->jtop); free(T->jlo); free(T->jend); free(T->soff);
        T->jbase = malloc(T->kcap * sizeof(int)); T->jtop = malloc(T->kcap * sizeof(int));
        T->jlo = malloc(T->kcap * sizeof(int)); T->jend = malloc(T->kcap * sizeof(int));
        T->soff = malloc(T->kcap * sizeof(u64));
    }
    u64 tot = 0;
    int jb = -1, jt = -1;
    for (int k = K0; k < K1; k++) {
        u64 ck = Cc[k];
        // jbase: first j with 2*C[j] + ck >= lo_a (non-increasing in k)
        if (jb < 0) jb = lb(lo_a > ck ? (lo_a - ck + 1) / 2 : 0, 0, np);
        else while (jb > 0 && 2 * Cc[jb - 1] + ck >= lo_a) jb--;
        // jtop: first j with C[j] + ck + 8 >= hi_b (non-increasing in k), capped at k+1
        if (jt < 0) jt = lb(hi_b > ck + 8 ? hi_b - ck - 8 : 0, 0, np);
        else while (jt > 0 && Cc[jt - 1] + ck + 8 >= hi_b) jt--;
        int top = jt < k + 1 ? jt : k + 1;
        int x = k - K0;
        T->jbase[x] = jb;
        T->jtop[x] = top;
        T->jlo[x] = jb;
        T->jend[x] = jb;
        T->soff[x] = tot;
        if (top > jb) tot += (u64)(top - jb);
    }
    if (tot + 1 > T->scap) {
        free(T->inext);
        T->scap = tot + 1 + tot / 8;
        T->inext = malloc(T->scap * sizeof(u32));
        if (!T->inext) { fprintf(stderr, "out of memory (state %zu)\n", T->scap); exit(1); }
    }
    // initial next-i for every pair: first i with C[i] + C[j] + ck >= lo_a
    for (int k = K0; k < K1; k++) {
        int x = k - K0, j0 = T->jbase[x], j1 = T->jtop[x];
        if (j1 <= j0) continue;
        u64 ck = Cc[k];
        u32 *st = T->inext + T->soff[x] - j0;
        u64 t = Cc[j0] + ck;
        int ilo = t >= lo_a ? 0 : lb(lo_a - t, 0, j0 + 1);
        for (int j = j0; j < j1; j++) {
            t = Cc[j] + ck;
            while (ilo > 0 && Cc[ilo - 1] + t >= lo_a) ilo--;
            st[j] = (u32)ilo;
        }
    }
    T->have_state = 1;
}

// Generate the window [lo, hi) (the next one after the previous call) from
// the chunk state, scattering offsets s - L.
// Distribute staged offsets into the uniform bucket layout.  Kept separate
// from the branchy pair loop: interleaving the two stalls the scatter stores.
#define STAGE 8192
static inline void scatter_stage(const u64 *stage, size_t n, u32 *cnt, u32 *buf, u32 capb, int vb) {
    for (size_t q = 0; q < n; q++) {
        u64 x = stage[q];
        u32 b = (u32)(x >> vb);
        u32 c = cnt[b];
        buf[(size_t)b * capb + (c < capb ? c : capb - 1)] = (u32)x;
        cnt[b] = c + 1;
    }
}

static u64 gen_window_state(tctx *T, u64 L, u64 lo, u64 hi, u32 capb, int *ovf) {
    const u64 *Cc = C;
    u32 *cnt = T->cnt32;
    u32 *buf = T->buf;
    u64 *stage = T->stage;
    size_t ns = 0;
    const int vb = vbits;
    u64 total = 0;
    int ovfl = 0;
    const int K0 = T->K0, K1 = T->K1;
    // advance past k whose largest sum 3*C[k] is below lo
    while (T->kact < K1 && 3 * Cc[T->kact] < lo) T->kact++;
    for (int k = T->kact; k < K1; k++) {
        u64 ck = Cc[k];
        if (ck + 16 >= hi) break;      // this and all larger k not started yet
        int x = k - K0;
        int top = T->jtop[x], j0 = T->jbase[x];
        int jl = T->jlo[x];
        while (jl < top && 2 * Cc[jl] + ck < lo) jl++;   // exhausted pairs
        int je = T->jend[x];
        while (je < top && Cc[je] + ck + 8 < hi) je++;   // newly started pairs
        T->jlo[x] = jl;
        T->jend[x] = je;
        u32 *st = T->inext + T->soff[x] - j0;
        for (int j = jl; j < je; j++) {
            u64 t = Cc[j] + ck;
            int i = (int)st[j];
            int e = j + 1;
            int i0 = i;
            for (; i < e; i++) {
                u64 sm = t + Cc[i];
                if (sm >= hi) break;
#ifdef DUMPSEQ
                { extern u32 *dumpseq; extern size_t ndump; dumpseq[ndump++] = (u32)(sm - L); }
#endif
#ifndef NOSCATTER
                stage[ns++] = sm - L;
#endif
            }
            total += (u64)(i - i0);
            st[j] = (u32)i;
            // the staging buffer has room for STAGE + one full run (<= j+1 <= np)
            if (ns >= STAGE) {
#ifdef TIMESCAT
                double ta = now();
#endif
                scatter_stage(stage, ns, cnt, buf, capb, vb); ns = 0;
#ifdef TIMESCAT
                T->t_scat += now() - ta;
#endif
            }
        }
    }
    scatter_stage(stage, ns, cnt, buf, capb, vb);
    const u32 B = 1u << bbits;
    for (u32 b = 0; b < B; b++) ovfl |= cnt[b] > capb;
    *ovf = ovfl;
    return total;
}

static inline u32 hsh(u32 x, int mb) { return (x * 0x9E3779B1u) >> (32 - mb); }

static void sort_u32(u32 *a, u32 *tmp, size_t n) {
    // simple LSD radix sort for small/medium arrays (in place via temp)
    if (n < 64) {
        for (size_t i = 1; i < n; i++) {
            u32 v = a[i]; size_t j = i;
            while (j > 0 && a[j - 1] > v) { a[j] = a[j - 1]; j--; }
            a[j] = v;
        }
        return;
    }
    u32 *src = a, *dst = tmp;
    for (int sh = 0; sh < 32; sh += 8) {
        size_t c[256] = {0};
        for (size_t i = 0; i < n; i++) c[(src[i] >> sh) & 255]++;
        size_t s = 0;
        for (int d = 0; d < 256; d++) { size_t x = c[d]; c[d] = s; s += x; }
        for (size_t i = 0; i < n; i++) dst[c[(src[i] >> sh) & 255]++] = src[i];
        u32 *t = src; src = dst; dst = t;
    }
    // 4 passes -> result back in a
}

static void add_rec(tctx *T, u64 s, u32 m) {
    if (T->nrec == T->caprec) {
        T->caprec = T->caprec ? 2 * T->caprec : 1024;
        T->rec = realloc(T->rec, T->caprec * sizeof(u64));
        T->recmv = realloc(T->recmv, T->caprec * sizeof(u32));
    }
    T->rec[T->nrec] = s;
    T->recmv[T->nrec] = m;
    T->nrec++;
}

// Find repeated values in bucket b; update T->cnt / minv / rec.
static void proc_bucket(tctx *T, u64 base, const u32 *x, size_t n) {
    if (n < 2) return;
    const int mb = T->mbits;
    u64 *s1 = T->seen1, *s2 = T->seen2;
    for (size_t i = 0; i < n; i++) {
        u32 h = hsh(x[i], mb);
        u64 bit = 1ull << (h & 63);
        u64 w1 = s1[h >> 6];
        s2[h >> 6] |= w1 & bit;
        s1[h >> 6] = w1 | bit;
    }
    size_t nc = 0;
    u32 *cand = T->cand;
    for (size_t i = 0; i < n; i++) {
        u32 h = hsh(x[i], mb);
        cand[nc] = x[i];
        nc += (s2[h >> 6] >> (h & 63)) & 1;
    }
    size_t words = ((size_t)1 << mb) / 64;
    memset(s1, 0, words * 8);
    memset(s2, 0, words * 8);
    if (nc < 2) return;
    sort_u32(cand, T->ctmp, nc);
    for (size_t i = 0; i < nc;) {
        size_t j = i + 1;
        while (j < nc && cand[j] == cand[i]) j++;
        u32 m = (u32)(j - i);
        if (m >= 2) {
            u64 s = base + (cand[i] & (((u64)1 << vbits) - 1));
            u32 mm = m > MAXM ? MAXM : m;
            T->cnt[mm]++;
            if (!T->minv[mm] || s < T->minv[mm]) T->minv[mm] = s;
            if ((int)m >= recm) add_rec(T, s, m);
        }
        i = j;
    }
}

static void ensure_buf(tctx *T, size_t need) {
    if (need > T->bufcap) {
        free(T->buf);
        T->bufcap = need + need / 8;
        T->buf = malloc(T->bufcap * sizeof(u32));
        if (!T->buf) { fprintf(stderr, "out of memory (%zu)\n", T->bufcap); exit(1); }
    }
}

static void process_window(tctx *T, u64 w) {
    const u64 B = (u64)1 << bbits;
    u64 L = w << wbits, H = L + W;
    u64 lo = L < Nlo ? Nlo : L, hi = H > Nhi ? Nhi : H;
    if (lo >= hi) return;
    double t0 = now();
    // capacity estimate: uniform over buckets, from density of previous window
    u64 est;
    if (T->est_density == 0) est = count_window(T, L, lo, hi);
    else est = (u64)((double)T->est_density * (double)(hi - lo) / (double)(1 << 20));
    u64 per = est / B;
    u64 capb = per + per / 12 + 256;
    int ovf = 0;
    u64 total;
    for (int attempt = 0;; attempt++) {
        if (attempt == 0) {
            ensure_buf(T, capb * B);
            for (u64 b = 0; b < B; b++) {
                T->bstart[b] = T->bpos[b] = b * capb;
                T->bend[b] = (b + 1) * capb;
            }
        } else {
            // exact layout from the counts of the failed attempt
            u64 s = 0;
            for (u64 b = 0; b < B; b++) {
                u64 c = T->bpos[b] - T->bstart[b];
                T->bcnt[b] = c;
            }
            for (u64 b = 0; b < B; b++) {
                T->bstart[b] = T->bpos[b] = s;
                s += T->bcnt[b];
                T->bend[b] = s;
            }
            ensure_buf(T, s);
        }
        if (attempt == 0 && T->have_state) {
            memset(T->cnt32, 0, B * 4);
            total = gen_window_state(T, L, lo, hi, (u32)capb, &ovf);
            for (u64 b = 0; b < B; b++) {
                // uniform layout; on overflow bpos carries the exact count for the retry
                T->bpos[b] = T->bstart[b] + T->cnt32[b];
            }
        } else total = gen_window(T, L, lo, hi, &ovf);
        if (!ovf) break;
        if (attempt > 2) { fprintf(stderr, "repeated overflow in window %llu\n", (unsigned long long)w); exit(1); }
    }
    double t1 = now();
    T->est_density = (u64)((double)total * (double)(1 << 20) / (double)(hi - lo)) + 1;
    // per bucket processing
    memset(T->cnt, 0, sizeof T->cnt);
    memset(T->minv, 0, sizeof T->minv);
    T->nrec = 0;
    u64 maxn = 0;
    for (u64 b = 0; b < B; b++) {
        u64 n = T->bpos[b] - T->bstart[b];
        if (n > maxn) maxn = n;
    }
    if (maxn > T->candcap) {
        free(T->cand); free(T->ctmp);
        T->candcap = maxn + maxn / 4;
        T->cand = malloc(T->candcap * sizeof(u32));
        T->ctmp = malloc(T->candcap * sizeof(u32));
    }
    // choose filter size ~ 16x the typical bucket population (power of 2)
    int mb = 10;
    while (((u64)1 << mb) < 16 * (total / B + 1) && mb < 22) mb++;
    if (mb != T->mbits) {
        free(T->seen1); free(T->seen2);
        T->mbits = mb;
        T->seen1 = calloc(((size_t)1 << mb) / 64, 8);
        T->seen2 = calloc(((size_t)1 << mb) / 64, 8);
    }
    for (u64 b = 0; b < B; b++) {
        u64 n = T->bpos[b] - T->bstart[b];
        proc_bucket(T, L + (b << vbits), T->buf + T->bstart[b], n);
    }
    double t2 = now();
    T->t_gen += t1 - t0;
    T->t_proc += t2 - t1;
    // singletons
    u64 multi = 0;
    for (int m = 2; m <= MAXM; m++) multi += (u64)m * T->cnt[m];
    T->cnt[1] = total - multi;
    // output
    pthread_mutex_lock(&out_mu);
    int maxm = 1;
    for (int m = 2; m <= MAXM; m++) if (T->cnt[m]) maxm = m;
    fprintf(fwin, "W %llu %llu %llu %llu", (unsigned long long)w, (unsigned long long)lo,
            (unsigned long long)hi, (unsigned long long)total);
    for (int m = 2; m <= maxm; m++) fprintf(fwin, " %llu", (unsigned long long)T->cnt[m]);
    fprintf(fwin, " |");
    for (int m = 2; m <= maxm; m++) fprintf(fwin, " %llu", (unsigned long long)T->minv[m]);
    fprintf(fwin, "\n");
    for (size_t r = 0; r < T->nrec; r++)
        fprintf(frec, "%llu %u\n", (unsigned long long)T->rec[r], T->recmv[r]);
    fflush(fwin);
    fflush(frec);
    pthread_mutex_unlock(&out_mu);
    atomic_fetch_add(&g_trip, total);
    atomic_fetch_add(&g_done_w, 1);
}

static void *worker(void *arg) {
    tctx *T = arg;
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
#endif
    const u64 B = (u64)1 << bbits;
    T->bstart = malloc(B * 8); T->bpos = malloc(B * 8);
    T->bend = malloc(B * 8); T->bcnt = malloc(B * 8);
    T->cnt32 = malloc(B * 4);
    T->stage = malloc(sizeof(u64) * (STAGE + (size_t)np + 64));
    for (;;) {
        u64 c = atomic_fetch_add(&next_w, 1);
        u64 wa = wfirst + c * (u64)chunk;
        if (wa > wlast) break;
        u64 wb = wa + chunk - 1;
        if (wb > wlast) wb = wlast;
        T->have_state = 0;
        for (u64 w = wa; w <= wb; w++) {
            if (wdone[w - wfirst]) { T->have_state = 0; continue; }
            if (!T->have_state) {
                u64 la = w << wbits, lo_a = la < Nlo ? Nlo : la;
                u64 hb = (wb + 1) << wbits, hi_b = hb > Nhi || hb == 0 ? Nhi : hb;
                chunk_init(T, lo_a, hi_b);
            }
            process_window(T, w);
        }
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: p3s Nlo Nhi [-w wbits] [-b bbits] [-t threads] [-r recm] [-o prefix]\n");
        return 1;
    }
    Nlo = (u64)strtold(argv[1], 0);
    Nhi = (u64)strtold(argv[2], 0);
    const char *prefix = "p3s";
    for (int a = 3; a < argc; a++) {
        if (!strcmp(argv[a], "-w")) wbits = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-b")) bbits = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-t")) nthreads = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-r")) recm = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-o")) prefix = argv[++a];
        else if (!strcmp(argv[a], "-c")) chunk = atoi(argv[++a]);
    }
    if (Nhi > 6000000000000000000ull) { fprintf(stderr, "Nhi too large\n"); return 1; }
    vbits = wbits - bbits;
    if (vbits > 32 || vbits < 8) { fprintf(stderr, "need 8 <= wbits-bbits <= 32\n"); return 1; }
    W = (u64)1 << wbits;
    if (!nthreads) nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    // primes up to cbrt(Nhi)
    u64 pm = 2;
    while ((pm + 1) * (pm + 1) * (pm + 1) < Nhi) pm++;
    pm += 1;
    char *comp = calloc(pm + 1, 1);
    C = malloc(sizeof(u64) * (pm + 2));
    for (u64 i = 2; i <= pm; i++) {
        if (comp[i]) continue;
        C[np++] = i * i * i;
        for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
    }
    C[np] = ~0ull >> 2;  // sentinel
    free(comp);
    wfirst = Nlo >> wbits;
    wlast = (Nhi - 1) >> wbits;
    u64 nw = wlast - wfirst + 1;
    // resume
    char fn[1024];
    snprintf(fn, sizeof fn, "%s.win", prefix);
    wdone = calloc(nw, 1);
    u64 nskip = 0;
    FILE *f = fopen(fn, "r");
    if (f) {
        char line[4096];
        while (fgets(line, sizeof line, f)) {
            unsigned long long w, llo, lhi;
            if (sscanf(line, "W %llu %llu %llu", &w, &llo, &lhi) == 3 && w >= wfirst && w <= wlast) {
                // only a window with exactly the same bounds counts as done
                u64 L = (u64)w << wbits, elo = L < Nlo ? Nlo : L, ehi = L + W > Nhi ? Nhi : L + W;
                if (llo == elo && lhi == ehi) {
                    if (!wdone[w - wfirst]) nskip++;
                    wdone[w - wfirst] = 1;
                }
            }
        }
        fclose(f);
    }
    fwin = fopen(fn, "a");
    snprintf(fn, sizeof fn, "%s.rec", prefix);
    frec = fopen(fn, "a");
    fprintf(stderr, "p3s2: [%llu, %llu) primes<=%llu np=%d W=2^%d B=2^%d windows=%llu (skip %llu) threads=%d\n",
            (unsigned long long)Nlo, (unsigned long long)Nhi, (unsigned long long)pm, np, wbits, bbits,
            (unsigned long long)nw, (unsigned long long)nskip, nthreads);
    if (chunk <= 0) {
        // enough chunks for load balance, but long enough to amortize chunk_init
        u64 c = nw / (8 * (u64)nthreads);
        chunk = c < 1 ? 1 : c > 64 ? 64 : (int)c;
    }
    fprintf(stderr, "p3s2: chunk = %d windows\n", chunk);
    atomic_store(&next_w, 0);
#ifdef DUMPSEQ
    dumpseq = malloc(sizeof(u32) * 400000000ull);
#endif
    t_start = now();
    pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    tctx *T = calloc(nthreads, sizeof(tctx));
    for (int i = 0; i < nthreads; i++) {
        pthread_create(&th[i], 0, worker, &T[i]);
    }
    // progress
    for (;;) {
        int alive = 0;
        for (int i = 0; i < 20; i++) {
            usleep(100000);
            if (atomic_load(&g_done_w) + nskip >= nw) break;
        }
        u64 d = atomic_load(&g_done_w);
        if (d + nskip >= nw) break;
        double el = now() - t_start;
        fprintf(stderr, "\r  %llu/%llu windows  %.3e triples  %.1fs  %.2f Gtrip/s   ",
                (unsigned long long)(d + nskip), (unsigned long long)nw,
                (double)atomic_load(&g_trip), el, atomic_load(&g_trip) / el / 1e9);
        (void)alive;
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], 0);
    double el = now() - t_start;
    double tg = 0, tp = 0;
    for (int i = 0; i < nthreads; i++) { tg += T[i].t_gen; tp += T[i].t_proc; }
#ifdef TIMESCAT
    { double ts = 0; for (int i = 0; i < nthreads; i++) ts += T[i].t_scat; fprintf(stderr, "\nscatter part of gen: %.2fs\n", ts); }
#endif
    fprintf(stderr, "\ndone: %llu triples in %.2fs (%.2f Gtrip/s); thread-sum gen %.1fs proc %.1fs; %.2f ns/trip/thread\n",
            (unsigned long long)atomic_load(&g_trip), el, atomic_load(&g_trip) / el / 1e9, tg, tp,
            (tg + tp) / (double)atomic_load(&g_trip) * 1e9);
    fclose(fwin);
    fclose(frec);
#ifdef DUMPSEQ
    {
        // replay the generated offset sequence through a bare scatter
        for (int bb = 9; bb <= 13; bb++) {
            u32 B = 1u << bb; size_t n = ndump, cap = n / B + n / B / 4 + 1024;
            u32 *bf = malloc(cap * B * 4), *cn = calloc(B, 4);
            memset(bf, 0, cap * B * 4);
            int sh = wbits - bb;
            double best = 1e9;
            for (int rep = 0; rep < 3; rep++) {
                memset(cn, 0, B * 4);
                double t0 = now();
                for (size_t i = 0; i < n; i++) { u32 x = dumpseq[i]; u32 b = x >> sh; u32 c = cn[b]; bf[(size_t)b * cap + c] = x; cn[b] = c + 1; }
                double t = now() - t0; if (t < best) best = t;
            }
            // same, shuffled order
            fprintf(stderr, "replay B=2^%d: %.2f ns/elem (n=%zu)\n", bb, best / n * 1e9, n);
            free(bf); free(cn);
        }
        size_t same = 0; for (size_t i = 1; i < ndump; i++) same += (dumpseq[i] >> (wbits-12)) == (dumpseq[i-1] >> (wbits-12));
        fprintf(stderr, "consecutive same bucket (B=2^12): %.1f%%\n", 100.0 * same / ndump);
    }
#endif
    return 0;
}
