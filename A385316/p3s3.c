// p3s3.c -- exhaustive multiplicity count of n = p^3 + q^3 + r^3, p<=q<=r prime.
//
// The sum range [Nlo, Nhi) is cut into windows of width W = 2^wbits; each
// thread takes chunks of consecutive windows.  For a window, every triple
// with sum in the window is generated (k = index of the largest prime outer,
// j middle, i = smallest prime inner: the inner run is over the densest
// cubes), its offset s - L is scattered into B1 = 2^bbits level-1 buckets,
// and each bucket is split once more in cache and checked for repeated
// values with a two-bitmap filter plus an exact count of the candidates.
//
// Generation keeps, for every active (j,k) pair of the chunk, the index of
// its next i, so a window resumes each run where the previous window
// stopped.  Runs are emitted 8 cubes at a time with NEON compares (no
// data-dependent branch for runs shorter than 8) into a small staging
// buffer, which a tight loop then scatters into the buckets.
//
// usage: p3s3 Nlo Nhi [-w wbits] [-b bbits] [-t threads] [-r recm] [-o prefix] [-c chunk]
//   <prefix>.win  one line per window: W idx lo hi ntrip c2 c3 ... | min2 min3 ...
//                 (cm = number of values with exactly m representations,
//                  minm = smallest such value in the window)
//   <prefix>.rec  every value with >= recm representations:  s m
//   windows already present in <prefix>.win (same bounds) are skipped.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>
#include <arm_neon.h>
#ifdef __APPLE__
#include <pthread/qos.h>
#endif

typedef uint64_t u64;
typedef uint32_t u32;

#define MAXM 32
#define STAGE 8192        // staged offsets per scatter batch
#define SUBTARGET 8192    // level-2 sub-bucket population target
#define CPAD 16           // sentinel cubes after the last prime

static u64 *C;   // prime cubes, padded with CPAD sentinels
static int np;

static u64 Nlo, Nhi, W;
static int wbits = 40, bbits = 9, vbits, nthreads = 0, recm = 3, chunk = 0;
static u64 wfirst, wlast;
static atomic_ullong next_c;
static unsigned char *wdone;
static FILE *fwin, *frec;
static pthread_mutex_t out_mu = PTHREAD_MUTEX_INITIALIZER;
static atomic_ullong g_trip, g_done_w;
static double t_start;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

// first index i in [a, b) with C[i] >= x
static inline int lb(u64 x, int a, int b) {
    while (a < b) {
        int m = (a + b) >> 1;
        if (C[m] < x) a = m + 1; else b = m;
    }
    return a;
}

typedef struct {
    // level-1 buckets
    u32 *buf;
    size_t bufcap;
    u64 *bstart, *bpos, *bend;
    u32 *cnt32;
    u64 *stage;
    u64 *spill;        // offsets that did not fit their bucket's region
    size_t nspill, spillcap;
    u32 *spx, *spstart; // spill grouped by bucket
    size_t spxcap;
    u64 est_density;   // triples per 2^20 of width seen in the previous window
    // level-2 / filter
    u32 *tmp2;
    size_t tmp2cap;
    u32 *h2;
    u64 *seen1, *seen2;
    int mbits;
    u32 *cand, *ctmp;
    size_t candcap;
    // per-window results
    u64 cnt[MAXM + 1], minv[MAXM + 1];
    u64 *rec; u32 *recmv; size_t nrec, caprec;
    double t_gen, t_proc, t_init, t_scat_dummy;
    u64 n_spill_tot;
    // chunk state
    int K0, K1, kact;
    int *jbase, *jtop, *jlo, *jend;
    u64 *soff;
    u32 *inext;
    size_t kcap, scap;
    int have_state;
} tctx;

// ---------------------------------------------------------------------------
// Reference generator (searches the start of every run).  Used to size the
// first window of a thread and to refill a window whose buckets overflowed.
static u64 gen_walk(tctx *T, u64 L, u64 lo, u64 hi, int count_only, int *ovf) {
    const u64 *Cc = C;
    u64 *bpos = T->bpos, *bend = T->bend;
    u32 *buf = T->buf;
    const int vb = vbits;
    u64 total = 0;
    int ovfl = 0;
    int k0 = lb((lo + 2) / 3, 0, np);
    int k1 = lb(hi > 16 ? hi - 16 : 0, 0, np);
    int jlo = -1, jend_raw = -1;
    for (int k = k0; k < k1; k++) {
        u64 ck = Cc[k];
        if (jlo < 0) jlo = lb(lo > ck ? (lo - ck + 1) / 2 : 0, 0, np);
        else while (jlo > 0 && 2 * Cc[jlo - 1] + ck >= lo) jlo--;
        if (jend_raw < 0) jend_raw = lb(hi > ck + 8 ? hi - ck - 8 : 0, 0, np);
        else while (jend_raw > 0 && Cc[jend_raw - 1] + ck + 8 >= hi) jend_raw--;
        int jend = jend_raw < k + 1 ? jend_raw : k + 1;
        if (jlo >= jend) continue;
        u64 t = Cc[jlo] + ck;
        int ilo = t >= lo ? 0 : lb(lo - t, 0, jlo + 1);
        int ihi = lb(hi - t, 0, np);
        for (int j = jlo; j < jend; j++) {
            t = Cc[j] + ck;
            while (ilo > 0 && Cc[ilo - 1] + t >= lo) ilo--;
            while (ihi > 0 && Cc[ihi - 1] + t >= hi) ihi--;
            int e = ihi < j + 1 ? ihi : j + 1;
            if (e <= ilo) continue;
            total += (u64)(e - ilo);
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
    if (ovf) *ovf = ovfl;
    return total;
}

// ---------------------------------------------------------------------------
// Chunk state: for k in [K0,K1) the pairs j in [jbase[k], jtop[k]) that can
// be active anywhere in [lo_a, hi_b); inext = first i with sum >= lo_a.
static void chunk_init(tctx *T, u64 lo_a, u64 hi_b) {
    double t0 = now();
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
        if (jb < 0) jb = lb(lo_a > ck ? (lo_a - ck + 1) / 2 : 0, 0, np);
        else while (jb > 0 && 2 * Cc[jb - 1] + ck >= lo_a) jb--;
        if (jt < 0) jt = lb(hi_b > ck + 8 ? hi_b - ck - 8 : 0, 0, np);
        else while (jt > 0 && Cc[jt - 1] + ck + 8 >= hi_b) jt--;
        int top = jt < k + 1 ? jt : k + 1;
        int x = k - K0;
        T->jbase[x] = jb; T->jtop[x] = top;
        T->jlo[x] = jb; T->jend[x] = jb;
        T->soff[x] = tot;
        if (top > jb) tot += (u64)(top - jb);
    }
    if (tot + 1 > T->scap) {
        free(T->inext);
        T->scap = tot + 1 + tot / 8;
        T->inext = malloc(T->scap * sizeof(u32));
        if (!T->inext) { fprintf(stderr, "out of memory (state %zu)\n", T->scap); exit(1); }
    }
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
    T->t_init += now() - t0;
}

// Distribute staged offsets into the uniform level-1 layout (capb per bucket).
#ifdef TIMESCAT
static __thread double tl_scat;
#endif
static void spill_grow(tctx *T) {
    T->spillcap = T->spillcap ? 2 * T->spillcap : 1 << 16;
    T->spill = realloc(T->spill, T->spillcap * sizeof(u64));
    if (!T->spill) { fprintf(stderr, "out of memory (spill)\n"); exit(1); }
}

static inline void scatter_stage(tctx *T, const u64 *stage, size_t n, u32 *cnt, u32 *buf, u32 capb, int vb) {
#ifdef TIMESCAT
    double ta = now();
#endif
    for (size_t q = 0; q < n; q++) {
        u64 x = stage[q];
        u32 b = (u32)(x >> vb);
        u32 c = cnt[b];
        if (__builtin_expect(c < capb, 1)) buf[(size_t)b * capb + c] = (u32)x;
        else {
            if (T->nspill == T->spillcap) spill_grow(T);
            T->spill[T->nspill++] = x;
        }
        cnt[b] = c + 1;
    }
#ifdef TIMESCAT
    tl_scat += now() - ta;
#endif
}

// Generate the window [lo, hi) following the previous one, from the chunk state.
static u64 gen_state(tctx *T, u64 L, u64 lo, u64 hi, u32 capb) {
    const u64 *Cc = C;
    u32 *cnt = T->cnt32;
    u32 *buf = T->buf;
    u64 *stage = T->stage;
    size_t ns = 0;
    const int vb = vbits;
    u64 total = 0;
    const int K0 = T->K0, K1 = T->K1;
    while (T->kact < K1 && 3 * Cc[T->kact] < lo) T->kact++;
    for (int k = T->kact; k < K1; k++) {
        u64 ck = Cc[k];
        if (ck + 16 >= hi) break;               // k and above not started yet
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
            uint64x2_t vlim = vdupq_n_u64(hi - t);   // C[i] < hi - t  <=>  sum < hi
            uint64x2_t vtl = vdupq_n_u64(t - L);     // staged value C[i] + t - L
            u32 i0 = st[j], i = i0, iend = (u32)j + 1;
            for (;;) {
                const u64 *p = Cc + i;
                uint64x2_t c0 = vld1q_u64(p), c1 = vld1q_u64(p + 2);
                uint64x2_t c2 = vld1q_u64(p + 4), c3 = vld1q_u64(p + 6);
                uint64x2_t m = vaddq_u64(vaddq_u64(vcltq_u64(c0, vlim), vcltq_u64(c1, vlim)),
                                         vaddq_u64(vcltq_u64(c2, vlim), vcltq_u64(c3, vlim)));
                u32 c = (u32)(0 - (vgetq_lane_u64(m, 0) + vgetq_lane_u64(m, 1)));
                u32 rem = iend - i;
                c = c < rem ? c : rem;
                u64 *q = stage + ns;
                vst1q_u64(q, vaddq_u64(c0, vtl));
                vst1q_u64(q + 2, vaddq_u64(c1, vtl));
                vst1q_u64(q + 4, vaddq_u64(c2, vtl));
                vst1q_u64(q + 6, vaddq_u64(c3, vtl));
                ns += c;
                i += c;
                if (c < 8) break;
                if (ns >= STAGE) { scatter_stage(T, stage, ns, cnt, buf, capb, vb); ns = 0; }
            }
            st[j] = i;
            total += i - i0;
            if (ns >= STAGE) { scatter_stage(T, stage, ns, cnt, buf, capb, vb); ns = 0; }
        }
    }
    scatter_stage(T, stage, ns, cnt, buf, capb, vb);
    return total;
}

// ---------------------------------------------------------------------------
static inline u32 hsh(u32 x, int mb) { return (x * 0x9E3779B1u) >> (32 - mb); }

static void sort_u32(u32 *a, u32 *tmp, size_t n) {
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

// Repeated values among x[0..n) (all from one level-1 bucket based at base).
#ifdef TIMEPROC
static __thread double tl_sub;
#endif
static void proc_sub(tctx *T, u64 base, const u32 *x, size_t n) {
    if (n < 2) return;
#ifdef TIMEPROC
    double ta = now();
#endif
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
#ifdef TIMEPROC
    tl_sub += now() - ta;
#endif
    if (nc < 2) return;
    sort_u32(cand, T->ctmp, nc);
    const u64 vmask = ((u64)1 << vbits) - 1;
    for (size_t i = 0; i < nc;) {
        size_t j = i + 1;
        while (j < nc && cand[j] == cand[i]) j++;
        u32 m = (u32)(j - i);
        if (m >= 2) {
            u64 s = base + (cand[i] & vmask);
            u32 mm = m > MAXM ? MAXM : m;
            T->cnt[mm]++;
            if (!T->minv[mm] || s < T->minv[mm]) T->minv[mm] = s;
            if ((int)m >= recm) add_rec(T, s, m);
        }
        i = j;
    }
}

// Level-1 bucket (main region x[0..n) plus spilled y[0..m)): split by the top
// bits of the in-bucket offset into sub-buckets of ~SUBTARGET, then filter.
static void proc_l1(tctx *T, u64 base, const u32 *x, size_t n, const u32 *y, size_t m) {
    size_t tot = n + m;
    if (tot > T->tmp2cap) {
        free(T->tmp2);
        T->tmp2cap = tot + tot / 4;
        T->tmp2 = malloc(T->tmp2cap * sizeof(u32));
    }
    if (tot <= 2 * SUBTARGET) {
        if (!m) { proc_sub(T, base, x, n); return; }
        memcpy(T->tmp2, x, n * sizeof(u32));
        memcpy(T->tmp2 + n, y, m * sizeof(u32));
        proc_sub(T, base, T->tmp2, tot);
        return;
    }
    int b2 = 1;
    while ((tot >> b2) > SUBTARGET && b2 < 16 && b2 < vbits) b2++;
    const int sh = vbits - b2;
    const u32 vm = vbits == 32 ? 0xFFFFFFFFu : ((1u << vbits) - 1);
    const u32 nb2 = 1u << b2;
    u32 *h2 = T->h2;
    memset(h2, 0, (nb2 + 1) * sizeof(u32));
    for (size_t i = 0; i < n; i++) h2[((x[i] & vm) >> sh) + 1]++;
    for (size_t i = 0; i < m; i++) h2[((y[i] & vm) >> sh) + 1]++;
    for (u32 d = 0; d < nb2; d++) h2[d + 1] += h2[d];
    u32 *dst = T->tmp2;
    for (size_t i = 0; i < n; i++) { u32 d = (x[i] & vm) >> sh; dst[h2[d]++] = x[i]; }
    for (size_t i = 0; i < m; i++) { u32 d = (y[i] & vm) >> sh; dst[h2[d]++] = y[i]; }
    // h2[d] is now the end of sub-bucket d
    u32 start = 0;
    for (u32 d = 0; d < nb2; d++) {
        u32 end = h2[d];
        proc_sub(T, base, dst + start, end - start);
        start = end;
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
    u64 lo = L < Nlo ? Nlo : L, hi = H > Nhi || H < L ? Nhi : H;
    if (lo >= hi) return;
    double t0 = now();
    u64 est;
    if (T->est_density == 0) est = gen_walk(T, L, lo, hi, 1, 0);
    else est = (u64)((double)T->est_density * (double)(hi - lo) / (double)(1 << 20));
    u64 per = est / B;
    u64 capb = per + per / 12 + 256;
    ensure_buf(T, capb * B);
    memset(T->cnt32, 0, B * sizeof(u32));
    T->nspill = 0;
    u64 total = gen_state(T, L, lo, hi, (u32)capb);
    // group the spill by bucket
    if (B + 1 > T->spxcap || T->nspill > T->spxcap) {
        T->spxcap = (B + 1 > T->nspill ? B + 1 : T->nspill) * 2;
        free(T->spx); free(T->spstart);
        T->spx = malloc(T->spxcap * sizeof(u32));
        T->spstart = malloc((B + 2) * sizeof(u32));
    }
    {
        u32 *ss = T->spstart;
        memset(ss, 0, (B + 2) * sizeof(u32));
        for (size_t q = 0; q < T->nspill; q++) ss[(T->spill[q] >> vbits) + 1]++;
        for (u64 b = 0; b < B; b++) ss[b + 1] += ss[b];
        // ss[b] = start; use ss[B+1]-style cursor via a second pass
        for (size_t q = 0; q < T->nspill; q++) {
            u64 xo = T->spill[q];
            u32 b = (u32)(xo >> vbits);
            T->spx[ss[b]++] = (u32)xo;
        }
        // ss[b] is now the end of bucket b's spill = start of b+1; shift back
        for (u64 b = B; b > 0; b--) ss[b] = ss[b - 1];
        ss[0] = 0;
    }
    for (u64 b = 0; b < B; b++) {
        T->bstart[b] = b * capb;
        T->bpos[b] = b * capb + (T->cnt32[b] < capb ? T->cnt32[b] : capb);
    }
    T->n_spill_tot += T->nspill;
    double t1 = now();
    T->est_density = (u64)((double)total * (double)(1 << 20) / (double)(hi - lo)) + 1;
    memset(T->cnt, 0, sizeof T->cnt);
    memset(T->minv, 0, sizeof T->minv);
    T->nrec = 0;
    u64 maxn = 0;
    for (u64 b = 0; b < B; b++) {
        u64 n = T->bpos[b] - T->bstart[b] + (T->spstart[b + 1] - T->spstart[b]);
        if (n > maxn) maxn = n;
    }
    // proc_sub writes up to n candidates for an n-element (sub-)bucket
    if (maxn + 1 > T->candcap) {
        free(T->cand); free(T->ctmp);
        T->candcap = maxn + 1 + maxn / 8;
        T->cand = malloc(T->candcap * sizeof(u32));
        T->ctmp = malloc(T->candcap * sizeof(u32));
    }
    for (u64 b = 0; b < B; b++) {
        u64 n = T->bpos[b] - T->bstart[b];
        proc_l1(T, L + (b << vbits), T->buf + T->bstart[b], n,
                T->spx + T->spstart[b], T->spstart[b + 1] - T->spstart[b]);
    }
    double t2 = now();
    T->t_gen += t1 - t0;
    T->t_proc += t2 - t1;
    u64 multi = 0;
    for (int m = 2; m <= MAXM; m++) multi += (u64)m * T->cnt[m];
    T->cnt[1] = total - multi;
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
    T->bstart = malloc(B * 8); T->bpos = malloc(B * 8); T->bend = malloc(B * 8);
    T->cnt32 = malloc(B * 4);
    T->stage = malloc(sizeof(u64) * (STAGE + 64));
    T->h2 = malloc(sizeof(u32) * ((1 << 16) + 2));
    // filter sized for SUBTARGET-element sub-buckets (~3% false candidates)
    T->mbits = 10;
    while (((size_t)1 << T->mbits) < 32 * (size_t)SUBTARGET) T->mbits++;
    T->seen1 = calloc(((size_t)1 << T->mbits) / 64, 8);
    T->seen2 = calloc(((size_t)1 << T->mbits) / 64, 8);
#ifdef TIMESCAT
    T->t_scat_dummy = 0;
#endif
    for (;;) {
        u64 c = atomic_fetch_add(&next_c, 1);
        u64 wa = wfirst + c * (u64)chunk;
        if (wa > wlast) break;
        u64 wb = wa + chunk - 1;
        if (wb > wlast) wb = wlast;
        T->have_state = 0;
        for (u64 w = wa; w <= wb; w++) {
            if (wdone[w - wfirst]) { T->have_state = 0; continue; }
            if (!T->have_state) {
                u64 la = w << wbits, lo_a = la < Nlo ? Nlo : la;
                u64 hb = (wb + 1) << wbits, hi_b = hb > Nhi || hb < la ? Nhi : hb;
                chunk_init(T, lo_a, hi_b);
            }
            process_window(T, w);
        }
    }
#ifdef TIMESCAT
    T->t_scat_dummy = tl_scat;
#endif
#ifdef TIMEPROC
    T->t_scat_dummy = tl_sub;
#endif
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: p3s3 Nlo Nhi [-w wbits] [-b bbits] [-t threads] [-r recm] [-o prefix] [-c chunk]\n");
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
    if (Nhi > 6000000000000000000ull || Nlo >= Nhi) { fprintf(stderr, "bad range\n"); return 1; }
    vbits = wbits - bbits;
    if (vbits > 32 || vbits < 12) { fprintf(stderr, "need 12 <= wbits-bbits <= 32\n"); return 1; }
    W = (u64)1 << wbits;
    if (!nthreads) nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    u64 pm = 2;
    while ((pm + 1) * (pm + 1) * (pm + 1) < Nhi) pm++;
    pm += 1;
    char *comp = calloc(pm + 1, 1);
    C = malloc(sizeof(u64) * (pm + 2 + CPAD));
    for (u64 i = 2; i <= pm; i++) {
        if (comp[i]) continue;
        C[np++] = i * i * i;
        for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
    }
    for (int i = 0; i < CPAD; i++) C[np + i] = ~0ull;   // > any limit (stage values of invalid lanes are discarded)
    free(comp);
    wfirst = Nlo >> wbits;
    wlast = (Nhi - 1) >> wbits;
    u64 nw = wlast - wfirst + 1;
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
                u64 L = (u64)w << wbits, elo = L < Nlo ? Nlo : L, ehi = L + W > Nhi ? Nhi : L + W;
                if (llo == elo && lhi == ehi && !wdone[w - wfirst]) { wdone[w - wfirst] = 1; nskip++; }
            }
        }
        fclose(f);
    }
    fwin = fopen(fn, "a");
    snprintf(fn, sizeof fn, "%s.rec", prefix);
    frec = fopen(fn, "a");
    if (!fwin || !frec) { fprintf(stderr, "cannot open output files\n"); return 1; }
    if (chunk <= 0) {
        u64 c = nw / (6 * (u64)nthreads);
        chunk = c < 1 ? 1 : c > 64 ? 64 : (int)c;
    }
    fprintf(stderr, "p3s3: [%llu, %llu) primes<=%llu np=%d W=2^%d B1=2^%d windows=%llu (skip %llu) chunk=%d threads=%d\n",
            (unsigned long long)Nlo, (unsigned long long)Nhi, (unsigned long long)pm, np, wbits, bbits,
            (unsigned long long)nw, (unsigned long long)nskip, chunk, nthreads);
    t_start = now();
    pthread_t *th = malloc(sizeof(pthread_t) * nthreads);
    tctx *T = calloc(nthreads, sizeof(tctx));
    for (int i = 0; i < nthreads; i++) pthread_create(&th[i], 0, worker, &T[i]);
    double last = 0;
    while (atomic_load(&g_done_w) + nskip < nw) {
        usleep(200000);
        double el = now() - t_start;
        if (el - last >= 10.0) {
            last = el;
            u64 d = atomic_load(&g_done_w);
            fprintf(stderr, "  %llu/%llu windows  %.4e triples  %.0fs  %.2f Gtrip/s\n",
                    (unsigned long long)(d + nskip), (unsigned long long)nw,
                    (double)atomic_load(&g_trip), el, atomic_load(&g_trip) / el / 1e9);
        }
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], 0);
    double el = now() - t_start;
    double tg = 0, tp = 0, ti = 0;
    u64 nsp = 0;
    for (int i = 0; i < nthreads; i++) { tg += T[i].t_gen; tp += T[i].t_proc; ti += T[i].t_init; nsp += T[i].n_spill_tot; }
    fprintf(stderr, "spilled %llu (%.3f%%)\n", (unsigned long long)nsp, 100.0 * nsp / (double)(atomic_load(&g_trip) + 1));
    u64 tt = atomic_load(&g_trip);
#if defined(TIMESCAT) || defined(TIMEPROC)
    { double ts = 0; for (int i = 0; i < nthreads; i++) ts += T[i].t_scat_dummy; fprintf(stderr, "timed part: %.2fs\n", ts); }
#endif
    fprintf(stderr, "done: %llu triples in %.2fs (%.2f Gtrip/s); thread-sum init %.1fs gen %.1fs proc %.1fs; %.2f ns/trip/thread\n",
            (unsigned long long)tt, el, tt / el / 1e9, ti, tg, tp, (ti + tg + tp) / (double)tt * 1e9);
    fclose(fwin);
    fclose(frec);
    return 0;
}
