// pp.c - sums of S distinct E-th powers of primes: exact multiplicity statistics over [Nlo, Nhi).
//
// For every m it reports how many n in the range have exactly m representations and the smallest such n,
// and lists every n with at least LISTM representations.  A representation is a set of S distinct primes
// {p_1 < ... < p_S} with n = p_1^E + ... + p_S^E.  (A374270 / A374271 / A374272 / A349764: E = S and
// m = 2 / 3 / 4 / S;  A374229: S = 3, m = E.)
//
// Method: split each set into its A = S/2 smallest and B = S - A largest primes.  All A-sets are sorted
// by power sum; for a fixed B-set the valid A-sets (max A < min B) taken in that order give increasing
// totals, so each B-set is a run with one cursor.  The range is cut into chunks (dynamically assigned
// to threads); a chunk is processed in windows: every active B-set emits its totals below the window
// end, the window's values are radix-sorted and runs of equal values counted.  All sums are 128-bit.
//
// usage: pp S E Nlo Nhi [-t threads] [-c chunks] [-l listm] [-w log2 target elements per window] [-o prefix]
//           [-a NA]   (NA = size of the A part, default S/2; ceil(S/2) means fewer, longer runs)
//           [-r RB]   radix digit bits, 8..16 (default 11)
// build: clang -O2 -o pp pp.c         (Linux: gcc -O2 -pthread -o pp pp.c)
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/time.h>
#ifdef __linux__
#include <sys/mman.h>
#endif

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;
enum { MAXM = 64 };

static int S, E, NA = -1, NB, NT = 8, NCH = 0, LISTM = 3, WLOG = 25, RB = 11;
static u128 Nlo, Nhi;
static u128 *P, *PS;                 // prime powers and prefix sums
static int np;
static u128 *As, *Bs, *Bmv;          // A sums (sorted), B sums (sorted), max valid A sum per B
static u32 *Ax, *Bx;                 // max index of A, min index of B
static size_t nA, nB, capA, capB;

static double now(void) { struct timeval t; gettimeofday(&t, 0); return t.tv_sec + 1e-6 * t.tv_usec; }
static u128 parse(const char *s) {                    // integer, or exact decimal like 5.6e16
    u128 x = 0; int frac = -1, ex = 0;
    for (; *s; s++) {
        if (*s >= '0' && *s <= '9') { x = x * 10 + (u64)(*s - '0'); if (frac >= 0) frac++; }
        else if (*s == '.') frac = 0;
        else if (*s == 'e' || *s == 'E') { ex = atoi(s + 1); break; }
        else break;
    }
    if (frac > 0) ex -= frac;
    for (; ex > 0; ex--) x *= 10;
    for (; ex < 0; ex++) x /= 10;
    return x;
}
static void put(FILE *f, u128 x) {
    char b[48]; int n = 0;
    do { b[n++] = (char)('0' + (int)(x % 10)); x /= 10; } while (x);
    while (n) fputc(b[--n], f);
}

// ---- set enumeration ----------------------------------------------------------------------------
static void pushA(u128 s, u32 x) {
    if (nA == capA) { capA = capA ? 2 * capA : 1 << 16; As = realloc(As, capA * 16); Ax = realloc(Ax, capA * 4); }
    As[nA] = s; Ax[nA++] = x;
}
static void pushB(u128 s, u32 x) {
    if (nB == capB) { capB = capB ? 2 * capB : 1 << 16; Bs = realloc(Bs, capB * 16); Bx = realloc(Bx, capB * 4); }
    Bs[nB] = s; Bx[nB++] = x;
}
// all sets of `left` more primes with indices >= start, total < lim
static void rec(int left, int start, u128 sum, int first, int last, int isA, u128 lim) {
    if (!left) { if (isA) pushA(sum, (u32)last); else pushB(sum, (u32)first); return; }
    for (int i = start; i + left <= np; i++) {
        if (sum + (PS[i + left] - PS[i]) >= lim) break;   // the smallest completion is already too big
        rec(left - 1, i + 1, sum + P[i], first < 0 ? i : first, i, isA, lim);
    }
}
typedef struct { u128 s; u32 x; } Ent;
static int cmpent(const void *a, const void *b) {
    const Ent *x = a, *y = b; return x->s < y->s ? -1 : x->s > y->s ? 1 : (x->x < y->x ? -1 : x->x > y->x);
}
static void sortlist(u128 *s, u32 *x, size_t n) {
    Ent *t = malloc((n ? n : 1) * sizeof(Ent));
    for (size_t i = 0; i < n; i++) { t[i].s = s[i]; t[i].x = x[i]; }
    qsort(t, n, sizeof(Ent), cmpent);
    for (size_t i = 0; i < n; i++) { s[i] = t[i].s; x[i] = t[i].x; }
    free(t);
}
static size_t lbA(u128 v) { size_t a = 0, b = nA; while (a < b) { size_t m = (a + b) / 2; if (As[m] < v) a = m + 1; else b = m; } return a; }

// ---- chunks ---------------------------------------------------------------------------------------
typedef struct {
    u128 lo, hi;
    u64 cnt[MAXM + 1], elems;
    u128 minv[MAXM + 1];
    u128 *lv; unsigned char *lm; size_t nl, capl;
    double secs;
} Chunk;
static Chunk *CH;
static atomic_int nextc;
static atomic_int ndone;
static double t0;

// LSD radix sort with RB-bit digits (11 = 2048 write streams: fits L1/L2 and the TLB on x86;
// 16 is as fast on Apple silicon)
static void rsort(u64 *a, u64 *tmp, size_t n, u64 maxv, size_t *cnt) {
    const size_t nb = (size_t)1 << RB; const u64 mask = nb - 1;
    u64 *src = a, *dst = tmp;
    for (int sh = 0; sh < 64 && (maxv >> sh); sh += RB) {
        memset(cnt, 0, (nb + 1) * sizeof(size_t));
        for (size_t i = 0; i < n; i++) cnt[((src[i] >> sh) & mask) + 1]++;
        for (size_t d = 0; d < nb; d++) cnt[d + 1] += cnt[d];
        for (size_t i = 0; i < n; i++) dst[cnt[(src[i] >> sh) & mask]++] = src[i];
        u64 *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * 8);
}

typedef struct { u32 b, pos; } Act;

static u64 *alloc_buf(size_t cap) {                    // 2*cap u64: data + sort temp; huge pages on Linux
    size_t bytes = cap * 16;
    void *p = NULL;
#ifdef __linux__
    if (posix_memalign(&p, (size_t)1 << 21, bytes)) p = NULL;
    else madvise(p, bytes, MADV_HUGEPAGE);
#else
    p = malloc(bytes);
#endif
    if (!p) { fprintf(stderr, "out of memory\n"); exit(1); }
    return p;
}

static void *worker(void *arg) {
    (void)arg;
    size_t cap = (size_t)1 << WLOG;
    u64 *buf = alloc_buf(cap), *tmp = NULL;
    size_t *rcnt = malloc(65537 * sizeof(size_t));
    Act *act = malloc((nB ? nB : 1) * sizeof(Act));
    const u128 minA = nA ? As[0] : 0;
    for (;;) {
        int c = atomic_fetch_add(&nextc, 1);
        if (c >= NCH) break;
        Chunk *K = &CH[c];
        double tc = now();
        size_t na = 0, nbn = 0;
        u128 L = K->lo, Wd = (K->hi - K->lo) / 256 + 1;
        const u128 WMAX = (u128)1 << 62;
        if (Wd > WMAX) Wd = WMAX;
        int skip = 1;
        while (L < K->hi) {
            if (skip) {
                // after an empty window: jump to the next possible total (activation threshold of the
                // next B-set, or the pending total of an active one)
                u128 nx = nbn < nB ? Bs[nbn] + minA : K->hi;
                for (size_t q = 0; q < na; q++) { u128 v = Bs[act[q].b] + As[act[q].pos]; if (v < nx) nx = v; }
                if (nx >= K->hi) break;
                if (nx > L) L = nx;
            }
            u128 H = L + Wd;
            if (H > K->hi || H < L) H = K->hi;
            // activate B-sets whose first total can fall below H
            while (nbn < nB && Bs[nbn] + minA < H) {
                if (Bs[nbn] + Bmv[nbn] >= L) {
                    size_t p = L > Bs[nbn] ? lbA(L - Bs[nbn]) : 0;
                    if (p < nA && As[p] <= Bmv[nbn]) { act[na].b = (u32)nbn; act[na].pos = (u32)p; na++; }
                }
                nbn++;
            }
            // emit totals in [L, H)
            size_t n = 0, w = 0;
            for (size_t q = 0; q < na; q++) {
                u32 b = act[q].b;
                const u128 sb = Bs[b], lim = H - sb, mv = Bmv[b];
                const u32 xb = Bx[b];
                size_t p = act[q].pos;
                while (p < nA && As[p] < lim) {
                    if (Ax[p] < xb) {
                        if (n == cap) { u64 *nb2 = alloc_buf(2 * cap); memcpy(nb2, buf, n * 8); free(buf); buf = nb2; cap *= 2; }
                        buf[n++] = (u64)(sb + As[p] - L);
                    }
                    p++;
                }
                if (p < nA && As[p] <= mv) { act[w].b = b; act[w].pos = (u32)p; w++; }   // still has valid A
            }
            na = w;
            tmp = buf + cap;
            rsort(buf, tmp, n, (u64)(H - L - 1), rcnt);
            for (size_t a = 0; a < n;) {
                size_t e = a + 1;
                while (e < n && buf[e] == buf[a]) e++;
                size_t m = e - a, mm = m > MAXM ? MAXM : m;
                K->cnt[mm]++;
                if (!K->minv[mm]) K->minv[mm] = L + buf[a];
                if ((int)m >= LISTM) {
                    if (K->nl == K->capl) { K->capl = K->capl ? 2 * K->capl : 256; K->lv = realloc(K->lv, K->capl * 16); K->lm = realloc(K->lm, K->capl); }
                    K->lv[K->nl] = L + buf[a]; K->lm[K->nl++] = (unsigned char)(m > 255 ? 255 : m);
                }
                a = e;
            }
            K->elems += n;
            skip = n == 0;
            // next window: aim at `target` elements
            const double target = (double)((size_t)1 << WLOG);
            double f = n ? target / (double)n : 4.0;
            if (f > 4) f = 4;
            if (f < 0.25) f = 0.25;
            Wd = (u128)((long double)Wd * f) + 1;
            if (Wd > WMAX) Wd = WMAX;
            L = H;
        }
        K->secs = now() - tc;
        int d = atomic_fetch_add(&ndone, 1) + 1;
        if (d % (NCH / 16 ? NCH / 16 : 1) == 0 || d == NCH)
            fprintf(stderr, "  %d/%d chunks  %.0fs\n", d, NCH, now() - t0);
    }
    free(buf); free(act); free(rcnt);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: pp S E Nlo Nhi [-t threads] [-c chunks] [-l listm] [-w log2 window elems] [-o prefix]\n");
        return 1;
    }
    S = atoi(argv[1]); E = atoi(argv[2]); Nlo = parse(argv[3]); Nhi = parse(argv[4]);
    const char *prefix = NULL;
    for (int a = 5; a < argc; a++) {
        if (!strcmp(argv[a], "-t")) NT = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-c")) NCH = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-l")) LISTM = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-w")) WLOG = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-o")) prefix = argv[++a];
        else if (!strcmp(argv[a], "-a")) NA = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-r")) RB = atoi(argv[++a]);
    }
    if (RB < 8 || RB > 16) RB = 11;
    if (S < 2 || S > 30 || E < 1 || E > 60 || Nhi <= Nlo) { fprintf(stderr, "bad arguments\n"); return 1; }
    if (!NCH) NCH = 16 * NT;
    t0 = now();
    // primes with p^E < Nhi
    u64 pm = 2;
    for (;;) {
        u128 v = 1; int big = 0;
        for (int i = 0; i < E; i++) { v *= pm; if (v >= Nhi) { big = 1; break; } }
        if (big) break;
        pm++;
    }
    char *comp = calloc(pm + 1, 1);
    P = malloc(sizeof(u128) * (pm + 1));
    for (u64 i = 2; i < pm; i++) {
        if (comp[i]) continue;
        u128 v = 1; for (int k = 0; k < E; k++) v *= i;
        P[np++] = v;
        for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
    }
    free(comp);
    PS = malloc(sizeof(u128) * (np + 1));
    PS[0] = 0;
    for (int i = 0; i < np; i++) PS[i + 1] = PS[i] + P[i];
    if (NA < 1 || NA >= S) NA = S / 2;
    NB = S - NA;
    if (np < S) { fprintf(stderr, "no sets below Nhi\n"); return 1; }
    // A-sets: any NA primes; B-sets: NB primes with min index >= NA, total with the smallest A below Nhi
    rec(NA, 0, 0, -1, -1, 1, Nhi);
    sortlist(As, Ax, nA);
    rec(NB, NA, PS[NA], -1, -1, 0, Nhi);              // sum starts at the smallest A sum, removed below
    for (size_t i = 0; i < nB; i++) Bs[i] -= PS[NA];
    sortlist(Bs, Bx, nB);
    Bmv = malloc(sizeof(u128) * (nB ? nB : 1));
    for (size_t i = 0; i < nB; i++) Bmv[i] = PS[Bx[i]] - PS[Bx[i] - NA];   // the NA largest primes below min B
    fprintf(stderr, "pp S=%d E=%d [", S, E); put(stderr, Nlo); fputs(", ", stderr); put(stderr, Nhi);
    fprintf(stderr, ")  primes=%d  A-sets=%zu (%d)  B-sets=%zu (%d)  threads=%d chunks=%d  setup %.1fs\n",
            np, nA, NA, nB, NB, NT, NCH, now() - t0);
    // chunks of equal width
    CH = calloc(NCH, sizeof(Chunk));
    u128 width = Nhi - Nlo;
    for (int c = 0; c < NCH; c++) {
        CH[c].lo = Nlo + width / NCH * (u128)c;
        CH[c].hi = c + 1 < NCH ? Nlo + width / NCH * (u128)(c + 1) : Nhi;
    }
    pthread_t th[512];
    if (NT > 512) NT = 512;
    for (int t = 0; t < NT; t++) pthread_create(&th[t], 0, worker, 0);
    for (int t = 0; t < NT; t++) pthread_join(th[t], 0);
    // merge
    u64 cnt[MAXM + 1] = {0}, elems = 0;
    u128 minv[MAXM + 1] = {0};
    size_t nl = 0;
    for (int c = 0; c < NCH; c++) {
        elems += CH[c].elems; nl += CH[c].nl;
        for (int m = 1; m <= MAXM; m++) {
            cnt[m] += CH[c].cnt[m];
            if (CH[c].minv[m] && (!minv[m] || CH[c].minv[m] < minv[m])) minv[m] = CH[c].minv[m];
        }
    }
    FILE *fo = stdout, *fl = NULL;
    char fn[1024];
    if (prefix) {
        snprintf(fn, sizeof fn, "%s.sum", prefix); fo = fopen(fn, "w");
        snprintf(fn, sizeof fn, "%s.list", prefix); fl = fopen(fn, "w");
        if (!fo || !fl) { fprintf(stderr, "cannot open output\n"); return 1; }
    }
    fprintf(fo, "# pp S=%d E=%d range [", S, E); put(fo, Nlo); fputs(", ", fo); put(fo, Nhi);
    fprintf(fo, ")  sets=%llu  time=%.1fs\n# m  count  smallest n with exactly m representations\n", (unsigned long long)elems, now() - t0);
    for (int m = 1; m <= MAXM; m++)
        if (cnt[m]) { fprintf(fo, "%d %llu ", m, (unsigned long long)cnt[m]); put(fo, minv[m]); fputc('\n', fo); }
    // list (chunks are in increasing order and each chunk's list is increasing)
    FILE *out = fl ? fl : stdout;
    if (!fl) fprintf(out, "# values with >= %d representations\n", LISTM);
    for (int c = 0; c < NCH; c++)
        for (size_t i = 0; i < CH[c].nl; i++) { put(out, CH[c].lv[i]); fprintf(out, " %d\n", CH[c].lm[i]); }
    if (fl) fclose(fl);
    if (prefix) fclose(fo);
    fprintf(stderr, "done: %llu sets, %zu values with >= %d reps, %.1fs\n", (unsigned long long)elems, nl, LISTM, now() - t0);
    return 0;
}
