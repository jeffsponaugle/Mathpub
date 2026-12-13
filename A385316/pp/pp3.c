// pp3.c - sums of S distinct E-th powers of primes: exact multiplicity statistics over [Nlo, Nhi).
// (pp.c with windows of any width, for sparse totals such as S = E = 11 near 1e31; see `wide mode` below.)
// pp3 = pp2 + two speedups that do not change the results: a B-set's scan of the A list stops at its largest
// valid A sum (pp2 scanned on to the window end), and A-sets that cannot reach a total below Nhi even with
// the smallest B-completion are left out of the A list.  Also: no wrap-around of H - sb after a redo.
//
// For every m it reports how many n in the range have exactly m representations and the smallest such n,
// and lists every n with at least LISTM (>= 2) representations.  A representation is a set of S distinct
// primes {p_1 < ... < p_S} with n = p_1^E + ... + p_S^E.  (A374270 / A374271 / A374272 / A349764: E = S
// and m = 2 / 3 / 4 / S;  A374229: S = 3, m = E.)
//
// Method: split each set into its A = S/2 smallest and B = S - A largest primes.  All A-sets are sorted
// by power sum; for a fixed B-set the valid A-sets (max A < min B) taken in that order give increasing
// totals, so each B-set is a run with one cursor.  The range is cut into chunks (dynamically assigned
// to threads); a chunk is processed in windows: every active B-set emits its totals below the window
// end, the window's values are radix-sorted and runs of equal values counted.  All sums are 128-bit.
// pp.c caps a window at 2^62 (offsets are u64), which for sparse totals leaves a few hundred totals per
// window against millions of active B-sets; pp2 lets the window grow to ~2^WLOG totals and sorts the
// offsets mod 2^64, recounting the totals behind any repeated key exactly.
//
// usage: pp3 S E Nlo Nhi [-t threads] [-c chunks] [-l listm] [-w log2 target elements per window] [-o prefix]
//            [-a NA]   (NA = size of the A part, default S/2; ceil(S/2) means fewer, longer runs)
//            [-r RB]   radix digit bits, 8..16 (default 11)
//            [-k KB]   key bits, 16..64 (default 64; fewer only to test the recount of repeated keys)
//            [-m 0|1]  1 (default): sort big windows with one MSD pass + in-cache LSD per bucket; 0: plain LSD
// build: clang -O2 -o pp3 pp3.c         (Linux: gcc -O2 -pthread -o pp3 pp3.c)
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

static int S, E, NA = -1, NB, NT = 8, NCH = 0, LISTM = 3, WLOG = 25, RB = 11, KB = 64;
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
    const int nb = isA ? NB : 0;                     // A: also room for the NB primes after max A (smallest B)
    for (int i = start; i + left + nb <= np; i++) {
        if (sum + (PS[i + left + nb] - PS[i]) >= lim) break;   // the smallest completion is already too big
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

// For big windows: one MSD pass on the top RB bits (a -> tmp, 2^RB buckets), then an LSD sort of each
// bucket on the remaining low bits, which runs in cache (tmp -> a).  Same result as rsort (sorted a).
static int MSD = 1;
static void rsort2(u64 *a, u64 *tmp, size_t n, u64 maxv, size_t *cnt, size_t *bst) {
    int bits = 0;
    while (bits < 64 && (maxv >> bits)) bits++;
    if (!MSD || n < ((size_t)1 << 17) || bits <= 2 * RB) { rsort(a, tmp, n, maxv, cnt); return; }
    const size_t nb = (size_t)1 << RB; const u64 mask = nb - 1;
    const int sh = bits - RB;                          // a[i] >> sh < nb
    memset(cnt, 0, (nb + 1) * sizeof(size_t));
    for (size_t i = 0; i < n; i++) cnt[(a[i] >> sh) + 1]++;
    for (size_t d = 0; d < nb; d++) cnt[d + 1] += cnt[d];
    memcpy(bst, cnt, (nb + 1) * sizeof(size_t));
    for (size_t i = 0; i < n; i++) tmp[cnt[a[i] >> sh]++] = a[i];
    for (size_t b = 0; b < nb; b++) {
        const size_t s = bst[b], m = bst[b + 1] - s;
        u64 *src = tmp + s, *dst = a + s;
        if (m < 2) { if (m) dst[0] = src[0]; continue; }
        for (int d = 0; d < sh; d += RB) {
            memset(cnt, 0, (nb + 1) * sizeof(size_t));
            for (size_t i = 0; i < m; i++) cnt[((src[i] >> d) & mask) + 1]++;
            for (size_t k = 0; k < nb; k++) cnt[k + 1] += cnt[k];
            for (size_t i = 0; i < m; i++) dst[cnt[(src[i] >> d) & mask]++] = src[i];
            u64 *t = src; src = dst; dst = t;
        }
        if (src != a + s) memcpy(a + s, src, m * 8);
    }
}

typedef struct { u64 pos; u32 b; } Act;     // active B-set: index and cursor into the A list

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

static atomic_ullong g_elems, g_rescan, g_cand, g_false, g_redo;

static int has_key(const u64 *ck, size_t n, u64 k) {  // ck sorted
    if (n <= 8) { for (size_t i = 0; i < n; i++) if (ck[i] == k) return 1; return 0; }
    size_t a = 0, b = n;
    while (a < b) { size_t m = (a + b) / 2; if (ck[m] < k) a = m + 1; else b = m; }
    return a < n && ck[a] == k;
}
static int cmpu128(const void *a, const void *b) {
    u128 x = *(const u128 *)a, y = *(const u128 *)b; return x < y ? -1 : x > y;
}
static void addlist(Chunk *K, u128 v, size_t m) {
    if (K->nl == K->capl) { K->capl = K->capl ? 2 * K->capl : 256; K->lv = realloc(K->lv, K->capl * 16); K->lm = realloc(K->lm, K->capl); }
    K->lv[K->nl] = v; K->lm[K->nl++] = (unsigned char)(m > 255 ? 255 : m);
}

// Windows wider than 2^KB (wide mode): a total is stored as its offset from L mod 2^KB, so equal totals
// still give equal keys but equal keys need not be equal totals.  Keys that occur once are totals with
// exactly one representation; for the (rare) repeated keys the window is emitted again from a copy of
// the active list taken before the window, and the totals behind those keys are counted exactly.
static void *worker(void *arg) {
    (void)arg;
    const size_t target = (size_t)1 << WLOG, hardcap = target << 2;
    size_t cap = target;
    u64 *buf = alloc_buf(cap), *tmp = NULL;
    size_t *rcnt = malloc(65537 * sizeof(size_t)), *bst = malloc(65537 * sizeof(size_t));
    Act *act = malloc((nB ? nB : 1) * sizeof(Act)), *snap = malloc((nB ? nB : 1) * sizeof(Act));
    u64 *ck = NULL; size_t capck = 0;                  // repeated keys of a wide window (sorted)
    u128 *cv = NULL; size_t capcv = 0;                 // totals behind them
    if (!rcnt || !bst || !act || !snap) { fprintf(stderr, "out of memory\n"); exit(1); }
    const u128 minA = nA ? As[0] : 0;
    const u64 kmask = KB >= 64 ? ~(u64)0 : ((u64)1 << KB) - 1;
    const u128 kspan = (u128)1 << KB;
    const u128 W0 = (u128)1 << 62, WMAX = (u128)1 << 120;
    for (;;) {
        int c = atomic_fetch_add(&nextc, 1);
        if (c >= NCH) break;
        Chunk *K = &CH[c];
        double tc = now();
        size_t na = 0, nbn = 0;
        u128 L = K->lo, Wd = (K->hi - K->lo) / 256 + 1;
        if (Wd > W0) Wd = W0;                          // start narrow; grows by at most 4x per window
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
                    if (p < nA && As[p] <= Bmv[nbn]) { act[na].b = (u32)nbn; act[na].pos = p; na++; }
                }
                nbn++;
            }
            const int wide = H - L > kspan;
            if (wide) memcpy(snap, act, na * sizeof(Act));
            const size_t nsnap = na;
            // emit totals in [L, H)
            size_t n = 0, w = 0;
            int over = 0;
            for (size_t q = 0; q < na && !over; q++) {
                u32 b = act[q].b;
                const u128 sb = Bs[b], mv = Bmv[b];
                u128 lim = H > sb ? H - sb : 0;          // sb >= H only after a redo narrowed the window
                if (lim > mv) lim = mv + 1;              // A sums above mv are never valid for this B-set
                const u32 xb = Bx[b];
                size_t p = act[q].pos;
                while (p < nA && As[p] < lim) {
                    if (Ax[p] < xb) {
                        if (n == cap) {
                            if (cap >= hardcap && wide) { over = 1; break; }
                            u64 *nb2 = alloc_buf(2 * cap); memcpy(nb2, buf, n * 8); free(buf); buf = nb2; cap *= 2;
                        }
                        buf[n++] = (u64)(sb + As[p] - L) & kmask;
                    }
                    p++;
                }
                if (p < nA && As[p] <= mv) { act[w].b = b; act[w].pos = p; w++; }   // still has valid A
            }
            if (over) {
                // far more totals than the target (after a jump or at a chunk start): restore the active
                // list and redo the window narrower
                memcpy(act, snap, nsnap * sizeof(Act)); na = nsnap;
                Wd = (H - L) / 8 + 1;
                skip = 0;
                atomic_fetch_add(&g_redo, 1);
                continue;
            }
            na = w;
            tmp = buf + cap;
            rsort2(buf, tmp, n, wide ? kmask : (u64)(H - L - 1), rcnt, bst);
            if (!wide) {
                // keys are the exact offsets
                for (size_t a = 0; a < n;) {
                    size_t e = a + 1;
                    while (e < n && buf[e] == buf[a]) e++;
                    size_t m = e - a, mm = m > MAXM ? MAXM : m;
                    K->cnt[mm]++;
                    if (!K->minv[mm]) K->minv[mm] = L + buf[a];
                    if ((int)m >= LISTM) addlist(K, L + buf[a], m);
                    a = e;
                }
            } else {
                size_t nck = 0;
                for (size_t a = 0; a < n;) {
                    size_t e = a + 1;
                    while (e < n && buf[e] == buf[a]) e++;
                    if (e - a == 1) K->cnt[1]++;
                    else {
                        if (nck == capck) { capck = capck ? 2 * capck : 64; ck = realloc(ck, capck * 8); }
                        ck[nck++] = buf[a];
                    }
                    a = e;
                }
                if (nck || !K->minv[1]) {
                    // emit the window again from the copy: the totals behind repeated keys, and the smallest
                    // total whose key is not repeated (needed once per chunk, for the m = 1 minimum)
                    atomic_fetch_add(&g_rescan, 1); atomic_fetch_add(&g_cand, nck);
                    size_t ncv = 0;
                    u128 min1 = 0; int have1 = 0;
                    for (size_t q = 0; q < nsnap; q++) {
                        u32 b = snap[q].b;
                        const u128 sb = Bs[b];
                        u128 lim = H > sb ? H - sb : 0;
                        if (lim > Bmv[b]) lim = Bmv[b] + 1;
                        const u32 xb = Bx[b];
                        for (size_t p = snap[q].pos; p < nA && As[p] < lim; p++) {
                            if (Ax[p] >= xb) continue;
                            u128 v = sb + As[p];
                            if (nck && has_key(ck, nck, (u64)(v - L) & kmask)) {
                                if (ncv == capcv) { capcv = capcv ? 2 * capcv : 256; cv = realloc(cv, capcv * 16); }
                                cv[ncv++] = v;
                            } else if (!have1 || v < min1) { min1 = v; have1 = 1; }
                        }
                    }
                    qsort(cv, ncv, 16, cmpu128);
                    for (size_t a = 0; a < ncv;) {
                        size_t e = a + 1;
                        while (e < ncv && cv[e] == cv[a]) e++;
                        size_t m = e - a, mm = m > MAXM ? MAXM : m;
                        K->cnt[mm]++;
                        if (m == 1) {                  // repeated key, but a different total
                            atomic_fetch_add(&g_false, 1);
                            if (!have1 || cv[a] < min1) { min1 = cv[a]; have1 = 1; }
                        } else if (!K->minv[mm]) K->minv[mm] = cv[a];
                        if ((int)m >= LISTM) addlist(K, cv[a], m);
                        a = e;
                    }
                    if (have1 && !K->minv[1]) K->minv[1] = min1;
                }
            }
            K->elems += n;
            skip = n == 0;
            // next window: aim at `target` elements
            double f = n ? (double)target / (double)n : 4.0;
            if (f > 4) f = 4;
            if (f < 0.25) f = 0.25;
            Wd = (u128)((long double)Wd * f) + 1;
            if (Wd > WMAX) Wd = WMAX;
            L = H;
        }
        K->secs = now() - tc;
        unsigned long long tot = atomic_fetch_add(&g_elems, K->elems) + K->elems;
        int d = atomic_fetch_add(&ndone, 1) + 1;
        if (d % (NCH / 256 ? NCH / 256 : 1) == 0 || d == NCH)
            fprintf(stderr, "  %d/%d chunks  %.0fs  %llu sets\n", d, NCH, now() - t0, tot);
    }
    free(buf); free(act); free(snap); free(rcnt); free(bst); free(ck); free(cv);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: pp3 S E Nlo Nhi [-t threads] [-c chunks] [-l listm] [-w log2 window elems] [-o prefix] [-a NA] [-r RB] [-k KB] [-m 0|1]\n");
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
        else if (!strcmp(argv[a], "-k")) KB = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-m")) MSD = atoi(argv[++a]);
    }
    if (KB < 16 || KB > 64) KB = 64;
    if (LISTM < 2) LISTM = 2;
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
    if (nB >= ((size_t)1 << 32)) { fprintf(stderr, "too many B-sets (%zu): use a larger -a\n", nB); return 1; }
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
    fprintf(stderr, "done: %llu sets, %zu values with >= %d reps, %.1fs  (wide-window recounts %llu, repeated keys %llu, "
            "of them different totals %llu; window redos %llu)\n", (unsigned long long)elems, nl, LISTM, now() - t0,
            (unsigned long long)g_rescan, (unsigned long long)g_cand, (unsigned long long)g_false, (unsigned long long)g_redo);
    return 0;
}
