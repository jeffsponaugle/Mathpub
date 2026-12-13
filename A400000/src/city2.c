// city2.c -- fast, checkpointed generator for OEIS A400000 (the city-building sequence).
//
// Model (R. Sigrist's method): every earlier building i keeps its horizon slope s_i = dv/dn
// (dn > 0), the steepest slope from (i,a_i) to any later building (initially -a_i: the ground
// at i+1).  Building i is visible from (n,h) iff h >= f_i(n) = a_i + s_i*(n-i), so with
// level_i(n) = max(0, ceil(f_i(n))):
//     v_n(h) = #{i : level_i(n) <= h},    a_n = min{h : v_n(h) <= h}   (and then v_n(a_n) = a_n).
// After a_n is chosen, the buildings visible from (n,a_n) pivot their horizon through (n,a_n).
//
// Speed comes from only touching lines that can matter:
//   * T0: lines with level <= K0, updated incrementally (f = Q + R/dn) with no division.
//     About 95% of terms are decided here.
//   * tiers 1..NT: rising lines (s >= 0) binned by level; they only rise, so a tier is
//     examined only when the search for a_n reaches its range (or for occasional upkeep).
//   * F: falling lines (s < 0) above K0, ordered by the step at which they drop to K0.
//   * levels outside T0 are computed exactly with a float reciprocal + integer correction.
// Lines above HMAX can never be seen again from height <= HMAX and are dropped; the run
// aborts if some a_n would exceed HMAX.  Requires n < 2^44.
//
// usage: city2 -N <terms> -d <rundir> [-c <checkpoint interval>] [-s] [-r]
//   -s  write the sequence (1 byte/term; 255 + uint16 LE for terms >= 255) to <rundir>/seq/
//   -r  resume from <rundir>/ckpt/latest

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <errno.h>
#include <unistd.h>
#include <sys/stat.h>

typedef int64_t i64;
typedef uint64_t u64;
typedef __int128 i128;

#define HMAX 65535
#define NLIMIT (1LL << 44)
#ifndef K0
#define K0 8
#endif
#ifndef TIERS
#define TIERS 24, 64, 192, 768, 3072, 12288
#endif
#ifndef MAINT_MUL
#define MAINT_MUL 2
#endif
#ifndef MAINT_ADD
#define MAINT_ADD 4096
#endif
#define MAXT 16
#ifndef FASTPATH
#define FASTPATH 1
#endif

typedef struct { i64 i, dn; int32_t a, dv; double inv; } Line;      // inv = 1.0/dn
typedef struct { i64 Q, R, qd, rd, dn, i; int32_t a, dv; } L0;      // f(n) = Q + R/dn, 0 <= R < dn
typedef struct { Line l; i64 D; } FL;                                 // D: first step with level <= K0
typedef struct { Line *v; i64 n, cap; } Vec;
typedef struct { Line l; i64 lev; } Pend;                             // lev >= 0: known lower bound of level at n+1

static i64 KT[MAXT + 1]; static int NT;
static L0 *T0; static i64 t0n, t0cap; static i64 *levs; static int *vis;
static Vec tier[MAXT + 1]; static i64 maint[MAXT + 1];
static FL *F; static i64 fn, fcap; static i64 *flev;
static i64 *tlev[MAXT + 1], tlevcap[MAXT + 1];
static i64 *bh;
static Pend *pend; static i64 pendn, pendcap;
static i64 nslow;
#ifdef PROF
#include <mach/mach_time.h>
static u64 p_slow, p_maint; static i64 p_pend, p_teval[MAXT+1], p_feval, p_t0, p_tmax[MAXT+1], p_mev;
#define P(x) x
#else
#define P(x)
#endif

static inline i64 floordiv(i64 x, i64 y) { i64 q = x / y; return q - ((x % y) < 0); }
static inline i64 ceildiv(i64 x, i64 y) { i64 q = x / y; return q + ((x % y) > 0); }
// exact floor/ceil of x/dn from a float estimate: valid while |x/dn| < 2^50
static inline i64 fdiv_fp(i64 x, i64 dn, double inv) { i64 r = llrint((double)x * inv); return r - (x - r * dn < 0); }
static inline i64 cdiv_fp(i64 x, i64 dn, double inv) { i64 r = llrint((double)x * inv); return r + (x - r * dn > 0); }
#ifndef LEVEL_INT
#define LEVEL_INT 0          // 1: integer division (fast on Apple silicon); 0: float reciprocal (fast on x86)
#endif
static inline i64 ceildiv(i64 x, i64 y);
static inline i64 level_fp(const Line *l, i64 m) {
#if LEVEL_INT
    i64 v = l->a + ceildiv((i64)l->dv * (m - l->i), l->dn);
#else
    i64 v = l->a + cdiv_fp((i64)l->dv * (m - l->i), l->dn, l->inv);
#endif
    return v < 0 ? 0 : v;
}
static inline Line mkline(i64 i, i64 a, i64 dv, i64 dn) { return (Line){i, dn, (int32_t)a, (int32_t)dv, 1.0 / (double)dn}; }
static inline int steeper(i64 dv1, i64 dn1, i64 dv0, i64 dn0) { return dv1 * dn0 > dv0 * dn1; } // |dv|<=2^16, dn<2^44
static inline i64 hb(i64 v) { return v <= HMAX ? v : HMAX + 1; }

__attribute__((noreturn)) static void die(const char *msg, i64 n) { fprintf(stderr, "FATAL: %s at n=%lld\n", msg, (long long)n); exit(2); }
static void *xrealloc(void *p, size_t s) { p = realloc(p, s); if (!p && s) die("out of memory", 0); return p; }
static void vpush(Vec *a, Line l) {
    if (a->n == a->cap) { a->cap = a->cap ? 2 * a->cap : 1024; a->v = xrealloc(a->v, a->cap * sizeof(Line)); }
    a->v[a->n++] = l;
}
static void ppush(Line l, i64 lev) {
    if (pendn == pendcap) { pendcap = pendcap ? 2 * pendcap : 1024; pend = xrealloc(pend, pendcap * sizeof(Pend)); }
    pend[pendn++] = (Pend){l, lev};
}
static int tier_of(i64 lev) {
    for (int t = 1; t <= NT; t++) if (lev <= KT[t]) return t;
    return 0;
}
static void t0_grow(void) {
    t0cap = t0cap ? 2 * t0cap : 256;
    T0 = xrealloc(T0, t0cap * sizeof(L0)); levs = xrealloc(levs, t0cap * sizeof(i64)); vis = xrealloc(vis, t0cap * sizeof(int));
}
static void t0_add(Line l, i64 m) {          // state for step m
    if (t0n == t0cap) t0_grow();
    i64 x = (i64)l.dv * (m - l.i);
    i64 q = fdiv_fp(x, l.dn, l.inv), qd = fdiv_fp(l.dv, l.dn, l.inv);
    T0[t0n++] = (L0){l.a + q, x - q * l.dn, qd, l.dv - qd * l.dn, l.dn, l.i, l.a, l.dv};
}
static Line l0_line(const L0 *l) { return mkline(l->i, l->a, l->dv, l->dn); }
static void f_add(Line l) {                  // falling line (dv < 0) with level > K0
    i64 D = l.i + ceildiv((l.a - K0) * l.dn, -(i64)l.dv);
    if (fn == fcap) { fcap = fcap ? 2 * fcap : 64; F = xrealloc(F, fcap * sizeof(FL)); flev = xrealloc(flev, fcap * sizeof(i64)); }
    i64 k = fn++;
    while (k > 0 && F[k - 1].D > D) { F[k] = F[k - 1]; k--; }
    F[k] = (FL){l, D};
}
static void place(Line l, i64 lev, i64 m) {  // file a line for step m; lev = its level at m
    if (lev <= K0) t0_add(l, m);
    else if (l.dv < 0) f_add(l);
    else { int t = tier_of(lev); if (t) vpush(&tier[t], l); }
}
static void maintain(int t, i64 m) {
    Vec *a = &tier[t]; i64 w = 0;
    P(u64 tk = mach_absolute_time(); p_mev += a->n;)
    for (i64 k = 0; k < a->n; k++) {
        i64 lev = level_fp(&a->v[k], m);
        if (lev > KT[t]) { int t2 = tier_of(lev); if (t2) vpush(&tier[t2], a->v[k]); }
        else a->v[w++] = a->v[k];
    }
    a->n = w;
    maint[t] = MAINT_MUL * w + MAINT_ADD;
    P(p_maint += mach_absolute_time() - tk;)
}

// Search beyond T0 (T0 lines are already advanced to n+1).  Returns a_n; leaves everything
// filed for step n+1.
static i64 slow_path(i64 n) {
    nslow++;
    P(u64 tk = mach_absolute_time(); p_feval += fn;)
    for (i64 k = 0; k < t0n; k++) bh[hb(levs[k])]++;
    for (i64 k = 0; k < fn; k++) { flev[k] = level_fp(&F[k].l, n); bh[hb(flev[k])]++; }
    i64 c = 0, h = -1;
    for (i64 j = 0; j <= K0; j++) c += bh[j];
    int tmax = 0; i64 tstart[MAXT + 1];
    for (int t = 1; t <= NT && h < 0; t++) {
        Vec *a = &tier[t];
        tstart[t] = a->n;
        if (tlevcap[t] < a->n) { tlevcap[t] = 2 * a->n; tlev[t] = xrealloc(tlev[t], tlevcap[t] * sizeof(i64)); }
        for (i64 k = 0; k < a->n; k++) { i64 v = level_fp(&a->v[k], n); tlev[t][k] = v; bh[hb(v)]++; }
        tmax = t; P(p_teval[t] += a->n;)
        for (i64 j = KT[t - 1] + 1; j <= KT[t]; j++) { c += bh[j]; if (c <= j) { h = j; break; } }
    }
    if (h < 0) {
        fprintf(stderr, "DIAG n=%lld: t0n=%lld fn=%lld tiers:", (long long)n, (long long)t0n, (long long)fn);
        for (int t = 1; t <= NT; t++) fprintf(stderr, " %lld", (long long)tier[t].n);
        fprintf(stderr, "\nDIAG cumulative v(h):");
        { i64 cc = 0, nx = 1; for (i64 j = 0; j <= HMAX + 1; j++) { cc += bh[j]; if (j + 1 == nx || j == HMAX) { fprintf(stderr, " v(%lld)=%lld", (long long)j, (long long)cc); nx *= 2; } } }
        fprintf(stderr, "\nDIAG lowest lines (i a dv dn level):\n");
        for (i64 k = 0; k < t0n; k++) fprintf(stderr, "  T0 %lld %d %d %lld %lld\n", (long long)T0[k].i, T0[k].a, T0[k].dv, (long long)T0[k].dn, (long long)levs[k]);
        for (i64 k = 0; k < fn; k++) fprintf(stderr, "  F  %lld %d %d %lld %lld\n", (long long)F[k].l.i, F[k].l.a, F[k].l.dv, (long long)F[k].l.dn, (long long)flev[k]);
        int shown = 0;
        for (int t = 1; t <= NT && shown < 60; t++) for (i64 k = 0; k < tier[t].n && shown < 60; k++) if (tlev[t][k] <= 64) { Line *l = &tier[t].v[k]; fprintf(stderr, "  T%d %lld %d %d %lld %lld\n", t, (long long)l->i, l->a, l->dv, (long long)l->dn, (long long)tlev[t][k]); shown++; }
        die("height cap exceeded", n);
    }
    if (c != h) die("v(h) != h", n);
    for (i64 k = 0; k < t0n; k++) bh[hb(levs[k])] = 0;
    for (i64 k = 0; k < fn; k++) bh[hb(flev[k])] = 0;
    for (int t = 1; t <= tmax; t++) for (i64 k = 0; k < tstart[t]; k++) bh[hb(tlev[t][k])] = 0;

    pendn = 0;
    for (i64 k = 0; k < t0n;) {
        L0 *l = &T0[k]; i64 lev = levs[k];
        if (lev <= h) {
            i64 ndv = h - l->a, ndn = n - l->i;
            if (steeper(ndv, ndn, l->dv, l->dn)) {
                ppush(mkline(l->i, l->a, ndv, ndn), -1);
                T0[k] = T0[--t0n]; levs[k] = levs[t0n];
                continue;
            }
        } else if (lev > K0) {                       // rising line that left T0's range
            ppush(l0_line(l), lev);
            T0[k] = T0[--t0n]; levs[k] = levs[t0n];
            continue;
        }
        k++;
    }
    { i64 w = 0;
      for (i64 k = 0; k < fn; k++) {
          Line *l = &F[k].l;
          if (flev[k] <= h) {
              i64 ndv = h - l->a, ndn = n - l->i;
              if (steeper(ndv, ndn, l->dv, l->dn)) { ppush(mkline(l->i, l->a, ndv, ndn), -1); continue; }
          }
          F[w++] = F[k];
      }
      fn = w; }
    for (int t = 1; t <= tmax; t++) {
        Vec *a = &tier[t]; i64 w = 0;
        for (i64 k = 0; k < tstart[t]; k++) {
            Line l = a->v[k]; i64 lev = tlev[t][k];
            if (lev <= h) {
                i64 ndv = h - l.a, ndn = n - l.i;
                if (steeper(ndv, ndn, l.dv, l.dn)) { ppush(mkline(l.i, l.a, ndv, ndn), -1); continue; }
            }
            if (lev > KT[t]) { ppush(l, lev); continue; }
            a->v[w++] = l;
        }
        a->n = w;
    }
    for (i64 k = 0; k < pendn; k++) {
        Line l = pend[k].l; i64 lev = pend[k].lev;
        if (lev < 0) { lev = h + cdiv_fp(l.dv, l.dn, l.inv); if (lev < 0) lev = 0; }   // pivoted: f(n+1) = h + dv/dn
        place(l, lev, n + 1);
    }
    P(p_pend += pendn; p_tmax[tmax]++; p_slow += mach_absolute_time() - tk;)
    return h;
}

// ---------------------------------------------------------------- run state, output, checkpoints
static i64 cnt[HMAX + 1], first[HMAX + 1];
static i64 maxa = -1, sum = 0, nextn = 1;        // nextn: next term to compute
static u64 hash = 0xcbf29ce484222325ULL;
static const char *dir;
static FILE *evf, *progf, *seqf;
static char seqpath[4096];
static unsigned char *obuf; static size_t obn;
#define OBUF (1 << 22)

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void wall(char *s, size_t z) { time_t t = time(NULL); strftime(s, z, "%Y-%m-%dT%H:%M:%S", localtime(&t)); }
static void oflush(void) {
    if (obn && seqf) { if (fwrite(obuf, 1, obn, seqf) != obn) die("sequence write failed", nextn); }
    obn = 0;
}
static void seq_open(i64 start) {
    snprintf(seqpath, sizeof seqpath, "%s/seq/seq_%015lld.u8.part", dir, (long long)start);
    seqf = fopen(seqpath, "wb");
    if (!seqf) die("cannot open sequence chunk", start);
}
static void seq_close(void) {              // complete chunk: drop the .part suffix
    oflush();
    if (fclose(seqf) != 0) die("sequence close failed", nextn);
    char done[4096]; strcpy(done, seqpath); done[strlen(done) - 5] = 0;
    if (rename(seqpath, done) != 0) die("sequence rename failed", nextn);
    seqf = NULL;
}

#define W(x) do { if (fwrite(&(x), sizeof(x), 1, f) != 1) ok = 0; } while (0)
#define WA(p, k) do { if ((k) && fwrite((p), sizeof(*(p)), (k), f) != (size_t)(k)) ok = 0; } while (0)
#define R(x) do { if (fread(&(x), sizeof(x), 1, f) != 1) die("bad checkpoint", 0); } while (0)
#define RA(p, k) do { if ((k) && fread((p), sizeof(*(p)), (k), f) != (size_t)(k)) die("bad checkpoint", 0); } while (0)
static const u64 MAGIC = 0x323030636b344143ULL;   // "CA4ck002"
typedef struct { i64 i, a, dv, dn; } CkLine;     // on-disk line; layout is independent of the in-memory tiers

// Checkpoint = run statistics + the set of all retained sight lines.  Any build (any K0/tiers)
// can resume from it, and the verifier reads the same format.
static void checkpoint(void) {
    char tmp[4096], fin[4096], lat[4096];
    snprintf(tmp, sizeof tmp, "%s/ckpt/ck_%015lld.bin.tmp", dir, (long long)(nextn - 1));
    snprintf(fin, sizeof fin, "%s/ckpt/ck_%015lld.bin", dir, (long long)(nextn - 1));
    snprintf(lat, sizeof lat, "%s/ckpt/latest", dir);
    FILE *f = fopen(tmp, "wb"); if (!f) die("cannot write checkpoint", nextn);
    int ok = 1; i64 hm = HMAX, nl = t0n + fn;
    for (int t = 1; t <= NT; t++) nl += tier[t].n;
    W(MAGIC); W(hm); W(nextn); W(hash); W(sum); W(maxa); W(nslow);
    WA(cnt, HMAX + 1); WA(first, HMAX + 1);
    W(nl);
    for (i64 k = 0; k < t0n; k++) { CkLine c = {T0[k].i, T0[k].a, T0[k].dv, T0[k].dn}; W(c); }
    for (i64 k = 0; k < fn; k++) { CkLine c = {F[k].l.i, F[k].l.a, F[k].l.dv, F[k].l.dn}; W(c); }
    for (int t = 1; t <= NT; t++) for (i64 k = 0; k < tier[t].n; k++) { Line *l = &tier[t].v[k]; CkLine c = {l->i, l->a, l->dv, l->dn}; W(c); }
    W(MAGIC);
    if (fflush(f) != 0 || fsync(fileno(f)) != 0) ok = 0;
    if (fclose(f) != 0) ok = 0;
    if (!ok) die("checkpoint write failed", nextn);
    if (rename(tmp, fin) != 0) die("checkpoint rename failed", nextn);
    FILE *g = fopen(lat, "w"); if (!g) die("cannot write latest", nextn);
    fprintf(g, "%s\n", fin); fclose(g);
}
static void restore(const char *path) {
    FILE *f = fopen(path, "rb"); if (!f) die("cannot open checkpoint", 0);
    u64 m; i64 hm, nl;
    R(m); R(hm);
    if (m != MAGIC || hm != HMAX) die("checkpoint format/HMAX mismatch", 0);
    R(nextn); R(hash); R(sum); R(maxa); R(nslow);
    RA(cnt, HMAX + 1); RA(first, HMAX + 1);
    R(nl);
    for (i64 k = 0; k < nl; k++) {
        CkLine c; R(c);
        i64 lev = c.a + ceildiv(c.dv * (nextn - c.i), c.dn); if (lev < 0) lev = 0;
        if (lev > HMAX && c.dv >= 0) continue;
        place(mkline(c.i, c.a, c.dv, c.dn), lev, nextn);
    }
    R(m); if (m != MAGIC) die("checkpoint trailer mismatch", 0);
    fclose(f);
}

// ---------------------------------------------------------------- segment verification mode
// city2 -a ckptA|0 -b ckptB [-H cap] [-v seqchunk|-] recomputes (A, B] (this program has no
// memo layer, so it independently checks city3 output), compares stats, the stored terms and the
// sight lines with level <= cap against B, prints OK/FAIL and exits 0 iff everything matches.
typedef struct { i64 i, a, dv, dn; } VL;
static int cmp_vl(const void *x, const void *y) {
    const VL *p = x, *q = y;
    if (p->i != q->i) return p->i < q->i ? -1 : 1;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    i128 l = (i128)p->dv * q->dn, r = (i128)q->dv * p->dn;
    return l < r ? -1 : l > r;
}
static i64 vlevel(i64 i, i64 a, i64 dv, i64 dn, i64 m) { i64 v = a + ceildiv(dv * (m - i), dn); return v < 0 ? 0 : v; }
static int verify_end(const char *pb, i64 H, i64 n1) {
    FILE *f = fopen(pb, "rb"); if (!f) die("cannot open checkpoint B", 0);
    u64 m, bh_; i64 hm, bn, bs, bm, bsl, nl;
    R(m); R(hm); if (m != MAGIC || hm != HMAX) die("bad checkpoint B", 0);
    R(bn); R(bh_); R(bs); R(bm); R(bsl);
    i64 *bc = malloc((HMAX + 1) * sizeof(i64)), *bf = malloc((HMAX + 1) * sizeof(i64));
    RA(bc, HMAX + 1); RA(bf, HMAX + 1); R(nl);
    VL *theirs = malloc((nl + 1) * sizeof(VL)); i64 nt = 0;
    for (i64 k = 0; k < nl; k++) { CkLine c; R(c); if (vlevel(c.i, c.a, c.dv, c.dn, n1) <= H) theirs[nt++] = (VL){c.i, c.a, c.dv, c.dn}; }
    fclose(f);
    int bad = 0;
    if (bn != n1) { fprintf(stderr, "FAIL: B is at %lld, recomputed to %lld\n", (long long)bn, (long long)n1); bad = 1; }
    if (bh_ != hash || bs != sum || bm != maxa) { fprintf(stderr, "FAIL: hash/sum/max differ (%016llx vs %016llx)\n", (unsigned long long)hash, (unsigned long long)bh_); bad = 1; }
    if (memcmp(bc, cnt, sizeof cnt) || memcmp(bf, first, sizeof first)) { fprintf(stderr, "FAIL: counts/first appearances differ\n"); bad = 1; }
    i64 cap = t0n + fn; for (int t = 1; t <= NT; t++) cap += tier[t].n;
    VL *mine = malloc((cap + 1) * sizeof(VL)); i64 nm = 0;
    for (i64 k = 0; k < t0n; k++) if (vlevel(T0[k].i, T0[k].a, T0[k].dv, T0[k].dn, n1) <= H) mine[nm++] = (VL){T0[k].i, T0[k].a, T0[k].dv, T0[k].dn};
    for (i64 k = 0; k < fn; k++) { Line *l = &F[k].l; if (vlevel(l->i, l->a, l->dv, l->dn, n1) <= H) mine[nm++] = (VL){l->i, l->a, l->dv, l->dn}; }
    for (int t = 1; t <= NT; t++) for (i64 k = 0; k < tier[t].n; k++) { Line *l = &tier[t].v[k]; if (vlevel(l->i, l->a, l->dv, l->dn, n1) <= H) mine[nm++] = (VL){l->i, l->a, l->dv, l->dn}; }
    qsort(mine, nm, sizeof(VL), cmp_vl); qsort(theirs, nt, sizeof(VL), cmp_vl);
    if (nm != nt) { fprintf(stderr, "FAIL: %lld lines <= %lld vs %lld in B\n", (long long)nm, (long long)H, (long long)nt); bad = 1; }
    else for (i64 k = 0; k < nm; k++) if (cmp_vl(&mine[k], &theirs[k])) { fprintf(stderr, "FAIL: sight line of building %lld differs\n", (long long)mine[k].i); bad = 1; break; }
    return bad;
}

static void mkdirs(const char *d) {
    char p[4096];
    snprintf(p, sizeof p, "%s", d); mkdir(p, 0755);
    snprintf(p, sizeof p, "%s/ckpt", d); mkdir(p, 0755);
    snprintf(p, sizeof p, "%s/seq", d); mkdir(p, 0755);
}

int main(int argc, char **argv) {
    i64 N = 1000000, ck = 1LL << 32; int wseq = 0, resume = 0, opt;
    const char *va = NULL, *vb = NULL, *vs = NULL; i64 vH = 2048; FILE *vsf = NULL;
    dir = "run";
    while ((opt = getopt(argc, argv, "N:d:c:sra:b:H:v:")) != -1) {
        if (opt == 'a') { va = optarg; continue; } if (opt == 'b') { vb = optarg; continue; }
        if (opt == 'H') { vH = atoll(optarg); continue; } if (opt == 'v') { vs = optarg; continue; }
        if (opt == 'N') N = (i64)strtod(optarg, NULL);
        else if (opt == 'd') dir = optarg;
        else if (opt == 'c') ck = (i64)strtod(optarg, NULL);
        else if (opt == 's') wseq = 1;
        else if (opt == 'r') resume = 1;
        else { fprintf(stderr, "usage: %s -N terms -d dir [-c interval] [-s] [-r]\n", argv[0]); return 1; }
    }
    if (N >= NLIMIT) die("N too large for 64-bit arithmetic bounds", N);
    { static const i64 tb[] = {TIERS}; KT[0] = K0; NT = 0;
      for (size_t k = 0; k < sizeof tb / sizeof tb[0]; k++) if (tb[k] > KT[NT] && tb[k] < HMAX) KT[++NT] = tb[k];
      KT[++NT] = HMAX; }
    for (int t = 1; t <= NT; t++) maint[t] = MAINT_ADD;
    bh = calloc(HMAX + 2, sizeof(i64));
    obuf = malloc(OBUF);
    if (vb) {                                  // segment verification mode
        if (!va) die("-b needs -a", 0);
        if (strcmp(va, "0") != 0) restore(va);
        FILE *g = fopen(vb, "rb"); u64 m; i64 hm, bn;
        if (!g || fread(&m, 8, 1, g) != 1 || fread(&hm, 8, 1, g) != 1 || fread(&bn, 8, 1, g) != 1) die("cannot read checkpoint B", 0);
        fclose(g);
        N = bn - 1; ck = NLIMIT; dir = NULL;
        if (vs) { vsf = strcmp(vs, "-") == 0 ? stdin : fopen(vs, "rb"); if (!vsf) die("cannot open sequence chunk", 0); }
    }
    char path[4096];
    if (vb) goto vstart;
    mkdirs(dir);
    if (resume) {
        snprintf(path, sizeof path, "%s/ckpt/latest", dir);
        FILE *g = fopen(path, "r"); char ck_path[4096];
        if (!g || !fgets(ck_path, sizeof ck_path, g)) die("no checkpoint to resume from", 0);
        fclose(g); ck_path[strcspn(ck_path, "\n")] = 0;
        restore(ck_path);
    }
    snprintf(path, sizeof path, "%s/events.log", dir); evf = fopen(path, "a");
    snprintf(path, sizeof path, "%s/progress.log", dir); progf = fopen(path, "a");
    if (!evf || !progf) die("cannot open logs", 0);
    { char ws[64]; wall(ws, sizeof ws);
      fprintf(progf, "# %s start at n=%lld target N=%lld K0=%d NT=%d HMAX=%d tiers:", ws, (long long)nextn, (long long)N, K0, NT, HMAX);
      for (int t = 1; t <= NT; t++) fprintf(progf, " %lld", (long long)KT[t]);
      fprintf(progf, "\n");
      fflush(progf); }
    if (wseq) seq_open(nextn);
vstart:;

    i64 nextck = ((nextn - 1) / ck + 1) * ck, nextprog = ((nextn - 1) / (1LL << 30) + 1) << 30;
    double t0 = now(), tl = t0; i64 nl = nextn, nstart = nextn;
    for (i64 n = nextn; n <= N; n++) {
        // --- T0: evaluate at n, advance to n+1
        uint32_t hist[K0 + 2] = {0};
        P(p_t0 += t0n;)
        for (i64 k = 0; k < t0n; k++) {
            L0 *l = &T0[k];
            i64 lev = l->Q + (l->R != 0); lev = lev < 0 ? 0 : lev;
            levs[k] = lev;
            hist[lev <= K0 ? lev : K0 + 1]++;
            i64 R = l->R + l->rd, o = R >= l->dn;
            l->R = o ? R - l->dn : R; l->Q += l->qd + o;
        }
        uint32_t c = 0, mask = 0;
        for (int j = 0; j <= K0; j++) { c += hist[j]; mask |= (uint32_t)(c <= (uint32_t)j) << j; }
        i64 h;
        if (mask) {
            h = __builtin_ctz(mask);
#if FASTPATH == 1
            for (i64 k = 0; k < t0n;) {
                i64 lev = levs[k];
                if (lev <= h) {
                    L0 *l = &T0[k];
                    i64 ndv = h - l->a, ndn = n - l->i;
                    if (steeper(ndv, ndn, l->dv, l->dn)) {
                        i64 qd, rd;
                        if (ndn == 1) { qd = ndv; rd = 0; }
                        else if (ndv >= 0 && ndv < ndn) { qd = 0; rd = ndv; }
                        else if (ndv < 0 && -ndv <= ndn) { qd = -1; rd = ndv + ndn; }
                        else { qd = (i64)floor((double)ndv / (double)ndn); rd = ndv - qd * ndn; }
                        l->dv = (int32_t)ndv; l->dn = ndn; l->qd = qd; l->rd = rd;
                        l->Q = h + qd; l->R = rd;
                    }
                    k++;
                } else if (lev > K0) {
                    int t = tier_of(lev);
                    if (t) vpush(&tier[t], l0_line(&T0[k]));
                    T0[k] = T0[--t0n]; levs[k] = levs[t0n];
                } else k++;
            }
#else
            int nv = 0;
            for (i64 k = 0; k < t0n; k++) { vis[nv] = (int)k; nv += levs[k] <= h; }
            for (int z = 0; z < nv; z++) {
                L0 *l = &T0[vis[z]];
                i64 ndv = h - l->a, ndn = n - l->i;
                if (steeper(ndv, ndn, l->dv, l->dn)) {
                    i64 qd, rd;
                    if (ndn == 1) { qd = ndv; rd = 0; }
                    else if (ndv >= 0 && ndv < ndn) { qd = 0; rd = ndv; }
                    else if (ndv < 0 && -ndv <= ndn) { qd = -1; rd = ndv + ndn; }
                    else { qd = (i64)floor((double)ndv / (double)ndn); rd = ndv - qd * ndn; }
                    l->dv = (int32_t)ndv; l->dn = ndn; l->qd = qd; l->rd = rd;
                    l->Q = h + qd; l->R = rd;
                }
            }
            if (hist[K0 + 1]) {
                for (i64 k = 0; k < t0n;) {
                    if (levs[k] > K0) {
                        int t = tier_of(levs[k]);
                        if (t) vpush(&tier[t], l0_line(&T0[k]));
                        T0[k] = T0[--t0n]; levs[k] = levs[t0n];
                    } else k++;
                }
            }
#endif
        } else {
            h = slow_path(n);
        }
        // --- the new building, F descents, upkeep
        if (t0n == t0cap) t0_grow();
        T0[t0n++] = (L0){0, 0, -h, 0, 1, n, (int32_t)h, (int32_t)-h};
        while (fn > 0 && F[0].D <= n + 1) {
            Line l = F[0].l;
            memmove(F, F + 1, (fn - 1) * sizeof(FL)); fn--;
            t0_add(l, n + 1);
        }
        if ((n & 255) == 0)
            for (int t = 1; t <= NT; t++) if (tier[t].n > maint[t]) maintain(t, n + 1);

        // --- bookkeeping
        cnt[h]++; sum += h;
        hash = (hash ^ (u64)h) * 0x100000001b3ULL;
        if (vb) {
            if (!first[h]) first[h] = n;
            if (h > maxa) maxa = h;
            if (vsf) {
                int b = getc(vsf); i64 v = b;
                if (b == 255) { int lo = getc(vsf), hi = getc(vsf); v = (lo < 0 || hi < 0) ? -1 : (lo | (hi << 8)); }
                if (v != h) { printf("FAIL stored term a(%lld)=%lld, recomputed %lld\n", (long long)n, (long long)v, (long long)h); return 1; }
            }
            continue;
        }
        if (!first[h]) { first[h] = n; fprintf(evf, "first %lld %lld\n", (long long)h, (long long)n); fflush(evf); }
        if (h > maxa) { maxa = h; fprintf(evf, "record %lld %lld\n", (long long)h, (long long)n); fflush(evf); }
        if (wseq) {
            if (obn + 3 > OBUF) oflush();
            if (h < 255) obuf[obn++] = (unsigned char)h;
            else { obuf[obn++] = 255; obuf[obn++] = h & 255; obuf[obn++] = (unsigned char)(h >> 8); }
        }
        if (n == nextprog || n == N || n == nextck) {
            nextn = n + 1;
            if (n == nextprog || n == N) {
                double t = now(); char ws[64]; wall(ws, sizeof ws);
                i64 tot = 0; for (int t2 = 1; t2 <= NT; t2++) tot += tier[t2].n;
                i64 m0 = 0; while (first[m0]) m0++;
                fprintf(progf, "%s n=%lld %.2f ns/term hash=%016llx sum=%lld max=%lld mex=%lld t0=%lld F=%lld tiers=%lld slow=%.3f%%\n",
                        ws, (long long)n, 1e9 * (t - tl) / (n - nl + 1), (unsigned long long)hash, (long long)sum, (long long)maxa,
                        (long long)m0, (long long)t0n, (long long)fn, (long long)tot, 100.0 * nslow / n);
                fflush(progf); tl = t; nl = n + 1;
                if (n == nextprog) nextprog += 1LL << 30;
            }
            if (n == nextck || n == N) {
                if (wseq) seq_close();
                checkpoint();
                if (wseq && n < N) seq_open(n + 1);
                if (n == nextck) nextck += ck;
            }
        }
    }
    double el = now() - t0;
    if (vb) {
        int bad = verify_end(vb, vH, N + 1);
        if (vsf && getc(vsf) != EOF) { fprintf(stderr, "FAIL: sequence chunk has extra data\n"); bad = 1; }
        printf("%s segment %lld..%lld (city2 recompute)  H=%lld  hash=%016llx  max=%lld  %.1f ns/term%s\n", bad ? "FAIL" : "OK", (long long)nstart, (long long)N,
               (long long)vH, (unsigned long long)hash, (long long)maxa, 1e9 * el / (N - nstart + 1), vsf ? "  (stored sequence checked)" : "");
        return bad;
    }
#ifdef PROF
    { mach_timebase_info_data_t tb; mach_timebase_info(&tb); double sc = (double)tb.numer / tb.denom * 1e-9; i64 NN = N - nstart + 1;
      fprintf(stderr, "slow: %.2fs (%.0f%%) %.0f ns/call  maint: %.2fs (%.0f%%)  total %.2fs\n", p_slow*sc, 100*p_slow*sc/el, 1e9*p_slow*sc/nslow, p_maint*sc, 100*p_maint*sc/el, el);
      fprintf(stderr, "per term: t0 lines %.2f  F evals %.2f  pend %.2f  maint evals %.2f\n", (double)p_t0/NN, (double)p_feval/NN, (double)p_pend/NN, (double)p_mev/NN);
      for (int t = 1; t <= NT; t++) fprintf(stderr, "  tier %d (<=%lld) scan evals/term %.2f  slow ending here %lld  size %lld\n", t, (long long)KT[t], (double)p_teval[t]/NN, (long long)p_tmax[t], (long long)tier[t].n); }
#endif
    fprintf(stderr, "done: n=%lld  %.1f ns/term this session  max=%lld  sum=%lld  hash=%016llx\n",
            (long long)(nextn - 1), N >= nstart ? 1e9 * el / (N - nstart + 1) : 0.0, (long long)maxa, (long long)sum, (unsigned long long)hash);
    return 0;
}
