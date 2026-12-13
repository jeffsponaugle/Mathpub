// city.c -- fast generator for OEIS A400000, the city-building sequence.
//
// Building i has height a_i.  For every earlier building i we keep its horizon slope
// s_i = dv/dn (dn > 0): the steepest slope from (i,a_i) to any later building
// (initially -a_i, i.e. the ground at i+1).  Building i is visible from (n,h) iff
// h >= f_i(n) = a_i + s_i*(n-i), so with level_i(n) = max(0, ceil(f_i(n))):
//     v_n(h) = #{i : level_i(n) <= h},     a_n = min{h : v_n(h) <= h}   (then v_n(a_n) = a_n).
// Once a_n is known, every building visible from (n,a_n) pivots its horizon to pass
// through (n,a_n).  This is R. Sigrist's method; the speedup here is in which lines
// get looked at each step:
//   * lines with s_i >= 0 only ever rise, so they are binned into tiers by level, and a
//     tier is only examined when the search for a_n actually reaches its height range;
//   * tier 0 (level <= K0) holds the few low lines and is updated incrementally with
//     no divisions; ~95% of terms are decided by tier 0 alone;
//   * falling lines (s_i < 0) sit in a list F ordered by the time they descend into
//     tier 0's range.
// Lines above HMAX can never be seen again from any height <= HMAX and are dropped; the
// program aborts if some a_n would ever exceed HMAX.

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef int64_t i64;
typedef __int128 i128;

#define HMAX 65535
#ifndef K0
#define K0 8
#endif
#define NT 7
static const i64 KT[NT + 1] = {K0, 24, 64, 192, 768, 3072, 12288, HMAX};

typedef struct { i64 i, a, dv, dn; } Line;
typedef struct { i64 i, a, dv, dn, Q, R, qd, rd; } L0;   // f(n) = Q + R/dn, 0 <= R < dn
typedef struct { Line l; i64 D; } FL;                     // D = first time level <= K0

static inline i64 floordiv(i64 x, i64 y) { i64 q = x / y; return q - ((x % y) < 0); }
static inline i64 ceildiv(i64 x, i64 y) { i64 q = x / y; return q + ((x % y) > 0); }
static inline i64 level_at(const Line *l, i64 m) {
    i64 v = l->a + ceildiv(l->dv * (m - l->i), l->dn);
    return v < 0 ? 0 : v;
}
static inline int steeper(i64 dv1, i64 dn1, i64 dv0, i64 dn0) { return (i128)dv1 * dn0 > (i128)dv0 * dn1; }

typedef struct { Line *v; i64 n, cap; } Vec;
static void vpush(Vec *a, Line l) {
    if (a->n == a->cap) { a->cap = a->cap ? 2 * a->cap : 1024; a->v = realloc(a->v, a->cap * sizeof(Line)); }
    a->v[a->n++] = l;
}

static L0 *T0; static i64 t0n, t0cap;
static i64 *levs;
static Vec tier[NT + 1];
static i64 maint[NT + 1];
static FL *F; static i64 fn, fcap; static i64 *flev;
static i64 *tlev[NT + 1]; static i64 tlevcap[NT + 1];
static i64 *bh;
static Vec pend;
static i64 nslow;
#ifdef PROF
#include <mach/mach_time.h>
static i64 p_t0eval, p_feval, p_teval[NT+1], p_tmax[NT+1], p_maint, p_slowticks, p_place;
#define P(x) x
#else
#define P(x)
#endif

static int tier_of(i64 lev) {
    for (int t = 1; t <= NT; t++) if (lev <= KT[t]) return t;
    return 0;
}
static void t0_add(Line l, i64 m) {
    if (t0n == t0cap) { t0cap = t0cap ? 2 * t0cap : 256; T0 = realloc(T0, t0cap * sizeof(L0)); levs = realloc(levs, t0cap * sizeof(i64)); }
    i64 x = l.dv * (m - l.i), q = floordiv(x, l.dn), qd = floordiv(l.dv, l.dn);
    T0[t0n++] = (L0){l.i, l.a, l.dv, l.dn, l.a + q, x - q * l.dn, qd, l.dv - qd * l.dn};
}
static void f_add(Line l) {
    i64 D = l.i + ceildiv((l.a - K0) * l.dn, -l.dv);
    if (fn == fcap) { fcap = fcap ? 2 * fcap : 64; F = realloc(F, fcap * sizeof(FL)); flev = realloc(flev, fcap * sizeof(i64)); }
    i64 k = fn++;
    while (k > 0 && F[k - 1].D > D) { F[k] = F[k - 1]; k--; }
    F[k] = (FL){l, D};
}
// put a line where it belongs for step m
static void place(Line l, i64 m) {
    i64 lev = level_at(&l, m);
    if (lev <= K0) t0_add(l, m);
    else if (l.dv < 0) f_add(l);
    else { int t = tier_of(lev); if (t) vpush(&tier[t], l); }
}
static void maintain(int t, i64 m) {
    Vec *a = &tier[t]; i64 w = 0;
    P(p_maint += a->n;)
    for (i64 k = 0; k < a->n; k++) {
        i64 lev = level_at(&a->v[k], m);
        if (lev > KT[t]) { int t2 = tier_of(lev); if (t2) vpush(&tier[t2], a->v[k]); }
        else a->v[w++] = a->v[k];
    }
    a->n = w;
    maint[t] = 2 * w + 4096;
}

// search beyond tier 0; returns a_n and leaves every structure ready for step n+1
static i64 slow_path(i64 n) {
    nslow++;
    P(uint64_t tk0 = mach_absolute_time();)
    P(p_feval += fn;)
    for (i64 k = 0; k < t0n; k++) bh[levs[k] <= HMAX ? levs[k] : HMAX + 1]++;
    for (i64 k = 0; k < fn; k++) { i64 v = level_at(&F[k].l, n); flev[k] = v; bh[v <= HMAX ? v : HMAX + 1]++; }
    i64 c = 0, h = -1;
    for (i64 j = 0; j <= K0; j++) c += bh[j];
    int tmax = 0; i64 tstart[NT + 1];
    for (int t = 1; t <= NT && h < 0; t++) {
        Vec *a = &tier[t];
        tstart[t] = a->n;
        if (tlevcap[t] < a->n) { tlevcap[t] = 2 * a->n; tlev[t] = realloc(tlev[t], tlevcap[t] * sizeof(i64)); }
        for (i64 k = 0; k < a->n; k++) { i64 v = level_at(&a->v[k], n); tlev[t][k] = v; bh[v <= HMAX ? v : HMAX + 1]++; }
        tmax = t;
        P(p_teval[t] += a->n;)
        for (i64 j = KT[t - 1] + 1; j <= KT[t]; j++) { c += bh[j]; if (c <= j) { h = j; break; } }
    }
    if (h < 0) { fprintf(stderr, "FATAL: height cap %d exceeded at n=%lld\n", HMAX, (long long)n); exit(2); }
    if (c != h) { fprintf(stderr, "FATAL: v(h)=%lld != h=%lld at n=%lld\n", (long long)c, (long long)h, (long long)n); exit(3); }
    // clear the histogram
    for (i64 k = 0; k < t0n; k++) bh[levs[k] <= HMAX ? levs[k] : HMAX + 1] = 0;
    for (i64 k = 0; k < fn; k++) bh[flev[k] <= HMAX ? flev[k] : HMAX + 1] = 0;
    for (int t = 1; t <= tmax; t++) for (i64 k = 0; k < tstart[t]; k++) bh[tlev[t][k] <= HMAX ? tlev[t][k] : HMAX + 1] = 0;
    // pivot everything visible from (n,h); re-file whatever moved
    pend.n = 0;
    for (i64 k = 0; k < t0n;) {
        L0 *l = &T0[k]; i64 lev = levs[k];
        if (lev <= h) {
            i64 ndv = h - l->a, ndn = n - l->i;
            if (steeper(ndv, ndn, l->dv, l->dn)) {
                vpush(&pend, (Line){l->i, l->a, ndv, ndn});
                T0[k] = T0[--t0n]; levs[k] = levs[t0n];
                continue;
            }
        } else if (lev > K0) {
            vpush(&pend, (Line){l->i, l->a, l->dv, l->dn});
            T0[k] = T0[--t0n]; levs[k] = levs[t0n];
            continue;
        }
        l->Q += l->qd; l->R += l->rd; if (l->R >= l->dn) { l->R -= l->dn; l->Q++; }
        k++;
    }
    { i64 w = 0;
      for (i64 k = 0; k < fn; k++) {
          Line *l = &F[k].l;
          if (flev[k] <= h) {
              i64 ndv = h - l->a, ndn = n - l->i;
              if (steeper(ndv, ndn, l->dv, l->dn)) { vpush(&pend, (Line){l->i, l->a, ndv, ndn}); continue; }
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
                if (steeper(ndv, ndn, l.dv, l.dn)) { l.dv = ndv; l.dn = ndn; vpush(&pend, l); continue; }
            }
            if (lev > KT[t]) { vpush(&pend, l); continue; }
            a->v[w++] = l;
        }
        a->n = w;
    }
    for (i64 k = 0; k < pend.n; k++) place(pend.v[k], n + 1);
    P(p_place += pend.n; p_tmax[tmax]++; p_slowticks += mach_absolute_time() - tk0;)
    return h;
}

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

int main(int argc, char **argv) {
    i64 N = argc > 1 ? atoll(argv[1]) : 10000;
    int mode = argc > 2 ? atoi(argv[2]) : 0;      // 0: stats+hash, 1: print "n a(n)", 2: raw uint8 stream (255 = escape + uint16)
    bh = calloc(HMAX + 2, sizeof(i64));
    for (int t = 1; t <= NT; t++) maint[t] = 4096;
    static i64 cnt[HMAX + 1], first[HMAX + 1];
    i64 maxa = -1, sum = 0; uint64_t hash = 0xcbf29ce484222325ULL;
    double t0 = now(), tlast = t0;
    for (i64 n = 1; n <= N; n++) {
        uint32_t hist[K0 + 2] = {0};
        P(p_t0eval += t0n;)
        for (i64 k = 0; k < t0n; k++) {
            i64 lev = T0[k].Q + (T0[k].R != 0);
            lev = lev < 0 ? 0 : lev;
            levs[k] = lev;
            hist[lev <= K0 ? lev : K0 + 1]++;
        }
        i64 h = -1;
        { uint32_t c = 0; for (int j = 0; j <= K0; j++) { c += hist[j]; if (c <= (uint32_t)j) { h = j; break; } } }
        if (h >= 0) {
            for (i64 k = 0; k < t0n;) {
                L0 *l = &T0[k]; i64 lev = levs[k];
                if (lev <= h) {
                    i64 ndv = h - l->a, ndn = n - l->i;
                    if (ndv * l->dn > l->dv * ndn) {
                        l->dv = ndv; l->dn = ndn;
                        l->qd = floordiv(ndv, ndn); l->rd = ndv - l->qd * ndn;
                        l->Q = h + l->qd; l->R = l->rd;
                        k++; continue;
                    }
                } else if (lev > K0) {
                    int t = tier_of(lev);
                    if (t) vpush(&tier[t], (Line){l->i, l->a, l->dv, l->dn});
                    T0[k] = T0[--t0n]; levs[k] = levs[t0n];
                    continue;
                }
                l->Q += l->qd; l->R += l->rd; if (l->R >= l->dn) { l->R -= l->dn; l->Q++; }
                k++;
            }
        } else {
            h = slow_path(n);
        }
        // the new building
        t0_add((Line){n, h, -h, 1}, n + 1);
        while (fn > 0 && F[0].D <= n + 1) {
            Line l = F[0].l;
            memmove(F, F + 1, (fn - 1) * sizeof(FL)); fn--;
            t0_add(l, n + 1);
        }
        if ((n & 255) == 0)
            for (int t = 1; t <= NT; t++) if (tier[t].n > maint[t]) maintain(t, n + 1);

        cnt[h]++; sum += h;
        hash = (hash ^ (uint64_t)h) * 0x100000001b3ULL;
        if (h > maxa) { maxa = h; if (mode == 0) fprintf(stderr, "record %lld at %lld\n", (long long)h, (long long)n); }
        if (!first[h]) first[h] = n;
        if (mode == 1) printf("%lld %lld\n", (long long)n, (long long)h);
        else if (mode == 2) { if (h < 255) putchar((int)h); else { putchar(255); putchar(h & 255); putchar(h >> 8); } }
        if ((n & ((1 << 24) - 1)) == 0) {
            double t = now();
            if (mode != 1) {
                i64 tot = 0; for (int t2 = 1; t2 <= NT; t2++) tot += tier[t2].n;
                fprintf(stderr, "n=%lld  %.1f ns/term  t0=%lld F=%lld tiers=%lld  slow=%.3f%%  hash=%016llx\n",
                        (long long)n, 1e9 * (t - tlast) / (1 << 24), (long long)t0n, (long long)fn, (long long)tot,
                        100.0 * nslow / n, (unsigned long long)hash);
            }
            tlast = t;
        }
    }
    double el = now() - t0;
#ifdef PROF
    { mach_timebase_info_data_t tb; mach_timebase_info(&tb);
      double slow_s = p_slowticks * (double)tb.numer / tb.denom * 1e-9;
      fprintf(stderr, "per term: t0 evals %.2f  F evals %.2f  maint evals %.2f  placed %.3f\n", (double)p_t0eval/N, (double)p_feval/N, (double)p_maint/N, (double)p_place/N);
      for (int t = 1; t <= NT; t++) fprintf(stderr, "  tier %d (<=%lld): evals/term %.2f  slow paths ending here %lld  size now %lld\n", t, (long long)KT[t], (double)p_teval[t]/N, (long long)p_tmax[t], (long long)tier[t].n);
      fprintf(stderr, "slow path time %.2fs of %.2fs (%.0f%%), %.0f ns per slow call\n", slow_s, el, 100*slow_s/el, 1e9*slow_s/nslow); }
#endif
    if (mode != 1) {
        fprintf(stderr, "N=%lld  time=%.2fs  %.1f ns/term  max=%lld  sum=%lld  hash=%016llx\n",
                (long long)N, el, 1e9 * el / N, (long long)maxa, (long long)sum, (unsigned long long)hash);
        fprintf(stderr, "first appearances (A399763):");
        for (int h = 0; h <= 60; h++) fprintf(stderr, " %d:%lld", h, (long long)first[h]);
        fprintf(stderr, "\n");
    }
    return 0;
}
