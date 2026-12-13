// city11.c (city10 + tier NT-1 lines of replayed runs also kept as lazy blocks) -- generator for OEIS A400000 (the city-building sequence) with two-level memoization.
//
// Model (R. Sigrist's method): every earlier building i keeps its horizon slope s_i = dv/dn
// (dn > 0), the steepest slope from (i,a_i) to any later building (initially -a_i: the ground
// at i+1).  Building i is visible from (n,h) iff h >= f_i(n) = a_i + s_i*(n-i), so with
// level_i(n) = max(0, ceil(f_i(n))):
//     v_n(h) = #{i : level_i(n) <= h},    a_n = min{h : v_n(h) <= h}   (and then v_n(a_n) = a_n).
// After a_n is chosen, the buildings visible from (n,a_n) pivot their horizon through (n,a_n).
//
// Engine (as in city2): T0 holds lines with level <= K0, updated incrementally; rising lines
// above K0 sit in tiers by level and are only examined when the search reaches their range;
// falling lines above K0 sit in F, ordered by when they drop to K0.
//
// Memo (as in city3, now on two levels B = LB[1] < LB[2]): after a step with a(m) > B, every
// line with level <= B has just been pivoted through (m, a(m)), so the run of terms <= B that
// follows depends only on T0 and on the falling lines that are, or within LW steps will be,
// <= B, taken relative to the run start.  Each distinct run is simulated once and then replayed:
// its terms are emitted and the sight lines it leaves behind are inserted directly.  Level-1
// runs are simulated with a plain list of the tracked lines; level-2 runs by running the engine
// itself (with level-1 replays) on just the key lines.  A run is not replayed if some other
// falling line would drop to <= B before it ends, or if it would cross a checkpoint.
//
// The running FNV-1a hash of the terms is advanced over a replayed run in O(1): for terms < 256
// the low 8 bits of the hash evolve on their own, and the rest is affine.
//
// Lines above HMAX can never be seen again from height <= HMAX and are dropped; the run aborts
// if some a_n would exceed HMAX.  Requires n < 2^44.
//
// usage: city4 -N <terms> -d <rundir> [-c <checkpoint interval>] [-s] [-r]
//   -s  write the sequence to <rundir>/seq/: 1 byte per term; 255 + uint16 LE for 255..65534;
//       255 + 0xFFFF + uint32 LE for larger terms
//   -r  resume from <rundir>/ckpt/latest (checkpoints are interchangeable with city2/city3)

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <unistd.h>
#include <sys/stat.h>

typedef int64_t i64;
typedef uint64_t u64;
typedef __int128 i128;

#ifndef HMAX
#define HMAX 65535
#endif
#define NLIMIT (1LL << 44)
#ifndef K0
#define K0 8
#endif
#ifndef TIERS
#define TIERS 24, 64, 128, 192, 768, 4096
#endif
#ifndef MAINT_MUL
#define MAINT_MUL 16
#endif
#ifndef MAINT_ADD
#define MAINT_ADD 262144
#endif
#ifndef LEVEL_INT
#define LEVEL_INT 0          // 1: integer division (fast on Apple silicon); 0: float reciprocal (x86)
#endif
#ifndef B1
#define B1 64
#endif
#ifndef W1
#define W1 4096
#endif
#ifndef B2
#define B2 192
#endif
#ifndef W2
#define W2 65536
#endif
#ifndef LEVELS
#define LEVELS 2
#endif
#ifndef MEMCAP1
#define MEMCAP1 (2LL << 30)
#endif
#ifndef MEMCAP2
#define MEMCAP2 (8LL << 30)
#endif
#define MAXT 16
static const i64 LB[3] = {0, B1, B2}, LW[3] = {0, W1, W2};
static const i64 LMAX[3] = {0, 1 << 20, 1 << 24}, LCAP[3] = {0, MEMCAP1, MEMCAP2};
static const u64 FNVP = 0x100000001b3ULL;

typedef struct { i64 i, dn; int32_t a, dv; double inv; } Line;      // inv = 1.0/dn
typedef struct { i64 Q, R, qd, rd, dn, i; int32_t a, dv; } L0;      // f(n) = Q + R/dn, 0 <= R < dn
typedef struct { Line l; i64 D; } FL;                                 // D: first step with level <= K0
typedef struct { Line *v; i64 n, cap; } Vec;
typedef struct { Line l; i64 lev; } Pend;                             // lev >= 0: level at n+1 if known
typedef struct { i64 i, a, dv, dn; } CkLine;                          // plain line (also the on-disk form)

// ---------------------------------------------------------------- engine state
static i64 KT[MAXT + 1]; static int NT;
static L0 *T0; static i64 t0n, t0cap; static i64 *levs;
static Vec tier[MAXT + 1]; static i64 maint[MAXT + 1];
static FL *F; static i64 fn, fcap; static i64 *flev;
static i64 nextmaint;
static i64 *rdt; static i64 rdtcap;          // top tier NT: last step at which each line can be <= HMAX
struct Entry;
typedef struct { struct Entry *E; i64 e, exp; } Block;   // top-tier lines of a replayed run, not yet copied
static Block *blk; static i64 nblk, blkcap; static int use_blocks;
static i64 *txe, *txp; static i64 txcap;       // tier TX = NT-1: exit step (level still <= KT[TX]) and expiry of each line
static i64 *t5e, *t5p; static i64 t5cap;       // tier NT-2: the same two numbers, used when a line leaves it
typedef struct { Line l; i64 lev, te, tp; } T5Out;   // tier NT-2 lines leaving during a slow path (filed after it)
static T5Out *t5out; static i64 nt5out, t5outcap;
static void blocks_materialize(i64 m);
static i64 cur_n;                              // step the main engine is at (for block materialization)
static void blocks_expire(i64 m);
// scratch shared by all engines (left clean between steps)
static i64 *tlev[MAXT + 1], tlevcap[MAXT + 1];
static i64 *bh;
static Pend *pend; static i64 pendn, pendcap;
static i64 nslow;

typedef struct { L0 *T0; i64 t0n, t0cap; i64 *levs; Vec tier[MAXT + 1]; i64 maint[MAXT + 1]; FL *F; i64 fn, fcap; i64 *flev; i64 nextmaint; i64 *rdt, rdtcap; Block *blk; i64 nblk, blkcap; int use_blocks; i64 *txe, *txp, txcap; i64 *t5e, *t5p, t5cap; } Eng;
static void eng_save(Eng *e) {
    e->T0 = T0; e->t0n = t0n; e->t0cap = t0cap; e->levs = levs;
    for (int t = 0; t <= MAXT; t++) { e->tier[t] = tier[t]; e->maint[t] = maint[t]; }
    e->F = F; e->fn = fn; e->fcap = fcap; e->flev = flev; e->nextmaint = nextmaint; e->rdt = rdt; e->rdtcap = rdtcap;
    e->blk = blk; e->nblk = nblk; e->blkcap = blkcap; e->use_blocks = use_blocks;
    e->txe = txe; e->txp = txp; e->txcap = txcap; e->t5e = t5e; e->t5p = t5p; e->t5cap = t5cap;
}
static void eng_load(const Eng *e) {
    T0 = e->T0; t0n = e->t0n; t0cap = e->t0cap; levs = e->levs;
    for (int t = 0; t <= MAXT; t++) { tier[t] = e->tier[t]; maint[t] = e->maint[t]; }
    F = e->F; fn = e->fn; fcap = e->fcap; flev = e->flev; nextmaint = e->nextmaint; rdt = e->rdt; rdtcap = e->rdtcap;
    blk = e->blk; nblk = e->nblk; blkcap = e->blkcap; use_blocks = e->use_blocks;
    txe = e->txe; txp = e->txp; txcap = e->txcap; t5e = e->t5e; t5p = e->t5p; t5cap = e->t5cap;
}
static void eng_clear(i64 m) {               // an empty engine whose next step is m
    T0 = NULL; t0n = t0cap = 0; levs = NULL;
    for (int t = 0; t <= MAXT; t++) { tier[t] = (Vec){0}; maint[t] = MAINT_ADD; }
    F = NULL; fn = fcap = 0; flev = NULL; nextmaint = m; rdt = NULL; rdtcap = 0;
    blk = NULL; nblk = blkcap = 0; use_blocks = 0;
    txe = txp = NULL; txcap = 0; t5e = t5p = NULL; t5cap = 0;
}
static void eng_free(void) {
    free(T0); free(levs); free(F); free(flev); free(rdt); free(blk); free(txe); free(txp); free(t5e); free(t5p);
    for (int t = 0; t <= MAXT; t++) free(tier[t].v);
}

// ---------------------------------------------------------------- arithmetic and filing
static inline i64 floordiv(i64 x, i64 y) { i64 q = x / y; return q - ((x % y) < 0); }
static inline i64 ceildiv(i64 x, i64 y) { i64 q = x / y; return q + ((x % y) > 0); }
// exact floor/ceil of x/dn from a float estimate: valid while |x/dn| < 2^50
static inline i64 fdiv_fp(i64 x, i64 dn, double inv) { i64 r = llrint((double)x * inv); return r - (x - r * dn < 0); }
static inline i64 cdiv_fp(i64 x, i64 dn, double inv) { i64 r = llrint((double)x * inv); return r + (x - r * dn > 0); }
// Products below are |x| * (time difference) with time differences < 2^44, so they fit in 64 bits
// whenever |x| < 2^19.  Larger factors (only lines of very tall buildings) take a 128-bit path;
// results beyond +-2^60 are clamped, which only ever affects lines far above any useful height.
#define BIGV (1LL << 19)
static inline int big(i64 v) { return v >= BIGV || v <= -BIGV; }
static inline i64 clamp128(i128 q) { return q > ((i128)1 << 60) ? (1LL << 60) : q < -((i128)1 << 60) ? -(1LL << 60) : (i64)q; }
static inline i64 mul_ceildiv(i64 x, i64 y, i64 d) {        // ceil(x*y/d), d > 0, y >= 0
    if (!big(x)) return ceildiv(x * y, d);
    i128 p = (i128)x * y, q = p / d; if (p % d > 0) q++;
    return clamp128(q);
}
static inline i64 mul_floordiv(i64 x, i64 y, i64 d) {       // floor(x*y/d), d > 0, y >= 0
    if (!big(x)) return floordiv(x * y, d);
    i128 p = (i128)x * y, q = p / d; if (p % d < 0) q--;
    return clamp128(q);
}
static inline i64 level_fp(const Line *l, i64 m) {
    i64 v;
    if (big(l->dv)) v = l->a + mul_ceildiv(l->dv, m - l->i, l->dn);
    else {
#if LEVEL_INT
        v = l->a + ceildiv((i64)l->dv * (m - l->i), l->dn);
#else
        v = l->a + cdiv_fp((i64)l->dv * (m - l->i), l->dn, l->inv);
#endif
    }
    return v < 0 ? 0 : v;
}
static inline i64 level_ck(i64 i, i64 a, i64 dv, i64 dn, i64 m) { i64 v = a + mul_ceildiv(dv, m - i, dn); return v < 0 ? 0 : v; }
static inline Line mkline(i64 i, i64 a, i64 dv, i64 dn) { return (Line){i, dn, (int32_t)a, (int32_t)dv, 1.0 / (double)dn}; }
static inline int steeper(i64 dv1, i64 dn1, i64 dv0, i64 dn0) {
    if (big(dv1) || big(dv0)) return (i128)dv1 * dn0 > (i128)dv0 * dn1;
    return dv1 * dn0 > dv0 * dn1;
}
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
// Last step at which a rising line can still have level <= HMAX (over-estimated by a step or two,
// which is harmless).  Lines in the top tier are dropped after it without ever being evaluated.
static inline i64 expiry(const Line *l) {
    if (l->dv <= 0) return INT64_MAX;
    return l->i + (i64)((double)(HMAX - l->a) * (double)l->dn / (double)l->dv) + 2;
}
static void top_push(Line l, i64 T) {
    Vec *a = &tier[NT];
    if (a->n == a->cap) { a->cap = a->cap ? 2 * a->cap : 1024; a->v = xrealloc(a->v, a->cap * sizeof(Line)); }
    if (rdtcap < a->cap) { rdtcap = a->cap; rdt = xrealloc(rdt, rdtcap * sizeof(i64)); }
    rdt[a->n] = T; a->v[a->n++] = l;
}
static inline i64 txexit(const Line *l) {       // exact last step with level <= KT[NT-1] (rising line)
    if (l->dv <= 0) return INT64_MAX;
    return l->i + mul_floordiv(KT[NT - 1] - l->a, l->dn, l->dv);
}
static void tx_push(Line l, i64 te, i64 tp) {
    Vec *a = &tier[NT - 1];
    if (a->n == a->cap) { a->cap = a->cap ? 2 * a->cap : 1024; a->v = xrealloc(a->v, a->cap * sizeof(Line)); }
    if (txcap < a->cap) { txcap = a->cap; txe = xrealloc(txe, txcap * sizeof(i64)); txp = xrealloc(txp, txcap * sizeof(i64)); }
    txe[a->n] = te; txp[a->n] = tp; a->v[a->n++] = l;
}
static void t5_push(Line l, i64 te, i64 tp) {
    Vec *a = &tier[NT - 2];
    if (a->n == a->cap) { a->cap = a->cap ? 2 * a->cap : 1024; a->v = xrealloc(a->v, a->cap * sizeof(Line)); }
    if (t5cap < a->cap) { t5cap = a->cap; t5e = xrealloc(t5e, t5cap * sizeof(i64)); t5p = xrealloc(t5p, t5cap * sizeof(i64)); }
    t5e[a->n] = te; t5p[a->n] = tp; a->v[a->n++] = l;
}
static inline void tpush(int t, Line l) {
    if (t == NT) top_push(l, expiry(&l));
    else if (t == NT - 1) tx_push(l, txexit(&l), expiry(&l));
    else if (t == NT - 2) t5_push(l, txexit(&l), expiry(&l));
    else vpush(&tier[t], l);
}
// a rising line leaving tier NT-2 with level lev at step m: file it with its known exit/expiry
static inline void t5_leave(Line l, i64 lev, i64 te, i64 tp, i64 m) {
    if (lev <= KT[NT - 1]) tx_push(l, te, tp);
    else if (tp >= m) top_push(l, tp);
}
#define TTAB 4097
static unsigned char ttab[TTAB];                  // tier of each level 0..TTAB-1 (built once)
static int tier_of(i64 lev) {
    if (lev < TTAB) return ttab[lev];
    for (int t = 1; t <= NT; t++) if (lev <= KT[t]) return t;
    return 0;
}
static void build_ttab(void) {
    for (i64 v = 0; v < TTAB; v++) { int r = 0; for (int t = 1; t <= NT; t++) if (v <= KT[t]) { r = t; break; } ttab[v] = (unsigned char)r; }
}
static void t0_grow(void) {
    t0cap = t0cap ? 2 * t0cap : 256;
    T0 = xrealloc(T0, t0cap * sizeof(L0)); levs = xrealloc(levs, t0cap * sizeof(i64));
}
static void t0_add(Line l, i64 m) {          // state for step m
    if (t0n == t0cap) t0_grow();
    i64 q, r, qd = floordiv(l.dv, l.dn);
    if (big(l.dv)) { i128 x = (i128)l.dv * (m - l.i); q = mul_floordiv(l.dv, m - l.i, l.dn); r = (i64)(x - (i128)q * l.dn); }
    else { i64 x = (i64)l.dv * (m - l.i); q = fdiv_fp(x, l.dn, l.inv); r = x - q * l.dn; }
    T0[t0n++] = (L0){l.a + q, r, qd, l.dv - qd * l.dn, l.dn, l.i, l.a, l.dv};
}
static Line l0_line(const L0 *l) { return mkline(l->i, l->a, l->dv, l->dn); }
static void f_insert(Line l, i64 D) {
    if (fn == fcap) { fcap = fcap ? 2 * fcap : 64; F = xrealloc(F, fcap * sizeof(FL)); flev = xrealloc(flev, fcap * sizeof(i64)); }
    i64 k = fn++;
    while (k > 0 && F[k - 1].D > D) { F[k] = F[k - 1]; k--; }
    F[k] = (FL){l, D};
}
static void f_add(Line l) { f_insert(l, l.i + mul_ceildiv(l.a - K0, l.dn, -(i64)l.dv)); }   // falling, level > K0
static void place(Line l, i64 lev, i64 m) {  // file a line for step m; lev = its level at m
    if (lev <= K0) t0_add(l, m);
    else if (l.dv < 0) f_add(l);
    else { int t = tier_of(lev); if (t) tpush(t, l); }
}
static void maintain(int t, i64 m) {
    Vec *a = &tier[t]; i64 w = 0;
    if (t == NT - 2) {                           // two below the top: evaluate, but leave without divisions
        for (i64 k = 0; k < a->n; k++) {
            i64 lev = level_fp(&a->v[k], m);
            if (lev > KT[t]) t5_leave(a->v[k], lev, t5e[k], t5p[k], m);
            else { a->v[w] = a->v[k]; t5e[w] = t5e[k]; t5p[w] = t5p[k]; w++; }
        }
        a->n = w;
        maint[t] = MAINT_MUL * w + MAINT_ADD;
        return;
    }
    if (t == NT - 1) {                           // tier below the top: exits are known in advance
        for (i64 k = 0; k < a->n; k++) {
            if (txe[k] >= m) { a->v[w] = a->v[k]; txe[w] = txe[k]; txp[w] = txp[k]; w++; }
            else if (txp[k] >= m) top_push(a->v[k], txp[k]);
        }
        a->n = w;
        maint[t] = MAINT_MUL * w + MAINT_ADD;
        return;
    }
    if (t == NT) {                               // top tier: drop expired lines, no evaluation
        blocks_expire(m);
        for (i64 k = 0; k < a->n; k++) if (rdt[k] >= m) { a->v[w] = a->v[k]; rdt[w] = rdt[k]; w++; }
        a->n = w;
        maint[t] = 2 * w + 4 * MAINT_ADD;
        return;
    }
    for (i64 k = 0; k < a->n; k++) {
        i64 lev = level_fp(&a->v[k], m);
        if (lev > KT[t]) { int t2 = tier_of(lev); if (t2) tpush(t2, a->v[k]); }
        else a->v[w++] = a->v[k];
    }
    a->n = w;
    maint[t] = MAINT_MUL * w + MAINT_ADD;
}

// ---------------------------------------------------------------- one step
// Search beyond T0 (T0 lines are already advanced to n+1).  Returns a_n and leaves everything
// filed for step n+1 -- or, if bound > 0 and no h <= bound works, returns -1 having changed
// nothing but T0's advance (used to end a simulated level-2 run).
static i64 slow_path(i64 n, i64 bound) {
    nslow++;
    for (i64 k = 0; k < t0n; k++) bh[hb(levs[k])]++;
    for (i64 k = 0; k < fn; k++) { flev[k] = level_fp(&F[k].l, n); bh[hb(flev[k])]++; }
    i64 c = 0, h = -1;
    for (i64 j = 0; j <= K0; j++) c += bh[j];
    int tmax = 0; i64 tstart[MAXT + 1];
    for (int t = 1; t <= NT && h < 0 && !(bound > 0 && KT[t - 1] >= bound); t++) {
        if (t == NT - 1 && nblk) blocks_materialize(n);
        Vec *a = &tier[t];
        tstart[t] = a->n;
        if (tlevcap[t] < a->n) { tlevcap[t] = 2 * a->n; tlev[t] = xrealloc(tlev[t], tlevcap[t] * sizeof(i64)); }
        for (i64 k = 0; k < a->n; k++) { i64 v = level_fp(&a->v[k], n); tlev[t][k] = v; bh[hb(v)]++; }
        tmax = t;
        for (i64 j = KT[t - 1] + 1; j <= KT[t]; j++) { c += bh[j]; if (c <= j) { h = j; break; } }
    }
    for (i64 k = 0; k < t0n; k++) bh[hb(levs[k])] = 0;
    for (i64 k = 0; k < fn; k++) bh[hb(flev[k])] = 0;
    for (int t = 1; t <= tmax; t++) for (i64 k = 0; k < tstart[t]; k++) bh[hb(tlev[t][k])] = 0;
    if (h < 0) { if (bound > 0) return -1; die("height cap exceeded", n); }
    if (c != h) die("v(h) != h", n);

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
        } else if (lev > K0) {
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
            if (lev > KT[t]) {
                if (t == NT - 2) {
                    if (nt5out == t5outcap) { t5outcap = t5outcap ? 2 * t5outcap : 1024; t5out = xrealloc(t5out, t5outcap * sizeof(T5Out)); }
                    t5out[nt5out++] = (T5Out){l, lev, t5e[k], t5p[k]};
                } else ppush(l, lev);
                continue;
            }
            if (t == NT) rdt[w] = rdt[k];
            if (t == NT - 1) { txe[w] = txe[k]; txp[w] = txp[k]; }
            if (t == NT - 2) { t5e[w] = t5e[k]; t5p[w] = t5p[k]; }
            a->v[w++] = l;
        }
        a->n = w;
    }
    for (i64 k = 0; k < nt5out; k++) t5_leave(t5out[k].l, t5out[k].lev, t5out[k].te, t5out[k].tp, n + 1);
    nt5out = 0;
    for (i64 k = 0; k < pendn; k++) {
        Line l = pend[k].l; i64 lev = pend[k].lev;
        if (lev < 0) { lev = h + ceildiv(l.dv, l.dn); if (lev < 0) lev = 0; }   // pivoted: f(n+1) = h + dv/dn
        place(l, lev, n + 1);
    }
    return h;
}
static i64 step(i64 n, i64 bound) {
    uint32_t hist[K0 + 2] = {0};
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
                    else { qd = floordiv(ndv, ndn); rd = ndv - qd * ndn; }
                    l->dv = (int32_t)ndv; l->dn = ndn; l->qd = qd; l->rd = rd;
                    l->Q = h + qd; l->R = rd;
                }
                k++;
            } else if (lev > K0) {
                int t = tier_of(lev);
                if (t) tpush(t, l0_line(&T0[k]));
                T0[k] = T0[--t0n]; levs[k] = levs[t0n];
            } else k++;
        }
    } else {
        h = slow_path(n, bound);
        if (h < 0) return -1;
    }
    if (t0n == t0cap) t0_grow();
    T0[t0n++] = (L0){0, 0, -h, 0, 1, n, (int32_t)h, (int32_t)-h};   // the new building
    while (fn > 0 && F[0].D <= n + 1) {
        Line l = F[0].l;
        memmove(F, F + 1, (fn - 1) * sizeof(FL)); fn--;
        t0_add(l, n + 1);
    }
    if (n >= nextmaint) {
        nextmaint = n + 256;
        for (int t = 1; t <= NT; t++) if (tier[t].n > maint[t]) maintain(t, n + 1);
    }
    return h;
}

// ---------------------------------------------------------------- memo layer
typedef struct { i64 u, a, dv, dn; } RL;            // line relative to a time t: i = t - u
typedef struct { RL *k; i64 n, cap; char *fk; i64 fkcap; } KeyBuf;
typedef struct Entry {
    u64 h; i64 nk; RL *key;
    i64 L, sum, maxv, B; unsigned char *terms;
    i64 *cnt, *foff;                                 // per height 0..B
    u64 pL, C[256], Cdone[4];                        // FNV over the run: h -> h*pL + C[h & 255] (C filled lazily)
    i64 n0, nf, nt[MAXT + 1];
    L0 *t0;                                          // .i holds u relative to the run end e
    Line *fl; i64 *fD;                               // .i holds u; fD = D - e
    Line *tl[MAXT + 1];                              // .i holds u
    i64 *tdt;                                        // top tier: expiry - e
    i64 nshort, maxtdt;                              // tl[NT][0..nshort) expire within BLK_HORIZON
    i64 nshort6, maxxp;                              // tl[NT-1][0..nshort6) likewise
    i64 *xe, *xp;                                    // tier NT-1: exit - e, expiry - e
    i64 *x5e, *x5p;                                  // tier NT-2: exit from KT[NT-1] - e, expiry - e
    i64 bytes, uses;
} Entry;
#ifndef BLK_HORIZON
#define BLK_HORIZON (1LL << 22)
#endif
static KeyBuf KB[3];
static Entry **mtab[3]; static i64 mcap[3], mcount[3], mbytes[3];
static i64 m_hit[3], m_miss[3], m_impure[3], m_bound[3], m_long[3], m_steps[3], m_clears[3];

static int cmp_rl(const void *x, const void *y) { const RL *p = x, *q = y; return p->u < q->u ? -1 : p->u > q->u; }
static u64 rl_hash(const RL *k, i64 nk) {
    u64 h = 0xcbf29ce484222325ULL ^ (u64)nk;
    for (i64 j = 0; j < nk; j++) {
        h = (h ^ (u64)k[j].u) * FNVP; h = (h ^ (u64)k[j].a) * FNVP;
        h = (h ^ (u64)(k[j].dv + (1 << 20))) * FNVP; h = (h ^ (u64)k[j].dn) * FNVP;
    }
    return h ^ (h >> 29);
}
static void kb_push(KeyBuf *kb, RL r) { if (kb->n == kb->cap) { kb->cap = kb->cap ? 2 * kb->cap : 256; kb->k = xrealloc(kb->k, kb->cap * sizeof(RL)); } kb->k[kb->n++] = r; }
// key for a run starting at s right after a step taller than B; *minD = first step at which a
// falling line outside the key reaches <= B
static void extract_key(KeyBuf *kb, i64 s, i64 B, i64 W, i64 *minD) {
    kb->n = 0; *minD = INT64_MAX;
    for (i64 k = 0; k < t0n; k++) kb_push(kb, (RL){s - T0[k].i, T0[k].a, T0[k].dv, T0[k].dn});
    if (kb->fkcap < fn) { kb->fkcap = 2 * fn + 64; kb->fk = xrealloc(kb->fk, kb->fkcap); }
    for (i64 k = 0; k < fn; k++) {
        Line *l = &F[k].l;
        i64 D = l->i + mul_ceildiv(l->a - B, l->dn, -(i64)l->dv);    // first step with level <= B
        if (D <= s + W) { kb->fk[k] = 1; kb_push(kb, (RL){s - l->i, l->a, l->dv, l->dn}); }
        else { kb->fk[k] = 0; if (D < *minD) *minD = D; }
    }
    qsort(kb->k, kb->n, sizeof(RL), cmp_rl);
}

// entry for the run s..e-1 with the given terms, leaving the given lines behind at e
static Entry *entry_build(const KeyBuf *kb, i64 B, i64 s, i64 e, const unsigned char *terms, const CkLine *lines, i64 nl) {
    i64 L = e - s;
    Entry *E = calloc(1, sizeof(Entry));
    if (!E) die("out of memory", s);
    E->nk = kb->n; E->key = xrealloc(NULL, (kb->n + 1) * sizeof(RL)); memcpy(E->key, kb->k, kb->n * sizeof(RL));
    E->h = rl_hash(kb->k, kb->n); E->L = L; E->B = B;
    E->terms = xrealloc(NULL, L + 1); memcpy(E->terms, terms, L);
    E->cnt = calloc(B + 1, sizeof(i64)); E->foff = xrealloc(NULL, (B + 1) * sizeof(i64));
    for (i64 v = 0; v <= B; v++) E->foff[v] = -1;
    E->maxv = -1;
    for (i64 j = 0; j < L; j++) {
        i64 v = terms[j]; E->sum += v; E->cnt[v]++;
        if (E->foff[v] < 0) E->foff[v] = j;
        if (v > E->maxv) E->maxv = v;
    }
    u64 pL = 1, b = FNVP; for (i64 e2 = L; e2; e2 >>= 1, b *= b) if (e2 & 1) pL *= b;
    E->pL = pL;
    static signed char *edst; static i64 edcap;     // where each line goes: -1 T0, -2 F, 0 dropped, q tier
    if (edcap < nl + 1) { edcap = 2 * nl + 64; edst = xrealloc(edst, edcap); }
    i64 c0 = 0, cf = 0, cq[MAXT + 1] = {0};
    for (i64 k = 0; k < nl; k++) {
        i64 lev = level_ck(lines[k].i, lines[k].a, lines[k].dv, lines[k].dn, e);
        int d = lev <= K0 ? -1 : lines[k].dv < 0 ? -2 : tier_of(lev);
        edst[k] = (signed char)d;
        if (d == -1) c0++; else if (d == -2) cf++; else if (d > 0) cq[d]++;
    }
    E->t0 = xrealloc(NULL, (c0 + 1) * sizeof(L0)); E->fl = xrealloc(NULL, (cf + 1) * sizeof(Line)); E->fD = xrealloc(NULL, (cf + 1) * sizeof(i64));
    Line *tmp[MAXT + 1]; for (int q = 1; q <= NT; q++) { tmp[q] = xrealloc(NULL, (cq[q] + 1) * sizeof(Line)); E->nt[q] = 0; }
    for (i64 k = 0; k < nl; k++) {
        i64 i = lines[k].i, a = lines[k].a, dv = lines[k].dv, dn = lines[k].dn;
        int d = edst[k];
        Line g = mkline(e - i, a, dv, dn);           // .i = u
        if (d == -1) {
            i64 q = mul_floordiv(dv, e - i, dn), qd = floordiv(dv, dn);
            i64 r = (i64)((i128)dv * (e - i) - (i128)q * dn);
            E->t0[E->n0++] = (L0){a + q, r, qd, dv - qd * dn, dn, e - i, (int32_t)a, (int32_t)dv};
        } else if (d == -2) {
            E->fD[E->nf] = i + mul_ceildiv(a - K0, dn, -dv) - e; E->fl[E->nf++] = g;
        } else if (d > 0) tmp[d][E->nt[d]++] = g;
    }
    E->bytes = sizeof(Entry) + kb->n * sizeof(RL) + L + 16 * (B + 1) + E->n0 * sizeof(L0) + E->nf * (sizeof(Line) + 8);
    for (int q = 1; q <= NT; q++) { E->tl[q] = tmp[q]; E->bytes += (E->nt[q] + 1) * sizeof(Line); }
    E->bytes += 24 * 32;                             // allocator overhead of the ~24 blocks of an entry
    E->tdt = xrealloc(NULL, (E->nt[NT] + 1) * sizeof(i64));
    for (i64 k = 0; k < E->nt[NT]; k++) { Line l = E->tl[NT][k]; l.i = e - l.i; E->tdt[k] = expiry(&l) - e; }
    E->bytes += E->nt[NT] * sizeof(i64);
    E->xe = xrealloc(NULL, (E->nt[NT - 1] + 1) * sizeof(i64)); E->xp = xrealloc(NULL, (E->nt[NT - 1] + 1) * sizeof(i64));
    for (i64 k = 0; k < E->nt[NT - 1]; k++) { Line l = E->tl[NT - 1][k]; l.i = e - l.i; E->xe[k] = txexit(&l) - e; E->xp[k] = expiry(&l) - e; }
    E->bytes += 2 * E->nt[NT - 1] * sizeof(i64);
    E->x5e = xrealloc(NULL, (E->nt[NT - 2] + 1) * sizeof(i64)); E->x5p = xrealloc(NULL, (E->nt[NT - 2] + 1) * sizeof(i64));
    for (i64 k = 0; k < E->nt[NT - 2]; k++) { Line l = E->tl[NT - 2][k]; l.i = e - l.i; E->x5e[k] = txexit(&l) - e; E->x5p[k] = expiry(&l) - e; }
    E->bytes += 2 * E->nt[NT - 2] * sizeof(i64);
    { i64 w = 0; E->maxtdt = 0;                      // short-lived lines first
      for (i64 k = 0; k < E->nt[NT]; k++) if (E->tdt[k] <= BLK_HORIZON) {
          Line tl = E->tl[NT][w]; i64 td = E->tdt[w];
          E->tl[NT][w] = E->tl[NT][k]; E->tdt[w] = E->tdt[k]; E->tl[NT][k] = tl; E->tdt[k] = td;
          if (E->tdt[w] > E->maxtdt) E->maxtdt = E->tdt[w];
          w++;
      }
      E->nshort = w; }
    { i64 w = 0; E->maxxp = 0;                       // the same for tier NT-1 (keeping xe/xp aligned)
      for (i64 k = 0; k < E->nt[NT - 1]; k++) if (E->xp[k] <= BLK_HORIZON) {
          Line tl = E->tl[NT - 1][w]; i64 te = E->xe[w], tp = E->xp[w];
          E->tl[NT - 1][w] = E->tl[NT - 1][k]; E->xe[w] = E->xe[k]; E->xp[w] = E->xp[k];
          E->tl[NT - 1][k] = tl; E->xe[k] = te; E->xp[k] = tp;
          if (E->xp[w] > E->maxxp) E->maxxp = E->xp[w];
          w++;
      }
      E->nshort6 = w; }
    return E;
}
static void blocks_materialize(i64 m) {          // copy every pending block into the tiers (for step m)
    for (i64 b = 0; b < nblk; b++) {
        Entry *E = blk[b].E; i64 e = blk[b].e;
        for (i64 k = 0; k < E->nshort; k++) { Line l = E->tl[NT][k]; l.i = e - l.i; top_push(l, e + E->tdt[k]); }
        for (i64 k = 0; k < E->nshort6; k++) {
            Line l = E->tl[NT - 1][k]; l.i = e - l.i; i64 te = e + E->xe[k], tp = e + E->xp[k];
            if (te >= m) tx_push(l, te, tp); else if (tp >= m) top_push(l, tp);
        }
    }
    nblk = 0;
}
static void blocks_expire(i64 m) {               // forget blocks whose lines are all dead by step m
    i64 w = 0; for (i64 b = 0; b < nblk; b++) if (blk[b].exp >= m) blk[w++] = blk[b];
    nblk = w;
}
static void entry_free(Entry *E) {
    free(E->key); free(E->terms); free(E->cnt); free(E->foff); free(E->t0); free(E->fl); free(E->fD);
    for (int q = 1; q <= NT; q++) free(E->tl[q]);
    free(E->tdt); free(E->xe); free(E->xp); free(E->x5e); free(E->x5p);
    free(E);
}

// level 1: simulate with a plain list of the tracked lines (those that can be <= B1)
typedef struct { i64 i, a, dv, dn, Q, R, qd, rd; } SL;   // f = Q + R/dn
static SL *sim; static i64 simn, simcap; static i64 *slev;
static CkLine *fin; static i64 finn, fincap;
static unsigned char *tb1; static i64 tb1cap;
static void sl_set(SL *x, i64 i, i64 a, i64 dv, i64 dn, i64 m) {
    i64 q = mul_floordiv(dv, m - i, dn), qd = floordiv(dv, dn);
    i64 r = (i64)((i128)dv * (m - i) - (i128)q * dn);
    *x = (SL){i, a, dv, dn, a + q, r, qd, dv - qd * dn};
}
static void fin_push(CkLine c) { if (finn == fincap) { fincap = fincap ? 2 * fincap : 4096; fin = xrealloc(fin, fincap * sizeof(CkLine)); } fin[finn++] = c; }
static Entry *simulate1(const KeyBuf *kb, i64 s) {
    const i64 B = LB[1];
    simn = 0; finn = 0;
    for (i64 j = 0; j < kb->n; j++) {
        if (simn == simcap) { simcap = simcap ? 2 * simcap : 1024; sim = xrealloc(sim, simcap * sizeof(SL)); slev = xrealloc(slev, simcap * sizeof(i64)); }
        sl_set(&sim[simn++], s - kb->k[j].u, kb->k[j].a, kb->k[j].dv, kb->k[j].dn, s);
    }
    i64 t;
    for (t = s;; t++) {
        if (t - s >= LMAX[1]) return NULL;
        i64 hist[B + 2]; memset(hist, 0, sizeof hist);
        for (i64 k = 0; k < simn; k++) {
            i64 lev = sim[k].Q + (sim[k].R != 0); lev = lev < 0 ? 0 : lev;
            slev[k] = lev; if (lev <= B) hist[lev]++;
        }
        i64 c = 0, h = -1;
        for (i64 j = 0; j <= B; j++) { c += hist[j]; if (c <= j) { h = j; break; } }
        if (h < 0) break;                                    // step t is taller than B: the run ends
        if (c != h) die("simulated v(h) != h", t);
        if (t - s >= tb1cap) { tb1cap = tb1cap ? 2 * tb1cap : 1 << 16; tb1 = xrealloc(tb1, tb1cap); }
        tb1[t - s] = (unsigned char)h;
        for (i64 k = 0; k < simn;) {
            SL *x = &sim[k]; i64 lev = slev[k];
            if (lev <= h) {
                i64 ndv = h - x->a, ndn = t - x->i;
                if (steeper(ndv, ndn, x->dv, x->dn)) { sl_set(x, x->i, x->a, ndv, ndn, t + 1); k++; continue; }
            } else if (lev > B && x->dv >= 0) {              // rose above B: frozen for the rest of the run
                fin_push((CkLine){x->i, x->a, x->dv, x->dn});
                sim[k] = sim[--simn]; slev[k] = slev[simn];
                continue;
            }
            i64 R = x->R + x->rd, o = R >= x->dn; x->R = o ? R - x->dn : R; x->Q += x->qd + o;
            k++;
        }
        if (simn == simcap) { simcap = 2 * simcap; sim = xrealloc(sim, simcap * sizeof(SL)); slev = xrealloc(slev, simcap * sizeof(i64)); }
        sim[simn++] = (SL){t, h, -h, 1, 0, 0, -h, 0};
    }
    for (i64 k = 0; k < simn; k++) fin_push((CkLine){sim[k].i, sim[k].a, sim[k].dv, sim[k].dn});
    return entry_build(kb, B, s, t, tb1, fin, finn);
}

static Entry *memo_find(int lv, const KeyBuf *kb, u64 h) {
    for (i64 p = h & (mcap[lv] - 1);; p = (p + 1) & (mcap[lv] - 1)) {
        Entry *E = mtab[lv][p];
        if (!E) return NULL;
        if (E->h == h && E->nk == kb->n && memcmp(E->key, kb->k, kb->n * sizeof(RL)) == 0) return E;
    }
}
static void memo_insert(int lv, Entry *E) {
    if (mbytes[lv] + E->bytes > LCAP[lv]) {                  // full: evict the entries used least
        if (lv == 2 && nblk) blocks_materialize(cur_n);
        for (int round = 0; round < 40; round++) {            // raise the bar until at most 60% remains
            u64 thr = round < 30 ? (2ULL << (2 * round)) : UINT64_MAX;
            i64 keep = 0;
            for (i64 p = 0; p < mcap[lv]; p++) {
                Entry *X = mtab[lv][p];
                if (!X) continue;
                if ((u64)X->uses < thr) { i64 b = X->bytes; entry_free(X); mtab[lv][p] = NULL; mcount[lv]--; mbytes[lv] -= b; }
                else keep++;
            }
            if (mbytes[lv] <= LCAP[lv] / 10 * 6 || keep == 0) break;
        }
        Entry **ot = mtab[lv]; i64 oc = mcap[lv];             // rehash the survivors, halve their counts
        mtab[lv] = calloc(mcap[lv], sizeof(Entry *));
        for (i64 p = 0; p < oc; p++) if (ot[p]) {
            Entry *X = ot[p]; X->uses /= 2;
            i64 q = X->h & (mcap[lv] - 1); while (mtab[lv][q]) q = (q + 1) & (mcap[lv] - 1);
            mtab[lv][q] = X;
        }
        free(ot);
        m_clears[lv]++;
    }
    if (2 * (mcount[lv] + 1) > mcap[lv]) {
        i64 oc = mcap[lv]; Entry **ot = mtab[lv];
        mcap[lv] = oc ? 2 * oc : 1 << 14; mtab[lv] = calloc(mcap[lv], sizeof(Entry *));
        for (i64 p = 0; p < oc; p++) if (ot[p]) { i64 q = ot[p]->h & (mcap[lv] - 1); while (mtab[lv][q]) q = (q + 1) & (mcap[lv] - 1); mtab[lv][q] = ot[p]; }
        free(ot);
    }
    i64 q = E->h & (mcap[lv] - 1); while (mtab[lv][q]) q = (q + 1) & (mcap[lv] - 1);
    mtab[lv][q] = E; mcount[lv]++; mbytes[lv] += E->bytes;
}
static void memo_apply_state(const KeyBuf *kb, Entry *E, i64 s, int lv) {
    i64 e = s + E->L;
    t0n = 0;                                                 // T0 was all key lines
    { i64 w = 0; for (i64 k = 0; k < fn; k++) if (!kb->fk[k]) F[w++] = F[k]; fn = w; }
    while (t0cap < E->n0 + 1) t0_grow();
    for (i64 k = 0; k < E->n0; k++) { T0[k] = E->t0[k]; T0[k].i = e - E->t0[k].i; }
    t0n = E->n0;
    for (i64 k = 0; k < E->nf; k++) { Line l = E->fl[k]; l.i = e - l.i; f_insert(l, e + E->fD[k]); }
    int blocked = use_blocks && lv == 2 && (E->nshort > 0 || E->nshort6 > 0);
    if (blocked) {
        if (nblk == blkcap) { blkcap = blkcap ? 2 * blkcap : 1024; blk = xrealloc(blk, blkcap * sizeof(Block)); }
        blk[nblk++] = (Block){E, e, e + (E->maxtdt > E->maxxp ? E->maxtdt : E->maxxp)};
    }
    for (int q = 1; q <= NT; q++) {
        Vec *a = &tier[q]; i64 m = E->nt[q];
        if (!m) continue;
        while (a->n + m > a->cap) { a->cap = a->cap ? 2 * a->cap : 1024; a->v = xrealloc(a->v, a->cap * sizeof(Line)); }
        i64 k0 = 0;
        if (blocked && q == NT) k0 = E->nshort;
        if (blocked && q == NT - 1) k0 = E->nshort6;
        Line *dst = a->v + a->n, *src = E->tl[q];
        for (i64 k = k0; k < m; k++) { dst[k - k0] = src[k]; dst[k - k0].i = e - src[k].i; }
        if (q == NT) {
            if (rdtcap < a->cap) { rdtcap = a->cap; rdt = xrealloc(rdt, rdtcap * sizeof(i64)); }
            for (i64 k = k0; k < m; k++) rdt[a->n + k - k0] = e + E->tdt[k];
        }
        if (q == NT - 1) {
            if (txcap < a->cap) { txcap = a->cap; txe = xrealloc(txe, txcap * sizeof(i64)); txp = xrealloc(txp, txcap * sizeof(i64)); }
            for (i64 k = k0; k < m; k++) { txe[a->n + k - k0] = e + E->xe[k]; txp[a->n + k - k0] = e + E->xp[k]; }
        }
        if (q == NT - 2) {
            if (t5cap < a->cap) { t5cap = a->cap; t5e = xrealloc(t5e, t5cap * sizeof(i64)); t5p = xrealloc(t5p, t5cap * sizeof(i64)); }
            for (i64 k = 0; k < m; k++) { t5e[a->n + k] = e + E->x5e[k]; t5p[a->n + k] = e + E->x5p[k]; }
        }
        a->n += m - k0;
    }
}
static Entry *simulate2(const KeyBuf *kb, i64 s);
// entry for the level-lv run starting at s, if it can be replayed with its last term before 'limit'
static Entry *memo_try(int lv, i64 s, i64 limit) {
    KeyBuf *kb = &KB[lv];
    i64 minD; extract_key(kb, s, LB[lv], LW[lv], &minD);
    u64 h = rl_hash(kb->k, kb->n);
    Entry *E = mcap[lv] ? memo_find(lv, kb, h) : NULL;
    if (E) { m_hit[lv]++; E->uses++; }
    else {
        E = lv == 1 ? simulate1(kb, s) : simulate2(kb, s);
        if (!E) { m_long[lv]++; return NULL; }
        memo_insert(lv, E); m_miss[lv]++;
    }
    i64 e = s + E->L;
    if (minD < e) { m_impure[lv]++; return NULL; }
    if (e > limit) { m_bound[lv]++; return NULL; }
    return E;
}
// level 2: run the engine itself (with level-1 replays) on just the key lines
static unsigned char *tb2; static i64 tb2cap;
static void tb2_put(i64 off, const unsigned char *b, i64 L) {
    while (off + L > tb2cap) { tb2cap = tb2cap ? 2 * tb2cap : 1 << 20; tb2 = xrealloc(tb2, tb2cap); }
    memcpy(tb2 + off, b, L);
}
static Entry *simulate2(const KeyBuf *kb, i64 s) {
    Eng saved; eng_save(&saved); eng_clear(s);
    for (i64 j = 0; j < kb->n; j++) {
        Line l = mkline(s - kb->k[j].u, kb->k[j].a, kb->k[j].dv, kb->k[j].dn);
        place(l, level_ck(l.i, l.a, l.dv, l.dn, s), s);
    }
    i64 n = s, lim = s + LMAX[2]; int at1 = 0, ok = 1;
    for (;;) {
        if (n >= lim) { ok = 0; break; }
        if (at1) {
            at1 = 0;
            Entry *E1 = memo_try(1, n, lim);
            if (E1) {
                memo_apply_state(&KB[1], E1, n, 1); tb2_put(n - s, E1->terms, E1->L); n += E1->L;
                if (n >= lim) { ok = 0; break; }
            }
        }
        i64 h = step(n, LB[2]);
        if (h < 0) break;                                    // step n is taller than B2: the run ends
        unsigned char b = (unsigned char)h; tb2_put(n - s, &b, 1);
        at1 = h > LB[1];
        n++;
    }
    Entry *E = NULL;
    if (ok) {
        finn = 0;
        for (i64 k = 0; k < t0n; k++) fin_push((CkLine){T0[k].i, T0[k].a, T0[k].dv, T0[k].dn});
        for (i64 k = 0; k < fn; k++) fin_push((CkLine){F[k].l.i, F[k].l.a, F[k].l.dv, F[k].l.dn});
        for (int t = 1; t <= NT; t++) for (i64 k = 0; k < tier[t].n; k++) { Line *l = &tier[t].v[k]; fin_push((CkLine){l->i, l->a, l->dv, l->dn}); }
        E = entry_build(kb, LB[2], s, n, tb2, fin, finn);
    }
    eng_free(); eng_load(&saved);
    return E;
}

// ---------------------------------------------------------------- run state, output, checkpoints
static i64 cnt[HMAX + 1], first[HMAX + 1];
static i64 maxa = -1, sum = 0, nextn = 1;        // nextn: next term to compute
static u64 hash = 0xcbf29ce484222325ULL;
static const char *dir;
static FILE *evf, *progf, *seqf;
static char seqpath[4096];
static unsigned char *obuf; static size_t obn;
static int wseq;
#define OBUF (1 << 24)

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void wall(char *s, size_t z) { time_t t = time(NULL); strftime(s, z, "%Y-%m-%dT%H:%M:%S", localtime(&t)); }
static void oflush(void) {
    if (obn && seqf) { if (fwrite(obuf, 1, obn, seqf) != obn) die("sequence write failed", nextn); }
    obn = 0;
}
static void out_bytes(const unsigned char *b, i64 L) {
    if (!wseq) return;
    if (obn + L > OBUF) oflush();
    if (L > OBUF) { if (fwrite(b, 1, L, seqf) != (size_t)L) die("sequence write failed", nextn); return; }
    memcpy(obuf + obn, b, L); obn += L;
}
static void ev_first(i64 v, i64 n) { fprintf(evf, "first %lld %lld\n", (long long)v, (long long)n); fflush(evf); }
static void ev_record(i64 v, i64 n) { fprintf(evf, "record %lld %lld\n", (long long)v, (long long)n); fflush(evf); }
static void memo_apply_stats(Entry *E, i64 s) {
    u64 r0 = hash & 255;
    if (!(E->Cdone[r0 >> 6] >> (r0 & 63) & 1)) {   // first replay with this low byte: one pass over the run
        u64 acc = 0, r = r0;
        for (i64 j = 0; j < E->L; j++) { u64 x = E->terms[j]; acc = (acc + ((r ^ x) - r)) * FNVP; r = ((r ^ x) * FNVP) & 255; }
        E->C[r0] = acc; E->Cdone[r0 >> 6] |= 1ULL << (r0 & 63);
    }
    hash = hash * E->pL + E->C[r0];
    out_bytes(E->terms, E->L);
    sum += E->sum;
    for (i64 v = 0; v <= E->B; v++) {
        if (!E->cnt[v]) continue;
        cnt[v] += E->cnt[v];
        if (!first[v]) { first[v] = s + E->foff[v]; ev_first(v, s + E->foff[v]); }
    }
    if (E->maxv > maxa) { maxa = E->maxv; ev_record(E->maxv, s + E->foff[E->maxv]); }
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

// Checkpoint = run statistics + the set of all retained sight lines (same format as city2/3).
static void checkpoint(void) {
    char tmp[4096], fn_[4096], lat[4096];
    snprintf(tmp, sizeof tmp, "%s/ckpt/ck_%015lld.bin.tmp", dir, (long long)(nextn - 1));
    snprintf(fn_, sizeof fn_, "%s/ckpt/ck_%015lld.bin", dir, (long long)(nextn - 1));
    snprintf(lat, sizeof lat, "%s/ckpt/latest", dir);
    FILE *f = fopen(tmp, "wb"); if (!f) die("cannot write checkpoint", nextn);
    int ok = 1; i64 hm = HMAX, nl = t0n + fn;
    for (int t = 1; t < NT; t++) nl += tier[t].n;
    for (i64 k = 0; k < tier[NT].n; k++) nl += rdt[k] >= nextn;               // expired lines are dead: skip them
    for (i64 b = 0; b < nblk; b++) for (i64 k = 0; k < blk[b].E->nshort; k++) nl += blk[b].e + blk[b].E->tdt[k] >= nextn;
    for (i64 b = 0; b < nblk; b++) for (i64 k = 0; k < blk[b].E->nshort6; k++) nl += blk[b].e + blk[b].E->xp[k] >= nextn;
    W(MAGIC); W(hm); W(nextn); W(hash); W(sum); W(maxa); W(nslow);
    WA(cnt, HMAX + 1); WA(first, HMAX + 1);
    W(nl);
    for (i64 k = 0; k < t0n; k++) { CkLine c = {T0[k].i, T0[k].a, T0[k].dv, T0[k].dn}; W(c); }
    for (i64 k = 0; k < fn; k++) { CkLine c = {F[k].l.i, F[k].l.a, F[k].l.dv, F[k].l.dn}; W(c); }
    for (int t = 1; t <= NT; t++) for (i64 k = 0; k < tier[t].n; k++) {
        if (t == NT && rdt[k] < nextn) continue;
        Line *l = &tier[t].v[k]; CkLine c = {l->i, l->a, l->dv, l->dn}; W(c);
    }
    for (i64 b = 0; b < nblk; b++) for (i64 k = 0; k < blk[b].E->nshort; k++) {
        if (blk[b].e + blk[b].E->tdt[k] < nextn) continue;
        Line *l = &blk[b].E->tl[NT][k]; CkLine c = {blk[b].e - l->i, l->a, l->dv, l->dn}; W(c);
    }
    for (i64 b = 0; b < nblk; b++) for (i64 k = 0; k < blk[b].E->nshort6; k++) {
        if (blk[b].e + blk[b].E->xp[k] < nextn) continue;
        Line *l = &blk[b].E->tl[NT - 1][k]; CkLine c = {blk[b].e - l->i, l->a, l->dv, l->dn}; W(c);
    }
    W(MAGIC);
    if (fflush(f) != 0 || fsync(fileno(f)) != 0) ok = 0;
    if (fclose(f) != 0) ok = 0;
    if (!ok) die("checkpoint write failed", nextn);
    if (rename(tmp, fn_) != 0) die("checkpoint rename failed", nextn);
    FILE *g = fopen(lat, "w"); if (!g) die("cannot write latest", nextn);
    fprintf(g, "%s\n", fn_); fclose(g);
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
        i64 lev = level_ck(c.i, c.a, c.dv, c.dn, nextn);
        if (lev > HMAX && c.dv >= 0) continue;
        place(mkline(c.i, c.a, c.dv, c.dn), lev, nextn);
    }
    R(m); if (m != MAGIC) die("checkpoint trailer mismatch", 0);
    fclose(f);
}
// ---------------------------------------------------------------- segment verification mode
// city5 -a ckptA|0 -b ckptB [-H cap] [-v seqchunk|-]: recompute (A, B] and compare the stats, the
// stored terms and the sight lines with level <= cap against B.  Built with -DLEVELS=0 this is a
// memo-free check of the production program.
typedef struct { i64 i, a, dv, dn; } VL;
static int cmp_vl(const void *x, const void *y) {
    const VL *p = x, *q = y;
    if (p->i != q->i) return p->i < q->i ? -1 : 1;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    i128 l = (i128)p->dv * q->dn, r = (i128)q->dv * p->dn;
    return l < r ? -1 : l > r;
}
static int verify_end(const char *pb, i64 H, i64 n1) {
    FILE *f = fopen(pb, "rb"); if (!f) die("cannot open checkpoint B", 0);
    u64 m, bh_; i64 hm, bn, bs, bm, bsl, nl;
    R(m); R(hm); if (m != MAGIC || hm != HMAX) die("bad checkpoint B", 0);
    R(bn); R(bh_); R(bs); R(bm); R(bsl);
    i64 *bc = malloc((HMAX + 1) * sizeof(i64)), *bf = malloc((HMAX + 1) * sizeof(i64));
    RA(bc, HMAX + 1); RA(bf, HMAX + 1); R(nl);
    VL *theirs = malloc((nl + 1) * sizeof(VL)); i64 nt = 0;
    for (i64 k = 0; k < nl; k++) { CkLine c; R(c); if (level_ck(c.i, c.a, c.dv, c.dn, n1) <= H) theirs[nt++] = (VL){c.i, c.a, c.dv, c.dn}; }
    fclose(f);
    int bad = 0;
    if (bn != n1) { fprintf(stderr, "FAIL: B is at %lld, recomputed to %lld\n", (long long)bn, (long long)n1); bad = 1; }
    if (bh_ != hash || bs != sum || bm != maxa) { fprintf(stderr, "FAIL: hash/sum/max differ (%016llx vs %016llx)\n", (unsigned long long)hash, (unsigned long long)bh_); bad = 1; }
    if (memcmp(bc, cnt, sizeof cnt) || memcmp(bf, first, sizeof first)) { fprintf(stderr, "FAIL: counts/first appearances differ\n"); bad = 1; }
    i64 cap = t0n + fn; for (int t = 1; t <= NT; t++) cap += tier[t].n;
    VL *mine = malloc((cap + 1) * sizeof(VL)); i64 nm = 0;
    for (i64 k = 0; k < t0n; k++) if (level_ck(T0[k].i, T0[k].a, T0[k].dv, T0[k].dn, n1) <= H) mine[nm++] = (VL){T0[k].i, T0[k].a, T0[k].dv, T0[k].dn};
    for (i64 k = 0; k < fn; k++) { Line *l = &F[k].l; if (level_ck(l->i, l->a, l->dv, l->dn, n1) <= H) mine[nm++] = (VL){l->i, l->a, l->dv, l->dn}; }
    for (int t = 1; t <= NT; t++) for (i64 k = 0; k < tier[t].n; k++) { Line *l = &tier[t].v[k]; if (level_ck(l->i, l->a, l->dv, l->dn, n1) <= H) mine[nm++] = (VL){l->i, l->a, l->dv, l->dn}; }
    qsort(mine, nm, sizeof(VL), cmp_vl); qsort(theirs, nt, sizeof(VL), cmp_vl);
    if (nm != nt) { fprintf(stderr, "FAIL: %lld lines <= %lld vs %lld in B\n", (long long)nm, (long long)H, (long long)nt); bad = 1; }
    else for (i64 k = 0; k < nm; k++) if (cmp_vl(&mine[k], &theirs[k])) { fprintf(stderr, "FAIL: sight line of building %lld differs\n", (long long)mine[k].i); bad = 1; break; }
    return bad;
}
static i64 read_term(FILE *f) {               // -1 at end of data
    int b = getc(f); if (b < 0) return -1;
    if (b < 255) return b;
    int lo = getc(f), hi = getc(f); if (lo < 0 || hi < 0) return -1;
    i64 v = lo | (hi << 8); if (v < 65535) return v;
    v = 0; for (int k = 0; k < 4; k++) { int c = getc(f); if (c < 0) return -1; v |= (i64)c << (8 * k); }
    return v;
}

static void mkdirs(const char *d) {
    char p[4096];
    snprintf(p, sizeof p, "%s", d); mkdir(p, 0755);
    snprintf(p, sizeof p, "%s/ckpt", d); mkdir(p, 0755);
    snprintf(p, sizeof p, "%s/seq", d); mkdir(p, 0755);
}

int main(int argc, char **argv) {
    i64 N = 1000000, ck = 1LL << 32; int resume = 0, opt;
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
    { static const i64 tbnd[] = {TIERS}; KT[0] = K0; NT = 0;
      for (size_t k = 0; k < sizeof tbnd / sizeof tbnd[0]; k++) if (tbnd[k] > KT[NT] && tbnd[k] < HMAX) KT[++NT] = tbnd[k];
      KT[++NT] = HMAX; }
    { int ok1 = 0, ok2 = 0; for (int t = 0; t <= NT; t++) { ok1 |= KT[t] == B1; ok2 |= KT[t] == B2; }
      if (!ok1 || (LEVELS >= 2 && !ok2) || B2 > 254) die("B1 and B2 must be tier bounds (and B2 < 255)", 0); }
    for (int t = 1; t <= NT; t++) maint[t] = MAINT_ADD;
    build_ttab();
    bh = calloc(HMAX + 2, sizeof(i64));
    obuf = malloc(OBUF);
    char path[4096];
    if (vb) {                                  // segment verification mode
        if (!va) die("-b needs -a", 0);
        if (strcmp(va, "0") != 0) restore(va);
        FILE *g = fopen(vb, "rb"); u64 m; i64 hm, bn;
        if (!g || fread(&m, 8, 1, g) != 1 || fread(&hm, 8, 1, g) != 1 || fread(&bn, 8, 1, g) != 1) die("cannot read checkpoint B", 0);
        fclose(g);
        N = bn - 1; ck = NLIMIT; wseq = 0;
        if (vs) { vsf = strcmp(vs, "-") == 0 ? stdin : fopen(vs, "rb"); if (!vsf) die("cannot open sequence chunk", 0); }
        goto vstart;
    }
    mkdirs(dir);
    if (resume) {
        snprintf(path, sizeof path, "%s/ckpt/latest", dir);
        FILE *g = fopen(path, "r"); char ck_path[4096];
        if (!g || !fgets(ck_path, sizeof ck_path, g)) die("no checkpoint to resume from", 0);
        fclose(g); ck_path[strcspn(ck_path, "\n")] = 0;
        restore(ck_path);
    }
    nextmaint = nextn; use_blocks = 1;
    snprintf(path, sizeof path, "%s/events.log", dir); evf = fopen(path, "a");
    snprintf(path, sizeof path, "%s/progress.log", dir); progf = fopen(path, "a");
    if (!evf || !progf) die("cannot open logs", 0);
    { char ws[64]; wall(ws, sizeof ws);
      fprintf(progf, "# %s city11 start at n=%lld target N=%lld K0=%d levels=%d B1=%d W1=%d B2=%d W2=%d HMAX=%d tiers:", ws, (long long)nextn, (long long)N,
              K0, LEVELS, B1, W1, B2, W2, HMAX);
      for (int t = 1; t <= NT; t++) fprintf(progf, " %lld", (long long)KT[t]);
      fprintf(progf, "\n"); fflush(progf); }
    if (wseq) seq_open(nextn);
vstart:;
    nextmaint = nextn;

    i64 nextck = ((nextn - 1) / ck + 1) * ck, nextprog = ((nextn - 1) / (1LL << 30) + 1) << 30;
    double t0 = now(), tl = t0; i64 nl = nextn, nstart = nextn;
    int at1 = 0, at2 = 0;
    for (i64 n = nextn; n <= N; n++) {
        cur_n = n;
        if (LEVELS >= 1 && at1) {              // replay the run that follows a tall step
            i64 limit = nextprog < nextck ? nextprog : nextck; if (N < limit) limit = N;
            Entry *E = NULL; int lv = 0;
            if (LEVELS >= 2 && at2) { E = memo_try(2, n, limit); lv = 2; }
            if (!E) { E = memo_try(1, n, limit); lv = 1; }
            at1 = at2 = 0;
            if (E) { memo_apply_state(&KB[lv], E, n, lv); memo_apply_stats(E, n); m_steps[lv] += E->L; n += E->L; }
        }
        i64 h = step(n, 0);
        cnt[h]++; sum += h;
        hash = (hash ^ (u64)h) * FNVP;
        at1 = h > B1; at2 = h > B2;
        if (vb) {
            if (!first[h]) first[h] = n;
            if (h > maxa) maxa = h;
            if (vsf) { i64 v = read_term(vsf); if (v != h) { printf("FAIL stored term a(%lld)=%lld, recomputed %lld\n", (long long)n, (long long)v, (long long)h); return 1; } }
            continue;
        }
        if (!first[h]) { first[h] = n; ev_first(h, n); }
        if (h > maxa) { maxa = h; ev_record(h, n); }
        if (wseq) {
            if (obn + 7 > OBUF) oflush();
            if (h < 255) obuf[obn++] = (unsigned char)h;
            else if (h < 65535) { obuf[obn++] = 255; obuf[obn++] = h & 255; obuf[obn++] = (unsigned char)(h >> 8); }
            else { obuf[obn++] = 255; obuf[obn++] = 255; obuf[obn++] = 255; for (int k = 0; k < 4; k++) obuf[obn++] = (unsigned char)(h >> (8 * k)); }
        }
        if (n == nextprog || n == N || n == nextck) {
            nextn = n + 1;
            if (n == nextprog || n == N) {
                double t = now(); char ws[64]; wall(ws, sizeof ws);
                i64 tot = 0; for (int t2 = 1; t2 <= NT; t2++) tot += tier[t2].n;
                i64 m0 = 0; while (first[m0]) m0++;
                i64 done = n - nstart + 1;
                fprintf(progf, "%s n=%lld %.2f ns/term hash=%016llx sum=%lld max=%lld mex=%lld t0=%lld F=%lld tiers=%lld"
                        " L1: %.2f%% hit=%lld miss=%lld impure=%lld bound=%lld entries=%lld %.0fMB clears=%lld"
                        " L2: %.2f%% hit=%lld miss=%lld impure=%lld bound=%lld long=%lld entries=%lld %.0fMB clears=%lld\n",
                        ws, (long long)n, 1e9 * (t - tl) / (n - nl + 1), (unsigned long long)hash, (long long)sum, (long long)maxa,
                        (long long)m0, (long long)t0n, (long long)fn, (long long)tot,
                        100.0 * m_steps[1] / done, (long long)m_hit[1], (long long)m_miss[1], (long long)m_impure[1], (long long)m_bound[1],
                        (long long)mcount[1], mbytes[1] / 1048576.0, (long long)m_clears[1],
                        100.0 * m_steps[2] / done, (long long)m_hit[2], (long long)m_miss[2], (long long)m_impure[2], (long long)m_bound[2],
                        (long long)m_long[2], (long long)mcount[2], mbytes[2] / 1048576.0, (long long)m_clears[2]);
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
        printf("%s segment %lld..%lld (city5 L%d recompute)  H=%lld  hash=%016llx  max=%lld  %.1f ns/term%s\n", bad ? "FAIL" : "OK", (long long)nstart, (long long)N,
               LEVELS, (long long)vH, (unsigned long long)hash, (long long)maxa, 1e9 * el / (N - nstart + 1), vsf ? "  (stored sequence checked)" : "");
        return bad;
    }
    fprintf(stderr, "done: n=%lld  %.1f ns/term this session  max=%lld  sum=%lld  hash=%016llx\n",
            (long long)(nextn - 1), N >= nstart ? 1e9 * el / (N - nstart + 1) : 0.0, (long long)maxa, (long long)sum, (unsigned long long)hash);
    return 0;
}
