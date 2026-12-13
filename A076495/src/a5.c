// a5.c -- searches for a(5) of A076495 (x with sigma(x) mod x = 5), plus the
// general forms of the same searches that are used to validate them.
//
// Parity reduction.  If sigma(x) = K x + 5 then
//   x even         => K x even  => sigma(x) odd => x = m^2 or 2 m^2;
//   x odd, K even  => sigma(x) odd                => x = m^2;
//   x odd, K odd   => sigma(x) even               => x is not a square, and
//      K = 1 is impossible: a composite x has sigma(x) - x >= 1 + sqrt(x), so
//            sigma(x) = x + 5 needs x <= 16, and no x <= 16 works (5 is untouchable);
//      K >= 5 needs sigma(x)/x > 5, impossible for odd x <= N while the product of
//            p/(p-1) over the first w(N) odd primes is < 5 (checked at run time);
//      so K = 3: sigma(x) = 3x + 5.
//
// Subcommands (all multi-threaded):
//   sqsieve --N X [--cmin a --cmax b]
//       brute force over every m with m^2 <= N (resp. 2m^2 <= N): factor m by a
//       segmented sieve, record x = m^2 and x = 2m^2 with sigma(x) mod x in [a, b].
//   sqdfs   --N X [--cmin a --cmax b]
//       the same set of x, by depth-first search over m = a * q^f (q = largest prime
//       of m).  For f = 1 the prime q is solved for: sigma(x) = A (1 + q + q^2),
//       A = sigma(a^2) or sigma(2a^2), and  A(1+q+q^2) = K w q^2 + c  (w = a^2 or 2a^2)
//       has, for c < A, the single candidate q = floor(A/D) + 1 with D = K w - A.
//       Solutions with c >= A have q <= A <= cmax and are enumerated directly.
//   kdfs    --N X --K k [--cmin a --cmax b] [--odd]
//       every x <= N (odd x only with --odd) with sigma(x) = k x + c, c in [a, b],
//       1 <= c < x.  Depth-first over x = m * p^e (p = largest prime), solving for
//       p when e = 1, pruning with the bound  sigma(x)/x < prod_{p | x} p/(p-1).
//
// Output: one line per c: "c count min_x hash flag" (flag F = family case).

#include "common.h"

static u32 *pr;
static size_t np;
static double *lfac, *lpr;
static u64 CMIN = 1, CMAX = 5;
static int g_stats = 0;
static u64 T_TOP = 100000, BLKQ = 64;
static u64 g_part_i = 0, g_part_k = 1;
static atomic_ullong g_unit, g_units_done;
static u64 g_units_total;
#define CLAIM 4
#define PCH 64

typedef struct {
  u64 *cnt, *hsh;
  u128 *minx;
  unsigned char *fam;
  u64 nodes, cand, ptests, direct, found, nums, fastq;
  u64 unit, pv, claim_lo, claim_hi;
  int counting;
} th_t;

static inline u64 hash_x(u128 x) {
  u64 lo = (u64)x, hi = (u64)(x >> 64);
  return hi ? mix64(lo ^ mix64(hi)) : mix64(lo);
}

static inline void record(th_t *t, u128 x, u64 c) {
  u64 k = c - CMIN;
  t->found++;
  t->cnt[k]++;
  if (x < t->minx[k]) t->minx[k] = x;
  t->hsh[k] += hash_x(x);
}

static inline int mine(th_t *t) {
  u64 u = t->unit++;
  if (g_part_k > 1 && (u / PCH) % g_part_k != g_part_i) return 0;
  u64 v = t->pv++;
  if (t->counting) return 0;
  while (v >= t->claim_hi) {
    t->claim_lo = atomic_fetch_add(&g_unit, CLAIM);
    t->claim_hi = t->claim_lo + CLAIM;
  }
  if (v >= t->claim_lo) { atomic_fetch_add(&g_units_done, 1); return 1; }
  return 0;
}

// r = A mod x, assuming A / x < 2^50
static inline u128 mod_smallq(u128 A, u128 x) {
  u64 K = (u64)((double)A / (double)x);
  u128 Kx = (u128)K * x;
  while (Kx > A) Kx -= x;
  u128 r = A - Kx;
  while (r >= x) r -= x;
  return r;
}

static void die_verify(const char *what, u128 x, u128 sig, u64 c) {
  char b1[48], b2[48];
  fprintf(stderr, "INTERNAL ERROR (%s): x=%s sigma=%s c=%llu\n", what, u128_str(x, b1), u128_str(sig, b2),
          (unsigned long long)c);
  exit(3);
}

// sigma(x) mod x for x in [CMIN, CMAX] -> record
static inline void check_res(th_t *t, u128 x, u128 sig) {
  t->direct++;
  u128 r = mod_smallq(sig, x);
  if (r >= CMIN && r <= CMAX) {
    if (sig % x != r) die_verify("mod", x, sig, (u64)r);
    record(t, x, (u64)r);
  }
}

// primes in [a, b] (stats mode family enumeration), b fits in 64 bits
static void enum_primes(u64 a, u64 b, void (*cb)(void *, u64), void *ctx) {
  if (a < 2) a = 2;
  if (a > b) return;
  const u64 W = 1 << 22;
  unsigned char *seg = (unsigned char *)malloc(W);
  for (u64 lo = a; lo <= b; lo += W) {
    u64 hi = lo + W - 1;
    if (hi > b || hi < lo) hi = b;
    memset(seg, 1, hi - lo + 1);
    for (size_t k = 0; k < np; k++) {
      u64 p = pr[k];
      if (p * p > hi) break;
      u64 st = (lo + p - 1) / p * p;
      if (st < p * p) st = p * p;
      for (u64 j = st; j <= hi; j += p) seg[j - lo] = 0;
    }
    if ((u64)pr[np - 1] * pr[np - 1] < hi) die("enum_primes: prime table too short");
    for (u64 j = lo; j <= hi; j++)
      if (seg[j - lo]) cb(ctx, j);
    if (hi == b) break;
  }
  free(seg);
}

// ===========================================================================
// sqsieve: brute force over m
// ===========================================================================
#define SEG_LOG 15
#define SEG ((u64)1 << SEG_LOG)
#define BLK 1022
typedef struct { u32 p; u32 off; u64 inv; } hit_t;
typedef struct blk { struct blk *next; u32 n, pad; hit_t e[BLK]; } blk_t;
typedef struct {
  blk_t **ring;
  u32 R;
  blk_t *freel;
  u64 *sp;
  u128 *so;
  u32 *soff;
} sv_t;

static u64 SQ_M1, SQ_M2, SQ_chunk, SQ_nchunks;
static size_t SQ_ns;
static u64 *SQ_inv;
static atomic_ullong SQ_next, SQ_done;

static blk_t *blk_alloc(sv_t *v) {
  blk_t *b = v->freel;
  if (b) { v->freel = b->next; return b; }
  b = (blk_t *)malloc(sizeof(blk_t));
  if (!b) die("out of memory");
  return b;
}
static inline void push_hit(sv_t *v, u32 r, u32 p, u32 off, u64 inv) {
  blk_t *b = v->ring[r];
  if (!b || b->n == BLK) {
    blk_t *nb = blk_alloc(v);
    nb->next = b; nb->n = 0; v->ring[r] = nb; b = nb;
  }
  hit_t *h = &b->e[b->n++];
  h->p = p; h->off = off; h->inv = inv;
}
static inline void sq_apply(u64 *sp, u128 *so, u32 i, u64 m, u64 p, u64 inv) {
  u64 q = m * inv;
  u64 tq = q * inv;
  if (umulh(tq, p) != 0) {
    sp[i] *= p;
    so[i] *= (u128)p * p + p + 1;
    return;
  }
  u64 pe = p * p;
  u128 sg = (u128)1 + p + (u128)p * p;  // sigma(p^2), will become sigma(p^(2e))
  u128 p2 = (u128)p * p;
  sg = sg * p2 + p + 1;  // e = 2: sigma(p^4)
  q = tq;
  for (;;) {
    tq = q * inv;
    if (umulh(tq, p) != 0) break;
    q = tq;
    pe *= p;
    sg = sg * p2 + p + 1;
  }
  sp[i] *= pe;
  so[i] *= sg;
}

static void sq_chunk(th_t *t, sv_t *v, u64 C0, u64 C1) {
  const u64 total = C1 - C0;
  const u64 rt = isqrt_u64(C1 - 1);
  for (size_t k = 1; k < SQ_ns; k++) {
    u64 p = pr[k], r = C0 % p;
    v->soff[k] = (u32)(r ? p - r : 0);
  }
  for (size_t k = SQ_ns; k < np; k++) {
    u64 p = pr[k];
    if (p > rt) break;
    u64 r = C0 % p, first = r ? p - r : 0;
    if (first < total) push_hit(v, (u32)((first >> SEG_LOG) % v->R), (u32)p, (u32)(first & (SEG - 1)), SQ_inv[k]);
  }
  const u64 nseg = (total + SEG - 1) >> SEG_LOG;
  u64 *sp = v->sp;
  u128 *so = v->so;
  for (u64 s = 0; s < nseg; s++) {
    const u64 L = C0 + (s << SEG_LOG);
    const u32 len = (u32)((C1 - L) < SEG ? (C1 - L) : SEG);
    for (u32 i = 0; i < len; i++) {
      sp[i] = (u64)1 << __builtin_ctzll(L + i);
      so[i] = 1;
    }
    for (size_t k = 1; k < SQ_ns; k++) {
      u64 p = pr[k], inv = SQ_inv[k];
      u32 i = v->soff[k];
      for (; i < len; i += (u32)p) sq_apply(sp, so, i, L + i, p, inv);
      v->soff[k] = i - len;
    }
    {
      u32 slot = (u32)(s % v->R);
      blk_t *b = v->ring[slot];
      v->ring[slot] = NULL;
      while (b) {
        for (u32 j = 0; j < b->n; j++) {
          hit_t h = b->e[j];
          sq_apply(sp, so, h.off, L + h.off, h.p, h.inv);
          u64 nxt = (s << SEG_LOG) + h.off + h.p;
          if (nxt < total) push_hit(v, (u32)((nxt >> SEG_LOG) % v->R), h.p, (u32)(nxt & (SEG - 1)), h.inv);
        }
        blk_t *nx = b->next;
        b->next = v->freel; v->freel = b; b = nx;
      }
    }
    for (u32 i = 0; i < len; i++) {
      u64 m = L + i;
      u64 c = (u64)((double)m / (double)sp[i]);  // exact for m < 2^53
      u128 sog = so[i];
      if (c > 1) sog *= (u128)c * c + c + 1;
      int j = __builtin_ctzll(m);
      u128 m2 = (u128)m * m;
      if (m <= SQ_M1) {
        u128 A1 = ((((u128)1) << (2 * j + 1)) - 1) * sog;
        check_res(t, m2, A1);
      }
      if (m <= SQ_M2) {
        u128 A2 = ((((u128)1) << (2 * j + 2)) - 1) * sog;
        check_res(t, 2 * m2, A2);
      }
    }
    t->nums += len;
  }
}

typedef struct { th_t *t; sv_t v; } sqarg_t;
static void *sq_worker(void *arg) {
  sqarg_t *a = (sqarg_t *)arg;
  for (;;) {
    u64 c = atomic_fetch_add(&SQ_next, 1);
    if (c >= SQ_nchunks) break;
    u64 C0 = 1 + c * SQ_chunk, C1 = C0 + SQ_chunk;
    if (C1 > SQ_M1 + 1) C1 = SQ_M1 + 1;
    sq_chunk(a->t, &a->v, C0, C1);
    atomic_fetch_add(&SQ_done, 1);
  }
  return NULL;
}

// ===========================================================================
// sqdfs: x = m^2 and 2 m^2 by DFS over m = a q^f, solving for q when f = 1
// ===========================================================================
static u64 D_M1, D_M2;

static void sq_leaf_one(th_t *t, u64 a, u64 P, u128 A, u128 w, u64 qmax, int odd_only) {
  u64 qlo = P + 1;
  if (odd_only && qlo < 3) qlo = 3;
  if (qlo > qmax) return;
  u64 qb = 0;  // q <= qb enumerated directly
  if (A <= CMAX) {
    qb = CMAX < qmax ? CMAX : qmax;
    for (size_t i = 0; i < np && pr[i] <= qb; i++) {
      u64 q = pr[i];
      if (q < qlo) continue;
      u128 x = w * q * q;
      check_res(t, x, A * ((u128)1 + q + (u128)q * q));
    }
    if ((u64)pr[np - 1] < qb) die("sqdfs: prime table shorter than cmax");
  }
  u64 qfrom = qlo > qb + 1 ? qlo : qb + 1;
  if (qfrom > qmax) return;
  // c < A: q = floor(A/D) + 1, D = K w - A > 0, D <= A/qfrom + A/qfrom^2
  u128 Dmax = A / qfrom + A / ((u128)qfrom * qfrom) + 1;
  u128 K = A / w + 1;
  for (u128 D = K * w - A; D <= Dmax; D += w) {
    t->cand++;
    u128 q = A / D + 1;
    if (q < qfrom) break;  // q only decreases as D grows
    if (q > qmax) continue;
    u128 lhs = A * (q + 1), rhs = D * q * q;
    if (lhs <= rhs) continue;
    u128 c = lhs - rhs;
    if (c < CMIN || c > CMAX) continue;
    t->ptests++;
    if (!is_prime_u64((u64)q)) continue;
    u128 x = w * q * q, sig = A * (1 + q + q * q);
    if (sig % x != c) die_verify("sqdfs leaf", x, sig, (u64)c);
    record(t, x, (u64)c);
  }
  (void)a;
}

static void sq_node_leaf(th_t *t, u64 a, u64 P, int j, u128 so) {
  u128 A1 = ((((u128)1) << (2 * j + 1)) - 1) * so;
  u128 A2 = ((((u128)1) << (2 * j + 2)) - 1) * so;
  u128 w1 = (u128)a * a, w2 = 2 * w1;
  sq_leaf_one(t, a, P, A1, w1, D_M1 / a, 0);
  sq_leaf_one(t, a, P, A2, w2, D_M2 / a, 1);
}

static void sq_dfs(th_t *t, u64 a, size_t pidx, int j, u128 so);

// child prime pr[i] of node a: direct checks (f >= 2) and child nodes
static void sq_child(th_t *t, u64 a, int j, u128 so, size_t i, int top_mode) {
  const u64 q = pr[i], qn = pr[i + 1];
  u128 A1 = ((((u128)1) << (2 * j + 1)) - 1) * so;
  u128 A2 = ((((u128)1) << (2 * j + 2)) - 1) * so;
  u64 qf = q;
  u128 T = (u128)1 + q + (u128)q * q;  // sigma(q^(2f))
  u128 q2 = (u128)q * q;
  for (int f = 1;; f++) {
    u64 am = a * qf;
    // f = 1 is solved for in the leaf of node a, except x = 2 * 2^2 (q = 2 is
    // excluded there for x = 2m^2 because sigma(2 a^2 q^2) != sigma(2a^2) sigma(q^2)).
    if (f >= 2) check_res(t, (u128)am * am, A1 * T);
    if ((f >= 2 || q == 2) && am <= D_M2) {
      u128 sig2 = (q == 2) ? ((((u128)1) << (2 * f + 2)) - 1) : A2 * T;  // q = 2 only when a = 1
      check_res(t, 2 * (u128)am * am, sig2);
    }
    if ((u128)am * qn <= D_M1) {
      if (!top_mode || am >= T_TOP) {
        if (q == 2) sq_dfs(t, am, i, f, so);
        else sq_dfs(t, am, i, j, so * T);
      }
    }
    if ((u128)am * q > D_M1) break;
    qf *= q;
    T = T * q2 + q + 1;
  }
}

static void sq_dfs(th_t *t, u64 a, size_t pidx, int j, u128 so) {
  t->nodes++;
  sq_node_leaf(t, a, pr[pidx], j, so);
  for (size_t i = pidx + 1;; i++) {
    u64 q = pr[i];
    if ((u128)a * q * q > D_M1) break;
    sq_child(t, a, j, so, i, 0);
  }
}

static void sq_top(th_t *t, u64 a, i64 pidx, int j, u128 so) {
  u64 P = pidx < 0 ? 1 : pr[pidx];
  if (mine(t)) {
    t->nodes++;
    sq_node_leaf(t, a, P, j, so);
  }
  size_t i0 = (size_t)(pidx + 1);
  for (size_t i = i0; i < np; i += BLKQ) {
    if ((u128)a * pr[i] * pr[i] > D_M1) break;
    if (mine(t)) {
      for (size_t ii = i; ii < i + BLKQ && ii < np; ii++) {
        if ((u128)a * pr[ii] * pr[ii] > D_M1) break;
        sq_child(t, a, j, so, ii, 1);
      }
    }
  }
  for (size_t ii = i0; ii + 1 < np; ii++) {
    u64 q = pr[ii];
    if ((u128)a * q >= T_TOP) break;
    if ((u128)a * q * pr[ii + 1] > D_M1) break;
    u64 qf = q;
    u128 T = (u128)1 + q + (u128)q * q, q2 = (u128)q * q;
    for (int f = 1;; f++) {
      u64 am = a * qf;
      if (am >= T_TOP) break;
      if ((u128)am * pr[ii + 1] > D_M1) break;
      if (q == 2) sq_top(t, am, (i64)ii, f, so);
      else sq_top(t, am, (i64)ii, j, so * T);
      if ((u128)am * q >= T_TOP) break;
      qf *= q;
      T = T * q2 + q + 1;
    }
  }
}

static void *sqdfs_worker(void *arg) {
  th_t *t = (th_t *)arg;
  sq_top(t, 1, -1, 0, 1);
  return NULL;
}

// ===========================================================================
// kdfs: sigma(x) = K x + c, c in [CMIN, CMAX], 1 <= c < x
// A node is (m, s = sigma(m), i0) where i0 is the index of the smallest prime
// allowed next (so P(m) < pr[i0]; for the root, i0 = 0 allows 2, i0 = 1 only odd).
// ===========================================================================
static u128 KN;
static u64 KK;
static int KODD = 0;
static int g_fast = 1;  // kdfs: fast loop over children that can take only one more prime
static double g_logK;

// log of an upper bound for sigma(r)/r over r <= B with all prime factors >= pr[i0]
static inline double logU(size_t i0, u128 B) {
  double lB = log((double)B) + 1e-9, lp = 0, lu = 0;
  for (size_t i = i0;; i++) {
    if (i >= np) die("kdfs: prime table too short for the abundancy bound (raise --plimit)");
    lp += lpr[i];
    if (lp > lB) return lu;
    lu += lfac[i];
  }
}

static inline double log_ab(u128 m, u128 s) { return log((double)s) - log((double)m); }
static inline u64 prevP(size_t i0) { return i0 ? pr[i0 - 1] : 1; }

typedef struct { th_t *t; u128 m; u64 c; } kfam_t;
static void kfam_cb(void *v, u64 p) {
  kfam_t *f = (kfam_t *)v;
  record(f->t, f->m * p, f->c);
}

// x = m p with p prime, p > P, p <= KN/m
static void k_leaf(th_t *t, u128 m, u128 s, u64 P) {
  u128 B = KN / m;
  u128 pmin = (u128)P + 1;
  if (pmin > B) return;
  u128 Km = (u128)KK * m;
  if (Km > s) {  // c = s - D p
    u128 D = Km - s;
    if (s < CMIN) return;
    u128 phi = (s - CMIN) / D;
    if (phi > B) phi = B;
    u128 plo = pmin;
    if (s > CMAX) {
      u128 lo = (s - CMAX + D - 1) / D;
      if (lo > plo) plo = lo;
    }
    for (u128 p = plo; p <= phi; p++) {
      u128 c = s - D * p;
      t->cand++;
      if (c >= m * p) continue;
      t->ptests++;
      if (!is_prime_u128(p)) continue;
      u128 x = m * p, sig = s * (p + 1);
      if (sig != (u128)KK * x + c) die_verify("kdfs leaf", x, sig, (u64)c);
      record(t, x, (u64)c);
    }
  } else if (Km == s) {  // family: c = s for every prime p > max(P, s/m)
    if (s >= CMIN && s <= CMAX) {
      u128 y = s / m;
      if (y < P) y = P;
      if (y >= (u128)U64MAX) return;
      u64 p0 = (u64)y + 1;
      while (!is_prime_u64(p0)) p0++;
      if ((u128)p0 > B) return;
      t->fam[(u64)s - CMIN] = 1;
      if (g_stats) {
        kfam_t f = {t, m, (u64)s};
        if (B > (u128)U64MAX) die("family enumeration too large");
        enum_primes(p0, (u64)B, kfam_cb, &f);
      } else {
        record(t, m * p0, (u64)s);
      }
    }
  } else if (s < CMAX) {  // c = s + (s - K m) p
    u128 Dp = s - Km;
    for (u128 p = pmin; p <= B; p++) {
      u128 c = s + Dp * p;
      if (c > CMAX) break;
      t->cand++;
      if (c < CMIN || c >= m * p) continue;
      t->ptests++;
      if (!is_prime_u128(p)) continue;
      record(t, m * p, (u64)c);
    }
  }
}

static inline void k_direct(th_t *t, u128 x, u128 sig) {
  t->direct++;
  u128 Kx = (u128)KK * x;
  if (sig < Kx + CMIN || sig > Kx + CMAX) return;
  u128 c = sig - Kx;
  if (c >= x) return;
  record(t, x, (u64)c);
}

// node pruning: nothing at or below m can satisfy sigma(x) = K x + c, c in range
static int k_prune(u128 m, u128 s, size_t i0) {
  if (m > 1 && s >= (u128)KK * m + CMAX) return 1;  // sigma(x)/x >= s/m >= K + CMAX/m > K + c/x
  if (log_ab(m, s) + logU(i0, KN / m) < g_logK - 1e-9) return 1;  // sigma(x)/x < K
  return 0;
}

static void k_dfs(th_t *t, u128 m, u128 s, size_t i0);

// child prime pr[i] of node m (B = KN/m): x = m q^e (e >= 2) checked directly,
// nodes m q^e recursed into.  Returns 0 when this and all larger primes are
// hopeless (the bound is decreasing in q), so the caller stops.
static int k_child(th_t *t, u128 m, u128 s, u128 B, size_t i, int top_mode) {
  if (i + 1 >= np) die("kdfs: prime table too short (raise --plimit)");
  const u64 q = pr[i];
  if ((u128)q * q > B) return 0;
  if (log_ab(m, s) + lfac[i] + logU(i + 1, B / q) < g_logK - 1e-9) return 0;
  u128 qe = q, sq = (u128)1 + q;
  for (int e = 1;; e++) {
    u128 m2 = m * qe, s2 = s * sq;
    if (e >= 2) k_direct(t, m2, s2);
    if (s2 >= (u128)KK * m2 + CMAX) break;  // too abundant for m2 and anything above it
    u128 B2 = B / qe;                         // = floor(KN / m2)
    if ((u128)pr[i + 1] <= B2) {
      if (!top_mode || m2 >= T_TOP) k_dfs(t, m2, s2, i + 1);
    }
    if (B2 < q) break;  // m2 * q > KN
    qe *= q;
    sq = sq * q + 1;
  }
  return 1;
}

static inline double u2d(u128 x) { return (double)(u64)(x >> 64) * 18446744073709551616.0 + (double)(u64)x; }

// The children m q of node (m, s), q = pr[j], pr[j+1], ..., from the point where m q can
// take at most one more prime: pr[j+1]^2 pr[j] > B = floor(KN/m), which stays true as j
// grows.  For each such q this finds exactly what k_child(t, m, s, B, j, 0) finds:
//   * x = m q p, p prime, q < p <= B/q.  With s2 = s (1+q) and D = K m q - s2 > CMAX - CMIN,
//     c = s2 - D p allows at most one p, p = floor((s2 - CMIN) / D); it is estimated in
//     double precision (skipped only when certainly outside (q, B/q]) and then corrected
//     exactly.  The other cases go to k_leaf;
//   * x = m q^e (e >= 2) and the nodes m q^e: exactly as in k_child.
// The loop stops when q^2 > B, or when sigma(x)/x < K for everything in reach: with at most
// one prime r > q left, sigma(x)/x < s/m * q/(q-1) * r/(r-1), r >= pr[j+1].  k_child's bound
// logU(j+1, B/q) is at most lfac[j+1] here, so this loop stops no earlier than k_child would.
static void k_fast_tail(th_t *t, u128 m, u128 s, u128 B, size_t j) {
  const double la = log_ab(m, s), lim = g_logK - 1e-9, Bd = u2d(B);
  const u128 W = (u128)(CMAX - CMIN);
  for (;; j++) {
    if (j + 1 >= np) die("kdfs: prime table too short (raise --plimit)");
    const u64 q = pr[j];
    if ((u128)q * q > B) return;
    if (la + lfac[j] + lfac[j + 1] < lim) return;
    t->fastq++;
    const u128 m2 = m * q, s2 = s * ((u128)q + 1), Km2 = (u128)KK * m2;
    if (s2 >= Km2 + CMAX) continue;  // m q and all its multiples are too abundant (k_child: break)
    if (Km2 > s2 && Km2 - s2 > W && s2 >= CMIN) {
      const u128 D = Km2 - s2, num = s2 - CMIN;
      const double pd = u2d(num) / u2d(D), qd = (double)q;
      if (pd >= qd * (1 - 1e-12) && pd <= Bd / qd * (1 + 1e-12) + 2) {
        u128 p;
        if (pd < 4e15) {
          p = (u128)(u64)pd;
          while (p > 0 && D * p > num) p--;
          while (num - D * p >= D) p++;
        } else {
          p = num / D;
        }
        const u128 c = s2 - D * p;  // >= CMIN since p = floor((s2 - CMIN) / D)
        t->cand++;
        if (c <= CMAX && p > q && p * q <= B && c < m2 * p) {
          t->ptests++;
          if (is_prime_u128(p)) {
            const u128 x = m2 * p, sig = s2 * (p + 1);
            if (sig != (u128)KK * x + c) die_verify("kdfs fast leaf", x, sig, (u64)c);
            record(t, x, (u64)c);
          }
        }
      }
    } else if ((u128)pr[j + 1] <= B / q) {
      k_leaf(t, m2, s2, q);
    }
    // e >= 2, exactly as in k_child (here q^2 <= B)
    u128 qe = (u128)q * q, sq = (u128)1 + q + qe;
    for (;;) {
      const u128 m3 = m * qe, s3 = s * sq;
      k_direct(t, m3, s3);
      if (s3 >= (u128)KK * m3 + CMAX) break;
      const u128 B3 = B / qe;
      if ((u128)pr[j + 1] <= B3) k_dfs(t, m3, s3, j + 1);
      if (B3 < q) break;
      qe *= q;
      sq = sq * q + 1;
    }
  }
}

static void k_dfs(th_t *t, u128 m, u128 s, size_t i0) {
  if (k_prune(m, s, i0)) return;
  t->nodes++;
  k_leaf(t, m, s, prevP(i0));
  u128 B = KN / m;
  for (size_t i = i0;; i++) {
    if (g_fast) {
      if (i + 1 >= np) die("kdfs: prime table too short (raise --plimit)");
      const u128 r = pr[i + 1];
      if (r * r * pr[i] > B) {  // m pr[i] and later children can take at most one more prime
        k_fast_tail(t, m, s, B, i);
        return;
      }
    }
    if (!k_child(t, m, s, B, i, 0)) break;
  }
}

static void k_top(th_t *t, u128 m, u128 s, size_t i0) {
  if (k_prune(m, s, i0)) return;
  if (mine(t)) {
    t->nodes++;
    k_leaf(t, m, s, prevP(i0));
  }
  u128 B = KN / m;
  double la = log_ab(m, s);
  for (size_t i = i0;; i += BLKQ) {
    if (i + 1 >= np) die("kdfs: prime table too short (raise --plimit)");
    u64 q = pr[i];
    if ((u128)q * q > B) break;
    if (la + lfac[i] + logU(i + 1, B / q) < g_logK - 1e-9) break;
    if (mine(t)) {
      for (size_t ii = i; ii < i + BLKQ; ii++)
        if (!k_child(t, m, s, B, ii, 1)) break;
    }
  }
  for (size_t ii = i0;; ii++) {
    if (ii + 1 >= np) die("kdfs: prime table too short (raise --plimit)");
    u64 q = pr[ii];
    if (m * q >= T_TOP) break;
    if ((u128)q * q > B) break;
    if (la + lfac[ii] + logU(ii + 1, B / q) < g_logK - 1e-9) break;
    u128 qe = q, sq = (u128)1 + q;
    for (;;) {
      u128 m2 = m * qe, s2 = s * sq;
      if (m2 >= T_TOP) break;
      if (s2 >= (u128)KK * m2 + CMAX) break;
      if ((u128)pr[ii + 1] > KN / m2) break;
      k_top(t, m2, s2, ii + 1);
      if (m2 * q >= T_TOP) break;
      qe *= q;
      sq = sq * q + 1;
    }
  }
}

static size_t k_root_i0;
static void *kdfs_worker(void *arg) {
  th_t *t = (th_t *)arg;
  k_top(t, 1, 1, k_root_i0);
  return NULL;
}

// ===========================================================================

static void usage(void) {
  fprintf(stderr,
          "usage: a5 sqsieve --N X [--cmin a] [--cmax b] [--threads t]\n"
          "       a5 sqdfs   --N X [--cmin a] [--cmax b] [--threads t] [--top T] [--part i/k]\n"
          "       a5 kdfs    --N X --K k [--odd] [--cmin a] [--cmax b] [--stats] [--threads t] [--top T] [--nofast]\n"
          "                  [--plimit L] [--part i/k]\n"
          "  defaults: cmin=1 cmax=5 (so 'a5 kdfs --N 1e20 --K 3 --odd --cmin 5' is the a(5) odd search)\n");
  exit(1);
}

static void print_results(const char *mode, th_t *ths, int nth, double el, const char *extra) {
  u64 W = CMAX - CMIN + 1;
  u64 *cnt = (u64 *)calloc(W, sizeof(u64)), *hsh = (u64 *)calloc(W, sizeof(u64));
  u128 *minx = (u128 *)malloc(W * sizeof(u128));
  unsigned char *fam = (unsigned char *)calloc(W, 1);
  u64 nodes = 0, cand = 0, ptests = 0, direct = 0, found = 0, nums = 0, fastq = 0;
  for (u64 k = 0; k < W; k++) minx[k] = ~(u128)0;
  for (int i = 0; i < nth; i++) {
    th_t *t = &ths[i];
    nodes += t->nodes; fastq += t->fastq; cand += t->cand; ptests += t->ptests; direct += t->direct; found += t->found; nums += t->nums;
    for (u64 k = 0; k < W; k++) {
      cnt[k] += t->cnt[k];
      hsh[k] += t->hsh[k];
      if (t->minx[k] < minx[k]) minx[k] = t->minx[k];
      fam[k] |= t->fam[k];
    }
  }
  printf("# a5 %s %s cmin=%llu cmax=%llu threads=%d seconds=%.1f nodes=%llu numbers=%llu direct=%llu cand=%llu "
         "ptests=%llu found=%llu fastq=%llu part=%llu/%llu%s\n",
         mode, extra, (unsigned long long)CMIN, (unsigned long long)CMAX, nth, el, (unsigned long long)nodes,
         (unsigned long long)nums, (unsigned long long)direct, (unsigned long long)cand, (unsigned long long)ptests,
         (unsigned long long)found, (unsigned long long)fastq, (unsigned long long)g_part_i, (unsigned long long)g_part_k,
         g_stats ? " stats" : "");
  printf("# c count min_x hash flag\n");
  char b[48];
  for (u64 k = 0; k < W; k++)
    printf("%llu %llu %s %016llx %s\n", (unsigned long long)(CMIN + k), (unsigned long long)cnt[k],
           u128_str(minx[k] == ~(u128)0 ? 0 : minx[k], b), (unsigned long long)hsh[k], fam[k] ? "F" : "-");
  fflush(stdout);
}

static void wait_units(double t0) {
  double last = t0;
  for (;;) {
    if (atomic_load(&g_units_done) >= g_units_total) break;
    usleep(100000);
    double tn = now_sec();
    if (tn - last >= 60.0) {
      last = tn;
      fprintf(stderr, "  units %llu/%llu  elapsed %.0fs\n", (unsigned long long)atomic_load(&g_units_done),
              (unsigned long long)g_units_total, tn - t0);
    }
  }
}

int main(int argc, char **argv) {
  if (argc < 2) usage();
  const char *mode = argv[1];
  int nth = default_threads();
  u128 N = 0;
  u64 K = 0, plimit = 0;
  int have_cmin = 0;
  for (int i = 2; i < argc; i++) {
    if (!strcmp(argv[i], "--N") && i + 1 < argc) N = parse_u128(argv[++i]);
    else if (!strcmp(argv[i], "--K") && i + 1 < argc) K = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--cmin") && i + 1 < argc) { CMIN = parse_u64(argv[++i]); have_cmin = 1; }
    else if (!strcmp(argv[i], "--cmax") && i + 1 < argc) CMAX = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--top") && i + 1 < argc) T_TOP = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--blk") && i + 1 < argc) BLKQ = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--plimit") && i + 1 < argc) plimit = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--odd")) KODD = 1;
    else if (!strcmp(argv[i], "--nofast")) g_fast = 0;
    else if (!strcmp(argv[i], "--stats")) g_stats = 1;
    else if (!strcmp(argv[i], "--part") && i + 1 < argc) {
      if (sscanf(argv[++i], "%llu/%llu", (unsigned long long *)&g_part_i, (unsigned long long *)&g_part_k) != 2 ||
          g_part_k == 0 || g_part_i >= g_part_k)
        usage();
    } else usage();
  }
  (void)have_cmin;
  if (N < 8) usage();
  if (CMIN < 1 || CMAX < CMIN || CMAX - CMIN > 50000000) die("bad cmin/cmax");
  char Nbuf[48], extra[160];
  u128_str(N, Nbuf);
  th_t *ths = (th_t *)calloc((size_t)nth + 1, sizeof(th_t));
  u64 W = CMAX - CMIN + 1;
  for (int i = 0; i <= nth; i++) {
    ths[i].cnt = (u64 *)calloc(W, sizeof(u64));
    ths[i].hsh = (u64 *)calloc(W, sizeof(u64));
    ths[i].minx = (u128 *)malloc(W * sizeof(u128));
    ths[i].fam = (unsigned char *)calloc(W, 1);
    for (u64 k = 0; k < W; k++) ths[i].minx[k] = ~(u128)0;
  }
  pthread_t *tid = (pthread_t *)malloc((size_t)nth * sizeof(pthread_t));

  if (!strcmp(mode, "sqsieve")) {
    u128 m1 = isqrt_u128(N), m2 = isqrt_u128(N / 2);
    if (m1 >= ((u64)1 << 50)) die("sqsieve: sqrt(N) must be < 2^50");
    SQ_M1 = (u64)m1;
    SQ_M2 = (u64)m2;
    u64 rt = isqrt_u64(SQ_M1);
    pr = sieve_primes(rt < SEG ? SEG : rt, &np);
    SQ_inv = (u64 *)malloc(np * sizeof(u64));
    SQ_ns = np;
    for (size_t k = 0; k < np; k++) {
      SQ_inv[k] = (pr[k] & 1) ? inv_mod_2_64(pr[k]) : 0;
      if (pr[k] > SEG && SQ_ns == np) SQ_ns = k;
    }
    u32 R = (u32)(pr[np - 1] / SEG + 3);
    SQ_chunk = (u64)1 << 22;
    SQ_nchunks = (SQ_M1 - 1) / SQ_chunk + 1;
    sqarg_t *args = (sqarg_t *)calloc((size_t)nth, sizeof(sqarg_t));
    for (int i = 0; i < nth; i++) {
      args[i].t = &ths[i];
      args[i].v.R = R;
      args[i].v.ring = (blk_t **)calloc(R, sizeof(blk_t *));
      args[i].v.sp = (u64 *)malloc(SEG * sizeof(u64));
      args[i].v.so = (u128 *)malloc(SEG * sizeof(u128));
      args[i].v.soff = (u32 *)malloc((SQ_ns + 1) * sizeof(u32));
    }
    fprintf(stderr, "a5 sqsieve: N=%s, m <= %llu (x=m^2), m <= %llu (x=2m^2), c in [%llu,%llu], threads=%d\n", Nbuf,
            (unsigned long long)SQ_M1, (unsigned long long)SQ_M2, (unsigned long long)CMIN,
            (unsigned long long)CMAX, nth);
    double t0 = now_sec(), last = t0;
    for (int i = 0; i < nth; i++) pthread_create(&tid[i], NULL, sq_worker, &args[i]);
    for (;;) {
      if (atomic_load(&SQ_done) >= SQ_nchunks) break;
      usleep(200000);
      double tn = now_sec();
      if (tn - last >= 60) {
        last = tn;
        double fr = (double)atomic_load(&SQ_done) / (double)SQ_nchunks;
        fprintf(stderr, "  progress %.2f%% elapsed %.0fs eta %.0fs\n", 100 * fr, tn - t0,
                fr > 0 ? (tn - t0) * (1 - fr) / fr : 0.0);
      }
    }
    for (int i = 0; i < nth; i++) pthread_join(tid[i], NULL);
    double el = now_sec() - t0;
    u64 nums = 0;
    for (int i = 0; i < nth; i++) nums += ths[i].nums;
    if (nums != SQ_M1) die("sqsieve: count mismatch");
    snprintf(extra, sizeof extra, "N=%s M1=%llu M2=%llu", Nbuf, (unsigned long long)SQ_M1, (unsigned long long)SQ_M2);
    print_results(mode, ths, nth, el, extra);
    fprintf(stderr, "a5 sqsieve: done in %.1f s (%.3e m/s)\n", el, (double)nums / el);
    return 0;
  }

  if (!strcmp(mode, "sqdfs")) {
    u128 m1 = isqrt_u128(N), m2 = isqrt_u128(N / 2);
    if (m1 > ((u64)1 << 62)) die("sqdfs: sqrt(N) must be < 2^62");
    D_M1 = (u64)m1;
    D_M2 = (u64)m2;
    u64 lim = isqrt_u64(D_M1) + 4096;
    if (lim < CMAX + 4096) lim = CMAX + 4096;
    pr = sieve_primes(lim, &np);
    if ((u128)pr[np - 1] * pr[np - 1] <= D_M1) die("prime table too short");
    // m = 1 (x = 1, x = 2) is not part of the search tree
    if (D_M2 >= 1) check_res(&ths[0], 2, 3);
    th_t *tc = &ths[nth];
    tc->counting = 1;
    sq_top(tc, 1, -1, 0, 1);
    g_units_total = tc->pv;
    fprintf(stderr, "a5 sqdfs: N=%s M1=%llu M2=%llu c in [%llu,%llu] threads=%d units=%llu\n", Nbuf,
            (unsigned long long)D_M1, (unsigned long long)D_M2, (unsigned long long)CMIN, (unsigned long long)CMAX,
            nth, (unsigned long long)g_units_total);
    double t0 = now_sec();
    for (int i = 0; i < nth; i++) pthread_create(&tid[i], NULL, sqdfs_worker, &ths[i]);
    wait_units(t0);
    for (int i = 0; i < nth; i++) pthread_join(tid[i], NULL);
    double el = now_sec() - t0;
    snprintf(extra, sizeof extra, "N=%s M1=%llu M2=%llu", Nbuf, (unsigned long long)D_M1, (unsigned long long)D_M2);
    print_results(mode, ths, nth, el, extra);
    fprintf(stderr, "a5 sqdfs: done in %.1f s\n", el);
    return 0;
  }

  if (!strcmp(mode, "kdfs")) {
    if (K < 2) die("kdfs: --K must be >= 2");
    KN = N;
    KK = K;
    g_logK = log((double)K);
    if (plimit == 0) plimit = 20000000;
    pr = sieve_primes(plimit, &np);
    lfac = (double *)malloc(np * sizeof(double));
    lpr = (double *)malloc(np * sizeof(double));
    for (size_t i = 0; i < np; i++) {
      lfac[i] = -log1p(-1.0 / (double)pr[i]);
      lpr[i] = log((double)pr[i]);
    }
    k_root_i0 = KODD ? 1 : 0;
    {  // rigorous-enough report: max abundancy of x <= N (odd x if --odd)
      double lu = 0, lp = 0, lB = log((double)N);
      size_t i = k_root_i0;
      for (; i < np; i++) {
        if (lp + lpr[i] > lB + 1e-9) break;
        lp += lpr[i];
        lu += lfac[i];
      }
      fprintf(stderr, "a5 kdfs: %sx <= N have at most %zu distinct prime factors and sigma(x)/x < %.6f\n",
              KODD ? "odd " : "", i - k_root_i0, exp(lu));
      if (KODD && K == 3 && exp(lu) >= 5.0)
        fprintf(stderr, "WARNING: odd x <= N may have sigma(x)/x >= 5; K = 3 alone does not cover a(5)\n");
    }
    snprintf(extra, sizeof extra, "N=%s K=%llu%s", Nbuf, (unsigned long long)K, KODD ? " odd" : "");
    th_t *tc = &ths[nth];
    tc->counting = 1;
    k_top(tc, 1, 1, k_root_i0);
    g_units_total = tc->pv;
    fprintf(stderr, "a5 kdfs: %s c in [%llu,%llu] threads=%d units=%llu\n", extra, (unsigned long long)CMIN,
            (unsigned long long)CMAX, nth, (unsigned long long)g_units_total);
    double t0 = now_sec();
    for (int i = 0; i < nth; i++) pthread_create(&tid[i], NULL, kdfs_worker, &ths[i]);
    wait_units(t0);
    for (int i = 0; i < nth; i++) pthread_join(tid[i], NULL);
    double el = now_sec() - t0;
    print_results(mode, ths, nth, el, extra);
    fprintf(stderr, "a5 kdfs: done in %.1f s\n", el);
    return 0;
  }
  usage();
  return 0;
}
