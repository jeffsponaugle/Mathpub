// lpf.c -- exhaustive search for all x <= N with 1 <= sigma(x) mod x <= nmax,
// organised by the largest prime factor of x.
//
// Every x >= 2 is uniquely x = m * p^e with p = P(x) its largest prime factor
// and P(m) < p.  The search walks all such m depth-first (primes in increasing
// order, sigma(m) maintained incrementally) and at each m:
//
//  (a) e = 1, x = m*p.  With s = sigma(m), sigma(x) = s(p+1).  If sigma(x) = K x + n
//      (K = floor(sigma(x)/x)), then  p (K m - s) = s - n.  So for every K the prime p
//      is determined by n, and only a few K are possible (K m - s must be at most
//      (s-1)/p_min).  The three cases K m > s, K m = s, K m < s are all handled; the
//      middle one is the "family" case m | sigma(m), n = sigma(m), where every prime
//      p > max(P(m), n/m) gives a solution (n = 1, 12, 56, 360, 992, ...).
//  (b) e >= 2, x = m*p^e: enumerated directly (p <= sqrt(N/m)).
//
// Every candidate from (a) is re-verified by computing sigma(x) mod x exactly,
// and p is proven prime (deterministic Miller-Rabin for 64-bit).
//
// Output (stdout): "n count min_x hash flag" for n = 1..nmax, same format as
// bfsieve.  flag F marks a family n; without --stats the family members other
// than the least one are not counted.
//
// Parallelism: every thread replays the (small) top of the tree, m < T, and the
// work units met there (own leaf work of a top node, or a block of its child
// primes with full subtrees below) are claimed dynamically.  --part i/k splits
// the units between machines.

#include "common.h"

static u64 N, NMAX = 1000, T_TOP = 0, BLKQ = 1024;
static u32 *pr;
static size_t np;
static int g_stats = 0;
static u64 g_part_i = 0, g_part_k = 1;
static atomic_ullong g_unit;
static atomic_ullong g_units_done;
static u64 g_units_total = 0;
#define CLAIM 8
#define PCH 64

typedef struct {
  u64 *cnt, *minx, *hsh;
  unsigned char *fam;
  u64 nodes, direct, cand, ptests, found;
  u64 unit, pv, claim_lo, claim_hi;
  int counting;  // pre-pass: only count units
} th_t;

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

static inline void record(th_t *t, u64 x, u64 n) {
  t->found++;
  t->cnt[n]++;
  if (x < t->minx[n]) t->minx[n] = x;
  t->hsh[n] += mix64(x);
}

static void verify_or_die(u64 x, u128 sig, u64 n) {
  if (sig % x != n) {
    char b1[48];
    fprintf(stderr, "INTERNAL ERROR: x=%llu sigma=%s claimed n=%llu\n", (unsigned long long)x, u128_str(sig, b1),
            (unsigned long long)n);
    exit(3);
  }
}

static u64 next_prime_after(u64 y) {
  u64 p = y + 1;
  while (!is_prime_u64(p)) p++;
  return p;
}

// enumerate primes p in [a, b] (b <= N), calling back with each (stats mode only)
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
    for (u64 j = lo; j <= hi; j++)
      if (seg[j - lo]) cb(ctx, j);
    if (hi == b) break;
  }
  free(seg);
}

typedef struct { th_t *t; u64 m, n; } famctx_t;
static void fam_cb(void *c, u64 p) {
  famctx_t *f = (famctx_t *)c;
  record(f->t, f->m * p, f->n);
}

static void family(th_t *t, u64 m, u64 s, u64 P) {
  u64 n = s;  // m | s, every prime p > max(P, n/m) with m p <= N gives sigma(mp) = (s/m) mp + n
  u64 y = n / m;
  if (y < P) y = P;
  u64 p0 = next_prime_after(y);
  if ((u128)m * p0 > N) return;
  t->fam[n] = 1;
  verify_or_die(m * p0, (u128)s * (p0 + 1), n);
  if (g_stats) {
    famctx_t f = {t, m, n};
    enum_primes(p0, N / m, fam_cb, &f);
  } else {
    record(t, m * p0, n);
  }
}

static void leaf_solve(th_t *t, u64 m, u64 s, u64 P) {
  const u64 pmin = P + 1, pmax = N / m;
  if (pmin > pmax) return;
  // (i) K m > s:  p = (s - n) / D,  D = K m - s
  for (u64 K = s / m + 1;; K++) {
    u64 D = K * m - s;
    if ((u128)D * pmin >= s) break;  // n = s - D p <= s - D pmin <= 0
    u64 phi = (s - 1) / D;
    if (phi > pmax) phi = pmax;
    u64 plo = pmin;
    if (s > NMAX) {
      u64 a = (s - NMAX + D - 1) / D;
      if (a > plo) plo = a;
    }
    for (u64 p = plo; p <= phi; p++) {
      u64 n = s - D * p;
      t->cand++;
      if ((u128)m * p <= n) continue;  // need n < x
      t->ptests++;
      if (!is_prime_u64(p)) continue;
      u64 x = m * p;
      verify_or_die(x, (u128)s * (p + 1), n);
      record(t, x, n);
    }
  }
  // (ii) K m = s: family
  if (s % m == 0 && s <= NMAX) family(t, m, s, P);
  // (iii) K m < s:  p = (n - s) / D',  D' = s - K m
  if (s < NMAX) {
    for (u64 K = 1; K * m < s; K++) {
      u64 Dp = s - K * m;
      u64 phi = (NMAX - s) / Dp;
      if (phi > pmax) phi = pmax;
      for (u64 p = pmin; p <= phi; p++) {
        u64 n = s + Dp * p;
        t->cand++;
        if ((u128)m * p <= n) continue;
        t->ptests++;
        if (!is_prime_u64(p)) continue;
        u64 x = m * p;
        verify_or_die(x, (u128)s * (p + 1), n);
        record(t, x, n);
      }
    }
  }
}

static void dfs(th_t *t, u64 m, u64 s, size_t pidx);

// child prime pr[j] of node m: direct checks of x = m q^e (e >= 2) and child nodes m q^e
static inline void child_prime(th_t *t, u64 m, u64 s, size_t j, int top_mode) {
  const u64 q = pr[j], qn = pr[j + 1];
  u64 qe = q, sq = 1 + q;
  for (int e = 1;; e++) {
    u64 m2 = m * qe, s2 = s * sq;
    if (e >= 2) {
      t->direct++;
      u64 r = s2 % m2;
      if (r >= 1 && r <= NMAX) record(t, m2, r);
    }
    if ((u128)m2 * qn <= N) {
      if (!top_mode || m2 >= T_TOP) dfs(t, m2, s2, j);
    }
    if ((u128)m2 * q > N) break;
    qe *= q;
    sq = sq * q + 1;
  }
}

static void dfs(th_t *t, u64 m, u64 s, size_t pidx) {
  t->nodes++;
  leaf_solve(t, m, s, pr[pidx]);
  for (size_t j = pidx + 1;; j++) {
    u64 q = pr[j];
    if ((u128)m * q * q > N) break;
    child_prime(t, m, s, j, 0);
  }
}

// top of the tree (m < T_TOP), replayed by every thread
static void top(th_t *t, u64 m, u64 s, i64 pidx) {
  u64 P = pidx < 0 ? 1 : pr[pidx];
  if (mine(t)) {
    t->nodes++;
    leaf_solve(t, m, s, P);
  }
  size_t j0 = (size_t)(pidx + 1);
  for (size_t j = j0; j < np; j += BLKQ) {
    u64 q = pr[j];
    if ((u128)m * q * q > N) break;
    if (mine(t)) {
      for (size_t jj = j; jj < j + BLKQ && jj < np; jj++) {
        u64 qq = pr[jj];
        if ((u128)m * qq * qq > N) break;
        child_prime(t, m, s, jj, 1);
      }
    }
  }
  for (size_t jj = j0; jj + 1 < np; jj++) {
    u64 q = pr[jj];
    if ((u128)m * q >= T_TOP) break;
    if ((u128)m * q * pr[jj + 1] > N) break;  // m q is not a node, nor is anything larger
    u64 qe = q, sq = 1 + q;
    for (;;) {
      u64 m2 = m * qe;
      if (m2 >= T_TOP) break;
      if ((u128)m2 * pr[jj + 1] > N) break;
      top(t, m2, s * sq, (i64)jj);
      if ((u128)m2 * q >= T_TOP) break;
      qe *= q;
      sq = sq * q + 1;
    }
  }
}

static void *worker(void *arg) {
  th_t *t = (th_t *)arg;
  top(t, 1, 1, -1);
  return NULL;
}

static void usage(void) {
  fprintf(stderr,
          "usage: lpf --N X [--nmax n] [--threads t] [--top T] [--blk B] [--stats] [--part i/k]\n"
          "  finds every x <= N with 1 <= sigma(x) mod x <= nmax\n");
  exit(1);
}

int main(int argc, char **argv) {
  int nth = default_threads();
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--N") && i + 1 < argc) N = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--nmax") && i + 1 < argc) NMAX = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--top") && i + 1 < argc) T_TOP = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--blk") && i + 1 < argc) BLKQ = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--stats")) g_stats = 1;
    else if (!strcmp(argv[i], "--part") && i + 1 < argc) {
      if (sscanf(argv[++i], "%llu/%llu", (unsigned long long *)&g_part_i, (unsigned long long *)&g_part_k) != 2 ||
          g_part_k == 0 || g_part_i >= g_part_k)
        usage();
    } else usage();
  }
  if (N < 4) usage();
  if (N > ((u64)1 << 60)) die("N must be <= 2^60");
  if (NMAX < 1 || NMAX > 10000000) die("nmax out of range");
  if (T_TOP == 0) T_TOP = 100000;
  if (BLKQ < 1) BLKQ = 1;

  u64 R = isqrt_u64(N) + 4096;
  pr = sieve_primes(R, &np);
  if ((u64)pr[np - 1] * pr[np - 1] <= N) die("prime table too short");

  th_t *ths = (th_t *)calloc((size_t)nth + 1, sizeof(th_t));
  for (int i = 0; i <= nth; i++) {
    th_t *t = &ths[i];
    t->cnt = (u64 *)calloc(NMAX + 1, sizeof(u64));
    t->hsh = (u64 *)calloc(NMAX + 1, sizeof(u64));
    t->minx = (u64 *)malloc((NMAX + 1) * sizeof(u64));
    t->fam = (unsigned char *)calloc(NMAX + 1, 1);
    for (u64 n = 0; n <= NMAX; n++) t->minx[n] = U64MAX;
  }
  // pre-pass: count units (cheap)
  {
    th_t *t = &ths[nth];
    t->counting = 1;
    top(t, 1, 1, -1);
    g_units_total = t->pv;
  }
  fprintf(stderr, "lpf: N=%llu nmax=%llu threads=%d top=%llu blk=%llu units=%llu part=%llu/%llu%s\n",
          (unsigned long long)N, (unsigned long long)NMAX, nth, (unsigned long long)T_TOP, (unsigned long long)BLKQ,
          (unsigned long long)g_units_total, (unsigned long long)g_part_i, (unsigned long long)g_part_k,
          g_stats ? " stats" : "");
  double t0 = now_sec();
  pthread_t *tid = (pthread_t *)malloc((size_t)nth * sizeof(pthread_t));
  for (int i = 0; i < nth; i++) pthread_create(&tid[i], NULL, worker, &ths[i]);
  double last = t0;
  for (;;) {
    u64 d = atomic_load(&g_units_done);
    if (d >= g_units_total) break;
    usleep(100000);
    double tn = now_sec();
    if (tn - last >= 30.0) {
      last = tn;
      fprintf(stderr, "  units %llu/%llu  elapsed %.0fs\n", (unsigned long long)atomic_load(&g_units_done),
              (unsigned long long)g_units_total, tn - t0);
    }
  }
  for (int i = 0; i < nth; i++) pthread_join(tid[i], NULL);
  double el = now_sec() - t0;

  u64 *cnt = (u64 *)calloc(NMAX + 1, sizeof(u64));
  u64 *hsh = (u64 *)calloc(NMAX + 1, sizeof(u64));
  u64 *minx = (u64 *)malloc((NMAX + 1) * sizeof(u64));
  unsigned char *fam = (unsigned char *)calloc(NMAX + 1, 1);
  u64 nodes = 0, direct = 0, cand = 0, ptests = 0, found = 0;
  for (u64 n = 0; n <= NMAX; n++) minx[n] = U64MAX;
  for (int i = 0; i < nth; i++) {
    th_t *t = &ths[i];
    nodes += t->nodes; direct += t->direct; cand += t->cand; ptests += t->ptests; found += t->found;
    for (u64 n = 0; n <= NMAX; n++) {
      cnt[n] += t->cnt[n];
      hsh[n] += t->hsh[n];
      if (t->minx[n] < minx[n]) minx[n] = t->minx[n];
      fam[n] |= t->fam[n];
    }
  }
  printf("# lpf N=%llu nmax=%llu threads=%d seconds=%.1f nodes=%llu direct=%llu cand=%llu ptests=%llu found=%llu "
         "part=%llu/%llu%s\n",
         (unsigned long long)N, (unsigned long long)NMAX, nth, el, (unsigned long long)nodes,
         (unsigned long long)direct, (unsigned long long)cand, (unsigned long long)ptests, (unsigned long long)found,
         (unsigned long long)g_part_i, (unsigned long long)g_part_k, g_stats ? " stats" : "");
  printf("# n count min_x hash flag\n");
  for (u64 n = 1; n <= NMAX; n++)
    printf("%llu %llu %llu %016llx %s\n", (unsigned long long)n, (unsigned long long)cnt[n],
           (unsigned long long)(minx[n] == U64MAX ? 0 : minx[n]), (unsigned long long)hsh[n], fam[n] ? "F" : "-");
  fprintf(stderr, "lpf: done in %.1f s, %llu nodes (%.3e/s)\n", el, (unsigned long long)nodes, (double)nodes / el);
  return 0;
}
