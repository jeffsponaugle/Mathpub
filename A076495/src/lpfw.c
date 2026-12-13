// lpfw.c -- 128-bit version of lpf.c for N beyond 2^60 (used for a(1510) etc.).
//
// Same exhaustive search as lpf.c (see there): every x = m * p^e, p = P(x) > P(m);
// e = 1 is solved for p (p (K m - s) = s - n), e >= 2 is checked directly.
// Differences:
//  * m, sigma(m), x are unsigned __int128.  Each node also carries double copies of
//    m and sigma(m) so that K0 = floor(s/m) comes from one double division; it is
//    confirmed exactly with 128-bit products, so no 128-bit division is needed on
//    the common path.
//  * The prime table stops at min(sqrt(N), 2^32).  A child prime q > 2^32 of a node
//    m (so m < N/2^64, sigma(m) < 2^20 for N < 1e25) gives no solution with
//    n <= nmax < 2^31:  for x = m q^e (e >= 2), |sigma(x) - K x| >= q^2 - sigma(m)(q+1)
//    unless K m = sigma(m), and then sigma(x) - K x = sigma(m)(q+1) > nmax; for the
//    node m q, a solution m q p (p > q) needs 1 <= K m q - sigma(m)(q+1) < sigma(mq)/q,
//    i.e. q <= 2 sigma(m) + 1; nodes with two primes > 2^32 exceed N.  (Checked at
//    run time: the program stops if N >= 1e25 or nmax >= 2^31.)
//  * --prune2: skip every branch that cannot reach sigma(x)/x >= 2, using
//    sigma(r)/r < exp(T/(q-1)) for r <= B with all primes >= q, T = floor(log_q B).
//    Valid for K = floor(sigma(x)/x) >= 2.  Solutions with K = 1 (sigma(x) = x + n)
//    have x <= (n-1)^2 <= nmax^2, so a complete run to nmax^2 must accompany it.

#include "common.h"

typedef u128 num;

static num N;
static double Nd;
static u64 NMAX = 1000, T_TOP = 100000, BLKQ = 1024;
static u32 *pr;
static size_t np;
static int g_prune2 = 0, g_band = 0;
static double g_logN;
#define NSMALLP 200000
static double *lfac_s, *lpr_s;  // log(p/(p-1)), log p for the first NSMALLP primes
static u64 g_part_i = 0, g_part_k = 1;
static atomic_ullong g_unit, g_units_done;
static u64 g_units_total;
#define CLAIM 8
#define PCH 64
#define LN2 0.69314718055994530942
#define MARGIN 1e-6

typedef struct {
  u64 *cnt, *hsh;
  num *minx;
  unsigned char *fam;
  u64 nodes, direct, cand, ptests, found, pruned;
  u64 unit, pv, claim_lo, claim_hi;
  int counting;
} th_t;

static inline u64 hash_x(num x) {
  u64 lo = (u64)x, hi = (u64)(x >> 64);
  return hi ? mix64(lo ^ mix64(hi)) : mix64(lo);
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

static inline void record_k(th_t *t, num x, u64 n, num K) {
  if (g_prune2 && K < 2) return;  // with --prune2 only K >= 2 solutions are complete
  t->found++;
  t->cnt[n]++;
  if (x < t->minx[n]) t->minx[n] = x;
  t->hsh[n] += hash_x(x);
}

static void verify_or_die(num x, num sig, u64 n) {
  if (sig % x != n) {
    char b1[48], b2[48];
    fprintf(stderr, "INTERNAL ERROR: x=%s sigma=%s n=%llu\n", u128_str(x, b1), u128_str(sig, b2),
            (unsigned long long)n);
    exit(3);
  }
}

// floor(s/m) using the double estimate, corrected exactly
static inline num quot_small(num s, num m, double sd, double md) {
  num K = (num)(u64)(sd / md);
  while (K * m > s) K--;
  while ((K + 1) * m <= s) K++;
  return K;
}

// largest T with m q^T <= N  (products only; m q^T <= N q < 2^128)
static inline int floor_log_m(num m, u64 q) {
  int T = 0;
  num v = m * q;
  while (v <= N) { T++; v *= q; }
  return T;
}

static void leaf_solve(th_t *t, num m, num s, double md, double sd, u64 P) {
  const num pmin = (num)P + 1;
  if (pmin * m > N) return;
  const num K0 = quot_small(s, m, sd, md);
  // (i) K m > s: p = (s - n)/D.  Fast rejection: D0 * pmin >= s.
  num D = (K0 + 1) * m - s;
  if (D * pmin < s) {
    const num pmax = N / m;
    for (;; D += m) {
      if (D * pmin >= s) break;
      num phi = (s - 1) / D;
      if (phi > pmax) phi = pmax;
      num plo = pmin;
      if (s > NMAX) {
        num a = (s - NMAX + D - 1) / D;
        if (a > plo) plo = a;
      }
      for (num p = plo; p <= phi; p++) {
        u64 n = (u64)(s - D * p);
        t->cand++;
        if (m * p <= n) continue;
        t->ptests++;
        if (!is_prime_u128(p)) continue;
        num x = m * p;
        verify_or_die(x, s * (p + 1), n);
        record_k(t, x, n, (D + s) / m);
      }
    }
  }
  // (ii) K m = s (family)
  if (K0 * m == s && s <= NMAX) {
    u64 n = (u64)s;
    u64 y = (u64)(s / m);
    if (y < P) y = P;
    u64 p0 = y + 1;
    while (!is_prime_u64(p0)) p0++;
    if ((num)p0 * m <= N) {
      t->fam[n] = 1;
      verify_or_die(m * p0, s * (p0 + 1), n);
      record_k(t, m * p0, n, K0);
    }
  }
  // (iii) K m < s
  if (s < NMAX) {
    const num pmax = N / m;
    for (num K = 1; K * m < s; K++) {
      num Dp = s - K * m;
      num phi = (NMAX - s) / Dp;
      if (phi > pmax) phi = pmax;
      for (num p = pmin; p <= phi; p++) {
        u64 n = (u64)(s + Dp * p);
        t->cand++;
        if (m * p <= n) continue;
        t->ptests++;
        if (!is_prime_u128(p)) continue;
        num x = m * p;
        verify_or_die(x, s * (p + 1), n);
        record_k(t, x, n, K);
      }
    }
  }
}

// r = sig mod x for sig/x small
static inline __attribute__((unused)) num mod_smallq(num sig, num x) {
  u64 K = (u64)((double)sig / (double)x);
  num Kx = (num)K * x;
  while (Kx > sig) Kx -= x;
  num r = sig - Kx;
  while (r >= x) r -= x;
  return r;
}

// Pruning target for a node (m, s = sigma(m)).  A solution x = m r (r > 1, primes of r
// above P(m)) has K + 1/x <= sigma(x)/x <= K + nmax/x < K + nmax/m with K >= 2, and
// sigma(x)/x > s/m.  With K0 = floor(s/m):
//   K0 <= 1: x needs sigma(x)/x >= 2                      -> target 2
//   K0 >= 2 and s - K0 m >= nmax (above the K0 band): x needs sigma(x)/x >= K0 + 1
//                                                         -> target K0 + 1 (only with --band)
//   otherwise no pruning.
// Returns log(target / (s/m)), or -1 if the node cannot be pruned.
static inline double node_L(num m, num s, double md, double sd) {
  double a = sd / md;
  if (a < 2.0) return log(2.0 / a);  // here K0 <= 1 (a is accurate to ~1e-15)
  if (!g_band) return -1.0;
  num K0 = quot_small(s, m, sd, md);
  if (K0 < 2) return log(2.0 / a);
  if (s - K0 * m < (num)NMAX) return -1.0;
  return log((double)(K0 + 1) / a);
}

// Upper bound for log(sigma(r)/r) over r <= N/m with all prime factors >= pr[j]:
// exact running product of p/(p-1) over consecutive primes while they fit (small
// primes), else T * log(q/(q-1)) <= T/(q-1) with T = max{t : m q^t <= N}.
static inline double logU_from(num m, double md, size_t j) {
  if (j + 100 < NSMALLP) {
    double lB = g_logN - log(md) + 1e-9, lp = 0, lu = 0;
    for (size_t i = j;; i++) {
      lp += lpr_s[i];
      if (lp > lB) return lu;
      lu += lfac_s[i];
    }
  }
  u64 q = pr[j];
  int T = floor_log_m(m, q);
  return (double)T / (double)(q - 1);
}

static void dfs(th_t *t, num m, num s, double md, double sd, size_t pidx);

// child prime pr[j] of m: returns 0 if this and all larger child primes are hopeless (prune2)
static inline int child_prime(th_t *t, num m, num s, double md, double sd, double L, size_t j, int top_mode) {
  const u64 q = pr[j];
  if ((num)q * q * m > N) return 0;
  if (g_prune2 && L > 0) {  // the subtrees of q and of all larger primes reach sigma(x)/x < target
    if (logU_from(m, md, j) < L - MARGIN) { t->pruned++; return 0; }
  }
  const u64 qn = (j + 1 < np) ? pr[j + 1] : 0;
  num qe = q, sq = (num)1 + q;
  double qed = (double)q, sqd = 1.0 + (double)q;
  for (int e = 1;; e++) {
    num m2 = m * qe, s2 = s * sq;
    if (e >= 2) {
      t->direct++;
      num K = (num)(u64)((sd * sqd) / (md * qed));
      num Kx = K * m2;
      while (Kx > s2) { Kx -= m2; K--; }
      num r = s2 - Kx;
      while (r >= m2) { r -= m2; K++; }
      if (r >= 1 && r <= NMAX) {
        verify_or_die(m2, s2, (u64)r);
        record_k(t, m2, (u64)r, K);
      }
    }
    if (qn && m2 * qn <= N) {
      if (!top_mode || m2 >= T_TOP) dfs(t, m2, s2, md * qed, sd * sqd, j);
    }
    if (m2 * q > N) break;
    qe *= q;
    sq = sq * q + 1;
    qed *= (double)q;
    sqd = sqd * (double)q + 1.0;
  }
  return 1;
}

static void dfs(th_t *t, num m, num s, double md, double sd, size_t pidx) {
  double L = g_prune2 ? node_L(m, s, md, sd) : -1.0;
  if (g_prune2 && L > 0 && pidx + 1 < np) {  // the whole node: x = m * r, primes of r > P(m)
    if (logU_from(m, md, pidx + 1) < L - MARGIN) { t->pruned++; return; }
  }
  t->nodes++;
  leaf_solve(t, m, s, md, sd, pr[pidx]);
  for (size_t j = pidx + 1; j < np; j++)
    if (!child_prime(t, m, s, md, sd, L, j, 0)) break;
}

static void top(th_t *t, num m, num s, double md, double sd, i64 pidx) {
  u64 P = pidx < 0 ? 1 : pr[pidx];
  double L = g_prune2 ? node_L(m, s, md, sd) : -1.0;
  if (g_prune2 && L > 0) {
    if (logU_from(m, md, (size_t)(pidx + 1)) < L - MARGIN) return;
  }
  if (mine(t)) {
    t->nodes++;
    leaf_solve(t, m, s, md, sd, P);
  }
  size_t j0 = (size_t)(pidx + 1);
  for (size_t j = j0; j < np; j += BLKQ) {
    u64 q = pr[j];
    if ((num)q * q * m > N) break;
    if (g_prune2 && L > 0) {
      if (logU_from(m, md, j) < L - MARGIN) break;
    }
    if (mine(t)) {
      for (size_t jj = j; jj < j + BLKQ && jj < np; jj++)
        if (!child_prime(t, m, s, md, sd, L, jj, 1)) break;
    }
  }
  for (size_t jj = j0; jj + 1 < np; jj++) {
    u64 q = pr[jj];
    if (m * q >= T_TOP) break;
    if (m * q * pr[jj + 1] > N) break;
    num qe = q, sq = (num)1 + q;
    double qed = (double)q, sqd = 1.0 + (double)q;
    for (;;) {
      num m2 = m * qe;
      if (m2 >= T_TOP) break;
      if (m2 * pr[jj + 1] > N) break;
      top(t, m2, s * sq, md * qed, sd * sqd, (i64)jj);
      if (m2 * q >= T_TOP) break;
      qe *= q;
      sq = sq * q + 1;
      qed *= (double)q;
      sqd = sqd * (double)q + 1.0;
    }
  }
}

static void *worker(void *arg) {
  th_t *t = (th_t *)arg;
  top(t, 1, 1, 1.0, 1.0, -1);
  return NULL;
}

static void usage(void) {
  fprintf(stderr,
          "usage: lpfw --N X [--nmax n] [--threads t] [--prune2 | --band] [--top T] [--blk B] [--part i/k]\n"
          "  every x <= N with 1 <= sigma(x) mod x <= nmax (with --prune2: those with\n"
          "  floor(sigma(x)/x) >= 2; K = 1 solutions are all <= nmax^2)\n");
  exit(1);
}

int main(int argc, char **argv) {
  int nth = default_threads();
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--N") && i + 1 < argc) N = parse_u128(argv[++i]);
    else if (!strcmp(argv[i], "--nmax") && i + 1 < argc) NMAX = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--top") && i + 1 < argc) T_TOP = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--blk") && i + 1 < argc) BLKQ = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--prune2")) g_prune2 = 1;
    else if (!strcmp(argv[i], "--band")) g_prune2 = g_band = 1;
    else if (!strcmp(argv[i], "--part") && i + 1 < argc) {
      if (sscanf(argv[++i], "%llu/%llu", (unsigned long long *)&g_part_i, (unsigned long long *)&g_part_k) != 2 ||
          g_part_k == 0 || g_part_i >= g_part_k)
        usage();
    } else usage();
  }
  if (N < 100) usage();
  if (N >= parse_u128("1e25")) die("N must be < 1e25 (see the prime-table argument)");
  if (NMAX < 1 || NMAX >= ((u64)1 << 31)) die("nmax out of range");
  Nd = (double)N;
  u128 r = isqrt_u128(N) + 4096;
  u64 lim = r >= (u128)0xFFFFFFFFull ? 0xFFFFFFFFull - 1 : (u64)r;
  double ts = now_sec();
  pr = sieve_primes(lim, &np);
  g_logN = log((double)N);
  {
    size_t ns = np < NSMALLP ? np : NSMALLP;
    lfac_s = (double *)calloc(NSMALLP, sizeof(double));
    lpr_s = (double *)calloc(NSMALLP, sizeof(double));
    for (size_t i = 0; i < ns; i++) {
      lfac_s[i] = -log1p(-1.0 / (double)pr[i]);
      lpr_s[i] = log((double)pr[i]);
    }
    for (size_t i = ns; i < NSMALLP; i++) lpr_s[i] = 1e300;  // beyond the table: ends the product loop
  }
  fprintf(stderr, "lpfw: %zu primes up to %llu (%.1f s)\n", np, (unsigned long long)pr[np - 1], now_sec() - ts);

  th_t *ths = (th_t *)calloc((size_t)nth + 1, sizeof(th_t));
  for (int i = 0; i <= nth; i++) {
    th_t *t = &ths[i];
    t->cnt = (u64 *)calloc(NMAX + 1, sizeof(u64));
    t->hsh = (u64 *)calloc(NMAX + 1, sizeof(u64));
    t->minx = (num *)malloc((NMAX + 1) * sizeof(num));
    t->fam = (unsigned char *)calloc(NMAX + 1, 1);
    for (u64 n = 0; n <= NMAX; n++) t->minx[n] = ~(num)0;
  }
  {
    th_t *t = &ths[nth];
    t->counting = 1;
    top(t, 1, 1, 1.0, 1.0, -1);
    g_units_total = t->pv;
  }
  char Nb[48];
  fprintf(stderr, "lpfw: N=%s nmax=%llu threads=%d units=%llu part=%llu/%llu%s\n", u128_str(N, Nb),
          (unsigned long long)NMAX, nth, (unsigned long long)g_units_total, (unsigned long long)g_part_i,
          (unsigned long long)g_part_k, (g_band ? " band" : (g_prune2 ? " prune2" : "")));
  double t0 = now_sec(), last = t0;
  pthread_t *tid = (pthread_t *)malloc((size_t)nth * sizeof(pthread_t));
  for (int i = 0; i < nth; i++) pthread_create(&tid[i], NULL, worker, &ths[i]);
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
  for (int i = 0; i < nth; i++) pthread_join(tid[i], NULL);
  double el = now_sec() - t0;

  u64 *cnt = (u64 *)calloc(NMAX + 1, sizeof(u64)), *hsh = (u64 *)calloc(NMAX + 1, sizeof(u64));
  num *minx = (num *)malloc((NMAX + 1) * sizeof(num));
  unsigned char *fam = (unsigned char *)calloc(NMAX + 1, 1);
  u64 nodes = 0, direct = 0, cand = 0, ptests = 0, found = 0, pruned = 0;
  for (u64 n = 0; n <= NMAX; n++) minx[n] = ~(num)0;
  for (int i = 0; i < nth; i++) {
    th_t *t = &ths[i];
    nodes += t->nodes; direct += t->direct; cand += t->cand; ptests += t->ptests; found += t->found;
    pruned += t->pruned;
    for (u64 n = 0; n <= NMAX; n++) {
      cnt[n] += t->cnt[n];
      hsh[n] += t->hsh[n];
      if (t->minx[n] < minx[n]) minx[n] = t->minx[n];
      fam[n] |= t->fam[n];
    }
  }
  printf("# lpfw N=%s nmax=%llu threads=%d seconds=%.1f nodes=%llu pruned=%llu direct=%llu cand=%llu ptests=%llu "
         "found=%llu part=%llu/%llu%s\n",
         Nb, (unsigned long long)NMAX, nth, el, (unsigned long long)nodes, (unsigned long long)pruned,
         (unsigned long long)direct, (unsigned long long)cand, (unsigned long long)ptests, (unsigned long long)found,
         (unsigned long long)g_part_i, (unsigned long long)g_part_k, (g_band ? " band" : (g_prune2 ? " prune2" : "")));
  printf("# n count min_x hash flag\n");
  char b[48];
  for (u64 n = 1; n <= NMAX; n++)
    printf("%llu %llu %s %016llx %s\n", (unsigned long long)n, (unsigned long long)cnt[n],
           u128_str(minx[n] == ~(num)0 ? 0 : minx[n], b), (unsigned long long)hsh[n], fam[n] ? "F" : "-");
  fprintf(stderr, "lpfw: done in %.1f s, %llu nodes (%.3e/s), pruned %llu\n", el, (unsigned long long)nodes,
          (double)nodes / el, (unsigned long long)pruned);
  return 0;
}
