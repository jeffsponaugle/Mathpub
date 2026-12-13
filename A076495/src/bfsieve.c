// bfsieve.c -- brute-force check of sigma(x) mod x for every x in [lo, hi].
//
// A segmented sieve computes sigma(x) exactly for every x in the range (all
// primes up to sqrt(hi) are sieved, the cofactor left over is 1 or a prime),
// and every x with 1 <= sigma(x) mod x <= nmax is recorded.  This is the
// "reference" method: no theory beyond sigma being multiplicative.
//
// Output (stdout): one line per n in [0, nmax]:  n count min_x hash
//   count = number of x in [lo, hi] with sigma(x) mod x = n,
//   min_x = least such x (0 if none),
//   hash  = sum of mix64(x) over those x, mod 2^64 (order independent).
// Partial runs over disjoint ranges merge by adding counts and hashes and
// taking the minimum of min_x (scripts/merge_stats.py).
//
// Large primes go through a bucket sieve so that the per-segment state
// (sp = sieved part of x, sig = sigma of that part) stays in L2.

#include "common.h"

#define SEG_LOG 15
#define SEG ((u64)1 << SEG_LOG)
#define BLK 1022

typedef struct { u32 p; u32 off; u64 inv; } hit_t;
typedef struct blk { struct blk *next; u32 n, pad; hit_t e[BLK]; } blk_t;

typedef struct {
  blk_t **ring;
  u32 R;
  blk_t *freel;
  u64 *sp, *sig;
  u32 *soff;
  u64 *cnt, *minx, *hsh;
  u64 nums;
  u64 *lx; u32 *ln; size_t lcount, lcap;
  u64 selftest_checked;
} th_t;

static u64 g_lo, g_hi, g_nmax = 1000, g_listmax = 0;
static u64 g_chunk;
static u32 *g_pr; static size_t g_np, g_ns;  // primes; g_ns = index of first prime > SEG
static u64 *g_inv;
static atomic_ullong g_next_chunk;
static atomic_ullong g_done_chunks;
static u64 g_nchunks;
static int g_selftest = 0;
static u64 g_filter_k = 0;  // record only x with floor(sigma(x)/x) == K
static int g_filter_odd = 0, g_filter_sq = 0;
static u64 g_filter_kmin = 0;  // record only x with floor(sigma(x)/x) >= kmin  // only odd x / only x = m^2 or 2 m^2
static int g_nth = 0;

static blk_t *blk_alloc(th_t *t) {
  blk_t *b = t->freel;
  if (b) { t->freel = b->next; return b; }
  b = (blk_t *)malloc(sizeof(blk_t));
  if (!b) die("out of memory (blocks)");
  return b;
}

static inline void push_hit(th_t *t, u32 r, u32 p, u32 off, u64 inv) {
  blk_t *b = t->ring[r];
  if (!b || b->n == BLK) {
    blk_t *nb = blk_alloc(t);
    nb->next = b;
    nb->n = 0;
    t->ring[r] = nb;
    b = nb;
  }
  hit_t *h = &b->e[b->n++];
  h->p = p; h->off = off; h->inv = inv;
}

// x = L + i is divisible by p; fold the full power of p into sp[i], sig[i].
static inline void apply_prime(u64 *sp, u64 *sig, u32 i, u64 x, u64 p, u64 inv) {
  u64 q = x * inv;  // x / p, exact
  u64 t = q * inv;
  if (umulh(t, p) != 0) {  // p does not divide q: exponent 1 (the common case)
    sp[i] *= p;
    sig[i] *= p + 1;
    return;
  }
  u64 pe = p * p, sg = 1 + p + p * p;
  q = t;
  for (;;) {
    t = q * inv;
    if (umulh(t, p) != 0) break;
    q = t;
    pe *= p;
    sg = sg * p + 1;
  }
  sp[i] *= pe;
  sig[i] *= sg;
}

static void record(th_t *t, u64 x, u64 r) {
  t->cnt[r]++;
  if (x < t->minx[r]) t->minx[r] = x;
  t->hsh[r] += mix64(x);
  if (r <= g_listmax && r >= 1) {
    if (t->lcount == t->lcap) {
      t->lcap = t->lcap ? 2 * t->lcap : 4096;
      t->lx = (u64 *)realloc(t->lx, t->lcap * sizeof(u64));
      t->ln = (u32 *)realloc(t->ln, t->lcap * sizeof(u32));
      if (!t->lx || !t->ln) die("out of memory (list)");
    }
    t->lx[t->lcount] = x;
    t->ln[t->lcount] = (u32)r;
    t->lcount++;
  }
}

static void do_chunk(th_t *t, u64 C0, u64 C1) {  // x in [C0, C1)
  const u64 total = C1 - C0;
  const u64 rt = isqrt_u64(C1 - 1);
  u64 *sp = t->sp, *sig = t->sig;
  // small odd primes (<= SEG): first multiple offsets
  for (size_t k = 1; k < g_ns; k++) {
    u64 p = g_pr[k];
    u64 r = C0 % p;
    t->soff[k] = (u32)(r ? p - r : 0);
  }
  // large primes (SEG < p <= sqrt(C1-1)): bucket by segment
  for (size_t k = g_ns; k < g_np; k++) {
    u64 p = g_pr[k];
    if (p > rt) break;
    u64 r = C0 % p;
    u64 first = r ? p - r : 0;
    if (first < total) push_hit(t, (u32)((first >> SEG_LOG) % t->R), (u32)p, (u32)(first & (SEG - 1)), g_inv[k]);
  }
  const u64 nseg = (total + SEG - 1) >> SEG_LOG;
  for (u64 s = 0; s < nseg; s++) {
    const u64 L = C0 + (s << SEG_LOG);
    const u32 len = (u32)((C1 - L) < SEG ? (C1 - L) : SEG);
    // factor 2
    for (u32 i = 0; i < len; i++) {
      u64 x = L + i;
      int e = __builtin_ctzll(x);
      sp[i] = (u64)1 << e;
      sig[i] = ((u64)2 << e) - 1;
    }
    // small odd primes
    for (size_t k = 1; k < g_ns; k++) {
      u64 p = g_pr[k], inv = g_inv[k];
      u32 i = t->soff[k];
      for (; i < len; i += (u32)p) apply_prime(sp, sig, i, L + i, p, inv);
      t->soff[k] = i - len;
    }
    // large primes from this segment's bucket
    {
      u32 slot = (u32)(s % t->R);
      blk_t *b = t->ring[slot];
      t->ring[slot] = NULL;
      while (b) {
        for (u32 j = 0; j < b->n; j++) {
          hit_t h = b->e[j];
          apply_prime(sp, sig, h.off, L + h.off, h.p, h.inv);
          u64 nxt = (s << SEG_LOG) + h.off + h.p;
          if (nxt < total) push_hit(t, (u32)((nxt >> SEG_LOG) % t->R), h.p, (u32)(nxt & (SEG - 1)), h.inv);
        }
        blk_t *nx = b->next;
        b->next = t->freel;
        t->freel = b;
        b = nx;
      }
    }
    // finish: cofactor is 1 or a prime > sqrt(C1-1)
    for (u32 i = 0; i < len; i++) {
      u64 x = L + i;
      u64 sg = sig[i];
      u64 c = (u64)((double)x / (double)sp[i]);  // exact: x < 2^53 and sp | x
      if (c > 1) sg *= c + 1;
      if (g_selftest) {
        u128 ref = sigma_trial(x);
        if (ref != (u128)sg || sp[i] * c != x) {
          fprintf(stderr, "SELFTEST MISMATCH at x=%llu: sieve sigma=%llu (sp=%llu c=%llu)\n",
                  (unsigned long long)x, (unsigned long long)sg, (unsigned long long)sp[i], (unsigned long long)c);
          exit(3);
        }
        t->selftest_checked++;
      }
      u64 K = (u64)((double)sg / (double)x);
      i64 d = (i64)(sg - K * x);
      if (d < 0) { d += (i64)x; K--; }
      else if ((u64)d >= x) { d -= (i64)x; K++; }
      if ((u64)d <= g_nmax) {
        if (g_filter_k && K != g_filter_k) continue;
        if (K < g_filter_kmin) continue;
        if (g_filter_odd && !(x & 1)) continue;
        if (g_filter_sq) {  // keep only x = m^2 or x = 2 m^2
          u64 r = isqrt_u64(x);
          int ok = (r * r == x);
          if (!ok && !(x & 1)) {
            u64 h = x / 2, r2 = isqrt_u64(h);
            ok = (r2 * r2 == h);
          }
          if (!ok) continue;
        }
        // recheck the residue exactly before recording
        if ((u64)d != sg % x) { fprintf(stderr, "residue error at %llu\n", (unsigned long long)x); exit(3); }
        record(t, x, (u64)d);
      }
    }
    t->nums += len;
  }
}

static void *worker(void *arg) {
  th_t *t = (th_t *)arg;
  for (;;) {
    u64 c = atomic_fetch_add(&g_next_chunk, 1);
    if (c >= g_nchunks) break;
    u64 C0 = g_lo + c * g_chunk;
    u64 C1 = C0 + g_chunk;
    if (C1 > g_hi + 1 || C1 < C0) C1 = g_hi + 1;
    do_chunk(t, C0, C1);
    atomic_fetch_add(&g_done_chunks, 1);
  }
  return NULL;
}

static int cmp_pair(const void *a, const void *b) {
  const u64 *x = (const u64 *)a, *y = (const u64 *)b;
  if (x[1] != y[1]) return x[1] < y[1] ? -1 : 1;
  return x[0] < y[0] ? -1 : (x[0] > y[0]);
}

static void usage(void) {
  fprintf(stderr,
          "usage: bfsieve --hi X [--lo X] [--nmax n] [--threads t] [--chunk-log k]\n"
          "               [--list FILE --listmax n] [--selftest] [--filter-k K] [--odd] [--sq]\n"
          "  numbers may be written 1e12, 1.41e14, 2^47\n");
  exit(1);
}

int main(int argc, char **argv) {
  g_lo = 1;
  g_hi = 0;
  int nth = default_threads();
  int chunk_log = 24;
  const char *listfile = NULL;
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--lo") && i + 1 < argc) g_lo = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--hi") && i + 1 < argc) g_hi = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--nmax") && i + 1 < argc) g_nmax = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--chunk-log") && i + 1 < argc) chunk_log = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--list") && i + 1 < argc) listfile = argv[++i];
    else if (!strcmp(argv[i], "--listmax") && i + 1 < argc) g_listmax = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--selftest")) g_selftest = 1;
    else if (!strcmp(argv[i], "--filter-k") && i + 1 < argc) g_filter_k = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--odd")) g_filter_odd = 1;
    else if (!strcmp(argv[i], "--kmin") && i + 1 < argc) g_filter_kmin = parse_u64(argv[++i]);
    else if (!strcmp(argv[i], "--sq")) g_filter_sq = 1;
    else usage();
  }
  if (g_hi == 0 || g_lo < 1 || g_lo > g_hi) usage();
  if (g_hi >= ((u64)1 << 50)) die("hi must be < 2^50 (double-precision shortcuts)");
  if (g_nmax > 100000000) die("nmax too large");
  if (chunk_log < SEG_LOG) chunk_log = SEG_LOG;
  g_chunk = (u64)1 << chunk_log;
  g_nth = nth;

  u64 rt = isqrt_u64(g_hi);
  g_pr = sieve_primes(rt < SEG ? SEG : rt, &g_np);
  g_inv = (u64 *)malloc(g_np * sizeof(u64));
  g_ns = g_np;
  for (size_t k = 0; k < g_np; k++) {
    g_inv[k] = (g_pr[k] & 1) ? inv_mod_2_64(g_pr[k]) : 0;
    if (g_pr[k] > SEG && g_ns == g_np) g_ns = k;
  }
  u64 maxp = g_pr[g_np - 1];
  u32 R = (u32)(maxp / SEG + 3);

  g_nchunks = (g_hi - g_lo) / g_chunk + 1;
  atomic_store(&g_next_chunk, 0);
  atomic_store(&g_done_chunks, 0);

  th_t *ths = (th_t *)calloc((size_t)nth, sizeof(th_t));
  pthread_t *tid = (pthread_t *)malloc((size_t)nth * sizeof(pthread_t));
  for (int i = 0; i < nth; i++) {
    th_t *t = &ths[i];
    t->R = R;
    t->ring = (blk_t **)calloc(R, sizeof(blk_t *));
    t->sp = (u64 *)malloc(SEG * sizeof(u64));
    t->sig = (u64 *)malloc(SEG * sizeof(u64));
    t->soff = (u32 *)malloc((g_ns + 1) * sizeof(u32));
    t->cnt = (u64 *)calloc(g_nmax + 1, sizeof(u64));
    t->minx = (u64 *)malloc((g_nmax + 1) * sizeof(u64));
    t->hsh = (u64 *)calloc(g_nmax + 1, sizeof(u64));
    for (u64 n = 0; n <= g_nmax; n++) t->minx[n] = U64MAX;
  }
  double t0 = now_sec();
  fprintf(stderr, "bfsieve: x in [%llu, %llu], nmax=%llu, threads=%d, chunks=%llu x 2^%d, primes<=%llu: %zu\n",
          (unsigned long long)g_lo, (unsigned long long)g_hi, (unsigned long long)g_nmax, nth,
          (unsigned long long)g_nchunks, chunk_log, (unsigned long long)maxp, g_np);
  for (int i = 0; i < nth; i++) pthread_create(&tid[i], NULL, worker, &ths[i]);
  // progress
  double last = t0;
  for (;;) {
    u64 d = atomic_load(&g_done_chunks);
    if (d >= g_nchunks) break;
    usleep(200000);
    double tn = now_sec();
    if (tn - last >= 30.0) {
      last = tn;
      double frac = (double)atomic_load(&g_done_chunks) / (double)g_nchunks;
      fprintf(stderr, "  progress %.2f%%  elapsed %.0fs  eta %.0fs\n", 100 * frac, tn - t0,
              frac > 0 ? (tn - t0) * (1 - frac) / frac : 0.0);
    }
  }
  for (int i = 0; i < nth; i++) pthread_join(tid[i], NULL);
  double el = now_sec() - t0;

  // merge
  u64 *cnt = (u64 *)calloc(g_nmax + 1, sizeof(u64));
  u64 *minx = (u64 *)malloc((g_nmax + 1) * sizeof(u64));
  u64 *hsh = (u64 *)calloc(g_nmax + 1, sizeof(u64));
  u64 nums = 0, checked = 0;
  for (u64 n = 0; n <= g_nmax; n++) minx[n] = U64MAX;
  for (int i = 0; i < nth; i++) {
    th_t *t = &ths[i];
    nums += t->nums;
    checked += t->selftest_checked;
    for (u64 n = 0; n <= g_nmax; n++) {
      cnt[n] += t->cnt[n];
      hsh[n] += t->hsh[n];
      if (t->minx[n] < minx[n]) minx[n] = t->minx[n];
    }
  }
  if (nums != g_hi - g_lo + 1) {
    fprintf(stderr, "count mismatch: processed %llu numbers, expected %llu\n", (unsigned long long)nums,
            (unsigned long long)(g_hi - g_lo + 1));
    return 3;
  }
  printf("# bfsieve lo=%llu hi=%llu nmax=%llu threads=%d seconds=%.1f rate=%.3e/s filter_k=%llu odd=%d sq=%d\n",
         (unsigned long long)g_lo, (unsigned long long)g_hi, (unsigned long long)g_nmax, nth, el, (double)nums / el,
         (unsigned long long)g_filter_k, g_filter_odd, g_filter_sq);
  if (g_selftest) printf("# selftest: %llu sigma values matched trial division\n", (unsigned long long)checked);
  printf("# n count min_x hash\n");
  for (u64 n = 0; n <= g_nmax; n++)
    printf("%llu %llu %llu %016llx\n", (unsigned long long)n, (unsigned long long)cnt[n],
           (unsigned long long)(minx[n] == U64MAX ? 0 : minx[n]), (unsigned long long)hsh[n]);
  fflush(stdout);
  fprintf(stderr, "bfsieve: done, %.1f s, %.3e numbers/s\n", el, (double)nums / el);

  if (listfile) {
    size_t tot = 0;
    for (int i = 0; i < nth; i++) tot += ths[i].lcount;
    u64 *pairs = (u64 *)malloc((tot + 1) * 2 * sizeof(u64));
    size_t k = 0;
    for (int i = 0; i < nth; i++)
      for (size_t j = 0; j < ths[i].lcount; j++) {
        pairs[2 * k] = ths[i].lx[j];
        pairs[2 * k + 1] = ths[i].ln[j];
        k++;
      }
    qsort(pairs, tot, 2 * sizeof(u64), cmp_pair);
    FILE *f = fopen(listfile, "w");
    if (!f) die("cannot open list file");
    for (size_t j = 0; j < tot; j++)
      fprintf(f, "%llu %llu\n", (unsigned long long)pairs[2 * j + 1], (unsigned long long)pairs[2 * j]);
    fclose(f);
  }
  return 0;
}
