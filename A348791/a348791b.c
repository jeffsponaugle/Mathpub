// A348791 search, memory-light version.
//
// Same counting as a348791.c (windows of odd primes with odd prime length k;
// the lone k=2 odd sum is 5 = 2+3, handled by hand), but:
//   - small k (k < K1) stream their primes from primesieve iterators,
//   - large k (k >= K1) use a stored gap table of primes up to N/K1 + margin.
// The value range [N0, N) is split into R contiguous ranges handed to threads
// dynamically; window state is initialised once per range.
//
// usage: a348791b N0 N T [threads] [K1] [R]
// With ALLODD=1 in the environment every odd value is reported, prime or not
// (for A348790, where only odd numbers can have 3 or more representations).
// Prints, per finished range, the first prime with each count >= T, and at the
// end the overall minimum for each count plus a histogram of primes by count.

#include <inttypes.h>
#include <pthread.h>
#include <primesieve.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

#define CPB 6  // checkpoint every 64 primes
#define MAXC 64
#define SEG (1ULL << 22)

static uint8_t *gap8;  // (p[i+1]-p[i])/2, or 0 = look in exceptions
static u64 *exc_idx, *exc_val;
static size_t nexc;
static u64 *cpv, *cps;  // checkpoint prime value, prefix sum (mod 2^64)
static u64 P;           // number of odd primes stored
static u64 N0, N, T, K1, R, rangeLen;
static int allOdd;
static u64 *smallK, *largeK;
static size_t nSmall, nLarge;

static inline u64 gap(u64 i) {
  uint8_t g = gap8[i];
  if (g) return 2 * (u64)g;
  size_t lo = 0, hi = nexc;
  while (lo < hi) {
    size_t m = (lo + hi) / 2;
    if (exc_idx[m] < i) lo = m + 1; else hi = m;
  }
  return exc_val[lo];
}

// prefix sum S(i) = p_0+...+p_{i-1} (mod 2^64), and *pv = p_i
static u64 prefix(u64 i, u64 *pv) {
  u64 c = i >> CPB, v = cpv[c], s = cps[c];
  for (u64 j = c << CPB; j < i; j++) { s += v; v += gap(j); }
  if (pv) *pv = v;
  return s;
}
static inline u64 window(u64 i, u64 k) { return prefix(i + k, 0) - prefix(i, 0); }

static u64 mulmod(u64 a, u64 b, u64 m) { return (u128)a * b % m; }
static u64 powmod(u64 a, u64 e, u64 m) {
  u64 r = 1;
  a %= m;
  while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
  return r;
}
static int isprime(u64 n) {
  if (n < 2) return 0;
  static const u64 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (int i = 0; i < 12; i++) if (n % sp[i] == 0) return n == sp[i];
  u64 d = n - 1; int s = 0;
  while (!(d & 1)) { d >>= 1; s++; }
  for (int i = 0; i < 12; i++) {
    u64 x = powmod(sp[i], d, n);
    if (x == 1 || x == n - 1) continue;
    int ok = 0;
    for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
    if (!ok) return 0;
  }
  return 1;
}

static atomic_ullong nextRange;
static u64 best[MAXC], hist[MAXC];
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static time_t t0;

typedef struct {
  u64 s;
  primesieve_iterator head, tail;
} SmallState;

// Set up a window of k consecutive odd primes: the first one with sum >= lo.
static void initSmall(SmallState *st, u64 k, u64 lo, u64 stopHint) {
  u64 x = lo / k, s = 0, cnt = 0, t0p = 3;
  primesieve_iterator it;
  primesieve_init(&it);
  primesieve_jump_to(&it, x, 0);
  while (cnt < k) {  // k largest odd primes <= x (all distinct, so sum < lo)
    u64 p = primesieve_prev_prime(&it);
    if (p < 3) break;
    s += p; cnt++; t0p = p;
  }
  primesieve_free_iterator(&it);
  primesieve_init(&st->head);
  primesieve_jump_to(&st->head, x + 1 < 3 ? 3 : x + 1, stopHint);
  while (cnt < k) { s += primesieve_next_prime(&st->head); cnt++; }  // near the start
  primesieve_init(&st->tail);
  primesieve_jump_to(&st->tail, t0p, stopHint);
  while (s < lo) s += primesieve_next_prime(&st->head) - primesieve_next_prime(&st->tail);
  st->s = s;
}

static void *worker(void *arg) {
  (void)arg;
  uint8_t *cnt = malloc(SEG / 2);
  SmallState *ss = malloc(nSmall * sizeof(SmallState));
  u64 *ti = malloc(nLarge * 8), *tv = malloc(nLarge * 8), *hi_ = malloc(nLarge * 8),
      *hv = malloc(nLarge * 8), *sm = malloc(nLarge * 8);
  for (;;) {
    u64 r = atomic_fetch_add(&nextRange, 1);
    if (r >= R) break;
    u64 lo = N0 + r * rangeLen;
    if (lo >= N) break;
    u64 hi = lo + rangeLen < N ? lo + rangeLen : N;
    u64 lbest[MAXC], lhist[MAXC];
    for (int c = 0; c < MAXC; c++) lbest[c] = lhist[c] = 0;
    size_t nsa = 0, nla = 0;
    for (size_t j = 0; j < nSmall; j++) {
      initSmall(&ss[j], smallK[j], lo, hi / smallK[j] + 10000000);
      nsa = j + 1;
    }
    for (size_t j = 0; j < nLarge; j++) {
      u64 k = largeK[j];
      if (k > P || window(0, k) >= hi) break;
      u64 a = 0, b = P - k;  // smallest i with window(i,k) >= lo
      if (window(b, k) < hi) { fprintf(stderr, "prime table too small (k=%" PRIu64 ")\n", k); exit(1); }
      while (a < b) { u64 m = (a + b) / 2; if (window(m, k) >= lo) b = m; else a = m + 1; }
      u64 v0, v1;
      u64 s0 = prefix(a, &v0), s1 = prefix(a + k - 1, &v1);
      ti[j] = a; tv[j] = v0; hi_[j] = a + k - 1; hv[j] = v1;
      sm[j] = s1 + v1 - s0;
      nla = j + 1;
    }
    for (u64 sl = lo; sl < hi; sl += SEG) {
      u64 sh = sl + SEG < hi ? sl + SEG : hi;
      memset(cnt, 0, SEG / 2);
      for (size_t j = 0; j < nsa; j++) {
        SmallState *st = &ss[j];
        u64 s = st->s;
        while (s < sh) {
          cnt[(s - sl) >> 1]++;
          s += primesieve_next_prime(&st->head) - primesieve_next_prime(&st->tail);
        }
        st->s = s;
      }
      for (size_t j = 0; j < nla; j++) {
        u64 s = sm[j], t = ti[j], tval = tv[j], h = hi_[j], hval = hv[j];
        while (s < sh) {
          cnt[(s - sl) >> 1]++;
          if (h + 1 >= P) { fprintf(stderr, "ran off prime table\n"); exit(1); }
          hval += gap(h); h++;
          s += hval - tval;
          tval += gap(t); t++;
        }
        sm[j] = s; ti[j] = t; tv[j] = tval; hi_[j] = h; hv[j] = hval;
      }
      // sl is even; index e <-> odd value sl+2e+1
      for (u64 e = 0; e < (sh - sl) / 2; e++) {
        uint8_t c = cnt[e];
        if (c >= T) {
          u64 v = sl + 2 * e + 1;
          if (allOdd || isprime(v)) {
            int cc = c < MAXC ? c : MAXC - 1;
            lhist[cc]++;
            if (!lbest[cc]) lbest[cc] = v;
          }
        }
      }
    }
    for (size_t j = 0; j < nsa; j++) {
      primesieve_free_iterator(&ss[j].head);
      primesieve_free_iterator(&ss[j].tail);
    }
    pthread_mutex_lock(&mu);
    printf("range %" PRIu64 " [%" PRIu64 ",%" PRIu64 ") t=%lds:", r, lo, hi, (long)(time(0) - t0));
    for (int c = 0; c < MAXC; c++) {
      if (lhist[c]) printf(" c%d:%" PRIu64 "(first %" PRIu64 ")", c, lhist[c], lbest[c]);
      hist[c] += lhist[c];
      if (lbest[c] && (!best[c] || lbest[c] < best[c])) best[c] = lbest[c];
    }
    printf("\n");
    fflush(stdout);
    pthread_mutex_unlock(&mu);
  }
  return 0;
}

int main(int argc, char **argv) {
  allOdd = getenv("ALLODD") && atoi(getenv("ALLODD"));
  if (argc < 4) { fprintf(stderr, "usage: %s N0 N T [threads] [K1] [R]\n", argv[0]); return 1; }
  N0 = strtoull(argv[1], 0, 10) & ~1ULL;
  N = strtoull(argv[2], 0, 10);
  T = strtoull(argv[3], 0, 10);
  int nt = argc > 4 ? atoi(argv[4]) : 14;
  K1 = argc > 5 ? strtoull(argv[5], 0, 10) : 1000;
  R = argc > 6 ? strtoull(argv[6], 0, 10) : 200;
  if (T < 1) T = 1;
  t0 = time(0);
  rangeLen = ((N - N0) / R + SEG) / SEG * SEG;
  R = (N - N0 + rangeLen - 1) / rangeLen;
  u64 M = N / K1 + 2000 * K1 + 10000000;
  P = primesieve_count_primes(3, M);
  fprintf(stderr, "M=%" PRIu64 " P=%" PRIu64 " ranges=%" PRIu64 " of %" PRIu64 "\n", M, P, R, rangeLen);
  gap8 = malloc(P + 1);
  cpv = malloc(((P >> CPB) + 2) * 8);
  cps = malloc(((P >> CPB) + 2) * 8);
  size_t ecap = 16;
  exc_idx = malloc(ecap * 8); exc_val = malloc(ecap * 8);
  primesieve_iterator it;
  primesieve_init(&it);
  primesieve_jump_to(&it, 3, M);
  u64 p = primesieve_next_prime(&it), s = 0;
  for (u64 i = 0; i < P; i++) {
    if (!(i & ((1 << CPB) - 1))) { cpv[i >> CPB] = p; cps[i >> CPB] = s; }
    s += p;
    u64 q = primesieve_next_prime(&it), g = q - p;
    if (g / 2 < 256) gap8[i] = g / 2;
    else {
      gap8[i] = 0;
      if (nexc == ecap) { ecap *= 2; exc_idx = realloc(exc_idx, ecap * 8); exc_val = realloc(exc_val, ecap * 8); }
      exc_idx[nexc] = i; exc_val[nexc++] = g;
    }
    p = q;
  }
  if (!(P & ((1 << CPB) - 1))) { cpv[P >> CPB] = p; cps[P >> CPB] = s; }
  primesieve_free_iterator(&it);
  u64 kmax = 1;
  while (kmax < P && window(0, kmax) < N) kmax++;
  size_t nkp;
  u64 *ks = primesieve_generate_primes(3, kmax, &nkp, UINT64_PRIMES);
  smallK = ks; nSmall = 0;
  while (nSmall < nkp && ks[nSmall] < K1) nSmall++;
  largeK = ks + nSmall; nLarge = nkp - nSmall;
  fprintf(stderr, "table built t=%lds, %zu big gaps, kmax=%" PRIu64 " small=%zu large=%zu\n",
          (long)(time(0) - t0), nexc, kmax, nSmall, nLarge);
  pthread_t th[256];
  for (int i = 0; i < nt; i++) pthread_create(&th[i], 0, worker, 0);
  for (int i = 0; i < nt; i++) pthread_join(th[i], 0);
  printf("DONE [%" PRIu64 ",%" PRIu64 ") T=%" PRIu64 " t=%lds\n", N0, N, T, (long)(time(0) - t0));
  for (int c = (int)T; c < MAXC; c++)
    if (hist[c]) printf("count %d: %" PRIu64 " primes, smallest %" PRIu64 "\n", c, hist[c], best[c]);
  return 0;
}
