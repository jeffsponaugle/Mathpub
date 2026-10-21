// A348791: smallest prime that is the sum of a prime number of consecutive primes
// in exactly n ways.
//
// Only odd sums matter. A window of k (prime) consecutive primes has odd sum iff
// k is odd and the window avoids 2, or k = 2 and the window is {2,3} (sum 5).
// So we enumerate windows of odd primes of odd prime length k, count how many
// windows hit each odd value, and report for each count c the smallest prime
// value hit exactly c times.
//
// usage: a348791 N [T] [threads]
//   N: search all values < N;  T: only primality-test values with count >= T
//   (default 1).  Prints, for each count c >= T, the smallest prime found.

#include <inttypes.h>
#include <pthread.h>
#include <primesieve.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

#define CPB 6  // checkpoint every 64 primes
#define MAXC 64

static uint8_t *gap8;  // (p[i+1]-p[i])/2, or 0 = look in exceptions
static u64 *exc_idx, *exc_val;
static size_t nexc;
static u64 *cpv, *cps;  // checkpoint prime value, prefix sum (mod 2^64)
static u64 P;           // number of odd primes stored
static u64 N, T;
static u64 *kList;
static size_t nk;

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

// returns prefix sum S(i) = p_0+...+p_{i-1} (mod 2^64), and *pv = p_i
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

#define CHUNK (1ULL << 31)
#define SEG (1ULL << 22)
static atomic_ullong nextChunk;
static u64 best[MAXC];
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;

static void *worker(void *arg) {
  (void)arg;
  uint8_t *cnt = malloc(SEG / 2);
  u64 *ti = malloc(nk * 8), *tv = malloc(nk * 8), *hi_ = malloc(nk * 8),
      *hv = malloc(nk * 8), *sm = malloc(nk * 8);
  for (;;) {
    u64 lo = atomic_fetch_add(&nextChunk, CHUNK);
    if (lo >= N) break;
    u64 hi = lo + CHUNK < N ? lo + CHUNK : N;
    u64 lbest[MAXC];
    for (int c = 0; c < MAXC; c++) lbest[c] = 0;
    // init windows
    size_t nka = 0;
    for (size_t j = 0; j < nk; j++) {
      u64 k = kList[j];
      if (k > P || window(0, k) >= hi) break;
      u64 a = 0, b = P - k;  // smallest i with window(i,k) >= lo
      if (window(b, k) < lo) { fprintf(stderr, "prime table too small\n"); exit(1); }
      while (a < b) { u64 m = (a + b) / 2; if (window(m, k) >= lo) b = m; else a = m + 1; }
      u64 v0, v1;
      u64 s0 = prefix(a, &v0), s1 = prefix(a + k - 1, &v1);
      ti[j] = a; tv[j] = v0; hi_[j] = a + k - 1; hv[j] = v1;
      sm[j] = s1 + v1 - s0;
      nka = j + 1;
    }
    for (u64 sl = lo; sl < hi; sl += SEG) {
      u64 sh = sl + SEG < hi ? sl + SEG : hi;
      memset(cnt, 0, SEG / 2);
      for (size_t j = 0; j < nka; j++) {
        u64 s = sm[j], t = ti[j], tval = tv[j], h = hi_[j], hval = hv[j];
        while (s < sh) {
          cnt[(s - sl) >> 1]++;
          if (h + 1 >= P) { s = ~0ULL; break; }
          hval += gap(h); h++;
          s += hval - tval;
          tval += gap(t); t++;
        }
        sm[j] = s; ti[j] = t; tv[j] = tval; hi_[j] = h; hv[j] = hval;
      }
      // sl is even (chunks/segments are powers of 2); index e <-> value sl+2e+1
      // windows of odd primes with odd k have odd sums, so (s-sl)>>1 is exact.
      for (u64 e = 0; e < (sh - sl) / 2; e++) {
        uint8_t c = cnt[e];
        if (c >= T && c < MAXC && !lbest[c]) {
          u64 v = sl + 2 * e + 1;
          if (isprime(v)) lbest[c] = v;
        }
      }
    }
    pthread_mutex_lock(&mu);
    for (int c = 0; c < MAXC; c++)
      if (lbest[c] && (!best[c] || lbest[c] < best[c])) best[c] = lbest[c];
    pthread_mutex_unlock(&mu);
    fprintf(stderr, "done chunk %" PRIu64 "\n", lo);
  }
  return 0;
}

int main(int argc, char **argv) {
  N = strtoull(argv[1], 0, 10);
  T = argc > 2 ? strtoull(argv[2], 0, 10) : 1;
  int nt = argc > 3 ? atoi(argv[3]) : 14;
  if (T < 1) T = 1;
  u64 M = N / 3 + 10000;
  P = primesieve_count_primes(3, M);
  fprintf(stderr, "M=%" PRIu64 " P=%" PRIu64 "\n", M, P);
  gap8 = malloc(P);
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
    {
      if (g / 2 < 256) gap8[i] = g / 2;
      else {
        gap8[i] = 0;
        if (nexc == ecap) { ecap *= 2; exc_idx = realloc(exc_idx, ecap * 8); exc_val = realloc(exc_val, ecap * 8); }
        exc_idx[nexc] = i; exc_val[nexc++] = g;
      }
    }
    p = q;
  }
  if (!(P & ((1 << CPB) - 1))) { cpv[P >> CPB] = p; cps[P >> CPB] = s; }
  primesieve_free_iterator(&it);
  fprintf(stderr, "table built, %zu big gaps\n", nexc);
  // odd prime lengths k
  size_t nkp;
  u64 kmax = 1;
  while (kmax < P && window(0, kmax) < N) kmax++;
  u64 *ks = primesieve_generate_primes(3, kmax, &nkp, UINT64_PRIMES);
  fprintf(stderr, "kmax=%" PRIu64 " nk=%zu\n", kmax, nkp);
  kList = ks; nk = nkp;
  pthread_t th[64];
  for (int i = 0; i < nt; i++) pthread_create(&th[i], 0, worker, 0);
  for (int i = 0; i < nt; i++) pthread_join(th[i], 0);
  // special case 5 = 2+3 (k=2): count 1 extra for value 5
  printf("N=%" PRIu64 " T=%" PRIu64 "\n", N, T);
  printf("(note: value 5 has an extra representation 2+3; a(1)=5 by hand)\n");
  for (int c = (int)T; c < MAXC; c++)
    if (best[c]) printf("count %d: %" PRIu64 "\n", c, best[c]);
  return 0;
}
