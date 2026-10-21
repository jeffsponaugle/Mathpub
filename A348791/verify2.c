// Independent check for large v: list every way v is a sum of k consecutive
// primes with k prime.
//   k < K0: any such window straddles v/k, so it lies within the k primes <= v/k
//           and the k primes > v/k; those come from primesieve for an interval
//           around v/k (widened until it holds k primes on each side).
//   k >= K0: binary search on a prefix-sum table of the primes up to v/K0 + margin.
// The windows may include the prime 2 (only k = 2 can give an odd sum that way).
//
// usage: verify2 v [K0=10000]   (the table holds about v/K0/ln(v/K0) primes, 16 bytes each)
#include <inttypes.h>
#include <math.h>
#include <primesieve.h>
#include <stdio.h>
#include <stdlib.h>

typedef uint64_t u64;

int main(int argc, char **argv) {
  u64 v = strtoull(argv[1], 0, 10);
  u64 K0 = argc > 2 ? strtoull(argv[2], 0, 10) : 10000;
  int total = 0;

  // Small k.
  size_t nk;
  u64 *ks = primesieve_generate_primes(2, K0 - 1, &nk, UINT64_PRIMES);
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total)
  for (size_t j = 0; j < nk; j++) {
    u64 k = ks[j], x = v / k;
    if (x < 2) continue;
    u64 span = k * (u64)(2 * log((double)x) + 30) + 1000;
    for (;;) {
      u64 lo = x > span ? x - span : 2, hi = x + span;
      size_t n;
      u64 *p = primesieve_generate_primes(lo, hi, &n, UINT64_PRIMES);
      size_t below = 0;  // primes <= x
      while (below < n && p[below] <= x) below++;
      if ((below < k && lo > 2) || n - below < k) {  // not k primes on each side yet
        primesieve_free(p);
        span *= 2;
        continue;
      }
      size_t a = below >= k ? below - k : 0, b = below + k;  // the window lies in p[a..b)
      u64 s = 0;
      for (size_t i = a; i < a + k; i++) s += p[i];
      for (size_t i = a;; i++) {
        if (s == v) {
#pragma omp critical
          printf("k=%" PRIu64 "  %" PRIu64 " + ... + %" PRIu64 "\n", k, p[i], p[i + k - 1]);
          total++;
        }
        if (i + k >= b) break;
        s += p[i + k] - p[i];
      }
      primesieve_free(p);
      break;
    }
  }

  // Large k: prefix sums of all primes up to X (from 2).
  u64 X = v / K0 + K0 * (u64)(2 * log((double)v) + 30) + 1000000;
  size_t np;
  u64 *pr = primesieve_generate_primes(2, X, &np, UINT64_PRIMES);
  u64 *pre = malloc((np + 1) * sizeof(u64));
  pre[0] = 0;
  for (size_t i = 0; i < np; i++) pre[i + 1] = pre[i] + pr[i];
  size_t nkl;
  u64 *kl = primesieve_generate_primes(K0, np, &nkl, UINT64_PRIMES);
  int bad = 0;
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : total, bad)
  for (size_t j = 0; j < nkl; j++) {
    u64 k = kl[j];
    if (pre[k] > v) continue;                             // even the first k primes sum to more
    if (pre[np] - pre[np - k] <= v) { bad++; continue; }  // table too short for this k
    size_t lo = 0, hi = np - k;                           // first tail with window sum >= v
    while (lo < hi) {
      size_t mid = (lo + hi) / 2;
      if (pre[mid + k] - pre[mid] >= v) hi = mid;
      else lo = mid + 1;
    }
    if (pre[lo + k] - pre[lo] == v) {
#pragma omp critical
      printf("k=%" PRIu64 "  %" PRIu64 " + ... + %" PRIu64 "\n", k, pr[lo], pr[lo + k - 1]);
      total++;
    }
  }
  if (bad) printf("WARNING: table too short for %d values of k\n", bad);
  printf("v=%" PRIu64 " representations=%d\n", v, total);
  return 0;
}
