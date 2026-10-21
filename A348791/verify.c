// Independent check: list every way v is a sum of k consecutive primes, k prime.
// For each prime k, any such window must straddle v/k, so it lies within the
// k primes <= v/k and the k primes > v/k.
#include <inttypes.h>
#include <primesieve.h>
#include <stdio.h>
#include <stdlib.h>
typedef uint64_t u64;
int main(int argc, char **argv) {
  u64 v = strtoull(argv[1], 0, 10);
  size_t nk;
  u64 *ks = primesieve_generate_primes(2, 2000000, &nk, UINT64_PRIMES);
  int total = 0;
  u64 *buf = malloc(2 * 2000000 * sizeof(u64));
  #pragma omp parallel for schedule(dynamic, 1) reduction(+:total)
  for (size_t j = 0; j < nk; j++) {
    u64 k = ks[j], x = v / k;
    if (x < 2) continue;
    u64 *b = malloc(2 * k * sizeof(u64));
    primesieve_iterator it;
    primesieve_init(&it);
    primesieve_jump_to(&it, x, 0);
    size_t lo = 0;  // fill b[k-1], b[k-2], ... with primes <= x
    for (; lo < k; lo++) { u64 p = primesieve_prev_prime(&it); if (p < 2) break; b[k - 1 - lo] = p; }
    primesieve_free_iterator(&it);
    u64 *a = b + (k - lo);
    primesieve_init(&it);
    primesieve_jump_to(&it, x + 1, ~0ULL);
    for (u64 i = 0; i < k; i++) a[lo + i] = primesieve_next_prime(&it);
    primesieve_free_iterator(&it);
    size_t n = lo + k;
    if (n < k) { free(b); continue; }
    u64 s = 0;
    for (u64 i = 0; i < k; i++) s += a[i];
    for (size_t i = 0;; i++) {
      if (s == v) {
        #pragma omp critical
        printf("k=%" PRIu64 "  %" PRIu64 " + ... + %" PRIu64 "\n", k, a[i], a[i + k - 1]);
        total++;
      }
      if (i + k >= n) break;
      s += a[i + k] - a[i];
    }
    free(b);
  }
  printf("v=%" PRIu64 " representations=%d\n", v, total);
}
