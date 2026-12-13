// Brute-force reference straight from the definition of A400289/A400290:
// for each base b, least index b*x+y (0<x<y<b) such that the base-b digits of
// prime(b*x+y) are the reversal of the base-b digits of prime(b*y+x).
// Usage: ref Bmax   -> prints "b index x y" for each base b <= Bmax with a solution.
#include <primesieve.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

static uint64_t rev(uint64_t n, uint64_t b) {
  uint64_t r = 0;
  for (; n; n /= b) r = r * b + n % b;
  return r;
}

int main(int argc, char **argv) {
  uint64_t B = argc > 1 ? strtoull(argv[1], 0, 10) : 1000;
  uint64_t *P = primesieve_generate_n_primes(B * B, 0, UINT64_PRIMES);  // P[n-1] = prime(n)
  uint64_t *res = calloc(B + 1, sizeof *res);  // least index found for base b (0 = none)
#pragma omp parallel for schedule(dynamic, 1)
  for (uint64_t b = B; b >= 2; b--) {
    for (uint64_t x = 1; x + 1 < b; x++)
      for (uint64_t y = x + 1; y < b; y++)
        if (rev(P[b * x + y - 1], b) == P[b * y + x - 1]) {
          res[b] = b * x + y;
          goto next;
        }
  next:;
  }
  for (uint64_t b = 2; b <= B; b++)
    if (res[b])
      printf("%llu %llu %llu %llu\n", (unsigned long long)b, (unsigned long long)res[b],
             (unsigned long long)(res[b] / b), (unsigned long long)(res[b] % b));
  primesieve_free(P);
  return 0;
}
