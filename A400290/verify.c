// Independent check of reported solutions using primecount's nth_prime.
// Reads lines "b index x y [digits]" on stdin; for each, checks index = b*x+y, 0<x<y<b, and
// rev_b(prime(b*x+y)) == prime(b*y+x).  Prints the primes and OK/FAIL.
#include <primecount.h>
#include <stdint.h>
#include <stdio.h>

static uint64_t rev(uint64_t n, uint64_t b) {
  uint64_t r = 0;
  for (; n; n /= b) r = r * b + n % b;
  return r;
}

int main(void) {
  unsigned long long b, A, x, y;
  int bad = 0, n = 0;
  char line[256];
  while (fgets(line, sizeof line, stdin)) {
    if (sscanf(line, "%llu %llu %llu %llu", &b, &A, &x, &y) != 4) continue;
    uint64_t p = (uint64_t)primecount_nth_prime((int64_t)(b * x + y));
    uint64_t q = (uint64_t)primecount_nth_prime((int64_t)(b * y + x));
    int ok = A == b * x + y && 0 < x && x < y && y < b && rev(p, b) == q;
    printf("%llu %llu prime(%llu)=%llu prime(%llu)=%llu %s\n", b, A, b * x + y, (unsigned long long)p,
           b * y + x, (unsigned long long)q, ok ? "OK" : "FAIL");
    bad += !ok, n++;
  }
  fprintf(stderr, "%d checked, %d failures\n", n, bad);
  return bad != 0;
}
