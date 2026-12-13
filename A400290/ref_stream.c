// Independent brute-force check of individual bases, straight from the definition, streaming
// the primes (no prime tables, no 2-/3-digit case analysis).
// For base b, every pair 0<x<y<b is tested: r = rev_b(prime(b*x+y)) is compared with
// prime(b*y+x).  Primes are streamed in index order one "row" (b consecutive indices) at a time.
// When row x is complete, r is computed for every y>x.  The pair is queued for row y (where r is
// compared with prime(b*y+x)) unless r lies outside the interval
//   [ (b*y+1) ln(b*y+1),  (b*y+y-1)(ln(b*y+y-1) + ln ln(b*y+y-1)) ]
// which contains prime(b*y+x) for all 1 <= x < y by Rosser's theorem
// (n ln n < prime(n) for n >= 1, prime(n) < n(ln n + ln ln n) for n >= 6; here n >= 2b+1 >= 7).
// Usage: ref_stream b1 b2 ...  -> "b least_index x y nsolutions" (least_index 0 if none).
#include <math.h>
#include <omp.h>
#include <primesieve.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef uint64_t u64;
typedef struct { u64 x, r; } cand;

static u64 rev(u64 n, u64 b) {
  u64 r = 0;
  for (; n; n /= b) r = r * b + n % b;
  return r;
}

static void check_base(u64 b, u64 *best, u64 *nsol) {
  u64 *lo = malloc(b * sizeof *lo), *hi = malloc(b * sizeof *hi);
  for (u64 y = 2; y < b; y++) {  // generous rounding margins on the floating-point bounds
    double n1 = (double)(b * y + 1), n2 = (double)(b * y + y - 1);
    lo[y] = (u64)(n1 * log(n1) * (1 - 1e-9));
    hi[y] = (u64)(n2 * (log(n2) + log(log(n2))) * (1 + 1e-9)) + 1;
  }
  u64 pw[64], npw = 1;  // pw[k] = b^k while it fits
  pw[0] = 1;
  while (npw < 64 && pw[npw - 1] <= UINT64_MAX / b) pw[npw] = pw[npw - 1] * b, npw++;
  u64 *row = malloc(b * sizeof *row);
  cand **bk = calloc(b, sizeof *bk);  // bk[y]: queued (x, r) pairs
  u64 *bn = calloc(b, sizeof *bn), *bc = calloc(b, sizeof *bc);
  primesieve_iterator it;
  primesieve_init(&it);
  *best = 0, *nsol = 0;
  for (u64 j = 1; j < b; j++) primesieve_next_prime(&it);  // skip prime(1..b-1) (row 0)
  for (u64 i = 1; i < b; i++) {  // row i holds prime(b*i + j), 0 <= j < b
    for (u64 j = 0; j < b; j++) row[j] = primesieve_next_prime(&it);
    for (u64 k = 0; k < bn[i]; k++)  // row i as the y-row: compare queued r with prime(b*i + x)
      if (row[bk[i][k].x] == bk[i][k].r) {
        u64 A = b * bk[i][k].x + i;
        (*nsol)++;
        if (!*best || A < *best) *best = A;
      }
    free(bk[i]);
    for (u64 y = i + 1; y < b; y++) {  // row i as the x-row
      u64 p = row[y], k = 1;
      while (k < npw && p >= pw[k]) k++;  // p has k digits; r >= (p mod b) * b^(k-1)
      if (k < npw && (p % b) * pw[k - 1] > hi[y]) continue;
      u64 r = rev(p, b);
      if (r < lo[y] || r > hi[y]) continue;
      if (bn[y] == bc[y]) bc[y] = bc[y] ? 2 * bc[y] : 4, bk[y] = realloc(bk[y], bc[y] * sizeof(cand));
      bk[y][bn[y]++] = (cand){i, r};
    }
  }
  primesieve_free_iterator(&it);
  free(row), free(bk), free(bn), free(bc), free(lo), free(hi);
}

int main(int argc, char **argv) {
  int nb = argc - 1;
  u64 *B = malloc(nb * sizeof *B), *best = calloc(nb, sizeof *best), *ns = calloc(nb, sizeof *ns);
  for (int i = 0; i < nb; i++) B[i] = strtoull(argv[i + 1], 0, 10);
#pragma omp parallel for schedule(dynamic, 1)
  for (int i = 0; i < nb; i++) check_base(B[i], &best[i], &ns[i]);
  for (int i = 0; i < nb; i++)
    printf("%llu %llu %llu %llu %llu\n", (unsigned long long)B[i], (unsigned long long)best[i],
           (unsigned long long)(best[i] / B[i]), (unsigned long long)(best[i] % B[i]), (unsigned long long)ns[i]);
  return 0;
}
