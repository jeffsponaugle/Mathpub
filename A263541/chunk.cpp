// A263541 chunk worker.
// Handles the primes p in (a, b]. Let q(k) = prime(prime(k)) and S(k) = q(1)+...+q(k).
// We want every k with k | S(k).
//
// Phase 1: idx0 = pi(a), K0 = pi(idx0) (primecount). Sieve the primes in (a, b] and,
//   in lockstep, the prime indices > idx0. Keep each prime-indexed prime as a delta.
//   Print "SUM a b idx0 K0 c m Lhi Llo first last", where c is the number of primes and
//   m the number of prime-indexed primes in the chunk, and L is their 128-bit sum.
// Phase 2: read the 128-bit prefix sum S0 = S(K0) from stdin as "hi lo".
//   Print "HIT k q" for every hit, then "DONE a b".
//
// Modes: ./chunk a b        two-phase, as above
//        ./chunk a b seq S0hi S0lo   one-shot with a known S0 (for testing)
#include <primesieve.hpp>
#include <primecount.hpp>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <iostream>

typedef unsigned __int128 u128;

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage: chunk a b [seq S0hi S0lo]\n"); return 1; }
  uint64_t a = strtoull(argv[1], 0, 10), b = strtoull(argv[2], 0, 10);
  primecount::set_num_threads(1);
  uint64_t idx0 = a < 2 ? 0 : (uint64_t) primecount::pi((int64_t) a);
  uint64_t K0 = idx0 < 2 ? 0 : (uint64_t) primecount::pi((int64_t) idx0);

  // Estimate how many prime-indexed primes to expect, to size the buffer.
  std::vector<uint16_t> d;
  std::vector<uint64_t> esc;  // deltas >= 65535 (marked with 0xFFFF)
  d.reserve((size_t) ((b - a) / 500) + 1024);

  primesieve::iterator it(a + 1, b);
  // Prime indices run from idx0+1 up to pi(b) <= b/ln(b)*1.3; the stop hint is a hint only.
  primesieve::iterator ii(idx0 + 1, idx0 + (b - a) / 20 + 1000000);
  uint64_t q = ii.next_prime();
  uint64_t idx = idx0, c = 0, m = 0, first = 0, prev = 0;
  u128 L = 0;
  for (;;) {
    uint64_t p = it.next_prime();
    if (p > b) break;
    idx++; c++;
    if (idx == q) {
      if (m == 0) first = p;
      else {
        uint64_t dd = p - prev;
        if (dd >= 0xFFFF) { d.push_back(0xFFFF); esc.push_back(dd); }
        else d.push_back((uint16_t) dd);
      }
      prev = p; m++; L += p;
      q = ii.next_prime();
    }
  }
  printf("SUM %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu\n",
         (unsigned long long) a, (unsigned long long) b, (unsigned long long) idx0,
         (unsigned long long) K0, (unsigned long long) c, (unsigned long long) m,
         (unsigned long long) (uint64_t) (L >> 64), (unsigned long long) (uint64_t) L,
         (unsigned long long) first, (unsigned long long) prev);
  fflush(stdout);

  unsigned long long hi, lo;
  if (argc >= 6) { hi = strtoull(argv[4], 0, 10); lo = strtoull(argv[5], 0, 10); }
  else if (scanf("%llu %llu", &hi, &lo) != 2) { fprintf(stderr, "no S0\n"); return 2; }
  u128 s = ((u128) hi << 64) | lo;
  uint64_t k = K0, p = first;
  size_t e = 0;
  for (uint64_t j = 0; j < m; j++) {
    if (j > 0) { uint16_t dd = d[j - 1]; p += dd == 0xFFFF ? esc[e++] : dd; }
    k++; s += p;
    if (s % k == 0) printf("HIT %llu %llu\n", (unsigned long long) k, (unsigned long long) p);
  }
  if (m && p != prev) { fprintf(stderr, "delta decode mismatch\n"); return 3; }
  printf("DONE %llu %llu\n", (unsigned long long) a, (unsigned long long) b);
  return 0;
}
