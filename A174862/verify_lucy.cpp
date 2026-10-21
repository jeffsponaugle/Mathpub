// verify_lucy.cpp — independent check: S(N) = sum of p^2 over primes p <= N, mod 10^18.
//
// THEORY OF OPERATION
// -------------------
// Lucy_Hedgehog / Legendre-style prime sum. For x in the set V = { N/i : i = 1..r } U { 1..r }
// (r = floor(sqrt N); every floor(N/(i*p)) lands back in V) let
//     g(x, p) = sum of m^2 over 2 <= m <= x such that m is prime or has no prime factor <= p.
// Start with g(x, 1) = sum_{m=2}^{x} m^2 = x(x+1)(2x+1)/6 - 1. Sieving by a prime p removes the
// multiples m = p*t whose smallest prime factor is p (t >= p, no prime factor < p):
//     g(x, p) = g(x, p-1) - p^2 * ( g(x/p, p-1) - g(p-1, p-1) )     for x >= p^2.
// After all primes p <= r, g(N) = S(N) = sum of p^2 over primes p <= N. Only additions,
// subtractions and multiplications are used, so everything can be done mod 10^18. Arrays:
// lo[v] = g(v) for v <= r, hi[i] = g(N/i) for i <= r. A p is recognized as prime when
// lo[p] != lo[p-1] (true for p <= r because p^2 < 10^18). Updating x in decreasing order lets
// one array be updated in place. Cost ~ N^(3/4)/log N updates.
// It never enumerates primes, so it is a fully independent check of the scanners' S(p).
//
// usage: verify_lucy N [N2 ...]     prints S(N) mod 10^18 and its trailing-zero count
// (serial; see verify_lucy_par.cpp for the OpenMP version used for N ~ 3e16)
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>

typedef unsigned __int128 u128;
static const uint64_t M = 1000000000000000000ULL;

// (a * b) mod 10^18 and (a - b) mod 10^18 for a, b < 10^18.
static uint64_t mulm(uint64_t a, uint64_t b) { return (uint64_t)((u128)a * b % M); }
static uint64_t subm(uint64_t a, uint64_t b) { return a >= b ? a - b : a + M - b; }

// g(v, 1) = sum_{m=2}^{v} m^2 mod M; divide out the 2 and the 3 before multiplying (no overflow).
static uint64_t sq_prefix(uint64_t v) {
  uint64_t a = v, b = v + 1, c = 2 * v + 1;
  if (a % 2 == 0) a /= 2; else b /= 2;
  if (a % 3 == 0) a /= 3; else if (b % 3 == 0) b /= 3; else c /= 3;
  return subm(mulm(mulm(a % M, b % M), c % M), 1);
}

int main(int argc, char** argv) {
  for (int ai = 1; ai < argc; ai++) {
    uint64_t N = strtoull(argv[ai], 0, 10);
    uint64_t r = (uint64_t)sqrtl((long double)N);
    while (r * r > N) r--;
    while ((r + 1) * (r + 1) <= N) r++;
    std::vector<uint64_t> lo(r + 1), hi(r + 1);   // lo[v] = S(v), hi[i] = S(N/i)
    for (uint64_t v = 1; v <= r; v++) lo[v] = sq_prefix(v);
    for (uint64_t i = 1; i <= r; i++) hi[i] = sq_prefix(N / i);
    // One stage per prime p <= r: update every x >= p^2, hi[] (x = N/i, largest x first) then lo[]
    // (x = v, decreasing). sp = g(p-1), pm = p^2.
    for (uint64_t p = 2; p <= r; p++) {
      if (lo[p] == lo[p - 1]) continue;          // p composite
      uint64_t sp = lo[p - 1], p2 = p * p, pm = p2 % M;
      uint64_t imax = std::min<uint64_t>(r, N / p2);
      for (uint64_t i = 1; i <= imax; i++) {
        uint64_t ip = i * p;
        uint64_t sv = ip <= r ? hi[ip] : lo[N / ip];
        hi[i] = subm(hi[i], mulm(pm, subm(sv, sp)));
      }
      for (uint64_t v = r; v >= p2; v--) lo[v] = subm(lo[v], mulm(pm, subm(lo[v / p], sp)));
    }
    uint64_t s = hi[1];                          // g(N) = S(N) mod 10^18
    int z = 0;
    if (s == 0) z = 18; else { uint64_t t = s; while (t % 10 == 0) { t /= 10; z++; } }
    printf("N=%llu  S(N) mod 1e18 = %018llu  trailing zeros >= %d\n", (unsigned long long)N, (unsigned long long)s, z);
    fflush(stdout);
  }
  return 0;
}
