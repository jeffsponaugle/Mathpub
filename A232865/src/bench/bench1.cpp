// bench1.cpp -- micro-benchmark of the per-prime CPU cost (first design study, 2026-10-11).
//   usage: bench1 <start> <count> <mode>   mode 0: primesieve iterator only;
//          1: + exact p^7 and 512-bit accumulate; 2: + exact-division test for odd m.
//   Measured near 5e16 on one M4 Max core: iterator ~14.6 ns/prime, p^7 + add ~4 ns,
//   divisibility test ~2.4 ns. Sieving dominates, which is why GPU sieving was worth building.
//   pow7: p^7 as 7 x 64-bit limbs (still contains an abandoned partial "column sums" attempt, inert).
//   inv64 / divides: same exact-division test as a232865.mm (divides_cpu).
//   The "hits" printed are meaningless (S starts at 0 at an arbitrary position).
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <chrono>
typedef unsigned __int128 u128;
typedef uint64_t u64;

static inline void pow7(u64 p, u64 r[7]) {
  u128 t = (u128)p * p; u64 a0 = (u64)t, a1 = (u64)(t >> 64);          // p^2
  // p^3 = p2 * p
  u128 x = (u128)a0 * p; u64 b0 = (u64)x; x >>= 64;
  x += (u128)a1 * p; u64 b1 = (u64)x; u64 b2 = (u64)(x >> 64);
  // p^6 = p3^2 (3 limbs squared -> 6 limbs)
  u64 c[6];
  {
    u128 s00 = (u128)b0*b0, s01 = (u128)b0*b1, s02 = (u128)b0*b2, s11 = (u128)b1*b1, s12 = (u128)b1*b2, s22 = (u128)b2*b2;
    // column sums
    u128 acc; u64 carry_hi = 0;
    acc = (u64)s00; c[0] = (u64)acc; acc >>= 64;
    acc += (s00 >> 64); acc += (u128)(u64)s01 << 1 >> 0; // careful doubling below
    // do it generically instead
    (void)acc; (void)carry_hi;
    u64 prod[6] = {0,0,0,0,0,0};
    u64 bb[3] = {b0,b1,b2};
    for (int i=0;i<3;i++){ u128 cy=0; for(int j=0;j<3;j++){ u128 z=(u128)bb[i]*bb[j]+prod[i+j]+cy; prod[i+j]=(u64)z; cy=z>>64;} prod[i+3]=(u64)cy; }
    for(int i=0;i<6;i++) c[i]=prod[i];
    (void)s00;(void)s01;(void)s02;(void)s11;(void)s12;(void)s22;
  }
  // p^7 = p6 * p
  u128 cy = 0;
  for (int i=0;i<6;i++){ u128 z=(u128)c[i]*p+cy; r[i]=(u64)z; cy=z>>64; }
  r[6]=(u64)cy;
}

static inline u64 inv64(u64 m){ u64 x = (3*m)^2; x*=2-m*x; x*=2-m*x; x*=2-m*x; x*=2-m*x; return x; }

// returns true iff m | S (S has n limbs), m odd
static inline bool divides(const u64* S, int n, u64 m, u64 minv){
  u64 c = 0;
  for (int i=0;i<n;i++){
    u64 s = S[i];
    u64 x = s - c; u64 b = s < c;
    u64 q = x * minv;
    c = (u64)(((u128)q * m) >> 64) + b;
  }
  return c == 0;
}

int main(int argc, char** argv){
  u64 start = argc>1 ? strtoull(argv[1],0,10) : 50000000000000000ULL;
  u64 N = argc>2 ? strtoull(argv[2],0,10) : 100000000ULL;
  int mode = argc>3 ? atoi(argv[3]) : 2;
  primesieve::iterator it(start);
  u64 S[8] = {0}; u64 m = 1; u64 hits=0; u64 xs=0;
  auto t0 = std::chrono::steady_clock::now();
  for (u64 i=0;i<N;i++){
    u64 p = it.next_prime();
    if (mode==0){ xs ^= p; continue; }
    u64 r[7]; pow7(p, r);
    u64 cyy=0; for(int k=0;k<7;k++){ u128 z=(u128)S[k]+r[k]+cyy; S[k]=(u64)z; cyy=(u64)(z>>64);} S[7]+=cyy;
    m++;
    if (mode==2 && (m&1)){ if (divides(S,8,m,inv64(m))) hits++; }
  }
  auto t1 = std::chrono::steady_clock::now();
  double s = std::chrono::duration<double>(t1-t0).count();
  printf("mode %d: %llu primes in %.3f s = %.3e primes/s  (hits %llu, chk %llx %llx)\n", mode, (unsigned long long)N, s, N/s, (unsigned long long)hits, (unsigned long long)S[0], (unsigned long long)xs);
}
