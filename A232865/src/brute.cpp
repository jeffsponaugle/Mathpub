// =====================================================================================================
// brute.cpp -- brute-force reference for A232865 / A125826 (single thread, from 2 upward)
// =====================================================================================================
// Enumerates every prime p <= stop with primesieve, keeps the exact S = sum p^7 (8 x 64-bit limbs) and
// prints "m=<m> p=<p>" whenever m | S (m = index of p). It tests odd m with the exact-division test.
// For m < 200000 it also checks every m against a slow but obviously correct remainder computation.
// Finally prints pi(stop) and S in hex.
// Used to validate everything else: it reproduces a(1)..a(9) up to 4.5e10 in ~17 s, and its final
// (pi, S) at 4.5e10 matched lucy7 + crt.py and all three search builds bit for bit.
// Usage: brute <stop>     Exit 1 on a MISMATCH between the fast and slow divisibility tests.
// Build: clang++ -O3 -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib src/brute.cpp -lprimesieve
// =====================================================================================================
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
typedef unsigned __int128 u128; typedef uint64_t u64;
// pow7: r[0..6] = p^7 exactly (p^2 -> p^3 -> p^6 -> p^7 with 64-bit limbs). Same as pow7_cpu in a232865.mm.
static inline void pow7(u64 p, u64 r[7]){
  u128 t=(u128)p*p; u64 a[2]={(u64)t,(u64)(t>>64)};
  u64 b[3]; { u128 x=(u128)a[0]*p; b[0]=(u64)x; x>>=64; x+=(u128)a[1]*p; b[1]=(u64)x; b[2]=(u64)(x>>64); }
  u64 c[6]={0,0,0,0,0,0};
  for(int i=0;i<3;i++){ u128 cy=0; for(int j=0;j<3;j++){ u128 z=(u128)b[i]*b[j]+c[i+j]+cy; c[i+j]=(u64)z; cy=z>>64;} c[i+3]=(u64)cy; }
  u128 cy=0; for(int i=0;i<6;i++){ u128 z=(u128)c[i]*p+cy; r[i]=(u64)z; cy=z>>64; } r[6]=(u64)cy;
}
// inv64: inverse of odd m mod 2^64 (Newton iteration from the 5-bit seed (3m)^2).
static inline u64 inv64(u64 m){ u64 x=(3*m)^2; x*=2-m*x; x*=2-m*x; x*=2-m*x; x*=2-m*x; return x; }
// divides: true iff odd m divides the n-limb S, given mi = m^-1 mod 2^64 (exact-division test).
static inline bool divides(const u64*S,int n,u64 m,u64 mi){ u64 c=0; for(int i=0;i<n;i++){u64 s=S[i]; u64 x=s-c; u64 b=s<c; u64 q=x*mi; c=(u64)(((u128)q*m)>>64)+b;} return c==0; }
// modslow: S mod m by schoolbook long division with 128-bit intermediates (slow, independent check).
// slow exact remainder for cross-check
static u64 modslow(const u64*S,int n,u64 m){ u128 r=0; for(int i=n-1;i>=0;i--){ r=((r<<64)|S[i])%m; } return (u64)r; }
// main: argv[1] = stop. Even m are skipped (S(m) == m-1 mod 2, odd for even m).
int main(int argc,char**argv){
  u64 stop=strtoull(argv[1],0,10);
  primesieve::iterator it; u64 S[8]={0}; u64 m=0;
  for(;;){ u64 p=it.next_prime(); if(p>stop)break; u64 r[7]; pow7(p,r);
    u64 cy=0; for(int k=0;k<7;k++){ u128 z=(u128)S[k]+r[k]+cy; S[k]=(u64)z; cy=(u64)(z>>64);} S[7]+=cy; m++;
    bool hit;
    if(m&1) hit=divides(S,8,m,inv64(m)); else hit=false;
    if(m<200000){ bool h2 = modslow(S,8,m)==0; if(h2!=hit){printf("MISMATCH m=%llu\n",(unsigned long long)m); return 1;} }
    if(hit) { printf("m=%llu p=%llu\n",(unsigned long long)m,(unsigned long long)p); fflush(stdout);} }
  printf("done: pi(%llu)=%llu  S=",(unsigned long long)stop,(unsigned long long)m);
  for(int k=7;k>=0;k--) printf("%016llx",(unsigned long long)S[k]); printf("\n");
}
