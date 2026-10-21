// =====================================================================================================
// lucy7.cpp -- pi(x) and S7(x) = sum_{p <= x} p^7 (mod several moduli) by the Lucy_Hedgehog method
// =====================================================================================================
//
// PURPOSE
//   The search needs exact starting states (x, pi(x), S7(x)) at arbitrary x near 1e17, without sieving
//   everything below x. S7(x) has ~450 bits, so it is computed modulo eight 62-bit primes (and 2^64
//   as a redundancy check), and src/crt.py reconstructs the exact value by the Chinese Remainder
//   Theorem. The same program confirms hits independently: at x = p it gives pi(p) and S7(p) mod m.
//
// ALGORITHM (Lucy_Hedgehog / Legendre-style prime sum, O(x^(3/4)) time, O(sqrt x) memory per task)
//   Let V = { floor(x/n) : n >= 1 } (about 2 sqrt(x) distinct values). For v in V keep
//     F(v) = sum over 2 <= n <= v of f(n)  that are not divisible by any prime < p (the current prime),
//   with f(n) = n^k (k = 7, or k = 0 for counting), initialised to the full power sum.
//   For each prime p <= sqrt(x), in increasing order, and every v >= p^2 (largest v first):
//     F(v) -= f(p) * ( F(floor(v/p)) - F(p-1) )
//   This removes the numbers whose smallest prime factor is p (f is completely multiplicative).
//   At the end F(x) = sum_{q prime <= x} q^k. Storage: lo[v] for v <= r = isqrt(x) and hi[i] = F(x/i)
//   for i <= r.
//   Processing hi[] in increasing i and lo[] from the top down makes every read see the value from
//   the previous prime: hi[i*p] (i*p > i) and lo[...] are updated later in the same round.
//   lo[] is updated in runs: all v with the same floor(v/p) = w share one modular product (p times
//   fewer multiplications).
//
// TASKS (one thread each, all independent)
//   c          exact count (k = 0), i.e. pi(x)                                   -> modulus field 0
//   w          S7(x) mod 2^64 (wrap-around arithmetic), cross-check only        -> modulus field 1
//   0..7       S7(x) mod Q[j], Q[j] = the 8 largest primes below 2^62 (Montgomery arithmetic)
//
// USAGE
//   lucy7 x [threads=10] [tasks="c,w,0,1,2,3,4,5,6,7"]
//   Output (stdout, one line per task as it completes, in any order):
//     RES <x> <task> <modulus> <value>   # <seconds>
//   Progress of the first task goes to stderr every 200000 sieving primes.
//
// RESOURCES / FAILURE MODES
//   * Memory = (tasks running at once) * 2 * (sqrt(x)+1) * 8 bytes: ~3.5 GB per task at 4.7e16 and
//     ~5 GB at 1e17. Run fewer tasks at once (e.g. "c,0,1,2,3" then "4,5,6,7,w") on smaller machines.
//     Allocation failure throws std::bad_alloc (program aborts).
//   * x < 2^64 and isqrt(x) < 2^32 (primes are stored as u32). Wrong residues cannot be detected
//     here; crt.py checks the reconstructed value (bound check and the mod 2^64 cross-check).
//   * Time ~ x^(3/4): about 25 minutes for 10 tasks at x = 4.7e16 on an idle M2 Ultra. It slows a lot if
//     other high-priority work competes for the cores.
//
// BUILD
//   clang++ -O3 -mcpu=native -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib src/lucy7.cpp
//           -lprimesieve -o bin/lucy7
// =====================================================================================================
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <thread>
#include <mutex>
#include <atomic>
#include <chrono>
#include <string>
typedef unsigned __int128 u128; typedef uint64_t u64; typedef uint32_t u32;

// isqrt: floor(sqrt(x)) for x < 2^64 (long double estimate, then corrected in both directions).
static u64 isqrt(u64 x){ u64 r=(u64)sqrtl((long double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }

// ---- "arithmetic policies": the lucy() template is instantiated with one of these ----------------
// Each provides: init(v) = initial F(v) = sum_{n=2}^{v} n^k (in the policy's representation),
//   powk(p) = p^k, mul / sub in the ring, out(a) = final value as a plain residue, modulus() = label.
//
// ArCount: k = 0, exact integers. init(v) = v - 1 (the numbers 2..v), powk = 1, so mul(pk, y) = y.
//   out = pi(x). Counts never go negative mid-algorithm, so u64 arithmetic is exact.
struct ArCount { // exact prime counting, k = 0
  u64 sub(u64 a,u64 b) const { return a-b; }
  u64 mul(u64 a,u64 b) const { (void)a; return b; }       // pk == 1
  u64 init(u64 v) const { return v-1; }
  u64 powk(u64) const { return 1; }
  u64 out(u64 a) const { return a; }
  u64 modulus() const { return 0; }
};
// Ar2_64: k = 7 modulo 2^64 with native wrap-around arithmetic (a redundancy check for the CRT).
//   init uses Faulhaber's formula sum_{n=1}^{v} n^7 = v^2 (v+1)^2 (3v^4 + 6v^3 - v^2 - 4v + 2) / 24.
//   The numerator is computed mod 2^128; since it is divisible by 24 = 8*3, (num mod 2^128) >> 3 equals
//   (num/8) mod 2^125, and multiplying by 3^-1 mod 2^64 gives the sum mod 2^64. Subtracting 1 drops n=1.
struct Ar2_64 { // k = 7 modulo 2^64 (wrap-around)
  u64 sub(u64 a,u64 b) const { return a-b; }
  u64 mul(u64 a,u64 b) const { return a*b; }
  u64 init(u64 v) const { // sum_{n=1}^v n^7 = v^2 (v+1)^2 (3v^4+6v^3-v^2-4v+2)/24, minus 1
    u128 V=v; u128 num = V*V*(V+1)*(V+1)*(3*V*V*V*V + 6*V*V*V - V*V - 4*V + 2); // exact mod 2^128
    u128 t = num >> 3;                 // (num/8) mod 2^125  (num divisible by 24)
    u64 inv3 = 0xAAAAAAAAAAAAAAABULL;  // 3^{-1} mod 2^64
    return (u64)t * inv3 - 1;
  }
  u64 powk(u64 p) const { u64 p2=p*p, p3=p2*p, p6=p3*p3; return p6*p; }
  u64 out(u64 a) const { return a; }
  u64 modulus() const { return 1; } // marker for 2^64
};
// ArMont: k = 7 modulo an odd prime q < 2^62, values kept in Montgomery form (a*2^64 mod q).
//   Constructor: qinv = -q^-1 mod 2^64 (Newton), r2 = 2^128 mod q (to enter Montgomery form), and
//   inv24m = 24^-1 mod q (Fermat, q prime) for Faulhaber's division by 24.
//   redc(T) (T < q*2^64) returns T*2^-64 mod q in [0, q); mul = redc(a*b); add/sub are modular and
//   need a, b < q (q < 2^62 keeps a + q - b from overflowing). init(v) evaluates Faulhaber's
//   polynomial mod q minus 1; powk(p) = p^7; out() leaves Montgomery form.
struct ArMont { // k = 7 modulo an odd prime q < 2^62, Montgomery form with R = 2^64
  u64 q, qinv, r2, inv24m;
  ArMont(u64 q_):q(q_){
    u64 inv=(3*q)^2; for(int i=0;i<5;i++) inv*=2-q*inv; qinv = -inv;  // -q^{-1} mod 2^64
    u128 R = ((u128)1<<64) % q; r2 = (u64)((R*R) % q);
    // inverse of 24 mod q via Fermat
    u64 e=q-2, b=to(24), res=to(1); while(e){ if(e&1) res=mul(res,b); b=mul(b,b); e>>=1; } inv24m=res;
  }
  inline u64 redc(u128 T) const { u64 m=(u64)T*qinv; u128 t=(T + (u128)m*q)>>64; u64 r=(u64)t; return r>=q? r-q : r; }
  inline u64 mul(u64 a,u64 b) const { return redc((u128)a*b); }
  inline u64 sub(u64 a,u64 b) const { return a>=b ? a-b : a+q-b; }
  inline u64 add(u64 a,u64 b) const { u64 s=a+b; return s>=q? s-q : s; }
  u64 to(u64 a) const { return mul(a % q, r2); }
  u64 init(u64 v) const {
    u64 V=to(v), V1=to(v+1);
    u64 V2=mul(V,V), V3=mul(V2,V), V4=mul(V2,V2);
    u64 poly = add(add(mul(to(3),V4), mul(to(6),V3)), to(2));
    poly = sub(sub(poly, V2), mul(to(4),V));
    u64 r = mul(mul(V2, mul(V1,V1)), poly);
    r = mul(r, inv24m);
    return sub(r, to(1));
  }
  u64 powk(u64 p) const { u64 P=to(p); u64 p2=mul(P,P), p3=mul(p2,P), p6=mul(p3,p3); return mul(p6,P); }
  u64 out(u64 a) const { return redc(a); }
  u64 modulus() const { return q; }
};

// lucy<Ar>(x, r, primes, ar, name, verbose): run the Lucy_Hedgehog recurrence for one policy.
//   Inputs : x, r = isqrt(x), primes = all primes <= r (ascending, u32), arithmetic policy ar.
//   Output : F(x) = sum_{p <= x} p^k in ar's ring, as a plain residue (pi(x) for ArCount).
//   Memory : two arrays of r+1 u64 (lo[v] = F(v) for v <= r, hi[i] = F(x/i) for i <= r).
//   Per prime p (stop once p^2 > x), with sp = F(p-1) and pk = f(p):
//     hi[i], i <= x/p^2 : read F(x/(i*p)), which is hi[i*p] if i*p <= r, else lo[x/(i*p)]
//     lo[v], v >= p^2   : processed from the top in runs of equal w = v/p; one product per run.
template<class Ar>
u64 lucy(u64 x, u64 r, const std::vector<u32>& primes, const Ar& ar, const char* name, bool verbose){
  std::vector<u64> lo(r+1), hi(r+1);
  for(u64 v=1; v<=r; v++) lo[v]=ar.init(v);
  for(u64 i=1; i<=r; i++) hi[i]=ar.init(x/i);
  auto t0=std::chrono::steady_clock::now();
  size_t np=primes.size(); size_t idx=0;
  for(u32 pp : primes){
    u64 p=pp; u64 p2=p*p; if(p2>x) break;
    u64 sp=lo[p-1]; u64 pk=ar.powk(p);
    u64 lim = std::min(r, x/p2);
    u64 ilim1 = std::min(lim, r/p);
    for(u64 i=1;i<=ilim1;i++) hi[i]=ar.sub(hi[i], ar.mul(pk, ar.sub(hi[i*p], sp)));
    for(u64 i=ilim1+1;i<=lim;i++) hi[i]=ar.sub(hi[i], ar.mul(pk, ar.sub(lo[x/(i*p)], sp)));
    if(p2<=r){
      for(u64 w=r/p; w>=p; w--){
        u64 d=ar.mul(pk, ar.sub(lo[w], sp));
        u64 vlo=w*p; if(vlo<p2) vlo=p2; u64 vhi=w*p+p-1; if(vhi>r) vhi=r;
        for(u64 v=vlo; v<=vhi; v++) lo[v]=ar.sub(lo[v], d);
      }
    }
    idx++;
    if(verbose && (idx%200000)==0){ double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count(); fprintf(stderr,"[%s] p=%llu (%zu/%zu) %.0fs\n",name,(unsigned long long)p,idx,np,s); }
  }
  return ar.out(hi[1]);
}

// main: parse x, thread count and the task list; sieve the primes up to isqrt(x) once (shared by all
//   tasks); run the tasks on a pool of T threads; print one RES line per task (serialised by a mutex).
//   Exit status 1 only for missing arguments.
int main(int argc,char**argv){
  if(argc<2){ fprintf(stderr,"usage: lucy7 x [threads] [tasks: comma list of c,w,0..7]\n"); return 1; }
  u64 x=strtoull(argv[1],0,10); int T=argc>2?atoi(argv[2]):10;
  std::string tasks = argc>3? argv[3] : "c,w,0,1,2,3,4,5,6,7";
  const u64 Q[8]={4611686018427387847ULL,4611686018427387817ULL,4611686018427387787ULL,4611686018427387761ULL,
                  4611686018427387751ULL,4611686018427387737ULL,4611686018427387733ULL,4611686018427387709ULL};
  u64 r=isqrt(x);
  std::vector<u32> primes; primesieve::generate_primes(r, &primes);
  std::vector<std::string> tl; { size_t s=0; while(s<=tasks.size()){ size_t e=tasks.find(',',s); if(e==std::string::npos) e=tasks.size(); tl.push_back(tasks.substr(s,e-s)); s=e+1; } }
  std::atomic<size_t> next{0}; std::mutex mu;
  auto t0=std::chrono::steady_clock::now();
  auto worker=[&](){
    for(;;){ size_t k=next++; if(k>=tl.size()) return; const std::string& t=tl[k]; u64 val, mod; 
      bool verbose = (k==0);
      if(t=="c"){ ArCount a; val=lucy(x,r,primes,a,"count",verbose); mod=0; }
      else if(t=="w"){ Ar2_64 a; val=lucy(x,r,primes,a,"2^64",verbose); mod=1; }
      else { int j=atoi(t.c_str()); ArMont a(Q[j]); val=lucy(x,r,primes,a,t.c_str(),verbose); mod=Q[j]; }
      double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
      std::lock_guard<std::mutex> g(mu);
      printf("RES %llu %s %llu %llu   # %.1fs\n",(unsigned long long)x,t.c_str(),(unsigned long long)mod,(unsigned long long)val,s); fflush(stdout);
    }
  };
  std::vector<std::thread> th; for(int i=0;i<T;i++) th.emplace_back(worker); for(auto&t:th) t.join();
}
