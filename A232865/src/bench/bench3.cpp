// bench3.cpp -- multi-threaded sieving into u16 gap buffers (the CPU producer's inner loop):
//   usage: bench3 <threads> <sieve_size_KiB> <numbers_per_thread>. Each thread sieves its own
//   sub-range [X + t*L, X + (t+1)*L) near X = 5e16 and stores prime gaps. It reports aggregate
//   numbers/s and the time of the first generate_next_primes call (iterator start-up). Result on the
//   M4 Max: ~3.1e10 numbers/s with 14 threads and a 2 MiB sieve; start-up ~20 ms per iterator, which
//   is why producers sieve whole segments with one iterator.
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <thread>
#include <chrono>
typedef uint64_t u64;
int main(int argc,char**argv){
  int T=atoi(argv[1]); int sz=atoi(argv[2]); u64 L=strtoull(argv[3],0,10); u64 X=50000000000000000ULL;
  primesieve::set_sieve_size(sz);
  std::vector<std::vector<uint16_t>> buf(T, std::vector<uint16_t>(L/30));
  std::vector<u64> cnt(T); std::vector<double> init(T);
  auto t0=std::chrono::steady_clock::now();
  std::vector<std::thread> th;
  for(int t=0;t<T;t++) th.emplace_back([&,t](){
    u64 a=X+t*L, b=a+L; auto s0=std::chrono::steady_clock::now();
    primesieve::iterator it(a, b); it.generate_next_primes();
    init[t]=std::chrono::duration<double>(std::chrono::steady_clock::now()-s0).count();
    u64 prev=a; u64 c=0; uint16_t* g=buf[t].data(); bool done=false;
    for(;;){ for(size_t i=0;i<it.size_;i++){ u64 p=it.primes_[i]; if(p>=b){done=true;break;} g[c++]=(uint16_t)(p-prev); prev=p; } if(done)break; it.generate_next_primes(); }
    cnt[t]=c; });
  for(auto&x:th) x.join();
  double s=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  u64 tot=0; double mi=0; for(int t=0;t<T;t++){tot+=cnt[t]; mi+=init[t];}
  printf("T=%d sz=%d L=%.1e: %.3fs  %.3e num/s  %.3e primes/s  avg first-call %.3fs\n",T,sz,(double)L,s,T*(double)L/s,tot/s,mi/T);
}
