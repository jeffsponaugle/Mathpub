// bench2.cpp -- compare ways of getting primes out of primesieve near 5e16 (single thread):
//   primesieve::iterator (with stop hint), generate_primes() into a vector, and count_primes().
//   usage: bench2 <sieve_size_KiB>. Result: the iterator is fastest (~10-12 ns/prime with a 2-8 MiB
//   sieve); generate_primes is ~30% slower. The production code uses iterator.generate_next_primes().
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <chrono>
typedef uint64_t u64;
int main(int argc,char**argv){
  u64 start = 50000000000000000ULL; u64 len = 4000000000ULL;
  int sz = argc>1?atoi(argv[1]):2048;
  primesieve::set_sieve_size(sz);
  { auto t0=std::chrono::steady_clock::now(); primesieve::iterator it(start, start+len); u64 c=0,x=0; for(;;){u64 p=it.next_prime(); if(p>start+len)break; c++; x^=p;} auto t1=std::chrono::steady_clock::now(); double s=std::chrono::duration<double>(t1-t0).count(); printf("iterator(stop_hint) sz=%d: %llu primes %.3fs %.2f ns/prime %.3f ns/num (x=%llx)\n",sz,(unsigned long long)c,s,s*1e9/c,s*1e9/len,(unsigned long long)x);}
  { auto t0=std::chrono::steady_clock::now(); std::vector<u64> v; u64 c=0,x=0; u64 step=500000000ULL; for(u64 a=start;a<start+len;a+=step){ v.clear(); primesieve::generate_primes(a, a+step-1, &v); c+=v.size(); for(u64 p: v) x^=p; } auto t1=std::chrono::steady_clock::now(); double s=std::chrono::duration<double>(t1-t0).count(); printf("generate_primes sz=%d: %llu primes %.3fs %.2f ns/prime %.3f ns/num (x=%llx)\n",sz,(unsigned long long)c,s,s*1e9/c,s*1e9/len,(unsigned long long)x);}
  { auto t0=std::chrono::steady_clock::now(); u64 c=primesieve::count_primes(start,start+len); auto t1=std::chrono::steady_clock::now(); double s=std::chrono::duration<double>(t1-t0).count(); printf("count_primes sz=%d threads=%d: %llu primes %.3fs %.2f ns/prime\n",sz,primesieve::get_num_threads(),(unsigned long long)c,s,s*1e9/c);}
}
