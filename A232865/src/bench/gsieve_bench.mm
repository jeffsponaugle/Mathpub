// gsieve_bench.mm -- first GPU (Metal) segmented-sieve prototype; superseded by the kernels in a232865.mm.
//   usage: gsieve_bench <A> <N> <Q1> <reps>: sieve [A, A+N) (odd-only bitmap, bit = 1 composite). Prints
//   the time of the large-prime (device atomics) and small-prime (threadgroup tiles) phases and checks
//   the prime count against primesieve::count_primes.
//   Kernels: residues (A+1 mod q), sieve_large (one thread per prime, atomic OR into device memory),
//   sieve_small (32 KB tile, pattern 3..13, then one thread per small prime).
//   Findings that shaped the production kernels: device atomics are memory-bound unless the bitmap
//   fits in the GPU's last-level cache (use smaller chunks), and one-thread-per-prime in the tiles is
//   badly load-imbalanced (fixed later with balanced work items).
#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#include <primesieve.hpp>
#include <cstdio>
#include <vector>
#include <chrono>
typedef uint64_t u64; typedef uint32_t u32;
static const char* src = R"MSL(
#include <metal_stdlib>
using namespace metal;
constant uint TILE_WORDS = 8192;           // 32 KB
constant uint TILE_BITS = TILE_WORDS * 32; // 262144 bits = 524288 numbers
kernel void residues(device const uint* primes [[buffer(0)]], device uint* r0 [[buffer(1)]],
                     constant ulong& A [[buffer(2)]], constant uint& np [[buffer(3)]], uint tid [[thread_position_in_grid]]) {
  if (tid >= np) return;
  ulong q = primes[tid];
  r0[tid] = (uint)((A + 1) % q);
}
kernel void sieve_large(device const uint* primes [[buffer(0)]], device const uint* r0 [[buffer(1)]],
                        device atomic_uint* bits [[buffer(2)]], constant ulong& A [[buffer(3)]],
                        constant uint& nbits [[buffer(4)]], constant uint& lo [[buffer(5)]], constant uint& hi [[buffer(6)]],
                        uint tid [[thread_position_in_grid]]) {
  uint idx = lo + tid; if (idx >= hi) return;
  uint q = primes[idx];
  uint r = r0[idx];
  uint d = (r == 0) ? 0 : q - r;          // A+1+d is a multiple of q
  if (d & 1) d += q;                       // make it an odd multiple (A+1 odd)
  ulong j = A + 1 + d; ulong q2 = (ulong)q * q;
  uint i;
  if (j < q2) i = (uint)((q2 - A - 1) >> 1); else i = d >> 1;
  for (; i < nbits; i += q) atomic_fetch_or_explicit(&bits[i >> 5], 1u << (i & 31), memory_order_relaxed);
}
kernel void sieve_small(device const uint* primes [[buffer(0)]], device const uint* r0 [[buffer(1)]],
                        device uint* bits [[buffer(2)]], constant ulong& A [[buffer(3)]],
                        constant uint& nbits [[buffer(4)]], constant uint& lo [[buffer(5)]], constant uint& hi [[buffer(6)]],
                        device const uint* pat [[buffer(7)]],
                        uint tg [[threadgroup_position_in_grid]], uint lid [[thread_position_in_threadgroup]],
                        uint tgs [[threads_per_threadgroup]]) {
  threadgroup atomic_uint tile[TILE_WORDS];
  uint bit0 = tg * TILE_BITS;
  // presieve 3,5,7,11,13 : pattern index of bit i is ((A/2) + bit0 + i) mod 15015  (number = A+1+2i => (n-1)/2 = A/2 + i)
  uint phase = (uint)(((A >> 1) + bit0) % 15015ul);
  for (uint w = lid; w < TILE_WORDS; w += tgs) {
    uint s = phase + 32 * w; s %= 15015u;
    uint wi = s >> 5, sh = s & 31;
    uint v = pat[wi] >> sh; if (sh) v |= pat[wi + 1] << (32 - sh);
    atomic_store_explicit(&tile[w], v, memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint idx = lo + lid; idx < hi; idx += tgs) {
    uint q = primes[idx];
    uint r = (uint)(((ulong)r0[idx] + (2ul * bit0) % q) % q);   // (A+1+2*bit0) mod q
    uint d = (r == 0) ? 0 : q - r;
    if (d & 1) d += q;
    for (uint i = d >> 1; i < TILE_BITS; i += q) atomic_fetch_or_explicit(&tile[i >> 5], 1u << (i & 31), memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint wbase = bit0 >> 5;
  for (uint w = lid; w < TILE_WORDS; w += tgs) {
    if (((wbase + w) << 5) < nbits) bits[wbase + w] |= atomic_load_explicit(&tile[w], memory_order_relaxed);
  }
}
)MSL";
int main(int argc,char**argv){ @autoreleasepool {
  u64 A = argc>1? strtoull(argv[1],0,10) : 50000000000000000ULL; A &= ~1ULL;
  u64 N = argc>2? strtoull(argv[2],0,10) : (1ULL<<32);
  u32 Q1 = argc>3? atoi(argv[3]) : 32768;
  int reps = argc>4? atoi(argv[4]) : 3;
  u32 nbits = (u32)(N/2);
  std::vector<u32> pr; primesieve::generate_primes(17, (u64)sqrtl((long double)(A+N))+1, &pr);
  u32 np = pr.size(); u32 nsmall = 0; while(nsmall<np && pr[nsmall]<Q1) nsmall++;
  // pattern for 3,5,7,11,13 over 15015 bits (+64 spare)
  std::vector<u32> pat((15015+64)/32+2,0);
  for(u32 k=0;k<15015+64;k++){ u64 n=2*(u64)k+1; if(n%3==0||n%5==0||n%7==0||n%11==0||n%13==0) pat[k>>5]|=1u<<(k&31); }
  id<MTLDevice> dev=MTLCreateSystemDefaultDevice(); NSError* err=nil;
  id<MTLLibrary> lib=[dev newLibraryWithSource:[NSString stringWithUTF8String:src] options:[MTLCompileOptions new] error:&err];
  if(!lib){ printf("%s\n",[[err description] UTF8String]); return 1; }
  id<MTLComputePipelineState> pR=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"residues"] error:&err];
  id<MTLComputePipelineState> pL=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"sieve_large"] error:&err];
  id<MTLComputePipelineState> pS=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"sieve_small"] error:&err];
  id<MTLBuffer> bP=[dev newBufferWithBytes:pr.data() length:pr.size()*4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> bR=[dev newBufferWithLength:pr.size()*4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> bB=[dev newBufferWithLength:(nbits/32+8192)*4 options:MTLResourceStorageModeShared];
  id<MTLBuffer> bPat=[dev newBufferWithBytes:pat.data() length:pat.size()*4 options:MTLResourceStorageModeShared];
  id<MTLCommandQueue> q=[dev newCommandQueue];
  u32 ntiles=(nbits+262143)/262144;
  for(int rep=0;rep<reps;rep++){
    memset([bB contents],0,(nbits/32+8192)*4);
    auto t0=std::chrono::steady_clock::now();
    id<MTLCommandBuffer> cb=[q commandBuffer];
    double tl=0, ts=0;
    { id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder]; [e setComputePipelineState:pR];
      [e setBuffer:bP offset:0 atIndex:0]; [e setBuffer:bR offset:0 atIndex:1]; [e setBytes:&A length:8 atIndex:2]; [e setBytes:&np length:4 atIndex:3];
      [e dispatchThreads:MTLSizeMake(np,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; [e endEncoding]; }
    { id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder]; [e setComputePipelineState:pL]; u32 lo=nsmall, hi=np;
      [e setBuffer:bP offset:0 atIndex:0]; [e setBuffer:bR offset:0 atIndex:1]; [e setBuffer:bB offset:0 atIndex:2]; [e setBytes:&A length:8 atIndex:3];
      [e setBytes:&nbits length:4 atIndex:4]; [e setBytes:&lo length:4 atIndex:5]; [e setBytes:&hi length:4 atIndex:6];
      [e dispatchThreads:MTLSizeMake(hi-lo,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; [e endEncoding]; }
    [cb commit]; [cb waitUntilCompleted];
    auto t1=std::chrono::steady_clock::now(); tl=std::chrono::duration<double>(t1-t0).count();
    cb=[q commandBuffer];
    { id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder]; [e setComputePipelineState:pS]; u32 lo=0, hi=nsmall;
      [e setBuffer:bP offset:0 atIndex:0]; [e setBuffer:bR offset:0 atIndex:1]; [e setBuffer:bB offset:0 atIndex:2]; [e setBytes:&A length:8 atIndex:3];
      [e setBytes:&nbits length:4 atIndex:4]; [e setBytes:&lo length:4 atIndex:5]; [e setBytes:&hi length:4 atIndex:6]; [e setBuffer:bPat offset:0 atIndex:7];
      [e dispatchThreadgroups:MTLSizeMake(ntiles,1,1) threadsPerThreadgroup:MTLSizeMake(1024,1,1)]; [e endEncoding]; }
    [cb commit]; [cb waitUntilCompleted];
    auto t2=std::chrono::steady_clock::now(); ts=std::chrono::duration<double>(t2-t1).count();
    // count unmarked bits in [0,nbits)
    const u32* b=(const u32*)[bB contents]; u64 cnt=0; u32 nw=nbits/32;
    for(u32 w=0;w<nw;w++) cnt+=32-__builtin_popcount(b[w]);
    double tot=tl+ts;
    u64 ref = (rep==0)? primesieve::count_primes(A+1, A+N-1) : 0;
    printf("Q1=%u N=%.2e: large %.3fs small %.3fs total %.3fs -> %.3e num/s  count=%llu %s\n",Q1,(double)N,tl,ts,tot,N/tot,(unsigned long long)cnt, rep==0? (cnt==ref?"(matches primesieve)":"(MISMATCH)"):"");
    if(rep==0 && cnt!=ref) printf("  primesieve=%llu\n",(unsigned long long)ref);
  }
}}
