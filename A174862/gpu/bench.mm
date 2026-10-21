// bench.mm — microbenchmark for the Metal sieve design: throughput of random atomic ORs into
// threadgroup memory (32 KB), random atomic ORs into device memory (4/32/256 MB buffers) and random
// byte stores into device memory. Results drove the design of sieve_v3.metal: threadgroup atomics
// (280-450 G/s) are ~10-30x faster than device atomics (7-26 G/s), so most crossing-off happens in
// threadgroup memory; only primes too large for a block use device atomics.
// build: clang++ -O2 -std=c++17 -fobjc-arc bench.mm -framework Metal -framework Foundation -o bench
#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#include <cstdio>
#include <chrono>

static const char* src = R"(
#include <metal_stdlib>
using namespace metal;
kernel void dev_or(device atomic_uint* buf [[buffer(0)]], constant uint& mask [[buffer(1)]],
                   constant uint& iters [[buffer(2)]], uint gid [[thread_position_in_grid]]) {
  uint h = gid * 2654435761u + 12345u;
  for (uint i = 0; i < iters; i++) {
    h = h * 1664525u + 1013904223u;
    uint x = h ^ (h >> 15);
    atomic_fetch_or_explicit(&buf[(x >> 5) & mask], 1u << (x & 31), memory_order_relaxed);
  }
}
kernel void dev_store(device uchar* buf [[buffer(0)]], constant uint& mask [[buffer(1)]],
                   constant uint& iters [[buffer(2)]], uint gid [[thread_position_in_grid]]) {
  uint h = gid * 2654435761u + 12345u;
  for (uint i = 0; i < iters; i++) {
    h = h * 1664525u + 1013904223u;
    uint x = h ^ (h >> 15);
    buf[x & (mask * 4 + 3)] = 1;
  }
}
kernel void tg_or(device uint* out [[buffer(0)]], constant uint& mask [[buffer(1)]],
                  constant uint& iters [[buffer(2)]], uint gid [[thread_position_in_grid]],
                  uint lid [[thread_index_in_threadgroup]], uint tgs [[threads_per_threadgroup]]) {
  threadgroup atomic_uint sh[8192];
  for (uint i = lid; i < 8192; i += tgs) atomic_store_explicit(&sh[i], 0u, memory_order_relaxed);
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint h = gid * 2654435761u + 12345u;
  for (uint i = 0; i < iters; i++) {
    h = h * 1664525u + 1013904223u;
    uint x = h ^ (h >> 15);
    atomic_fetch_or_explicit(&sh[(x >> 5) & 8191], 1u << (x & 31), memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  if (lid == 0) out[gid / tgs] = atomic_load_explicit(&sh[gid & 8191], memory_order_relaxed);
}
)";

int main() {
  @autoreleasepool {
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    printf("%s\n", [[dev name] UTF8String]);
    NSError* err = nil;
    id<MTLLibrary> lib = [dev newLibraryWithSource:[NSString stringWithUTF8String:src] options:nil error:&err];
    if (!lib) { printf("compile error %s\n", [[err description] UTF8String]); return 1; }
    id<MTLCommandQueue> q = [dev newCommandQueue];
    for (NSString* kn in @[@"tg_or", @"dev_or", @"dev_store"]) {
      id<MTLComputePipelineState> ps = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:kn] error:&err];
      for (uint32_t words : {1u << 20, 1u << 23, 1u << 26}) {   // 4MB, 32MB, 256MB
        if ([kn isEqualToString:@"tg_or"] && words != (1u << 20)) continue;
        id<MTLBuffer> buf = [dev newBufferWithLength:(size_t)words * 4 options:MTLResourceStorageModePrivate];
        uint32_t mask = words - 1, iters = 256;
        size_t nthreads = 1 << 22;
        double best = 1e9;
        for (int rep = 0; rep < 3; rep++) {
          id<MTLCommandBuffer> cb = [q commandBuffer];
          id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
          [e setComputePipelineState:ps];
          [e setBuffer:buf offset:0 atIndex:0];
          [e setBytes:&mask length:4 atIndex:1];
          [e setBytes:&iters length:4 atIndex:2];
          [e dispatchThreads:MTLSizeMake(nthreads, 1, 1) threadsPerThreadgroup:MTLSizeMake(1024, 1, 1)];
          [e endEncoding];
          auto t0 = std::chrono::steady_clock::now();
          [cb commit]; [cb waitUntilCompleted];
          double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
          if (s < best) best = s;
        }
        printf("%-10s buffer %6.1f MB : %.2f Gops/s\n", [kn UTF8String], words * 4.0 / 1048576, nthreads * (double)iters / best / 1e9);
      }
    }
  }
  return 0;
}
