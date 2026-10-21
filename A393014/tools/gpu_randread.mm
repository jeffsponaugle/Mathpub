// randread.mm - random-read throughput of the GPU: each thread does R reads of W bytes (W/8 ulongs)
// at pseudo-random offsets (aligned to A bytes) in a 1 GiB buffer.
// Calibration aid for the v2 table layout (Apple GPUs fetch random data by 64-byte line).
// build: clang++ -O2 -std=c++17 -fobjc-arc tools/gpu_randread.mm -framework Metal -framework Foundation -o randread
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <chrono>
#include <cstdio>

static const char* kSrc = R"(
#include <metal_stdlib>
using namespace metal;
struct Args { ulong nWords; uint reads; uint words; uint alignWords; };
kernel void rr(device const ulong* buf [[buffer(0)]], constant Args& a [[buffer(1)]],
               device ulong* out [[buffer(2)]], uint gid [[thread_position_in_grid]]) {
  ulong x = (ulong)gid * 0x9E3779B97F4A7C15ul + 12345;
  ulong acc = 0;
  ulong slots = (a.nWords - 64) / a.alignWords;
  for (uint r = 0; r < a.reads; r++) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdul; x ^= x >> 33;
    ulong base = (x % slots) * a.alignWords;
    for (uint w = 0; w < a.words; w++) acc += buf[base + w];
  }
  if (acc == 0x123456789ul) out[0] = acc;
}
)";

struct Args { uint64_t nWords; uint32_t reads, words, alignWords; };

int main() {
  @autoreleasepool {
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    NSError* err = nil;
    id<MTLLibrary> lib = [dev newLibraryWithSource:[NSString stringWithUTF8String:kSrc] options:nil error:&err];
    if (!lib) { printf("compile: %s\n", err.localizedDescription.UTF8String); return 1; }
    id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"rr"] error:&err];
    const size_t bytes = (size_t)1 << 30;
    id<MTLBuffer> buf = [dev newBufferWithLength:bytes options:MTLResourceStorageModePrivate];
    id<MTLBuffer> out = [dev newBufferWithLength:64 options:MTLResourceStorageModeShared];
    id<MTLCommandQueue> q = [dev newCommandQueue];
    // fill the buffer (blit) so pages are resident
    { id<MTLCommandBuffer> cb = [q commandBuffer]; id<MTLBlitCommandEncoder> b = [cb blitCommandEncoder];
      [b fillBuffer:buf range:NSMakeRange(0, bytes) value:1]; [b endEncoding]; [cb commit]; [cb waitUntilCompleted]; }
    struct Cfg { const char* name; uint32_t words, alignWords; };
    Cfg cfgs[] = {{"8B aligned", 1, 1}, {"16B aligned 16", 2, 2}, {"32B aligned 32", 4, 4}, {"32B aligned 8 (straddles)", 4, 1},
                  {"64B aligned 64", 8, 8}, {"64B aligned 8", 8, 1}, {"128B aligned 128", 16, 16}};
    const uint32_t threads = 1u << 20, reads = 64;
    for (auto& c : cfgs) {
      Args a{bytes / 8, reads, c.words, c.alignWords};
      double best = 1e9;
      for (int rep = 0; rep < 3; rep++) {
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
        [e setComputePipelineState:pso];
        [e setBuffer:buf offset:0 atIndex:0];
        [e setBytes:&a length:sizeof a atIndex:1];
        [e setBuffer:out offset:0 atIndex:2];
        [e dispatchThreads:MTLSizeMake(threads, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [e endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        best = std::min(best, cb.GPUEndTime - cb.GPUStartTime);
      }
      double n = (double)threads * reads;
      printf("%-28s %6.2f G reads/s  %6.1f GB/s useful\n", c.name, n / best / 1e9, n * c.words * 8 / best / 1e9);
    }
  }
  return 0;
}
