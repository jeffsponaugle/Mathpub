// Metal microbenchmark: atomic scatter of keys into B buckets.
#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#include <stdio.h>
static const char *src =
"#include <metal_stdlib>\n"
"using namespace metal;\n"
"inline uint mix(uint x){ x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }\n"
"kernel void scat(device atomic_uint *cnt [[buffer(0)]], device uint *data [[buffer(1)]],\n"
"                 constant uint &shift [[buffer(2)]], constant uint &cap [[buffer(3)]], constant uint &per [[buffer(4)]],\n"
"                 uint gid [[thread_position_in_grid]]) {\n"
"  for (uint r = 0; r < per; r++) {\n"
"    uint k = mix(gid * per + r);\n"
"    uint b = k >> shift;\n"
"    uint pos = atomic_fetch_add_explicit(&cnt[b], 1u, memory_order_relaxed);\n"
"    if (pos < cap) data[(ulong)b * cap + pos] = k;\n"
"  }\n"
"}\n"
"kernel void gen_only(device uint *out [[buffer(0)]], constant uint &per [[buffer(4)]], uint gid [[thread_position_in_grid]]) {\n"
"  uint acc = 0; for (uint r = 0; r < per; r++) acc += mix(gid * per + r); out[gid] = acc; }\n";

int main() {
  @autoreleasepool {
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    printf("device: %s\n", dev.name.UTF8String);
    NSError *err = nil;
    id<MTLLibrary> lib = [dev newLibraryWithSource:[NSString stringWithUTF8String:src] options:nil error:&err];
    if (!lib) { printf("compile error: %s\n", err.localizedDescription.UTF8String); return 1; }
    id<MTLComputePipelineState> ps = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"scat"] error:&err];
    id<MTLComputePipelineState> pg = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"gen_only"] error:&err];
    id<MTLCommandQueue> q = [dev newCommandQueue];
    const uint64_t N = 1ull << 28;   // elements
    const uint per = 8;
    const uint threads = (uint)(N / per);
    for (int bb = 8; bb <= 20; bb += 2) {
      uint B = 1u << bb, shift = 32 - bb, cap = (uint)(N / B + N / B / 4 + 64);
      id<MTLBuffer> cnt = [dev newBufferWithLength:B * 4 options:MTLResourceStorageModeShared];
      id<MTLBuffer> data = [dev newBufferWithLength:(uint64_t)B * cap * 4 options:MTLResourceStorageModePrivate];
      double best = 1e9;
      for (int rep = 0; rep < 4; rep++) {
        memset(cnt.contents, 0, B * 4);
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
        [e setComputePipelineState:ps];
        [e setBuffer:cnt offset:0 atIndex:0]; [e setBuffer:data offset:0 atIndex:1];
        [e setBytes:&shift length:4 atIndex:2]; [e setBytes:&cap length:4 atIndex:3]; [e setBytes:&per length:4 atIndex:4];
        [e dispatchThreads:MTLSizeMake(threads, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
        double t = cb.GPUEndTime - cb.GPUStartTime; if (rep && t < best) best = t;
      }
      printf("B=2^%-2d  %.2f G elem/s\n", bb, N / best / 1e9);
    }
    {
      id<MTLBuffer> out = [dev newBufferWithLength:threads * 4 options:MTLResourceStorageModePrivate];
      double best = 1e9;
      for (int rep = 0; rep < 4; rep++) {
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
        [e setComputePipelineState:pg]; [e setBuffer:out offset:0 atIndex:0]; [e setBytes:&per length:4 atIndex:4];
        [e dispatchThreads:MTLSizeMake(threads, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
        double t = cb.GPUEndTime - cb.GPUStartTime; if (rep && t < best) best = t;
      }
      printf("hash only (no scatter): %.2f G elem/s\n", N / best / 1e9);
    }
  }
  return 0;
}
