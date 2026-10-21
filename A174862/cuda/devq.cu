// devq.cu — print the CUDA device properties that matter for sizing the sieve (SM count, clock,
// shared memory per block / opt-in / per SM, L2, unified memory). GB10 (DGX Spark): 48 SMs at
// 2.42 GHz, 48 KB smem/block by default, 99 KB opt-in, 24 MB L2.
// build: nvcc -O2 -o devq devq.cu
#include <cstdio>
#include <cuda_runtime.h>
int main() {
  cudaDeviceProp p; cudaGetDeviceProperties(&p, 0);
  int clk = 0;
  cudaDeviceGetAttribute(&clk, cudaDevAttrClockRate, 0);
  printf("%s cc %d.%d SMs %d clock %.2f GHz\n", p.name, p.major, p.minor, p.multiProcessorCount, clk / 1e6);
  printf("smem/block %zu KB, smem/block optin %zu KB, smem/SM %zu KB, regs/SM %d, L2 %d MB, maxThr/blk %d\n",
         p.sharedMemPerBlock / 1024, p.sharedMemPerBlockOptin / 1024, p.sharedMemPerMultiprocessor / 1024,
         p.regsPerMultiprocessor, p.l2CacheSize >> 20, p.maxThreadsPerBlock);
  printf("integrated %d, managed %d, concurrentManaged %d, pageableMemAccess %d\n", p.integrated, p.managedMemory,
         p.concurrentManagedAccess, p.pageableMemoryAccess);
  return 0;
}
