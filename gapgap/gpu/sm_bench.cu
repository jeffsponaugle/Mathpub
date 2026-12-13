// sm_bench.cu -- what CUDASieve's small-prime kernel (bigSieveSm) costs as a function of the
// number of primes it is given.   sm_bench BOTTOM ITERS KB
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cuda_runtime.h>
#include "CUDASieve/cudasieve.hpp"
#include "CUDASieve/global.cuh"
#include "CUDASieve/primelist.cuh"

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int main(int argc, char** argv) {
    if (argc < 4) return 2;
    uint64_t bottom = strtoull(argv[1], nullptr, 10) & ~63ull;
    const uint32_t iters = (uint32_t)atoi(argv[2]), kb = (uint32_t)atoi(argv[3]);
    const uint32_t sieveKB = 32, blocksSm = kb / sieveKB;
    const uint64_t span = (uint64_t)kb << 14;
    const size_t wordsPerIter = (size_t)kb * 256;
    uint32_t n = 0;
    uint32_t* d_list = PrimeList::getSievingPrimes(2000000, n, 1);
    uint32_t* d_out = nullptr;
    cudaMalloc(&d_out, (size_t)iters * wordsPerIter * 4);
    const uint32_t chunk = 8192 / blocksSm;
    static const uint32_t Ss[] = {2048, 4096, 8192, 16384, 32768, 65536};
    for (uint32_t S : Ss) {
        double best = 1e9;
        for (int rep = 0; rep < 3; rep++) {
            cudaMemset(d_out, 0, (size_t)iters * wordsPerIter * 4);
            cudaDeviceSynchronize();
            const double t0 = now();
            for (uint32_t it = 0; it < iters; it += chunk) {
                const uint32_t k = iters - it < chunk ? iters - it : chunk;
                device::bigSieveSm<<<k * blocksSm, 256, (sieveKB << 10)>>>(d_list, d_out + (size_t)it * wordsPerIter, bottom + (uint64_t)it * span, sieveKB, S);
            }
            cudaDeviceSynchronize();
            const double dt = now() - t0;
            if (dt < best) best = dt;
        }
        printf("bigSieveSm with the first %5u primes at %.3g: %.3f s per 1e11%s\n", S, (double)bottom, best / iters * (1e11 / (double)span),
               cudaGetLastError() == cudaSuccess ? "" : "  CUDA ERROR");
    }
    return 0;
}
