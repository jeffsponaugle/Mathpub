// gpu_probe.cu -- how fast does CUDASieve deliver the list of primes of a segment on the device?
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#include "CUDASieve/cudasieve.hpp"

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char** argv) {
    uint64_t bottom = argc > 1 ? strtoull(argv[1], 0, 10) : 1000000000000000ULL;
    uint64_t span = argc > 2 ? strtoull(argv[2], 0, 10) : (1ULL << 32);
    int reps = argc > 3 ? atoi(argv[3]) : 6;
    double tot = 0;
    uint64_t totn = 0;
    for (int r = 0; r < reps; r++) {
        double t0 = now();
        size_t n = 0;
        uint64_t* d = CudaSieve::getDevicePrimes(bottom, bottom + span, n);
        cudaDeviceSynchronize();
        double t1 = now();
        uint64_t first = 0, last = 0;
        if (d && n) {
            cudaMemcpy(&first, d, 8, cudaMemcpyDeviceToHost);
            cudaMemcpy(&last, d + n - 1, 8, cudaMemcpyDeviceToHost);
        }
        printf("[%llu, +%llu]: %zu primes, first %llu last %llu, %.1f ms => %.3g integers/s\n",
               (unsigned long long)bottom, (unsigned long long)span, n, (unsigned long long)first,
               (unsigned long long)last, (t1 - t0) * 1e3, (double)span / (t1 - t0));
        if (r > 0) { tot += t1 - t0; totn += n; }
        cudaFree(d);
        bottom += span;
    }
    if (reps > 1) printf("steady state: %.3g integers/s, %.3g primes/s\n", (double)span * (reps - 1) / tot, (double)totn / tot);
    return 0;
}
