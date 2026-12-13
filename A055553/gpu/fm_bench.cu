// fm_bench.cu -- benchmark of the base-2 Fermat filter on CUDA.
// Each thread tests one candidate R (odd, < 2^64): 2^(P*R-1) == 1 (mod R),
// with 64-bit Montgomery arithmetic.
// build: nvcc -O3 [-arch=sm_86] -o fm_bench fm_bench.cu
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <chrono>
#include <cuda_runtime.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef unsigned __int128 u128;

__host__ __device__ static inline u64 inv64(u64 n) { u64 x = (3 * n) ^ 2; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; return x; }
__host__ __device__ static inline u64 mulhi64(u64 a, u64 b) {
#ifdef __CUDA_ARCH__
    return __umul64hi(a, b);
#else
    return (u64)(((u128)a * b) >> 64);
#endif
}
__host__ __device__ static inline u64 mont64(u64 a, u64 b, u64 n, u64 ni) {
    u64 tl = a * b, th = mulhi64(a, b);
    u64 m = tl * ni;
    u64 mh = mulhi64(m, n);
    return th >= mh ? th - mh : th - mh + n;
}
// 2^E == 1 mod R ?   E = (Ehi, Elo)
__host__ __device__ static inline int fermat2(u64 R, u64 Elo, u64 Ehi) {
    u64 ni = inv64(R);
    u64 one = (0 - R) % R;
    u64 x = one + one; if (x < one || x >= R) x -= R;
    int top = Ehi ? 127 - __builtin_clzll(Ehi) : 63 - __builtin_clzll(Elo);
    for (int i = top - 1; i >= 0; i--) {
        x = mont64(x, x, R, ni);
        u64 bit = i >= 64 ? (Ehi >> (i - 64)) & 1 : (Elo >> i) & 1;
        if (bit) { u64 y = x + x; if (y < x || y >= R) y -= R; x = y; }
    }
    return x == one;
}
struct FJob { u64 Plo, Phi, R0, L; };
__global__ void fm_kernel(const FJob *jobs, u32 nj, u32 per, u32 *npass) {
    u32 t = blockIdx.x * blockDim.x + threadIdx.x;
    u32 j = t / per; if (j >= nj) return;
    u64 R = jobs[j].R0 + (u64)(t % per) * jobs[j].L;
    // E = P*R - 1 (P < 2^64 here)
    u64 lo = jobs[j].Plo * R, hi = __umul64hi(jobs[j].Plo, R);
    if (lo == 0) hi--; lo--;
    if (fermat2(R, lo, hi)) atomicAdd(npass, 1u);
}
static u64 rng = 0x9E3779B97F4A7C15ull;
static u64 rnd() { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at line %d\n", cudaGetErrorString(e_), __LINE__); return 1; } } while (0)
int main(int argc, char **argv) {
    u32 nj = argc > 1 ? atoi(argv[1]) : 100000; u32 per = argc > 2 ? atoi(argv[2]) : 256; int dev = argc > 3 ? atoi(argv[3]) : 0;
    std::vector<FJob> jobs(nj);
    for (u32 j = 0; j < nj; j++) { jobs[j].Plo = 10000000000ull + rnd() % 1000000000000ull; jobs[j].Phi = 0; jobs[j].L = (100000000 + rnd() % 900000000) & ~1ull; jobs[j].R0 = (1000000000000ull + rnd() % 100000000000000ull) | 1; }
    // include a few true Carmichael numbers as R with P = 1-like check: R = 561*... use P=1, R=Carmichael -> must pass
    jobs[0].Plo = 1; jobs[0].R0 = 9746347772161ull; jobs[0].L = 0; // 9746347772161 is Carmichael: every thread of job 0 passes
    CK(cudaSetDevice(dev));
    FJob *d_jobs; u32 *d_np; CK(cudaMalloc(&d_jobs, nj * sizeof(FJob))); CK(cudaMemcpy(d_jobs, jobs.data(), nj * sizeof(FJob), cudaMemcpyHostToDevice)); CK(cudaMalloc(&d_np, 4));
    cudaDeviceProp prop; cudaGetDeviceProperties(&prop, dev); fprintf(stderr, "GPU: %s\n", prop.name);
    u64 total = (u64)nj * per;
    for (int rep = 0; rep < 3; rep++) {
        CK(cudaMemset(d_np, 0, 4)); CK(cudaDeviceSynchronize());
        auto g1 = std::chrono::steady_clock::now();
        fm_kernel<<<(u32)((total + 255) / 256), 256>>>(d_jobs, nj, per, d_np);
        CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
        auto g2 = std::chrono::steady_clock::now();
        double gs = std::chrono::duration<double>(g2 - g1).count();
        u32 np; CK(cudaMemcpy(&np, d_np, 4, cudaMemcpyDeviceToHost));
        fprintf(stderr, "GPU run %d: %llu tests in %.4fs = %.1f M tests/s, passes %u (expect >= %u)\n", rep, (unsigned long long)total, gs, total / gs / 1e6, np, per);
    }
    // host single-core rate
    auto h1 = std::chrono::steady_clock::now(); u32 hp = 0; u32 hn = 200000;
    for (u32 i = 0; i < hn; i++) { u32 j = 1 + i % (nj - 1); u64 R = jobs[j].R0 + (u64)(i % per) * jobs[j].L; u128 E = (u128)jobs[j].Plo * R - 1; hp += fermat2(R, (u64)E, (u64)(E >> 64)); }
    auto h2 = std::chrono::steady_clock::now();
    fprintf(stderr, "host: %.2f M tests/s on one core (passes %u)\n", hn / std::chrono::duration<double>(h2 - h1).count() / 1e6, hp);
    return 0;
}
