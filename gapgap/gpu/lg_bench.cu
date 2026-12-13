// lg_bench.cu -- timing and bit-identity of variants of CUDASieve's large-prime kernel (odd-only
// bitmap, as in production).
//   lg_bench BOTTOM ITERS KB CUTOFF MODE [K]
//   MODE: base     CUDASieve's kernel (countdown in away[], one thread per prime)
//         scandec  only its countdown, nothing ever hits (what the scan alone costs)
//         scanro   only a read of away[], nothing ever hits
//         abs      absolute pass number in away[], one thread per prime
//         wide     absolute pass number, K primes per thread, each lane skips to its next hit
//         wide8    the same, away[] read eight bytes at a time (K a multiple of 4)
//         dense    CUDASieve's kernel for the primes with 6p <= span only
//         bucket   those, and time-ordered buckets for the larger primes (one counter update per entry)
//         bucketb  the same with one counter update per block and target bucket
//         bucketonly, bucketbonly   the bucket kernel alone (timing)
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <cuda_runtime.h>
#include <primesieve.hpp>

__constant__ uint8_t wheel30Inc_c[8] = {6, 4, 2, 4, 2, 4, 6, 2};

__global__ void lgBase(const uint32_t* primeList, uint32_t* next, uint16_t* away, uint32_t* sieve, uint32_t bigSieveBits,
                       uint32_t primeListLength, uint32_t log2Span, uint32_t cutoff) {
    uint64_t i = cutoff + threadIdx.x + (uint64_t)blockIdx.x * blockDim.x;
    if (i < primeListLength) {
        if (away[i] != 0) away[i]--;
        else {
            uint64_t p = primeList[i];
            uint64_t n = next[i];
            uint64_t off = n >> 3;
            n &= 7;
            for (; off < (bigSieveBits << 1); n = (n + 1) & 7) {
                uint32_t idx = off >> 6;
                uint16_t sidx = (off & 63) >> 1;
                atomicOr(&sieve[idx], (1ul << sidx));
                off += p * wheel30Inc_c[n];
            }
            n |= (off & (2 * bigSieveBits - 1)) << 3;
            next[i] = n;
            away[i] = (off >> log2Span) - 1;
        }
    }
}

__global__ void lgScanDec(uint16_t* away, uint32_t primeListLength, uint32_t cutoff) {
    uint64_t i = cutoff + threadIdx.x + (uint64_t)blockIdx.x * blockDim.x;
    if (i < primeListLength) {
        if (away[i] != 0) away[i]--;
    }
}

__global__ void lgScanRo(const uint16_t* away, uint32_t* sieve, uint32_t primeListLength, uint32_t cutoff, uint32_t iter) {
    uint64_t i = cutoff + threadIdx.x + (uint64_t)blockIdx.x * blockDim.x;
    if (i < primeListLength) {
        if (away[i] == (uint16_t)iter) atomicOr(&sieve[0], 1u);
    }
}

__global__ void lgAbs(const uint32_t* primeList, uint32_t* next, uint16_t* away, uint32_t* sieve, uint32_t bigSieveBits,
                      uint32_t primeListLength, uint32_t log2Span, uint32_t cutoff, uint32_t iter) {
    uint64_t i = cutoff + threadIdx.x + (uint64_t)blockIdx.x * blockDim.x;
    if (i >= primeListLength) return;
    if (away[i] != (uint16_t)iter) return;
    uint64_t p = primeList[i];
    uint64_t n = next[i];
    uint64_t off = n >> 3;
    n &= 7;
    const uint64_t span = (uint64_t)bigSieveBits << 1;
    for (; off < span; n = (n + 1) & 7) {
        atomicOr(&sieve[off >> 6], 1u << ((off & 63) >> 1));
        off += p * wheel30Inc_c[n];
    }
    next[i] = (uint32_t)(n | ((off & (span - 1)) << 3));
    away[i] = (uint16_t)(iter + (uint32_t)(off >> log2Span));
}

__global__ void lgWide(const uint32_t* primeList, uint32_t* next, uint16_t* away, uint32_t* sieve, uint32_t bigSieveBits,
                       uint32_t primeListLength, uint32_t log2Span, uint32_t cutoff, uint32_t iter, uint32_t K) {
    uint64_t i = cutoff + (threadIdx.x + (uint64_t)blockIdx.x * blockDim.x) * K;
    if (i >= primeListLength) return;
    const uint64_t end = (i + K < primeListLength) ? i + K : primeListLength;
    const uint16_t it = (uint16_t)iter;
    const uint64_t span = (uint64_t)bigSieveBits << 1;
    for (;;) {
        while (i < end && away[i] != it) i++;
        if (i >= end) break;
        uint64_t p = primeList[i];
        uint64_t n = next[i];
        uint64_t off = n >> 3;
        n &= 7;
        for (; off < span; n = (n + 1) & 7) {
            atomicOr(&sieve[off >> 6], 1u << ((off & 63) >> 1));
            off += p * wheel30Inc_c[n];
        }
        next[i] = (uint32_t)(n | ((off & (span - 1)) << 3));
        away[i] = (uint16_t)(iter + (uint32_t)(off >> log2Span));
        i++;
    }
}

// K a multiple of 4, cutoff a multiple of 4: away[] in 64-bit words, four values per load.
__global__ void lgWide8(const uint32_t* primeList, uint32_t* next, uint16_t* away, uint32_t* sieve, uint32_t bigSieveBits,
                        uint32_t primeListLength, uint32_t log2Span, uint32_t cutoff, uint32_t iter, uint32_t K) {
    const uint64_t first = cutoff + (threadIdx.x + (uint64_t)blockIdx.x * blockDim.x) * K;
    if (first >= primeListLength) return;
    const uint64_t end = (first + K < primeListLength) ? first + K : primeListLength;
    const uint64_t pat = 0x0001000100010001ull * (uint16_t)iter;
    const uint64_t span = (uint64_t)bigSieveBits << 1;
    const uint64_t* a8 = (const uint64_t*)away;
    for (uint64_t w = first; w < end; w += 4) {
        uint64_t x = a8[w >> 2] ^ pat;                                   // a zero field = a prime that hits now
        uint64_t z = (x - 0x0001000100010001ull) & ~x & 0x8000800080008000ull;  // exact for the lowest zero field
        while (z) {
            const uint32_t f = (uint32_t)(__ffsll((long long)z) - 1) >> 4;   // lowest zero field
            const uint64_t i = w + f;
            x |= 0xffffull << (16 * f);                                   // this field is done
            z = (x - 0x0001000100010001ull) & ~x & 0x8000800080008000ull;
            if (i >= end) break;
            uint64_t p = primeList[i];
            uint64_t n = next[i];
            uint64_t off = n >> 3;
            n &= 7;
            for (; off < span; n = (n + 1) & 7) {
                atomicOr(&sieve[off >> 6], 1u << ((off & 63) >> 1));
                off += p * wheel30Inc_c[n];
            }
            next[i] = (uint32_t)(n | ((off & (span - 1)) << 3));
            away[i] = (uint16_t)(iter + (uint32_t)(off >> log2Span));
        }
    }
}

// ---- time-ordered buckets for the primes with 6p > span (at most a few hits per pass) ----
// ent[b * cap + j]: the primes whose next multiple falls into the pass of bucket b, each with its
// packed offset and wheel index (CUDASieve's d_next) in the upper half.  cnt[b]: how many.
// A prime leaves the bucket of the current pass and is appended to the one of its next pass.
// The grid covers cap entries; threads beyond cnt[cur] return at once.  Thread 0 clears the
// counter of the previous pass (nobody appends there: d <= R - 2).
__global__ void lgBucket(uint64_t* ent, uint32_t* cnt, uint32_t cap, uint32_t R, uint32_t cur, uint32_t* sieve, uint32_t bigSieveBits,
                         uint32_t log2Span, uint32_t* overflow) {
    const uint32_t j = threadIdx.x + blockIdx.x * blockDim.x;
    if (j == 0) cnt[(cur + R - 1) & (R - 1)] = 0;
    if (j >= cnt[cur]) return;
    const uint64_t e = ent[(uint64_t)cur * cap + j];
    const uint64_t p = e & 0xffffffffull;
    uint64_t n = e >> 32;
    uint64_t off = n >> 3;
    n &= 7;
    const uint64_t span = (uint64_t)bigSieveBits << 1;
    for (; off < span; n = (n + 1) & 7) {
        atomicOr(&sieve[off >> 6], 1u << ((off & 63) >> 1));
        off += p * wheel30Inc_c[n];
    }
    const uint32_t tb = (cur + (uint32_t)(off >> log2Span)) & (R - 1);
    const uint32_t slot = atomicAdd(&cnt[tb], 1u);
    if (slot < cap) ent[(uint64_t)tb * cap + slot] = p | ((n | ((off & (span - 1)) << 3)) << 32);
    else *overflow = 1;
}

// The same with one reservation per block and target bucket instead of one per entry.
__global__ void lgBucketB(uint64_t* ent, uint32_t* cnt, uint32_t cap, uint32_t R, uint32_t cur, uint32_t* sieve, uint32_t bigSieveBits,
                          uint32_t log2Span, uint32_t* overflow) {
    __shared__ uint32_t s_n[64];
    __shared__ uint32_t s_base[64];
    const uint32_t j = threadIdx.x + blockIdx.x * blockDim.x;
    if (j == 0) cnt[(cur + R - 1) & (R - 1)] = 0;
    const uint32_t count = cnt[cur];
    if (blockIdx.x * blockDim.x >= count) return;  // the whole block
    if (threadIdx.x < 64) s_n[threadIdx.x] = 0;
    __syncthreads();
    const bool valid = j < count;
    uint64_t out = 0;
    uint32_t tb = 0, rank = 0;
    if (valid) {
        const uint64_t e = ent[(uint64_t)cur * cap + j];
        const uint64_t p = e & 0xffffffffull;
        uint64_t n = e >> 32;
        uint64_t off = n >> 3;
        n &= 7;
        const uint64_t span = (uint64_t)bigSieveBits << 1;
        for (; off < span; n = (n + 1) & 7) {
            atomicOr(&sieve[off >> 6], 1u << ((off & 63) >> 1));
            off += p * wheel30Inc_c[n];
        }
        tb = (cur + (uint32_t)(off >> log2Span)) & (R - 1);
        out = p | ((n | ((off & (span - 1)) << 3)) << 32);
        rank = atomicAdd(&s_n[tb], 1u);
    }
    __syncthreads();
    if (threadIdx.x < R && s_n[threadIdx.x]) s_base[threadIdx.x] = atomicAdd(&cnt[threadIdx.x], s_n[threadIdx.x]);
    __syncthreads();
    if (valid) {
        const uint32_t slot = s_base[tb] + rank;
        if (slot < cap) ent[(uint64_t)tb * cap + slot] = out;
        else *overflow = 1;
    }
}

static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

int main(int argc, char** argv) {
    if (argc < 6) {
        fprintf(stderr, "usage: lgw_bench BOTTOM ITERS KB CUTOFF MODE [K]\n");
        return 2;
    }
    uint64_t bottom = strtoull(argv[1], nullptr, 10);
    bottom -= bottom % 64;
    const uint32_t iters = (uint32_t)atoi(argv[2]);
    const uint32_t kb = (uint32_t)atoi(argv[3]), cutoff = (uint32_t)atoi(argv[4]);
    const std::string mode = argv[5];
    const uint32_t K = argc > 6 ? (uint32_t)atoi(argv[6]) : 1;
    const uint32_t bigSieveBits = kb * 8192;
    const uint64_t span = 2ull * bigSieveBits;
    const uint32_t log2Span = (uint32_t)__builtin_ctzll(span);
    const uint64_t top = bottom + (uint64_t)iters * span;
    std::vector<uint32_t> primes;
    primesieve::generate_primes(38, (uint64_t)std::sqrt((double)top) + 1, &primes);
    while (primes.size() % 4) primes.push_back(primes.back());  // padding never used: see n below
    const uint32_t n = (uint32_t)primes.size();
    static const uint8_t wheel30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
    static const uint8_t lookup30[30] = {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 3, 0, 0, 0, 4, 0, 5, 0, 0, 0, 6, 0, 0, 0, 0, 0, 7};
    const bool countdown = mode == "base";
    const bool noHits = mode == "scandec" || mode == "scanro";
    std::vector<uint32_t> next(n + 8);
    std::vector<uint16_t> away(n + 8, 60000);
    for (uint32_t i = cutoff; i < n; i++) {
        uint64_t nn = 0, p = primes[i], q = bottom / p;
        nn |= (q / 30) << 3;
        nn |= lookup30[q % 30];
        while (p * ((30 * (nn >> 3)) + wheel30[nn & 7]) < bottom) nn++;
        q = p * ((30 * (nn >> 3)) + wheel30[nn & 7]) - bottom;
        away[i] = noHits ? (uint16_t)60000 : (uint16_t)(q >> log2Span);
        next[i] = (uint32_t)(((q & (span - 1)) << 3) + (nn & 7));
    }
    (void)countdown;
    // buckets: the primes from index mid on (6p > span)
    const bool bucketMode = mode == "bucket" || mode == "bucketb" || mode == "bucketonly" || mode == "bucketbonly" || mode == "dense";
    uint32_t mid = n;
    uint32_t R = 0, cap = 0;
    std::vector<uint64_t> hent;
    std::vector<uint32_t> hcnt;
    if (bucketMode) {
        mid = cutoff;
        while (mid < n && 6ull * primes[mid] <= span) mid++;
        const uint64_t dmax = (span + 6ull * primes[n - 1]) / span + 1;
        R = 4;
        while (R < dmax + 2) R *= 2;
        double E = 0;
        const double c = (double)span * 8.0 / 30.0;
        for (uint32_t i = mid; i < n; i++) E += std::min(1.0, c / primes[i]);
        cap = (uint32_t)(1.25 * E) + 65536;
        cap = (cap + 255) & ~255u;
        if (R > 64) {
            fprintf(stderr, "R = %u\n", R);
            return 2;
        }
        hent.assign((size_t)R * cap, 0);
        hcnt.assign(R, 0);
        for (uint32_t i = mid; i < n; i++) {
            const uint32_t d0 = away[i];
            if (d0 >= R - 1 || hcnt[d0] >= cap) {
                fprintf(stderr, "initial fill does not fit\n");
                return 2;
            }
            hent[(size_t)d0 * cap + hcnt[d0]++] = (uint64_t)primes[i] | ((uint64_t)next[i] << 32);
        }
        fprintf(stderr, "buckets: %u dense primes, %u bucket primes, R %u, cap %u (expected %.0f per pass), %.2f GB\n", mid - cutoff, n - mid, R,
                cap, E, (double)R * cap * 8 / 1e9);
    }
    const size_t words = (size_t)iters * (bigSieveBits / 32);
    uint32_t *d_p, *d_next, *d_sieve;
    uint16_t* d_away;
    cudaMalloc(&d_p, (size_t)(n + 8) * 4);
    cudaMalloc(&d_next, (size_t)(n + 8) * 4);
    cudaMalloc(&d_away, (size_t)(n + 8) * 2);
    cudaMalloc(&d_sieve, words * 4);
    cudaMemcpy(d_p, primes.data(), (size_t)n * 4, cudaMemcpyHostToDevice);
    uint64_t* d_ent = nullptr;
    uint32_t *d_cnt = nullptr, *d_ovf = nullptr;
    if (bucketMode) {
        cudaMalloc(&d_ent, (size_t)R * cap * 8);
        cudaMalloc(&d_cnt, 64 * 4);
        cudaMalloc(&d_ovf, 4);
        cudaMemset(d_ovf, 0, 4);
    }
    double best = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        cudaMemcpy(d_next, next.data(), (size_t)(n + 8) * 4, cudaMemcpyHostToDevice);
        cudaMemcpy(d_away, away.data(), (size_t)(n + 8) * 2, cudaMemcpyHostToDevice);
        cudaMemset(d_sieve, 0, words * 4);
        if (bucketMode) {
            cudaMemcpy(d_ent, hent.data(), (size_t)R * cap * 8, cudaMemcpyHostToDevice);
            cudaMemcpy(d_cnt, hcnt.data(), (size_t)R * 4, cudaMemcpyHostToDevice);
        }
        cudaDeviceSynchronize();
        const double t0 = now();
        const uint32_t per = (mode == "wide" || mode == "wide8") ? K : 1;
        const uint32_t blocks = (uint32_t)(((uint64_t)(n - cutoff) + 256ull * per - 1) / (256ull * per));
        for (uint32_t it = 0; it < iters; it++) {
            uint32_t* win = d_sieve + (size_t)it * (bigSieveBits / 32);
            if (mode == "base") lgBase<<<blocks, 256>>>(d_p, d_next, d_away, win, bigSieveBits, n, log2Span, cutoff);
            else if (mode == "scandec") lgScanDec<<<blocks, 256>>>(d_away, n, cutoff);
            else if (mode == "scanro") lgScanRo<<<blocks, 256>>>(d_away, win, n, cutoff, it);
            else if (mode == "abs") lgAbs<<<blocks, 256>>>(d_p, d_next, d_away, win, bigSieveBits, n, log2Span, cutoff, it);
            else if (mode == "wide") lgWide<<<blocks, 256>>>(d_p, d_next, d_away, win, bigSieveBits, n, log2Span, cutoff, it, K);
            else if (mode == "wide8") lgWide8<<<blocks, 256>>>(d_p, d_next, d_away, win, bigSieveBits, n, log2Span, cutoff, it, K);
            else if (bucketMode) {
                const uint32_t dblocks = (mid - cutoff + 255) / 256;
                if (mode != "bucketonly" && mode != "bucketbonly" && dblocks)
                    lgBase<<<dblocks, 256>>>(d_p, d_next, d_away, win, bigSieveBits, mid, log2Span, cutoff);
                if (mode == "bucket" || mode == "bucketonly")
                    lgBucket<<<cap / 256, 256>>>(d_ent, d_cnt, cap, R, it & (R - 1), win, bigSieveBits, log2Span, d_ovf);
                else if (mode == "bucketb" || mode == "bucketbonly")
                    lgBucketB<<<cap / 256, 256>>>(d_ent, d_cnt, cap, R, it & (R - 1), win, bigSieveBits, log2Span, d_ovf);
            } else return 2;
        }
        cudaDeviceSynchronize();
        const double dt = now() - t0;
        if (dt < best) best = dt;
    }
    std::vector<uint32_t> h(words);
    cudaMemcpy(h.data(), d_sieve, words * 4, cudaMemcpyDeviceToHost);
    uint64_t bits = 0, sum = 0;
    for (size_t w = 0; w < words; w++) {
        bits += (uint64_t)__builtin_popcount(h[w]);
        sum += (uint64_t)h[w] * (2 * w + 1);
    }
    if (bucketMode) {
        uint32_t ovf = 0;
        cudaMemcpy(&ovf, d_ovf, 4, cudaMemcpyDeviceToHost);
        if (ovf) printf("BUCKET OVERFLOW\n");
    }
    const cudaError_t e = cudaGetLastError();
    printf("%-8s K=%-3u %u kb at %.3g, cutoff %u, %u large primes: %.3f ms per pass = %.3f s per 1e11; bits %" PRIu64 " sum %016" PRIx64 "%s\n",
           mode.c_str(), K, kb, (double)bottom, cutoff, n - cutoff, 1000.0 * best / iters, best / iters * (1e11 / (double)span), bits, sum,
           e == cudaSuccess ? "" : "  CUDA ERROR");
    return e == cudaSuccess ? 0 : 1;
}
