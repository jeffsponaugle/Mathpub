// hsieve.mm -- prototype of a sieve split by prime size, for Apple Silicon (unified memory):
//
//   CPU threads sieve with the primes below a cutoff: a segmented wheel-30 sieve that stays in
//   the caches (this is the part CPUs are very good at);
//   the GPU crosses off the multiples of all larger primes (CUDASieve's large-prime kernel,
//   re-written in Metal): the part that costs a CPU four fifths of its time near 1e17.
//
// Both write one byte per 30 numbers (bit j of byte k: bottom + 30k + {1,7,11,13,17,19,23,29}[j]),
// into two separate buffers: a number is prime if its bit is set in the CPU's and clear in the
// GPU's, so the two need not wait for each other.  The result is checked against primesieve.
//
//   hsieve BOTTOM ITERS [--cutoff 16384] [--threads 8] [--seg-kb 128] [--kb 4096] [--exact] [--reps 2]
//
// ITERS iterations of 2^26 numbers (--kb 4096).  --cutoff: how many of the primes above 37 the
// CPU takes (16384: the primes below 180,503).
//
// Build: clang++ -O3 -mcpu=native -std=c++17 -fobjc-arc hsieve.mm -framework Metal -framework Foundation
//        -I/opt/homebrew/include -L/opt/homebrew/lib -lprimesieve -o hsieve
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
#include <time.h>
#include <primesieve.hpp>

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
static double thread_cpu() {
    timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static NSString* const kSource = @R"MSL(
#include <metal_stdlib>
using namespace metal;

struct LgParams {
    uint bigSieveBits;  // the iteration spans 2 * bigSieveBits numbers
    uint primeListLength;
    uint log2Span;
    uint iter;          // number of this iteration, counted from the start of the range
    uint cutoff;        // the primes from this index on are handled here
    uint byteBase;      // byte that holds the first number of this iteration
    uint rem;           // (first number of this iteration - bottom) mod 30
};

constant uint wheel30Inc[8] = {6, 4, 2, 4, 2, 4, 6, 2};
constant uchar bitOf30[30] = {8, 0, 8, 8, 8, 8, 8, 1, 8, 8, 8, 2, 8, 3, 8, 8, 8, 4, 8, 5, 8, 8, 8, 6, 8, 8, 8, 8, 8, 7};

// One thread per large prime; away[i] is the number of the iteration in which the prime hits next.
kernel void bigSieveLg30(device const uint* primeList [[buffer(0)]],
                         device uint* next [[buffer(1)]],
                         device ushort* away [[buffer(2)]],
                         device atomic_uint* mask [[buffer(3)]],
                         constant LgParams& P [[buffer(4)]],
                         uint gid [[thread_position_in_grid]])
{
    uint i = P.cutoff + gid;
    if (i >= P.primeListLength) return;
    if (away[i] != (ushort)P.iter) return;
    ulong p = primeList[i];
    ulong n = next[i];
    ulong off = n >> 3;
    n &= 7;
    const ulong span = (ulong)P.bigSieveBits << 1;
    for (; off < span; n = (n + 1) & 7) {
        uint x = (uint)off + P.rem;
        uint q = x / 30;
        uint b = bitOf30[x - 30 * q];
        uint byte = P.byteBase + q;
        atomic_fetch_or_explicit(&mask[byte >> 2], 1u << (b + 8 * (byte & 3)), memory_order_relaxed);
        off += p * wheel30Inc[n];
    }
    n |= (off & (span - 1)) << 3;
    next[i] = (uint)n;
    away[i] = (ushort)(P.iter + (uint)(off >> P.log2Span));
}
)MSL";

struct LgParams {
    uint32_t bigSieveBits, primeListLength, log2Span, iter, cutoff, byteBase, rem;
};

static const uint8_t W30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static uint8_t BIT30[30];
static bool unroll = false;

static uint64_t isqrt64(uint64_t x) {
    uint64_t r = (uint64_t)std::sqrt((double)x);
    while (r > 0 && (r > 4294967295ull || r * r > x)) r--;
    while (r < 4294967295ull && (r + 1) * (r + 1) <= x) r++;
    return r;
}

// The CPU's part for the bytes [b0, b1): the pattern of 7..19, then every prime of sp, residue
// class by residue class (a multiple p*k with k = W30[i] mod 30 recurs every p bytes, same bit).
static void small_sieve(uint8_t* out, uint64_t bottom, uint64_t b0, uint64_t b1, const std::vector<uint32_t>& sp,
                        const std::vector<uint8_t>& pre, uint32_t S, double* cpuSecs) {
    const double c0 = thread_cpu();
    const size_t np = sp.size();
    std::vector<uint32_t> off(8 * np);
    std::vector<uint8_t> msk(8 * np);
    const uint64_t N0 = bottom + 30 * b0;
    for (size_t j = 0; j < np; j++) {
        const uint64_t p = sp[j];
        const uint64_t k0 = (N0 + p - 1) / p;
        for (int i = 0; i < 8; i++) {
            const uint64_t k = k0 + ((W30[i] + 30 - k0 % 30) % 30);
            const uint64_t n = p * k;
            off[8 * j + i] = (uint32_t)((n - N0) / 30);
            msk[8 * j + i] = (uint8_t)~(1u << BIT30[n % 30]);
        }
    }
    const uint32_t preLen = (uint32_t)pre.size();
    uint32_t a = (uint32_t)((bottom / 30 + b0) % preLen);
    for (uint64_t s = b0; s < b1; s += S) {
        const uint32_t len = (uint32_t)std::min<uint64_t>(S, b1 - s);
        uint8_t* seg = out + s;
        for (uint32_t done = 0; done < len;) {
            const uint32_t c = std::min(len - done, preLen - a);
            memcpy(seg + done, pre.data() + a, c);
            done += c;
            a = (a + c) % preLen;
        }
        for (size_t j = 0; j < np; j++) {
            const uint32_t p = sp[j];
            for (int i = 0; i < 8; i++) {
                uint32_t o = off[8 * j + i];
                const uint8_t m = msk[8 * j + i];
                if (unroll && len > 3 * p) {  // four hits per round: their addresses do not wait for each other
                    const uint32_t p2 = 2 * p, p3 = 3 * p, p4 = 4 * p, lim = len - p3;
                    for (; o < lim; o += p4) {
                        seg[o] &= m;
                        seg[o + p] &= m;
                        seg[o + p2] &= m;
                        seg[o + p3] &= m;
                    }
                }
                for (; o < len; o += p) seg[o] &= m;
                off[8 * j + i] = o - len;
            }
        }
    }
    *cpuSecs = thread_cpu() - c0;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: hsieve BOTTOM ITERS [--cutoff 16384] [--threads 8] [--seg-kb 128] [--kb 4096] [--exact] [--reps 2]\n");
        return 2;
    }
    uint64_t bottom = strtoull(argv[1], nullptr, 10);
    bottom -= bottom % 30;
    uint32_t iters = (uint32_t)atoi(argv[2]);
    uint32_t kb = 4096, cutoff = 16384, segKB = 128;
    unsigned threads = 8;
    int reps = 2;
    bool exact = false;
    for (int i = 3; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--kb" && i + 1 < argc) kb = (uint32_t)atoi(argv[++i]);
        else if (a == "--cutoff" && i + 1 < argc) cutoff = (uint32_t)atoi(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = (unsigned)atoi(argv[++i]);
        else if (a == "--seg-kb" && i + 1 < argc) segKB = (uint32_t)atoi(argv[++i]);
        else if (a == "--reps" && i + 1 < argc) reps = atoi(argv[++i]);
        else if (a == "--exact") exact = true;
        else if (a == "--unroll") unroll = true;
    }
    for (int r = 0; r < 30; r++) BIT30[r] = 8;
    for (int j = 0; j < 8; j++) BIT30[W30[j]] = (uint8_t)j;
    const uint32_t bigSieveBits = kb * 8192;
    const uint64_t span = 2ull * bigSieveBits;
    const uint32_t log2Span = (uint32_t)__builtin_ctzll(span);
    const uint64_t top = bottom + (uint64_t)iters * span;
    const uint64_t nbytes = (top - bottom) / 30;         // whole bytes; the check covers [bottom, bottom + 30 * nbytes)
    const uint64_t checkTop = bottom + 30 * nbytes;
    const size_t maskWords = (size_t)((top - bottom) / 30 + 8) / 4 + 1;

    @autoreleasepool {
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
        if (!dev) { printf("no Metal device\n"); return 1; }
        NSError* err = nil;
        id<MTLLibrary> lib = [dev newLibraryWithSource:kSource options:nil error:&err];
        if (!lib) { printf("compile failed: %s\n", [[err localizedDescription] UTF8String]); return 1; }
        id<MTLComputePipelineState> psLg = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"bigSieveLg30"] error:&err];
        if (!psLg) { printf("pipeline failed: %s\n", [[err localizedDescription] UTF8String]); return 1; }
        id<MTLCommandQueue> queue = [dev newCommandQueue];

        std::vector<uint32_t> primes;        // every prime in (37, sqrt(top - 1)]
        primesieve::generate_primes(38, isqrt64(top - 1), &primes);
        const uint32_t n = (uint32_t)primes.size();
        if (cutoff > n) cutoff = n;
        std::vector<uint32_t> sp = {23, 29, 31, 37};     // the CPU's primes beyond the pattern of 7..19
        sp.insert(sp.end(), primes.begin(), primes.begin() + cutoff);
        std::vector<uint8_t> pre(7 * 11 * 13 * 17 * 19);
        for (uint32_t a = 0; a < pre.size(); a++) {
            uint8_t m = 0;
            for (int j = 0; j < 8; j++) {
                uint64_t v = 30ull * a + W30[j];
                if (v % 7 && v % 11 && v % 13 && v % 17 && v % 19) m |= (uint8_t)(1u << j);
            }
            pre[a] = m;
        }

        id<MTLBuffer> bPrimes = [dev newBufferWithBytes:primes.data() length:(size_t)n * 4 options:MTLResourceStorageModeShared];
        id<MTLBuffer> bNext = [dev newBufferWithLength:(size_t)n * 4 options:MTLResourceStorageModeShared];
        id<MTLBuffer> bAway = [dev newBufferWithLength:(size_t)n * 2 options:MTLResourceStorageModeShared];
        id<MTLBuffer> bMask = [dev newBufferWithLength:maskWords * 4 options:MTLResourceStorageModeShared];
        std::vector<uint8_t> cpu((size_t)nbytes + 64);
        if (!bPrimes || !bNext || !bAway || !bMask) { printf("buffer allocation failed\n"); return 1; }
        uint32_t* next = (uint32_t*)[bNext contents];
        uint16_t* away = (uint16_t*)[bAway contents];
        uint8_t* mask = (uint8_t*)[bMask contents];
        printf("%s: [%" PRIu64 ", +%u x 2^%u): CPU takes the primes up to %u (%zu of them, %u threads, segments of %u KiB), GPU the %u above\n",
               [[dev name] UTF8String], bottom, iters, log2Span, sp.back(), sp.size() + 5, threads, segKB, n - cutoff);

        static const uint8_t wheel30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
        static const uint8_t lookup30[30] = {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 3, 0, 0, 0, 4, 0, 5, 0, 0, 0, 6, 0, 0, 0, 0, 0, 7};
        double bestGpu = 1e9, bestCpuWall = 1e9, bestCpuSecs = 1e9, bestBoth = 1e9;
        for (int rep = 0; rep < reps; rep++) {
            const double tAll = now();
            // GPU side, in a thread of its own: state of the large primes, clear the mask, the passes
            double tGpu = 0;
            std::thread gpuThread([&]() {
                {
                    std::vector<std::thread> th;
                    const unsigned T = 4;
                    for (unsigned t = 0; t < T; t++)
                        th.emplace_back([&, t]() {
                            for (uint32_t i = cutoff + t; i < n; i += T) {
                                uint64_t nn = 0;
                                uint32_t p = primes[i];
                                uint64_t q = bottom / p;
                                nn |= (q / 30) << 3;
                                nn |= lookup30[q % 30];
                                while ((uint64_t)p * ((30 * (nn >> 3)) + wheel30[nn & 7]) < bottom) nn++;
                                q = (uint64_t)p * ((30 * (nn >> 3)) + wheel30[nn & 7]) - bottom;
                                away[i] = (uint16_t)(q >> log2Span);
                                next[i] = (uint32_t)(((q & (span - 1)) << 3) + (nn & 7));
                            }
                        });
                    for (auto& x : th) x.join();
                }
                memset(mask, 0, maskWords * 4);
                const double t1 = now();
                const uint32_t CH = 32;
                id<MTLCommandBuffer> last = nil;
                for (uint32_t it0 = 0; it0 < iters; it0 += CH) {
                    id<MTLCommandBuffer> cb = [queue commandBuffer];
                    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
                    [enc setComputePipelineState:psLg];
                    [enc setBuffer:bPrimes offset:0 atIndex:0];
                    [enc setBuffer:bNext offset:0 atIndex:1];
                    [enc setBuffer:bAway offset:0 atIndex:2];
                    [enc setBuffer:bMask offset:0 atIndex:3];
                    for (uint32_t it = it0; it < it0 + CH && it < iters; it++) {
                        const uint64_t g = (uint64_t)it * span;
                        LgParams lp{bigSieveBits, n, log2Span, it, cutoff, (uint32_t)(g / 30), (uint32_t)(g % 30)};
                        [enc setBytes:&lp length:sizeof lp atIndex:4];
                        [enc dispatchThreads:MTLSizeMake(n - cutoff, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
                    }
                    [enc endEncoding];
                    [cb commit];
                    last = cb;
                }
                [last waitUntilCompleted];
                tGpu = now() - t1;
            });
            // CPU side
            const double t2 = now();
            std::vector<double> secs(threads, 0.0);
            {
                std::vector<std::thread> th;
                const uint64_t S = (uint64_t)segKB * 1024;
                const uint64_t per = ((nbytes / threads) / S + 1) * S;
                for (unsigned t = 0; t < threads; t++) {
                    const uint64_t b0 = std::min<uint64_t>(nbytes, (uint64_t)t * per), b1 = std::min<uint64_t>(nbytes, b0 + per);
                    th.emplace_back([&, t, b0, b1]() { if (b1 > b0) small_sieve(cpu.data(), bottom, b0, b1, sp, pre, (uint32_t)S, &secs[t]); });
                }
                for (auto& x : th) x.join();
            }
            const double tCpuWall = now() - t2;
            double cpuSecs = 0;
            for (double v : secs) cpuSecs += v;
            gpuThread.join();
            const double tBoth = now() - tAll;
            bestGpu = std::min(bestGpu, tGpu);
            bestCpuWall = std::min(bestCpuWall, tCpuWall);
            bestCpuSecs = std::min(bestCpuSecs, cpuSecs);
            bestBoth = std::min(bestBoth, tBoth);
        }
        // check against primesieve
        uint64_t cnt = 0;
        for (uint64_t i = 0; i < nbytes; i++) cnt += (uint64_t)__builtin_popcount((uint32_t)(cpu[i] & ~mask[i] & 0xff));
        const uint64_t want = primesieve::count_primes(bottom, checkTop - 1);
        bool ok = cnt == want;
        std::string how = "count";
        if (exact) {
            how = "every bit";
            std::vector<uint8_t> ref((size_t)nbytes, 0);
            primesieve::iterator it(bottom);
            for (uint64_t q = it.next_prime(); q < checkTop; q = it.next_prime()) ref[(q - bottom) / 30] |= (uint8_t)(1u << BIT30[q % 30]);
            for (uint64_t i = 0; i < nbytes && ok; i++) ok = ref[i] == (uint8_t)(cpu[i] & ~mask[i]);
        }
        const double numbers = (double)iters * (double)span, units = numbers / 1e11;
        printf("%s  primes %" PRIu64 " (primesieve %" PRIu64 ", checked: %s)\n", ok ? "ok  " : "FAIL", cnt, want, how.c_str());
        printf("      GPU passes %.3f s (%.3f ms per iteration) = %.2f s per 1e11;  CPU part %.2f core-seconds (%.3f s on %u threads) = %.1f core-s per 1e11;"
               "  both together %.3f s = %.2f s per 1e11\n",
               bestGpu, 1000.0 * bestGpu / iters, bestGpu / units, bestCpuSecs, bestCpuWall, threads, bestCpuSecs / units, bestBoth, bestBoth / units);
        return ok ? 0 : 1;
    }
}
