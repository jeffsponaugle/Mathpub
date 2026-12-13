// msieve.mm -- prototype: the big sieve of CUDASieve (its two kernels, re-written in Metal) on an
// Apple GPU.  Sieves [bottom, bottom + iters * span) into a bitmap of the odd numbers (bit b of
// 32-bit word w: bottom + 64w + 2b + 1; set = composite), checks it against primesieve and times it.
//
//   msieve BOTTOM ITERS [--kb 4096] [--block-kb 32] [--exact] [--reps 3] [--concurrent]
//
// Build: clang++ -O2 -std=c++17 -fobjc-arc msieve.mm -framework Metal -framework Foundation
//        -I/opt/homebrew/include -L/opt/homebrew/lib -lprimesieve -o msieve
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
#include <primesieve.hpp>

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static NSString* const kSource = @R"MSL(
#include <metal_stdlib>
using namespace metal;

struct SmParams {
    ulong bottom;       // first number of this dispatch's first block (a multiple of 64)
    uint sieveWords;    // 32-bit words per block (the block sieve lives in threadgroup memory)
    uint primeCount;    // the first primeCount sieving primes are handled here
    uint iter;          // number of the iteration
    uint mod32;         // 1: offsets from the per-prime residues in rmod (32-bit arithmetic only)
};
struct LgParams {
    uint bigSieveBits;  // bits per iteration; the iteration spans 2 * bigSieveBits numbers
    uint primeListLength;
    uint log2Span;
    uint iter;          // number of this iteration, counted from the start of the range
    uint cutoff;        // the primes from this index on are handled here
};

constant uint patOff[11] = {0, 3, 8, 15, 26, 39, 56, 75, 98, 127, 158};
constant uint patP[11] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
constant uint wheel30Inc[8] = {6, 4, 2, 4, 2, 4, 6, 2};

// One threadgroup sieves one block in threadgroup memory with the primes 3..37 (word patterns)
// and the first primeCount primes above 37, then ORs it into the big bitmap.
kernel void bigSieveSm(device const uint* primeList [[buffer(0)]],
                       device atomic_uint* bigSieve [[buffer(1)]],
                       constant SmParams& P [[buffer(2)]],
                       device const uint* pat [[buffer(3)]],
                       device const uint* rmod [[buffer(4)]],     // per prime: range bottom, iteration span, block span, each mod p
                       threadgroup atomic_uint* s [[threadgroup(0)]],
                       uint tid [[thread_index_in_threadgroup]],
                       uint3 tg [[threadgroup_position_in_grid]],
                       uint3 tgSize [[threads_per_threadgroup]])
{
    const uint threads = tgSize.x;
    const uint sieveWords = P.sieveWords;
    const uint sieveBits = sieveWords * 32;
    const ulong bstart = P.bottom + 2ul * (ulong)tg.x * (ulong)sieveBits;
    const ulong word0 = bstart / 64;
    for (uint i = tid; i < sieveWords; i += threads) {
        ulong j = word0 + i;
        uint m = 0;
        for (uint k = 0; k < 11; k++) m |= pat[patOff[k] + (uint)(j % patP[k])];
        atomic_store_explicit(&s[i], m, memory_order_relaxed);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint pidx = tid; pidx < P.primeCount; pidx += threads) {
        uint p = primeList[pidx];
        uint r;
        if (P.mod32) {
            r = (rmod[3 * pidx] + (P.iter * rmod[3 * pidx + 1]) % p + (tg.x * rmod[3 * pidx + 2]) % p) % p;
        } else {
            r = (uint)(bstart % p);
        }
        uint off = p - r;
        if ((off & 1) == 0) off += p;
        off >>= 1;
        for (; off < sieveBits; off += p) atomic_fetch_or_explicit(&s[off >> 5], 1u << (off & 31), memory_order_relaxed);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    const uint blockStart = tg.x * sieveWords;
    for (uint i = tid; i < sieveWords; i += threads)
        atomic_fetch_or_explicit(&bigSieve[blockStart + i], atomic_load_explicit(&s[i], memory_order_relaxed), memory_order_relaxed);
}

// One thread per large prime.  away[i] is the number of the iteration in which the prime hits next.
kernel void bigSieveLg(device const uint* primeList [[buffer(0)]],
                       device uint* next [[buffer(1)]],
                       device ushort* away [[buffer(2)]],
                       device atomic_uint* bigSieve [[buffer(3)]],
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
        uint idx = (uint)(off >> 6);
        uint sidx = (uint)((off & 63) >> 1);
        atomic_fetch_or_explicit(&bigSieve[idx], 1u << sidx, memory_order_relaxed);
        off += p * wheel30Inc[n];
    }
    n |= (off & (span - 1)) << 3;
    next[i] = (uint)n;
    away[i] = (ushort)(P.iter + (uint)(off >> P.log2Span));
}

// Timing experiment, NOT correct: the same block sieve with plain (racy) ORs instead of atomics.
kernel void bigSieveSmRacy(device const uint* primeList [[buffer(0)]],
                       device atomic_uint* bigSieve [[buffer(1)]],
                       constant SmParams& P [[buffer(2)]],
                       device const uint* pat [[buffer(3)]],
                       device const uint* rmod [[buffer(4)]],
                       threadgroup uint* s [[threadgroup(0)]],
                       uint tid [[thread_index_in_threadgroup]],
                       uint3 tg [[threadgroup_position_in_grid]],
                       uint3 tgSize [[threads_per_threadgroup]])
{
    const uint threads = tgSize.x;
    const uint sieveWords = P.sieveWords;
    const uint sieveBits = sieveWords * 32;
    const ulong bstart = P.bottom + 2ul * (ulong)tg.x * (ulong)sieveBits;
    const ulong word0 = bstart / 64;
    for (uint i = tid; i < sieveWords; i += threads) {
        ulong j = word0 + i;
        uint m = 0;
        for (uint k = 0; k < 11; k++) m |= pat[patOff[k] + (uint)(j % patP[k])];
        s[i] = m;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint pidx = tid; pidx < P.primeCount; pidx += threads) {
        uint p = primeList[pidx];
        uint off = p - (uint)(bstart % p);
        if ((off & 1) == 0) off += p;
        off >>= 1;
        for (; off < sieveBits; off += p) s[off >> 5] |= 1u << (off & 31);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    const uint blockStart = tg.x * sieveWords;
    for (uint i = tid; i < sieveWords; i += threads)
        atomic_fetch_or_explicit(&bigSieve[blockStart + i], s[i], memory_order_relaxed);
}

// The block sieve with one byte per odd number in threadgroup memory: crossing off is a plain
// store, no atomics.  A block is sieveWords * 4 bytes = that many odd numbers; the bytes are
// packed into words at the end.  P.sieveWords here is the number of BYTES / 4 as before.
kernel void bigSieveSmBytes(device const uint* primeList [[buffer(0)]],
                       device atomic_uint* bigSieve [[buffer(1)]],
                       constant SmParams& P [[buffer(2)]],
                       device const uint* pat [[buffer(3)]],
                       device const uint* rmod [[buffer(4)]],
                       threadgroup uchar* s [[threadgroup(0)]],
                       uint tid [[thread_index_in_threadgroup]],
                       uint3 tg [[threadgroup_position_in_grid]],
                       uint3 tgSize [[threads_per_threadgroup]])
{
    const uint threads = tgSize.x;
    const uint flags = P.sieveWords * 4;            // odd numbers per block
    const uint words = flags / 32;                  // bitmap words per block
    const ulong bstart = P.bottom + 2ul * (ulong)tg.x * (ulong)flags;
    for (uint i = tid; i < flags; i += threads) s[i] = 0;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint pidx = tid; pidx < P.primeCount; pidx += threads) {
        uint p = primeList[pidx];
        uint off = p - (uint)(bstart % p);
        if ((off & 1) == 0) off += p;
        off >>= 1;
        for (; off < flags; off += p) s[off] = 1;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    const ulong word0 = bstart / 64;
    const uint blockStart = tg.x * words;
    for (uint w = tid; w < words; w += threads) {
        ulong j = word0 + w;
        uint m = 0;
        for (uint k = 0; k < 11; k++) m |= pat[patOff[k] + (uint)(j % patP[k])];
        for (uint b = 0; b < 32; b++) m |= (uint)s[32 * w + b] << b;
        atomic_fetch_or_explicit(&bigSieve[blockStart + w], m, memory_order_relaxed);
    }
}
)MSL";

struct SmParams {
    uint64_t bottom;
    uint32_t sieveWords;
    uint32_t primeCount;
    uint32_t iter;
    uint32_t mod32;
};
struct LgParams {
    uint32_t bigSieveBits, primeListLength, log2Span, iter, cutoff;
};

static uint64_t isqrt64(uint64_t x) {
    uint64_t r = (uint64_t)std::sqrt((double)x);
    while (r > 0 && (r > 4294967295ull || r * r > x)) r--;
    while (r < 4294967295ull && (r + 1) * (r + 1) <= x) r++;
    return r;
}

int main(int argc, char** argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: msieve BOTTOM ITERS [--kb 4096] [--block-kb 32] [--exact] [--reps 3] [--concurrent]\n");
        return 2;
    }
    uint64_t bottom = strtoull(argv[1], nullptr, 10) & ~63ull;
    uint32_t iters = (uint32_t)atoi(argv[2]);
    uint32_t kb = 4096, blockKB = 32;
    int reps = 3;
    bool exact = false, concurrent = false, mod32 = false, onlySm = false, onlyLg = false;
    uint32_t CUTOFF = 65536, tgThreads = 256;
    int smKernel = 0;
    for (int i = 3; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--kb" && i + 1 < argc) kb = (uint32_t)atoi(argv[++i]);
        else if (a == "--block-kb" && i + 1 < argc) blockKB = (uint32_t)atoi(argv[++i]);
        else if (a == "--reps" && i + 1 < argc) reps = atoi(argv[++i]);
        else if (a == "--exact") exact = true;
        else if (a == "--concurrent") concurrent = true;
        else if (a == "--mod32") mod32 = true;
        else if (a == "--racy") smKernel = 1;
        else if (a == "--bytes") smKernel = 2;
        else if (a == "--only-sm") onlySm = true;
        else if (a == "--only-lg") onlyLg = true;
        else if (a == "--cutoff" && i + 1 < argc) CUTOFF = (uint32_t)atoi(argv[++i]);
        else if (a == "--tg" && i + 1 < argc) tgThreads = (uint32_t)atoi(argv[++i]);
    }
    const uint32_t bigSieveBits = kb * 8192;             // bits per iteration
    const uint64_t span = 2ull * bigSieveBits;           // numbers per iteration
    const uint32_t log2Span = (uint32_t)__builtin_ctzll(span);
    const uint32_t sieveWords = blockKB * 256;           // words per block
    const uint32_t blocksSm = smKernel == 2 ? bigSieveBits / (sieveWords * 4) : bigSieveBits / (sieveWords * 32);
    const uint64_t top = bottom + (uint64_t)iters * span;
    const size_t wordsPerIter = bigSieveBits / 32;
    const size_t words = wordsPerIter * iters;

    @autoreleasepool {
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
        if (!dev) { printf("no Metal device\n"); return 1; }
        NSError* err = nil;
        id<MTLLibrary> lib = [dev newLibraryWithSource:kSource options:nil error:&err];
        if (!lib) { printf("compile failed: %s\n", [[err localizedDescription] UTF8String]); return 1; }
        id<MTLComputePipelineState> psSm = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:(smKernel == 1 ? @"bigSieveSmRacy" : smKernel == 2 ? @"bigSieveSmBytes" : @"bigSieveSm")] error:&err];
        id<MTLComputePipelineState> psLg = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"bigSieveLg"] error:&err];
        if (!psSm || !psLg) { printf("pipeline failed: %s\n", [[err localizedDescription] UTF8String]); return 1; }
        id<MTLCommandQueue> queue = [dev newCommandQueue];

        // sieving primes: every prime in (37, sqrt(top - 1)]
        std::vector<uint32_t> primes;
        primesieve::generate_primes(38, isqrt64(top - 1), &primes);
        const uint32_t n = (uint32_t)primes.size();
        if (n < CUTOFF) { printf("range too low for this sieve\n"); return 1; }
        id<MTLBuffer> bPrimes = [dev newBufferWithBytes:primes.data() length:(size_t)n * 4 options:MTLResourceStorageModeShared];
        id<MTLBuffer> bNext = [dev newBufferWithLength:(size_t)n * 4 options:MTLResourceStorageModeShared];
        id<MTLBuffer> bAway = [dev newBufferWithLength:(size_t)n * 2 options:MTLResourceStorageModeShared];
        id<MTLBuffer> bMap = [dev newBufferWithLength:words * 4 options:MTLResourceStorageModeShared];
        if (!bPrimes || !bNext || !bAway || !bMap) { printf("buffer allocation failed\n"); return 1; }

        // word patterns of the primes 3..37: bit b of word j is the number 64j + 2b + 1
        static const uint32_t patP[11] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
        std::vector<uint32_t> pat;
        for (uint32_t q : patP)
            for (uint32_t j = 0; j < q; j++) {
                uint32_t m = 0;
                for (uint32_t b = 0; b < 32; b++)
                    if ((64ull * j + 2 * b + 1) % q == 0) m |= 1u << b;
                pat.push_back(m);
            }
        id<MTLBuffer> bPat = [dev newBufferWithBytes:pat.data() length:pat.size() * 4 options:MTLResourceStorageModeShared];

        std::vector<uint32_t> rm((size_t)CUTOFF * 3);
        for (uint32_t i = 0; i < CUTOFF; i++) {
            rm[3 * i] = (uint32_t)(bottom % primes[i]);
            rm[3 * i + 1] = (uint32_t)(span % primes[i]);
            rm[3 * i + 2] = (uint32_t)((2ull * sieveWords * 32) % primes[i]);
        }
        id<MTLBuffer> bRmod = [dev newBufferWithBytes:rm.data() length:rm.size() * 4 options:MTLResourceStorageModeShared];
        printf("%s: [%" PRIu64 ", +%u x 2^%u), %u sieving primes (%u in the block sieve, %u large), blocks of %u KB, %u per iteration\n",
               [[dev name] UTF8String], bottom, iters, log2Span, n, CUTOFF, n - CUTOFF, blockKB, blocksSm);

        static const uint8_t wheel30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
        static const uint8_t lookup30[30] = {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 3, 0, 0, 0, 4, 0, 5, 0, 0, 0, 6, 0, 0, 0, 0, 0, 7};
        uint32_t* next = (uint32_t*)[bNext contents];
        uint16_t* away = (uint16_t*)[bAway contents];
        uint32_t* map = (uint32_t*)[bMap contents];

        double best = 1e9, tInit = 0;
        for (int rep = 0; rep < reps; rep++) {
            // state of the large primes at `bottom` (CUDASieve's getNextMult30, on the CPU, 8 threads)
            double t0 = now();
            {
                std::vector<std::thread> th;
                const unsigned T = 8;
                for (unsigned t = 0; t < T; t++)
                    th.emplace_back([&, t]() {
                        for (uint32_t i = CUTOFF + t; i < n; i += T) {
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
            memset(map, 0, words * 4);
            tInit = now() - t0;

            double t1 = now();
            const uint32_t CH = 32;  // iterations per command buffer
            id<MTLCommandBuffer> last = nil;
            for (uint32_t it0 = 0; it0 < iters; it0 += CH) {
                id<MTLCommandBuffer> cb = [queue commandBuffer];
                id<MTLComputeCommandEncoder> enc = concurrent ? [cb computeCommandEncoderWithDispatchType:MTLDispatchTypeConcurrent]
                                                              : [cb computeCommandEncoder];
                for (uint32_t it = it0; it < it0 + CH && it < iters; it++) {
                    const size_t byteOff = (size_t)it * wordsPerIter * 4;
                    SmParams sp{bottom + (uint64_t)it * span, sieveWords, CUTOFF, it, mod32 ? 1u : 0u};
                    if (!onlyLg) {
                        [enc setComputePipelineState:psSm];
                        [enc setBuffer:bPrimes offset:0 atIndex:0];
                        [enc setBuffer:bMap offset:byteOff atIndex:1];
                        [enc setBytes:&sp length:sizeof sp atIndex:2];
                        [enc setBuffer:bPat offset:0 atIndex:3];
                        [enc setBuffer:bRmod offset:0 atIndex:4];
                        [enc setThreadgroupMemoryLength:(NSUInteger)sieveWords * 4 atIndex:0];
                        [enc dispatchThreadgroups:MTLSizeMake(blocksSm, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgThreads, 1, 1)];
                    }
                    LgParams lp{bigSieveBits, n, log2Span, it, CUTOFF};
                    if (!onlySm) {
                        [enc setComputePipelineState:psLg];
                        [enc setBuffer:bPrimes offset:0 atIndex:0];
                        [enc setBuffer:bNext offset:0 atIndex:1];
                        [enc setBuffer:bAway offset:0 atIndex:2];
                        [enc setBuffer:bMap offset:byteOff atIndex:3];
                        [enc setBytes:&lp length:sizeof lp atIndex:4];
                        [enc dispatchThreads:MTLSizeMake(n - CUTOFF, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
                    }
                    if (concurrent) [enc memoryBarrierWithScope:MTLBarrierScopeBuffers];
                }
                [enc endEncoding];
                [cb commit];
                last = cb;
            }
            [last waitUntilCompleted];
            if ([last status] != MTLCommandBufferStatusCompleted) {
                printf("command buffer failed: %s\n", [[[last error] localizedDescription] UTF8String]);
                return 1;
            }
            double dt = now() - t1;
            if (dt < best) best = dt;
        }
        // check: number of clear bits = primes of [bottom, top)
        uint64_t cnt = 0;
        for (size_t w = 0; w < words; w++) cnt += (uint64_t)__builtin_popcount(~map[w]);
        uint64_t want = primesieve::count_primes(bottom, top - 1);
        bool ok = cnt == want;
        std::string how = "count";
        if (exact) {
            how = "every bit";
            std::vector<uint32_t> ref(words, 0xffffffffu);
            primesieve::iterator it(bottom);
            for (uint64_t q = it.next_prime(); q < top; q = it.next_prime()) {
                uint64_t off = q - bottom;
                ref[off >> 6] &= ~(1u << ((off & 63) >> 1));
            }
            ok = ok && memcmp(ref.data(), map, words * 4) == 0;
        }
        printf("%s  primes %" PRIu64 " (primesieve %" PRIu64 ", checked: %s)  sieve %.3f s for %.3g numbers = %.3g integers/s"
               "  (%.3f ms per iteration; state init %.2f s)\n",
               ok ? "ok  " : "FAIL", cnt, want, how.c_str(), best, (double)iters * (double)span, (double)iters * (double)span / best,
               1000.0 * best / iters, tInit);
        return ok ? 0 : 1;
    }
}
