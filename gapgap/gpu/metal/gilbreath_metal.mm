// gilbreath_metal.mm -- GpuPipe (gpu/gilbreath_gpu.h) for Apple Silicon: a sieve split by prime size.
//
//   CPU threads sieve the unit with the primes below a cutoff (about 39,000): a segmented
//   wheel-30 sieve that stays in the caches, which is what a CPU core is very good at;
//   the GPU crosses off the multiples of all larger primes with CUDASieve's large-prime kernel,
//   re-written in Metal: the part that costs a CPU four fifths of its time near 1e17, and the one
//   an Apple GPU is good at (the block sieve for small primes is the one it is bad at).
//
// Both write one byte per 30 numbers (bit j of byte k: bottom + 30k + {1,7,11,13,17,19,23,29}[j]),
// into two buffers: the CPU's survivors and the GPU's hits.  Memory is shared, so nothing is copied.
// The merged bytes are then counted, turned into the row of half-gaps and into row D by CPU
// threads here (kernels.h, the code of the CPU path), and Worker::run_arrays checks and finishes
// the unit exactly as for the CUDA path.
//
// GILBREATH_METAL_THREADS=n   helper threads for the CPU parts (default: all but four cores)
// GILBREATH_METAL_CUTOFF=n    how many of the primes above 37 the CPU takes (default 4096)
//
// Build: see Makefile.metal.  The large-prime kernel follows CUDASieve (GPL-3.0), so this file
// can only be passed on under the GPL-3.0 as well.

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include "../gilbreath_gpu.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>

#include <primesieve.hpp>

#include "../../kernels.h"

#include <arm_acle.h>
#include <arm_neon.h>

namespace {

const uint64_t MARGIN = 1ull << 22;  // numbers sieved beyond hi at least (the lookahead needs kmax primes)
const uint32_t BLK = 4096;           // bytes per counting block
const uint8_t W30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
const uint8_t LOOKUP30[30] = {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 3, 0, 0, 0, 4, 0, 5, 0, 0, 0, 6, 0, 0, 0, 0, 0, 7};

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

uint64_t isqrt64(uint64_t x) {
    uint64_t r = (uint64_t)std::sqrt((double)x);
    while (r > 0 && (r > 4294967295ull || r * r > x)) r--;
    while (r < 4294967295ull && (r + 1) * (r + 1) <= x) r++;
    return r;
}

NSString* const kSource = @R"MSL(
#include <metal_stdlib>
using namespace metal;

struct LgParams {
    uint bigSieveBits;  // the iteration spans 2 * bigSieveBits numbers
    uint primeListLength;
    uint log2Span;
    uint iter;          // number of this iteration, counted from the start of the unit
    uint cutoff;        // the primes from this index on are handled here
    uint byteBase;      // byte that holds the first number of this iteration
    uint rem;           // (first number of this iteration - bottom) mod 30
};

constant uint wheel30Inc[8] = {6, 4, 2, 4, 2, 4, 6, 2};
constant uchar bitOf30[30] = {8, 0, 8, 8, 8, 8, 8, 1, 8, 8, 8, 2, 8, 3, 8, 8, 8, 4, 8, 5, 8, 8, 8, 6, 8, 8, 8, 8, 8, 7};

// One thread per large prime.  next[i]: offset of its next multiple from the start of the
// iteration in which it falls, and its place in the wheel; away[i]: the number of that iteration.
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

// Runs f(t, begin, end) on `threads` threads over [0, n), handed out in pieces of `chunk` on
// demand: the cores of an Apple chip differ a lot in speed, equal shares would wait for the
// slowest.
template <class F>
void parallel(unsigned threads, uint64_t n, uint64_t chunk, F f) {
    if (threads < 1) threads = 1;
    std::atomic<uint64_t> next{0};
    std::vector<std::thread> th;
    for (unsigned t = 0; t < threads; t++)
        th.emplace_back([&, t]() {
            for (;;) {
                const uint64_t a = next.fetch_add(chunk);
                if (a >= n) break;
                f(t, a, std::min(n, a + chunk));
            }
        });
    for (auto& x : th) x.join();
}

}  // namespace

// =============================================================================================

struct GpuPipe::Impl {
    Config cfg;
    std::string devName;
    id<MTLDevice> dev = nil;
    id<MTLCommandQueue> queue = nil;
    id<MTLComputePipelineState> psLg = nil;
    id<MTLBuffer> bPrimes = nil, bNext = nil, bAway = nil;
    id<MTLBuffer> bMaskSet[2] = {nil, nil};

    std::vector<uint32_t> primes;  // every prime in (37, sqrt(csMaxTop - 1)]
    std::vector<uint8_t> pre;      // survivors of 7, 11, 13, 17, 19, period 323323 bytes
    uint32_t cutoff = 4096;        // the CPU takes primes[0 .. cutoff) (and 23..37); the GPU the rest
    uint32_t bigSieveBits = 0, log2Span = 0;
    uint64_t span = 0, csMaxTop = 0, maxBytes = 0, capBytes = 0;
    unsigned threads = 8;
    uint8_t BIT30[30];
    uint8_t wsum[256];  // sum of the residues of the set bits of a byte

    // One set of buffers per unit under way.  With cfg.asyncCopy there are two: the rows of one
    // unit are made (by a thread of their own) while the next unit is sieved into the other set.
    int nsets = 1;
    uint8_t* svSet[2] = {nullptr, nullptr};  // the CPU's survivors, then survivors of both: the primes
    std::vector<uint32_t> blkCntSet[2];      // primes per block of BLK bytes
    std::vector<uint64_t> blkOffSet[2];      // primes before the block
    // the set in use by the code below (sieve() and make_rows() set these first)
    uint8_t* sv = nullptr;

    struct Cur {
        bool valid = false;
        int set = 0;
        uint64_t lo = 0, hi = 0, bottom = 0, nbytes = 0;
    } cur;
    int lastSet = 1;

    // rows() in the background (asyncCopy)
    std::thread bg;
    bool bgActive = false;
    int bgSet = -1;
    struct Pending {
        bool ok = false;
        std::string err;
        std::vector<GpuExc> exc;
        uint64_t rdSum = 0;
        double tExtract = 0, tDense = 0;
    } pend;

    bool make_rows(int set, uint64_t bottom, uint64_t nbytes, uint64_t nG, uint64_t nD, uint8_t* g1, uint8_t* rd,
                   std::vector<GpuExc>& excOut, uint64_t& rdSumOut, double& tExtract, double& tDense, std::string& err) const;

    // The CPU's part for the bytes [b0, b1): the pattern of 7..19, then 23..37 and primes[0..cu),
    // residue class by residue class (a multiple p*k with k = W30[i] mod 30 recurs every p bytes
    // and always hits the same bit).
    void small_sieve(uint8_t* sv, uint64_t bottom, uint64_t b0, uint64_t b1, uint32_t cu) const {
        static const uint32_t four[4] = {23, 29, 31, 37};
        const size_t np = (size_t)cu + 4;
        std::vector<uint32_t> off(8 * np);
        std::vector<uint8_t> msk(8 * np);
        const uint64_t N0 = bottom + 30 * b0;
        for (size_t j = 0; j < np; j++) {
            const uint64_t p = j < 4 ? four[j] : primes[j - 4];
            const uint64_t k0 = (N0 + p - 1) / p;
            for (int i = 0; i < 8; i++) {
                const uint64_t k = k0 + ((W30[i] + 30 - k0 % 30) % 30);
                const uint64_t n = p * k;
                off[8 * j + i] = (uint32_t)((n - N0) / 30);
                msk[8 * j + i] = (uint8_t)~(1u << BIT30[n % 30]);
            }
        }
        const uint32_t S = 128 * 1024;  // segment: measured best on an M4 Max (64 and 512 KiB are slower)
        const uint32_t preLen = (uint32_t)pre.size();
        uint32_t a = (uint32_t)((bottom / 30 + b0) % preLen);
        for (uint64_t s = b0; s < b1; s += S) {
            const uint32_t len = (uint32_t)std::min<uint64_t>(S, b1 - s);
            uint8_t* seg = sv + s;
            for (uint32_t done = 0; done < len;) {
                const uint32_t c = std::min(len - done, preLen - a);
                memcpy(seg + done, pre.data() + a, c);
                done += c;
                a = (a + c) % preLen;
            }
            for (size_t j = 0; j < np; j++) {
                const uint32_t p = j < 4 ? four[j] : primes[j - 4];
                for (int i = 0; i < 8; i++) {
                    uint32_t o = off[8 * j + i];
                    const uint8_t m = msk[8 * j + i];
                    if (len > 3 * p) {  // four hits per round: their addresses do not wait for each other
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
    }

    // The prime with index k (0-based) among the primes of sv, by the block offsets.
    uint64_t prime_at(const uint8_t* sv, const std::vector<uint64_t>& blkOff, uint64_t bottom, uint64_t nbytes, uint64_t k) const {
        const uint64_t nBlk = (nbytes + BLK - 1) / BLK;
        uint64_t b = (uint64_t)(std::upper_bound(blkOff.begin(), blkOff.begin() + nBlk, k) - blkOff.begin()) - 1;
        uint64_t left = k - blkOff[b];
        for (uint64_t i = b * BLK; i < nbytes; i++) {
            unsigned s = sv[i];
            const unsigned c = (unsigned)__builtin_popcount(s);
            if (left >= c) {
                left -= c;
                continue;
            }
            while (left--) s &= s - 1;
            return bottom + 30 * i + W30[__builtin_ctz(s)];
        }
        return 0;
    }
};

std::string GpuPipe::describe() const {
    char b[512];
    snprintf(b, sizeof b,
             "%s (Metal), split sieve: %u CPU threads take the primes below %u, the GPU the %zu above (%.3g numbers per pass); "
             "shared memory %.1f GiB%s",
             p->devName.c_str(), p->threads, p->cutoff < p->primes.size() ? p->primes[p->cutoff] : 0, p->primes.size() - p->cutoff,
             (double)p->span, 2.0 * p->nsets * (double)p->maxBytes / 1073741824.0,
             p->nsets == 2 ? ", rows of one unit made while the next is sieved" : "");
    return b;
}

size_t GpuPipe::bufferBytes() const { return (size_t)p->capBytes; }

GpuPipe* GpuPipe::create(const Config& c, std::string& err) {
    GpuPipe* g = new GpuPipe();
    Impl* p = g->p = new Impl();
    p->cfg = c;
    auto fail = [&](const std::string& m) -> GpuPipe* {
        err = m;
        delete g;
        return nullptr;
    };
    if (c.D < 2 || (c.D & (c.D - 1)) || c.D > 4096) return fail("D must be a power of two");
    if (c.kmax < c.D) return fail("kmax must be at least D");
    if (c.minLo < (1ull << 40)) return fail("the GPU sieve needs lo >= 2^40");
    if (c.maxHi <= c.minLo || c.maxSpan == 0 || c.maxHi > (1ull << 62)) return fail("bad range");
    if (c.verify) return fail("--gpu-verify is not available with the Metal backend");
    if (c.bigSieveKB != 4096 && c.bigSieveKB != 8192) return fail("the Metal backend takes --gpu-kb 4096 or 8192");

    @autoreleasepool {
        p->dev = MTLCreateSystemDefaultDevice();
        if (!p->dev) return fail("no Metal device");
        p->devName = [[p->dev name] UTF8String];
        NSError* e = nil;
        id<MTLLibrary> lib = [p->dev newLibraryWithSource:kSource options:nil error:&e];
        if (!lib) return fail(std::string("Metal: ") + [[e localizedDescription] UTF8String]);
        p->psLg = [p->dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"bigSieveLg30"] error:&e];
        if (!p->psLg) return fail(std::string("Metal: ") + [[e localizedDescription] UTF8String]);
        p->queue = [p->dev newCommandQueue];

        for (int r = 0; r < 30; r++) p->BIT30[r] = 8;
        for (int j = 0; j < 8; j++) p->BIT30[W30[j]] = (uint8_t)j;
        for (int v = 0; v < 256; v++) {
            unsigned s = 0;
            for (int j = 0; j < 8; j++)
                if (v >> j & 1) s += W30[j];
            p->wsum[v] = (uint8_t)s;  // at most 120
        }
        p->bigSieveBits = c.bigSieveKB * 8192;
        p->span = 2ull * p->bigSieveBits;
        p->log2Span = (uint32_t)__builtin_ctzll(p->span);
        p->csMaxTop = c.maxHi + MARGIN + 4 * p->span;
        primesieve::generate_primes(38, isqrt64(p->csMaxTop - 1), &p->primes);
        if (const char* s = getenv("GILBREATH_METAL_CUTOFF")) p->cutoff = (uint32_t)atol(s);
        if (p->cutoff > p->primes.size()) p->cutoff = (uint32_t)p->primes.size();
        const unsigned hw = std::thread::hardware_concurrency();
        p->threads = hw > 6 ? hw - 4 : 2;
        if (const char* s = getenv("GILBREATH_METAL_THREADS")) p->threads = (unsigned)std::max(1L, atol(s));

        p->pre.resize(7 * 11 * 13 * 17 * 19);
        for (uint32_t a = 0; a < p->pre.size(); a++) {
            uint8_t m = 0;
            for (int j = 0; j < 8; j++) {
                const uint64_t v = 30ull * a + W30[j];
                if (v % 7 && v % 11 && v % 13 && v % 17 && v % 19) m |= (uint8_t)(1u << j);
            }
            p->pre[a] = m;
        }

        const uint64_t maxIters = (c.maxSpan + 30 + MARGIN + p->span - 1) / p->span;
        p->maxBytes = maxIters * p->span / 30 + 64;
        const double lnx = std::log((double)c.minLo);
        p->capBytes = (uint64_t)((double)c.maxSpan / (lnx - 1.2)) + (uint64_t)c.kmax + (1ull << 20);
        const size_t n = p->primes.size();
        p->bPrimes = [p->dev newBufferWithBytes:p->primes.data() length:std::max<size_t>(n, 1) * 4 options:MTLResourceStorageModeShared];
        p->bNext = [p->dev newBufferWithLength:std::max<size_t>(n, 1) * 4 options:MTLResourceStorageModeShared];
        p->bAway = [p->dev newBufferWithLength:std::max<size_t>(n, 1) * 2 options:MTLResourceStorageModeShared];
        if (!p->bPrimes || !p->bNext || !p->bAway) return fail("out of memory for the sieve buffers");
        p->nsets = c.asyncCopy ? 2 : 1;
        for (int k = 0; k < p->nsets; k++) {
            p->bMaskSet[k] = [p->dev newBufferWithLength:(size_t)(p->maxBytes / 4 + 2) * 4 options:MTLResourceStorageModeShared];
            p->svSet[k] = (uint8_t*)malloc((size_t)p->maxBytes + 64);
            if (!p->bMaskSet[k] || !p->svSet[k]) return fail("out of memory for the sieve buffers");
            p->blkCntSet[k].resize((size_t)(p->maxBytes / BLK + 2));
            p->blkOffSet[k].resize((size_t)(p->maxBytes / BLK + 2));
        }
    }
    return g;
}

GpuPipe::~GpuPipe() {
    if (!p) return;
    if (p->bgActive) p->bg.join();
    free(p->svSet[0]);
    free(p->svSet[1]);
    delete p;
}

bool GpuPipe::compute(uint64_t lo, uint64_t hi, uint8_t* g1, uint8_t* rd, GpuUnit& out, std::string& err) {
    return sieve(lo, hi, out, err) && rows(g1, rd, out, err) && landed(out, err);
}

uint8_t* GpuPipe::hostAlloc() { return (uint8_t*)malloc((size_t)p->capBytes); }
void GpuPipe::hostFree(uint8_t* h) { free(h); }

// Waits for the rows that rows() is making in the background (asyncCopy).
bool GpuPipe::landed(GpuUnit& out, std::string& err) {
    Impl& I = *p;
    if (!I.bgActive) return true;
    I.bg.join();
    I.bgActive = false;
    I.bgSet = -1;
    if (!I.pend.ok) {
        err = I.pend.err;
        return false;
    }
    out.exc = std::move(I.pend.exc);
    out.rdSum = I.pend.rdSum;
    out.t_extract = I.pend.tExtract;
    out.t_dense = I.pend.tDense;
    out.t_total += I.pend.tExtract + I.pend.tDense;
    return true;
}

// The primes of [lo, top): CPU and GPU sieve side by side, then the two byte arrays are merged
// and counted.
bool GpuPipe::sieve(uint64_t lo, uint64_t hi, GpuUnit& out, std::string& err) {
    Impl& I = *p;
    const Config& c = I.cfg;
    I.cur.valid = false;
    auto fail = [&](const std::string& m) {
        err = m;
        return false;
    };
    out = GpuUnit();
    out.lo = lo;
    out.hi = hi;
    if (lo < c.minLo || hi <= lo || hi > c.maxHi || hi - lo > c.maxSpan) return fail("unit outside the configured range");

    const int set = I.nsets == 2 ? 1 - I.lastSet : 0;
    if (I.bgActive && (I.nsets == 1 || I.bgSet == set)) return fail("sieve() while the rows of these buffers are still being made");
    I.lastSet = set;
    uint8_t* const sv = I.svSet[set];
    id<MTLBuffer> bMask = I.bMaskSet[set];
    std::vector<uint32_t>& blkCnt = I.blkCntSet[set];
    std::vector<uint64_t>& blkOff = I.blkOffSet[set];
    const double t0 = now();
    const uint64_t bottom = lo - lo % 30;
    const uint32_t iters = (uint32_t)((hi - bottom + MARGIN + I.span - 1) / I.span);
    const uint64_t top = bottom + (uint64_t)iters * I.span;
    const uint64_t nbytes = (top - bottom) / 30;  // whole bytes: [bottom, bottom + 30 * nbytes)
    if (nbytes + 8 > I.maxBytes || top > I.csMaxTop) return fail("unit larger than the buffers");

    // sieve with exactly the primes p <= sqrt(top - 1)
    const uint32_t nUsed = (uint32_t)(std::upper_bound(I.primes.begin(), I.primes.end(), (uint32_t)isqrt64(top - 1)) - I.primes.begin());
    const uint32_t cu = std::min(I.cutoff, nUsed);

    std::string gpuErr;
    std::thread gpuThread([&]() {
        @autoreleasepool {
            if (nUsed == cu) {
                memset([bMask contents], 0, (size_t)(nbytes / 4 + 2) * 4);
                return;
            }
            uint32_t* next = (uint32_t*)[I.bNext contents];
            uint16_t* away = (uint16_t*)[I.bAway contents];
            // where every large prime first hits at or above bottom (CUDASieve's getNextMult30)
            parallel(4, nUsed - cu, 65536, [&](unsigned, uint64_t a, uint64_t b) {
                for (uint64_t x = a; x < b; x++) {
                    const uint32_t i = cu + (uint32_t)x;
                    uint64_t nn = 0;
                    const uint64_t pr = I.primes[i];
                    uint64_t q = bottom / pr;
                    nn |= (q / 30) << 3;
                    nn |= LOOKUP30[q % 30];
                    while (pr * ((30 * (nn >> 3)) + W30[nn & 7]) < bottom) nn++;
                    q = pr * ((30 * (nn >> 3)) + W30[nn & 7]) - bottom;
                    away[i] = (uint16_t)(q >> I.log2Span);
                    next[i] = (uint32_t)(((q & (I.span - 1)) << 3) + (nn & 7));
                }
            });
            const uint32_t CH = 32;  // passes per command buffer
            NSMutableArray<id<MTLCommandBuffer>>* cbs = [NSMutableArray array];
            for (uint32_t it0 = 0; it0 < iters; it0 += CH) {
                id<MTLCommandBuffer> cb = [I.queue commandBuffer];
                if (it0 == 0) {  // the GPU clears its own hits first
                    id<MTLBlitCommandEncoder> blit = [cb blitCommandEncoder];
                    [blit fillBuffer:bMask range:NSMakeRange(0, (NSUInteger)(nbytes / 4 + 2) * 4) value:0];
                    [blit endEncoding];
                }
                id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
                [enc setComputePipelineState:I.psLg];
                [enc setBuffer:I.bPrimes offset:0 atIndex:0];
                [enc setBuffer:I.bNext offset:0 atIndex:1];
                [enc setBuffer:I.bAway offset:0 atIndex:2];
                [enc setBuffer:bMask offset:0 atIndex:3];
                for (uint32_t it = it0; it < it0 + CH && it < iters; it++) {
                    const uint64_t g = (uint64_t)it * I.span;
                    LgParams lp{I.bigSieveBits, nUsed, I.log2Span, it, cu, (uint32_t)(g / 30), (uint32_t)(g % 30)};
                    [enc setBytes:&lp length:sizeof lp atIndex:4];
                    [enc dispatchThreads:MTLSizeMake(nUsed - cu, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
                }
                [enc endEncoding];
                [cb commit];
                [cbs addObject:cb];
            }
            for (id<MTLCommandBuffer> cb in cbs) {
                [cb waitUntilCompleted];
                if ([cb status] != MTLCommandBufferStatusCompleted && gpuErr.empty())
                    gpuErr = std::string("Metal: ") + ([cb error] ? [[[cb error] localizedDescription] UTF8String] : "command buffer not completed");
            }
        }
    });
    parallel(I.threads, nbytes, 4 * 1024 * 1024, [&](unsigned, uint64_t b0, uint64_t b1) { I.small_sieve(sv, bottom, b0, b1, cu); });
    gpuThread.join();
    if (!gpuErr.empty()) return fail(gpuErr);
    const double t1 = now();

    // merge: a prime survived the CPU's primes and was not hit by the GPU's
    const uint8_t* mask = (const uint8_t*)[bMask contents];
    const uint64_t nBlk = (nbytes + BLK - 1) / BLK;
    const uint64_t loRem = lo - bottom, hiByte = (hi - bottom) / 30, hiRem = (hi - bottom) % 30;
    std::vector<uint64_t> Mt(I.threads, 0), St(I.threads, 0);
    static const uint8_t idx16[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    static const uint8_t wLo[16] = {0, 1, 7, 8, 11, 12, 18, 19, 13, 14, 20, 21, 24, 25, 31, 32};        // residues of bits 0..3
    static const uint8_t wHi[16] = {0, 17, 19, 36, 23, 40, 42, 59, 29, 46, 48, 65, 52, 69, 71, 88};     // residues of bits 4..7
    parallel(I.threads, nBlk, 256, [&](unsigned t, uint64_t ba, uint64_t bb) {
        uint64_t M = Mt[t], S = St[t];
        const uint8x16_t vIdx = vld1q_u8(idx16), vLo = vld1q_u8(wLo), vHi = vld1q_u8(wHi), v15 = vdupq_n_u8(15);
        for (uint64_t b = ba; b < bb; b++) {
            const uint64_t i0 = b * BLK, i1 = std::min(nbytes, i0 + BLK);
            uint8_t* s = sv + i0;
            const uint8_t* m = mask + i0;
            const size_t len = (size_t)(i1 - i0);
            if (b > 0 && i1 <= hiByte && len == BLK) {  // a whole block below hi: 16 bytes at a time
                uint32_t cnt = 0;
                for (size_t i = 0; i < BLK; i += 16) {
                    const uint8x16_t v = vbicq_u8(vld1q_u8(s + i), vld1q_u8(m + i));
                    vst1q_u8(s + i, v);
                    const uint8x16_t pc = vcntq_u8(v);
                    const uint64_t c = vaddlvq_u8(pc);
                    const uint64_t wi = (uint64_t)vaddlvq_u16(vmull_u8(vget_low_u8(pc), vget_low_u8(vIdx))) +
                                        (uint64_t)vaddlvq_u16(vmull_u8(vget_high_u8(pc), vget_high_u8(vIdx)));
                    const uint64_t ws = vaddlvq_u8(vaddq_u8(vqtbl1q_u8(vLo, vandq_u8(v, v15)), vqtbl1q_u8(vHi, vshrq_n_u8(v, 4))));
                    cnt += (uint32_t)c;
                    S += c * (bottom + 30 * (i0 + i)) + 30 * wi + ws;
                }
                M += cnt;
                blkCnt[b] = cnt;
                continue;
            }
            for (size_t i = 0; i < len; i++) s[i] &= (uint8_t)~m[i];
            if (b == 0)  // numbers below lo are not part of the unit
                for (int j = 0; j < 8; j++)
                    if (W30[j] < loRem) s[0] &= (uint8_t)~(1u << j);
            uint32_t cnt = 0;
            for (size_t i = 0; i < len; i++) {
                const unsigned v = s[i];
                const unsigned pc = (unsigned)__builtin_popcount(v);
                cnt += pc;
                const uint64_t ib = i0 + i;
                if (ib < hiByte) {  // primes below hi: count and sum
                    M += pc;
                    S += (uint64_t)pc * (bottom + 30 * ib) + I.wsum[v];
                } else if (ib == hiByte) {
                    for (int j = 0; j < 8; j++)
                        if ((v >> j & 1) && W30[j] < hiRem) {
                            M++;
                            S += bottom + 30 * ib + W30[j];
                        }
                }
            }
            blkCnt[b] = cnt;
        }
        Mt[t] = M;
        St[t] = S;
    });
    uint64_t total = 0;
    for (uint64_t b = 0; b < nBlk; b++) {
        blkOff[b] = total;
        total += blkCnt[b];
    }
    for (unsigned t = 0; t < I.threads; t++) {
        out.M += Mt[t];
        out.psum += St[t];
    }
    out.nBitmap = total;
    if (out.M == 0 || total < out.M + (uint64_t)c.kmax) return fail("not enough primes in the buffers for the lookahead");
    out.nG = out.M + (uint64_t)c.kmax - 1;
    out.nD = out.nG - (uint64_t)(c.D - 1);
    if (out.nG + 64 > I.capBytes) return fail("more primes than the buffers hold");
    out.first = I.prime_at(sv, blkOff, bottom, nbytes, 0);
    out.lastPrime = I.prime_at(sv, blkOff, bottom, nbytes, out.nG);
    if (out.first < lo || out.lastPrime == 0) return fail("prime lookup inconsistent");
    const double t2 = now();

    I.cur.valid = true;
    I.cur.set = set;
    I.cur.lo = lo;
    I.cur.hi = hi;
    I.cur.bottom = bottom;
    I.cur.nbytes = nbytes;
    out.t_sieve = t1 - t0;
    out.t_count = t2 - t1;
    out.t_total = t2 - t0;
    return true;
}

// The row of half-gaps of the stream q_0 .. q_nG and row D of it, from the primes of one buffer
// set straight into the host arrays.
bool GpuPipe::Impl::make_rows(int set, uint64_t bottom, uint64_t nbytes, uint64_t nG, uint64_t nD, uint8_t* g1, uint8_t* rd,
                              std::vector<GpuExc>& excOut, uint64_t& rdSumOut, double& tExtract, double& tDense, std::string& err) const {
    const uint8_t* const sv = svSet[set];
    const std::vector<uint64_t>& blkOff = blkOffSet[set];
    const double t2 = now();
    excOut.clear();
    rdSumOut = 0;

    // gaps: thread by thread over the blocks up to the one that holds q_nG
    const uint64_t nBlkAll = (nbytes + BLK - 1) / BLK;
    const uint64_t lastBlk = (uint64_t)(std::upper_bound(blkOff.begin(), blkOff.begin() + nBlkAll, nG) - blkOff.begin()) - 1;
    const uint64_t XC = 256;  // blocks per piece
    std::vector<std::vector<GpuExc>> excT((size_t)((lastBlk + 1 + XC - 1) / XC));
    std::vector<int> bad(excT.size(), 0);
    parallel(threads, lastBlk + 1, XC, [&](unsigned, uint64_t ba, uint64_t bb) {
        const size_t t = (size_t)(ba / XC);
        uint64_t k = blkOff[ba];  // index of the first prime of this piece
        uint64_t prev = 0;
        if (k > 0) {  // the prime before this piece
            uint64_t i = ba * BLK;
            while (i > 0 && sv[i - 1] == 0) i--;
            if (i == 0) {
                bad[t] = 1;  // the block offsets say there is one
                return;
            }
            prev = bottom + 30 * (i - 1) + W30[31 - __builtin_clz((unsigned)sv[i - 1])];
        }
        // Block by block: first the primes as offsets from the block's first number (eight bytes
        // of the sieve at a time, four bits per round whether they are there or not, so that the
        // branches are few and predictable), then their gaps in one plain loop.
        std::vector<uint32_t> pos((size_t)BLK * 8 + 8);
        for (uint64_t b = ba; b < bb; b++) {
            const uint64_t i0 = b * BLK;
            const size_t len = (size_t)(std::min(nbytes, i0 + BLK) - i0);
            uint32_t* o = pos.data();
            for (size_t w = 0; w < len; w += 8) {
                uint64_t x;
                memcpy(&x, sv + i0 + w, 8);  // sv has slack behind nbytes
                if (w + 8 > len) x &= (1ull << (8 * (len - w))) - 1;
                uint32_t* const oe = o + __builtin_popcountll(x);
                const uint32_t nb = (uint32_t)(30 * w);
                do {
                    for (int r = 0; r < 4; r++) {
                        const uint32_t tz = (uint32_t)__clzll(__rbitll(x));  // 64 when x is 0: the entry is then never used
                        o[r] = nb + 30 * (tz >> 3) + W30[tz & 7];
                        x &= x - 1;
                    }
                    o += 4;
                } while (o < oe);
                o = oe;
            }
            const size_t cnt = (size_t)(o - pos.data());
            if (!cnt) continue;
            const uint64_t base = bottom + 30 * i0;
            if (k >= 1) {  // the gap that ends at the block's first prime
                if (k > nG) return;
                const uint64_t h = (base + pos[0] - prev) >> 1;
                g1[k - 1] = (uint8_t)h;
                if (h >= 256) {
                    if (h > 65535) {
                        bad[t] = 2;
                        return;
                    }
                    excT[t].push_back(GpuExc{k - 1, (uint32_t)h});
                }
            }
            k++;  // now the index of the block's second prime; the gaps inside the block follow
            size_t m = cnt - 1;
            bool last = false;
            if (k > nG) {
                m = 0;
                last = true;
            } else if (m > nG - k + 1) {
                m = (size_t)(nG - k + 1);
                last = true;
            }
            uint8_t* dst = g1 + (k - 1);
            uint32_t big = 0;
            for (size_t j = 0; j < m; j++) {
                const uint32_t h = (pos[j + 1] - pos[j]) >> 1;
                dst[j] = (uint8_t)h;
                big |= h;
            }
            if (big >= 256)
                for (size_t j = 0; j < m; j++) {
                    const uint32_t h = (pos[j + 1] - pos[j]) >> 1;
                    if (h >= 256) excT[t].push_back(GpuExc{k - 1 + j, h});
                }
            if (last) return;
            k += m;
            prev = base + pos[cnt - 1];
        }
    });
    for (size_t t = 0; t < excT.size(); t++) {
        if (bad[t]) {
            err = bad[t] == 2 ? "a prime gap of 131072 or more" : "gap extraction: no prime before a block";
            return false;
        }
        excOut.insert(excOut.end(), excT[t].begin(), excT[t].end());
    }
    const double t3 = now();

    // row D, tile by tile, with the kernels of the CPU path
    const int D = cfg.D;
    const uint64_t T = 8192;
    std::vector<uint64_t> sums(threads, 0);
    parallel(threads, nD, 64 * T, [&](unsigned t, uint64_t xa, uint64_t xb) {
        std::vector<uint8_t> tb(T + (size_t)D + 64);
        uint64_t S = sums[t];
        for (uint64_t x = xa; x < xb; x += T) {
            const size_t n = (size_t)std::min<uint64_t>(T, xb - x);
            const uint8_t* g = g1 + x;
            uint8_t* dst = rd + x;
            if (D >= 4) {
                abd8_out(tb.data(), g, n + (size_t)D - 2);
                for (int r = 2; r + 2 <= D - 2; r += 2) abd8_inplace2(tb.data(), n + (size_t)(D - r - 2));
                abd8_out2(dst, tb.data(), n);
            } else {
                for (size_t i = 0; i < n; i++) dst[i] = ad8(g[i], g[i + 1]);
            }
            S += sum8(dst, n);
        }
        sums[t] = S;
    });
    for (unsigned t = 0; t < threads; t++) rdSumOut += sums[t];
    const double t4 = now();
    tExtract = t3 - t2;
    tDense = t4 - t3;
    return true;
}

// Starts (asyncCopy) or does the rows of the unit just sieved; landed() says when they are there.
bool GpuPipe::rows(uint8_t* g1, uint8_t* rd, GpuUnit& out, std::string& err) {
    Impl& I = *p;
    auto fail = [&](const std::string& m) {
        err = m;
        return false;
    };
    if (!I.cur.valid || I.cur.lo != out.lo || I.cur.hi != out.hi) return fail("rows() without the sieve of this unit");
    if (I.bgActive) return fail("rows() before the previous unit has landed");
    I.cur.valid = false;
    const int set = I.cur.set;
    const uint64_t bottom = I.cur.bottom, nbytes = I.cur.nbytes, nG = out.nG, nD = out.nD;
    if (I.nsets == 1) {
        double tE = 0, tD = 0;
        if (!I.make_rows(set, bottom, nbytes, nG, nD, g1, rd, out.exc, out.rdSum, tE, tD, err)) return false;
        out.t_extract = tE;
        out.t_dense = tD;
        out.t_total += tE + tD;
        return true;
    }
    I.pend = Impl::Pending();
    I.bgSet = set;
    I.bgActive = true;
    Impl* ip = p;
    I.bg = std::thread([=]() {
        ip->pend.ok = ip->make_rows(set, bottom, nbytes, nG, nD, g1, rd, ip->pend.exc, ip->pend.rdSum, ip->pend.tExtract, ip->pend.tDense,
                                    ip->pend.err);
    });
    return true;
}
