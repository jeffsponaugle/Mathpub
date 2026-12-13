// gilbreath_gpu.cu -- device side of the GPU path (see gilbreath_gpu.h).
//
// Bitmap layout (CUDASieve's big sieve): odd numbers only; bit b of 32-bit word w stands for
// n = bottom + 64*w + 2*b + 1, and a set bit means composite.  All kernels use blocks of 256
// threads, one bitmap word per thread in the count and gap kernels.

#include "gilbreath_gpu.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include <cuda_runtime.h>
#include <primesieve.hpp>

#include "CUDASieve/cudasieve.hpp"

namespace {

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

const unsigned NT = 256;         // threads per block in every kernel
const unsigned MAXBACK = 128;    // words scanned back for the previous prime: gaps below 8192
const unsigned EXC_CAP = 1u << 20;
const uint64_t MARGIN = 1ull << 22;  // numbers sieved beyond hi at least (the lookahead needs kmax primes)

struct DevExc {
    unsigned long long idx;
    unsigned int h;
    unsigned int pad;
};

// ---------------------------------------------------------------------------------------------
// Numbers below lo in the first word are not part of the unit: mark them composite.
// ---------------------------------------------------------------------------------------------
__global__ void k_mask_low(uint32_t* bm, uint32_t nbits) {
    bm[0] |= nbits >= 32 ? 0xffffffffu : ((1u << nbits) - 1u);
}

// ---------------------------------------------------------------------------------------------
// count: primes per block of 256 words -> blkCnt; over the positions below hiPos (the numbers
// below hi) the number of primes -> acc[0] and their sum mod 2^64 -> acc[1].
// ---------------------------------------------------------------------------------------------
__global__ void k_count(const uint32_t* __restrict__ bm, uint32_t* __restrict__ blkCnt, unsigned long long* acc,
                        unsigned long long bottom, unsigned long long hiPos) {
    __shared__ uint32_t s_c[8];
    __shared__ uint32_t s_cl[8];
    __shared__ unsigned long long s_ps[8];
    const unsigned tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    const unsigned long long w = (unsigned long long)blockIdx.x * NT + tid;
    const uint32_t m = ~bm[w];
    uint32_t c = __popc(m);
    const unsigned long long pos0 = w * 32;
    uint32_t ml = m;  // the primes below hi
    if (pos0 + 32 > hiPos) ml = pos0 >= hiPos ? 0u : (m & ((1u << (uint32_t)(hiPos - pos0)) - 1u));
    uint32_t cl = __popc(ml);
    // sum of bottom + 64w + 2b + 1 over the set bits b of ml
    uint32_t sb = __popc(ml & 0xAAAAAAAAu) + 2u * __popc(ml & 0xCCCCCCCCu) + 4u * __popc(ml & 0xF0F0F0F0u) +
                  8u * __popc(ml & 0xFF00FF00u) + 16u * __popc(ml & 0xFFFF0000u);
    unsigned long long ps = (unsigned long long)cl * (bottom + 64ull * w + 1ull) + 2ull * sb;
    for (int d = 16; d > 0; d >>= 1) {
        c += __shfl_down_sync(0xffffffffu, c, d);
        cl += __shfl_down_sync(0xffffffffu, cl, d);
        ps += __shfl_down_sync(0xffffffffu, ps, d);
    }
    if (lane == 0) {
        s_c[warp] = c;
        s_cl[warp] = cl;
        s_ps[warp] = ps;
    }
    __syncthreads();
    if (tid == 0) {
        uint32_t tc = 0, tcl = 0;
        unsigned long long tps = 0;
        for (int i = 0; i < 8; i++) {
            tc += s_c[i];
            tcl += s_cl[i];
            tps += s_ps[i];
        }
        blkCnt[blockIdx.x] = tc;
        if (tcl) {
            atomicAdd(&acc[0], (unsigned long long)tcl);
            atomicAdd(&acc[1], tps);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// gaps: the k-th prime of the bitmap (k >= 1) writes h = (p_k - p_{k-1})/2 mod 256 to g1[k-1].
// k comes from the block offset (prefix sum of blkCnt, made on the host) plus a prefix sum of
// the popcounts inside the block.  The previous prime of a word's first prime is found by
// scanning back at most MAXBACK words.  h >= 256 goes to the exception list as well.
// Only the gaps 0 .. nG-1 are written.  ctr[0] = number of exceptions, ctr[1] = error flags.
// ---------------------------------------------------------------------------------------------
__global__ void k_extract(const uint32_t* __restrict__ bm, const unsigned long long* __restrict__ blkOff,
                          uint8_t* __restrict__ g1, unsigned long long nG, DevExc* exc, unsigned int* ctr) {
    __shared__ uint32_t s_wt[8];
    const unsigned tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    const unsigned long long w = (unsigned long long)blockIdx.x * NT + tid;
    uint32_t m = ~bm[w];
    const uint32_t c = __popc(m);
    uint32_t s = c;  // -> inclusive prefix sum inside the warp
    for (unsigned d = 1; d < 32; d <<= 1) {
        uint32_t t = __shfl_up_sync(0xffffffffu, s, d);
        if (lane >= d) s += t;
    }
    if (lane == 31) s_wt[warp] = s;
    __syncthreads();
    if (!m) return;
    uint32_t base = s - c;
    for (unsigned i = 0; i < warp; i++) base += s_wt[i];
    unsigned long long k = blkOff[blockIdx.x] + base;  // stream index of this word's first prime
    int b = __ffs((int)m) - 1;
    if (k > 0 && k <= nG) {
        unsigned long long wp = w;
        uint32_t pm = 0;
        for (unsigned t = 0; t < MAXBACK && wp > 0 && !pm; t++) pm = ~bm[--wp];
        if (!pm) {
            atomicOr(&ctr[1], wp == 0 ? 2u : 1u);  // 1: gap >= 64*MAXBACK, 2: offsets inconsistent
        } else {
            const int bp = 31 - __clz((int)pm);
            const uint32_t h = 32u * (uint32_t)(w - wp) + (uint32_t)b - (uint32_t)bp;
            g1[k - 1] = (uint8_t)h;
            if (h >= 256u) {
                const unsigned e = atomicAdd(&ctr[0], 1u);
                if (e < EXC_CAP) {
                    exc[e].idx = k - 1;
                    exc[e].h = h;
                }
            }
        }
    }
    m &= m - 1;
    while (m) {
        const int b2 = __ffs((int)m) - 1;
        if (k < nG) g1[k] = (uint8_t)(b2 - b);
        k++;
        b = b2;
        m &= m - 1;
    }
}

// ---------------------------------------------------------------------------------------------
// dense: rd[i] = |..| applied `steps` times to g1[i .. i+steps], on bytes.
//
// Four bytes per 32-bit word (little endian: byte i+1 sits 8 bits above byte i), so one step is
// x <- |x - ((x >> 8) | (next << 24))| bytewise.  A thread keeps DC words of its own and DH halo
// words in registers.  A round is: publish the first DH words, read the right neighbour's, then
// up to 4*DH steps without any communication (each step invalidates one more byte at the right
// end of the halo).  The last HC threads of a block are halo for the block itself: their
// results are not stored, the next block computes them.
// ---------------------------------------------------------------------------------------------
#define DC 28
#define DH 4

__device__ __forceinline__ uint32_t absdiff4(uint32_t x, uint32_t y) {
    const uint32_t H = 0x80808080u;
    const uint32_t t = (x | H) - (y & ~H);        // per byte: low 7 bits of x-y; bit 7 = no borrow from them
    const uint32_t f = ~(x ^ y) & H;              // bit 7: top bits equal
    const uint32_t d = t ^ f;                     // x - y mod 256 per byte
    const uint32_t lt = ((~x & y) & H) | (f & ~t);  // bit 7: x < y
    const uint32_t s = lt >> 7;
    return (d ^ (s * 0xFFu)) + s;                 // negate the bytes with x < y
}

__global__ void k_dense(const uint32_t* __restrict__ g1w, uint32_t* __restrict__ rdw, int steps, unsigned hc) {
    __shared__ uint32_t s_h[DH * NT];
    const unsigned j = threadIdx.x;
    const unsigned long long base = (unsigned long long)blockIdx.x * ((NT - hc) * DC) + (unsigned long long)j * DC;
    uint32_t a[DC + DH + 1];
#pragma unroll
    for (int t = 0; t < DC; t++) a[t] = g1w[base + t];
    a[DC + DH] = 0;
    for (int left = steps; left > 0;) {
        const int s = left < 4 * DH ? left : 4 * DH;
#pragma unroll
        for (int t = 0; t < DH; t++) s_h[t * NT + j] = a[t];
        __syncthreads();
#pragma unroll
        for (int t = 0; t < DH; t++) a[DC + t] = j + 1 < NT ? s_h[t * NT + j + 1] : 0u;
        __syncthreads();
        for (int u = 0; u < s; u++) {
#pragma unroll
            for (int t = 0; t < DC + DH; t++) a[t] = absdiff4(a[t], (a[t] >> 8) | (a[t + 1] << 24));
        }
        left -= s;
    }
    if (j < NT - hc) {
#pragma unroll
        for (int t = 0; t < DC; t++) rdw[base + t] = a[t];
    }
}

// ---------------------------------------------------------------------------------------------
// Sum of the bytes b[0 .. nBytes), read as words -> acc[0] (so that the host can tell whether
// row D arrived the way the dense kernel left it).
// ---------------------------------------------------------------------------------------------
__global__ void k_sum8(const uint32_t* __restrict__ w, unsigned long long nBytes, unsigned long long* acc) {
    __shared__ unsigned long long s_s[8];
    const unsigned tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    const unsigned long long w0 = ((unsigned long long)blockIdx.x * NT + tid) * 16;  // 16 words per thread
    unsigned long long s = 0;
    for (unsigned t = 0; t < 16; t++) {
        const unsigned long long i = w0 + t;
        if (4 * i >= nBytes) break;
        uint32_t x = w[i];
        if (4 * i + 4 > nBytes) x &= (1u << (8 * (unsigned)(nBytes - 4 * i))) - 1u;
        x = (x & 0x00FF00FFu) + ((x >> 8) & 0x00FF00FFu);
        s += (x & 0xFFFFu) + (x >> 16);
    }
    for (int d = 16; d > 0; d >>= 1) s += __shfl_down_sync(0xffffffffu, s, d);
    if (lane == 0) s_s[warp] = s;
    __syncthreads();
    if (tid == 0) {
        unsigned long long t = 0;
        for (int i = 0; i < 8; i++) t += s_s[i];
        atomicAdd(&acc[0], t);
    }
}

uint64_t isqrt64(uint64_t x) {
    uint64_t r = (uint64_t)std::sqrt((double)x);
    while (r > 0 && (r > 4294967295ull || r * r > x)) r--;
    while (r < 4294967295ull && (r + 1) * (r + 1) <= x) r++;
    return r;
}

}  // namespace

// =============================================================================================

struct GpuPipe::Impl {
    Config cfg;
    std::string devName;
    CudaSieve* cs = nullptr;
    CudaSieve* cs2 = nullptr;  // verify: a second sieve with a big sieve twice as large
    uint64_t span = 0;       // numbers per sieve iteration
    uint64_t csMaxTop = 0;
    uint64_t bmWords = 0;    // bitmap capacity in words
    uint64_t capBytes = 0;   // capacity of g1 / rd in bytes, without the slack
    size_t nSievingPrimes = 0;
    static const uint64_t SLACK = 1ull << 20;  // the dense kernel reads and writes whole blocks

    uint32_t* d_bm = nullptr;
    uint32_t* d_blkCnt = nullptr;
    unsigned long long* d_blkOff = nullptr;
    unsigned long long* d_acc = nullptr;  // [0] primes below hi, [1] their sum
    unsigned int* d_ctr = nullptr;        // [0] exceptions, [1] error flags
    DevExc* d_exc = nullptr;
    uint8_t *d_g1 = nullptr, *d_rd = nullptr;
    uint32_t* d_blkCnt2 = nullptr;  // verify
    std::vector<uint32_t> h_blkCnt2;
    std::vector<uint32_t> h_blkCnt;
    std::vector<unsigned long long> h_blkOff;
    std::vector<DevExc> h_exc;

    // the unit between sieve() and rows(), and the copy to the host that rows() has started
    struct Cur {
        bool valid = false;
        uint64_t lo = 0, hi = 0, bottom = 0, top = 0, words = 0, nBlk = 0, lastBlk = 0;
        unsigned long long acc[2] = {0, 0};
    } cur;
    cudaStream_t copyStream = nullptr;
    bool copyPending = false;

    std::string err;
    bool ck(cudaError_t e, const char* what) {
        if (e == cudaSuccess) return true;
        err = std::string(what) + ": " + cudaGetErrorString(e);
        return false;
    }
    template <typename T>
    bool dalloc(T*& d, size_t bytes, const char* what) {
        void* dp = nullptr;
        if (!ck(cudaMalloc(&dp, bytes), what)) return false;
        d = (T*)dp;
        return true;
    }
    bool down(void* h, const void* d, size_t bytes, const char* what) {  // device -> host
        return ck(cudaMemcpy(h, d, bytes, cudaMemcpyDeviceToHost), what);
    }
    bool up(void* d, const void* h, size_t bytes, const char* what) {  // host -> device
        return ck(cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice), what);
    }
    // Waits for the kernels.  With asyncCopy only for those of the default stream (CUDASieve's
    // own streams have been waited for inside bitmapSieve): the copy of the unit before, on its
    // non-blocking stream, may still be under way and must not hold up the sieve.
    bool sync(const char* what) {
        if (!ck(cfg.asyncCopy ? cudaStreamSynchronize(0) : cudaDeviceSynchronize(), what)) return false;
        return ck(cudaGetLastError(), what);
    }
    // The prime with index `want` inside block `blk` (256 words), read back from the device.
    bool primeInBlock(uint64_t bottom, uint64_t blk, uint64_t want, uint64_t& prime) {
        uint32_t wbuf[NT];
        if (!down(wbuf, d_bm + blk * NT, sizeof wbuf, "read bitmap block")) return false;
        for (unsigned i = 0; i < NT; i++) {
            uint32_t m = ~wbuf[i];
            uint32_t c = (uint32_t)__builtin_popcount(m);
            if (want >= c) {
                want -= c;
                continue;
            }
            while (want--) m &= m - 1;
            prime = bottom + 64 * (blk * NT + i) + 2 * (uint64_t)__builtin_ctz(m) + 1;
            return true;
        }
        err = "bitmap block does not contain the expected prime";
        return false;
    }
};

std::string GpuPipe::describe() const {
    char b[720], bk[240] = "";
    const double bkBytes = p->cs->bitmapBucketsOn() ? 8.0 * p->cs->bitmapBucketCount() * p->cs->bitmapBucketCap() : 0.0;
    if (p->cs->bitmapBucketsOn())
        snprintf(bk, sizeof bk, ", the first %u by the block sieve, the %zu largest in %u time-ordered buckets (%.2f GiB)",
                 p->cs->bitmapSmallPrimes(), p->nSievingPrimes - p->cs->bitmapBucketFirst(), p->cs->bitmapBucketCount(),
                 bkBytes / 1073741824.0);
    else if (p->cfg.lgBuckets)
        snprintf(bk, sizeof bk, " (no buckets for the large primes: none large enough, or too large for this big sieve)");
    snprintf(b, sizeof b,
             "%s, big sieve %u kb (%.3g numbers per iteration)%s, %zu sieving primes checked against primesieve%s, "
             "device memory %.1f GiB (bitmap %.2f, rows 2 x %.2f)%s",
             p->devName.c_str(), p->cfg.bigSieveKB, (double)p->span, p->cfg.verify ? ", every unit sieved twice" : "",
             p->nSievingPrimes, bk,
             ((double)p->bmWords * 4 + 2.0 * (double)(p->capBytes + Impl::SLACK) + (double)(p->bmWords / NT) * 12 + bkBytes) / 1073741824.0,
             (double)p->bmWords * 4 / 1073741824.0, (double)(p->capBytes + Impl::SLACK) / 1073741824.0,
             p->cfg.asyncCopy ? ", page-locked host arrays, copy overlapping the next sieve" : "");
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

    cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync);  // do not spin a core while kernels run
    cudaGetLastError();
    if (!p->ck(cudaSetDevice(c.device), "cudaSetDevice")) return fail(p->err);
    cudaDeviceProp prop;
    if (!p->ck(cudaGetDeviceProperties(&prop, c.device), "cudaGetDeviceProperties")) return fail(p->err);
    p->devName = prop.name;

    // one CUDASieve object for all units
    p->cs = new CudaSieve((uint16_t)c.device);
    p->cs->setBigSieveKB(c.bigSieveKB);
    p->cs->bitmapSetBuckets(c.lgBuckets);
    p->cs->bitmapSetSmallPrimes(c.smallPrimes);
    p->span = (uint64_t)c.bigSieveKB << 14;
    p->csMaxTop = c.maxHi + MARGIN + 4 * p->span;
    int rc = p->cs->bitmapInit(p->csMaxTop, (uint16_t)c.device);
    if (rc) return fail("CudaSieve::bitmapInit failed with code " + std::to_string(rc));
    p->cs->bitmapSetChunk(256);
    if (c.verify) {
        if (c.bigSieveKB > 16384) return fail("verify needs a big sieve of at most 16384 kb");
        p->cs2 = new CudaSieve((uint16_t)c.device);
        p->cs2->setBigSieveKB(2 * c.bigSieveKB);
        rc = p->cs2->bitmapInit(p->csMaxTop, (uint16_t)c.device);
        if (rc) return fail("CudaSieve::bitmapInit (second sieve) failed with code " + std::to_string(rc));
        p->cs2->bitmapSetChunk(256);
    }
    {   // the list of sieving primes must be exactly the primes in (37, sqrt(maxTop - 1)]
        std::vector<uint32_t> ref;
        primesieve::generate_primes(38, isqrt64(p->csMaxTop - 1), &ref);
        if (ref != p->cs->bitmapSievingPrimes() || (p->cs2 && ref != p->cs2->bitmapSievingPrimes()))
            return fail("CUDASieve's list of sieving primes differs from primesieve's");
        p->nSievingPrimes = ref.size();
    }

    // sizes (with verify the number of iterations is even, for the second sieve's double span)
    uint64_t maxIters = (c.maxSpan + 64 + MARGIN + p->span - 1) / p->span;
    if (c.verify) maxIters += maxIters & 1;
    p->bmWords = maxIters * (p->span / 64);
    // primes in a window of maxSpan numbers above minLo, with room to spare (checked per unit)
    const double lnx = std::log((double)c.minLo);
    p->capBytes = (uint64_t)((double)c.maxSpan / (lnx - 1.2)) + (uint64_t)c.kmax + (1ull << 20);
    const uint64_t nBlk = p->bmWords / NT;
    const size_t bufBytes = p->capBytes + Impl::SLACK;
    if (!p->dalloc(p->d_bm, p->bmWords * sizeof(uint32_t), "bitmap") ||
        !p->dalloc(p->d_blkCnt, nBlk * sizeof(uint32_t), "block counts") ||
        !p->dalloc(p->d_blkOff, nBlk * sizeof(unsigned long long), "block offsets") ||
        !p->dalloc(p->d_acc, 2 * sizeof(unsigned long long), "accumulators") ||
        !p->dalloc(p->d_ctr, 2 * sizeof(unsigned int), "counters") ||
        !p->dalloc(p->d_exc, (size_t)EXC_CAP * sizeof(DevExc), "exception list") ||
        !p->dalloc(p->d_g1, bufBytes, "row 1") || !p->dalloc(p->d_rd, bufBytes, "row D"))
        return fail(p->err);
    // the dense kernel reads a little beyond the gaps of a unit: keep that defined
    if (!p->ck(cudaMemset(p->d_g1, 0, bufBytes), "clear row 1")) return fail(p->err);
    p->h_blkCnt.resize(nBlk);
    p->h_blkOff.resize(nBlk);
    if (c.verify) {
        if (!p->dalloc(p->d_blkCnt2, nBlk * sizeof(uint32_t), "block counts of the second sieve")) return fail(p->err);
        p->h_blkCnt2.resize(nBlk);
    }
    // A stream of its own for the copy to the host, one that does not wait for the kernels of the
    // default stream (and they not for it): the next sieve can run while the rows travel.
    if (c.asyncCopy && !p->ck(cudaStreamCreateWithFlags(&p->copyStream, cudaStreamNonBlocking), "copy stream")) return fail(p->err);
    return g;
}

GpuPipe::~GpuPipe() {
    if (!p) return;
    cudaDeviceSynchronize();
    if (p->copyStream) cudaStreamDestroy(p->copyStream);
    if (p->cs) {
        p->cs->bitmapRelease();
        delete p->cs;
    }
    if (p->cs2) {
        p->cs2->bitmapRelease();
        delete p->cs2;
    }
    cudaFree(p->d_blkCnt2);
    cudaFree(p->d_bm);
    cudaFree(p->d_blkCnt);
    cudaFree(p->d_blkOff);
    cudaFree(p->d_acc);
    cudaFree(p->d_ctr);
    cudaFree(p->d_exc);
    cudaFree(p->d_g1);
    cudaFree(p->d_rd);
    delete p;
}

bool GpuPipe::compute(uint64_t lo, uint64_t hi, uint8_t* g1, uint8_t* rd, GpuUnit& out, std::string& err) {
    return sieve(lo, hi, out, err) && rows(g1, rd, out, err) && landed(out, err);
}

uint8_t* GpuPipe::hostAlloc() {
    if (!p->cfg.asyncCopy) return (uint8_t*)malloc((size_t)p->capBytes);
    void* h = nullptr;
    if (cudaHostAlloc(&h, (size_t)p->capBytes, cudaHostAllocDefault) != cudaSuccess) {
        cudaGetLastError();
        return nullptr;
    }
    return (uint8_t*)h;
}

void GpuPipe::hostFree(uint8_t* h) {
    if (!h) return;
    if (p->cfg.asyncCopy) cudaFreeHost(h);
    else free(h);
}

// Steps 1 and 2: the bitmap of the unit and what is counted in it.  Touches neither row, so with
// asyncCopy it may run while the rows of the previous unit are still on their way to the host.
bool GpuPipe::sieve(uint64_t lo, uint64_t hi, GpuUnit& out, std::string& err) {
    Impl& I = *p;
    const Config& c = I.cfg;
    I.cur.valid = false;
    auto fail = [&](const std::string& m) {
        err = m;
        cudaGetLastError();  // leave no sticky error behind
        return false;
    };
    out = GpuUnit();
    out.lo = lo;
    out.hi = hi;
    if (lo < c.minLo || hi <= lo || hi > c.maxHi || hi - lo > c.maxSpan) return fail("unit outside the configured range");

    if (!I.ck(cudaSetDevice(c.device), "cudaSetDevice")) return fail(I.err);
    const double t0 = now();
    const uint64_t bottom = lo & ~63ull;
    uint64_t iters = (hi - bottom + MARGIN + I.span - 1) / I.span;
    if (c.verify) iters += iters & 1;
    const uint64_t top = bottom + iters * I.span;
    const uint64_t words = iters * (I.span / 64);
    const uint64_t nBlk = words / NT;
    if (words > I.bmWords || top > I.csMaxTop) return fail("unit larger than the bitmap");

    // 1. sieve
    if (!I.ck(cudaMemset(I.d_bm, 0, words * sizeof(uint32_t)), "clear bitmap")) return fail(I.err);
    int rc = I.cs->bitmapSieve(bottom, top, I.d_bm);
    if (rc == 7) return fail("a bucket of the large-prime sieve overflowed");
    if (rc) return fail("CudaSieve::bitmapSieve failed with code " + std::to_string(rc));
    if (lo > bottom) k_mask_low<<<1, 1>>>(I.d_bm, (uint32_t)((lo - bottom) / 2));
    if (!I.sync("sieve")) return fail(I.err);
    const double t1 = now();

    // 2. count; block offsets on the host
    if (!I.ck(cudaMemset(I.d_acc, 0, 2 * sizeof(unsigned long long)), "acc") ||
        !I.ck(cudaMemset(I.d_ctr, 0, 2 * sizeof(unsigned int)), "ctr"))
        return fail(I.err);
    k_count<<<(unsigned)nBlk, NT>>>(I.d_bm, I.d_blkCnt, I.d_acc, bottom, (hi - bottom) / 2);
    if (!I.sync("count kernel")) return fail(I.err);
    unsigned long long acc[2] = {0, 0};
    if (!I.down(I.h_blkCnt.data(), I.d_blkCnt, nBlk * sizeof(uint32_t), "block counts") || !I.down(acc, I.d_acc, sizeof acc, "acc"))
        return fail(I.err);
    uint64_t total = 0, firstBlk = UINT64_MAX;
    for (uint64_t b = 0; b < nBlk; b++) {
        I.h_blkOff[b] = total;
        if (I.h_blkCnt[b] && firstBlk == UINT64_MAX) firstBlk = b;
        total += I.h_blkCnt[b];
    }
    if (!I.up(I.d_blkOff, I.h_blkOff.data(), nBlk * sizeof(unsigned long long), "block offsets")) return fail(I.err);
    out.nBitmap = total;
    out.M = acc[0];
    out.psum = acc[1];
    if (out.M == 0 || total < out.M + (uint64_t)c.kmax) return fail("not enough primes in the bitmap for the lookahead");
    out.nG = out.M + (uint64_t)c.kmax - 1;
    const int steps = c.D - 1;
    out.nD = out.nG - (uint64_t)steps;
    if (out.nG > I.capBytes) return fail("more primes than the buffers hold");
    if (!I.primeInBlock(bottom, firstBlk, 0, out.first)) return fail(I.err);
    uint64_t lastBlk;  // the block that holds the last prime of the stream, q_{nG}
    {
        const unsigned long long* e = std::upper_bound(I.h_blkOff.data(), I.h_blkOff.data() + nBlk, (unsigned long long)out.nG);
        lastBlk = (uint64_t)(e - I.h_blkOff.data()) - 1;
        if (!I.primeInBlock(bottom, lastBlk, out.nG - I.h_blkOff[lastBlk], out.lastPrime)) return fail(I.err);
    }
    const double t2 = now();
    I.cur.valid = true;
    I.cur.lo = lo;
    I.cur.hi = hi;
    I.cur.bottom = bottom;
    I.cur.top = top;
    I.cur.words = words;
    I.cur.nBlk = nBlk;
    I.cur.lastBlk = lastBlk;
    I.cur.acc[0] = acc[0];
    I.cur.acc[1] = acc[1];
    out.t_sieve = t1 - t0;
    out.t_count = t2 - t1;
    out.t_total = t2 - t0;
    return true;
}

// Steps 3 to 5 for the unit just sieved: the gaps, the second sieve if asked for, row D, and the
// copy to the host (with asyncCopy only started here; landed() waits for it).
bool GpuPipe::rows(uint8_t* g1, uint8_t* rd, GpuUnit& out, std::string& err) {
    Impl& I = *p;
    const Config& c = I.cfg;
    auto fail = [&](const std::string& m) {
        err = m;
        cudaGetLastError();  // leave no sticky error behind
        return false;
    };
    if (!I.cur.valid || I.cur.lo != out.lo || I.cur.hi != out.hi) return fail("rows() without the sieve of this unit");
    if (I.copyPending) return fail("rows() before the previous unit has landed");
    I.cur.valid = false;
    const uint64_t lo = I.cur.lo, hi = I.cur.hi, bottom = I.cur.bottom, top = I.cur.top, words = I.cur.words;
    const uint64_t nBlk = I.cur.nBlk, lastBlk = I.cur.lastBlk;
    const unsigned long long acc[2] = {I.cur.acc[0], I.cur.acc[1]};
    const int steps = c.D - 1;
    if (!I.ck(cudaSetDevice(c.device), "cudaSetDevice")) return fail(I.err);
    const double t2 = now();

    // 3. gaps of the stream q_0 .. q_{nG}
    k_extract<<<(unsigned)(lastBlk + 1), NT>>>(I.d_bm, I.d_blkOff, I.d_g1, out.nG, I.d_exc, I.d_ctr);
    if (!I.sync("gap kernel")) return fail(I.err);
    unsigned int ctr[2] = {0, 0};
    if (!I.down(ctr, I.d_ctr, sizeof ctr, "ctr")) return fail(I.err);
    if (ctr[1]) return fail(ctr[1] & 2 ? "gap kernel: block offsets inconsistent" : "gap kernel: a prime gap of 8192 or more");
    if (ctr[0] > EXC_CAP) return fail("too many gaps >= 512");
    I.h_exc.resize(ctr[0]);
    if (ctr[0] && !I.down(I.h_exc.data(), I.d_exc, (size_t)ctr[0] * sizeof(DevExc), "exceptions")) return fail(I.err);
    for (const DevExc& e : I.h_exc) out.exc.push_back(GpuExc{e.idx, e.h});
    std::sort(out.exc.begin(), out.exc.end(), [](const GpuExc& a, const GpuExc& b) { return a.idx < b.idx; });
    const double t3 = now();

    // 3b. verify: the gaps are out, so the bitmap is free for a second, differently segmented
    // sieve of the same range, which must find the same primes.
    if (c.verify) {
        if (!I.ck(cudaMemset(I.d_bm, 0, words * sizeof(uint32_t)), "clear bitmap") ||
            !I.ck(cudaMemset(I.d_acc, 0, 2 * sizeof(unsigned long long)), "acc"))
            return fail(I.err);
        const int rc = I.cs2->bitmapSieve(bottom, top, I.d_bm);
        if (rc) return fail("CudaSieve::bitmapSieve (second sieve) failed with code " + std::to_string(rc));
        if (lo > bottom) k_mask_low<<<1, 1>>>(I.d_bm, (uint32_t)((lo - bottom) / 2));
        k_count<<<(unsigned)nBlk, NT>>>(I.d_bm, I.d_blkCnt2, I.d_acc, bottom, (hi - bottom) / 2);
        if (!I.sync("second sieve")) return fail(I.err);
        unsigned long long acc2[2] = {0, 0};
        if (!I.down(I.h_blkCnt2.data(), I.d_blkCnt2, nBlk * sizeof(uint32_t), "block counts") || !I.down(acc2, I.d_acc, sizeof acc2, "acc"))
            return fail(I.err);
        if (acc2[0] != acc[0] || acc2[1] != acc[1] || memcmp(I.h_blkCnt2.data(), I.h_blkCnt.data(), nBlk * sizeof(uint32_t)) != 0)
            return fail("the two sieves of this unit disagree");
    }
    const double t3b = now();

    // 4. dense, and the checksum of its result
    {
        const unsigned hc = (unsigned)((steps + 4 * DC - 1) / (4 * DC));
        const uint64_t outBytes = (uint64_t)(NT - hc) * DC * 4;
        const uint64_t nBlkD = (out.nD + outBytes - 1) / outBytes;
        k_dense<<<(unsigned)nBlkD, NT>>>((const uint32_t*)I.d_g1, (uint32_t*)I.d_rd, steps, hc);
        if (!I.ck(cudaMemset(I.d_acc, 0, 2 * sizeof(unsigned long long)), "acc")) return fail(I.err);
        const uint64_t nBlkS = (out.nD + 4 * 16 * NT - 1) / (4 * 16 * NT);
        k_sum8<<<(unsigned)nBlkS, NT>>>((const uint32_t*)I.d_rd, out.nD, I.d_acc);
        if (!I.sync("dense kernel")) return fail(I.err);
        unsigned long long sum = 0;
        if (!I.down(&sum, I.d_acc, sizeof sum, "acc")) return fail(I.err);
        out.rdSum = sum;
    }
    const double t4 = now();

    // 5. to the host
    if (c.asyncCopy) {
        if (!I.ck(cudaMemcpyAsync(g1, I.d_g1, out.nG, cudaMemcpyDeviceToHost, I.copyStream), "copy row 1") ||
            !I.ck(cudaMemcpyAsync(rd, I.d_rd, out.nD, cudaMemcpyDeviceToHost, I.copyStream), "copy row D")) {
            cudaStreamSynchronize(I.copyStream);
            return fail(I.err);
        }
        I.copyPending = true;
    } else if (!I.down(g1, I.d_g1, out.nG, "copy row 1") || !I.down(rd, I.d_rd, out.nD, "copy row D")) {
        return fail(I.err);
    }
    const double t5 = now();
    out.t_extract = t3 - t2;
    out.t_verify = t3b - t3;
    out.t_dense = t4 - t3b;
    out.t_copy = t5 - t4;
    out.t_total += t5 - t2;
    return true;
}

// Waits for the copy that rows() started (asyncCopy).  Only the time spent waiting here counts
// as copy time: what overlapped the next unit's sieve cost nothing.
bool GpuPipe::landed(GpuUnit& out, std::string& err) {
    Impl& I = *p;
    if (!I.copyPending) return true;
    I.copyPending = false;
    const double t0 = now();
    const cudaError_t e = cudaStreamSynchronize(I.copyStream);
    if (e != cudaSuccess) {
        err = std::string("copy to the host: ") + cudaGetErrorString(e);
        cudaGetLastError();
        return false;
    }
    const double dt = now() - t0;
    out.t_copy += dt;
    out.t_total += dt;
    return true;
}
