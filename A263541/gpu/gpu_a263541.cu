/*
 * gpu_a263541.cu - GPU chunk worker for OEIS A263541 (DGX Spark / GB10, CUDA)
 *
 * Numbers k with k | S(k), S(k) = q(1) + ... + q(k), q(k) = prime(prime(k)).
 * Same chunk protocol as the CPU worker (../chunk.cpp): chunk (a, b] covers the primes
 * a < p <= b.  For each chunk we need the primes, their indices (pi(a) + rank), whether
 * each index is prime, and for the prime-indexed primes the running 128-bit sum S.
 *
 * Sieve: mod-30 wheel, bit 8k + j <-> n = 30k + W8[j], 1 = composite (atomicOr).
 * Adapted from the A007508 twin sieve (../ref/a007508_cuda.cu): segments in shared
 * memory, medium primes into an L2-resident sub-chunk bitmap, the largest primes via
 * per-super-chunk record lists.  Per chunk we sieve twice:
 *   INDEX: the index range [pi(a)+1, pi(b)] into a device bitmap (1/ln b of the work),
 *   MAIN:  (a, b]; after each sub-chunk the final bitmap is ranked (prime count prefix),
 *          each prime's index is looked up in the INDEX bitmap, and the prime-indexed
 *          primes are appended, in order, to the chunk's list.
 * Checks per chunk: the number of primes must equal pi(b) - pi(a) and the number of
 * prime-indexed primes pi(pi(b)) - pi(pi(a)) (primecount), or the chunk is an error.
 *
 * Protocol (stdin -> stdout), one long-running process per GPU:
 *   C id a b       queue chunk (a, b]          -> SUM id a b idx0 K0 c m Lhi Llo first last
 *   S id hi lo     prefix sum S0 for chunk id  -> HIT id k q ... then DONE id
 *   Q              quit when idle
 * Errors: ERR id message.  Test mode: gpu_a263541 -t a b S0hi S0lo
 */
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <cinttypes>
#include <ctime>
#include <string>
#include <vector>
#include <deque>
#include <map>
#include <mutex>
#include <condition_variable>
#include <thread>
#include <future>
#include <algorithm>
#include <unistd.h>
#include <cuda_runtime.h>
#include <primesieve.h>
#include <primecount.h>

typedef uint64_t u64; typedef uint32_t u32; typedef uint8_t u8; typedef int64_t i64; typedef int32_t i32; typedef int8_t i8;
typedef unsigned __int128 u128;

#ifndef SEG_LOG
#define SEG_LOG   16                       /* SEG_K = 2^16 k-units = 64 KB of shared memory, 1.97M numbers */
#endif
#ifndef NSEG_LOG
#define NSEG_LOG  6                        /* 64 segments per sub-chunk: 4 MB bitmap, stays in L2 */
#endif
#ifndef NSUB
#define NSUB      32                       /* sub-chunks per super-chunk */
#endif
#ifndef BLOCKDIM
#define BLOCKDIM  1024
#endif
#ifndef QSPLIT
#define QSPLIT    (1u << 19)
#endif
#ifndef QL2
#define QL2       (1u << 26)
#endif
#ifndef PWARP
#define PWARP     2048
#endif
#ifndef SEG_KV
#define SEG_KV    98304                    /* k-units per segment: 96 KB of shared memory (12% faster than 64 KB) */
#endif
#define SEG_K     (SEG_KV)
#define NSEG      (1u << NSEG_LOG)
#define SEG_BITS  (8u * SEG_K)
#define SEG_WORDS (SEG_BITS / 32)
#define SEG_BYTES (SEG_BITS / 8)
#define SUB_LOG   (SEG_LOG + NSEG_LOG)
#define SUB_K     ((u64)SEG_K * NSEG)
#define SUB_WORDS ((u64)SEG_WORDS * NSEG)
#define SUPER_K   (SUB_K * NSUB)
#define GEN_THREADS 256
#define GEN_B     8
#define BIN_CAP   256
#define SCAP      4096                     /* prime-indexed primes per segment, scratch capacity */
#define WPT       (SEG_WORDS / BLOCKDIM)   /* words per thread in the rank kernel */
#define WARP_ITEMS 2048                    /* list items per warp in the check kernels */
#define HCAP      4096
static_assert(SEG_WORDS % BLOCKDIM == 0, "rank kernel layout");

#define CUDA_CHECK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at line %d: %s\n", #x, __LINE__, cudaGetErrorString(e_)); exit(1); } } while (0)

/* ======================================================================= */
/*  Wheel tables                                                           */
/* ======================================================================= */

static const int W8[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static int WIDX[30];
static i32 WC[8][8], DKM[8][8], DKC[8][8];
static u8  WJ[8][8];

__constant__ i32 c_W8[8], c_WC[8][8], c_DKM[8][8], c_DKC[8][8];
__constant__ u8  c_WJ[8][8];
__constant__ i8  c_WIDX[30];

/* Prime q = 30 qd + w (w = W8[wi]).  Its multiples q (30 t + m), m = W8[u], are
 * n = 30 k + r with k = q t + qd m + c, w m = 30 c + r, bit j = WIDX[r].  Walking u
 * upward (wrapping to t + 1) visits the multiples in increasing order. */
static void wheel_init(void)
{
    for (int i = 0; i < 30; i++) WIDX[i] = -1;
    for (int i = 0; i < 8; i++) WIDX[W8[i]] = i;
    for (int wi = 0; wi < 8; wi++) {
        int w = W8[wi];
        for (int u = 0; u < 8; u++) { int wm = w * W8[u]; WC[wi][u] = wm / 30; WJ[wi][u] = (u8)WIDX[wm % 30]; }
        for (int u = 0; u < 8; u++) {
            int v = (u + 1) & 7;
            DKM[wi][u] = W8[v] - W8[u] + (v == 0 ? 30 : 0);
            DKC[wi][u] = WC[wi][v] - WC[wi][u] + (v == 0 ? w : 0);
        }
    }
    i8 widx8[30]; for (int i = 0; i < 30; i++) widx8[i] = (i8)WIDX[i];
    i32 w8[8]; for (int i = 0; i < 8; i++) w8[i] = W8[i];
    CUDA_CHECK(cudaMemcpyToSymbol(c_W8, w8, sizeof w8));
    CUDA_CHECK(cudaMemcpyToSymbol(c_WC, WC, sizeof WC));
    CUDA_CHECK(cudaMemcpyToSymbol(c_DKM, DKM, sizeof DKM));
    CUDA_CHECK(cudaMemcpyToSymbol(c_DKC, DKC, sizeof DKC));
    CUDA_CHECK(cudaMemcpyToSymbol(c_WJ, WJ, sizeof WJ));
    CUDA_CHECK(cudaMemcpyToSymbol(c_WIDX, widx8, sizeof widx8));
}

/* ======================================================================= */
/*  Presieve patterns 7..97 (one byte per k, so a pattern is byte-periodic) */
/* ======================================================================= */

#define NPAT 7
static const int PATP[NPAT][5] = {{7,11,13,17,19},{23,29,31,0,0},{37,41,43,0,0},{47,53,59,0,0},{61,67,71,0,0},{73,79,83,0,0},{89,97,0,0,0}};
static u64 PATLEN[NPAT];
static u8 *PATH[NPAT];
static u8 *PATD[NPAT];
static u8 *PATTMP;

static void presieve_init(void)
{
    u64 mx = 0;
    for (int g = 0; g < NPAT; g++) {
        u64 per = 1;
        for (int i = 0; i < 5; i++) if (PATP[g][i]) per *= (u64)PATP[g][i];
        PATLEN[g] = per; if (per > mx) mx = per;
        u8 *b = (u8 *)calloc(per, 1);
        for (u64 k = 0; k < per; k++)
            for (int j = 0; j < 8; j++) {
                u64 n = 30 * k + W8[j];
                for (int i = 0; i < 5; i++) if (PATP[g][i] && n % PATP[g][i] == 0) b[k] |= (u8)(1u << j);
            }
        PATH[g] = b;
        CUDA_CHECK(cudaMalloc(&PATD[g], per + 8));
    }
    PATTMP = (u8 *)malloc(mx + 8);
}

/* device pattern g, index 0 = absolute k = K0 */
static void presieve_align_upload(u64 K0, cudaStream_t st)
{
    CUDA_CHECK(cudaStreamSynchronize(st));
    for (int g = 0; g < NPAT; g++) {
        u64 len = PATLEN[g], off = K0 % len;
        for (u64 i = 0; i < len + 8; i++) { u64 s = off + i; while (s >= len) s -= len; PATTMP[i] = PATH[g][s]; }
        CUDA_CHECK(cudaMemcpy(PATD[g], PATTMP, len + 8, cudaMemcpyHostToDevice));
    }
}

struct PatPtrs { const u8 *p[NPAT]; u32 len[NPAT]; };

/* ======================================================================= */
/*  Sieve kernels                                                          */
/* ======================================================================= */

__device__ __forceinline__ void first_hit(u32 qd, u32 wi, u64 K0, u64 *kout, u32 *uout)
{
    u64 q = 30ull * qd + (u64)c_W8[wi];
    u64 base = K0 % q;
    u64 best = ~0ull; u32 bu = 0;
    #pragma unroll
    for (int u = 0; u < 8; u++) {
        u64 v = (u64)c_W8[u] * qd + (u64)c_WC[wi][u];
        if (v >= q) v %= q;
        u64 off = v >= base ? v - base : v + q - base;
        if (off < best) { best = off; bu = (u32)u; }
    }
    *kout = K0 + best; *uout = bu;
}

__global__ void kernel_init_state(const u32 *__restrict__ qd, const u8 *__restrict__ wi, u64 *__restrict__ state, u32 n, u64 K0)
{
    u32 i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    u64 k; u32 u;
    first_hit(qd[i], wi[i], K0, &k, &u);
    state[i] = ((k - K0) << 3) | u;
}

__global__ void __launch_bounds__(256)
kernel_large(const u32 *__restrict__ qd, const u8 *__restrict__ wi, u64 *__restrict__ state, u32 n,
             u64 sub_lo, u64 sub_hi, u32 *__restrict__ bitmap)
{
    u32 i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    u64 s = __ldcs(&state[i]);
    u64 k = s >> 3;
    if (k >= sub_hi) return;
    u32 u = (u32)(s & 7), w = wi[i];
    const i64 q_d = qd[i];
    do {
        u64 b = 8 * (k - sub_lo) + c_WJ[w][u];
        atomicOr(&bitmap[b >> 5], 1u << (b & 31));
        k = (u64)((i64)k + (i64)c_DKM[w][u] * q_d + c_DKC[w][u]);
        u = (u + 1) & 7;
    } while (k < sub_hi);
    __stcs(&state[i], (k << 3) | u);
}

__global__ void kernel_submod(const u32 *__restrict__ sq, u32 *__restrict__ rsub, u32 nsmall, u64 sub_lo_abs)
{
    u32 i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < nsmall) rsub[i] = (u32)(sub_lo_abs % sq[i]);
}

__global__ void __launch_bounds__(GEN_THREADS)
kernel_generate(const u32 *__restrict__ qd, const u8 *__restrict__ wi, u64 *__restrict__ state, u32 n,
                u64 super_lo, u64 super_hi, u32 *__restrict__ glist, u32 *__restrict__ gcount, u32 gcap,
                u32 *__restrict__ overflow)
{
    extern __shared__ u32 binmem[];
    u32 (*bins)[BIN_CAP] = (u32 (*)[BIN_CAP])binmem;
    __shared__ u32 bcnt[NSUB];
    __shared__ int s_active;
    const u32 tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    const u32 i = blockIdx.x * GEN_THREADS + tid;
    bool has = false, touched = false;
    u64 k = 0; u32 u = 0, w = 0; i64 q_d = 0;
    if (i < n) {
        u64 s = state[i];
        k = s >> 3; u = (u32)(s & 7);
        if (k < super_hi) { has = true; touched = true; w = wi[i]; q_d = qd[i]; }
    }
    if (tid < NSUB) bcnt[tid] = 0;
    __syncthreads();
    for (;;) {
        if (tid == 0) s_active = 0;
        __syncthreads();
        if (has) {
            for (int b = 0; b < GEN_B; b++) {
                u64 rel = k - super_lo;
                u32 t = (u32)(rel / SUB_K);
                u32 rec = ((u32)(rel % SUB_K) << 3) | c_WJ[w][u];
                u32 pos = atomicAdd(&bcnt[t], 1u);
                if (pos >= BIN_CAP) { atomicSub(&bcnt[t], 1u); break; }
                bins[t][pos] = rec;
                k = (u64)((i64)k + (i64)c_DKM[w][u] * q_d + c_DKC[w][u]);
                u = (u + 1) & 7;
                if (k >= super_hi) { has = false; break; }
            }
            if (has) s_active = 1;
        }
        __syncthreads();
        for (u32 t = warp; t < NSUB; t += GEN_THREADS / 32) {
            u32 c = bcnt[t];
            if (c > BIN_CAP) c = BIN_CAP;
            if (c) {
                u32 base = 0;
                if (lane == 0) base = atomicAdd(&gcount[t], c);
                base = __shfl_sync(0xffffffffu, base, 0);
                if (base + c > gcap) { if (lane == 0) atomicMax(overflow, base + c); }
                else for (u32 e = lane; e < c; e += 32) glist[(u64)t * gcap + base + e] = bins[t][e];
            }
        }
        __syncthreads();
        if (tid < NSUB) bcnt[tid] = 0;
        int active = s_active;
        __syncthreads();
        if (!active) break;
    }
    if (touched) state[i] = (k << 3) | u;
}

__global__ void __launch_bounds__(256)
kernel_apply(const u32 *__restrict__ glist_t, const u32 *__restrict__ pn, u32 gcap, u32 *__restrict__ bitmap)
{
    u32 n = *pn; if (n > gcap) n = gcap;
    for (u32 i = blockIdx.x * 256 + threadIdx.x; i < n; i += gridDim.x * 256) {
        u32 b = __ldcs(&glist_t[i]);
        atomicOr(&bitmap[b >> 5], 1u << (b & 31));
    }
}

/* Block-wide exclusive scan of a u32 (BLOCKDIM threads); *total gets the sum. */
__device__ __forceinline__ u32 block_excl_scan(u32 v, u32 *s_warp, u32 *total)
{
    const u32 tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
    u32 x = v;
    #pragma unroll
    for (int o = 1; o < 32; o <<= 1) { u32 y = __shfl_up_sync(0xffffffffu, x, o); if (lane >= (u32)o) x += y; }
    if (lane == 31) s_warp[warp] = x;
    __syncthreads();
    if (warp == 0) {
        u32 t = lane < BLOCKDIM / 32 ? s_warp[lane] : 0;
        #pragma unroll
        for (int o = 1; o < 32; o <<= 1) { u32 y = __shfl_up_sync(0xffffffffu, t, o); if (lane >= (u32)o) t += y; }
        s_warp[lane] = t;                      /* inclusive warp totals */
    }
    __syncthreads();
    u32 r = x - v + (warp ? s_warp[warp - 1] : 0);
    *total = s_warp[BLOCKDIM / 32 - 1];
    __syncthreads();
    return r;
}

/* One block per segment: shared bitmap = L2 bitmap | patterns, small primes, masks for
 * the chunk ends; write the final words to dest and count the primes (zero bits). */
__global__ void __launch_bounds__(BLOCKDIM)
kernel_segment(u32 *__restrict__ bitmap, PatPtrs pats,
               const u32 *__restrict__ sq, const u8 *__restrict__ swi,
               const u32 *__restrict__ srho, const u32 *__restrict__ rsub, const u32 *__restrict__ segmod,
               const u32 *__restrict__ sinv, u32 nsmall, u32 nwarp,
               u64 sub_lo, u64 len, u32 mask_first, u32 mask_last, u32 *__restrict__ idxmap, u32 *__restrict__ segcnt)
{
    extern __shared__ u32 sh[];
    __shared__ u32 s_warp[32];
    const u32 seg = blockIdx.x, tid = threadIdx.x;
    const u64 seg_k0 = sub_lo + (u64)seg * SEG_K;
    if (seg_k0 >= len) return;

    {
        u32 p0[NPAT];
        #pragma unroll
        for (int g = 0; g < NPAT; g++) p0[g] = (u32)(seg_k0 % pats.len[g]) + 4 * tid;
        #pragma unroll
        for (int g = 0; g < NPAT; g++) while (p0[g] >= pats.len[g]) p0[g] -= pats.len[g];
        const u32 *bm = bitmap + (u64)seg * SEG_WORDS;
        for (u32 w = tid; w < SEG_WORDS; w += BLOCKDIM) {
            u32 v = __ldcs(&bm[w]);
            #pragma unroll
            for (int g = 0; g < NPAT; g++) {
                const u8 *p = pats.p[g] + p0[g];
                v |= (u32)p[0] | ((u32)p[1] << 8) | ((u32)p[2] << 16) | ((u32)p[3] << 24);
                p0[g] += 4 * BLOCKDIM;
                while (p0[g] >= pats.len[g]) p0[g] -= pats.len[g];
            }
            sh[w] = v;
        }
    }
    __syncthreads();

    {
        const u32 warp = tid >> 5, lane = tid & 31, nwarps = BLOCKDIM / 32;
        /* warp per prime: lane -> (progression u = lane & 7, sub-stride lane >> 3) */
        for (u32 i = warp; i < nwarp; i += nwarps) {
            const u32 q = sq[i];
            u32 x = rsub[i] + seg * segmod[i];
            u32 r = x - __umulhi(x, sinv[i]) * q;
            if (r >= q) r -= q;
            const u32 u = lane & 7, sub = lane >> 3, w = swi[i];
            u32 rho = srho[8 * i + u];
            u32 off = rho >= r ? rho - r : rho + q - r;
            const u32 stride = 32 * q;
            for (u32 b = 8 * off + c_WJ[w][u] + sub * 8 * q; b < SEG_BITS; b += stride)
                atomicOr(&sh[b >> 5], 1u << (b & 31));
        }
        for (u32 i = nwarp + tid; i < nsmall; i += BLOCKDIM) {
            const u32 q = sq[i];
            u32 x = rsub[i] + seg * segmod[i];
            u32 r = x - __umulhi(x, sinv[i]) * q;
            if (r >= q) r -= q;
            const u32 w = swi[i], stride = 8 * q;
            #pragma unroll
            for (u32 u = 0; u < 8; u++) {
                u32 rho = srho[8 * i + u];
                u32 off = rho >= r ? rho - r : rho + q - r;
                for (u32 b = 8 * off + c_WJ[w][u]; b < SEG_BITS; b += stride)
                    atomicOr(&sh[b >> 5], 1u << (b & 31));
            }
        }
    }
    __syncthreads();

    /* chunk ends: n <= a in the first k, n > b in the last k, nothing beyond len */
    {
        const u64 valid = len - seg_k0;
        if (valid < SEG_K) {
            for (u32 w = tid; w < SEG_WORDS; w += BLOCKDIM) {
                u32 kb0 = 4 * w;
                if (kb0 >= valid) sh[w] = 0xFFFFFFFFu;
                else if (kb0 + 4 > valid) atomicOr(&sh[w], 0xFFFFFFFFu << (8 * (u32)(valid - kb0)));
            }
        }
        if (tid == 0) {
            if (seg_k0 == 0 && mask_first) atomicOr(&sh[0], mask_first);
            if (valid <= SEG_K && mask_last) { u32 kb = (u32)(valid - 1); atomicOr(&sh[kb >> 2], mask_last << (8 * (kb & 3))); }
        }
    }
    __syncthreads();

    u32 *dst = idxmap ? idxmap + seg_k0 / 4 : bitmap + (u64)seg * SEG_WORDS;
    u32 c = 0;
    for (u32 w = tid; w < SEG_WORDS; w += BLOCKDIM) { u32 v = sh[w]; dst[w] = v; c += __popc(~v); }
    if (segcnt) {
        u32 tot;
        block_excl_scan(c, s_warp, &tot);
        if (tid == 0) segcnt[seg] = tot;
    }
}

/* run[0] = primes so far (index of the last prime), run[1] = list length so far */
__global__ void kernel_scan_primes(const u32 *__restrict__ segcnt, u32 nseg, u64 *__restrict__ segbase, u64 *__restrict__ run)
{
    u64 r = run[0];
    for (u32 s = 0; s < nseg; s++) { segbase[s] = r; r += segcnt[s]; }
    run[0] = r;
}

__device__ __forceinline__ bool index_is_prime(u64 i, const u8 *__restrict__ idxmap, u64 IK0)
{
    u32 r = (u32)(i % 30);
    int wi = c_WIDX[r];
    if (wi < 0) return false;
    return !((idxmap[i / 30 - IK0] >> wi) & 1);
}

/* One block per segment: rank the primes of the final bitmap, look up each index,
 * write the prime-indexed primes of the segment (in order) to scratch. */
__global__ void __launch_bounds__(BLOCKDIM)
kernel_rank(const u32 *__restrict__ bitmap, const u64 *__restrict__ segbase, const u8 *__restrict__ idxmap, u64 IK0,
            u64 K0abs, u64 sub_lo, u64 len, u64 *__restrict__ scratch, u32 *__restrict__ pipcnt, u32 *__restrict__ overflow)
{
    __shared__ u32 s_warp[32];
    const u32 seg = blockIdx.x, tid = threadIdx.x;
    const u64 seg_k0 = sub_lo + (u64)seg * SEG_K;
    if (seg_k0 >= len) return;
    const u32 *bm = bitmap + (u64)seg * SEG_WORDS + tid * WPT;
    u32 z[WPT]; u32 cnt = 0;
    #pragma unroll
    for (int i = 0; i < WPT; i++) { z[i] = ~bm[i]; cnt += __popc(z[i]); }
    u32 tot;
    u32 ex = block_excl_scan(cnt, s_warp, &tot);
    const u64 base = segbase[seg] + ex;
    /* index id = 30 q + r, advanced incrementally */
    const u64 q0 = base / 30 - IK0; const u32 r0 = (u32)(base % 30);
    u32 np = 0; u64 q = q0; u32 r = r0;
    #pragma unroll
    for (int i = 0; i < WPT; i++) {
        u32 x = z[i];
        while (x) {
            x &= x - 1;
            if (++r == 30) { r = 0; q++; }
            int wi = c_WIDX[r];
            if (wi >= 0 && !((idxmap[q] >> wi) & 1)) np++;
        }
    }
    u32 ptot;
    u32 pex = block_excl_scan(np, s_warp, &ptot);
    if (ptot > SCAP) { if (tid == 0) atomicMax(overflow, ptot); return; }
    u64 *out = scratch + (u64)seg * SCAP + pex;
    q = q0; r = r0;
    const u64 kb = K0abs + seg_k0 + (u64)tid * WPT * 4;
    #pragma unroll
    for (int i = 0; i < WPT; i++) {
        u32 x = z[i];
        while (x) {
            u32 b = __ffs(x) - 1; x &= x - 1;
            if (++r == 30) { r = 0; q++; }
            int wi = c_WIDX[r];
            if (wi >= 0 && !((idxmap[q] >> wi) & 1)) *out++ = 30 * (kb + 4 * i + (b >> 3)) + (u64)c_W8[b & 7];
        }
    }
    if (tid == 0) pipcnt[seg] = ptot;
}

__global__ void kernel_scan_pips(const u32 *__restrict__ pipcnt, u32 nseg, u64 *__restrict__ segoff, u64 *__restrict__ run, u64 cap, u32 *__restrict__ overflow)
{
    u64 r = run[1];
    for (u32 s = 0; s < nseg; s++) { segoff[s] = r; r += pipcnt[s]; }
    if (r > cap) atomicMax(overflow, 1u);
    run[1] = r;
}

__global__ void __launch_bounds__(256)
kernel_copy(const u64 *__restrict__ scratch, const u32 *__restrict__ pipcnt, const u64 *__restrict__ segoff, u64 *__restrict__ list, u64 cap)
{
    const u32 seg = blockIdx.x;
    const u32 n = pipcnt[seg]; const u64 off = segoff[seg];
    for (u32 t = threadIdx.x; t < n; t += 256) if (off + t < cap) list[off + t] = scratch[(u64)seg * SCAP + t];
}

/* ======================================================================= */
/*  List kernels: sums and the divisibility check                         */
/* ======================================================================= */

/* r = s mod k for s = hi 2^64 + lo, k < 2^53, s / k < 2^62 */
__device__ __forceinline__ u64 mod128(u64 hi, u64 lo, u64 k)
{
    const double kd = (double)k;
    const double sd = (double)hi * 18446744073709551616.0 + (double)lo;
    u64 q = (u64)(sd / kd);
    u64 plo = q * k;
    i64 r = (i64)(lo - plo);                    /* |s - q k| < 2^60, so the low word is exact */
    i64 q2 = (i64)((double)r / kd);
    r -= q2 * (i64)k;
    while (r < 0) r += (i64)k;
    while (r >= (i64)k) r -= (i64)k;
    return (u64)r;
}

/* per-warp totals of the list (u128 as hi/lo) */
__global__ void kernel_warp_tot(const u64 *__restrict__ list, u64 m, u64 *__restrict__ tot)
{
    const u64 warp = ((u64)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const u32 lane = threadIdx.x & 31;
    const u64 lo0 = warp * WARP_ITEMS;
    if (lo0 >= m) return;
    u128 acc = 0;
    for (u64 i = lo0 + lane; i < lo0 + WARP_ITEMS && i < m; i += 32) acc += list[i];
    u64 h = (u64)(acc >> 64), l = (u64)acc;
    #pragma unroll
    for (int o = 16; o > 0; o >>= 1) {
        u64 l2 = __shfl_down_sync(0xffffffffu, l, o), h2 = __shfl_down_sync(0xffffffffu, h, o);
        u64 nl = l + l2; h += h2 + (nl < l); l = nl;
    }
    if (lane == 0) { tot[2 * warp] = h; tot[2 * warp + 1] = l; }
}

/* S before each warp's first item in pre (hi/lo); test k | S(k) for every item */
__global__ void kernel_check(const u64 *__restrict__ list, u64 m, const u64 *__restrict__ pre, u64 K0,
                             u64 *__restrict__ hits, u32 *__restrict__ nhits)
{
    const u64 warp = ((u64)blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const u32 lane = threadIdx.x & 31;
    const u64 lo0 = warp * WARP_ITEMS;
    if (lo0 >= m) return;
    u128 carry = ((u128)pre[2 * warp] << 64) | pre[2 * warp + 1];
    for (u64 i0 = lo0; i0 < lo0 + WARP_ITEMS && i0 < m; i0 += 32) {
        u64 i = i0 + lane;
        u64 v = i < m ? list[i] : 0;
        u64 x = v;
        #pragma unroll
        for (int o = 1; o < 32; o <<= 1) { u64 y = __shfl_up_sync(0xffffffffu, x, o); if (lane >= (u32)o) x += y; }
        u64 wt = __shfl_sync(0xffffffffu, x, 31);
        if (i < m) {
            u128 s = carry + x;
            u64 k = K0 + i + 1;
            if (mod128((u64)(s >> 64), (u64)s, k) == 0) {
                u32 h = atomicAdd(nhits, 1u);
                if (h < HCAP) { hits[2 * h] = k; hits[2 * h + 1] = v; }
            }
        }
        carry += wt;
    }
}

/* ======================================================================= */
/*  Host: sieve engine                                                     */
/* ======================================================================= */

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
static u64 isqrt_u64(u64 x) { u64 r = (u64)sqrtl((long double)x); while (r * r > x) r--; while ((r + 1) * (r + 1) <= x) r++; return r; }
static int g_verbose = 0;

struct Engine {
    /* small primes 101..QSPLIT (fixed) */
    u32 nsmall = 0, nwarp = 0;
    u32 *d_sq, *d_srho, *d_segmod, *d_sinv, *d_rsub[2]; u8 *d_swi;
    /* medium + large primes (QSPLIT, cached_max] */
    std::vector<u64> lp; u64 cached_max = 0;
    u32 *d_lqd = 0; u8 *d_lwi = 0; u64 *d_state = 0; size_t lcap = 0;
    u32 *d_bitmap[2];
    u32 *d_glist = 0, *d_gcount, *d_overflow; u64 gcap_alloc = 0;
    u32 *d_segcnt, *d_pipcnt; u64 *d_segbase, *d_segoff, *d_run, *d_scratch;
    cudaStream_t sA, sB; cudaEvent_t evMark[2], evSeg[2];
    PatPtrs pp;

    void init() {
        size_t np = 0;
        u64 *pr = (u64 *)primesieve_generate_primes(101, QSPLIT, &np, UINT64_PRIMES);
        nsmall = (u32)np;
        while (nwarp < nsmall && pr[nwarp] < PWARP) nwarp++;
        std::vector<u32> sq(np), srho(8 * np), segmod(np), sinv(np); std::vector<u8> swi(np);
        for (size_t i = 0; i < np; i++) {
            u64 q = pr[i]; u32 qd = (u32)(q / 30), wi = (u32)WIDX[q % 30];
            sq[i] = (u32)q; swi[i] = (u8)wi;
            for (int u = 0; u < 8; u++) srho[8 * i + u] = (u32)(((u64)W8[u] * qd + (u64)WC[wi][u]) % q);
            segmod[i] = (u32)((u64)SEG_K % q);
            sinv[i] = (u32)((1ull << 32) / q);
        }
        primesieve_free(pr);
        CUDA_CHECK(cudaMalloc(&d_sq, np * 4)); CUDA_CHECK(cudaMalloc(&d_srho, np * 32));
        CUDA_CHECK(cudaMalloc(&d_segmod, np * 4)); CUDA_CHECK(cudaMalloc(&d_sinv, np * 4)); CUDA_CHECK(cudaMalloc(&d_swi, np));
        CUDA_CHECK(cudaMemcpy(d_sq, sq.data(), np * 4, cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_srho, srho.data(), np * 32, cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_segmod, segmod.data(), np * 4, cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_sinv, sinv.data(), np * 4, cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_swi, swi.data(), np, cudaMemcpyHostToDevice));
        for (int p = 0; p < 2; p++) { CUDA_CHECK(cudaMalloc(&d_rsub[p], np * 4)); CUDA_CHECK(cudaMalloc(&d_bitmap[p], SUB_WORDS * 4)); }
        CUDA_CHECK(cudaMalloc(&d_gcount, NSUB * 4)); CUDA_CHECK(cudaMalloc(&d_overflow, 4));
        CUDA_CHECK(cudaMalloc(&d_segcnt, NSEG * 4)); CUDA_CHECK(cudaMalloc(&d_pipcnt, NSEG * 4));
        CUDA_CHECK(cudaMalloc(&d_segbase, NSEG * 8)); CUDA_CHECK(cudaMalloc(&d_segoff, NSEG * 8));
        CUDA_CHECK(cudaMalloc(&d_run, 16)); CUDA_CHECK(cudaMalloc(&d_scratch, (u64)NSEG * SCAP * 8));
        CUDA_CHECK(cudaStreamCreate(&sA)); CUDA_CHECK(cudaStreamCreate(&sB));
        for (int p = 0; p < 2; p++) { CUDA_CHECK(cudaEventCreateWithFlags(&evMark[p], cudaEventDisableTiming)); CUDA_CHECK(cudaEventCreateWithFlags(&evSeg[p], cudaEventDisableTiming)); }
        CUDA_CHECK(cudaFuncSetAttribute(kernel_segment, cudaFuncAttributeMaxDynamicSharedMemorySize, SEG_BYTES));
        CUDA_CHECK(cudaFuncSetAttribute(kernel_generate, cudaFuncAttributeMaxDynamicSharedMemorySize, NSUB * BIN_CAP * 4));
        for (int g = 0; g < NPAT; g++) { pp.p[g] = PATD[g]; pp.len[g] = (u32)PATLEN[g]; }
    }

    void ensure_primes(u64 qmax) {
        if (qmax <= cached_max) return;
        u64 hi = qmax + qmax / 8 + 1000;
        size_t np = 0;
        u64 *pr = (u64 *)primesieve_generate_primes(QSPLIT + 1, hi, &np, UINT64_PRIMES);
        lp.assign(pr, pr + np); primesieve_free(pr);
        cached_max = hi;
        std::vector<u32> qd(np); std::vector<u8> wi(np);
        for (size_t i = 0; i < np; i++) { qd[i] = (u32)(lp[i] / 30); wi[i] = (u8)WIDX[lp[i] % 30]; }
        if (np > lcap) {
            if (d_lqd) { cudaFree(d_lqd); cudaFree(d_lwi); cudaFree(d_state); }
            lcap = np;
            CUDA_CHECK(cudaMalloc(&d_lqd, np * 4 + 4)); CUDA_CHECK(cudaMalloc(&d_lwi, np + 4)); CUDA_CHECK(cudaMalloc(&d_state, np * 8 + 8));
        }
        CUDA_CHECK(cudaMemcpy(d_lqd, qd.data(), np * 4, cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(d_lwi, wi.data(), np, cudaMemcpyHostToDevice));
    }

    /* Sieve absolute k in [K0, K0 + len).  Index mode: idxmap != NULL gets the final bitmap.
     * Main mode: rank, look up indices in idx (offset IK0), append to list; run = {idx0, 0}. */
    int sieve(u64 K0, u64 len, u32 mask_first, u32 mask_last, u32 *idxmap,
              const u8 *idx, u64 IK0, u64 idx0, u64 *d_list, u64 cap, u64 *run_out) {
        const bool mainmode = idxmap == NULL;
        u64 qmax = isqrt_u64(30 * (K0 + len) + 30);
        if (30 * K0 <= qmax) { fprintf(stderr, "range start below sqrt(end)\n"); return -1; }
        ensure_primes(qmax);
        u64 nml = (u64)(std::upper_bound(lp.begin(), lp.end(), qmax) - lp.begin());
        u64 nmed = (u64)(std::upper_bound(lp.begin(), lp.end(), (u64)QL2) - lp.begin());
        if (nmed > nml) nmed = nml;
        u64 nlarge = nml - nmed;
        double hits_per_k = nlarge ? 8.0 * (log(log((double)qmax)) - log(log((double)QL2))) : 0.0;
        u64 gcap = (u64)(hits_per_k * (double)SUB_K * 1.25) + (1u << 20);
        if (gcap > gcap_alloc) { if (d_glist) cudaFree(d_glist); CUDA_CHECK(cudaMalloc(&d_glist, (u64)NSUB * gcap * 4)); gcap_alloc = gcap; }
        CUDA_CHECK(cudaStreamSynchronize(sA)); CUDA_CHECK(cudaStreamSynchronize(sB));
        presieve_align_upload(K0, sA);
        CUDA_CHECK(cudaMemset(d_overflow, 0, 4));
        if (mainmode) { u64 r0[2] = {idx0, 0}; CUDA_CHECK(cudaMemcpy(d_run, r0, 16, cudaMemcpyHostToDevice)); }
        if (nml) kernel_init_state<<<(unsigned)((nml + 255) / 256), 256, 0, sA>>>(d_lqd, d_lwi, d_state, (u32)nml, K0);
        CUDA_CHECK(cudaGetLastError());
        u64 nsub = (len + SUB_K - 1) / SUB_K;
        for (u64 sub = 0; sub < nsub; sub++) {
            const int p = (int)(sub & 1);
            u64 sub_lo = sub * SUB_K, sub_hi = sub_lo + SUB_K;
            if (sub_hi > len) sub_hi = len;
            if (sub >= 2) CUDA_CHECK(cudaStreamWaitEvent(sA, evSeg[p], 0));
            if (sub % NSUB == 0) {
                u64 super_hi = sub_lo + SUPER_K; if (super_hi > len) super_hi = len;
                CUDA_CHECK(cudaMemsetAsync(d_gcount, 0, NSUB * 4, sA));
                if (nlarge) kernel_generate<<<(unsigned)((nlarge + GEN_THREADS - 1) / GEN_THREADS), GEN_THREADS, NSUB * BIN_CAP * 4, sA>>>(
                    d_lqd + nmed, d_lwi + nmed, d_state + nmed, (u32)nlarge, sub_lo, super_hi, d_glist, d_gcount, (u32)gcap, d_overflow);
            }
            u32 t = (u32)(sub % NSUB);
            CUDA_CHECK(cudaMemsetAsync(d_bitmap[p], 0, SUB_WORDS * 4, sA));
            if (nmed) kernel_large<<<(unsigned)((nmed + 255) / 256), 256, 0, sA>>>(d_lqd, d_lwi, d_state, (u32)nmed, sub_lo, sub_hi, d_bitmap[p]);
            if (nlarge) kernel_apply<<<1024, 256, 0, sA>>>(d_glist + (u64)t * gcap, d_gcount + t, (u32)gcap, d_bitmap[p]);
            kernel_submod<<<(nsmall + 255) / 256, 256, 0, sA>>>(d_sq, d_rsub[p], nsmall, K0 + sub_lo);
            CUDA_CHECK(cudaEventRecord(evMark[p], sA));
            CUDA_CHECK(cudaStreamWaitEvent(sB, evMark[p], 0));
            u32 nseg = (u32)((sub_hi - sub_lo + SEG_K - 1) / SEG_K);
            kernel_segment<<<nseg, BLOCKDIM, SEG_BYTES, sB>>>(d_bitmap[p], pp, d_sq, d_swi, d_srho, d_rsub[p], d_segmod, d_sinv,
                nsmall, nwarp, sub_lo, len, mask_first, mask_last, idxmap, mainmode ? d_segcnt : NULL);
            if (mainmode) {
                kernel_scan_primes<<<1, 1, 0, sB>>>(d_segcnt, nseg, d_segbase, d_run);
                kernel_rank<<<nseg, BLOCKDIM, 0, sB>>>(d_bitmap[p], d_segbase, idx, IK0, K0, sub_lo, len, d_scratch, d_pipcnt, d_overflow);
                kernel_scan_pips<<<1, 1, 0, sB>>>(d_pipcnt, nseg, d_segoff, d_run, cap, d_overflow);
                kernel_copy<<<nseg, 256, 0, sB>>>(d_scratch, d_pipcnt, d_segoff, d_list, cap);
            }
            CUDA_CHECK(cudaEventRecord(evSeg[p], sB));
            CUDA_CHECK(cudaGetLastError());
        }
        CUDA_CHECK(cudaStreamSynchronize(sA)); CUDA_CHECK(cudaStreamSynchronize(sB));
        u32 ovf = 0;
        CUDA_CHECK(cudaMemcpy(&ovf, d_overflow, 4, cudaMemcpyDeviceToHost));
        if (ovf) { fprintf(stderr, "overflow %u\n", ovf); return -2; }
        if (mainmode) CUDA_CHECK(cudaMemcpy(run_out, d_run, 16, cudaMemcpyDeviceToHost));
        return 0;
    }
};

/* ======================================================================= */
/*  Host: chunks                                                           */
/* ======================================================================= */

static Engine E;
static u32 *d_idxmap = NULL; static u64 idxmap_cap = 0;
static u64 *d_tot = NULL, *d_pre = NULL; static u64 tot_cap = 0;
static u64 *d_hits; static u32 *d_nhits;
static std::map<u64, u64> pi_cache;
static std::mutex pi_mu;

static u64 pc_pi(u64 x)
{
    { std::lock_guard<std::mutex> g(pi_mu); auto it = pi_cache.find(x); if (it != pi_cache.end()) return it->second; }
    static std::mutex pc_mu;
    u64 r;
    {
        std::lock_guard<std::mutex> g0(pc_mu);
        { std::lock_guard<std::mutex> g(pi_mu); auto it = pi_cache.find(x); if (it != pi_cache.end()) return it->second; }
        r = x < 2 ? 0 : (u64)primecount_pi((int64_t)x);
    }
    std::lock_guard<std::mutex> g(pi_mu);
    pi_cache[x] = r;
    return r;
}

struct Chunk {
    long id; u64 a, b, idx0, idx1, K0, K1, c, m, first, last; u128 L;
    u64 *d_list; u64 list_cap;
};

/* reusable list buffers: a fresh multi-GB cudaMalloc per chunk costs ~0.5 s */
static std::vector<std::pair<u64 *, u64>> list_pool;
static u64 *list_get(u64 cap, u64 *got)
{
    for (size_t i = 0; i < list_pool.size(); i++)
        if (list_pool[i].second >= cap) { auto p = list_pool[i]; list_pool.erase(list_pool.begin() + i); *got = p.second; return p.first; }
    if (!list_pool.empty()) { cudaFree(list_pool.back().first); list_pool.pop_back(); }
    u64 c2 = cap + cap / 8; u64 *p;
    CUDA_CHECK(cudaMalloc(&p, c2 * 8)); *got = c2; return p;
}
static void list_put(u64 *p, u64 cap) { if (p) list_pool.push_back({p, cap}); }

static void ensure_tot(u64 m)
{
    u64 nw = (m + WARP_ITEMS - 1) / WARP_ITEMS + 1;
    if (nw > tot_cap) {
        if (d_tot) { cudaFree(d_tot); cudaFree(d_pre); }
        tot_cap = nw + nw / 4;
        CUDA_CHECK(cudaMalloc(&d_tot, tot_cap * 16)); CUDA_CHECK(cudaMalloc(&d_pre, tot_cap * 16));
    }
}

static std::vector<u64> warp_totals(const Chunk &c)
{
    u64 nw = (c.m + WARP_ITEMS - 1) / WARP_ITEMS;
    std::vector<u64> h(2 * nw);
    if (!nw) return h;
    ensure_tot(c.m);
    u64 threads = nw * 32;
    kernel_warp_tot<<<(unsigned)((threads + 255) / 256), 256>>>(c.d_list, c.m, d_tot);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaMemcpy(h.data(), d_tot, nw * 16, cudaMemcpyDeviceToHost));
    return h;
}

static void print_u128_pair(char *buf, u128 v) { sprintf(buf, "%" PRIu64 " %" PRIu64, (u64)(v >> 64), (u64)v); }

/* phase 1: sieve and summarize; returns 0 on success */
static std::future<void> prefetch;
static std::mutex pf_mu; static std::condition_variable pf_cv; static std::deque<std::pair<u64, u64>> pf_q;
static void prefetch_loop(void)
{
    for (;;) {
        std::pair<u64, u64> ab;
        { std::unique_lock<std::mutex> g(pf_mu); pf_cv.wait(g, [] { return !pf_q.empty(); }); ab = pf_q.front(); pf_q.pop_front(); }
        pc_pi(pc_pi(ab.first)); pc_pi(pc_pi(ab.second));
    }
}
static void prefetch_add(u64 a, u64 b) { { std::lock_guard<std::mutex> g(pf_mu); pf_q.push_back({a, b}); } pf_cv.notify_one(); }

static int chunk_sum(Chunk &c, std::string &err, const Chunk *next)
{
    double t0 = now();
    if (prefetch.valid()) prefetch.wait();
    c.idx0 = pc_pi(c.a); c.idx1 = pc_pi(c.b); c.K0 = pc_pi(c.idx0); c.K1 = pc_pi(c.idx1);
    (void)next;
    double t1 = now();
    const u64 IK0 = (c.idx0 + 1) / 30, IKlen = c.idx1 / 30 - IK0 + 1;
    u64 need = ((IKlen + SEG_K - 1) / SEG_K + 1) * SEG_K;
    if (need > idxmap_cap) { if (d_idxmap) cudaFree(d_idxmap); idxmap_cap = need + need / 4; CUDA_CHECK(cudaMalloc(&d_idxmap, idxmap_cap)); }
    if (E.sieve(IK0, IKlen, 0, 0, d_idxmap, NULL, 0, 0, NULL, 0, NULL)) { err = "index sieve failed"; return -1; }
    double t2 = now();
    const u64 kst = (c.a + 1) / 30, ken = c.b / 30, len = ken - kst + 1;
    u32 mf = 0, ml = 0;
    for (int j = 0; j < 8; j++) { if (30 * kst + W8[j] <= c.a) mf |= 1u << j; if (30 * ken + W8[j] > c.b) ml |= 1u << j; }
    const u64 mexp = c.K1 - c.K0, cap = mexp + 64;
    c.d_list = list_get(cap, &c.list_cap);
    u64 run[2];
    int rc = E.sieve(kst, len, mf, ml, NULL, (const u8 *)d_idxmap, IK0, c.idx0, c.d_list, cap, run);
    if (rc) { err = "main sieve failed (overflow)"; return -1; }
    double t3 = now();
    c.c = run[0] - c.idx0; c.m = run[1];
    if (run[0] != c.idx1) { char b[200]; sprintf(b, "prime count %" PRIu64 " != pi(b)-pi(a) = %" PRIu64, c.c, c.idx1 - c.idx0); err = b; return -1; }
    if (c.m != mexp) { char b[200]; sprintf(b, "prime-indexed count %" PRIu64 " != %" PRIu64, c.m, mexp); err = b; return -1; }
    std::vector<u64> h = warp_totals(c);
    c.L = 0;
    for (size_t w = 0; w < h.size() / 2; w++) c.L += ((u128)h[2 * w] << 64) | h[2 * w + 1];
    c.first = c.last = 0;
    if (c.m) {
        CUDA_CHECK(cudaMemcpy(&c.first, c.d_list, 8, cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(&c.last, c.d_list + c.m - 1, 8, cudaMemcpyDeviceToHost));
    }
    double t4 = now();
    if (g_verbose) fprintf(stderr, "# chunk %ld (%" PRIu64 ", %" PRIu64 "]: pi %.2f s, index %.2f s, main %.2f s, sum %.2f s; %.3e numbers/s\n",
                           c.id, c.a, c.b, t1 - t0, t2 - t1, t3 - t2, t4 - t3, (double)(c.b - c.a) / (t4 - t0));
    return 0;
}

/* phase 2: given S0 = S(K0), report the hits */
static void chunk_check(Chunk &c, u128 S0, std::vector<std::pair<u64, u64>> &hits)
{
    hits.clear();
    if (c.m) {
        std::vector<u64> h = warp_totals(c);
        u64 nw = h.size() / 2;
        std::vector<u64> pre(2 * nw);
        u128 s = S0;
        for (u64 w = 0; w < nw; w++) { pre[2 * w] = (u64)(s >> 64); pre[2 * w + 1] = (u64)s; s += ((u128)h[2 * w] << 64) | h[2 * w + 1]; }
        CUDA_CHECK(cudaMemcpy(d_pre, pre.data(), nw * 16, cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemset(d_nhits, 0, 4));
        u64 threads = nw * 32;
        kernel_check<<<(unsigned)((threads + 255) / 256), 256>>>(c.d_list, c.m, d_pre, c.K0, d_hits, d_nhits);
        CUDA_CHECK(cudaGetLastError());
        u32 nh = 0;
        CUDA_CHECK(cudaMemcpy(&nh, d_nhits, 4, cudaMemcpyDeviceToHost));
        if (nh > HCAP) nh = HCAP;
        std::vector<u64> hv(2 * nh);
        if (nh) CUDA_CHECK(cudaMemcpy(hv.data(), d_hits, nh * 16, cudaMemcpyDeviceToHost));
        for (u32 i = 0; i < nh; i++) hits.push_back({hv[2 * i], hv[2 * i + 1]});
        std::sort(hits.begin(), hits.end());
    }
    list_put(c.d_list, c.list_cap); c.d_list = NULL;
}

static void print_sum(const Chunk &c)
{
    char lb[64]; print_u128_pair(lb, c.L);
    printf("SUM %ld %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %s %" PRIu64 " %" PRIu64 "\n",
           c.id, c.a, c.b, c.idx0, c.K0, c.c, c.m, lb, c.first, c.last);
    fflush(stdout);
}

/* ======================================================================= */
/*  main: stdin protocol                                                   */
/* ======================================================================= */

static std::mutex mu; static std::condition_variable cv;
static std::deque<std::string> inbox; static bool eof = false;

static void reader(void)
{
    char line[512];
    while (fgets(line, sizeof line, stdin)) {
        std::lock_guard<std::mutex> g(mu); inbox.push_back(line); cv.notify_one();
    }
    std::lock_guard<std::mutex> g(mu); eof = true; cv.notify_one();
}

int main(int argc, char **argv)
{
    int opt, maxbuf = 3, pcthreads = 8;
    bool test = false;
    while ((opt = getopt(argc, argv, "b:p:tv")) != -1) {
        switch (opt) {
        case 'b': maxbuf = atoi(optarg); break;
        case 'p': pcthreads = atoi(optarg); break;
        case 't': test = true; break;
        case 'v': g_verbose = 1; break;
        default: fprintf(stderr, "usage: %s [-b maxbuf] [-p primecount-threads] [-v] | -t a b S0hi S0lo\n", argv[0]); return 2;
        }
    }
    primecount_set_num_threads(pcthreads);
    wheel_init();
    presieve_init();
    E.init();
    CUDA_CHECK(cudaMalloc(&d_hits, HCAP * 16)); CUDA_CHECK(cudaMalloc(&d_nhits, 4));

    if (test) {
        if (optind + 4 != argc) { fprintf(stderr, "-t a b S0hi S0lo\n"); return 2; }
        Chunk c{}; c.id = 0; c.a = strtoull(argv[optind], 0, 10); c.b = strtoull(argv[optind + 1], 0, 10);
        u128 S0 = ((u128)strtoull(argv[optind + 2], 0, 10) << 64) | strtoull(argv[optind + 3], 0, 10);
        std::string err;
        if (chunk_sum(c, err, NULL)) { printf("ERR 0 %s\n", err.c_str()); return 1; }
        print_sum(c);
        std::vector<std::pair<u64, u64>> hits;
        chunk_check(c, S0, hits);
        for (auto &h : hits) printf("HIT 0 %" PRIu64 " %" PRIu64 "\n", h.first, h.second);
        printf("DONE 0\n");
        return 0;
    }

    std::thread rd(reader); rd.detach();
    std::thread pf(prefetch_loop); pf.detach();
    std::deque<Chunk> pending;
    std::map<long, Chunk> held;
    std::map<long, u128> s0;
    bool quit = false;
    for (;;) {
        {
            std::unique_lock<std::mutex> g(mu);
            bool work = false;
            for (auto &h : held) if (s0.count(h.first)) work = true;
            if (!work && !(pending.size() && (int)held.size() < maxbuf) && inbox.empty()) {
                if (eof || (quit && held.empty() && pending.empty())) break;
                cv.wait_for(g, std::chrono::milliseconds(500));
            }
            while (!inbox.empty()) {
                std::string ln = inbox.front(); inbox.pop_front();
                char cmd = ln[0];
                if (cmd == 'C') { Chunk c{}; if (sscanf(ln.c_str() + 1, "%ld %" SCNu64 " %" SCNu64, &c.id, &c.a, &c.b) == 3) { pending.push_back(c); prefetch_add(c.a, c.b); } }
                else if (cmd == 'S') { long id; u64 hi, lo; if (sscanf(ln.c_str() + 1, "%ld %" SCNu64 " %" SCNu64, &id, &hi, &lo) == 3) s0[id] = ((u128)hi << 64) | lo; }
                else if (cmd == 'Q') quit = true;
            }
        }
        bool did = false;
        for (auto it = held.begin(); it != held.end(); ) {
            auto s = s0.find(it->first);
            if (s == s0.end()) { ++it; continue; }
            std::vector<std::pair<u64, u64>> hits;
            chunk_check(it->second, s->second, hits);
            for (auto &h : hits) printf("HIT %ld %" PRIu64 " %" PRIu64 "\n", it->first, h.first, h.second);
            printf("DONE %ld\n", it->first); fflush(stdout);
            s0.erase(s); it = held.erase(it); did = true;
        }
        if (did) continue;
        if (!pending.empty() && (int)held.size() < maxbuf) {
            Chunk c = pending.front(); pending.pop_front();
            std::string err;
            if (chunk_sum(c, err, pending.empty() ? NULL : &pending.front())) {
                printf("ERR %ld %s\n", c.id, err.c_str()); fflush(stdout);
                list_put(c.d_list, c.list_cap);
                continue;
            }
            print_sum(c);
            held[c.id] = c;
        }
    }
    fflush(stdout);
    _exit(0);                               /* detached threads still wait on condition variables */
}
