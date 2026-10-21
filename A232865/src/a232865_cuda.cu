// =====================================================================================================
// a232865_cuda.cu -- CUDA port of a232865.mm (NVIDIA GPUs; used on a Jetson Orin Nano, sm_87)
// =====================================================================================================
//
// Same problem, algorithm, state-file format, options, checks and exit codes as src/a232865.mm; read
// that file's header for the full description (problem, state, pipeline, checks, limits). This file
// documents what differs and the CUDA-specific details.
//
//   * Search: primes p = prime(m) with m | S(m) = sum_{k<=m} prime(k)^7 (A232865; m in A125826).
//     Only odd m can work (S(m) == m-1 mod 2). State (x, m = pi(x), S exact 512-bit) as in the Metal
//     version, so runs can be moved between the Mac and CUDA builds through the state file.
//   * Memory: the ring buffers are pinned, mapped host memory (cudaHostAlloc + cudaHostAllocMapped).
//     On Jetson the CPU and GPU share DRAM and pinned memory is I/O-coherent, so CPU producers write
//     gaps that kernels read directly (zero copy). GPU-sieve scratch buffers are plain device memory.
//   * Streams: the consumer uses stream sC; each GPU sieve producer has its own stream, so sieve and
//     arithmetic kernels can overlap. Kernel times are measured with CUDA events.
//   * Differences from the Metal file: no --gpubench, no --qos (Linux), no --cpuarith/--cpupass1;
//     default ring R=64 / B=16 and C=2^28 (8 GB of unified memory on the Orin Nano); primesieve sieve
//     size is an option (--sievesize, default 256 KiB, best on the A78AE cores).
//   * Error handling: every CUDA API call goes through CK(), which prints the error and exits (20).
//     Kernel-detected problems use the same exit codes as the Metal version (4, 5, 6, 7, 8, 9, 10).
//
// BUILD (on the Jetson):
//   /usr/local/cuda/bin/nvcc -O3 -arch=sm_87 -std=c++17 -Xcompiler -O3,-mcpu=native
//           src/a232865_cuda.cu -lprimesieve -o bin/a232865_cuda
// =====================================================================================================
#include <cuda_runtime.h>
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdarg>
#include <cmath>
#include <ctime>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <chrono>
#include <random>
#include <algorithm>
#include <unistd.h>


// ---- basic types ------------------------------------------------------------------------------------
typedef unsigned __int128 u128; typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16;

// CK(call): run a CUDA runtime call and, on any error, print it with file/line and exit(20).
//   All allocation, copy, stream and event calls go through it, so none can fail silently.
#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(20); } } while (0)

// Group: up to G consecutive primes of one chunk (see a232865.mm). anchor = value the first gap is
//   added to; pidx = primes in the batch before the group (filled by the consumer); gstart = first gap
//   index in the ring; count = number of primes (0 = padding).
struct Group { u64 anchor; u64 pidx; u32 gstart; u32 count; };


// ---- 512-bit unsigned integers on the host (8 little-endian 64-bit limbs) ---------------------------
struct Big { u64 w[8]; };
// big_add: a += b (8 limbs) mod 2^512. No overflow is possible for S with p < 2^64.
static inline void big_add(Big& a, const u64* b){ u64 c=0; for(int i=0;i<8;i++){ u128 z=(u128)a.w[i]+b[i]+c; a.w[i]=(u64)z; c=(u64)(z>>64);} }
// big_hex: lowercase hex of a without leading zeros ("0" for zero).
static std::string big_hex(const Big& a){ char buf[17]; std::string s; for(int i=7;i>=0;i--){ snprintf(buf,sizeof buf,"%016llx",(unsigned long long)a.w[i]); s+=buf;} size_t k=s.find_first_not_of('0'); return k==std::string::npos? "0": s.substr(k); }
// big_from_hex: parse up to 128 hex digits. Returns false for empty input, more than 128 digits, or
//   any non-hex character.
static bool big_from_hex(Big& a, const std::string& h){ memset(&a,0,sizeof a); int n=(int)h.size(); if(n>128||n==0) return false; for(int i=0;i<n;i++){ char ch=h[n-1-i]; int v; if(ch>='0'&&ch<='9')v=ch-'0'; else if(ch>='a'&&ch<='f')v=ch-'a'+10; else if(ch>='A'&&ch<='F')v=ch-'A'+10; else return false; a.w[i/16]|=(u64)v<<(4*(i%16)); } return true; }

// pow7_cpu: r[0..6] = p^7 exactly (p^2 -> p^3 -> p^6 -> p^7, 64-bit limbs). CPU reference used by the
//   spot checks and --verify; independent of the GPU pow7.
static inline void pow7_cpu(u64 p, u64 r[7]){
  u128 t=(u128)p*p; u64 a[2]={(u64)t,(u64)(t>>64)};
  u64 b[3]; { u128 x=(u128)a[0]*p; b[0]=(u64)x; x>>=64; x+=(u128)a[1]*p; b[1]=(u64)x; b[2]=(u64)(x>>64); }
  u64 c[6]={0,0,0,0,0,0};
  for(int i=0;i<3;i++){ u128 cy=0; for(int j=0;j<3;j++){ u128 z=(u128)b[i]*b[j]+c[i+j]+cy; c[i+j]=(u64)z; cy=z>>64;} c[i+3]=(u64)cy; }
  u128 cy=0; for(int i=0;i<6;i++){ u128 z=(u128)c[i]*p+cy; r[i]=(u64)z; cy=z>>64; } r[6]=(u64)cy;
}
// inv64: inverse of odd m modulo 2^64 by Newton iteration ((3m)^2 is correct to 5 bits; 4 doublings).
static inline u64 inv64(u64 m){ u64 x=(3*m)^2; x*=2-m*x; x*=2-m*x; x*=2-m*x; x*=2-m*x; return x; }
// divides_cpu: true iff odd m divides the 512-bit S. Exact-division test: c is the running "borrow"
//   with S = m*Q - c*2^512 and 0 <= c < m, so m | S exactly when c == 0 at the end. m must be odd.
static inline bool divides_cpu(const u64*S,u64 m){ u64 mi=inv64(m); u64 c=0; for(int i=0;i<8;i++){u64 s=S[i]; u64 x=s-c; u64 b=s<c; u64 q=x*mi; c=(u64)(((u128)q*m)>>64)+b;} return c==0; }

// The device functions below are the CUDA versions of the Metal helpers in a232865.mm. (u64)a*b of two
// 32-bit limbs compiles to a single IMAD.WIDE on NVIDIA GPUs.
// ============================== GPU arithmetic ==============================
// mul_nm<N,M>: r[0..N+M) = a[0..N) * b[0..M), schoolbook, fully unrolled.
template<int N, int M>
__device__ __forceinline__ void mul_nm(const u32* a, const u32* b, u32* r) {
  #pragma unroll
  for (int k = 0; k < N + M; k++) r[k] = 0;
  #pragma unroll
  for (int i = 0; i < N; i++) {
    u64 carry = 0;
    #pragma unroll
    for (int j = 0; j < M; j++) {
      u64 t = (u64)a[i] * (u64)b[j] + (u64)r[i + j] + carry;
      r[i + j] = (u32)t; carry = t >> 32;
    }
    r[i + M] = (u32)carry;
  }
}
// mul_acc16<N,M>: acc (16 limbs) += a * b with carry propagation to limb 15 (mod 2^512). Needs N+M <= 16.
template<int N, int M>
__device__ __forceinline__ void mul_acc16(u32* acc, const u32* a, const u32* b) {
  #pragma unroll
  for (int i = 0; i < N; i++) {
    u64 carry = 0;
    #pragma unroll
    for (int j = 0; j < M; j++) {
      u64 t = (u64)a[i] * (u64)b[j] + (u64)acc[i + j] + carry;
      acc[i + j] = (u32)t; carry = t >> 32;
    }
    #pragma unroll
    for (int k = i + M; k < 16; k++) { u64 t = (u64)acc[k] + carry; acc[k] = (u32)t; carry = t >> 32; }
  }
}
// mul_small<N>: r[0..N] = c * a for a 32-bit constant c (binomial coefficients).
template<int N>
__device__ __forceinline__ void mul_small(const u32* a, u32 c, u32* r) {
  u64 carry = 0;
  #pragma unroll
  for (int i = 0; i < N; i++) { u64 t = (u64)a[i] * c + carry; r[i] = (u32)t; carry = t >> 32; }
  r[N] = (u32)carry;
}
// add_n<N>: acc += x mod 2^(32N); callers size N so the power sums cannot overflow.
template<int N>
__device__ __forceinline__ void add_n(u32* acc, const u32* x) {
  u64 c = 0;
  #pragma unroll
  for (int i = 0; i < N; i++) { c += (u64)acc[i] + (u64)x[i]; acc[i] = (u32)c; c >>= 32; }
}
// pow7: r[0..14) = p^7 exactly for any p < 2^64 (72 32x32->64 products).
__device__ __forceinline__ void pow7(u64 p, u32* r) {
  u32 a[2] = { (u32)p, (u32)(p >> 32) };
  u32 p2[4]; mul_nm<2,2>(a, a, p2);
  u32 p3[6]; mul_nm<4,2>(p2, a, p3);
  u32 p6[12]; mul_nm<6,6>(p3, p3, p6);
  mul_nm<12,2>(p6, a, r);
}
// add_to: running S (16 limbs) += p^7 (14 limbs), mod 2^512.
__device__ __forceinline__ void add_to(u32* acc, const u32* r) {
  u64 c = 0;
  #pragma unroll
  for (int i = 0; i < 14; i++) { c += (u64)acc[i] + (u64)r[i]; acc[i] = (u32)c; c >>= 32; }
  #pragma unroll
  for (int i = 14; i < 16; i++) { c += (u64)acc[i]; acc[i] = (u32)c; c >>= 32; }
}
// divides7: device version of divides_cpu (uses __umul64hi). True iff odd m divides S.
__device__ __forceinline__ bool divides7(const u32* S, u64 m) {
  u64 inv = (3 * m) ^ 2;
  inv *= 2 - m * inv; inv *= 2 - m * inv; inv *= 2 - m * inv; inv *= 2 - m * inv;
  u64 c = 0;
  #pragma unroll
  for (int i = 0; i < 8; i++) {
    u64 s = (u64)S[2 * i] | ((u64)S[2 * i + 1] << 32);
    u64 x = s - c; u64 b = (s < c) ? 1ull : 0ull;
    u64 q = x * inv;
    c = __umul64hi(q, m) + b;
  }
  return c == 0;
}
// group_sums (pass 1), one thread per group: sums[g] = sum of p^7 over the group's primes, exact.
//   Computed as sum_k C(7,k) A^(7-k) D_k with D_k = sum d^k (A = anchor, d = p - A), so the
//   per-prime work is only the small powers of d.
//   Inputs: gaps, groups, ngroups. Output: sums[16g..16g+15]. Failure: d >= 2^24 -> *aerr = 1; the host
//   aborts with exit 10. Any other error is caught by the host's ends[g] == pre[g+1] check.
__global__ void group_sums(const u16* gaps, const Group* groups, u32* sums, u32 ngroups, u32* aerr) {
  u32 gid = blockIdx.x * blockDim.x + threadIdx.x;
  if (gid >= ngroups) return;
  Group g = groups[gid];
  u32 acc[16];
  #pragma unroll
  for (int i = 0; i < 16; i++) acc[i] = 0;
  if (g.count != 0) {
    u32 D1[2] = {0,0}, D2[2] = {0,0}, D3[3] = {0,0,0}, D4[4] = {0,0,0,0}, D5[5] = {0,0,0,0,0}, D6[5] = {0,0,0,0,0}, D7[6] = {0,0,0,0,0,0};
    u32 d = 0;
    for (u32 k = 0; k < g.count; k++) {
      d += gaps[g.gstart + k];
      if (d >= (1u << 24)) { atomicExch(aerr, 1u); break; }
      u32 dd[1] = { d };
      u64 t2 = (u64)d * (u64)d; u32 d2[2] = { (u32)t2, (u32)(t2 >> 32) };
      u32 d3[3]; mul_nm<2,1>(d2, dd, d3);
      u32 d4[4]; mul_nm<2,2>(d2, d2, d4);
      u32 d5[4]; mul_nm<3,1>(d4, dd, d5);
      u32 d6[6]; mul_nm<3,3>(d3, d3, d6);
      u32 d7[6]; mul_nm<5,1>(d6, dd, d7);
      u32 e1[2] = { d, 0u };
      add_n<2>(D1, e1); add_n<2>(D2, d2);
      add_n<3>(D3, d3);
      u32 e4[4] = { d4[0], d4[1], d4[2], 0u }; add_n<4>(D4, e4);
      u32 e5[5] = { d5[0], d5[1], d5[2], d5[3], 0u }; add_n<5>(D5, e5);
      add_n<5>(D6, d6);
      add_n<6>(D7, d7);
    }
    u32 A[2] = { (u32)g.anchor, (u32)(g.anchor >> 32) };
    u32 A2[4]; mul_nm<2,2>(A, A, A2);
    u32 A3[6]; mul_nm<4,2>(A2, A, A3);
    u32 A4[8]; mul_nm<4,4>(A2, A2, A4);
    u32 A5[10]; mul_nm<8,2>(A4, A, A5);
    u32 A6[12]; mul_nm<6,6>(A3, A3, A6);
    u32 A7[14]; mul_nm<12,2>(A6, A, A7);
    u32 cnt[1] = { g.count };
    mul_acc16<14,1>(acc, A7, cnt);
    u32 T1[3]; mul_small<2>(D1, 7u, T1);  mul_acc16<12,3>(acc, A6, T1);
    u32 T2[3]; mul_small<2>(D2, 21u, T2); mul_acc16<10,3>(acc, A5, T2);
    u32 T3[4]; mul_small<3>(D3, 35u, T3); mul_acc16<8,4>(acc, A4, T3);
    u32 T4[5]; mul_small<4>(D4, 35u, T4); mul_acc16<6,5>(acc, A3, T4);
    u32 T5[6]; mul_small<5>(D5, 21u, T5); mul_acc16<4,6>(acc, A2, T5);
    u32 T6[6]; mul_small<5>(D6, 7u, T6);  mul_acc16<2,6>(acc, A, T6);
    u32 one[1] = { 1u }; mul_acc16<6,1>(acc, D7, one);
  }
  #pragma unroll
  for (int i = 0; i < 16; i++) sums[gid * 16 + i] = acc[i];
}
// group_test (pass 2), one thread per group: start from the exact prefix pre[g], add p^7 for each
//   prime (direct pow7), and test m | S for every odd m (m = mbatch + pidx + k + 1). Hits (m, p) go to
//   hits[] via atomicAdd on nhits (max 1024 stored per batch). ends[g] = S after the group, which the
//   host compares with pre[g+1].
__global__ void group_test(const u16* gaps, const Group* groups, const u32* pre, u32* ends, u32* nhits, u64* hits, u32 ngroups, u64 mbatch) {
  u32 gid = blockIdx.x * blockDim.x + threadIdx.x;
  if (gid >= ngroups) return;
  Group g = groups[gid];
  u32 S[16];
  #pragma unroll
  for (int i = 0; i < 16; i++) S[i] = pre[gid * 16 + i];
  u64 p = g.anchor;
  u64 m = mbatch + g.pidx;
  for (u32 k = 0; k < g.count; k++) {
    p += gaps[g.gstart + k];
    u32 r[14]; pow7(p, r);
    add_to(S, r);
    m += 1;
    if ((m & 1ull) && divides7(S, m)) {
      u32 h = atomicAdd(nhits, 1u);
      if (h < 1024) { hits[2 * h] = m; hits[2 * h + 1] = p; }
    }
  }
  #pragma unroll
  for (int i = 0; i < 16; i++) ends[gid * 16 + i] = S[i];
}

// GPU sieve: same design as in a232865.mm. Odd-only bitmap, bit i <-> chunkStart + 2i + 1 (chunkStart
// even), bit set = composite. Primes 3..23 come from two periodic patterns, primes 29..Q1-1 are
// sieved in 32 KB shared-memory tiles (2^18 bits) by sieve_small, primes >= Q1 by sieve_large with
// global atomics. The bitmap is then compacted into u16 gaps + group descriptors in a ring slot.
// ============================== GPU sieve ==============================
#define TILE_WORDS 8192u
#define TILE_BITS (TILE_WORDS * 32u)
// SieveParams: per-chunk parameters passed by value to every sieve kernel (fields as in a232865.mm).
struct SieveParams { u64 segStart, chunkStart; u32 nbits, chunkBitOff, nsmall, nprimes, gapcap, grpcap, G, goff, grpoff, nitems, itemEnd, pad; };

// seg_init: per segment and sieving prime q: r0 = (segStart+1) mod q. For large primes also
//   state = bit offset of the first odd multiple >= max(segStart+1, q^2), capped at 0xFFFFFFFF.
__global__ void seg_init(const u32* primes, u32* r0, u32* state, SieveParams P) {
  u32 tid = blockIdx.x * blockDim.x + threadIdx.x;
  if (tid >= P.nprimes) return;
  u64 q = primes[tid];
  u64 s1 = P.segStart + 1;
  u32 r = (u32)(s1 % q);
  r0[tid] = r;
  if (tid >= P.nsmall) {
    u32 d = (r == 0) ? 0u : (u32)q - r;
    if (d & 1u) d += (u32)q;
    u64 j = s1 + d; u64 q2 = q * q;
    u64 bo = (j < q2) ? ((q2 - s1) >> 1) : (u64)(d >> 1);
    state[tid] = (bo > 0xFFFFFFFFull) ? 0xFFFFFFFFu : (u32)bo;
  }
}
// sieve_large: grid-stride over the large primes (several per thread). atomicOr every odd multiple into
//   the chunk bitmap, then store the next hit relative to the next chunk in state[]. On the Orin the
//   bitmap does not fit in L2, so these atomics go to DRAM and limit the GPU sieve rate.
__global__ void sieve_large(const u32* primes, u32* state, u32* bits, SieveParams P) {
  u32 nthr = gridDim.x * blockDim.x;
  u32 nb = P.nbits;
  for (u32 idx = P.nsmall + blockIdx.x * blockDim.x + threadIdx.x; idx < P.nprimes; idx += nthr) {
    u32 q = primes[idx];
    u32 i = state[idx];
    for (; i < nb; i += q) atomicOr(&bits[i >> 5], 1u << (i & 31));
    state[idx] = i - nb;
  }
}
// sieve_small: one block of 1024 threads per 2^18-bit tile in shared memory. Pattern initialisation
//   (3..13 and 17..23), then balanced work items for primes 29..2047 and one thread per prime for
//   2048..Q1-1, then OR into the bitmap. See a232865.mm for the load-balancing rationale.
__global__ void sieve_small(const u32* primes, const u32* r0, u32* bits, const u32* pat, SieveParams P, const u32* pat2, const uint2* items) {
  __shared__ u32 tile[TILE_WORDS];
  u32 lid = threadIdx.x, tgs = blockDim.x;
  u32 bit0 = blockIdx.x * TILE_BITS;
  u64 hb = (P.chunkStart >> 1) + (u64)bit0;
  u32 ph1 = (u32)(hb % 15015ull), ph2 = (u32)(hb % 7429ull);
  for (u32 w = lid; w < TILE_WORDS; w += tgs) {
    u32 s1 = (ph1 + 32u * w) % 15015u; u32 wi = s1 >> 5, sh = s1 & 31u;
    u32 v = pat[wi] >> sh; if (sh) v |= pat[wi + 1] << (32u - sh);
    u32 s2 = (ph2 + 32u * w) % 7429u; u32 wi2 = s2 >> 5, sh2 = s2 & 31u;
    u32 v2 = pat2[wi2] >> sh2; if (sh2) v2 |= pat2[wi2 + 1] << (32u - sh2);
    tile[w] = v | v2;
  }
  __syncthreads();
  u32 off2 = 2u * (P.chunkBitOff + bit0);
  for (u32 it = lid; it < P.nitems; it += tgs) {
    uint2 itm = items[it]; u32 q = primes[itm.x];
    u32 r = r0[itm.x] + off2 % q; if (r >= q) r -= q;
    u32 d = (r == 0) ? 0u : q - r; if (d & 1u) d += q;
    u32 b0 = d >> 1;
    u32 s = itm.y; u32 e = min(s + 64u * q, TILE_BITS);
    u32 i = (s <= b0) ? b0 : b0 + ((s - b0 + q - 1u) / q) * q;
    for (; i < e; i += q) atomicOr(&tile[i >> 5], 1u << (i & 31));
  }
  for (u32 idx = P.itemEnd + lid; idx < P.nsmall; idx += tgs) {
    u32 q = primes[idx];
    u32 r = r0[idx] + off2 % q; if (r >= q) r -= q;
    u32 d = (r == 0) ? 0u : q - r;
    if (d & 1u) d += q;
    for (u32 i = d >> 1; i < TILE_BITS; i += q) atomicOr(&tile[i >> 5], 1u << (i & 31));
  }
  __syncthreads();
  u32 wbase = bit0 >> 5; u32 nw = P.nbits >> 5;
  for (u32 w = lid; w < TILE_WORDS; w += tgs) if (wbase + w < nw) bits[wbase + w] |= tile[w];
}
// count_blocks: cnt[t] = primes (zero bits) in 4096-bit block t.
__global__ void count_blocks(const u32* bits, u32* cnt, SieveParams P) {
  u32 t = blockIdx.x * blockDim.x + threadIdx.x;
  u32 nblk = P.nbits >> 12; if (t >= nblk) return;
  u32 c = 0; for (u32 w = 0; w < 128; w++) c += 32u - __popc(bits[t * 128 + w]);
  cnt[t] = c;
}
// scan_blocks: single block of 1024 threads: off = exclusive prefix sum of cnt, total = primes in chunk.
__global__ void scan_blocks(const u32* cnt, u32* off, u32* total, SieveParams P) {
  __shared__ u32 part[1024];
  u32 lid = threadIdx.x, tgs = blockDim.x;
  u32 nblk = P.nbits >> 12;
  u32 per = (nblk + tgs - 1) / tgs;
  u32 b0 = min(lid * per, nblk), b1 = min(b0 + per, nblk);
  u32 s = 0; for (u32 b = b0; b < b1; b++) s += cnt[b];
  part[lid] = s;
  __syncthreads();
  for (u32 o = 1; o < tgs; o <<= 1) {
    u32 v = (lid >= o) ? part[lid - o] : 0u;
    __syncthreads();
    part[lid] += v;
    __syncthreads();
  }
  u32 incl = part[lid];
  if (lid == tgs - 1) total[0] = incl;
  u32 acc = incl - s; for (u32 b = b0; b < b1; b++) { off[b] = acc; acc += cnt[b]; }
}
// emit_primes: pbuf[] = sorted bit positions of the primes (writes beyond gapcap dropped; reported later).
__global__ void emit_primes(const u32* bits, const u32* off, u32* pbuf, SieveParams P) {
  u32 t = blockIdx.x * blockDim.x + threadIdx.x;
  u32 nblk = P.nbits >> 12; if (t >= nblk) return;
  u32 o = off[t];
  for (u32 w = 0; w < 128; w++) {
    u32 v = ~bits[t * 128 + w];
    while (v) { u32 b = __ffs(v) - 1; v &= v - 1; if (o < P.gapcap) pbuf[o] = (t * 128 + w) * 32 + b; o++; }
  }
}
// make_gaps: u16 gaps into the ring slot. err = 1 if total > gapcap, err = 2 if a gap exceeds 65535.
__global__ void make_gaps(const u32* pbuf, const u32* total, u16* gaps, u32* err, SieveParams P) {
  u32 i = blockIdx.x * blockDim.x + threadIdx.x;
  u32 n = total[0];
  if (n > P.gapcap) { if (i == 0) atomicExch(err, 1u); return; }
  if (i >= n) return;
  u32 g = (i == 0) ? (2u * pbuf[0] + 1u) : 2u * (pbuf[i] - pbuf[i - 1]);
  if (g > 65535u) atomicExch(err, 2u);
  gaps[P.goff + i] = (u16)g;
}
// fill_groups: one thread per group slot: descriptors for groups of G primes, padding (count 0) after.
__global__ void fill_groups(const u32* pbuf, const u32* total, Group* groups, SieveParams P) {
  u32 j = blockIdx.x * blockDim.x + threadIdx.x;
  if (j >= P.grpcap) return;
  u32 n = min(total[0], P.gapcap);
  u32 i = j * P.G;
  Group g;
  if (i < n) { g.anchor = (i == 0) ? P.chunkStart : P.chunkStart + 1 + 2ull * (u64)pbuf[i - 1]; g.pidx = 0; g.gstart = P.goff + i; g.count = min(P.G, n - i); }
  else { g.anchor = 0; g.pidx = 0; g.gstart = P.goff; g.count = 0; }
  groups[P.grpoff + j] = g;
}

// ============================== host ==============================
// Opts: command-line options and defaults (see a232865.mm for the meaning of each). CUDA-specific
//   defaults: R=64 ring slots, B=16 chunks per batch (memory), sievesize = primesieve sieve in KiB.
struct Opts {
  u64 x=0, m=0; Big S{}; bool haveS=false;
  u64 endx=0; int threads=-1; u64 C=1ull<<28; int LAMBDA=8; int R=64; int B=16; u32 G=512;
  int gpu=0; u32 Q1=2097152; u32 ppt=32; int sievesize=256;
  std::string state, log, hitsfile, ckfile; bool verify=false; int spot=8; double logevery=60; u64 ckevery=10000000000000ull;
};
// logmsg: timestamped message to stderr and (if --log) to the log file, flushed immediately.
static FILE* g_log=nullptr;
static void logmsg(const char* fmt, ...) __attribute__((format(printf,1,2)));
static void logmsg(const char* fmt, ...){
  char buf[4096]; va_list ap; va_start(ap,fmt); vsnprintf(buf,sizeof buf,fmt,ap); va_end(ap);
  time_t t=time(nullptr); char ts[64]; strftime(ts,sizeof ts,"%Y-%m-%d %H:%M:%S",localtime(&t));
  fprintf(stderr,"[%s] %s\n",ts,buf); fflush(stderr);
  if(g_log){ fprintf(g_log,"[%s] %s\n",ts,buf); fflush(g_log); }
}
// load_state: read x, m, S from a state file. False if the file is missing or incomplete.
static bool load_state(const std::string& fn, u64& x, u64& m, Big& S){
  FILE* f=fopen(fn.c_str(),"r"); if(!f) return false;
  char key[64], val[256]; bool hx=false,hm=false,hs=false;
  while(fscanf(f,"%63s %255s",key,val)==2){
    if(!strcmp(key,"x")){ x=strtoull(val,0,10); hx=true; }
    else if(!strcmp(key,"m")){ m=strtoull(val,0,10); hm=true; }
    else if(!strcmp(key,"S")){ hs=big_from_hex(S,val); }
  }
  fclose(f); return hx&&hm&&hs;
}
// save_state: atomic replace (tmp + fsync + rename); exit(2) if the file cannot be written.
static void save_state(const std::string& fn, u64 x, u64 m, const Big& S){
  std::string tmp=fn+".tmp";
  FILE* f=fopen(tmp.c_str(),"w"); if(!f){ logmsg("ERROR cannot write %s",tmp.c_str()); exit(2); }
  fprintf(f,"x %llu\nm %llu\nS %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  fflush(f); fsync(fileno(f)); fclose(f);
  if(rename(tmp.c_str(),fn.c_str())!=0){ logmsg("ERROR rename state"); exit(2); }
}
// hostalloc<T>(n, &dptr): allocate n zeroed elements of pinned, mapped host memory.
//   Returns the host pointer and stores the device alias in *dptr. Failure: CK() exits (20).
template<class T> static T* hostalloc(size_t n, T** dptr){
  void* h=nullptr; CK(cudaHostAlloc(&h, n*sizeof(T), cudaHostAllocMapped)); memset(h,0,n*sizeof(T));
  void* d=nullptr; CK(cudaHostGetDevicePointer(&d, h, 0)); *dptr=(T*)d; return (T*)h;
}

// =====================================================================================================
// main: same structure as a232865.mm: options -> state -> ring -> producers -> consumer loop.
// =====================================================================================================
int main(int argc, char** argv){
  Opts o;
  for(int i=1;i<argc;i++){
    std::string a=argv[i]; auto nx=[&](){ if(i+1>=argc){fprintf(stderr,"missing value for %s\n",a.c_str()); exit(1);} return std::string(argv[++i]); };
    if(a=="--x") o.x=strtoull(nx().c_str(),0,10);
    else if(a=="--m") o.m=strtoull(nx().c_str(),0,10);
    else if(a=="--S"){ if(!big_from_hex(o.S,nx())){fprintf(stderr,"bad S\n");return 1;} o.haveS=true; }
    else if(a=="--end") o.endx=strtoull(nx().c_str(),0,10);
    else if(a=="--threads") o.threads=atoi(nx().c_str());
    else if(a=="--C") o.C=strtoull(nx().c_str(),0,10);
    else if(a=="--lambda") o.LAMBDA=atoi(nx().c_str());
    else if(a=="--R") o.R=atoi(nx().c_str());
    else if(a=="--B") o.B=atoi(nx().c_str());
    else if(a=="--G") o.G=(u32)atoi(nx().c_str());
    else if(a=="--state") o.state=nx();
    else if(a=="--log") o.log=nx();
    else if(a=="--hits") o.hitsfile=nx();
    else if(a=="--checkpoints") o.ckfile=nx();
    else if(a=="--ckevery") o.ckevery=strtoull(nx().c_str(),0,10);
    else if(a=="--logevery") o.logevery=atof(nx().c_str());
    else if(a=="--verify") o.verify=true;
    else if(a=="--spot") o.spot=atoi(nx().c_str());
    else if(a=="--gpu") o.gpu=atoi(nx().c_str());
    else if(a=="--q1") o.Q1=(u32)atoi(nx().c_str());
    else if(a=="--ppt") o.ppt=(u32)std::max(1,atoi(nx().c_str()));
    else if(a=="--sievesize") o.sievesize=atoi(nx().c_str());
    else { fprintf(stderr,"unknown option %s\n",a.c_str()); return 1; }
  }
  if(!o.log.empty()) g_log=fopen(o.log.c_str(),"a");
  if(!o.state.empty()){
    u64 sx,sm; Big sS; if(load_state(o.state,sx,sm,sS)){ o.x=sx; o.m=sm; o.S=sS; o.haveS=true; logmsg("resumed from %s: x=%llu m=%llu",o.state.c_str(),(unsigned long long)o.x,(unsigned long long)o.m); }
  }
  if(!o.haveS){ fprintf(stderr,"need --x --m --S (or a state file)\n"); return 1; }
  if(o.endx<=o.x){ logmsg("nothing to do: x=%llu end=%llu",(unsigned long long)o.x,(unsigned long long)o.endx); return 0; }
  if(o.R % o.B){ fprintf(stderr,"R must be a multiple of B\n"); return 1; }
  if(o.G>512 || o.G==0){ fprintf(stderr,"G must be in 1..512\n"); return 1; }
  if(o.threads<0) o.threads=(int)std::thread::hardware_concurrency();
  if(o.gpu>4) o.gpu=4;
  primesieve::set_sieve_size(o.sievesize);

  // ---- CUDA device and the consumer stream ----
  cudaDeviceProp prop; CK(cudaGetDeviceProperties(&prop,0));
  cudaStream_t sC; CK(cudaStreamCreateWithFlags(&sC,cudaStreamNonBlocking));

  // ---- geometry: gapcap from the prime density at x (+6% + 20000), grpcap groups per chunk ----
  const u64 C=o.C; const int R=o.R, B=o.B, LAMBDA=o.LAMBDA; const u32 G=o.G;
  const u64 base0=o.x+1;
  const u64 nchunks=(o.endx - o.x + C - 1)/C;
  double lnx = log((double)std::max<u64>(o.x, 1000));
  const u64 gapcap = (u64)((double)C/(lnx-1.2)*1.06) + 20000;
  const u64 grpcap = gapcap / G + 2;
  if(gapcap*R >= (1ull<<32)){ fprintf(stderr,"gap ring too large for u32 index; reduce R or C\n"); return 1; }
  logmsg("device %s (sm_%d%d); threads=%d C=%llu lambda=%d R=%d B=%d G=%u gapcap=%llu grpcap=%llu ring=%.2f GB; x=%llu end=%llu chunks=%llu",
       prop.name, prop.major, prop.minor, o.threads,(unsigned long long)C,LAMBDA,R,B,G,(unsigned long long)gapcap,(unsigned long long)grpcap,
       (gapcap*2.0*R + grpcap*(sizeof(Group)+64*3.0)*R)/1e9,(unsigned long long)o.x,(unsigned long long)o.endx,(unsigned long long)nchunks);

  // ---- ring buffers in pinned mapped memory: host pointer (*H / *All) + device alias (*D) ----
  u16 *gapsD; Group *grpD; u32 *sumsD, *preD, *endsD, *nhitsD, *aerrD; u64* hitsD;
  u16* gapsAll=hostalloc<u16>(gapcap*R,&gapsD);
  Group* grpAll=hostalloc<Group>(grpcap*R,&grpD);
  u32* sumsH=hostalloc<u32>(grpcap*16*R,&sumsD);
  u32* preH=hostalloc<u32>(grpcap*16*R,&preD);
  u32* endsH=hostalloc<u32>(grpcap*16*R,&endsD);
  u64* hitsH=hostalloc<u64>(2048,&hitsD);
  u32* nhitsH=hostalloc<u32>(4,&nhitsD);
  u32* aerrH=hostalloc<u32>(4,&aerrD);

  // ---- producer/consumer synchronisation (same protocol as a232865.mm):
  //      slotChunk[s] = c+1 when chunk c is complete; consumed = chunks processed; nextSeg = next
  //      segment to claim; stop / sieveErr = shutdown / producer error. ----
  std::vector<std::atomic<u64>> slotChunk(R);
  for(auto& s: slotChunk) s.store(0);
  std::vector<u64> slotCount(R,0);
  std::atomic<u64> consumed{0}, nextSeg{0};
  std::atomic<bool> stop{false}, sieveErr{false};
  const u64 nseg=(nchunks + LAMBDA - 1)/LAMBDA;

  // wait_slot(c): wait until slot c % R is free (c < consumed + R); false if stop was requested.
  auto wait_slot=[&](u64 c)->bool{ while(c >= consumed.load(std::memory_order_acquire) + (u64)R){ if(stop) return false; usleep(500); } return true; };
  // cpu_segment(c0, c1): primesieve iterator over the segment, u16 gaps + groups per chunk. Errors
  //   (gap > 65535, capacity exceeded) set sieveErr + stop, and the consumer exits 4.
  auto cpu_segment=[&](u64 c0, u64 c1){
    u64 segStart=base0+c0*C, segEnd=std::min<u64>(base0+c1*C, o.endx+1);
    primesieve::iterator it(segStart, segEnd);
    it.generate_next_primes(); size_t pi=0;
    for(u64 c=c0;c<c1;c++){
      if(!wait_slot(c)) return;
      u64 s=c%R; u64 a=base0+c*C, b=std::min<u64>(a+C, o.endx+1);
      u16* gp=gapsAll+s*gapcap; Group* gr=grpAll+s*grpcap; u32 goff=(u32)(s*gapcap);
      u64 prev=a, cnt=0, ganchor=a, gstart=0; u32 ng=0, gcount=0;
      for(;;){
        if(pi>=it.size_){ it.generate_next_primes(); pi=0; }
        u64 p=it.primes_[pi]; if(p>=b) break; pi++;
        u64 d=p-prev; if(d>65535 || cnt>=gapcap){ sieveErr=true; stop=true; return; }
        gp[cnt++]=(u16)d; prev=p;
        if(++gcount==G){ gr[ng++]=Group{ganchor,0,(u32)(goff+gstart),gcount}; ganchor=p; gstart=cnt; gcount=0; }
      }
      if(gcount) gr[ng++]=Group{ganchor,0,(u32)(goff+gstart),gcount};
      if(ng>grpcap){ sieveErr=true; stop=true; return; }
      for(u64 k=ng;k<grpcap;k++) gr[k]=Group{0,0,goff,0};
      slotCount[s]=cnt;
      slotChunk[s].store(c+1, std::memory_order_release);
    }
  };

  // gpuOK: GPU sieving is used only for even chunk starts above 2^34 with suitable C/LAMBDA (else CPU).
  // ---- GPU sieve producer ----
  const u32 nbitsC=(u32)(C/2);
  bool gpuOK = o.gpu>0 && (base0%2==0) && base0 > (1ull<<34) && (C % (2*262144))==0 && (u64)LAMBDA*nbitsC <= (1ull<<31);
  if(o.gpu>0 && !gpuOK) logmsg("GPU sieve disabled (needs even chunk starts, x > 2^34, C multiple of 2^19, lambda*C/2 <= 2^31)");
  u32 *gPrimes=nullptr,*gPat=nullptr,*gPat2=nullptr;
  struct GCtx { u32 *r0,*state,*bits,*cnt,*off,*total,*pbuf,*err,*errH,*totalH; cudaStream_t st; };
  std::vector<GCtx> gctx;
  uint2* gItems=nullptr; u32 gNprimes=0,gNsmall=0,gNitems=0,gItemEnd=0;
  if(gpuOK){
    std::vector<u32> pr; primesieve::generate_primes(17, (u64)sqrtl((long double)o.endx)+2, &pr);
    gNprimes=(u32)pr.size(); while(gNsmall<gNprimes && pr[gNsmall]<o.Q1) gNsmall++;
    if(pr.size()<3 || pr[0]!=17 || pr[1]!=19 || pr[2]!=23){ fprintf(stderr,"unexpected sieving prime list\n"); return 1; }
    std::vector<u32> pat((15015+64)/32+2,0), pat2((7429+64)/32+2,0);
    for(u32 k=0;k<15015+64;k++){ u64 n=2*(u64)k+1; if(n%3==0||n%5==0||n%7==0||n%11==0||n%13==0) pat[k>>5]|=1u<<(k&31); }
    for(u32 k=0;k<7429+64;k++){ u64 n=2*(u64)k+1; if(n%17==0||n%19==0||n%23==0) pat2[k>>5]|=1u<<(k&31); }
    std::vector<u32> items; u32 ie=3; while(ie<gNsmall && pr[ie]<2048) ie++;
    for(u32 k=3;k<ie;k++){ u32 q=pr[k]; for(u32 st=0; st<262144; st+=64*q){ items.push_back(k); items.push_back(st);} }
    gItemEnd=ie; gNitems=(u32)(items.size()/2);
    CK(cudaMalloc(&gPrimes,pr.size()*4)); CK(cudaMemcpy(gPrimes,pr.data(),pr.size()*4,cudaMemcpyHostToDevice));
    CK(cudaMalloc(&gPat,pat.size()*4)); CK(cudaMemcpy(gPat,pat.data(),pat.size()*4,cudaMemcpyHostToDevice));
    CK(cudaMalloc(&gPat2,pat2.size()*4)); CK(cudaMemcpy(gPat2,pat2.data(),pat2.size()*4,cudaMemcpyHostToDevice));
    CK(cudaMalloc(&gItems,std::max<size_t>(items.size(),2)*4)); CK(cudaMemcpy(gItems,items.data(),items.size()*4,cudaMemcpyHostToDevice));
    for(int gi=0; gi<o.gpu; gi++){     // one buffer set + stream per GPU producer thread
      GCtx g{};
      CK(cudaMalloc(&g.r0,pr.size()*4)); CK(cudaMalloc(&g.state,pr.size()*4));
      CK(cudaMalloc(&g.bits,nbitsC/8)); CK(cudaMalloc(&g.cnt,(nbitsC/4096+16)*4)); CK(cudaMalloc(&g.off,(nbitsC/4096+16)*4));
      CK(cudaMalloc(&g.pbuf,gapcap*4));
      g.totalH=hostalloc<u32>(4,&g.total); g.errH=hostalloc<u32>(4,&g.err);
      CK(cudaStreamCreateWithFlags(&g.st,cudaStreamNonBlocking));
      gctx.push_back(g);
    }
    logmsg("GPU sieve enabled: %u sieving primes (%u small < Q1=%u, %u work items)",gNprimes,gNsmall,o.Q1,gNitems);
  }
  // gpu_segment(gi, c0, c1): GPU producer gi on its own stream and buffer set. seg_init, then per
  //   chunk: memset, sieve_large, sieve_small, count/scan/emit, make_gaps, fill_groups, synchronize,
  //   check err/total, publish the slot. Errors set sieveErr + stop.
  std::atomic<u64> gpuChunks{0};
  auto gpu_segment=[&](int gi, u64 c0, u64 c1){
    GCtx& X=gctx[gi]; cudaStream_t sG=X.st;
    u32 *gR0=X.r0,*gState=X.state,*gBits=X.bits,*gCnt=X.cnt,*gOff=X.off,*gTotal=X.total,*gPbuf=X.pbuf,*gErr=X.err,*gErrH=X.errH,*gTotalH=X.totalH;
    SieveParams P{}; P.segStart=base0+c0*C; P.nsmall=gNsmall; P.nprimes=gNprimes; P.nitems=gNitems; P.itemEnd=gItemEnd;
    P.gapcap=(u32)gapcap; P.grpcap=(u32)grpcap; P.G=G; P.nbits=nbitsC;
    seg_init<<<(gNprimes+255)/256,256,0,sG>>>(gPrimes,gR0,gState,P);
    CK(cudaStreamSynchronize(sG));
    for(u64 c=c0;c<c1;c++){
      if(!wait_slot(c)) return;
      u64 s=c%R;
      P.chunkStart=base0+c*C; P.chunkBitOff=(u32)((c-c0)*nbitsC); P.goff=(u32)(s*gapcap); P.grpoff=(u32)(s*grpcap);
      *gErrH=0;
      CK(cudaMemsetAsync(gBits,0,nbitsC/8,sG));
      u32 nl=gNprimes-gNsmall; u32 nthr=std::max<u32>(1,(nl+o.ppt-1)/o.ppt);
      sieve_large<<<(nthr+255)/256,256,0,sG>>>(gPrimes,gState,gBits,P);
      sieve_small<<<nbitsC/262144,1024,0,sG>>>(gPrimes,gR0,gBits,gPat,P,gPat2,gItems);
      count_blocks<<<(nbitsC/4096+255)/256,256,0,sG>>>(gBits,gCnt,P);
      scan_blocks<<<1,1024,0,sG>>>(gCnt,gOff,gTotal,P);
      emit_primes<<<(nbitsC/4096+255)/256,256,0,sG>>>(gBits,gOff,gPbuf,P);
      make_gaps<<<(u32)((gapcap+255)/256),256,0,sG>>>(gPbuf,gTotal,gapsD,gErr,P);
      fill_groups<<<(u32)((grpcap+255)/256),256,0,sG>>>(gPbuf,gTotal,grpD,P);
      cudaError_t e=cudaStreamSynchronize(sG);
      u32 total=*gTotalH, gerr=*gErrH;
      if(e!=cudaSuccess || gerr || total>gapcap){ logmsg("ERROR: GPU sieve failed (%s err %u total %u)",cudaGetErrorString(e),gerr,total); sieveErr=true; stop=true; return; }
      slotCount[s]=total;
      slotChunk[s].store(c+1, std::memory_order_release);
      gpuChunks++;
    }
  };
  // producer(gi): claim segments until done; gi < 0 = CPU sieving, else GPU buffer set gi. The last,
  //   partial segment always goes to the CPU path.
  auto producer=[&](int gi){
    for(;;){
      u64 sg=nextSeg++; if(sg>=nseg || stop) return;
      u64 c0=sg*LAMBDA, c1=std::min<u64>(c0+LAMBDA, nchunks);
      bool full = base0+c1*C-1 <= o.endx;
      if(gi>=0 && full) gpu_segment(gi,c0,c1); else cpu_segment(c0,c1);
      if(stop) return;
    }
  };
  std::vector<std::thread> prod;
  for(int t=0;t<o.threads;t++) prod.emplace_back(producer,-1);
  if(gpuOK) for(int t=0;t<o.gpu;t++) prod.emplace_back(producer,t);

  // =================================================================================================
  // CONSUMER LOOP (same as a232865.mm): per batch of B chunks: wait -> pidx -> group_sums -> CPU
  // prefix sums -> group_test -> checks (ends vs pre, spot checks, --verify) -> hits -> advance
  // state / checkpoints / log. CUDA events time pass 1 (k1) and pass 2 (k2).
  // =================================================================================================
  cudaEvent_t e0,e1,e2; CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1)); CK(cudaEventCreate(&e2));
  auto t_start=std::chrono::steady_clock::now(); auto t_lastlog=t_start, t_lastsave=t_start;
  std::mt19937_64 rng(0x5eed ^ o.x);
  u64 x=o.x, m=o.m; Big S=o.S; const u64 x0=o.x;
  u64 batches=0; double sum_gpu=0, sum_wait=0, sum_k1=0, sum_k2=0; u64 nextCk = o.ckevery ? (x/o.ckevery+1)*o.ckevery : ~0ull;
  u64 next_c=0; int rc=0;
  while(next_c<nchunks){
    u64 nb=std::min<u64>(B, nchunks-next_c);
    u64 s0=next_c%R;
    auto w0=std::chrono::steady_clock::now();
    for(u64 k=0;k<nb;k++){ while(slotChunk[s0+k].load(std::memory_order_acquire)!=next_c+k+1){ if(sieveErr){ logmsg("ERROR: sieve buffer overflow / gap too large"); stop=true; rc=4; goto out; } usleep(200);} }
    sum_wait+=std::chrono::duration<double>(std::chrono::steady_clock::now()-w0).count();
    {
      auto g0=std::chrono::steady_clock::now();
      Group* grp=grpAll+s0*grpcap; u64 ngr=nb*grpcap; u32 ngroups=(u32)ngr;
      u64 pidx=0, total=0;
      for(u64 k=0;k<nb;k++){ Group* gr=grp+k*grpcap; for(u64 j=0;j<grpcap;j++){ gr[j].pidx=pidx; pidx+=gr[j].count; } total+=slotCount[s0+k]; }
      if(pidx!=total){ logmsg("ERROR: group counts inconsistent"); stop=true; rc=9; goto out; }
      CK(cudaEventRecord(e0,sC));
      group_sums<<<(ngroups+255)/256,256,0,sC>>>(gapsD, grpD+s0*grpcap, sumsD+s0*grpcap*16, ngroups, aerrD);
      CK(cudaEventRecord(e1,sC));
      { cudaError_t e=cudaStreamSynchronize(sC); if(e!=cudaSuccess){ logmsg("ERROR GPU kernel1: %s",cudaGetErrorString(e)); stop=true; rc=5; goto out; } }
      { float ms; cudaEventElapsedTime(&ms,e0,e1); sum_k1+=ms/1e3; }
      if(*aerrH){ logmsg("ERROR: group span >= 2^24 in group_sums"); stop=true; rc=10; goto out; }
      const u64* sums=(const u64*)(sumsH+s0*grpcap*16); u64* pre=(u64*)(preH+s0*grpcap*16);
      Big run=S;
      for(u64 g=0; g<ngr; g++){ memcpy(pre+8*g, run.w, 64); big_add(run, sums+8*g); }
      *nhitsH=0;
      CK(cudaEventRecord(e1,sC));
      group_test<<<(ngroups+255)/256,256,0,sC>>>(gapsD, grpD+s0*grpcap, preD+s0*grpcap*16, endsD+s0*grpcap*16, nhitsD, hitsD, ngroups, m);
      CK(cudaEventRecord(e2,sC));
      { cudaError_t e=cudaStreamSynchronize(sC); if(e!=cudaSuccess){ logmsg("ERROR GPU kernel2: %s",cudaGetErrorString(e)); stop=true; rc=5; goto out; } }
      { float ms; cudaEventElapsedTime(&ms,e1,e2); sum_k2+=ms/1e3; }
      sum_gpu+=std::chrono::duration<double>(std::chrono::steady_clock::now()-g0).count();
      // ---- checks: ends[g] == pre[g+1] and ends[last] == new S (pass 1 == pass 2), CPU spot checks ----
      const u64* ends=(const u64*)(endsH+s0*grpcap*16);
      for(u64 g=0; g+1<ngr; g++){ if(memcmp(ends+8*g, pre+8*(g+1), 64)!=0){ logmsg("ERROR: kernel mismatch at group %llu",(unsigned long long)g); stop=true; rc=6; goto out; } }
      if(memcmp(ends+8*(ngr-1), run.w, 64)!=0){ logmsg("ERROR: final S mismatch"); stop=true; rc=6; goto out; }
      for(int t=0;t<o.spot;t++){
        u64 g=rng()%ngr; if(grp[g].count==0) continue;
        Big acc{}; u64 p=grp[g].anchor; for(u32 k=0;k<grp[g].count;k++){ p+=gapsAll[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(acc,r); }
        if(memcmp(acc.w, sums+8*g, 64)!=0){ logmsg("ERROR: GPU/CPU group sum mismatch at group %llu",(unsigned long long)g); stop=true; rc=7; goto out; }
      }
      if(o.verify){
        Big s2=S; u64 mm=m; u64 nh=0;
        for(u64 g=0; g<ngr; g++){ u64 p=grp[g].anchor; for(u32 k=0;k<grp[g].count;k++){ p+=gapsAll[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(s2,r); mm++; if((mm&1) && divides_cpu(s2.w,mm)){ nh++; logmsg("  cpu-verify hit m=%llu p=%llu",(unsigned long long)mm,(unsigned long long)p);} } }
        if(memcmp(s2.w,run.w,64)!=0 || mm!=m+total){ logmsg("ERROR: CPU verify mismatch"); stop=true; rc=8; goto out; }
      }
      u32 nh=*nhitsH;
      for(u32 h=0; h<nh && h<1024; h++){
        logmsg("HIT m=%llu p=%llu",(unsigned long long)hitsH[2*h],(unsigned long long)hitsH[2*h+1]);
        if(!o.hitsfile.empty()){ FILE* f=fopen(o.hitsfile.c_str(),"a"); if(f){ fprintf(f,"%llu %llu\n",(unsigned long long)hitsH[2*h],(unsigned long long)hitsH[2*h+1]); fclose(f);} }
      }
      S=run; m+=total; x=std::min<u64>(base0+(next_c+nb)*C-1, o.endx); batches++;
      next_c+=nb;
      consumed.store(next_c, std::memory_order_release);
      auto now=std::chrono::steady_clock::now();
      bool last = next_c>=nchunks;
      if(!o.state.empty() && (last || std::chrono::duration<double>(now-t_lastsave).count()>10)){ save_state(o.state,x,m,S); t_lastsave=now; }
      if(!o.ckfile.empty() && (x>=nextCk || last)){
        FILE* f=fopen(o.ckfile.c_str(),"a"); if(f){ fprintf(f,"x %llu m %llu S %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str()); fclose(f);}
        while(nextCk<=x) nextCk+=o.ckevery;
      }
      double el=std::chrono::duration<double>(now-t_start).count();
      if(last || nh || std::chrono::duration<double>(now-t_lastlog).count()>=o.logevery){
        logmsg("x=%llu m=%llu batches=%llu gpuchunks=%llu | %.3e num/s, gpu %.3fs/batch (k1 %.3f k2 %.3f), wait %.3fs/batch",
             (unsigned long long)x,(unsigned long long)m,(unsigned long long)batches,(unsigned long long)gpuChunks.load(),(double)(x-x0)/el, sum_gpu/batches, sum_k1/batches, sum_k2/batches, sum_wait/batches);
        t_lastlog=now;
      }
    }
  }
  // ---- shutdown: stop and join the producers, return the exit code ----
out:
  stop=true;
  for(auto& t:prod) t.join();
  if(rc) return rc;
  logmsg("DONE x=%llu m=%llu S=%s",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  printf("FINAL x %llu m %llu S %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  return 0;
}
