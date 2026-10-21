// a174862_cuda.cu — CUDA (NVIDIA GPU) scanner for OEIS A174862: kernels and host in one file.
//
// a(n) = smallest prime p such that S(p) = sum of q^2 over all primes q <= p is divisible by 10^n.
//
// This is a direct port of the Metal scanner (../gpu/a174862_gpu.mm + ../gpu/sieve_v3.metal):
// same algorithm, same command line, same state/CSUMS files and output lines, so coord.py can
// drive it unchanged (as ./gpu/a174862_gpu). See sieve_v3.metal for the full THEORY OF OPERATION.
// In short:
//   * wheel-30 segmented sieve: 8 class arrays, index j <-> n = B0 + 30*j + r_k; rounds of
//     L = 2^LOGL indices per class; small/medium primes (<= PL) crossed off in shared-memory blocks
//     of BLK = 2^LOGBLK bits (block_sieve), large primes scattered into a device bitmap (large_mark);
//   * per round: scanA (per-block totals of p^2 via popcounts and exact small integers),
//     scanB (prefix over blocks + running S), scanC (per-prime 2-adic filter on S mod 2^32, queueing
//     candidates), scanD (exact mod-10^18 test of candidates);
//   * the sieve state carries across rounds (med_update) and chunks (rebase); the running S stays on
//     the device for a whole block; results are copied back once per block.
// Port notes: threadgroup -> thread block, threadgroup memory -> shared memory (dynamic for
// block_sieve so LOGBLK can grow up to the 99 KB opt-in limit on GB10), atomic_fetch_or -> atomicOr,
// popcount -> __popc. All launches go to the default stream, which serializes them in order.
// Tuning (GB10, DGX Spark), from 3.0e10 to ~2.0e11 numbers/s at 1e15 (1.4e11 at 1e16), on par with an
// M4 Max: a barrier between the small- and medium-prime phases of block_sieve (5.8x on that kernel),
// 64 KB blocks, 16-byte copies in block_sieve (2.3x on that kernel), one class-ordered large_mark
// launch, __fdividef in blk_off. Tried and rejected: larger or smaller rounds (LOGL 24/26), other
// PL cutoffs, interleaved small-prime tasks, one thread per prime across classes (L2 thrash).
// What remains: large_mark (~45% at 1e15, ~60% at 1e16; L2 atomics plus per-pair state traffic).
//
// Build (on the Spark): nvcc -O3 -arch=native -std=c++17 -o a174862_gpu a174862_cuda.cu -lprimesieve
//   optional: -DLOGBLK=18 (32 KB blocks), -DLOGL=..  Env: CSUMS, GPU_PL, GPU_BENCH, GPU_PROFILE.
// Usage: a174862_gpu <state_file> <stop> <chunk> <block> <threads(ignored)> <record_min>
#include <primesieve.hpp>
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <vector>

#ifndef LOGL
#define LOGL 25
#endif
#ifndef LOGBLK
#define LOGBLK 19               // 64 KB shared-memory blocks (needs the opt-in limit; 99 KB on GB10)
#endif
#define L (1u << LOGL)
#define LW (L / 32)
#define BLK (1u << LOGBLK)      // indices per block (BLK/8 bytes of shared memory; BLKW % 4 == 0 for uint4 copies)
#define BLKW (BLK / 32)
#define NBLK (L / BLK)          // blocks per class per round

typedef unsigned long long ull;
typedef unsigned int u32;

static const ull M18 = 1000000000000000000ULL;
static const u32 MAXH = 1u << 20;
static const u32 MAXC = 1u << 18;   // hit candidates per round that pass the low-bit filter

#define MOD 1000000000000000000ULL
#define E9 1000000000ULL
__constant__ u32 RK[8] = {1, 7, 11, 13, 17, 19, 23, 29};

// Kernel parameters (passed by value to every launch).
struct Params {
  ull B0, lo, hi;     // round base (multiple of 30); numbers outside [lo, hi) are ignored
  u32 ntasks, nsmall, nmed, nlarge, mask, rmin, pad0, pad1;
};

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(2); } } while (0)

// (a + b) mod 10^18 for a, b < 10^18.
__device__ __forceinline__ ull addmod(ull a, ull b) { ull r = a + b; return r >= MOD ? r - MOD : r; }
// (a * b) mod 10^18 for a, b < 10^18, in 64-bit arithmetic via the split a = a1*10^9 + a0.
__device__ __forceinline__ ull mulmod(ull a, ull b) {
  ull a1 = a / E9, a0 = a - a1 * E9;
  ull b1 = b / E9, b0 = b - b1 * E9;
  ull mid = (a1 * b0 + a0 * b1) % E9;
  ull r = mid * E9 + a0 * b0;
  return r >= MOD ? r - MOD : r;
}
// Trailing decimal zeros of a residue mod 10^18 ("v"); 0 counts as 18.
__device__ u32 tzdec(ull r) {
  if (r == 0) return 18;
  u32 v = 0;
  while (r % 10 == 0) { r /= 10; v++; }
  return v;
}

// One thread per sieving prime: first index j >= 0 with p | B0 + 30*j + r_k, for each class k:
// j0 = -(B0 + r_k) * 30^{-1} mod p.
__global__ void init_offsets(const u32* primes, const u32* inv30, u32* med_j0, u32* large_st, Params P) {
  u32 i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= P.nmed + P.nlarge) return;
  u32 p = primes[i];
  u32 rB = (u32)(P.B0 % p);
  ull iv = inv30[i];
  for (u32 k = 0; k < 8; k++) {
    u32 a = (rB + RK[k]) % p;
    a = a ? p - a : 0;
    u32 j0 = (u32)((ull)a * iv % p);
    if (i < P.nmed) med_j0[k * P.nmed + i] = j0;
    else large_st[k * P.nlarge + (i - P.nmed)] = j0;
  }
}

// Re-express offsets relative to a new base delta indices BEFORE the old one (the next chunk starts
// inside the previous chunk's last round): the first hit at or after the new base is (j + delta) mod p.
__global__ void rebase(const u32* primes, u32* med_j0, u32* large_st, Params P, u32 delta) {
  u32 g = blockIdx.x * blockDim.x + threadIdx.x;
  u32 nm = 8 * P.nmed;
  if (g < nm) {
    u32 p = primes[g % P.nmed];
    med_j0[g] = (med_j0[g] + delta) % p;
  } else if (g < nm + 8 * P.nlarge) {
    u32 i = g - nm;
    u32 p = primes[P.nmed + i % P.nlarge];
    large_st[i] = (large_st[i] + delta) % p;
  }
}

// advance medium offsets to the next round: j0 <- (j0 - L) mod p
__global__ void med_update(const u32* primes, u32* med_j0, Params P) {
  u32 g = blockIdx.x * blockDim.x + threadIdx.x;
  if (g >= 8 * P.nmed) return;
  u32 p = primes[g % P.nmed];
  int o = (int)med_j0[g] - (int)(L % p);
  if (o < 0) o += (int)p;
  med_j0[g] = (u32)o;
}

// Large primes: mark all hits of this round in the class bitmap (atomicOr: different primes share
// words), then keep the next hit relative to the next round. One launch covers all 8 classes; thread
// order is class-major, so the blocks in flight touch only one or two 4 MB class bitmaps at a time
// (they stay in L2). Variants that mixed classes per thread thrashed L2 and were 2-4x slower.
__global__ void large_mark(const u32* lprimes, u32* st, u32* bm, Params P) {
  u32 i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= 8 * P.nlarge) return;
  u32 k = i / P.nlarge;
  st += (size_t)k * P.nlarge;
  bm += (size_t)k * LW;
  i -= k * P.nlarge;
  u32 p = lprimes[i];
  u32 j = st[i];
  while (j < L) {
    atomicOr(&bm[j >> 5], 1u << (j & 31));
    j += p;
  }
  st[i] = j - L;
}

// First hit at or after block start x (exact as a float) of j0 + m*p, i.e. (j0 - x mod p) mod p;
// the float quotient is off by < 1 and the loops correct it (no integer division).
__device__ __forceinline__ u32 blk_off(u32 j0, u32 x, u32 p) {
  u32 q = (u32)__fdividef((float)x, (float)p);
  int r = (int)x - (int)(q * p);
  while (r < 0) r += (int)p;
  while (r >= (int)p) r -= (int)p;
  int o = (int)j0 - r;
  if (o < 0) o += (int)p;
  return (u32)o;
}

// One thread block per (class, block): start from the large-prime marks (clearing them), cross off
// small primes (balanced task list) and medium primes in shared memory, emit fin = ~marks (1 = prime).
__global__ void block_sieve(const u32* primes, const u32* med_j0, const uint4* tasks, u32* bm, u32* fin, Params P) {
  extern __shared__ u32 sh[];
  u32 tgid = blockIdx.x, lid = threadIdx.x, tgs = blockDim.x;
  u32 k = tgid / NBLK, b = tgid % NBLK;
  u32 wb = k * LW + b * BLKW;
  u32 x = b * BLK;
  const u32* j0k = med_j0 + k * P.nmed;
  // 16-byte loads/stores (2.3x faster than 4-byte ones for this kernel on GB10)
  uint4* sh4 = reinterpret_cast<uint4*>(sh);
  uint4* bm4 = reinterpret_cast<uint4*>(bm + wb);
  for (u32 w = lid; w < BLKW / 4; w += tgs) { sh4[w] = bm4[w]; bm4[w] = make_uint4(0, 0, 0, 0); }
  __syncthreads();
  for (u32 t = lid; t < P.ntasks; t += tgs) {
    uint4 tk = tasks[t];
    u32 p = primes[tk.x];
    u32 o = blk_off(j0k[tk.x], x, p) + tk.y * p;
    u32 step = p * tk.z;
    for (; o < BLK; o += step) atomicOr(&sh[o >> 5], 1u << (o & 31));
  }
  // Keep the phases apart: if warps start on medium primes while others are still in the heavily
  // contended small-prime phase, the shared-memory atomics slow down ~6x on GB10.
  __syncthreads();
  for (u32 i = P.nsmall + lid; i < P.nmed; i += tgs) {
    u32 p = primes[i];
    for (u32 o = blk_off(j0k[i], x, p); o < BLK; o += p) atomicOr(&sh[o >> 5], 1u << (o & 31));
  }
  __syncthreads();
  uint4* fin4 = reinterpret_cast<uint4*>(fin + wb);
  for (u32 w = lid; w < BLKW / 4; w += tgs) { uint4 v = sh4[w]; fin4[w] = make_uint4(~v.x, ~v.y, ~v.z, ~v.w); }
}

// sums over the primes of one thread via popcounts: for class k with word x (bit jj set <=> prime at
// u = 30*jj + r_k): cnt += |x|, su += 30*S1 + r*|x|, su2 += 900*S2 + 60*r*S1 + r^2*|x|,
// where S1 = sum jj and S2 = sum jj^2 over set bits, computed from popcounts of x & (bit-b masks).
__device__ __forceinline__ void popsums(const u32* w, u32& cnt, u32& su, u32& su2) {
  cnt = 0; su = 0; su2 = 0;
#pragma unroll
  for (u32 k = 0; k < 8; k++) {
    u32 x = w[k];
    u32 c = __popc(x);
    u32 p0 = __popc(x & 0xAAAAAAAAu), p1 = __popc(x & 0xCCCCCCCCu), p2 = __popc(x & 0xF0F0F0F0u),
        p3 = __popc(x & 0xFF00FF00u), p4 = __popc(x & 0xFFFF0000u);
    u32 s1 = p0 + 2 * p1 + 4 * p2 + 8 * p3 + 16 * p4;
    u32 s2 = p0 + 4 * p1 + 16 * p2 + 64 * p3 + 256 * p4
           + 2 * (2 * __popc(x & 0x88888888u) + 4 * __popc(x & 0xA0A0A0A0u) + 8 * __popc(x & 0xAA00AA00u)
                + 16 * __popc(x & 0xAAAA0000u) + 8 * __popc(x & 0xC0C0C0C0u) + 16 * __popc(x & 0xCC00CC00u)
                + 32 * __popc(x & 0xCCCC0000u) + 32 * __popc(x & 0xF000F000u) + 64 * __popc(x & 0xF0F00000u)
                + 128 * __popc(x & 0xFF000000u));
    u32 r = RK[k];
    cnt += c;
    su += 30 * s1 + r * c;
    su2 += 900 * s2 + 60 * r * s1 + r * r * c;
  }
}

// Slow path for hit candidates (scanD): cnt/su/su2 over the thread's primes in [lo, hi) up to and
// including position (jlim, klim) in numeric order.
__device__ void loopsums(const u32* w, ull base, ull lo, ull hi, u32 jlim, u32 klim, u32& cnt, u32& su, u32& su2) {
  cnt = 0; su = 0; su2 = 0;
  for (u32 jj = 0; jj <= jlim; jj++) {
    for (u32 k = 0; k < 8; k++) {
      if (jj == jlim && k > klim) break;
      if (((w[k] >> jj) & 1u) == 0) continue;
      u32 u = 30 * jj + RK[k];
      ull n = base + u;
      if (n < lo || n >= hi) continue;
      cnt++; su += u; su2 += u * u;
    }
  }
}

// Thread t owns index word t of every class: numbers base_t + u, base_t = Btg + 960*lid, u = 30*jj + r_k.
// Its contribution sum (Btg + v)^2 with v = 960*lid + u equals Btg^2*A + 2*Btg*B + C, where
// A = cnt, B = 960*lid*cnt + su, C = (960*lid)^2*cnt + 1920*lid*su + su2 are small exact integers.
__device__ __forceinline__ void load_words(const u32* fin, u32 t, ull base, const Params& P, u32* w) {
#pragma unroll
  for (u32 k = 0; k < 8; k++) w[k] = fin[k * LW + t];
  if (base < P.lo || base + 960 > P.hi) {          // chunk-edge thread: drop out-of-range bits
    for (u32 k = 0; k < 8; k++)
      for (u32 jj = 0; jj < 32; jj++) {
        ull n = base + 30 * jj + RK[k];
        if (n < P.lo || n >= P.hi) w[k] &= ~(1u << jj);
      }
  }
}
// Per-thread exact components: the thread's sum of p^2 equals Btg^2*A + 2*Btg*B + C.
__device__ __forceinline__ void abc(const u32* w, u32 lid, u32& A, ull& B, ull& C) {
  u32 cnt, su, su2;
  popsums(w, cnt, su, su2);
  ull v = 960ull * lid;
  A = cnt;
  B = v * cnt + su;
  C = v * v * cnt + 2 * v * su + su2;
}

// Per-block total of p^2 mod 10^18: tree-reduce A, B, C exactly; one thread applies Btg.
__global__ void scanA(const u32* fin, ull* tgsum, Params P) {
  __shared__ u32 shA[1024];
  __shared__ ull shB[1024], shC[1024];
  u32 lid = threadIdx.x, tgs = blockDim.x, t = blockIdx.x * tgs + lid;
  ull base = P.B0 + 960ull * t;
  u32 w[8];
  load_words(fin, t, base, P, w);
  u32 A; ull B, C;
  abc(w, lid, A, B, C);
  shA[lid] = A; shB[lid] = B; shC[lid] = C;
  __syncthreads();
  for (u32 s = tgs / 2; s > 0; s >>= 1) {
    if (lid < s) { shA[lid] += shA[lid + s]; shB[lid] += shB[lid + s]; shC[lid] += shC[lid + s]; }
    __syncthreads();
  }
  if (lid == 0) {
    ull bt = (P.B0 + 960ull * (t - lid)) % MOD;
    tgsum[blockIdx.x] = addmod(addmod(mulmod(mulmod(bt, bt), shA[0]), mulmod((2 * bt) % MOD, shB[0])), shC[0]);
  }
}

// single block: exclusive prefix of block sums, offset by running S; resets the candidate counter
__global__ void scanB(const ull* tgsum, ull* tgoff, ull* Scur, u32 NT, u32* ccnt) {
  __shared__ ull sh[1024];
  u32 lid = threadIdx.x, tgs = blockDim.x;
  u32 per = (NT + tgs - 1) / tgs;
  u32 s0 = lid * per, s1 = min(s0 + per, NT);
  ull loc = 0;
  for (u32 i = s0; i < s1; i++) loc = addmod(loc, tgsum[i]);
  sh[lid] = loc;
  __syncthreads();
  for (u32 d = 1; d < tgs; d <<= 1) {
    ull v = (lid >= d) ? sh[lid - d] : 0;
    __syncthreads();
    sh[lid] = addmod(sh[lid], v);
    __syncthreads();
  }
  ull S0 = Scur[0];
  ull run = addmod(S0, lid > 0 ? sh[lid - 1] : 0);
  for (u32 i = s0; i < s1; i++) { tgoff[i] = run; run = addmod(run, tgsum[i]); }
  __syncthreads();
  if (lid == tgs - 1) Scur[0] = addmod(S0, sh[tgs - 1]);
  if (lid == 0) *ccnt = 0;
}

// per-prime prefix check, branch-free walk: the low bits of every prefix sum are tested;
// candidates (rare) are queued for scanD, which recomputes the exact residue mod 10^18.
__global__ void scanC(const u32* fin, const ull* tgoff, u32* ccnt, ulonglong4* cand, Params P, u32 maxc) {
  __shared__ u32 shA[1024];
  __shared__ ull shB[1024], shC[1024];
  u32 lid = threadIdx.x, tgs = blockDim.x, t = blockIdx.x * tgs + lid;
  ull base = P.B0 + 960ull * t;
  u32 w[8];
  load_words(fin, t, base, P, w);
  u32 A; ull B, C;
  abc(w, lid, A, B, C);
  shA[lid] = A; shB[lid] = B; shC[lid] = C;
  __syncthreads();
  for (u32 d = 1; d < tgs; d <<= 1) {
    u32 va = 0; ull vb = 0, vc = 0;
    if (lid >= d) { va = shA[lid - d]; vb = shB[lid - d]; vc = shC[lid - d]; }
    __syncthreads();
    shA[lid] += va; shB[lid] += vb; shC[lid] += vc;
    __syncthreads();
  }
  u32 Ae = shA[lid] - A;           // exclusive prefix within the block
  ull Be = shB[lid] - B, Ce = shC[lid] - C;
  u32 lbt = (u32)(P.B0 + 960ull * (t - lid));
  u32 acc = (u32)tgoff[blockIdx.x] + lbt * lbt * Ae + 2 * lbt * (u32)Be + (u32)Ce;   // = S_t mod 2^32 (low 18 bits exact)
  u32 lb = (u32)base;
  u32 lb2 = lb * lb, lb1 = 2 * lb;
  u32 mask = P.mask;
  for (u32 jj = 0; jj < 32; jj++) {
    u32 u0 = 30 * jj;
#pragma unroll
    for (u32 k = 0; k < 8; k++) {
      u32 u = u0 + RK[k];
      u32 bit = (w[k] >> jj) & 1u;
      acc += bit * (lb2 + lb1 * u + u * u);
      if (bit != 0 && (acc & mask) == 0) {
        u32 idx = atomicAdd(ccnt, 1u);
        if (idx < maxc) cand[idx] = make_ulonglong4((ull)t | ((ull)(jj * 8 + k) << 32), (ull)Ae, Be, Ce);
      }
    }
  }
}

// Exact test of queued candidates: rebuild S at the thread's start, add the thread's primes up to the
// candidate, count trailing zeros. Thread 0 flags a queue overflow so the host can fail loudly.
__global__ void scanD(const u32* fin, const u32* ccnt, const ulonglong4* cand, u32* hitcnt, ulonglong2* hits,
                      Params P, u32 maxh, const ull* tgoff, u32 tgs, u32* covf, u32 maxc) {
  u32 i = blockIdx.x * blockDim.x + threadIdx.x;
  u32 nc = *ccnt;
  if (i == 0 && nc > maxc) *covf = 1;
  if (i >= nc) return;
  ulonglong4 c = cand[i];
  u32 t = (u32)(c.x & 0xFFFFFFFFull), pos = (u32)(c.x >> 32);
  u32 jj = pos >> 3, k = pos & 7;
  ull bt = (P.B0 + 960ull * (t - t % tgs)) % MOD;
  ull St = addmod(tgoff[t / tgs], addmod(addmod(mulmod(mulmod(bt, bt), c.y), mulmod((2 * bt) % MOD, c.z)), c.w % MOD));
  ull base = P.B0 + 960ull * t;
  u32 w[8];
  for (u32 q = 0; q < 8; q++) w[q] = fin[q * LW + t];
  u32 cnt, su, su2;
  loopsums(w, base, P.lo, P.hi, jj, k, cnt, su, su2);
  ull bm = base % MOD;
  ull R = addmod(St, addmod(addmod(mulmod(mulmod(bm, bm), cnt), mulmod((2 * bm) % MOD, su)), su2));
  u32 v = tzdec(R);
  if (v >= P.rmin) {
    u32 idx = atomicAdd(hitcnt, 1u);
    if (idx < maxh) hits[idx] = make_ulonglong2(base + 30 * jj + RK[k], (ull)v);
  }
}

// a^{-1} mod m (extended Euclid); a and m coprime.
static u32 inv_mod(u32 a, u32 m) {
  long long t = 0, nt = 1, r = m, nr = a % m;
  while (nr) { long long q = r / nr; std::swap(t, nt); nt -= q * t; std::swap(r, nr); nr -= q * r; }
  if (t < 0) t += m;
  return (u32)t;
}

static u32 pow2floor(u32 x) { u32 r = 1; while (r * 2 <= x) r *= 2; return r; }

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage: state stop chunk block threads rmin\n"); return 1; }
  const char* sf = argv[1];
  ull stop = strtoull(argv[2], 0, 10);
  ull chunk = strtoull(argv[3], 0, 10);
  ull block = strtoull(argv[4], 0, 10);
  int rmin = atoi(argv[6]);
  const char* cpath = getenv("CSUMS");
  if (chunk == 0 || block == 0 || rmin < 0) { fprintf(stderr, "chunk and block must be > 0, record_min >= 0\n"); return 1; }
  // Small primes (< 1024) use the medium-prime offsets, so the cutoff must not be lower.
  u32 PL = std::max<u32>(1024, getenv("GPU_PL") ? (u32)atol(getenv("GPU_PL")) : (1u << 21));
  bool bench = getenv("GPU_BENCH") != nullptr;
  bool prof = getenv("GPU_PROFILE") != nullptr;

  // State file: missing = start at 0; present but unreadable = error (never silently restart).
  ull pos = 0, S = 0;
  if (FILE* f = fopen(sf, "r")) {
    if (fscanf(f, "%llu %llu", &pos, &S) != 2) { fprintf(stderr, "cannot parse state file %s\n", sf); return 1; }
    fclose(f);
  }
  fprintf(stderr, "start pos=%llu S=%llu\n", pos, S);
  if (cpath) fprintf(stderr, "loaded 0 cached chunk sums (gpu single pass)\n");

  // sieving primes 7 .. sqrt(stop + 30L) (rounds may overrun the chunk end; those numbers are masked)
  ull sq = (ull)sqrtl((long double)(stop + 30ull * L)) + 2;
  if (pos <= sq || pos < 1000000000ULL) {   // no sieving prime may lie inside the scanned range
    fprintf(stderr, "start (%llu) must exceed sqrt(stop) (%llu) and 1e9\n", pos, sq); return 1;
  }
  if (sq >= 0xFFFFFFFFull - L) { fprintf(stderr, "stop too large for 32-bit sieving primes\n"); return 1; }
  std::vector<uint32_t> pr;
  primesieve::generate_primes(7, sq, &pr);
  u32 n = (u32)pr.size();
  u32 nsmall = (u32)(std::lower_bound(pr.begin(), pr.end(), 1024u) - pr.begin());
  u32 nmed = (u32)(std::upper_bound(pr.begin(), pr.end(), PL) - pr.begin());
  u32 nlarge = n - nmed;
  std::vector<u32> inv(n);
  for (u32 i = 0; i < n; i++) inv[i] = inv_mod(30 % pr[i], pr[i]);

  cudaFuncAttributes fa;
  CK(cudaFuncSetAttribute(block_sieve, cudaFuncAttributeMaxDynamicSharedMemorySize, BLKW * 4));
  CK(cudaFuncGetAttributes(&fa, block_sieve));
  u32 tgBlock = std::min<u32>(1024, pow2floor(fa.maxThreadsPerBlock));
  CK(cudaFuncGetAttributes(&fa, scanA)); u32 tA = fa.maxThreadsPerBlock;
  CK(cudaFuncGetAttributes(&fa, scanC)); u32 tC = fa.maxThreadsPerBlock;
  u32 tgScan = std::min<u32>(1024, pow2floor(std::min(tA, tC)));
  CK(cudaFuncGetAttributes(&fa, scanB));
  u32 tgB = std::min<u32>(1024, pow2floor(fa.maxThreadsPerBlock));
  u32 NT = LW / tgScan;

  // small-prime tasks: split each small prime's hits across several threads
  double tot = 0;
  for (u32 i = 0; i < nsmall; i++) tot += (double)BLK / pr[i];
  double per = tot / tgBlock;
  std::vector<u32> tasks;  // uint4 (idx, phase, stride, 0)
  for (u32 i = 0; i < nsmall; i++) {
    u32 m = std::max<u32>(1, (u32)llround((double)BLK / pr[i] / per));
    for (u32 ph = 0; ph < m; ph++) { tasks.push_back(i); tasks.push_back(ph); tasks.push_back(m); tasks.push_back(0); }
  }
  u32 ntasks = (u32)tasks.size() / 4;
  cudaDeviceProp prop;
  CK(cudaGetDeviceProperties(&prop, 0));
  fprintf(stderr, "sieving primes to %llu: small %u medium %u large %u tasks %u\n", sq, nsmall, nmed - nsmall, nlarge, ntasks);
  fprintf(stderr, "%s: block=%u (BLK=2^%d) scan=%u scanB=%u PL=%u\n", prop.name, tgBlock, LOGBLK, tgScan, tgB, PL);

  u32 *dPrimes, *dInv, *dMedJ0, *dLarge, *dBm, *dFin, *dCcnt, *dHitcnt, *dCovf;
  uint4* dTasks;
  ull *dTgsum, *dTgoff, *dScur, *dRes = nullptr;
  ulonglong4* dCand;
  ulonglong2* dHits;
  CK(cudaMalloc(&dPrimes, std::max<size_t>(4, n * 4ull)));
  CK(cudaMalloc(&dInv, std::max<size_t>(4, n * 4ull)));
  CK(cudaMalloc(&dTasks, tasks.size() * 4));
  CK(cudaMalloc(&dMedJ0, std::max<size_t>(4, 8ull * nmed * 4)));
  CK(cudaMalloc(&dLarge, std::max<size_t>(4, 8ull * nlarge * 4)));
  CK(cudaMalloc(&dBm, 8ull * LW * 4));
  CK(cudaMalloc(&dFin, 8ull * LW * 4));
  CK(cudaMalloc(&dTgsum, (size_t)NT * 8));
  CK(cudaMalloc(&dTgoff, (size_t)NT * 8));
  CK(cudaMalloc(&dScur, 8));
  CK(cudaMalloc(&dCcnt, 4));
  CK(cudaMalloc(&dHitcnt, 4));
  CK(cudaMalloc(&dCovf, 4));
  CK(cudaMalloc(&dCand, (size_t)MAXC * sizeof(ulonglong4)));
  CK(cudaMalloc(&dHits, (size_t)MAXH * sizeof(ulonglong2)));
  CK(cudaMemcpy(dPrimes, pr.data(), n * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dInv, inv.data(), n * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dTasks, tasks.data(), tasks.size() * 4, cudaMemcpyHostToDevice));
  CK(cudaMemset(dBm, 0, 8ull * LW * 4));
  CK(cudaMemcpy(dScur, &S, 8, cudaMemcpyHostToDevice));
  u32 mask = rmin > 0 ? ((1u << std::min(rmin, 18)) - 1) : 0u;

  std::map<std::string, double> ptime;
  auto mark = [&](const char* cat, std::chrono::steady_clock::time_point& t) {
    if (!prof) return;
    CK(cudaDeviceSynchronize());
    auto now = std::chrono::steady_clock::now();
    ptime[cat] += std::chrono::duration<double>(now - t).count();
    t = now;
  };
  ull Eprev = 0;   // end of the previous chunk's rounds (sieve state is relative to it)

  while (pos < stop) {
    auto t0 = std::chrono::steady_clock::now();
    ull bstart = pos;
    ull bend = std::min(stop, pos + block);
    size_t nc = (bend - pos + chunk - 1) / chunk;
    if (dRes) CK(cudaFree(dRes));
    CK(cudaMalloc(&dRes, nc * 8));
    CK(cudaMemset(dHitcnt, 0, 4));
    CK(cudaMemset(dCovf, 0, 4));
    for (size_t c = 0; c < nc; c++) {
      ull clo = pos + c * chunk, chi = std::min(bend, clo + chunk);
      ull B0 = clo - clo % 30;
      u32 rounds = (u32)((chi - B0 + 30ull * L - 1) / (30ull * L));
      Params P{B0, clo, chi, ntasks, nsmall, nmed, nlarge, mask, (u32)rmin, 0, 0};
      auto tp = std::chrono::steady_clock::now();
      if (Eprev == 0 || B0 > Eprev || Eprev - B0 >= 30ull * L) {
        init_offsets<<<(n + 255) / 256, 256>>>(dPrimes, dInv, dMedJ0, dLarge, P);
      } else {
        u32 delta = (u32)((Eprev - B0) / 30);
        u32 tot8 = 8 * (nmed + nlarge);
        rebase<<<(tot8 + 255) / 256, 256>>>(dPrimes, dMedJ0, dLarge, P, delta);
      }
      Eprev = B0 + (ull)rounds * 30ull * L;
      mark("init", tp);
      for (u32 r = 0; r < rounds; r++) {
        P.B0 = B0 + (ull)r * 30ull * L;
        if (nlarge) {
          large_mark<<<(u32)((8ull * nlarge + 255) / 256), 256>>>(dPrimes + nmed, dLarge, dBm, P);
          mark("large", tp);
        }
        block_sieve<<<8 * NBLK, tgBlock, BLKW * 4>>>(dPrimes, dMedJ0, dTasks, dBm, dFin, P);
        mark("block", tp);
        scanA<<<NT, tgScan>>>(dFin, dTgsum, P);
        mark("scanA", tp);
        scanB<<<1, tgB>>>(dTgsum, dTgoff, dScur, NT, dCcnt);
        mark("scanB", tp);
        if (rmin > 0) {
          scanC<<<NT, tgScan>>>(dFin, dTgoff, dCcnt, dCand, P, MAXC);
          mark("scanC", tp);
          scanD<<<MAXC / 256, 256>>>(dFin, dCcnt, dCand, dHitcnt, dHits, P, MAXH, dTgoff, tgScan, dCovf, MAXC);
          mark("scanD", tp);
        }
        med_update<<<(8 * nmed + 255) / 256, 256>>>(dPrimes, dMedJ0, P);
        mark("med", tp);
      }
      CK(cudaMemcpyAsync(dRes + c, dScur, 8, cudaMemcpyDeviceToDevice));
      CK(cudaGetLastError());
    }
    CK(cudaDeviceSynchronize());
    u32 covf = 0;
    CK(cudaMemcpy(&covf, dCovf, 4, cudaMemcpyDeviceToHost));
    if (covf) { fprintf(stderr, "candidate queue overflow (more than %u filter passes in a round): use a larger record_min\n", MAXC); return 3; }
    std::vector<ull> res(nc);
    CK(cudaMemcpy(res.data(), dRes, nc * 8, cudaMemcpyDeviceToHost));
    if (rmin == 0 && cpath) {
      FILE* f = fopen(cpath, "a");
      if (!f) { perror(cpath); return 4; }
      ull prev = S;
      for (size_t c = 0; c < nc; c++) {
        ull clo = pos + c * chunk, chi = std::min(bend, clo + chunk);
        fprintf(f, "%llu %llu %llu\n", clo, chi, (res[c] + M18 - prev) % M18);
        prev = res[c];
      }
      fclose(f);
    }
    if (rmin > 0) {
      u32 nh;
      CK(cudaMemcpy(&nh, dHitcnt, 4, cudaMemcpyDeviceToHost));
      if (nh > MAXH) { fprintf(stderr, "hit buffer overflow (%u)\n", nh); return 3; }
      std::vector<ulonglong2> h(nh);
      if (nh) CK(cudaMemcpy(h.data(), dHits, nh * sizeof(ulonglong2), cudaMemcpyDeviceToHost));
      std::vector<std::pair<ull, ull>> hv;
      for (u32 i = 0; i < nh; i++) hv.push_back({h[i].x, h[i].y});
      std::sort(hv.begin(), hv.end());
      for (auto& x : hv) printf("HIT p=%llu v=%llu\n", x.first, x.second);
      fflush(stdout);
    }
    pos = bend;
    S = res[nc - 1];
    if (rmin == 0) { printf("RANGE_END %llu D_TOTAL %llu\n", pos, S); fflush(stdout); }
    char tmp[1024];
    snprintf(tmp, sizeof tmp, "%s.tmp", sf);
    FILE* f = fopen(tmp, "w");
    if (!f) { perror(tmp); return 4; }
    fprintf(f, "%llu %llu\n", pos, S);
    fclose(f);
    if (rename(tmp, sf) != 0) { perror(sf); return 4; }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    fprintf(stderr, "block done pos=%llu S=%llu %.1fs\n", pos, S, secs);
    if (prof) {
      double tt = 0;
      for (auto& kv : ptime) tt += kv.second;
      for (auto& kv : ptime) fprintf(stderr, "  %-6s %8.3f s  %5.1f%%\n", kv.first.c_str(), kv.second, 100 * kv.second / tt);
      ptime.clear();
    }
    if (bench) fprintf(stderr, "  %.3e numbers/s\n", (double)(bend - bstart) / secs);
  }
  return 0;
}
