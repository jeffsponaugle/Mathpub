// A348791 search on the GPU (written for the NVIDIA GB10 / DGX Spark).
//
// a(n) = smallest prime that is the sum of a prime number of consecutive primes
// in exactly n ways.  Counting is the same as in a348791b.c: windows of k
// consecutive odd primes with k an odd prime.  (The only odd sum with k = 2 is
// 5 = 2+3; like the CPU code, that representation is not counted here.)
//
// Values are processed in segments [L, L+S), S <= 2^33, and each segment in bands
// of W values whose byte counters (one per odd value) stay in L2.
//
//   small k (3 <= k < K1): for each k the GPU sieves the primes of an x-interval
//       around [L/k, (L+S)/k] and writes their prefix sums pre[] mod 2^32, so a
//       window sum is pre[j+k] - pre[j] mod 2^32.  That is enough inside a band
//       (W < 2^32 values); the exact sums the band boundaries need are rebuilt
//       from an estimate (see exactSum).  Per (k, band) tail ranges come from
//       binary search.
//   large k (K1 <= k <= kmax): a table of all odd primes up to about (N+S)/K1,
//       built once with primesieve on the CPU, one byte per prime (half the gap
//       to the next) plus a checkpoint every 64 primes.  Each large k keeps a
//       sliding window across the segments of a block; a segment's large-k window
//       sums are generated in one pass and radix-sorted by band.
//
// Every counter >= T is tested for primality on the GPU; primes are reported.
//
// usage: a348791_gpu N0 N [T=5] [logS=33] [K1=10000] [logW=23] [part=0] [nparts=1] [blk=64]
// Segments go in blocks of blk; with nparts > 1 only the blocks with index = part
// (mod nparts) are done, so several GPUs can share a range and all move up
// through it together.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

#include <cub/cub.cuh>
#include <cuda/std/functional>
#include <primesieve.hpp>

typedef unsigned long long u64;
typedef unsigned int u32;

#define CK(x)                                                                              \
  do {                                                                                     \
    cudaError_t e_ = (x);                                                                  \
    if (e_ != cudaSuccess) {                                                               \
      fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); \
      exit(1);                                                                             \
    }                                                                                      \
  } while (0)

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

#define MED_WORDS 8192u     // words per sieve chunk (2^19 numbers, 32 KB shared)
#define MED_THREADS 512
#define L2_WORDS (1u << 20) // words per large-prime chunk (2^26 numbers, 4 MB)
#define MED_SPLIT 1024u     // medium primes below this are marked a warp at a time
#define LARGE_P (1u << 18)  // primes from here on are marked straight into global memory
#define RUN 16              // windows per lane in the window kernels
#define MAXC 64

// Bitmaps: bit j of word w of a chunk starting at (even) xs is the odd number
// xs + 64w + 2j + 1.
struct Chunk {
  u64 xs, wo;  // first number, first word
  u32 nw, pad; // number of words
};

// Small-k interval: sieve chunks [c0, c1); primes pidx .. pidx+n-1 of the segment.
struct SInfo {
  u64 k, c0, c1, pidx, n;
  u64 A;       // first number of the interval (every prime in it is below A + 2^32)
  u64 atZero;  // interval starts at 0, so no window starts before it
};

// ---------------------------------------------------------------------------
// Sieve

// Presieve patterns for primes 3..47 in four groups; bit u is 0 iff some prime
// of the group divides 2u+1.  Stored with 64 spare bits so a 32-bit read never wraps.
__constant__ u32 c_patPeriod[4];
__constant__ u32 c_patOff[4];
// Wheel mod 30 for the cofactor q of a multiple p*q: c_wnext[r] moves q = r (mod 30)
// up to the next residue prime to 30, c_widx[r] is that residue's index, and
// c_whalf[i] is half the gap from residue i to the next.
__constant__ u32 c_wnext[30];
__constant__ u32 c_widx[30];
__constant__ u32 c_whalf[8];
__constant__ u32 c_wres[8];

__device__ __forceinline__ u32 patWord(const u32* __restrict__ pw, u32 o) {
  u32 q = o >> 5, s = o & 31;
  u32 lo = pw[q];
  return s ? (lo >> s) | (pw[q + 1] << (32 - s)) : lo;
}

// Sum of the bit positions set in v.
__device__ __forceinline__ u32 bitPosSum(u32 v) {
  return __popc(v & 0xAAAAAAAAu) + 2 * __popc(v & 0xCCCCCCCCu) + 4 * __popc(v & 0xF0F0F0F0u) +
         8 * __popc(v & 0xFF00FF00u) + 16 * __popc(v & 0xFFFF0000u);
}

// Bit index (relative to xs) of the first multiple p*q above xs with q >= p and
// q prime to 30; w = wheel index of q.
__device__ __forceinline__ u64 wheelStart(u64 p, u64 xs, u32& w) {
  u64 q = (xs + p) / p;  // ceil((xs+1)/p)
  if (q < p) q = p;
  u32 r = (u32)(q % 30);
  q += c_wnext[r];
  w = c_widx[r];
  return (p * q - xs - 1) >> 1;
}

// Composite marks from primes >= LARGE_P.  grid.y = chunk, so chunks run in order
// and each chunk's bitmap stays in L2 while it is marked.
__global__ void sieveLarge(const Chunk* __restrict__ ch, const u32* __restrict__ base, u32 i0, u32 i1,
                           u32* __restrict__ comp) {
  u32 i = i0 + blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= i1) return;
  Chunk c = ch[blockIdx.y];
  u64 p = base[i], xs = c.xs;
  if (p * p >= xs + 64ull * c.nw) return;
  u32 w;
  u64 nbits = 32ull * c.nw;
  for (u64 j = wheelStart(p, xs, w); j < nbits; j += p * c_whalf[w], w = (w + 1) & 7)
    atomicOr(&comp[c.wo + (j >> 5)], 1u << (j & 31));
}

// Primes below LARGE_P in shared memory, combined with the large-prime marks.
// Writes the final bitmap and the chunk's prime count and prime sum.
__global__ void __launch_bounds__(MED_THREADS) sieveMedium(const Chunk* __restrict__ ch, const u32* __restrict__ comp,
                                                           u32* __restrict__ bm, u64* __restrict__ chCnt,
                                                           u64* __restrict__ chSum, const u32* __restrict__ base,
                                                           u32 iMed0, u32 iSplit, u32 iMed1,
                                                           const u32* __restrict__ patw) {
  __shared__ u32 sm[MED_WORDS];
  __shared__ u32 sb[4];
  typedef cub::BlockReduce<u64, MED_THREADS> BR;
  __shared__ typename BR::TempStorage red;
  Chunk c = ch[blockIdx.x];
  u64 xs = c.xs, xe = xs + 64ull * c.nw;
  u32 nw = c.nw, nbits = 32u * nw;
  if (threadIdx.x < 4) sb[threadIdx.x] = (u32)((xs >> 1) % c_patPeriod[threadIdx.x]);
  __syncthreads();
  for (u32 w = threadIdx.x; w < nw; w += blockDim.x) {
    u32 v = ~comp[c.wo + w];
#pragma unroll
    for (int g = 0; g < 4; g++) v &= patWord(patw + c_patOff[g], (sb[g] + 32u * w) % c_patPeriod[g]);
    sm[w] = v;
  }
  __syncthreads();
  if (xs == 0 && threadIdx.x == 0) {
    sm[0] &= ~1u;  // 1 is not prime; the pattern primes themselves are
    const u32 sp[14] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
    for (int i = 0; i < 14; i++) {
      u32 u = (sp[i] - 1) / 2;
      if (u < nbits) sm[u >> 5] |= 1u << (u & 31);
    }
  }
  __syncthreads();
  u32 lane = threadIdx.x & 31, warp = threadIdx.x >> 5, nwarps = blockDim.x >> 5;
  // Small medium primes, a warp each: lane l takes the blocks of 30 cofactors
  // l, l+32, ... from the block holding the first cofactor q0, and in each block
  // the 8 cofactors prime to 30.
  for (u32 i = iMed0 + warp; i < iSplit; i += nwarps) {
    u64 p = base[i];
    if (p * p >= xe) break;
    u64 q0 = (xs + p) / p;  // ceil((xs+1)/p)
    if (q0 < p) q0 = p;
    u64 qb = q0 - q0 % 30;
    for (u64 Q = qb + 30ull * lane;; Q += 30ull * 32) {
      u64 jb = (p * Q - xs - 1) >> 1;  // bit of p*Q (may be "negative" before the start)
      if (p * Q > xs + 1 && jb >= nbits) break;
      bool done = false;
#pragma unroll
      for (int r = 0; r < 8; r++) {
        u64 q = Q + c_wres[r];
        if (q < q0) continue;
        u64 j = (p * q - xs - 1) >> 1;
        if (j >= nbits) {
          done = true;
          break;
        }
        atomicAnd(&sm[j >> 5], ~(1u << (j & 31)));
      }
      if (done) break;
    }
  }
  for (u32 i = iSplit + threadIdx.x; i < iMed1; i += blockDim.x) {
    u64 p = base[i];
    if (p * p >= xe) break;
    u32 w, p32 = (u32)p;
    for (u64 j = wheelStart(p, xs, w); j < nbits; j += p32 * c_whalf[w], w = (w + 1) & 7)
      atomicAnd(&sm[j >> 5], ~(1u << (j & 31)));
  }
  __syncthreads();
  u64 cnt = 0, sum = 0;
  for (u32 w = threadIdx.x; w < nw; w += blockDim.x) {
    u32 v = sm[w], n = __popc(v);
    bm[c.wo + w] = v;
    cnt += n;
    sum += n * (xs + 64ull * w + 1) + 2ull * bitPosSum(v);
  }
  cnt = BR(red).Sum(cnt);
  __syncthreads();
  sum = BR(red).Sum(sum);
  if (threadIdx.x == 0) {
    chCnt[blockIdx.x] = cnt;
    chSum[blockIdx.x] = sum;
  }
}

// pre[g+1] = sum of the segment's primes 0..g (mod 2^32), from the chunk bitmaps
// and the exclusive prefix sums of the chunk counts and chunk sums.  Each warp
// takes a run of words, 32 at a time (one per lane), so the writes coalesce.
__global__ void __launch_bounds__(256) writePre(const Chunk* __restrict__ ch, const u32* __restrict__ bm,
                                                const u64* __restrict__ chPos, const u64* __restrict__ chPre,
                                                u32* __restrict__ pre) {
  __shared__ u64 wc[8], ws[8];
  Chunk c = ch[blockIdx.x];
  u32 lane = threadIdx.x & 31, warp = threadIdx.x >> 5;
  u32 w0 = warp * (MED_WORDS / 8), w1 = min(w0 + MED_WORDS / 8, c.nw);
  u64 cnt = 0, sum = 0;
  for (u32 w = w0 + lane; w < w1; w += 32) {
    u32 v = bm[c.wo + w], n = __popc(v);
    cnt += n;
    sum += n * (c.xs + 64ull * w + 1) + 2ull * bitPosSum(v);
  }
  for (int d = 16; d; d >>= 1) {
    cnt += __shfl_xor_sync(~0u, cnt, d);
    sum += __shfl_xor_sync(~0u, sum, d);
  }
  if (!lane) {
    wc[warp] = cnt;
    ws[warp] = sum;
  }
  __syncthreads();
  u64 g = chPos[blockIdx.x], run = chPre[blockIdx.x];
  for (u32 i = 0; i < warp; i++) {
    g += wc[i];
    run += ws[i];
  }
  for (u32 wb = w0; wb < w1; wb += 32) {
    u32 w = wb + lane, v = w < w1 ? bm[c.wo + w] : 0, n = __popc(v), in = n;
    u64 y0 = c.xs + 64ull * w + 1, sm = n * y0 + 2ull * bitPosSum(v), is = sm;
    for (int d = 1; d < 32; d <<= 1) {
      u32 tn = __shfl_up_sync(~0u, in, d);
      u64 ts = __shfl_up_sync(~0u, is, d);
      if (lane >= d) {
        in += tn;
        is += ts;
      }
    }
    u64 myg = g + in - n, myrun = run + is - sm;
    while (v) {
      u32 b = __ffs(v) - 1;
      v &= v - 1;
      myrun += y0 + 2 * b;
      pre[++myg] = (u32)myrun;
    }
    g += __shfl_sync(~0u, in, 31);
    run += __shfl_sync(~0u, is, 31);
  }
}

__global__ void intervalInfo(SInfo* si, int nS, const u64* __restrict__ chPos) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nS) return;
  si[i].pidx = chPos[si[i].c0];
  si[i].n = chPos[si[i].c1] - si[i].pidx;
}

// ---------------------------------------------------------------------------
// Windows

// Exact sum of the window of k primes from tail j, given prefix sums mod 2^32.
// The end primes are exact (every prime of the interval is below A + 2^32), and
// k times their mean is within far less than 2^31 of the sum, which fixes the
// sum's high bits.
__device__ __forceinline__ u64 exactSum(const u32* __restrict__ P, u64 j, u64 k, u64 A) {
  u64 p0 = A + (u32)(P[j + 1] - P[j] - (u32)A);
  u64 p1 = A + (u32)(P[j + k] - P[j + k - 1] - (u32)A);
  u64 e = k * ((p0 + p1) >> 1);
  return e + (long long)(int)(P[j + k] - P[j] - (u32)e);
}

// Band boundaries for small k: tb[ki*(nb+1)+b] = first tail whose window sum is
// >= L + min(b*W, S).  Also checks the intervals were wide enough.
__global__ void bandBounds(const SInfo* __restrict__ si, int nS, const u32* __restrict__ pre, u64 L, u64 S,
                           u64 W, int nb, u32* __restrict__ tb, int* err) {
  u64 t = blockIdx.x * (u64)blockDim.x + threadIdx.x;
  if (t >= (u64)nS * (nb + 1)) return;
  int ki = (int)(t / (nb + 1)), b = (int)(t % (nb + 1));
  SInfo s = si[ki];
  u64 k = s.k;
  if (s.n < k) {
    atomicExch(err, 1);
    return;
  }
  const u32* P = pre + s.pidx;
  u64 target = L + ((u64)b * W < S ? (u64)b * W : S);
  u64 lo = 0, hi = s.n - k + 1;
  while (lo < hi) {
    u64 mid = (lo + hi) >> 1;
    if (exactSum(P, mid, k, s.A) >= target) hi = mid;
    else lo = mid + 1;
  }
  tb[t] = (u32)lo;
  if (b == 0 && !s.atZero && exactSum(P, 0, k, s.A) >= L) atomicExch(err, 2);  // windows may start earlier
  if (b == nb && exactSum(P, s.n - k, k, s.A) < L + S) atomicExch(err, 3);     // windows may end later
}

__global__ void bandCounts(const u32* __restrict__ tb, int nS, int nb, u32* __restrict__ ec) {
  u64 e = blockIdx.x * (u64)blockDim.x + threadIdx.x;
  if (e >= (u64)nS * nb) return;
  u64 b = e / nS, ki = e % nS;
  const u32* t = tb + ki * (nb + 1) + b;
  ec[e] = t[1] - t[0];
}

// Static table for large k: the odd primes q_0 = 3, q_1 = 5, ... up to X1 as
// g[i] = (q_{i+1} - q_i)/2 in one byte (0 = look in the exception list, for gaps
// above 510), with a checkpoint every 64 primes: cpv[c] = q_{64c} and
// cps[c] = q_0 + ... + q_{64c-1} (mod 2^64; window sums are differences, so the
// wrap is harmless).
struct GapTab {
  const unsigned char* g;
  const u64 *cpv, *cps, *excI, *excV;
  u64 nexc, P1;
};

// Gap after q_i when its byte is 0.
__device__ u64 texc(const GapTab& T, u64 i) {
  u64 lo = 0, hi = T.nexc;
  while (lo < hi) {
    u64 mid = (lo + hi) >> 1;
    if (T.excI[mid] < i) lo = mid + 1;
    else hi = mid;
  }
  return T.excV[lo];
}

__device__ __forceinline__ u64 tgap(const GapTab& T, u64 i) {
  u32 b = T.g[i];
  if (b) return 2ull * b;
  u64 lo = 0, hi = T.nexc;
  while (lo < hi) {
    u64 mid = (lo + hi) >> 1;
    if (T.excI[mid] < i) lo = mid + 1;
    else hi = mid;
  }
  return T.excV[lo];
}

// q_0 + ... + q_{i-1} (mod 2^64); pv = q_i.
__device__ u64 tprefix(const GapTab& T, u64 i, u64& pv) {
  u64 c = i >> 6, v = T.cpv[c], s = T.cps[c];
  for (u64 j = c << 6; j < i; j++) {
    s += v;
    v += tgap(T, j);
  }
  pv = v;
  return s;
}

__device__ __forceinline__ u64 twindow(const GapTab& T, u64 t, u64 k) {
  u64 a, b;
  return tprefix(T, t + k, a) - tprefix(T, t, b);
}

// Where each large k stands: the tail t of its next window and that window's
// sum s (s = ~0 when the table has no more windows).
struct LCur {
  u64 t, s;
};

#define LCH 512  // large-k windows per thread

// Put each large-k cursor on the first window with sum >= L0.  If m primes of
// the table are <= L0/k, that window's tail is in [m-k+1, m], and m is within
// the 64 primes after the last checkpoint <= L0/k.
__global__ void largeInit(const u64* __restrict__ kk, int nL, GapTab T, u64 L0, LCur* __restrict__ cur, int* err) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nL) return;
  u64 k = kk[i];
  if (k + 1 >= T.P1) {
    atomicExch(err, 5);
    return;
  }
  u64 x = L0 / k, lo = 0, hi = (T.P1 - 1) >> 6;
  while (lo < hi) {
    u64 mid = (lo + hi + 1) >> 1;
    if (T.cpv[mid] <= x) lo = mid;
    else hi = mid - 1;
  }
  u64 top = T.P1 - k, b = min(64 * lo + 64, top), a = 64 * lo + 2 > k ? 64 * lo + 2 - k : 0;
  if (a > b) a = b;
  if (a > 0 && twindow(T, a, k) >= L0) {  // a window before the bracket may already reach L0
    atomicExch(err, 7);
    return;
  }
  if (twindow(T, b, k) < L0) {
    if (b < top) atomicExch(err, 7);
    cur[i].s = ~0ull;  // the table ends first
    return;
  }
  while (a < b) {
    u64 mid = (a + b) >> 1;
    if (twindow(T, mid, k) >= L0) b = mid;
    else a = mid + 1;
  }
  cur[i] = LCur{a, twindow(T, a, k)};
}

// Reads the gap bytes of a table stream that moves forward one prime at a time,
// 16 bytes per load.
struct GapStream {
  u64 base = ~0ull;
  uint4 buf;
  __device__ __forceinline__ u64 gap(const GapTab& T, u64 i) {
    u64 b = i & ~15ull;
    if (b != base) {
      buf = __ldg((const uint4*)(T.g + b));
      base = b;
    }
    u32 w = (i & 8) ? ((i & 4) ? buf.w : buf.z) : ((i & 4) ? buf.y : buf.x);
    u32 g = (w >> ((i & 3) * 8)) & 255;
    return g ? 2ull * g : texc(T, i);
  }
};

// Threads for each large k this segment: its windows below Lend number about
// (Lend - s)/(k * mean gap); the gap is taken a little low so this errs high.
__global__ void largePlan(const u64* __restrict__ kk, int nL, const LCur* __restrict__ cur, u64 L, u64 Lend,
                          u64* __restrict__ nch) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nL) return;
  u64 k = kk[i], s = cur[i].s;
  if (s >= Lend) {
    nch[i] = 0;
    return;
  }
  double g = log((double)L / k) - 1.5;
  if (g < 2) g = 2;
  nch[i] = (u64)((double)(Lend - s) / (k * g)) / LCH + 2;
}

// Thread g is chunk c of large k number i (chOff[i] <= g < chOff[i+1]): the
// windows with tails cur[i].t + c*LCH .. + LCH-1 and sums below Lend; the last
// chunk of k carries on until the sums reach Lend.  Pass 0 counts them into
// cntC[g]; pass 1 writes their keys (s-L)/2 from offC[g] on.
__global__ void largeChunks(const u64* __restrict__ kk, const LCur* __restrict__ cur, const u64* __restrict__ chOff,
                            int nL, u64 nCh, GapTab T, u64 L, u64 Lend, u64* __restrict__ cntC,
                            const u64* __restrict__ offC, u32* __restrict__ keys, int pass, int* err) {
  u64 g = blockIdx.x * (u64)blockDim.x + threadIdx.x;
  if (g >= nCh) return;
  int lo = 0, hi = nL - 1;  // last i with chOff[i] <= g
  while (lo < hi) {
    int mid = (lo + hi + 1) >> 1;
    if (chOff[mid] <= g) lo = mid;
    else hi = mid - 1;
  }
  u64 k = kk[lo], t = cur[lo].t + (g - chOff[lo]) * LCH, n = 0, o = pass ? offC[g] : 0;
  bool last = g + 1 == chOff[lo + 1];
  if (t + k <= T.P1) {
    u64 h = t + k - 1, pt, ph;
    u64 s0 = tprefix(T, t, pt), s = tprefix(T, h, ph) + ph - s0;
    GapStream hs, ts;
    while (s < Lend && (last || n < LCH)) {
      if (pass) keys[o + n] = (u32)((s - L) >> 1);
      n++;
      if (h + 1 >= T.P1) {  // the next window may still be below Lend
        atomicExch(err, 6);
        break;
      }
      u64 nh = ph + hs.gap(T, h);
      s += nh - pt;
      pt += ts.gap(T, t);
      t++;
      h++;
      ph = nh;
    }
  } else if (last) {
    atomicExch(err, 6);
  }
  if (!pass) cntC[g] = n;
}

// Move each large k past this segment's windows.
__global__ void largeAdvance(const u64* __restrict__ kk, int nL, LCur* __restrict__ cur, const u64* __restrict__ chOff,
                             const u64* __restrict__ offC, GapTab T) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nL || chOff[i + 1] == chOff[i]) return;
  u64 k = kk[i], t = cur[i].t + (offC[chOff[i + 1]] - offC[chOff[i]]);
  cur[i] = t + k <= T.P1 ? LCur{t, twindow(T, t, k)} : LCur{t, ~0ull};
}

// kOff[b] = first sorted key in band b.
__global__ void keyBounds(const u32* __restrict__ keys, u64 n, int nb, int sh, u64* __restrict__ kOff) {
  int b = blockIdx.x * blockDim.x + threadIdx.x;
  if (b > nb) return;
  if (b == nb) {
    kOff[b] = n;
    return;
  }
  u32 target = (u32)b << sh;
  u64 lo = 0, hi = n;
  while (lo < hi) {
    u64 mid = (lo + hi) >> 1;
    if (keys[mid] >= target) hi = mid;
    else lo = mid + 1;
  }
  kOff[b] = lo;
}

// Small-k entries are band-major: entry b*nS + ki holds the windows of small k
// number ki whose sums lie in band b, numbered consecutively by offs[].
struct BandCtx {
  const u32* tb;
  const SInfo* si;
  const u32* pre;
  const u64* offs;
  const u32* keys;  // sorted large-k keys
  int nS, nb, sh;
};

// Collects (v << 8 | count) for every odd v in [L, L+32*n4) with count >= T and
// clears the counters; thread t of nt takes uint4 words t, t+nt, ...
__device__ __forceinline__ void scanCountsPart(uint4* __restrict__ cnt, u64 n4, u64 L, u32 T, u64* __restrict__ cand,
                                               u32* __restrict__ ncand, u32 cap, u64 t, u64 nt) {
  for (u64 q = t; q < n4; q += nt) {
    uint4 x = cnt[q];
    if (!(x.x | x.y | x.z | x.w)) continue;
    cnt[q] = make_uint4(0, 0, 0, 0);
    u32 a[4] = {x.x, x.y, x.z, x.w};
    for (int h = 0; h < 4; h++) {
      if (!a[h]) continue;
      for (int b = 0; b < 4; b++) {
        u32 c = (a[h] >> (8 * b)) & 255;
        if (c >= T) {
          u32 i = atomicAdd(ncand, 1);
          u64 idx = 16 * q + 4 * h + b;
          if (i < cap) cand[i] = ((L + 2 * idx + 1) << 8) | c;
        }
      }
    }
  }
}

__global__ void scanCounts(uint4* __restrict__ cnt, u64 n4, u64 L, u32 T, u64* __restrict__ cand,
                           u32* __restrict__ ncand, u32 cap) {
  scanCountsPart(cnt, n4, L, T, cand, ncand, cap, blockIdx.x * (u64)blockDim.x + threadIdx.x,
                 gridDim.x * (u64)blockDim.x);
}

#define SCAN_BLOCKS 64

// One band [Lb, Lb+Wb) of values.  Blocks below nBlkS take the small-k windows
// id0..id1 (each warp 32*RUN consecutive windows, lane-strided); the next nBlkK
// add the large-k keys k0..k1; the last SCAN_BLOCKS (if any) scan and clear the
// previous band's counters, which live in the other buffer.  Counters are one
// byte per odd value of the band.
__global__ void __launch_bounds__(256) bandKernel(BandCtx c, int b, u64 id0, u64 id1, u32 nBlkS, u64 k0, u64 k1,
                                                  u32 nBlkK, u64 Lb, u64 Wb, u32* __restrict__ cnt,
                                                  uint4* __restrict__ prevCnt, u64 prevN4, u64 prevL, u32 T,
                                                  u64* __restrict__ cand, u32* __restrict__ ncand, u32 cap, int* err) {
  if (blockIdx.x >= nBlkS + nBlkK) {
    scanCountsPart(prevCnt, prevN4, prevL, T, cand, ncand, cap, (blockIdx.x - nBlkS - nBlkK) * 256ull + threadIdx.x,
                   SCAN_BLOCKS * 256ull);
    return;
  }
  if (blockIdx.x < nBlkS) {
    u64 base = id0 + ((blockIdx.x * 256ull + threadIdx.x) >> 5) * 32 * RUN;
    u32 lane = threadIdx.x & 31;
    if (base >= id1) return;
    const u64* offs = c.offs + (u64)b * c.nS;
    int lo = 0, hi = c.nS - 1;  // last ki with offs[ki] <= base
    while (lo < hi) {
      int mid = (lo + hi + 1) >> 1;
      if (offs[mid] <= base) lo = mid;
      else hi = mid - 1;
    }
    int ki = lo;
    u64 k = 0, t0 = 0, oe = 0, oe1 = 0;
    const u32* P = nullptr;
    bool have = false;
    for (int r = 0; r < RUN; r++) {
      u64 id = base + (u64)r * 32 + lane;
      if (id >= id1) break;
      if (!have || id >= oe1) {
        while (offs[ki + 1] <= id) ki++;
        k = c.si[ki].k;
        P = c.pre + c.si[ki].pidx;
        t0 = c.tb[(u64)ki * (c.nb + 1) + b];
        oe = offs[ki];
        oe1 = offs[ki + 1];
        have = true;
      }
      u64 j = t0 + (id - oe);
      // The sum lies in [Lb, Lb+Wb), so its offset there is its difference from Lb mod 2^32.
      u32 off = __ldcs(P + j + k) - __ldcs(P + j) - (u32)Lb;  // streaming loads: keep the counters in L2
      if (off >= Wb) {
        atomicExch(err, 4);
        continue;
      }
      u32 idx = off >> 1;
      atomicAdd(&cnt[idx >> 2], 1u << ((idx & 3) << 3));
    }
  } else {
    u64 i = k0 + (blockIdx.x - nBlkS) * 256ull + threadIdx.x;
    if (i >= k1) return;
    u32 idx = __ldcs(c.keys + i) - ((u32)b << c.sh);
    atomicAdd(&cnt[idx >> 2], 1u << ((idx & 3) << 3));
  }
}

// Miller-Rabin with Montgomery arithmetic; deterministic for n < 3.3e24.
__device__ __forceinline__ u64 montMul(u64 a, u64 b, u64 n, u64 ninv) {
  u64 lo = a * b, hi = __umul64hi(a, b);
  u64 m = lo * ninv;
  u64 mhi = __umul64hi(m, n);
  u64 t = hi + mhi + (lo != 0);
  return t >= n ? t - n : t;
}

__device__ bool isPrime64(u64 n) {
  if (n < 2) return false;
  const u32 sp[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (int i = 0; i < 12; i++)
    if (n % sp[i] == 0) return n == sp[i];
  u64 inv = n;  // n^-1 mod 2^64 by Newton iteration
  for (int i = 0; i < 6; i++) inv *= 2 - n * inv;
  u64 ninv = 0 - inv;
  u64 one = (0 - n) % n;  // 2^64 mod n
  u64 r2 = one;
  for (int i = 0; i < 64; i++) {
    r2 <<= 1;
    if (r2 >= n) r2 -= n;
  }
  u64 mone = n - one;
  u64 d = n - 1;
  int s = 0;
  while (!(d & 1)) {
    d >>= 1;
    s++;
  }
  for (int i = 0; i < 12; i++) {
    u64 x = montMul(sp[i], r2, n, ninv), y = one;  // y = a^d in Montgomery form
    for (u64 e = d; e; e >>= 1) {
      if (e & 1) y = montMul(y, x, n, ninv);
      x = montMul(x, x, n, ninv);
    }
    if (y == one || y == mone) continue;
    bool ok = false;
    for (int r = 1; r < s; r++) {
      y = montMul(y, y, n, ninv);
      if (y == mone) {
        ok = true;
        break;
      }
    }
    if (!ok) return false;
  }
  return true;
}

__global__ void primeFilter(const u64* __restrict__ cand, u32 n, u64* __restrict__ out, u32* __restrict__ nout) {
  u32 i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  u64 c = cand[i];
  if (isPrime64(c >> 8)) out[atomicAdd(nout, 1)] = c;
}

// ---------------------------------------------------------------------------
// Host

static void* d_tmp = nullptr;
static size_t tmpCap = 0;
template <class F>
static void runCub(F f) {
  size_t b = 0;
  CK(f(nullptr, b));
  if (b > tmpCap) {
    if (d_tmp) CK(cudaFree(d_tmp));
    tmpCap = b + b / 4;
    CK(cudaMalloc(&d_tmp, tmpCap));
  }
  CK(f(d_tmp, b));
}

template <class T>
static void ensure(T*& p, u64& cap, u64 n) {
  if (n <= cap) return;
  if (p) CK(cudaFree(p));
  cap = n + n / 8;
  CK(cudaMalloc(&p, cap * sizeof(T)));
}

template <class T>
static T fetch(const T* d) {
  T h;
  CK(cudaMemcpy(&h, d, sizeof(T), cudaMemcpyDeviceToHost));
  return h;
}

// The static gap table (see GapTab) of the odd primes up to X1, built with
// primesieve in batches and uploaded as it goes.  Also sumFirst[k] = sum of the
// first k odd primes (for k < sumFirst.size()) and kmax = the largest k with
// sumFirst[k] < N.
static GapTab buildGapTable(u64 X1, u64 N, u64& kmax, std::vector<u64>& sumFirst) {
  u64 P1 = primesieve::count_primes(3, X1), ncp = (P1 >> 6) + 2;
  unsigned char* d_g;
  u64 *d_cpv, *d_cps, *d_excI, *d_excV;
  CK(cudaMalloc(&d_g, P1 + 32));  // GapStream reads whole aligned 16-byte groups
  CK(cudaMalloc(&d_cpv, ncp * 8));
  CK(cudaMalloc(&d_cps, ncp * 8));
  std::vector<u64> cpv(ncp, 0), cps(ncp, 0), excI, excV;
  std::vector<unsigned char> gst;
  const u64 GST = 1ull << 28;
  gst.reserve(GST + 1);
  u64 gOff = 0;  // gap bytes uploaded so far
  int nth = std::max(1u, std::thread::hardware_concurrency());
  const u64 R = 1ull << 28;
  std::vector<std::vector<u64>> buf(nth);
  u64 carry = 0, idx = 0, prev = 0;
  bool past = false;  // carry has reached N (it wraps mod 2^64 later, so stop looking then)
  kmax = 0;
  for (u64 a = 3; a <= X1; a += (u64)nth * R) {
    std::vector<std::thread> th;
    for (int t = 0; t < nth; t++)
      th.emplace_back([&, t] {
        buf[t].clear();
        u64 lo = a + t * R;
        if (lo > X1) return;
        primesieve::generate_primes(lo, std::min(lo + R - 1, X1), &buf[t]);
      });
    for (auto& x : th) x.join();
    for (int t = 0; t < nth; t++)
      for (u64 p : buf[t]) {
        if (idx) {
          u64 g = (p - prev) >> 1;
          if (g < 256) gst.push_back((unsigned char)g);
          else {
            gst.push_back(0);
            excI.push_back(idx - 1);
            excV.push_back(p - prev);
          }
          if (gst.size() == GST) {
            CK(cudaMemcpy(d_g + gOff, gst.data(), GST, cudaMemcpyHostToDevice));
            gOff += GST;
            gst.clear();
          }
        }
        if (!(idx & 63)) {
          cpv[idx >> 6] = p;
          cps[idx >> 6] = carry;
        }
        if (!past && carry < N) kmax = idx;
        else past = true;
        if (idx < sumFirst.size()) sumFirst[idx] = carry;
        carry += p;
        prev = p;
        idx++;
      }
  }
  if (idx != P1) {
    fprintf(stderr, "table count mismatch %llu %llu\n", idx, P1);
    exit(1);
  }
  gst.push_back(1);  // after the last prime; never used for a window
  CK(cudaMemcpy(d_g + gOff, gst.data(), gst.size(), cudaMemcpyHostToDevice));
  if (!(idx & 63)) {
    cpv[idx >> 6] = prev + 2;  // only its prefix sum is ever used
    cps[idx >> 6] = carry;
  }
  if (!past && carry < N) kmax = idx;
  if (idx < sumFirst.size()) sumFirst[idx] = carry;
  CK(cudaMemcpy(d_cpv, cpv.data(), ncp * 8, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_cps, cps.data(), ncp * 8, cudaMemcpyHostToDevice));
  u64 ne = std::max<size_t>(1, excI.size());
  CK(cudaMalloc(&d_excI, ne * 8));
  CK(cudaMalloc(&d_excV, ne * 8));
  if (!excI.empty()) {
    CK(cudaMemcpy(d_excI, excI.data(), excI.size() * 8, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_excV, excV.data(), excV.size() * 8, cudaMemcpyHostToDevice));
  }
  return GapTab{d_g, d_cpv, d_cps, d_excI, d_excV, (u64)excI.size(), P1};
}

int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s N0 N [T=5] [logS=33] [K1=10000] [logW=23] [part=0] [nparts=1] [blk=64]\n", argv[0]);
    return 1;
  }
  u64 N0 = strtoull(argv[1], 0, 10) & ~63ull, N = strtoull(argv[2], 0, 10);
  u32 T = argc > 3 ? atoi(argv[3]) : 5;
  int logS = argc > 4 ? atoi(argv[4]) : 33;
  u64 K1 = argc > 5 ? strtoull(argv[5], 0, 10) : 10000;
  int logW = argc > 6 ? atoi(argv[6]) : 23;
  u64 part = argc > 7 ? strtoull(argv[7], 0, 10) : 0, nparts = argc > 8 ? strtoull(argv[8], 0, 10) : 1;
  u64 BS = argc > 9 ? std::max(1ull, strtoull(argv[9], 0, 10)) : 64;
  if (T < 1) T = 1;
  if (!nparts || part >= nparts) {
    fprintf(stderr, "need part < nparts\n");
    return 1;
  }
  if (logS > 33 || logW > logS || logW < 8) {
    fprintf(stderr, "need 8 <= logW <= logS <= 33\n");
    return 1;
  }
  u64 SB = 1ull << logS, W = 1ull << logW;
  int sh = logW - 1;  // key = (s-L)/2, band = key >> sh
  double t0 = now();

  // Base primes for the sieve: up to sqrt of the largest x any small-k interval reaches.
  u64 xmaxAll = (N + SB) / 3 + 3 * 64 + 4096 + 128;
  u64 bmax = (u64)sqrtl((long double)xmaxAll) + 2;
  std::vector<u32> base;
  primesieve::generate_primes(3u, (u32)bmax, &base);
  auto firstAtLeast = [&](u32 v) { return (u32)(std::lower_bound(base.begin(), base.end(), v) - base.begin()); };
  u32 nbase = base.size(), iMed0 = firstAtLeast(53), iSplit = firstAtLeast(MED_SPLIT), iMed1 = firstAtLeast(LARGE_P);
  u32* d_base;
  CK(cudaMalloc(&d_base, nbase * 4ull));
  CK(cudaMemcpy(d_base, base.data(), nbase * 4ull, cudaMemcpyHostToDevice));

  // Presieve patterns and the mod-30 wheel.
  const std::vector<std::vector<u32>> groups = {{3, 5, 7, 11, 13}, {17, 19, 23}, {29, 31, 37}, {41, 43, 47}};
  std::vector<u32> patw;
  u32 per[4], off[4];
  for (int g = 0; g < 4; g++) {
    u32 P = 1;
    for (u32 p : groups[g]) P *= p;
    per[g] = P;
    off[g] = patw.size();
    u32 nbits = P + 64;
    std::vector<u32> w((nbits + 31) / 32 + 1, 0);
    for (u32 u = 0; u < nbits; u++) {
      bool keep = true;
      for (u32 p : groups[g])
        if ((2ull * u + 1) % p == 0) keep = false;
      if (keep) w[u >> 5] |= 1u << (u & 31);
    }
    patw.insert(patw.end(), w.begin(), w.end());
  }
  u32* d_patw;
  CK(cudaMalloc(&d_patw, patw.size() * 4));
  CK(cudaMemcpy(d_patw, patw.data(), patw.size() * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpyToSymbol(c_patPeriod, per, sizeof per));
  CK(cudaMemcpyToSymbol(c_patOff, off, sizeof off));
  {
    const u32 res[8] = {1, 7, 11, 13, 17, 19, 23, 29};
    u32 wnext[30], widx[30], whalf[8];
    for (u32 r = 0; r < 30; r++) {
      u32 d = 0;
      while (std::find(res, res + 8, (r + d) % 30) == res + 8) d++;
      wnext[r] = d;
      widx[r] = std::find(res, res + 8, (r + d) % 30) - res;
    }
    for (int i = 0; i < 8; i++) whalf[i] = ((i < 7 ? res[i + 1] : 31) - res[i]) / 2;
    CK(cudaMemcpyToSymbol(c_wnext, wnext, sizeof wnext));
    CK(cudaMemcpyToSymbol(c_widx, widx, sizeof widx));
    CK(cudaMemcpyToSymbol(c_whalf, whalf, sizeof whalf));
    CK(cudaMemcpyToSymbol(c_wres, res, sizeof res));
  }

  // Static table for large k.
  u64 X1 = (N + SB) / K1 + K1 * 64 + (1ull << 22);
  // sumFirst[k] = sum of the first k odd primes, for k up to kmax (well below 2^27).
  std::vector<u64> sumFirst(std::min<u64>(primesieve::count_primes(3, X1) + 1, 1ull << 27));
  u64 kmax;
  GapTab tab = buildGapTable(X1, N, kmax, sumFirst);
  u64 P1 = tab.P1;
  if (kmax + 1 >= sumFirst.size()) {
    fprintf(stderr, "kmax %llu too large\n", kmax);
    return 1;
  }
  std::vector<u64> smallK, largeK;
  {
    std::vector<u64> ks;
    primesieve::generate_primes(3, std::max<u64>(3, kmax), &ks);
    for (u64 k : ks) (k < K1 ? smallK : largeK).push_back(k);
  }
  fprintf(stderr,
          "base primes %u (to %llu), table to %llu: %llu primes (%llu big gaps), kmax=%llu, small k %zu, large k %zu, "
          "%.1fs\n",
          nbase, bmax, X1, P1, tab.nexc, kmax, smallK.size(), largeK.size(), now() - t0);
  u64 *d_largeK, *d_cntL, *d_offsL, *d_cntC = 0, *d_offC = 0, capCC = 0, capOC = 0;
  LCur* d_cur;
  u64 nLmax = std::max<size_t>(1, largeK.size());
  CK(cudaMalloc(&d_largeK, nLmax * 8));
  CK(cudaMalloc(&d_cur, nLmax * sizeof(LCur)));
  CK(cudaMalloc(&d_cntL, (nLmax + 1) * 8));
  CK(cudaMalloc(&d_offsL, (nLmax + 1) * 8));
  if (!largeK.empty()) CK(cudaMemcpy(d_largeK, largeK.data(), largeK.size() * 8, cudaMemcpyHostToDevice));

  // Per segment buffers.
  u32 *d_comp = 0, *d_bm = 0, *d_tb = 0, *d_ec = 0, *d_keys = 0, *d_keys2 = 0, *d_cnt;
  u64 *d_chCnt = 0, *d_chSum = 0, *d_chPos = 0, *d_chPre = 0, *d_offs = 0, *d_kOff = 0;
  u32* d_pre = 0;
  Chunk *d_med = 0, *d_l2 = 0;
  SInfo* d_si = 0;
  u64 capW = 0, capW1 = 0, capC1 = 0, capC2 = 0, capC3 = 0, capC4 = 0, capP = 0, capTB = 0, capE = 0, capOffs = 0,
      capMed = 0, capL2 = 0, capSI = 0, capK1 = 0, capK2 = 0, capKO = 0;
  CK(cudaMalloc(&d_cnt, W));  // two bands of byte counters
  CK(cudaMemset(d_cnt, 0, W));
  const u32 CAP = 1u << 22;
  u64 *d_cand, *d_out;
  u32 *d_ncand, *d_nout;
  int* d_err;
  CK(cudaMalloc(&d_cand, CAP * 8ull));
  CK(cudaMalloc(&d_out, CAP * 8ull));
  CK(cudaMalloc(&d_ncand, 4));
  CK(cudaMalloc(&d_nout, 4));
  CK(cudaMalloc(&d_err, 4));
  CK(cudaMemset(d_err, 0, 4));

  u64 hist[MAXC] = {0}, best[MAXC] = {0};
  std::vector<u64> out;
  double tPhase[5] = {0};
  u64 nSegTot = (N - N0 + SB - 1) / SB;
  int nLb = 0;  // large k with cursors in the current block
  for (u64 seg = part * BS; seg < nSegTot; seg++) {
    if ((seg / BS) % nparts != part) {
      seg += (nparts - 1) * BS - 1;  // on to this part's next block
      continue;
    }
    u64 L = N0 + seg * SB;
    double ts = now();
    u64 S = std::min(SB, (N - L + 63) & ~63ull);
    int nb = (int)((S + W - 1) / W);
    if (seg % BS == 0) {  // block start: place the large-k cursors
      u64 Lblk = std::min(N, L + BS * SB);
      nLb = 0;
      while (nLb < (int)largeK.size() && sumFirst[largeK[nLb]] < Lblk) nLb++;
      if (nLb) largeInit<<<(nLb + 255) / 256, 256>>>(d_largeK, nLb, tab, L, d_cur, d_err);
    }

    // Intervals and chunk lists for the small k that have windows below L+S.
    std::vector<Chunk> med, l2;
    std::vector<SInfo> si;
    u64 wo = 0;
    for (u64 k : smallK) {
      if (sumFirst[k] >= L + S) break;
      u64 lo = L / k, hi = (L + S) / k + 1, mg = k * 64 + 4096;
      u64 A = lo > mg ? (lo - mg) & ~63ull : 0, B = (hi + mg + 63) & ~63ull;
      u64 nw = (B - A) / 64, c0 = med.size();
      for (u64 o = 0; o < nw; o += MED_WORDS) med.push_back({A + 64 * o, wo + o, (u32)std::min<u64>(MED_WORDS, nw - o), 0});
      for (u64 o = 0; o < nw; o += L2_WORDS) l2.push_back({A + 64 * o, wo + o, (u32)std::min<u64>(L2_WORDS, nw - o), 0});
      si.push_back({k, c0, med.size(), 0, 0, A, A == 0});
      wo += nw;
    }
    u64 nwTot = wo, nS = si.size(), nC = med.size();
    if (l2.size() > 65535) {
      fprintf(stderr, "too many L2 chunks\n");
      return 1;
    }
    ensure(d_med, capMed, nC);
    ensure(d_l2, capL2, l2.size());
    ensure(d_si, capSI, std::max<u64>(1, nS));
    CK(cudaMemcpy(d_med, med.data(), nC * sizeof(Chunk), cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_l2, l2.data(), l2.size() * sizeof(Chunk), cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_si, si.data(), nS * sizeof(SInfo), cudaMemcpyHostToDevice));
    ensure(d_comp, capW, nwTot);
    ensure(d_bm, capW1, nwTot);
    ensure(d_chCnt, capC1, nC + 1);
    ensure(d_chSum, capC2, nC + 1);
    ensure(d_chPos, capC3, nC + 1);
    ensure(d_chPre, capC4, nC + 1);

    // Sieve the small-k intervals and write the prefix sums of their primes.
    CK(cudaMemset(d_comp, 0, nwTot * 4));
    if (iMed1 < nbase)
      sieveLarge<<<dim3((nbase - iMed1 + 255) / 256, l2.size()), 256>>>(d_l2, d_base, iMed1, nbase, d_comp);
    sieveMedium<<<nC, MED_THREADS>>>(d_med, d_comp, d_bm, d_chCnt, d_chSum, d_base, iMed0, iSplit,
                                     std::min(iMed1, nbase), d_patw);
    CK(cudaGetLastError());
    CK(cudaMemset(d_chCnt + nC, 0, 8));
    runCub([&](void* t, size_t& b) { return cub::DeviceScan::ExclusiveSum(t, b, d_chCnt, d_chPos, (long long)(nC + 1)); });
    runCub([&](void* t, size_t& b) { return cub::DeviceScan::ExclusiveSum(t, b, d_chSum, d_chPre, (long long)nC); });
    u64 nPr = fetch(d_chPos + nC);
    ensure(d_pre, capP, nPr + 1);
    CK(cudaMemset(d_pre, 0, 4));
    writePre<<<nC, 256>>>(d_med, d_bm, d_chPos, d_chPre, d_pre);
    intervalInfo<<<(nS + 127) / 128, 128>>>(d_si, nS, d_chPos);
    CK(cudaGetLastError());
    CK(cudaDeviceSynchronize());
    double t1 = now();

    // Band boundaries for small k.
    u64 nTB = nS * (nb + 1), nE = nS * nb;
    ensure(d_tb, capTB, nTB);
    ensure(d_ec, capE, nE + 1);
    ensure(d_offs, capOffs, nE + 1);
    bandBounds<<<(nTB + 255) / 256, 256>>>(d_si, nS, d_pre, L, S, W, nb, d_tb, d_err);
    bandCounts<<<(nE + 255) / 256, 256>>>(d_tb, nS, nb, d_ec);
    CK(cudaMemset(d_ec + nE, 0, 4));
    runCub([&](void* t, size_t& b) {
      return cub::DeviceScan::ExclusiveScan(t, b, d_ec, d_offs, cuda::std::plus<>{}, (u64)0, (long long)(nE + 1));
    });
    std::vector<u64> bandOff(nb + 1), kOff(nb + 1, 0);
    CK(cudaMemcpy2D(bandOff.data(), 8, d_offs, nS * 8, 8, nb + 1, cudaMemcpyDeviceToHost));
    u64 totS = bandOff[nb];
    CK(cudaDeviceSynchronize());
    double t2 = now();

    // Large-k window sums, sorted by band.
    // d_cntL/d_offsL: threads per large k and their prefix; d_cntC/d_offC: windows per thread and their prefix.
    u64 totL = 0, nCh = 0;
    if (nLb) {
      largePlan<<<(nLb + 255) / 256, 256>>>(d_largeK, nLb, d_cur, L, L + S, d_cntL);
      CK(cudaMemset(d_cntL + nLb, 0, 8));
      runCub([&](void* t, size_t& b) { return cub::DeviceScan::ExclusiveSum(t, b, d_cntL, d_offsL, (long long)(nLb + 1)); });
      nCh = fetch(d_offsL + nLb);
    }
    if (nCh) {
      ensure(d_cntC, capCC, nCh + 1);
      ensure(d_offC, capOC, nCh + 1);
      largeChunks<<<(nCh + 255) / 256, 256>>>(d_largeK, d_cur, d_offsL, nLb, nCh, tab, L, L + S, d_cntC, nullptr,
                                              nullptr, 0, d_err);
      CK(cudaMemset(d_cntC + nCh, 0, 8));
      runCub([&](void* t, size_t& b) { return cub::DeviceScan::ExclusiveSum(t, b, d_cntC, d_offC, (long long)(nCh + 1)); });
      totL = fetch(d_offC + nCh);
    }
    if (totL) {
      ensure(d_keys, capK1, totL);
      ensure(d_keys2, capK2, totL);
      ensure(d_kOff, capKO, nb + 1);
      largeChunks<<<(nCh + 255) / 256, 256>>>(d_largeK, d_cur, d_offsL, nLb, nCh, tab, L, L + S, nullptr, d_offC,
                                              d_keys, 1, d_err);
      largeAdvance<<<(nLb + 255) / 256, 256>>>(d_largeK, nLb, d_cur, d_offsL, d_offC, tab);
      runCub([&](void* t, size_t& b) {
        return cub::DeviceRadixSort::SortKeys(t, b, d_keys, d_keys2, (long long)totL, sh, 32);
      });
      keyBounds<<<(nb + 1 + 255) / 256, 256>>>(d_keys2, totL, nb, sh, d_kOff);
      CK(cudaMemcpy(kOff.data(), d_kOff, (nb + 1) * 8, cudaMemcpyDeviceToHost));
    }
    CK(cudaGetLastError());
    CK(cudaDeviceSynchronize());
    double t3 = now();

    // Bands: every window whose sum falls in the band, then the band's counters.
    CK(cudaMemset(d_ncand, 0, 4));
    CK(cudaMemset(d_nout, 0, 4));
    BandCtx ctx{d_tb, d_si, d_pre, d_offs, d_keys2, (int)nS, nb, sh};
    for (int b = 0; b < nb; b++) {
      u64 Lb = L + (u64)b * W, Wb = std::min(W, S - (u64)b * W);
      u64 id0 = bandOff[b], id1 = bandOff[b + 1];
      u32 nBlkS = (u32)(((id1 - id0 + 32 * RUN - 1) / (32 * RUN) + 7) / 8);
      u32 nBlkK = (u32)((kOff[b + 1] - kOff[b] + 255) / 256);
      u32* cur = d_cnt + (b & 1) * (W / 8);
      uint4* prev = (uint4*)(d_cnt + ((b + 1) & 1) * (W / 8));
      bandKernel<<<nBlkS + nBlkK + (b ? SCAN_BLOCKS : 0), 256>>>(ctx, b, id0, id1, nBlkS, kOff[b], kOff[b + 1], nBlkK,
                                                                 Lb, Wb, cur, prev, W / 32, Lb - W, T, d_cand, d_ncand,
                                                                 CAP, d_err);
    }
    {
      u64 b = nb - 1, Lb = L + b * W;
      scanCounts<<<256, 256>>>((uint4*)(d_cnt + (b & 1) * (W / 8)), (S - b * W) / 32, Lb, T, d_cand, d_ncand, CAP);
    }
    CK(cudaGetLastError());
    u32 nc = fetch(d_ncand);
    double t4 = now();
    if (nc > CAP) {
      fprintf(stderr, "candidate overflow (%u); raise T\n", nc);
      return 1;
    }
    if (nc) primeFilter<<<(nc + 255) / 256, 256>>>(d_cand, nc, d_out, d_nout);
    u32 no = fetch(d_nout);
    out.resize(no);
    if (no) CK(cudaMemcpy(out.data(), d_out, no * 8ull, cudaMemcpyDeviceToHost));
    int err = fetch(d_err);
    if (err) {
      fprintf(stderr, "error flag %d in segment [%llu,%llu)\n", err, L, L + S);
      return 1;
    }
    double t5 = now();
    tPhase[0] += t1 - ts;
    tPhase[1] += t2 - t1;
    tPhase[2] += t3 - t2;
    tPhase[3] += t4 - t3;
    tPhase[4] += t5 - t4;

    u64 lh[MAXC] = {0}, lb[MAXC] = {0};
    for (u64 x : out) {
      u64 v = x >> 8;
      u32 c = x & 255;
      if (v >= N || v < N0) continue;
      if (c >= MAXC) c = MAXC - 1;
      lh[c]++;
      if (!lb[c] || v < lb[c]) lb[c] = v;
    }
    printf("seg %llu [%llu,%llu) %.3fs (sieve %.3f bounds %.3f large %.3f bands %.3f filter %.3f) windows %llu+%llu:",
           seg, L, L + S, t5 - ts, t1 - ts, t2 - t1, t3 - t2, t4 - t3, t5 - t4, totS, totL);
    for (int c = 0; c < MAXC; c++)
      if (lh[c]) {
        printf(" c%d:%llu(first %llu)", c, lh[c], lb[c]);
        hist[c] += lh[c];
        if (!best[c] || lb[c] < best[c]) best[c] = lb[c];
      }
    printf("\n");
    fflush(stdout);
  }
  printf("DONE [%llu,%llu) part %llu/%llu T=%u t=%.1fs (sieve %.1f bounds %.1f large %.1f bands %.1f filter %.1f)\n",
         N0, N, part, nparts, T, now() - t0, tPhase[0], tPhase[1], tPhase[2], tPhase[3], tPhase[4]);
  for (int c = T; c < MAXC; c++)
    if (hist[c]) printf("count %d: %llu primes, smallest %llu\n", c, hist[c], best[c]);
  return 0;
}
