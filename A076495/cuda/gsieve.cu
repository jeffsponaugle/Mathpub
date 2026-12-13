// gsieve.cu -- GPU brute-force check of sigma(x) mod x for every x in [lo, hi].
//
// Same output as the CPU tool bfsieve ("n count min_x hash" for n = 0..nmax), so
// runs can be compared and merged with scripts/compare_stats.py / merge_stats.py.
//
// Method (per pass of S = 2^28 consecutive x):
//  * scatter kernel: every prime 2048 < p <= sqrt(hi) emits its multiples in the
//    pass into per-tile hit lists (tile = 2048 numbers).  An entry packs the prime
//    index, the offset in the tile and a flag "p^2 divides x" (from a running
//    counter (x/p) mod p, so no division is needed).  Each prime's next multiple
//    and counter are carried from pass to pass.
//  * tile kernel: a block loads tiles into shared memory as (rem, sig) with
//    rem = x / (sieved part), sig = sigma(sieved part), handles 2 by ctz, odd primes
//    <= 2048 directly, the large primes from the tile's list, and then sigma(x) =
//    sig * (rem + 1) if rem > 1 (rem is 1 or a prime > sqrt(hi)).  Exact division
//    is a multiplication by p^-1 mod 2^64, so no 64-bit division and no FP64.
//    Updates from different primes commute, so they are applied with shared-memory
//    CAS loops.
//
// Limits: hi < 2^48 (so sigma(x) < 2^64 and prime indices fit the packing).
// Build:  nvcc -O3 -std=c++17 -arch=sm_121 -o gsieve gsieve.cu

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cmath>
#include <vector>
#include <string>
#include <chrono>
#include <cuda_runtime.h>

typedef unsigned long long u64;
typedef unsigned int u32;

#define TILE_LOG 11
#define TILE (1u << TILE_LOG)
#define PASS_LOG 28
#define PASS ((u64)1 << PASS_LOG)
#define NTILES ((u32)(PASS >> TILE_LOG))
#define CAP 2048u
#define JOB_MULT 4u
#define LJ 256u
#define TPB 1024
#define TILES_PER_BLOCK 16
#define MAX_SMALL 400
#define MAX_JOBS 2048

#define CK(call)                                                                        \
  do {                                                                                  \
    cudaError_t e_ = (call);                                                            \
    if (e_ != cudaSuccess) {                                                            \
      fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); \
      exit(2);                                                                          \
    }                                                                                   \
  } while (0)

static u64 parse_num(const char *s) {
  // integers, 1e14, 1.41e14, 2^47
  const char *c = strchr(s, '^');
  if (c) {
    u64 b = strtoull(s, NULL, 10), e = strtoull(c + 1, NULL, 10), r = 1;
    for (u64 i = 0; i < e; i++) r *= b;
    return r;
  }
  if (strspn(s, "0123456789") == strlen(s)) return strtoull(s, NULL, 10);
  long double v = strtold(s, NULL);
  u64 r = (u64)(v + 0.5L);
  return r;
}

__host__ __device__ static inline u64 mix64(u64 z) {
  z += 0x9e3779b97f4a7c15ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static u64 inv_mod_2_64(u64 a) {
  u64 x = (3 * a) ^ 2;
  for (int i = 0; i < 4; i++) x *= 2 - a * x;
  return x;
}

__device__ __forceinline__ void amul(u64 *addr, u64 f) {
  u64 old = *addr, assumed;
  do {
    assumed = old;
    old = atomicCAS(addr, assumed, assumed * f);
  } while (old != assumed);
}

// x divisible by p: fold the full power of p into rem/sig
__device__ __forceinline__ void apply_full(u64 *rem, u64 *sig, u32 pos, u64 x, u32 p, u64 inv) {
  u64 q = x * inv;  // x / p
  u64 t = q * inv;
  if (__umul64hi(t, p) != 0) {  // exponent 1
    amul(&rem[pos], inv);
    amul(&sig[pos], (u64)p + 1);
    return;
  }
  u64 pinv = inv * inv, pk = (u64)p * p, sg = 1 + (u64)p + pk;
  q = t;
  for (;;) {
    t = q * inv;
    if (__umul64hi(t, p) != 0) break;
    q = t;
    pinv *= inv;
    pk *= p;
    sg += pk;
  }
  amul(&rem[pos], pinv);
  amul(&sig[pos], sg);
}

struct Stats {
  u64 *cnt, *mn, *hs;  // [nmax+1]
  u64 *agg;            // count, min, hash
};

__global__ void scatter_kernel(u64 L0, u32 npieces, const u32 *__restrict__ piece_k, const u32 *__restrict__ piece_j,
                               const u32 *__restrict__ lpr, const u64 *__restrict__ nm_in,
                               const u32 *__restrict__ ctr_in, u32 *__restrict__ lists, u32 *__restrict__ tilecnt,
                               u32 *err) {
  u32 tid = blockIdx.x * blockDim.x + threadIdx.x;
  if (tid >= npieces) return;
  u32 k = piece_k[tid], j = piece_j[tid];
  u64 p = lpr[k];
  u64 start = nm_in[k] + (u64)j * LJ * p;
  if (start >= L0 + PASS) return;
  u32 c = (u32)(((u64)ctr_in[k] + (u64)j * LJ) % p);
  u64 off = start - L0;
  for (u32 u = 0; u < LJ && off < PASS; u++, off += p) {
    u32 t = (u32)(off >> TILE_LOG);
    u32 pos = atomicAdd(&tilecnt[t], 1u);
    if (pos < CAP)
      lists[(size_t)t * CAP + pos] = (k << 12) | ((u32)(off & (TILE - 1)) << 1) | (c == 0 ? 1u : 0u);
    else
      atomicOr(err, 1u);
    if (++c == p) c = 0;
  }
}

__global__ void advance_kernel(u64 L0, u32 nlp, const u32 *__restrict__ lpr, const u64 *__restrict__ nm_in,
                               const u32 *__restrict__ ctr_in, u64 *__restrict__ nm_out, u32 *__restrict__ ctr_out) {
  u32 k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k >= nlp) return;
  u64 p = lpr[k], nm = nm_in[k], end = L0 + PASS;
  if (nm >= end) {
    nm_out[k] = nm;
    ctr_out[k] = ctr_in[k];
    return;
  }
  u64 cnt = (end - nm + p - 1) / p;
  nm_out[k] = nm + cnt * p;
  ctr_out[k] = (u32)(((u64)ctr_in[k] + cnt) % p);
}

__global__ void __launch_bounds__(TPB, 1)
tile_kernel(u64 L0, u64 lo, u64 hi, u32 nmax, const u32 *__restrict__ lists, const u32 *__restrict__ tilecnt,
            const u32 *__restrict__ lpr, const u64 *__restrict__ linv, const u32 *__restrict__ g_sp,
            const u64 *__restrict__ g_sinv, const u32 *__restrict__ g_stmod, u32 nsp, const u32 *__restrict__ g_jobs,
            u32 njobs, Stats st, u32 aggk, int aggodd) {
  extern __shared__ u64 smem[];
  u64 *rem = smem;
  u64 *sig = rem + TILE;
  u64 *s_cnt = sig + TILE;
  u64 *s_min = s_cnt + (nmax + 1);
  u64 *s_hsh = s_min + (nmax + 1);
  u64 *s_inv = s_hsh + (nmax + 1);
  u32 *s_p = (u32 *)(s_inv + nsp);
  u32 *s_tm = s_p + nsp;
  u32 *soff = s_tm + nsp;
  u32 *s_jobs = soff + nsp;
  __shared__ u64 a_cnt, a_min, a_hsh;

  const u32 tid = threadIdx.x;
  for (u32 n = tid; n <= nmax; n += TPB) { s_cnt[n] = 0; s_min[n] = ~0ULL; s_hsh[n] = 0; }
  for (u32 k = tid; k < nsp; k += TPB) { s_p[k] = g_sp[k]; s_inv[k] = g_sinv[k]; s_tm[k] = g_stmod[k]; }
  for (u32 j = tid; j < njobs; j += TPB) s_jobs[j] = g_jobs[j];
  if (tid == 0) { a_cnt = 0; a_min = ~0ULL; a_hsh = 0; }
  const u32 t0 = blockIdx.x * TILES_PER_BLOCK;
  u64 Lt = L0 + (u64)t0 * TILE;
  __syncthreads();
  for (u32 k = tid; k < nsp; k += TPB) {
    u32 p = s_p[k];
    u32 r = (u32)(Lt % p);
    soff[k] = r ? p - r : 0;
  }
  __syncthreads();
  for (u32 tt = 0; tt < TILES_PER_BLOCK; tt++) {
    const u32 t = t0 + tt;
    Lt = L0 + (u64)t * TILE;
    if (t >= NTILES || Lt > hi) break;
    for (u32 i = tid; i < TILE; i += TPB) {
      u64 x = Lt + i;
      int e = __ffsll((long long)x) - 1;
      rem[i] = x >> e;
      sig[i] = (2ULL << e) - 1;
    }
    __syncthreads();
    for (u32 j = tid; j < njobs; j += TPB) {
      u32 w = s_jobs[j], k = w >> 16, i0 = w & 0xffff;
      u32 p = s_p[k];
      u64 inv = s_inv[k];
      u32 o = soff[k] + i0 * JOB_MULT * p;
      for (u32 u = 0; u < JOB_MULT; u++, o += p) {
        if (o >= TILE) break;
        apply_full(rem, sig, o, Lt + o, p, inv);
      }
    }
    {
      const u32 cnt = min(tilecnt[t], CAP);  // overflow is reported via err and aborts the run
      const u32 *lst = lists + (size_t)t * CAP;
      for (u32 j = tid; j < cnt; j += TPB) {
        u32 e = lst[j];
        u32 k = e >> 12, pos = (e >> 1) & (TILE - 1);
        u32 p = lpr[k];
        u64 inv = linv[k];
        if (!(e & 1)) {
          amul(&rem[pos], inv);
          amul(&sig[pos], (u64)p + 1);
        } else {
          apply_full(rem, sig, pos, Lt + pos, p, inv);
        }
      }
    }
    __syncthreads();
    for (u32 i = tid; i < TILE; i += TPB) {
      u64 x = Lt + i;
      if (x < lo || x > hi) continue;
      u64 c = rem[i], s = sig[i];
      if (c > 1) s *= c + 1;
      u64 r = s;
      u32 K = 0;
      while (r >= x) { r -= x; K++; }
      if (r <= nmax) {
        atomicAdd(&s_cnt[r], 1ULL);
        atomicAdd(&s_hsh[r], mix64(x));
        atomicMin(&s_min[r], x);
      }
      if (aggk && K == aggk && (!aggodd || (x & 1))) {
        atomicAdd(&a_cnt, 1ULL);
        atomicAdd(&a_hsh, mix64(x));
        atomicMin(&a_min, x);
      }
    }
    for (u32 k = tid; k < nsp; k += TPB) {
      u32 o = soff[k], tm = s_tm[k];
      soff[k] = o >= tm ? o - tm : o + s_p[k] - tm;
    }
    __syncthreads();
  }
  for (u32 n = tid; n <= nmax; n += TPB) {
    if (s_cnt[n]) {
      atomicAdd(&st.cnt[n], s_cnt[n]);
      atomicAdd(&st.hs[n], s_hsh[n]);
      atomicMin(&st.mn[n], s_min[n]);
    }
  }
  if (tid == 0 && a_cnt) {
    atomicAdd(&st.agg[0], a_cnt);
    atomicMin(&st.agg[1], a_min);
    atomicAdd(&st.agg[2], a_hsh);
  }
}

static std::vector<u32> primes_upto(u64 L) {
  std::vector<unsigned char> comp(L + 1, 0);
  std::vector<u32> pr;
  for (u64 i = 2; i <= L; i++) {
    if (comp[i]) continue;
    pr.push_back((u32)i);
    for (u64 j = i * i; j <= L; j += i) comp[j] = 1;
  }
  return pr;
}

static u64 isqrt64(u64 n) {
  u64 r = (u64)sqrtl((long double)n);
  while (r * r > n) r--;
  while ((r + 1) * (r + 1) <= n) r++;
  return r;
}

int main(int argc, char **argv) {
  u64 lo = 1, hi = 0;
  u32 nmax = 1000, aggk = 0;
  int aggodd = 0, dev = 0;
  const char *ckpt = NULL;
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "--lo") && i + 1 < argc) lo = parse_num(argv[++i]);
    else if (!strcmp(argv[i], "--hi") && i + 1 < argc) hi = parse_num(argv[++i]);
    else if (!strcmp(argv[i], "--nmax") && i + 1 < argc) nmax = (u32)parse_num(argv[++i]);
    else if (!strcmp(argv[i], "--agg-k") && i + 1 < argc) aggk = (u32)parse_num(argv[++i]);
    else if (!strcmp(argv[i], "--agg-odd")) aggodd = 1;
    else if (!strcmp(argv[i], "--device") && i + 1 < argc) dev = atoi(argv[++i]);
    else if (!strcmp(argv[i], "--checkpoint") && i + 1 < argc) ckpt = argv[++i];
    else {
      fprintf(stderr, "usage: gsieve --hi X [--lo X] [--nmax n] [--agg-k K [--agg-odd]] [--checkpoint FILE]\n");
      return 1;
    }
  }
  if (hi == 0 || lo < 1 || lo > hi) { fprintf(stderr, "bad range\n"); return 1; }
  if (hi >= ((u64)1 << 48)) { fprintf(stderr, "hi must be < 2^48\n"); return 1; }
  CK(cudaSetDevice(dev));
  CK(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));

  u64 rt = isqrt64(hi);
  std::vector<u32> all = primes_upto(rt > TILE ? rt : TILE);
  std::vector<u32> sp, lp;
  for (u32 p : all) {
    if (p == 2) continue;
    if (p <= TILE) sp.push_back(p);
    else if (p <= rt) lp.push_back(p);
  }
  u32 nsp = (u32)sp.size(), nlp = (u32)lp.size();
  if (nsp > MAX_SMALL) { fprintf(stderr, "too many small primes\n"); return 1; }
  if (nlp >= (1u << 20)) { fprintf(stderr, "too many large primes for the packing (hi too large)\n"); return 1; }
  std::vector<u64> sinv(nsp), linv(nlp);
  std::vector<u32> stmod(nsp);
  for (u32 k = 0; k < nsp; k++) { sinv[k] = inv_mod_2_64(sp[k]); stmod[k] = TILE % sp[k]; }
  for (u32 k = 0; k < nlp; k++) linv[k] = inv_mod_2_64(lp[k]);
  std::vector<u32> jobs;
  for (u32 k = 0; k < nsp; k++) {
    u32 mm = (TILE + sp[k] - 1) / sp[k];
    u32 nj = (mm + JOB_MULT - 1) / JOB_MULT;
    for (u32 i = 0; i < nj; i++) jobs.push_back((k << 16) | i);
  }
  if (jobs.size() > MAX_JOBS) { fprintf(stderr, "too many jobs\n"); return 1; }
  std::vector<u32> pk, pj;
  for (u32 k = 0; k < nlp; k++) {
    u64 mm = PASS / lp[k] + 1;
    u32 np_ = (u32)((mm + LJ - 1) / LJ);
    for (u32 j = 0; j < np_; j++) { pk.push_back(k); pj.push_back(j); }
  }
  u32 npieces = (u32)pk.size();

  // resume from checkpoint
  u64 start = lo;
  std::vector<u64> h_cnt(nmax + 1, 0), h_min(nmax + 1, ~0ULL), h_hs(nmax + 1, 0), h_agg(3, 0);
  h_agg[1] = ~0ULL;
  if (ckpt) {
    FILE *f = fopen(ckpt, "r");
    if (f) {
      u64 clo, chi, cnext;
      u32 cn;
      if (fscanf(f, "%llu %llu %u %llu", &clo, &chi, &cn, &cnext) == 4 && clo == lo && chi == hi && cn == nmax) {
        for (u32 n = 0; n <= nmax; n++)
          if (fscanf(f, "%llu %llu %llx", &h_cnt[n], &h_min[n], &h_hs[n]) != 3) { fprintf(stderr, "bad ckpt\n"); return 1; }
        if (fscanf(f, "%llu %llu %llx", &h_agg[0], &h_agg[1], &h_agg[2]) != 3) { fprintf(stderr, "bad ckpt\n"); return 1; }
        start = cnext;
        fprintf(stderr, "gsieve: resuming at %llu\n", start);
      }
      fclose(f);
    }
  }

  u32 *d_lpr, *d_ctr[2], *d_lists[2], *d_tilecnt[2], *d_err, *d_pk, *d_pj, *d_sp, *d_stmod, *d_jobs;
  u64 *d_linv, *d_nm[2], *d_sinv;
  Stats st;
  CK(cudaMalloc(&d_lpr, nlp * 4ull));
  CK(cudaMalloc(&d_linv, nlp * 8ull));
  for (int b = 0; b < 2; b++) { CK(cudaMalloc(&d_nm[b], nlp * 8ull)); CK(cudaMalloc(&d_ctr[b], nlp * 4ull)); }
  for (int b = 0; b < 2; b++) {  // double-buffered: pass i+1 is scattered while pass i is sieved
    CK(cudaMalloc(&d_lists[b], (size_t)NTILES * CAP * 4));
    CK(cudaMalloc(&d_tilecnt[b], (size_t)NTILES * 4));
  }
  CK(cudaMalloc(&d_err, 4));
  CK(cudaMalloc(&d_pk, npieces * 4ull));
  CK(cudaMalloc(&d_pj, npieces * 4ull));
  CK(cudaMalloc(&d_sp, nsp * 4ull));
  CK(cudaMalloc(&d_sinv, nsp * 8ull));
  CK(cudaMalloc(&d_stmod, nsp * 4ull));
  CK(cudaMalloc(&d_jobs, jobs.size() * 4ull));
  CK(cudaMalloc(&st.cnt, (nmax + 1) * 8ull));
  CK(cudaMalloc(&st.mn, (nmax + 1) * 8ull));
  CK(cudaMalloc(&st.hs, (nmax + 1) * 8ull));
  CK(cudaMalloc(&st.agg, 3 * 8ull));
  CK(cudaMemcpy(d_lpr, lp.data(), nlp * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_linv, linv.data(), nlp * 8ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_pk, pk.data(), npieces * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_pj, pj.data(), npieces * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_sp, sp.data(), nsp * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_sinv, sinv.data(), nsp * 8ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_stmod, stmod.data(), nsp * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(d_jobs, jobs.data(), jobs.size() * 4ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(st.cnt, h_cnt.data(), (nmax + 1) * 8ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(st.mn, h_min.data(), (nmax + 1) * 8ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(st.hs, h_hs.data(), (nmax + 1) * 8ull, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(st.agg, h_agg.data(), 3 * 8ull, cudaMemcpyHostToDevice));
  CK(cudaMemset(d_err, 0, 4));
  {  // first multiple >= start of each large prime, and (multiple / p) mod p
    std::vector<u64> nm(nlp);
    std::vector<u32> ctr(nlp);
    for (u32 k = 0; k < nlp; k++) {
      u64 p = lp[k], f = (start + p - 1) / p * p;
      nm[k] = f;
      ctr[k] = (u32)((f / p) % p);
    }
    CK(cudaMemcpy(d_nm[0], nm.data(), nlp * 8ull, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_ctr[0], ctr.data(), nlp * 4ull, cudaMemcpyHostToDevice));
  }
  size_t smem = (size_t)2 * TILE * 8 + (size_t)3 * (nmax + 1) * 8 + (size_t)nsp * 8 + (size_t)3 * nsp * 4 +
                jobs.size() * 4 + 64;
  CK(cudaFuncSetAttribute(tile_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
  fprintf(stderr,
          "gsieve: x in [%llu, %llu] nmax=%u, small primes %u, large primes %u (<= %llu), pieces %u, jobs %zu, "
          "smem %zu B\n",
          lo, hi, nmax, nsp, nlp, rt, npieces, jobs.size(), smem);

  cudaStream_t sA, sB;
  CK(cudaStreamCreateWithFlags(&sA, cudaStreamNonBlocking));
  CK(cudaStreamCreateWithFlags(&sB, cudaStreamNonBlocking));
  cudaEvent_t scat_done[2], tile_done[2];
  for (int b = 0; b < 2; b++) {
    CK(cudaEventCreateWithFlags(&scat_done[b], cudaEventDisableTiming));
    CK(cudaEventCreateWithFlags(&tile_done[b], cudaEventDisableTiming));
  }
  auto t0 = std::chrono::steady_clock::now();
  auto last = t0;
  int cur = 0, buf = 0;
  u64 done_numbers = 0;
  u32 tile_blocks = NTILES / TILES_PER_BLOCK;
  for (u64 L0 = start; L0 <= hi; L0 += PASS) {
    // stream A: scatter pass into lists[buf] once the tile kernel of two passes ago released it
    CK(cudaStreamWaitEvent(sA, tile_done[buf], 0));
    CK(cudaMemsetAsync(d_tilecnt[buf], 0, (size_t)NTILES * 4, sA));
    scatter_kernel<<<(npieces + 255) / 256, 256, 0, sA>>>(L0, npieces, d_pk, d_pj, d_lpr, d_nm[cur], d_ctr[cur],
                                                          d_lists[buf], d_tilecnt[buf], d_err);
    advance_kernel<<<(nlp + 255) / 256, 256, 0, sA>>>(L0, nlp, d_lpr, d_nm[cur], d_ctr[cur], d_nm[cur ^ 1],
                                                      d_ctr[cur ^ 1]);
    CK(cudaEventRecord(scat_done[buf], sA));
    // stream B: sieve the pass from lists[buf]
    CK(cudaStreamWaitEvent(sB, scat_done[buf], 0));
    tile_kernel<<<tile_blocks, TPB, smem, sB>>>(L0, lo, hi, nmax, d_lists[buf], d_tilecnt[buf], d_lpr, d_linv, d_sp,
                                                d_sinv, d_stmod, nsp, d_jobs, (u32)jobs.size(), st, aggk, aggodd);
    CK(cudaEventRecord(tile_done[buf], sB));
    cur ^= 1;
    buf ^= 1;
    u64 pass_end = L0 + PASS - 1 < hi ? L0 + PASS - 1 : hi;
    done_numbers += pass_end - L0 + 1;
    auto now = std::chrono::steady_clock::now();
    double since = std::chrono::duration<double>(now - last).count();
    bool final_pass = (L0 + PASS > hi) || (L0 + PASS < L0);
    if (since > 60.0 || final_pass) {
      CK(cudaDeviceSynchronize());
      CK(cudaGetLastError());
      now = std::chrono::steady_clock::now();
      u32 err = 0;
      CK(cudaMemcpy(&err, d_err, 4, cudaMemcpyDeviceToHost));
      if (err) { fprintf(stderr, "FATAL: tile list overflow\n"); return 3; }
      last = now;
      double el = std::chrono::duration<double>(now - t0).count();
      double frac = (double)(pass_end - lo + 1) / (double)(hi - lo + 1);
      fprintf(stderr, "  at %llu (%.3f%%) elapsed %.0fs rate %.3e/s\n", pass_end, 100 * frac, el,
              done_numbers / el);
      if (ckpt && !final_pass) {
        CK(cudaMemcpy(h_cnt.data(), st.cnt, (nmax + 1) * 8ull, cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(h_min.data(), st.mn, (nmax + 1) * 8ull, cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(h_hs.data(), st.hs, (nmax + 1) * 8ull, cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(h_agg.data(), st.agg, 3 * 8ull, cudaMemcpyDeviceToHost));
        std::string tmp = std::string(ckpt) + ".tmp";
        FILE *f = fopen(tmp.c_str(), "w");
        fprintf(f, "%llu %llu %u %llu\n", lo, hi, nmax, pass_end + 1);
        for (u32 n = 0; n <= nmax; n++) fprintf(f, "%llu %llu %llx\n", h_cnt[n], h_min[n], h_hs[n]);
        fprintf(f, "%llu %llu %llx\n", h_agg[0], h_agg[1], h_agg[2]);
        fclose(f);
        rename(tmp.c_str(), ckpt);
      }
    }
    if (L0 + PASS < L0) break;
  }
  CK(cudaDeviceSynchronize());
  CK(cudaGetLastError());
  double el = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  CK(cudaMemcpy(h_cnt.data(), st.cnt, (nmax + 1) * 8ull, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(h_min.data(), st.mn, (nmax + 1) * 8ull, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(h_hs.data(), st.hs, (nmax + 1) * 8ull, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(h_agg.data(), st.agg, 3 * 8ull, cudaMemcpyDeviceToHost));
  printf("# gsieve lo=%llu hi=%llu nmax=%u seconds=%.1f rate=%.3e/s (this session)\n", lo, hi, nmax, el,
         done_numbers / el);
  if (aggk)
    printf("# agg K=%u odd=%d count=%llu min=%llu hash=%016llx\n", aggk, aggodd, h_agg[0],
           h_agg[0] ? h_agg[1] : 0ULL, h_agg[2]);
  printf("# n count min_x hash\n");
  for (u32 n = 0; n <= nmax; n++)
    printf("%u %llu %llu %016llx\n", n, h_cnt[n], h_cnt[n] ? h_min[n] : 0ULL, h_hs[n]);
  fprintf(stderr, "gsieve: done, %.1f s\n", el);
  return 0;
}
