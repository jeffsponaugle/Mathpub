// kernels.cu - CUDA kernels, compiled at run time by NVRTC (gpu_cuda.cpp) with the SPEC_* #defines of
// the current search, exactly like kernels.metal.  The per-node logic is shared with the CPU (core.h).
// Grids are 1-D (2-D work is flattened: CUDA limits grid y to 65535), the deferred-candidate passes
// loop over the count left by the previous kernel of the same stream (no indirect dispatch needed).
#include "core.h"

__constant__ Params c_prm;  // set by the host before each run

// minimum resident blocks of 256 threads per SM (caps registers per thread: occupancy vs spills)
#ifndef NODES_MINB
#define NODES_MINB 1
#endif
#ifndef AGEN_MINB
#define AGEN_MINB 3  // measured on GB10: 3 (<= 85 registers) beats 2 by ~10%; 5 spills
#endif

struct KArgs {
  u32 nSuffix;
  u32 nPrefix;
  u32 hitCap;
  u32 candCap;
};

__device__ __forceinline__ u32 warp_sum(u32 v) { return __reduce_add_sync(0xffffffffu, v); }

// counters: [0] hits  [1] probes  [2] candidates  [3] overflow pieces  [4] deferred candidates
struct GpuSink {
  u32 probes;
  u32 cands;
  u32 x, y;
  u32* counters;
  u32* cbuf;
  u32 ccap;
  const u32* revtab;
  const NumQ* recHi;
  const NumQ* recLo;
  NumQ* hits;
  u32 hcap;
  __device__ void emit(NumQ n) {
    u32 i = atomicAdd(&counters[0], 1u);
    if (i < hcap) hits[i] = n;
  }
  // defer the full test to check_cands (no divergence here); test inline if the buffer is full
  __device__ void candidate(NumQ C, u32 idx) {
    u32 i = atomicAdd(&counters[4], 1u);
    if (i < ccap) {
      cbuf[3 * i] = x;
      cbuf[3 * i + 1] = y;
      cbuf[3 * i + 2] = idx;
    } else {
      check_candidate(C, idx, c_prm, revtab, recHi, recLo, *this);
    }
  }
};

// node_requests() hands every prepared piece to add(); on the GPU we probe immediately.
struct GpuOut {
  const u32* offs;
  const u64* ents;
  NumQ C;
  GpuSink* sink;
  u32 over;
  __device__ void add(ProbeReq rq) {
    if (rq.flag == 2) {
      over++;
      return;
    }
    run_probe(rq, C, c_prm, offs, ents, *sink);
  }
};

extern "C" __global__ void __launch_bounds__(256, NODES_MINB) search_nodes(const NumQ* prefixes, const NumQ* suffix, const u32* revtab, const u32* offs,
                                        const u64* ents, const NumQ* recHi, const NumQ* recLo, u32* counters,
                                        NumQ* hits, KArgs ka, u32* cbuf) {
  const Params& p = c_prm;
  u64 gid = (u64)blockIdx.x * blockDim.x + threadIdx.x;
  GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.x = 0;
  sink.y = 0;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = ka.candCap;
  sink.revtab = revtab;
  sink.recHi = recHi;
  sink.recLo = recLo;
  sink.hits = hits;
  sink.hcap = ka.hitCap;
  u32 over = 0;
  if (gid < (u64)ka.nSuffix * ka.nPrefix) {
    u32 gy = (u32)(gid / ka.nSuffix);
    u32 gx = (u32)(gid - (u64)gy * ka.nSuffix);
    sink.x = gx;
    sink.y = gy;
    GpuOut out;
    out.offs = offs;
    out.ents = ents;
    out.C = nq_add(prefixes[gy], suffix[gx], PRM_RHO);
    out.sink = &sink;
    out.over = 0;
    node_requests(out.C, p, revtab, out);
    over = out.over;
  }
  u32 pr = warp_sum(sink.probes);
  u32 ca = warp_sum(sink.cands);
  u32 ov = warp_sum(over);
  if ((threadIdx.x & 31) == 0) {
    atomicAdd(&counters[1], pr);
    atomicAdd(&counters[2], ca);
    if (ov) atomicAdd(&counters[3], ov);
  }
}

struct CandSink {
  u32* counters;
  NumQ* hits;
  u32 hcap;
  __device__ void emit(NumQ n) {
    u32 i = atomicAdd(&counters[0], 1u);
    if (i < hcap) hits[i] = n;
  }
};

extern "C" __global__ void check_cands(const NumQ* prefixes, const NumQ* suffix, const u32* revtab, const NumQ* recHi,
                                       const NumQ* recLo, u32* counters, NumQ* hits, KArgs ka, const u32* cbuf) {
  const Params& p = c_prm;
  u32 n = UMIN(counters[4], ka.candCap);  // final: written by search_nodes earlier in this stream
  for (u32 i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) {
    u32 x = cbuf[3 * i], y = cbuf[3 * i + 1], idx = cbuf[3 * i + 2];
    NumQ C = nq_add(prefixes[y], suffix[x], PRM_RHO);
    CandSink cs;
    cs.counters = counters;
    cs.hits = hits;
    cs.hcap = ka.hitCap;
    check_candidate(C, idx, c_prm, revtab, recHi, recLo, cs);
  }
}

// Host/device struct layout check.
extern "C" __global__ void layout_check(u32* out) {
  out[0] = sizeof(Params);
  out[1] = sizeof(SegInfo);
  out[2] = sizeof(NumQ);
  out[3] = sizeof(FastDiv);
  out[4] = c_prm.Q;
  out[5] = c_prm.seg[1].LQ;
  out[6] = (u32)(c_prm.qpow[3] & 0xffffffffu);
  out[7] = c_prm.centerDig[1];
  out[8] = (u32)(c_prm.Wmax.l[1] & 0xffffffffu);
  out[9] = c_prm.recLoN;
}

// =============================================================================================
// v2 kernels (class-partitioned search).  Batch table layout: A[0..nBuckets+2), counts are added
// at A[key+2], an inclusive scan makes A[key+1] the start of bucket key, the scatter advances
// A[key+1] to the end of bucket key; afterwards bucket key = [A[key], A[key+1]).
// =============================================================================================
struct V2Args {
  u64 c0;          // first class of the batch
  u32 ww;          // classes in this batch
  u32 nBuckets;    // w * Q^tp
  u32 nB1, subB;   // B1 threads x sub-threads per b1
  u32 nPieces, subA;
  u32 hitCap, candCap;
  u32 nBlocks;     // scan blocks of 1024
  u32 nAlo;  // outer lower parts (A_lo-major kernel; Metal only so far)
  u32 nReg;  // region build: regions of Q^v2j buckets
  u32 regional;  // 1: this batch was region-built (bucket ranges from regBase + off16)
  u32 ovfCap;    // slot table: size of the overflow area
  u32 bmajor;    // pass 1: lanes of one b1 adjacent (gid = b1 * subB + lane)
};

extern "C" __global__ void v2_zero(u32* A, V2Args va, u32* counters) {
  u32 gid = blockIdx.x * blockDim.x + threadIdx.x;
  if (gid < va.nBuckets + 2) A[gid] = 0;
  if (gid == 0) counters[4] = 0;
}

// cyclic residue range [lo, lo+w) of a CSR keyed by x mod Qr
__device__ __forceinline__ void csr_range(const u32* offs, u64 Qr, u64 lo, u64 w, u32* r) {
  if (lo + w <= Qr) {
    r[0] = offs[lo];
    r[1] = offs[lo + w];
    r[2] = 0;
    r[3] = 0;
  } else {
    r[0] = offs[lo];
    r[1] = offs[Qr];
    r[2] = offs[0];
    r[3] = offs[lo + w - Qr];
  }
}

extern "C" __global__ void v2_bgen(const u64* b1V, const u64* b2V, const u32* b2Idx, const u32* b2Offs, u32* A,
                                   u64* ents, V2Args va, u32 scatter) {
  const Params& p = c_prm;
  u64 gid = (u64)blockIdx.x * blockDim.x + threadIdx.x;
  if (gid >= (u64)va.nB1 * va.subB) return;
  u32 gy = (u32)(gid / va.nB1);
  u32 gx = (u32)(gid - (u64)gy * va.nB1);
  u64 Qr = p.Qr;
  u64 V1 = b1V[gx];
  u64 lo = va.c0 + Qr - QMOD(QDIV(V1, PRM_R0), PRM_R);  // (c0 - class of V1) mod Q^r; no 64-bit %
  if (lo >= Qr) lo -= Qr;
  u32 rg[4];
  csr_range(b2Offs, Qr, lo, va.ww, rg);
  u64 idxBase = (u64)gx * p.nB2;
  for (int part = 0; part < 2; part++)
    for (u32 i = rg[2 * part] + gy; i < rg[2 * part + 1]; i += va.subB) {
      u64 V = V1 + b2V[i];
      if (V >= PRM_RHO) V -= PRM_RHO;
      u32 key = (u32)v2_key(V, va.c0, p);
      if (scatter) {
        u32 pos = atomicAdd(&A[key + 1], 1u);
        ents[pos] = v2_entry(V, idxBase + b2Idx[i], p);
      } else {
        atomicAdd(&A[key + 2], 1u);
      }
    }
}

// warp-inclusive scan
__device__ __forceinline__ u32 warp_incl(u32 v, u32 lane) {
  for (u32 o = 1; o < 32; o <<= 1) {
    u32 y = __shfl_up_sync(0xffffffffu, v, o);
    if (lane >= o) v += y;
  }
  return v;
}

// inclusive scan, 1024 elements per block of 256 threads
extern "C" __global__ void scan_local(u32* A, u32* blockSums, V2Args va) {
  __shared__ u32 warpTot[8];
  u32 n = va.nBuckets + 2;
  u32 tid = threadIdx.x, lane = tid & 31, wid = tid >> 5;
  u32 base = blockIdx.x * 1024 + tid * 4;
  u32 v[4];
  u32 s = 0;
  for (int j = 0; j < 4; j++) {
    u32 x = (base + j < n) ? A[base + j] : 0;
    s += x;
    v[j] = s;
  }
  u32 incl = warp_incl(s, lane);
  if (lane == 31) warpTot[wid] = incl;
  __syncthreads();
  u32 off = incl - s;
  for (u32 j = 0; j < wid; j++) off += warpTot[j];
  for (int j = 0; j < 4; j++)
    if (base + j < n) A[base + j] = v[j] + off;
  if (tid == 255) blockSums[blockIdx.x] = off + s;
}

// exclusive scan of the block sums (single block of 1024)
extern "C" __global__ void scan_blocks(u32* blockSums, V2Args va) {
  __shared__ u32 warpTot[32];
  u32 nb = va.nBlocks;
  u32 tid = threadIdx.x, lane = tid & 31, wid = tid >> 5;
  u32 per = (nb + 1023) / 1024;
  u32 start = tid * per;
  u32 s = 0;
  for (u32 j = 0; j < per; j++)
    if (start + j < nb) s += blockSums[start + j];
  u32 incl = warp_incl(s, lane);
  if (lane == 31) warpTot[wid] = incl;
  __syncthreads();
  u32 off = incl - s;
  for (u32 j = 0; j < wid; j++) off += warpTot[j];
  for (u32 j = 0; j < per; j++)
    if (start + j < nb) {
      u32 x = blockSums[start + j];
      blockSums[start + j] = off;
      off += x;
    }
}

extern "C" __global__ void scan_add(u32* A, const u32* blockSums, V2Args va) {
  u32 gid = blockIdx.x * blockDim.x + threadIdx.x;
  if (gid < va.nBuckets + 2 && gid >= 1024) A[gid] += blockSums[gid / 1024];
}

// ---- region build (see kernels.metal): pass 1 appends each middle to its region (Q^v2j buckets,
// capacity v2rcap) with its bucket in a parallel u16 array, v2_rscan gives the region starts,
// pass 2 counting-sorts each region (one block) into the usual table layout.  A region overflow
// sets counters[7]; the host rebuilds that batch with count / scan / scatter.
extern "C" __global__ void v2_rzero(u32* regCount, V2Args va, u32* counters) {
  u32 gid = blockIdx.x * blockDim.x + threadIdx.x;
  if (gid < va.nReg) regCount[gid] = 0;
  if (gid == 0) {
    counters[4] = 0;
    counters[8] = 0;  // slot-table overflow area fill
  }
}

extern "C" __global__ void v2_bpart(const u64* b1V, const u64* b2V, const u32* b2Idx, const u32* b2Offs,
                                    u32* regCount, u64* regBuf, unsigned short* regBkt, u32* counters, V2Args va) {
  const Params& p = c_prm;
  u64 gid = (u64)blockIdx.x * blockDim.x + threadIdx.x;
  if (gid >= (u64)va.nB1 * va.subB) return;
  u32 gx, gy;  // b1, lane
  if (va.bmajor) {  // the subB lanes of one b1 adjacent: their reads of the b1's run coalesce
    gx = (u32)(gid / va.subB);
    gy = (u32)(gid - (u64)gx * va.subB);
  } else {
    gy = (u32)(gid / va.nB1);
    gx = (u32)(gid - (u64)gy * va.nB1);
  }
  u64 Qr = p.Qr;
  u64 V1 = b1V[gx];
  u64 lo = va.c0 + Qr - QMOD(QDIV(V1, PRM_R0), PRM_R);  // (c0 - class of V1) mod Q^r; no 64-bit %
  if (lo >= Qr) lo -= Qr;
  u32 rg[4];
  csr_range(b2Offs, Qr, lo, va.ww, rg);
  u64 idxBase = (u64)gx * p.nB2;
  const u32 cap = p.v2rcap;
  u32 over = 0;
  // atomics of V2_BPU appends issued together (see kernels.metal)
  const u32 step = va.subB;
  for (int part = 0; part < 2; part++) {
    u32 i = rg[2 * part] + gy;
    const u32 end = rg[2 * part + 1];
    for (; i + (V2_BPU - 1) * step < end; i += V2_BPU * step) {
      u64 Vu[V2_BPU], ku[V2_BPU], ru[V2_BPU];
      u32 pu[V2_BPU];
#pragma unroll
      for (u32 u = 0; u < V2_BPU; u++) {
        u64 V = V1 + b2V[i + u * step];
        if (V >= PRM_RHO) V -= PRM_RHO;
        Vu[u] = v2_key_entry(V, va.c0, 0, p, ku[u]);  // check digits; the index is added below
        ru[u] = QDIVKS(ku[u], p.v2j, QP_V2J);
      }
#pragma unroll
      for (u32 u = 0; u < V2_BPU; u++) pu[u] = atomicAdd(&regCount[ru[u]], 1u);
#pragma unroll
      for (u32 u = 0; u < V2_BPU; u++) {
        if (pu[u] < cap) {
          u64 o = ru[u] * cap + pu[u];
          regBuf[o] = ((idxBase + b2Idx[i + u * step]) << PRM_V2CB) | Vu[u];
          regBkt[o] = (unsigned short)(ku[u] - QMUL(ru[u], p.v2j));
        } else {
          over++;
        }
      }
    }
    for (; i < end; i += step) {
      u64 V = V1 + b2V[i];
      if (V >= PRM_RHO) V -= PRM_RHO;
      u64 key;
      u64 chk = v2_key_entry(V, va.c0, 0, p, key);
      u64 reg = QDIVKS(key, p.v2j, QP_V2J);
      u32 pos = atomicAdd(&regCount[reg], 1u);
      if (pos < cap) {
        u64 o = reg * cap + pos;
        regBuf[o] = ((idxBase + b2Idx[i]) << PRM_V2CB) | chk;
        regBkt[o] = (unsigned short)(key - QMUL(reg, p.v2j));
      } else {
        over++;
      }
    }
  }
  if (over) atomicAdd(&counters[7], over);
}

// exclusive scan of the (capped) region counts, one block of 1024; A[nBuckets] = total
extern "C" __global__ void v2_rscan(const u32* regCount, u32* regBase, u32* A, V2Args va) {
  const Params& p = c_prm;
  __shared__ u32 warpTot[32];
  const u32 n = va.nReg, cap = p.v2rcap;
  u32 tid = threadIdx.x, lane = tid & 31, wid = tid >> 5;
  const u32 per = (n + 1023) / 1024, start = tid * per;
  u32 s = 0;
  for (u32 j = 0; j < per; j++)
    if (start + j < n) s += UMIN(regCount[start + j], cap);
  u32 incl = warp_incl(s, lane);
  if (lane == 31) warpTot[wid] = incl;
  __syncthreads();
  u32 off = incl - s;
  for (u32 j = 0; j < wid; j++) off += warpTot[j];
  for (u32 j = 0; j < per; j++)
    if (start + j < n) {
      regBase[start + j] = off;
      off += UMIN(regCount[start + j], cap);
    }
  if (tid == 1023) A[va.nBuckets] = off;
}

extern "C" __global__ void v2_bsort(const u32* regCount, const u32* regBase, const u64* regBuf,
                                    const unsigned short* regBkt, u16* off16, u64* ents, V2Args va) {
  const Params& p = c_prm;
  __shared__ u32 H[V2_QJMAX];
  __shared__ u32 warpTot[32];
  const u32 reg = blockIdx.x, tid = threadIdx.x, nt = blockDim.x, lane = tid & 31, wid = tid >> 5;
  const u32 cap = p.v2rcap;
  const u32 qj = (u32)QMUL((u64)1, p.v2j);
  const u32 n = UMIN(regCount[reg], cap);
  const u32 base = regBase[reg];
  const u64* src = regBuf + (u64)reg * cap;
  const unsigned short* bk = regBkt + (u64)reg * cap;
  for (u32 i = tid; i < qj; i += nt) H[i] = 0;
  __syncthreads();
  for (u32 i = tid; i < n; i += nt) atomicAdd(&H[bk[i]], 1u);
  __syncthreads();
  const u32 per = (qj + nt - 1) / nt, start = tid * per;
  u32 s = 0;
  for (u32 j = 0; j < per; j++)
    if (start + j < qj) s += H[start + j];
  u32 incl = warp_incl(s, lane);
  if (lane == 31) warpTot[wid] = incl;
  __syncthreads();
  u32 off = incl - s;
  for (u32 j = 0; j < wid; j++) off += warpTot[j];
  u16* o16 = off16 + (u64)reg * (qj + 1);
  for (u32 j = 0; j < per; j++)
    if (start + j < qj) {
      u32 c = H[start + j];
      o16[start + j] = (u16)off;
      H[start + j] = off;
      off += c;
    }
  if (tid == 0) o16[qj] = (u16)n;
  __syncthreads();
  for (u32 i = tid; i < n; i += nt) {
    u32 pos = atomicAdd(&H[bk[i]], 1u);
    ents[base + pos] = src[i];
  }
}

// Pass 2, slot layout (see V2_SLOTK in core.h and v2_bsort_slots in kernels.metal).
extern "C" __global__ void v2_bsort_slots(const u32* regCount, const u64* regBuf, const unsigned short* regBkt,
                                          u64* slots, u64* ovf, u32* counters, V2Args va) {
  const Params& p = c_prm;
  __shared__ u32 H[V2_QJMAX];
  __shared__ u32 P[V2_QJMAX];
  __shared__ u32 O[V2_QJMAX];
  __shared__ u32 warpTot[32];
  __shared__ u32 ovfBase;
  const u32 reg = blockIdx.x, tid = threadIdx.x, nt = blockDim.x, lane = tid & 31, wid = tid >> 5;
  const u32 cap = p.v2rcap, K = V2_SLOTK;
  const u32 qj = (u32)QMUL((u64)1, p.v2j);
  const u32 n = UMIN(regCount[reg], cap);
  const u64* src = regBuf + (u64)reg * cap;
  const unsigned short* bk = regBkt + (u64)reg * cap;
  const u64 key0 = (u64)reg * qj;
  const u64 lim = (u64)va.nBuckets * K;
  for (u32 i = tid; i < qj; i += nt) {
    H[i] = 0;
    P[i] = 0;
  }
  for (u64 i = tid; i < (u64)qj * K; i += nt)
    if (key0 * K + i < lim) slots[key0 * K + i] = ~0ull;
  __syncthreads();
  for (u32 i = tid; i < n; i += nt) atomicAdd(&H[bk[i]], 1u);
  __syncthreads();
  const u32 per = (qj + nt - 1) / nt, start = tid * per;
  u32 s = 0;
  for (u32 j = 0; j < per; j++)
    if (start + j < qj) {
      u32 c = H[start + j];
      s += c > K ? c - (K - 1) : 0;
    }
  u32 incl = warp_incl(s, lane);
  if (lane == 31) warpTot[wid] = incl;
  __syncthreads();
  u32 off = incl - s;
  for (u32 j = 0; j < wid; j++) off += warpTot[j];
  for (u32 j = 0; j < per; j++)
    if (start + j < qj) {
      u32 c = H[start + j];
      O[start + j] = off;
      off += c > K ? c - (K - 1) : 0;
    }
  if (tid == nt - 1) {
    ovfBase = off ? atomicAdd(&counters[8], off) : 0;
    if (off && ovfBase + off > va.ovfCap) atomicAdd(&counters[7], 1u);
  }
  __syncthreads();
  const u32 ob = ovfBase;
  for (u32 i = tid; i < n; i += nt) {
    u32 b = bk[i];
    u32 c = H[b];
    u32 pos = atomicAdd(&P[b], 1u);
    if (c <= K || pos < K - 1) {
      slots[(key0 + b) * K + pos] = src[i];
    } else {
      u32 o = ob + O[b] + (pos - (K - 1));
      if (o < va.ovfCap) ovf[o] = src[i];
    }
  }
  for (u32 b = tid; b < qj; b += nt) {
    u32 c = H[b];
    if (c > K && (key0 + b) * K < lim)
      slots[(key0 + b) * K + (K - 1)] = (1ull << 63) | ((u64)(ob + O[b]) << 16) | (u64)(c - (K - 1));
  }
}

struct V2GpuSink {
  u32 probes, cands, pre, over;
  u32 pi, ai;
  u32* counters;
  uint4* cbuf;
  u32 ccap;
  // inline fallback when the candidate buffer is full
  const u32* revtab;
  const NumQ* recB1;
  const u32* recB1t;
  const NumQ* midW;
  const NumQ* cenW;
  NumQ* hits;
  u32 hcap;
  const AhiPiece* ahiFull;  // window path: full numbers for the inline fallback
  const NumQ* aloFull;
  __device__ void overflow() { over++; }
  __device__ void emit(NumQ n) {
    u32 i = atomicAdd(&counters[0], 1u);
    if (i < hcap) hits[i] = n;
  }
  __device__ void candidate(NumQ C, u64 idxB) {
    u32 i = atomicAdd(&counters[4], 1u);
    if (i < ccap) {
      cbuf[i] = make_uint4(pi, ai, (u32)(idxB & 0xffffffffu), (u32)(idxB >> 32));
    } else {
      NumQ N = v2_rebuild(C, idxB, c_prm, recB1, midW, cenW);
      if (nq_is_pal(N, c_prm, revtab)) emit(N);
    }
  }
  __device__ void candidate_w(u64 idxB) {  // window path: the node is (pi, ai)
    u32 i = atomicAdd(&counters[4], 1u);
    if (i < ccap) {
      cbuf[i] = make_uint4(pi, ai, (u32)(idxB & 0xffffffffu), (u32)(idxB >> 32));
    } else {
      NumQ N = v2_rebuild(nq_add(ahiFull[pi].C, aloFull[ai], c_prm.rho), idxB, c_prm, recB1, midW, cenW);
      if (nq_is_pal(N, c_prm, revtab)) emit(N);
    }
  }
};

extern "C" __global__ void __launch_bounds__(256, AGEN_MINB) v2_agen(const AhiPiece* ahi, const NumQ* aloC, const u32* aloOffs, const u32* A,
                                   const u64* ents, const u32* revtab, u32* counters, uint4* cbuf,
                                   const NumQ* recB1, const NumQ* midW, NumQ* hits, const NumQ* cenW,
                                   const u64* ahiRb, const u32* recB1t, const u32* regBase, const u16* off16,
                                   const u64* slots, const u64* ovfA,
                                   V2Args va) {
  const Params& p = c_prm;
  V2GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.pre = 0;
  sink.over = 0;
  sink.pi = 0;
  sink.ai = 0;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = va.candCap;
  sink.revtab = revtab;
  sink.recB1 = recB1;
  sink.recB1t = recB1t;
  sink.midW = midW;
  sink.cenW = cenW;
  sink.hits = hits;
  sink.hcap = va.hitCap;
  V2Tab tab;
  tab.A = A;
  tab.regBase = regBase;
  tab.off16 = off16;
  tab.mask = nullptr;
  tab.useMask = 0;
  tab.slots = slots;
  tab.ovf = ovfA;
  tab.useSlots = va.regional && p.v2slots;
  tab.ovfCap = va.ovfCap;
  tab.regional = va.regional;
  tab.qj1 = (u32)QMUL((u64)1, p.v2j) + 1;
  u32 nodes = 0;
  // block (bx, by): pieces bx*256 .. +255, sub-thread by of subA (grid = ceil(nPieces/256) * subA)
  const u32 nbx = (va.nPieces + 255) / 256;
  const u32 by = blockIdx.x / nbx, bx = blockIdx.x - by * nbx;
  const u32 gx = bx * 256 + threadIdx.x, lane = threadIdx.x & 31;
  // This lane's piece: the class base alone decides which outer lower parts (CSR ranges of aloC)
  // pair with it in this batch.
  u32 cnt = 0, a0 = 0, n0 = 0, a2 = 0;
  if (gx < va.nPieces) {
    u64 Qr = p.Qr;
    u64 base = ahiRb[gx] + Qr - va.c0;  // operands < Qr: conditional subtractions, not 64-bit %
    if (base >= Qr) base -= Qr;
    u64 lo = base + Qr - (va.ww - 1);
    if (lo >= Qr) lo -= Qr;
    u32 rg[4];
    csr_range(aloOffs, Qr, lo, va.ww, rg);
    a0 = rg[0];
    n0 = rg[1] - rg[0];
    a2 = rg[2];
    cnt = n0 + (rg[3] - rg[2]);
  }
  // The nodes (piece, outer lower part) of the warp's 32 pieces are dealt round-robin over its
  // lanes (and the subA sub-threads), so every lane does the same number of nodes; the piece of
  // node j is the lane q with pre_q <= j < pre_q + cnt_q (binary search over the lanes).
  const u32 incl = warp_incl(cnt, lane);
  const u32 pre = incl - cnt;
  const u32 total = __shfl_sync(0xffffffffu, incl, 31);
  const u32 first = gx - lane;
  for (u32 j0 = by * 32; j0 < total; j0 += 32 * va.subA) {  // uniform over the warp
    const u32 j = j0 + lane;
    u32 q = 0;
    for (u32 step = 16; step > 0; step >>= 1)
      if (__shfl_sync(0xffffffffu, pre, q + step) <= j) q += step;
    const u32 off = j - __shfl_sync(0xffffffffu, pre, q);
    const u32 qa0 = __shfl_sync(0xffffffffu, a0, q), qn0 = __shfl_sync(0xffffffffu, n0, q),
              qa2 = __shfl_sync(0xffffffffu, a2, q);
    if (j < total) {
      const u32 pi = first + q, i = off < qn0 ? qa0 + off : qa2 + (off - qn0);
      const AhiPiece& pc = ahi[pi];
      NumQ C = nq_add(pc.C, aloC[i], PRM_RHO);
      sink.pi = pi;
      sink.ai = i;
      nodes++;
      v2_node(C, pc.a, pc.b, pc.seg, va.c0, p, revtab, tab, ents, sink);
    }
  }
  u32 nd = warp_sum(nodes);
  u32 pr = warp_sum(sink.probes);
  u32 ca = warp_sum(sink.cands);
  u32 ov = warp_sum(sink.over);
  u32 pf = warp_sum(sink.pre);
  if ((threadIdx.x & 31) == 0) {
    atomicAdd(&counters[5], nd);
    atomicAdd(&counters[6], pf);
    atomicAdd(&counters[1], pr);
    atomicAdd(&counters[2], ca);
    if (ov) atomicAdd(&counters[3], ov);
  }
}

// Window-path variant of v2_agen (see AhiWin in core.h).
extern "C" __global__ void __launch_bounds__(256, AGEN_MINB) v2_agenw(const AhiPiece* ahi, const NumQ* aloC, const u32* aloOffs, const u32* A,
                                   const u64* ents, const u32* revtab, u32* counters, uint4* cbuf,
                                   const NumQ* recB1, const NumQ* midW, NumQ* hits, const NumQ* cenW,
                                   const u64* ahiRb, const u32* recB1t, const u32* regBase, const u16* off16,
                                   const u64* slots, const u64* ovfA,
                                   const AhiWin* ahiW, const u64* aloW, const u64* aloLo, V2Args va) {
  const Params& p = c_prm;
  V2GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.pre = 0;
  sink.over = 0;
  sink.pi = 0;
  sink.ai = 0;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = va.candCap;
  sink.revtab = revtab;
  sink.recB1 = recB1;
  sink.recB1t = recB1t;
  sink.midW = midW;
  sink.cenW = cenW;
  sink.hits = hits;
  sink.hcap = va.hitCap;
  sink.ahiFull = ahi;
  sink.aloFull = aloC;
  V2Tab tab;
  tab.A = A;
  tab.regBase = regBase;
  tab.off16 = off16;
  tab.mask = nullptr;
  tab.useMask = 0;
  tab.slots = slots;
  tab.ovf = ovfA;
  tab.useSlots = va.regional && p.v2slots;
  tab.ovfCap = va.ovfCap;
  tab.regional = va.regional;
  tab.qj1 = (u32)QMUL((u64)1, p.v2j) + 1;
  u32 nodes = 0;
  // block (bx, by): pieces bx*256 .. +255, sub-thread by of subA (grid = ceil(nPieces/256) * subA)
  const u32 nbx = (va.nPieces + 255) / 256;
  const u32 by = blockIdx.x / nbx, bx = blockIdx.x - by * nbx;
  const u32 gx = bx * 256 + threadIdx.x, lane = threadIdx.x & 31;
  // This lane's piece: the class base alone decides which outer lower parts (CSR ranges of aloC)
  // pair with it in this batch.
  u32 cnt = 0, a0 = 0, n0 = 0, a2 = 0;
  if (gx < va.nPieces) {
    u64 Qr = p.Qr;
    u64 base = ahiRb[gx] + Qr - va.c0;  // operands < Qr: conditional subtractions, not 64-bit %
    if (base >= Qr) base -= Qr;
    u64 lo = base + Qr - (va.ww - 1);
    if (lo >= Qr) lo -= Qr;
    u32 rg[4];
    csr_range(aloOffs, Qr, lo, va.ww, rg);
    a0 = rg[0];
    n0 = rg[1] - rg[0];
    a2 = rg[2];
    cnt = n0 + (rg[3] - rg[2]);
  }
  // The nodes (piece, outer lower part) of the warp's 32 pieces are dealt round-robin over its
  // lanes (and the subA sub-threads), so every lane does the same number of nodes; the piece of
  // node j is the lane q with pre_q <= j < pre_q + cnt_q (binary search over the lanes).
  const u32 incl = warp_incl(cnt, lane);
  const u32 pre = incl - cnt;
  const u32 total = __shfl_sync(0xffffffffu, incl, 31);
  const u32 first = gx - lane;
  for (u32 j0 = by * 32; j0 < total; j0 += 32 * va.subA) {  // uniform over the warp
    const u32 j = j0 + lane;
    u32 q = 0;
    for (u32 step = 16; step > 0; step >>= 1)
      if (__shfl_sync(0xffffffffu, pre, q + step) <= j) q += step;
    const u32 off = j - __shfl_sync(0xffffffffu, pre, q);
    const u32 qa0 = __shfl_sync(0xffffffffu, a0, q), qn0 = __shfl_sync(0xffffffffu, n0, q),
              qa2 = __shfl_sync(0xffffffffu, a2, q);
    if (j < total) {
      const u32 pi = first + q, i = off < qn0 ? qa0 + off : qa2 + (off - qn0);
      const AhiWin& pw = ahiW[pi];
      const u64 X = pw.W + aloW[(u64)p.seg[pw.seg].wslot * va.nAlo + i];
      u64 Clow = pw.lo + aloLo[i];
      if (Clow >= PRM_RHO) Clow -= PRM_RHO;
      sink.pi = pi;
      sink.ai = i;
      nodes++;
      v2_node_w(X, Clow, pw.PL, pw.PH, pw.seg, va.c0, p, revtab, tab, ents, sink);
    }
  }
  u32 nd = warp_sum(nodes);
  u32 pr = warp_sum(sink.probes);
  u32 ca = warp_sum(sink.cands);
  u32 ov = warp_sum(sink.over);
  u32 pf = warp_sum(sink.pre);
  if ((threadIdx.x & 31) == 0) {
    atomicAdd(&counters[5], nd);
    atomicAdd(&counters[6], pf);
    atomicAdd(&counters[1], pr);
    atomicAdd(&counters[2], ca);
    if (ov) atomicAdd(&counters[3], ov);
  }
}

extern "C" __global__ void v2_check(const AhiPiece* ahi, const NumQ* aloC, const u32* revtab, u32* counters,
                                    const uint4* cbuf, const NumQ* recB1, const NumQ* midW, NumQ* hits,
                                    const NumQ* cenW, V2Args va) {
  const Params& p = c_prm;
  u32 n = UMIN(counters[4], va.candCap);
  for (u32 i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x) {
    uint4 c = cbuf[i];
    u64 idxB = (u64)c.z | ((u64)c.w << 32);
    NumQ N = v2_rebuild(nq_add(ahi[c.x].C, aloC[c.y], PRM_RHO), idxB, c_prm, recB1, midW, cenW);
    if (nq_is_pal(N, c_prm, revtab)) {
      u32 j = atomicAdd(&counters[0], 1u);
      if (j < va.hitCap) hits[j] = N;
    }
  }
}
