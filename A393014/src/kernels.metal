// kernels.metal - GPU node enumeration; the per-node logic is shared with the CPU (core.h).
// The host prepends SPEC_* #defines (constants of the current search) before compiling.
#include "core.h"

struct KArgs {
  uint nSuffix;
  uint nPrefix;
  uint hitCap;
  uint candCap;
};

// counters: [0] hits  [1] probes  [2] candidates  [3] overflow pieces  [4] deferred candidates
struct GpuSink {
  uint probes;
  uint cands;
  uint x, y;
  device atomic_uint* counters;
  device uint* cbuf;
  uint ccap;
  constant Params* p;
  device const uint* revtab;
  device const NumQ* recHi;
  device const NumQ* recLo;
  device NumQ* hits;
  uint hcap;
  void emit(NumQ n) {
    uint i = atomic_fetch_add_explicit(&counters[0], 1u, memory_order_relaxed);
    if (i < hcap) hits[i] = n;
  }
  // defer the full test to check_cands (no divergence here); test inline if the buffer is full
  void candidate(NumQ C, uint idx) {
    uint i = atomic_fetch_add_explicit(&counters[4], 1u, memory_order_relaxed);
    if (i < ccap) {
      cbuf[3 * i] = x;
      cbuf[3 * i + 1] = y;
      cbuf[3 * i + 2] = idx;
    } else {
      check_candidate(C, idx, *p, revtab, recHi, recLo, *this);
    }
  }
};

// node_requests() hands every prepared piece to add(); on the GPU we probe immediately.
struct GpuOut {
  constant Params* p;
  device const uint* offs;
  device const ulong* ents;
  NumQ C;
  thread GpuSink* sink;
  uint over;
  void add(ProbeReq rq) {
    if (rq.flag == 2) {
      over++;
      return;
    }
    run_probe(rq, C, *p, offs, ents, *sink);
  }
};

kernel void search_nodes(constant Params& p [[buffer(0)]],
                         device const NumQ* prefixes [[buffer(1)]],
                         device const NumQ* suffix [[buffer(2)]],
                         device const uint* revtab [[buffer(3)]],
                         device const uint* offs [[buffer(4)]],
                         device const ulong* ents [[buffer(5)]],
                         device const NumQ* recHi [[buffer(6)]],
                         device const NumQ* recLo [[buffer(7)]],
                         device atomic_uint* counters [[buffer(8)]],
                         device NumQ* hits [[buffer(9)]],
                         constant KArgs& ka [[buffer(10)]],
                         device uint* cbuf [[buffer(11)]],
                         uint2 gid [[thread_position_in_grid]],
                         uint lane [[thread_index_in_simdgroup]]) {
  GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.x = gid.x;
  sink.y = gid.y;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = ka.candCap;
  sink.p = &p;
  sink.revtab = revtab;
  sink.recHi = recHi;
  sink.recLo = recLo;
  sink.hits = hits;
  sink.hcap = ka.hitCap;
  uint over = 0;
  if (gid.x < ka.nSuffix && gid.y < ka.nPrefix) {
    GpuOut out;
    out.p = &p;
    out.offs = offs;
    out.ents = ents;
    out.C = nq_add(prefixes[gid.y], suffix[gid.x], PRM_RHO);
    out.sink = &sink;
    out.over = 0;
    node_requests(out.C, p, revtab, out);
    over = out.over;
  }
  uint pr = simd_sum(sink.probes);
  uint ca = simd_sum(sink.cands);
  uint ov = simd_sum(over);
  if (lane == 0) {
    atomic_fetch_add_explicit(&counters[1], pr, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[2], ca, memory_order_relaxed);
    if (ov) atomic_fetch_add_explicit(&counters[3], ov, memory_order_relaxed);
  }
}

// indirect dispatch size for check_cands
kernel void prep_indirect(device const uint* counters [[buffer(0)]], device uint* ind [[buffer(1)]],
                          constant KArgs& ka [[buffer(2)]]) {
  uint n = min(counters[4], ka.candCap);
  ind[0] = (n + 255) / 256;
  ind[1] = 1;
  ind[2] = 1;
}

struct CandSink {
  device atomic_uint* counters;
  device NumQ* hits;
  uint hcap;
  void emit(NumQ n) {
    uint i = atomic_fetch_add_explicit(&counters[0], 1u, memory_order_relaxed);
    if (i < hcap) hits[i] = n;
  }
};

kernel void check_cands(constant Params& p [[buffer(0)]],
                        device const NumQ* prefixes [[buffer(1)]],
                        device const NumQ* suffix [[buffer(2)]],
                        device const uint* revtab [[buffer(3)]],
                        device const NumQ* recHi [[buffer(6)]],
                        device const NumQ* recLo [[buffer(7)]],
                        device atomic_uint* counters [[buffer(8)]],
                        device NumQ* hits [[buffer(9)]],
                        constant KArgs& ka [[buffer(10)]],
                        device const uint* cbuf [[buffer(11)]],
                        uint gid [[thread_position_in_grid]]) {
  uint n = min(atomic_load_explicit(&counters[4], memory_order_relaxed), ka.candCap);
  if (gid >= n) return;
  uint x = cbuf[3 * gid], y = cbuf[3 * gid + 1], idx = cbuf[3 * gid + 2];
  NumQ C = nq_add(prefixes[y], suffix[x], PRM_RHO);
  CandSink cs;
  cs.counters = counters;
  cs.hits = hits;
  cs.hcap = ka.hitCap;
  check_candidate(C, idx, p, revtab, recHi, recLo, cs);
}

// Host/device struct layout check.
kernel void layout_check(device uint* out [[buffer(0)]], constant Params& p [[buffer(1)]]) {
  out[0] = sizeof(Params);
  out[1] = sizeof(SegInfo);
  out[2] = sizeof(NumQ);
  out[3] = sizeof(FastDiv);
  out[4] = p.Q;
  out[5] = p.seg[1].LQ;
  out[6] = (uint)(p.qpow[3] & 0xffffffffu);
  out[7] = p.centerDig[1];
  out[8] = (uint)(p.Wmax.l[1] & 0xffffffffu);
  out[9] = p.recLoN;
}

// =============================================================================================
// v2 kernels (class-partitioned search).  Batch table layout: A[0..nBuckets+2), counts are added
// at A[key+2], an inclusive scan makes A[key+1] the start of bucket key, the scatter advances
// A[key+1] to the end of bucket key; afterwards bucket key = [A[key], A[key+1]).
// =============================================================================================
struct V2Args {
  ulong c0;        // first class of the batch
  uint ww;         // classes in this batch
  uint nBuckets;   // w * Q^tp
  uint nB1, subB;  // B1 threads x sub-threads per b1
  uint nPieces, subA;
  uint hitCap, candCap;
  uint nBlocks;    // scan blocks of 1024
  uint nAlo;       // outer lower parts (v2_agen2 threads)
  uint nReg;       // region build: regions of Q^v2j buckets
  uint regional;   // 1: this batch was region-built (bucket ranges from regBase + off16)
  uint ovfCap;     // slot table: size of the overflow area
  uint bmajor;     // pass 1: lanes of one b1 adjacent (gid = b1 * subB + lane)
};

kernel void v2_zero(device uint* A [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                    device atomic_uint* counters [[buffer(2)]], uint gid [[thread_position_in_grid]]) {
  if (gid < va.nBuckets + 2) A[gid] = 0;
  if (gid == 0) atomic_store_explicit(&counters[4], 0u, memory_order_relaxed);
}

// cyclic residue range [lo, lo+w) of a CSR keyed by x mod Qr
inline void csr_range(device const uint* offs, ulong Qr, ulong lo, ulong w, thread uint* r) {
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

kernel void v2_bgen(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                    device const ulong* b1V [[buffer(2)]], device const ulong* b2V [[buffer(3)]],
                    device const uint* b2Idx [[buffer(4)]], device const uint* b2Offs [[buffer(5)]],
                    device atomic_uint* A [[buffer(6)]], device ulong* ents [[buffer(7)]],
                    constant uint& scatter [[buffer(8)]], uint2 gid [[thread_position_in_grid]]) {
  if (gid.x >= va.nB1 || gid.y >= va.subB) return;
  ulong Qr = p.Qr;
  ulong V1 = b1V[gid.x];
  ulong lo = va.c0 + Qr - QMOD(QDIV(V1, PRM_R0), PRM_R);  // (c0 - class of V1) mod Q^r; no 64-bit %
  if (lo >= Qr) lo -= Qr;
  uint rg[4];
  csr_range(b2Offs, Qr, lo, va.ww, rg);
  ulong idxBase = (ulong)gid.x * p.nB2;
  for (int part = 0; part < 2; part++)
    for (uint i = rg[2 * part] + gid.y; i < rg[2 * part + 1]; i += va.subB) {
      ulong V = V1 + b2V[i];
      if (V >= PRM_RHO) V -= PRM_RHO;
      uint key = (uint)v2_key(V, va.c0, p);
      if (scatter) {
        uint pos = atomic_fetch_add_explicit(&A[key + 1], 1u, memory_order_relaxed);
        ents[pos] = v2_entry(V, idxBase + b2Idx[i], p);
      } else {
        atomic_fetch_add_explicit(&A[key + 2], 1u, memory_order_relaxed);
      }
    }
}

// inclusive scan, 1024 elements per threadgroup of 256 threads
kernel void scan_local(device uint* A [[buffer(0)]], device uint* blockSums [[buffer(1)]],
                       constant V2Args& va [[buffer(2)]], uint tid [[thread_index_in_threadgroup]],
                       uint tg [[threadgroup_position_in_grid]], uint lane [[thread_index_in_simdgroup]],
                       uint sg [[simdgroup_index_in_threadgroup]]) {
  threadgroup uint simdTot[8];
  uint n = va.nBuckets + 2;
  uint base = tg * 1024 + tid * 4;
  uint v[4];
  uint s = 0;
  for (int j = 0; j < 4; j++) {
    uint x = (base + j < n) ? A[base + j] : 0;
    s += x;
    v[j] = s;
  }
  uint ex = simd_prefix_exclusive_sum(s);
  if (lane == 31) simdTot[sg] = ex + s;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint off = 0;
  for (uint j = 0; j < sg; j++) off += simdTot[j];
  off += ex;
  for (int j = 0; j < 4; j++)
    if (base + j < n) A[base + j] = v[j] + off;
  if (tid == 255) blockSums[tg] = off + s;
}

// exclusive scan of the block sums (single threadgroup of 1024)
kernel void scan_blocks(device uint* blockSums [[buffer(1)]], constant V2Args& va [[buffer(2)]],
                        uint tid [[thread_index_in_threadgroup]], uint lane [[thread_index_in_simdgroup]],
                        uint sg [[simdgroup_index_in_threadgroup]]) {
  threadgroup uint simdTot[32];
  uint nb = va.nBlocks;
  uint per = (nb + 1023) / 1024;
  uint start = tid * per;
  uint s = 0;
  for (uint j = 0; j < per; j++)
    if (start + j < nb) s += blockSums[start + j];
  uint ex = simd_prefix_exclusive_sum(s);
  if (lane == 31) simdTot[sg] = ex + s;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint off = 0;
  for (uint j = 0; j < sg; j++) off += simdTot[j];
  off += ex;
  for (uint j = 0; j < per; j++)
    if (start + j < nb) {
      uint x = blockSums[start + j];
      blockSums[start + j] = off;
      off += x;
    }
}

kernel void scan_add(device uint* A [[buffer(0)]], device const uint* blockSums [[buffer(1)]],
                     constant V2Args& va [[buffer(2)]], uint gid [[thread_position_in_grid]]) {
  if (gid < va.nBuckets + 2 && gid >= 1024) A[gid] += blockSums[gid / 1024];
}

// ---- region build ---------------------------------------------------------------------------
// Pass 1 (v2_bpart) appends every middle of the batch to its region (Q^v2j consecutive buckets) at
// a fixed capacity of v2rcap entries per region, with its bucket inside the region in a parallel
// u16 array.  v2_rscan turns the region counts into region starts, and pass 2 (v2_bsort, one
// threadgroup per region) counting-sorts each region by bucket and writes it out: the same table as
// count / scan / scatter (bucket key = [A[key], A[key+1])), built from streaming and cache-local
// writes instead of random ones.  A region that overflows sets counters[7]; the host then
// rebuilds that batch the old way.
kernel void v2_rzero(device uint* regCount [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                     device atomic_uint* counters [[buffer(2)]], uint gid [[thread_position_in_grid]]) {
  if (gid < va.nReg) regCount[gid] = 0;
  if (gid == 0) {
    atomic_store_explicit(&counters[4], 0u, memory_order_relaxed);
    atomic_store_explicit(&counters[8], 0u, memory_order_relaxed);  // slot-table overflow area fill
  }
}

kernel void v2_bpart(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                     device const ulong* b1V [[buffer(2)]], device const ulong* b2V [[buffer(3)]],
                     device const uint* b2Idx [[buffer(4)]], device const uint* b2Offs [[buffer(5)]],
                     device atomic_uint* regCount [[buffer(6)]], device ulong* regBuf [[buffer(7)]],
                     device atomic_uint* counters [[buffer(8)]], device ushort* regBkt [[buffer(9)]],
                     uint2 gid [[thread_position_in_grid]]) {
  const uint bx = va.bmajor ? gid.y : gid.x, by = va.bmajor ? gid.x : gid.y;  // b1, lane (see bmajor)
  if (bx >= va.nB1 || by >= va.subB) return;
  ulong Qr = p.Qr;
  ulong V1 = b1V[bx];
  ulong lo = va.c0 + Qr - QMOD(QDIV(V1, PRM_R0), PRM_R);  // (c0 - class of V1) mod Q^r; no 64-bit %
  if (lo >= Qr) lo -= Qr;
  uint rg[4];
  csr_range(b2Offs, Qr, lo, va.ww, rg);
  ulong idxBase = (ulong)bx * p.nB2;
  const uint cap = p.v2rcap;
  uint over = 0;
  // Each append waits for its atomic's result, so a thread issues V2_BPU appends' atomics back to
  // back before writing any of them: their latencies overlap.
  const uint step = va.subB;
  for (int part = 0; part < 2; part++) {
    uint i = rg[2 * part] + by;
    const uint end = rg[2 * part + 1];
    for (; i + (V2_BPU - 1) * step < end; i += V2_BPU * step) {
      ulong Vu[V2_BPU], ku[V2_BPU], ru[V2_BPU];
      uint pu[V2_BPU];
      for (uint u = 0; u < V2_BPU; u++) {
        ulong V = V1 + b2V[i + u * step];
        if (V >= PRM_RHO) V -= PRM_RHO;
        Vu[u] = v2_key_entry(V, va.c0, 0, p, ku[u]);  // check digits; the index is added below
        ru[u] = QDIVKS(ku[u], p.v2j, QP_V2J);
      }
      for (uint u = 0; u < V2_BPU; u++) pu[u] = atomic_fetch_add_explicit(&regCount[ru[u]], 1u, memory_order_relaxed);
      for (uint u = 0; u < V2_BPU; u++) {
        if (pu[u] < cap) {
          ulong o = ru[u] * cap + pu[u];
          regBuf[o] = ((idxBase + b2Idx[i + u * step]) << PRM_V2CB) | Vu[u];
          regBkt[o] = (ushort)(ku[u] - QMUL(ru[u], p.v2j));
        } else {
          over++;
        }
      }
    }
    for (; i < end; i += step) {
      ulong V = V1 + b2V[i];
      if (V >= PRM_RHO) V -= PRM_RHO;
      ulong key;
      ulong chk = v2_key_entry(V, va.c0, 0, p, key);
      ulong reg = QDIVKS(key, p.v2j, QP_V2J);
      uint pos = atomic_fetch_add_explicit(&regCount[reg], 1u, memory_order_relaxed);
      if (pos < cap) {
        ulong o = reg * cap + pos;
        regBuf[o] = ((idxBase + b2Idx[i]) << PRM_V2CB) | chk;
        regBkt[o] = (ushort)(key - QMUL(reg, p.v2j));
      } else {
        over++;
      }
    }
  }
  if (over) atomic_fetch_add_explicit(&counters[7], over, memory_order_relaxed);
}

// exclusive scan of the (capped) region counts, one threadgroup of 1024; A[nBuckets] = total
kernel void v2_rscan(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                     device const uint* regCount [[buffer(2)]], device uint* regBase [[buffer(3)]],
                     device uint* A [[buffer(4)]], uint tid [[thread_index_in_threadgroup]],
                     uint lane [[thread_index_in_simdgroup]], uint sg [[simdgroup_index_in_threadgroup]]) {
  threadgroup uint simdTot[32];
  const uint n = va.nReg, cap = p.v2rcap;
  const uint per = (n + 1023) / 1024, start = tid * per;
  uint s = 0;
  for (uint j = 0; j < per; j++)
    if (start + j < n) s += min(regCount[start + j], cap);
  uint ex = simd_prefix_exclusive_sum(s);
  if (lane == 31) simdTot[sg] = ex + s;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint off = ex;
  for (uint j = 0; j < sg; j++) off += simdTot[j];
  for (uint j = 0; j < per; j++)
    if (start + j < n) {
      regBase[start + j] = off;
      off += min(regCount[start + j], cap);
    }
  if (tid == 1023) A[va.nBuckets] = off;
}

kernel void v2_bsort(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                     device const uint* regCount [[buffer(2)]], device const uint* regBase [[buffer(3)]],
                     device const ulong* regBuf [[buffer(4)]], device ushort* off16 [[buffer(5)]],
                     device ulong* ents [[buffer(6)]], device const ushort* regBkt [[buffer(7)]],
                     device uchar* mask8 [[buffer(8)]],
                     uint reg [[threadgroup_position_in_grid]], uint tid [[thread_index_in_threadgroup]],
                     uint nt [[threads_per_threadgroup]], uint lane [[thread_index_in_simdgroup]],
                     uint sg [[simdgroup_index_in_threadgroup]]) {
  threadgroup atomic_uint H[V2_QJMAX];
  threadgroup atomic_uint M[V2_QJMAX];  // bucket masks
  threadgroup uint simdTot[32];
  const uint cap = p.v2rcap;
  const uint qj = (uint)QMUL((ulong)1, p.v2j);
  const uint n = min(regCount[reg], cap);
  const uint base = regBase[reg];
  device const ulong* src = regBuf + (ulong)reg * cap;
  device const ushort* bk = regBkt + (ulong)reg * cap;
  for (uint i = tid; i < qj; i += nt) {
    atomic_store_explicit(&H[i], 0u, memory_order_relaxed);
    atomic_store_explicit(&M[i], 0u, memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint i = tid; i < n; i += nt) {
    atomic_fetch_add_explicit(&H[bk[i]], 1u, memory_order_relaxed);
    if (p.v2mq)
      atomic_fetch_or_explicit(&M[bk[i]], 1u << (uint)QMOD(V2_CHK(src[i]), p.v2mq), memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  // exclusive scan of the bucket counts -> bucket offsets in the region (off16) and running
  // write positions (H)
  const uint per = (qj + nt - 1) / nt, start = tid * per;
  uint s = 0;
  for (uint j = 0; j < per; j++)
    if (start + j < qj) s += atomic_load_explicit(&H[start + j], memory_order_relaxed);
  uint ex = simd_prefix_exclusive_sum(s);
  if (lane == 31) simdTot[sg] = ex + s;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint off = ex;
  for (uint j = 0; j < sg; j++) off += simdTot[j];
  device ushort* o16 = off16 + (ulong)reg * (qj + 1);
  for (uint j = 0; j < per; j++)
    if (start + j < qj) {
      uint c = atomic_load_explicit(&H[start + j], memory_order_relaxed);
      o16[start + j] = (ushort)off;
      if (p.v2mq && (ulong)reg * qj + start + j < va.nBuckets)
        mask8[(ulong)reg * qj + start + j] = (uchar)atomic_load_explicit(&M[start + j], memory_order_relaxed);
      atomic_store_explicit(&H[start + j], off, memory_order_relaxed);
      off += c;
    }
  if (tid == 0) o16[qj] = (ushort)n;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint i = tid; i < n; i += nt) {
    uint pos = atomic_fetch_add_explicit(&H[bk[i]], 1u, memory_order_relaxed);
    ents[base + pos] = src[i];
  }
}

// Pass 2, slot layout (see V2_SLOTK in core.h): one threadgroup per region writes its buckets'
// lines.  Overflow beyond V2_SLOTK entries goes to the batch's overflow area (counters[8] = fill,
// va.ovfCap = size); running out of it flags counters[7] like a region overflow.
kernel void v2_bsort_slots(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                           device const uint* regCount [[buffer(2)]], device const ulong* regBuf [[buffer(4)]],
                           device ulong* slots [[buffer(5)]], device ulong* ovf [[buffer(6)]],
                           device const ushort* regBkt [[buffer(7)]], device atomic_uint* counters [[buffer(8)]],
                           uint reg [[threadgroup_position_in_grid]], uint tid [[thread_index_in_threadgroup]],
                           uint nt [[threads_per_threadgroup]], uint lane [[thread_index_in_simdgroup]],
                           uint sg [[simdgroup_index_in_threadgroup]]) {
  threadgroup atomic_uint H[V2_QJMAX];  // entries per bucket
  threadgroup atomic_uint P[V2_QJMAX];  // running positions
  threadgroup uint O[V2_QJMAX];         // overflow offset of each bucket inside the region's share
  threadgroup uint simdTot[32];
  threadgroup uint ovfBase;
  const uint cap = p.v2rcap, K = V2_SLOTK;
  const uint qj = (uint)QMUL((ulong)1, p.v2j);
  const uint n = min(regCount[reg], cap);
  device const ulong* src = regBuf + (ulong)reg * cap;
  device const ushort* bk = regBkt + (ulong)reg * cap;
  const ulong key0 = (ulong)reg * qj;
  const ulong lim = (ulong)va.nBuckets * K;  // the last region may reach past the table
  for (uint i = tid; i < qj; i += nt) {
    atomic_store_explicit(&H[i], 0u, memory_order_relaxed);
    atomic_store_explicit(&P[i], 0u, memory_order_relaxed);
  }
  for (ulong i = tid; i < (ulong)qj * K; i += nt)
    if (key0 * K + i < lim) slots[key0 * K + i] = ~0ul;
  threadgroup_barrier(mem_flags::mem_threadgroup | mem_flags::mem_device);
  for (uint i = tid; i < n; i += nt) atomic_fetch_add_explicit(&H[bk[i]], 1u, memory_order_relaxed);
  threadgroup_barrier(mem_flags::mem_threadgroup);
  // exclusive scan of the overflow counts (c > K: c - (K - 1) entries leave the line)
  const uint per = (qj + nt - 1) / nt, start = tid * per;
  uint s = 0;
  for (uint j = 0; j < per; j++)
    if (start + j < qj) {
      uint c = atomic_load_explicit(&H[start + j], memory_order_relaxed);
      s += c > K ? c - (K - 1) : 0;
    }
  uint ex = simd_prefix_exclusive_sum(s);
  if (lane == 31) simdTot[sg] = ex + s;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint off = ex;
  for (uint j = 0; j < sg; j++) off += simdTot[j];
  for (uint j = 0; j < per; j++)
    if (start + j < qj) {
      uint c = atomic_load_explicit(&H[start + j], memory_order_relaxed);
      O[start + j] = off;
      off += c > K ? c - (K - 1) : 0;
    }
  if (tid == nt - 1) ovfBase = off ? atomic_fetch_add_explicit(&counters[8], off, memory_order_relaxed) : 0;
  if (tid == nt - 1 && off && ovfBase + off > va.ovfCap) atomic_fetch_add_explicit(&counters[7], 1u, memory_order_relaxed);
  threadgroup_barrier(mem_flags::mem_threadgroup);
  const uint ob = ovfBase;
  for (uint i = tid; i < n; i += nt) {
    uint b = bk[i];
    uint c = atomic_load_explicit(&H[b], memory_order_relaxed);
    uint pos = atomic_fetch_add_explicit(&P[b], 1u, memory_order_relaxed);
    if (c <= K || pos < K - 1) {
      slots[(key0 + b) * K + pos] = src[i];
    } else {
      uint o = ob + O[b] + (pos - (K - 1));
      if (o < va.ovfCap) ovf[o] = src[i];
    }
  }
  for (uint b = tid; b < qj; b += nt) {
    uint c = atomic_load_explicit(&H[b], memory_order_relaxed);
    if (c > K && (key0 + b) * K < lim)
      slots[(key0 + b) * K + (K - 1)] = (1ul << 63) | ((ulong)(ob + O[b]) << 16) | (ulong)(c - (K - 1));
  }
}

struct V2GpuSink {
  uint probes, cands, pre, over;
  uint pi, ai;
  device atomic_uint* counters;
  device uint4* cbuf;
  uint ccap;
  // inline fallback when the candidate buffer is full
  constant Params* p;
  device const uint* revtab;
  device const NumQ* recB1;
  device const uint* recB1t;
  device const NumQ* midW;
  device const NumQ* cenW;
  device NumQ* hits;
  uint hcap;
  device const AhiPiece* ahiFull;  // window path: full numbers for the inline fallback
  device const NumQ* aloFull;
  void overflow() { over++; }
  void emit(NumQ n) {
    uint i = atomic_fetch_add_explicit(&counters[0], 1u, memory_order_relaxed);
    if (i < hcap) hits[i] = n;
  }
  void candidate(NumQ C, ulong idxB) {
    uint i = atomic_fetch_add_explicit(&counters[4], 1u, memory_order_relaxed);
    if (i < ccap) {
      cbuf[i] = uint4(pi, ai, (uint)(idxB & 0xffffffffu), (uint)(idxB >> 32));
    } else {
      NumQ N = v2_rebuild(C, idxB, *p, recB1, midW, cenW);
      if (nq_is_pal(N, *p, revtab)) emit(N);
    }
  }
  void candidate_w(ulong idxB) {  // window path: the node is (pi, ai)
    uint i = atomic_fetch_add_explicit(&counters[4], 1u, memory_order_relaxed);
    if (i < ccap) {
      cbuf[i] = uint4(pi, ai, (uint)(idxB & 0xffffffffu), (uint)(idxB >> 32));
    } else {
      NumQ N = v2_rebuild(nq_add(ahiFull[pi].C, aloFull[ai], p->rho), idxB, *p, recB1, midW, cenW);
      if (nq_is_pal(N, *p, revtab)) emit(N);
    }
  }
};

kernel void v2_agen(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                    device const AhiPiece* ahi [[buffer(2)]], device const NumQ* aloC [[buffer(3)]],
                    device const uint* aloOffs [[buffer(4)]], device const uint* A [[buffer(5)]],
                    device const ulong* ents [[buffer(6)]], device const uint* revtab [[buffer(7)]],
                    device atomic_uint* counters [[buffer(8)]], device uint4* cbuf [[buffer(9)]],
                    device const NumQ* recB1 [[buffer(10)]], device const NumQ* midW [[buffer(11)]],
                    device NumQ* hits [[buffer(12)]], device const NumQ* cenW [[buffer(14)]],
                    device const ulong* ahiRb [[buffer(15)]],
                    device const uint* recB1t [[buffer(16)]],
                    device const uint* regBase [[buffer(17)]], device const ushort* off16 [[buffer(18)]],
                    device const uchar* mask8 [[buffer(22)]], device const ulong* slots [[buffer(23)]],
                    device const ulong* ovfA [[buffer(24)]],
                    uint2 gid [[thread_position_in_grid]], uint lane [[thread_index_in_simdgroup]]) {
  V2GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.pre = 0;
  sink.over = 0;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = va.candCap;
  sink.p = &p;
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
  tab.mask = mask8;
  tab.useMask = va.regional && p.v2mq;
  tab.slots = slots;
  tab.ovf = ovfA;
  tab.useSlots = va.regional && p.v2slots;
  tab.ovfCap = va.ovfCap;
  tab.regional = va.regional;
  tab.qj1 = (uint)QMUL((ulong)1, p.v2j) + 1;
  uint nodes = 0;
  // This lane's piece: the class base alone decides which outer lower parts (CSR ranges of aloC)
  // pair with it in this batch.
  uint cnt = 0, a0 = 0, n0 = 0, a2 = 0;
  if (gid.x < va.nPieces) {
    ulong Qr = p.Qr;
    ulong base = ahiRb[gid.x] + Qr - va.c0;  // operands < Qr: conditional subtractions, not 64-bit %
    if (base >= Qr) base -= Qr;
    ulong lo = base + Qr - (va.ww - 1);
    if (lo >= Qr) lo -= Qr;
    uint rg[4];
    csr_range(aloOffs, Qr, lo, va.ww, rg);
    a0 = rg[0];
    n0 = rg[1] - rg[0];
    a2 = rg[2];
    cnt = n0 + (rg[3] - rg[2]);
  }
  // The nodes (piece, outer lower part) of the SIMD group's 32 pieces are dealt round-robin over
  // its lanes (and the subA sub-threads), so every lane does the same number of nodes; the
  // piece of node j is the lane q with pre_q <= j < pre_q + cnt_q (binary search over the lanes).
  const uint pre = simd_prefix_exclusive_sum(cnt);
  const uint total = simd_broadcast(pre + cnt, (ushort)31);
  const uint first = gid.x - lane;
  for (uint j0 = gid.y * 32; j0 < total; j0 += 32 * va.subA) {  // uniform over the SIMD group
    const uint j = j0 + lane;
    uint q = 0;
    for (uint step = 16; step > 0; step >>= 1)
      if (simd_shuffle(pre, (ushort)(q + step)) <= j) q += step;
    const uint off = j - simd_shuffle(pre, (ushort)q);
    const uint qa0 = simd_shuffle(a0, (ushort)q), qn0 = simd_shuffle(n0, (ushort)q), qa2 = simd_shuffle(a2, (ushort)q);
    if (j < total) {
      const uint pi = first + q, i = off < qn0 ? qa0 + off : qa2 + (off - qn0);
      device const AhiPiece& pc = ahi[pi];
      NumQ C = nq_add(pc.C, aloC[i], PRM_RHO);
      sink.pi = pi;
      sink.ai = i;
      nodes++;
      if (V2PROF == 5) {  // profiling: outer-part loads only
        sink.cands += (u32)((C.l[0] ^ C.l[1] ^ C.l[2]) == 0x123456789ull);
        continue;
      }
      v2_node(C, pc.a, pc.b, pc.seg, va.c0, p, revtab, tab, ents, sink);
    }
  }
  uint nd = simd_sum(nodes);
  uint pr = simd_sum(sink.probes);
  uint ca = simd_sum(sink.cands);
  uint ov = simd_sum(sink.over);
  uint pf = simd_sum(sink.pre);
  if (lane == 0) {
    atomic_fetch_add_explicit(&counters[5], nd, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[6], pf, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[1], pr, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[2], ca, memory_order_relaxed);
    if (ov) atomic_fetch_add_explicit(&counters[3], ov, memory_order_relaxed);
  }
}

// Window-path variant of v2_agen (see AhiWin in core.h): per node one add of window values and
// one of low limbs instead of full-number arithmetic, 16 bytes of A_lo data instead of a number.
kernel void v2_agenw(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                    device const AhiPiece* ahi [[buffer(2)]], device const NumQ* aloC [[buffer(3)]],
                    device const uint* aloOffs [[buffer(4)]], device const uint* A [[buffer(5)]],
                    device const ulong* ents [[buffer(6)]], device const uint* revtab [[buffer(7)]],
                    device atomic_uint* counters [[buffer(8)]], device uint4* cbuf [[buffer(9)]],
                    device const NumQ* recB1 [[buffer(10)]], device const NumQ* midW [[buffer(11)]],
                    device NumQ* hits [[buffer(12)]], device const NumQ* cenW [[buffer(14)]],
                    device const ulong* ahiRb [[buffer(15)]],
                    device const uint* recB1t [[buffer(16)]],
                    device const uint* regBase [[buffer(17)]], device const ushort* off16 [[buffer(18)]],
                    device const uchar* mask8 [[buffer(22)]], device const ulong* slots [[buffer(23)]],
                    device const ulong* ovfA [[buffer(24)]],
                    device const AhiWin* ahiW [[buffer(19)]], device const ulong* aloW [[buffer(20)]],
                    device const ulong* aloLo [[buffer(21)]],
                    uint2 gid [[thread_position_in_grid]], uint lane [[thread_index_in_simdgroup]]) {
  V2GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.pre = 0;
  sink.over = 0;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = va.candCap;
  sink.p = &p;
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
  tab.mask = mask8;
  tab.useMask = va.regional && p.v2mq;
  tab.slots = slots;
  tab.ovf = ovfA;
  tab.useSlots = va.regional && p.v2slots;
  tab.ovfCap = va.ovfCap;
  tab.regional = va.regional;
  tab.qj1 = (uint)QMUL((ulong)1, p.v2j) + 1;
  uint nodes = 0;
  // This lane's piece: the class base alone decides which outer lower parts (CSR ranges of aloC)
  // pair with it in this batch.
  uint cnt = 0, a0 = 0, n0 = 0, a2 = 0;
  if (gid.x < va.nPieces) {
    ulong Qr = p.Qr;
    ulong base = ahiRb[gid.x] + Qr - va.c0;  // operands < Qr: conditional subtractions, not 64-bit %
    if (base >= Qr) base -= Qr;
    ulong lo = base + Qr - (va.ww - 1);
    if (lo >= Qr) lo -= Qr;
    uint rg[4];
    csr_range(aloOffs, Qr, lo, va.ww, rg);
    a0 = rg[0];
    n0 = rg[1] - rg[0];
    a2 = rg[2];
    cnt = n0 + (rg[3] - rg[2]);
  }
  // The nodes (piece, outer lower part) of the SIMD group's 32 pieces are dealt round-robin over
  // its lanes (and the subA sub-threads), so every lane does the same number of nodes; the
  // piece of node j is the lane q with pre_q <= j < pre_q + cnt_q (binary search over the lanes).
  const uint pre = simd_prefix_exclusive_sum(cnt);
  const uint total = simd_broadcast(pre + cnt, (ushort)31);
  const uint first = gid.x - lane;
  for (uint j0 = gid.y * 32; j0 < total; j0 += 32 * va.subA) {  // uniform over the SIMD group
    const uint j = j0 + lane;
    uint q = 0;
    for (uint step = 16; step > 0; step >>= 1)
      if (simd_shuffle(pre, (ushort)(q + step)) <= j) q += step;
    const uint off = j - simd_shuffle(pre, (ushort)q);
    const uint qa0 = simd_shuffle(a0, (ushort)q), qn0 = simd_shuffle(n0, (ushort)q), qa2 = simd_shuffle(a2, (ushort)q);
    if (j < total) {
      const uint pi = first + q, i = off < qn0 ? qa0 + off : qa2 + (off - qn0);
      device const AhiWin& pw = ahiW[pi];
      const ulong X = pw.W + aloW[(ulong)p.seg[pw.seg].wslot * va.nAlo + i];
      ulong Clow = pw.lo + aloLo[i];
      if (Clow >= PRM_RHO) Clow -= PRM_RHO;
      sink.pi = pi;
      sink.ai = i;
      nodes++;
      v2_node_w(X, Clow, pw.PL, pw.PH, pw.seg, va.c0, p, revtab, tab, ents, sink);
    }
  }
  uint nd = simd_sum(nodes);
  uint pr = simd_sum(sink.probes);
  uint ca = simd_sum(sink.cands);
  uint ov = simd_sum(sink.over);
  uint pf = simd_sum(sink.pre);
  if (lane == 0) {
    atomic_fetch_add_explicit(&counters[5], nd, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[6], pf, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[1], pr, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[2], ca, memory_order_relaxed);
    if (ov) atomic_fetch_add_explicit(&counters[3], ov, memory_order_relaxed);
  }
}

// A_lo-major variant of v2_agen: one thread per outer lower part a_lo.  The pieces are sorted by
// their class base Rr with CSR offsets pieceOffs (Q^r + 1 entries), so a batch touches only the
// pieces paired with each a_lo (class (Rr - C_lo) mod Q^r inside the batch) instead of screening
// every piece.  Work per batch ~ nAlo + nodes, which lets plans use many small batch tables.
kernel void v2_agen2(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                     device const AhiPiece* ahi [[buffer(2)]], device const NumQ* aloC [[buffer(3)]],
                     device const uint* pieceOffs [[buffer(4)]], device const uint* A [[buffer(5)]],
                     device const ulong* ents [[buffer(6)]], device const uint* revtab [[buffer(7)]],
                     device atomic_uint* counters [[buffer(8)]], device uint4* cbuf [[buffer(9)]],
                     device const NumQ* recB1 [[buffer(10)]], device const NumQ* midW [[buffer(11)]],
                     device NumQ* hits [[buffer(12)]], device const NumQ* cenW [[buffer(14)]],
                     device const uint* recB1t [[buffer(16)]],
                    device const uint* regBase [[buffer(17)]], device const ushort* off16 [[buffer(18)]],
                    device const uchar* mask8 [[buffer(22)]], device const ulong* slots [[buffer(23)]],
                    device const ulong* ovfA [[buffer(24)]],
                    uint2 gid [[thread_position_in_grid]], uint lane [[thread_index_in_simdgroup]]) {
  V2GpuSink sink;
  sink.probes = 0;
  sink.cands = 0;
  sink.pre = 0;
  sink.over = 0;
  sink.counters = counters;
  sink.cbuf = cbuf;
  sink.ccap = va.candCap;
  sink.p = &p;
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
  tab.mask = mask8;
  tab.useMask = va.regional && p.v2mq;
  tab.slots = slots;
  tab.ovf = ovfA;
  tab.useSlots = va.regional && p.v2slots;
  tab.ovfCap = va.ovfCap;
  tab.regional = va.regional;
  tab.qj1 = (uint)QMUL((ulong)1, p.v2j) + 1;
  uint nodes = 0;
  if (gid.x < va.nAlo && gid.y < va.subA) {
    ulong Qr = p.Qr;
    NumQ Clo = aloC[gid.x];
    ulong cl = QMOD(QDIV(Clo.l[0], PRM_R0), PRM_R);  // C_lo mod Q^r (above the r0 skipped digits)
    uint rg[4];
    csr_range(pieceOffs, Qr, (va.c0 + cl) % Qr, va.ww, rg);
    sink.ai = gid.x;
    for (int part = 0; part < 2; part++)
      for (uint j = rg[2 * part] + gid.y; j < rg[2 * part + 1]; j += va.subA) {
        device const AhiPiece& pc = ahi[j];
        sink.pi = j;
        NumQ C = nq_add(pc.C, Clo, PRM_RHO);
        nodes++;
        v2_node(C, pc.a, pc.b, pc.seg, va.c0, p, revtab, tab, ents, sink);
      }
  }
  uint nd = simd_sum(nodes);
  uint pr = simd_sum(sink.probes);
  uint ca = simd_sum(sink.cands);
  uint ov = simd_sum(sink.over);
  uint pf = simd_sum(sink.pre);
  if (lane == 0) {
    atomic_fetch_add_explicit(&counters[5], nd, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[6], pf, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[1], pr, memory_order_relaxed);
    atomic_fetch_add_explicit(&counters[2], ca, memory_order_relaxed);
    if (ov) atomic_fetch_add_explicit(&counters[3], ov, memory_order_relaxed);
  }
}

kernel void v2_check(constant Params& p [[buffer(0)]], constant V2Args& va [[buffer(1)]],
                     device const AhiPiece* ahi [[buffer(2)]], device const NumQ* aloC [[buffer(3)]],
                     device const uint* revtab [[buffer(7)]], device atomic_uint* counters [[buffer(8)]],
                     device const uint4* cbuf [[buffer(9)]], device const NumQ* recB1 [[buffer(10)]],
                     device const NumQ* midW [[buffer(11)]], device NumQ* hits [[buffer(12)]],
                     device const NumQ* cenW [[buffer(14)]], uint gid [[thread_position_in_grid]]) {
  uint n = min(atomic_load_explicit(&counters[4], memory_order_relaxed), va.candCap);
  if (gid >= n) return;
  uint4 c = cbuf[gid];
  ulong idxB = (ulong)c.z | ((ulong)c.w << 32);
  NumQ N = v2_rebuild(nq_add(ahi[c.x].C, aloC[c.y], PRM_RHO), idxB, p, recB1, midW, cenW);
  if (nq_is_pal(N, p, revtab)) {
    uint i = atomic_fetch_add_explicit(&counters[0], 1u, memory_order_relaxed);
    if (i < va.hitCap) hits[i] = N;
  }
}

kernel void v2_indirect(device const uint* counters [[buffer(8)]], device uint* ind [[buffer(13)]],
                        constant V2Args& va [[buffer(1)]]) {
  uint n = min(counters[4], va.candCap);
  ind[0] = (n + 255) / 256;
  ind[1] = 1;
  ind[2] = 1;
}
