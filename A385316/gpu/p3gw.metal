// p3gw.metal -- 128-bit (two-word) version of p3gt.metal for N > 1.8e19 (see p3gw.m).
// Cubes and window bounds are ulong2 (x = low word, y = high word); in-window offsets (< 2^42) are
// exact in the low word alone.
#include <metal_stdlib>
using namespace metal;

#ifndef UNIT_MAX
#define UNIT_MAX 256       // pairs per gen threadgroup
#endif
#define GEN_TG   256       // gen threadgroup size (UNIT_MAX / GEN_TG pairs per thread)
#define BM_WORDS 2048      // detect filter: 2 bitmaps of BM_WORDS*32 bits
#define BM_BITS  (BM_WORDS * 32)
#define CMAX     2048      // detect: max candidates per bucket

struct Unit { uint k, jb, je, jnew; };   // pairs j in [jb, je) with largest index k; j >= jnew are new

struct WinParams {
    ulong2 L, lo, hi;      // window base and bounds (128-bit: x = low, y = high)
    ulong widx;            // window index L >> wbits
    uint vbits;            // bucket width = 2^vbits
    uint cap;              // bucket capacity (elements)
    uint K0;               // first k of the run (state tables are indexed by k - K0)
    uint nunits;
    uint spillcap, outcap, nbuckets, wbits;
    uint pad0, pad1;
};

inline ulong2 add2(ulong2 a, ulong2 b) { ulong l = a.x + b.x; return ulong2(l, a.y + b.y + (l < a.x ? 1ul : 0ul)); }
inline ulong2 sub2(ulong2 a, ulong2 b) { return ulong2(a.x - b.x, a.y - b.y - (a.x < b.x ? 1ul : 0ul)); }
inline bool lt2(ulong2 a, ulong2 b) { return a.y < b.y || (a.y == b.y && a.x < b.x); }
inline ulong2 shr2(ulong2 a, uint s) { return ulong2((a.x >> s) | (a.y << (64 - s)), a.y >> s); }   // 0 < s < 64

// misc counters
#define M_SPILL 0
#define M_OUT   1
#define M_OVF   2

kernel void gen(device const ulong2 *C         [[buffer(0)]],
                device uint *state             [[buffer(1)]],
                device const ulong *soff       [[buffer(2)]],
                device const uint *cmask       [[buffer(3)]],
                device const Unit *units       [[buffer(4)]],
                device atomic_uint *bcnt       [[buffer(5)]],
                device uint *bdata             [[buffer(6)]],
                constant WinParams &P          [[buffer(7)]],
                device atomic_uint *misc       [[buffer(8)]],
                device ulong *spill            [[buffer(9)]],
                uint tg   [[threadgroup_position_in_grid]],
                uint tid  [[thread_index_in_threadgroup]],
                uint lane [[thread_index_in_simdgroup]],
                uint sg   [[simdgroup_index_in_threadgroup]])
{
    threadgroup uint toff[UNIT_MAX];
    threadgroup uint tlen[UNIT_MAX];
    threadgroup uint tist[UNIT_MAX];
    threadgroup uint sgsum[GEN_TG / 32];
    threadgroup uint ttotal;

    const Unit u = units[tg];
    const uint npairs = u.je - u.jb;
    const ulong2 ck = C[u.k];
    const ulong so = soff[u.k - P.K0];
    const uint cm = cmask[u.k - P.K0];
    const ulong2 hi = P.hi;

    // 1. run of each pair: i in [i0, e) with C[i] + t < hi and i <= j
    const uint per = UNIT_MAX / GEN_TG;
    uint mysum = 0;
    for (uint r = 0; r < per; r++) {
        uint q = tid * per + r;
        uint len = 0, i0 = 0;
        if (q < npairs) {
            uint j = u.jb + q;
            ulong2 t = add2(C[j], ck);
            ulong2 lim = sub2(hi, t);                 // need C[i] < lim
            ulong sidx = so + (ulong)(j & cm);
            // state word: next i << 8 | (window index of the next element) & 255
            const bool isnew = j >= u.jnew;
            const uint word = isnew ? 0u : state[sidx];
            const bool due = isnew || (word & 255u) == (uint)(P.widx & 255ul);
            i0 = word >> 8;
            uint jend = j + 1;
            uint e = i0;
            if (due && i0 < jend) {
                // 8 independent probes (C is increasing and padded): count = run length, capped at 8
                uint c = 0;
                for (uint m = 0; m < 8; m++) c += lt2(C[i0 + m], lim) ? 1u : 0u;
                c = min(c, jend - i0);
                e = i0 + c;
                if (c == 8 && e < jend) {
                    uint a = e - 1, d = 1;
                    while (a + d < jend && lt2(C[a + d], lim)) { a += d; d <<= 1; }
                    uint b = min(a + d, jend);
                    while (b - a > 1) {
                        uint m = (a + b) >> 1;
                        if (lt2(C[m], lim)) a = m; else b = m;
                    }
                    e = b;
                }
            }
            len = e - i0;
            if (due) {
                // tag the window of the next element; far or exhausted pairs are re-checked in 255 windows
                uint tag = (uint)((P.widx + 255ul) & 255ul);
                if (e < jend) {
                    ulong2 wn = shr2(add2(t, C[e]), P.wbits);
                    if (wn.y == 0 && wn.x >= P.widx && wn.x - P.widx < 255ul) tag = (uint)(wn.x & 255ul);
                }
                state[sidx] = (e << 8) | tag;
            }
        }
        tlen[q] = len;
        tist[q] = i0;
        mysum += len;
    }
    // 2. exclusive scan of the per-thread sums, then per-pair offsets
    uint ex = simd_prefix_exclusive_sum(mysum);
    if (lane == 31) sgsum[sg] = ex + mysum;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (sg == 0) {
        uint v = lane < GEN_TG / 32 ? sgsum[lane] : 0;
        uint e2 = simd_prefix_exclusive_sum(v);
        if (lane < GEN_TG / 32) sgsum[lane] = e2;
        if (lane == GEN_TG / 32 - 1) ttotal = e2 + v;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint base = ex + sgsum[sg];
    for (uint r = 0; r < per; r++) {
        uint q = tid * per + r;
        toff[q] = base;
        base += tlen[q];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    // 3. emit: thread tid handles elements [e0, e1) of the unit's total
    const uint E = ttotal;
    const uint e0 = (uint)(((ulong)tid * E) / GEN_TG);
    const uint e1 = (uint)(((ulong)(tid + 1) * E) / GEN_TG);
    if (e0 >= e1) return;
    // last pair q with toff[q] <= e0
    uint lo_q = 0, hi_q = npairs;                 // invariant: toff[lo_q] <= e0
    while (hi_q - lo_q > 1) {
        uint m = (lo_q + hi_q) >> 1;
        if (toff[m] <= e0) lo_q = m; else hi_q = m;
    }
    uint q = lo_q;
    while (toff[q] + tlen[q] <= e0) q++;          // skip empty runs
    uint i = tist[q] + (e0 - toff[q]);
    uint qend = toff[q] + tlen[q];
    ulong2 t = add2(C[u.jb + q], ck);
    const ulong L = P.L.x;                        // offsets < 2^42: low words suffice
    const uint vb = P.vbits, cap = P.cap;
    for (uint e = e0; e < e1; e++) {
        if (e == qend) {
            q++;
            while (tlen[q] == 0) q++;
            i = tist[q];
            qend = toff[q] + tlen[q];
            t = add2(C[u.jb + q], ck);
        }
        ulong off = t.x + C[i].x - L;
        i++;
        uint b = (uint)(off >> vb);
#ifdef NOSCATTER
        if (off == 0x123456789ull) bdata[b] = 1;   // keep the computation alive
#else
        uint pos = atomic_fetch_add_explicit(&bcnt[b], 1u, memory_order_relaxed);
        if (pos < cap) bdata[(ulong)b * cap + pos] = (uint)off;
        else {
            uint sp = atomic_fetch_add_explicit(&misc[M_SPILL], 1u, memory_order_relaxed);
            if (sp < P.spillcap) spill[sp] = off;
        }
#endif
    }
}

inline uint fhash(uint x) { return (x * 0x9E3779B1u) >> (32 - 16); }   // BM_BITS = 2^16

// One threadgroup per bucket: repeated values -> out (bucket, value, multiplicity).
kernel void detect(device const atomic_uint *bcnt [[buffer(5)]],
                   device const uint *bdata      [[buffer(6)]],
                   constant WinParams &P         [[buffer(7)]],
                   device atomic_uint *misc      [[buffer(8)]],
                   device uint *out              [[buffer(10)]],
                   device uint *ovf              [[buffer(11)]],
                   uint b    [[threadgroup_position_in_grid]],
                   uint tid  [[thread_index_in_threadgroup]],
                   uint tsz  [[threads_per_threadgroup]])
{
    threadgroup atomic_uint bm1[BM_WORDS];
    threadgroup atomic_uint bm2[BM_WORDS];
    threadgroup uint cand[CMAX];
    threadgroup atomic_uint ncand;

    const uint n = atomic_load_explicit(&bcnt[b], memory_order_relaxed);
    if (n < 2) return;
    if (n > P.cap) {                                    // overflowed: host recounts this bucket
        if (tid == 0) {
            uint o = atomic_fetch_add_explicit(&misc[M_OVF], 1u, memory_order_relaxed);
            ovf[o] = b;
        }
        return;
    }
    for (uint w = tid; w < BM_WORDS; w += tsz) {
        atomic_store_explicit(&bm1[w], 0u, memory_order_relaxed);
        atomic_store_explicit(&bm2[w], 0u, memory_order_relaxed);
    }
    if (tid == 0) atomic_store_explicit(&ncand, 0u, memory_order_relaxed);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    device const uint *x = bdata + (ulong)b * P.cap;
    for (uint e = tid; e < n; e += tsz) {
        uint h = fhash(x[e]);
        uint bit = 1u << (h & 31);
        uint old = atomic_fetch_or_explicit(&bm1[h >> 5], bit, memory_order_relaxed);
        if (old & bit) atomic_fetch_or_explicit(&bm2[h >> 5], bit, memory_order_relaxed);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint e = tid; e < n; e += tsz) {
        uint v = x[e];
        uint h = fhash(v);
        if (atomic_load_explicit(&bm2[h >> 5], memory_order_relaxed) & (1u << (h & 31))) {
            uint c = atomic_fetch_add_explicit(&ncand, 1u, memory_order_relaxed);
            if (c < CMAX) cand[c] = v;
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    const uint nc = atomic_load_explicit(&ncand, memory_order_relaxed);
    if (nc < 2) return;
    if (nc > CMAX) {                                    // too many candidates: host recounts
        if (tid == 0) {
            uint o = atomic_fetch_add_explicit(&misc[M_OVF], 1u, memory_order_relaxed);
            ovf[o] = b;
        }
        return;
    }
    uint p2 = 2;
    while (p2 < nc) p2 <<= 1;
    for (uint e = nc + tid; e < p2; e += tsz) cand[e] = 0xFFFFFFFFu;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (uint k = 2; k <= p2; k <<= 1) {
        for (uint j = k >> 1; j > 0; j >>= 1) {
            for (uint e = tid; e < p2; e += tsz) {
                uint ix = e ^ j;
                if (ix > e) {
                    uint a = cand[e], c2 = cand[ix];
                    bool up = (e & k) == 0;
                    if ((a > c2) == up) { cand[e] = c2; cand[ix] = a; }
                }
            }
            threadgroup_barrier(mem_flags::mem_threadgroup);
        }
    }
    for (uint e = tid; e < nc; e += tsz) {
        uint v = cand[e];
        if ((e == 0 || cand[e - 1] != v) && e + 1 < nc && cand[e + 1] == v) {
            uint m = 2;
            while (e + m < nc && cand[e + m] == v) m++;
            uint o = atomic_fetch_add_explicit(&misc[M_OUT], 1u, memory_order_relaxed);
            if (o < P.outcap) { out[3 * o] = b; out[3 * o + 1] = v; out[3 * o + 2] = m; }
        }
    }
}
