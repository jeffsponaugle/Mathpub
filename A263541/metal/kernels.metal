// kernels.metal - Metal sieve kernels for A263541 (compiled at run time by mtl_a263541).
// Port of ../gpu/gpu_a263541.cu: mod-30 wheel, bit 8k + j <-> n = 30k + W8[j], 1 = composite.
// SEG_LOG, NSEG_LOG, NSUB, BIN_CAP, QSPLIT come in as preprocessor macros.
#include <metal_stdlib>
using namespace metal;

#define SEG_K     (1u << SEG_LOG)
#define NSEG      (1u << NSEG_LOG)
#define SEG_BITS  (8u * SEG_K)
#define SEG_WORDS (SEG_BITS / 32)
#define SUB_LOG   (SEG_LOG + NSEG_LOG)
#define SUB_K     ((ulong)SEG_K * NSEG)
#define GEN_B     8

constant int W8[8] = {1, 7, 11, 13, 17, 19, 23, 29};
constant char WIDX[30] = {-1,0,-1,-1,-1,-1,-1,1,-1,-1,-1,2,-1,3,-1,-1,-1,4,-1,5,-1,-1,-1,6,-1,-1,-1,-1,-1,7};

struct Wheel { int WC[8][8]; int DKM[8][8]; int DKC[8][8]; uchar WJ[8][8]; };

struct StateParams { ulong K0; uint n; uint pad; };
struct LargeParams { ulong sub_lo, sub_hi; uint n; uint pad; };
struct GenParams { ulong super_lo, super_hi; uint n; uint gcap; };
struct SubParams { ulong sub_lo_abs; uint nsmall; uint pad; };
struct SegParams {
    ulong sub_lo, len;
    uint mask_first, mask_last, nsmall, nwarp, idxmode, pad;
    uint patoff[8], patlen[8];
};
struct RankParams { ulong IK0, K0abs, sub_lo, len; };
struct ScanParams { uint nseg; uint pad; ulong cap; };

kernel void k_clear(device uint *p [[buffer(0)]], constant uint &n [[buffer(1)]], uint i [[thread_position_in_grid]])
{
    if (i < n) p[i] = 0;
}

kernel void k_init_state(device const uint *qd [[buffer(0)]], device const uchar *wi [[buffer(1)]], device ulong *state [[buffer(2)]],
                         constant StateParams &P [[buffer(3)]], constant Wheel &W [[buffer(4)]], uint i [[thread_position_in_grid]])
{
    if (i >= P.n) return;
    uint d = qd[i], w = wi[i];
    ulong q = 30ul * d + (ulong)W8[w];
    ulong base = P.K0 % q;
    ulong best = ~0ul; uint bu = 0;
    for (int u = 0; u < 8; u++) {
        ulong v = (ulong)W8[u] * d + (ulong)W.WC[w][u];
        if (v >= q) v %= q;
        ulong off = v >= base ? v - base : v + q - base;
        if (off < best) { best = off; bu = (uint)u; }
    }
    state[i] = (best << 3) | bu;
}

kernel void k_large(device const uint *qd [[buffer(0)]], device const uchar *wi [[buffer(1)]], device ulong *state [[buffer(2)]],
                    device atomic_uint *bitmap [[buffer(3)]], constant LargeParams &P [[buffer(4)]], constant Wheel &W [[buffer(5)]],
                    uint i [[thread_position_in_grid]])
{
    if (i >= P.n) return;
    ulong s = state[i];
    ulong k = s >> 3;
    if (k >= P.sub_hi) return;
    uint u = (uint)(s & 7), w = wi[i];
    const long q_d = qd[i];
    do {
        ulong b = 8 * (k - P.sub_lo) + W.WJ[w][u];
        atomic_fetch_or_explicit(&bitmap[b >> 5], 1u << (b & 31), memory_order_relaxed);
        k = (ulong)((long)k + (long)W.DKM[w][u] * q_d + W.DKC[w][u]);
        u = (u + 1) & 7;
    } while (k < P.sub_hi);
    state[i] = (k << 3) | u;
}

kernel void k_submod(device const uint *sq [[buffer(0)]], device uint *rsub [[buffer(1)]], constant SubParams &P [[buffer(2)]],
                     uint i [[thread_position_in_grid]])
{
    if (i < P.nsmall) rsub[i] = (uint)(P.sub_lo_abs % sq[i]);
}

/* largest primes: hits of a super-chunk into per-sub-chunk record lists via threadgroup bins */
kernel void k_generate(device const uint *qd [[buffer(0)]], device const uchar *wi [[buffer(1)]], device ulong *state [[buffer(2)]],
                       device uint *glist [[buffer(3)]], device atomic_uint *gcount [[buffer(4)]], device atomic_uint *overflow [[buffer(5)]],
                       constant GenParams &P [[buffer(6)]], constant Wheel &W [[buffer(7)]],
                       uint i [[thread_position_in_grid]], uint tid [[thread_index_in_threadgroup]], uint nthr [[threads_per_threadgroup]],
                       uint lane [[thread_index_in_simdgroup]], uint sg [[simdgroup_index_in_threadgroup]])
{
    threadgroup uint bins[NSUB][BIN_CAP];
    threadgroup atomic_uint bcnt[NSUB];
    threadgroup atomic_int s_active;
    bool has = false, touched = false;
    ulong k = 0; uint u = 0, w = 0; long q_d = 0;
    if (i < P.n) {
        ulong s = state[i];
        k = s >> 3; u = (uint)(s & 7);
        if (k < P.super_hi) { has = true; touched = true; w = wi[i]; q_d = qd[i]; }
    }
    if (tid < NSUB) atomic_store_explicit(&bcnt[tid], 0u, memory_order_relaxed);
    threadgroup_barrier(mem_flags::mem_threadgroup);
    for (;;) {
        if (tid == 0) atomic_store_explicit(&s_active, 0, memory_order_relaxed);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (has) {
            for (int b = 0; b < GEN_B; b++) {
                ulong rel = k - P.super_lo;
                uint t = (uint)(rel >> SUB_LOG);
                uint rec = ((uint)(rel & (SUB_K - 1)) << 3) | W.WJ[w][u];
                uint pos = atomic_fetch_add_explicit(&bcnt[t], 1u, memory_order_relaxed);
                if (pos >= BIN_CAP) { atomic_fetch_sub_explicit(&bcnt[t], 1u, memory_order_relaxed); break; }
                bins[t][pos] = rec;
                k = (ulong)((long)k + (long)W.DKM[w][u] * q_d + W.DKC[w][u]);
                u = (u + 1) & 7;
                if (k >= P.super_hi) { has = false; break; }
            }
            if (has) atomic_store_explicit(&s_active, 1, memory_order_relaxed);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (uint t = sg; t < NSUB; t += nthr / 32) {
            uint c = atomic_load_explicit(&bcnt[t], memory_order_relaxed);
            if (c > BIN_CAP) c = BIN_CAP;
            if (c) {
                uint base = 0;
                if (lane == 0) base = atomic_fetch_add_explicit(&gcount[t], c, memory_order_relaxed);
                base = simd_broadcast(base, 0);
                if (base + c > P.gcap) { if (lane == 0) atomic_fetch_max_explicit(overflow, base + c, memory_order_relaxed); }
                else for (uint e = lane; e < c; e += 32) glist[(ulong)t * P.gcap + base + e] = bins[t][e];
            }
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (tid < NSUB) atomic_store_explicit(&bcnt[tid], 0u, memory_order_relaxed);
        int active = atomic_load_explicit(&s_active, memory_order_relaxed);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        if (!active) break;
    }
    if (touched) state[i] = (k << 3) | u;
}

kernel void k_apply(device const uint *glist_t [[buffer(0)]], device const uint *pn [[buffer(1)]], device atomic_uint *bitmap [[buffer(2)]],
                    constant uint &gcap [[buffer(3)]], uint i0 [[thread_position_in_grid]], uint nall [[threads_per_grid]])
{
    uint n = *pn; if (n > gcap) n = gcap;
    for (uint i = i0; i < n; i += nall) {
        uint b = glist_t[i];
        atomic_fetch_or_explicit(&bitmap[b >> 5], 1u << (b & 31), memory_order_relaxed);
    }
}

/* one threadgroup per segment (32 KB of threadgroup memory: the whole budget) */
kernel void k_segment(device uint *bitmap [[buffer(0)]], device const uchar *pats [[buffer(1)]],
                      device const uint *sq [[buffer(2)]], device const uchar *swi [[buffer(3)]], device const uint *srho [[buffer(4)]],
                      device const uint *rsub [[buffer(5)]], device const uint *segmod [[buffer(6)]], device const uint *sinv [[buffer(7)]],
                      device uint *idxmap [[buffer(8)]], device atomic_uint *segcnt [[buffer(9)]],
                      constant SegParams &P [[buffer(10)]], constant Wheel &W [[buffer(11)]],
                      uint seg [[threadgroup_position_in_grid]], uint tid [[thread_index_in_threadgroup]], uint nthr [[threads_per_threadgroup]],
                      uint lane [[thread_index_in_simdgroup]], uint sg [[simdgroup_index_in_threadgroup]])
{
    threadgroup atomic_uint sh[SEG_WORDS];
    const ulong seg_k0 = P.sub_lo + (ulong)seg * SEG_K;
    if (seg_k0 >= P.len) return;
    {
        uint p0[7];
        for (int g = 0; g < 7; g++) { p0[g] = (uint)(seg_k0 % P.patlen[g]) + 4 * tid; while (p0[g] >= P.patlen[g]) p0[g] -= P.patlen[g]; }
        device const uint *bm = bitmap + (ulong)seg * SEG_WORDS;
        for (uint w = tid; w < SEG_WORDS; w += nthr) {
            uint v = bm[w];
            for (int g = 0; g < 7; g++) {
                device const uchar *p = pats + P.patoff[g] + p0[g];
                v |= (uint)p[0] | ((uint)p[1] << 8) | ((uint)p[2] << 16) | ((uint)p[3] << 24);
                p0[g] += 4 * nthr;
                while (p0[g] >= P.patlen[g]) p0[g] -= P.patlen[g];
            }
            atomic_store_explicit(&sh[w], v, memory_order_relaxed);
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    {
        const uint nsg = nthr / 32;
        for (uint i = sg; i < P.nwarp; i += nsg) {
            const uint q = sq[i];
            uint x = rsub[i] + seg * segmod[i];
            uint r = x - mulhi(x, sinv[i]) * q;
            if (r >= q) r -= q;
            const uint u = lane & 7, sub = lane >> 3, w = swi[i];
            uint rho = srho[8 * i + u];
            uint off = rho >= r ? rho - r : rho + q - r;
            const uint stride = 32 * q;
            for (uint b = 8 * off + W.WJ[w][u] + sub * 8 * q; b < SEG_BITS; b += stride)
                atomic_fetch_or_explicit(&sh[b >> 5], 1u << (b & 31), memory_order_relaxed);
        }
        for (uint i = P.nwarp + tid; i < P.nsmall; i += nthr) {
            const uint q = sq[i];
            uint x = rsub[i] + seg * segmod[i];
            uint r = x - mulhi(x, sinv[i]) * q;
            if (r >= q) r -= q;
            const uint w = swi[i], stride = 8 * q;
            for (uint u = 0; u < 8; u++) {
                uint rho = srho[8 * i + u];
                uint off = rho >= r ? rho - r : rho + q - r;
                for (uint b = 8 * off + W.WJ[w][u]; b < SEG_BITS; b += stride)
                    atomic_fetch_or_explicit(&sh[b >> 5], 1u << (b & 31), memory_order_relaxed);
            }
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    {
        const ulong valid = P.len - seg_k0;
        if (valid < SEG_K) {
            for (uint w = tid; w < SEG_WORDS; w += nthr) {
                uint kb0 = 4 * w;
                if (kb0 >= valid) atomic_store_explicit(&sh[w], 0xFFFFFFFFu, memory_order_relaxed);
                else if (kb0 + 4 > valid) atomic_fetch_or_explicit(&sh[w], 0xFFFFFFFFu << (8 * (uint)(valid - kb0)), memory_order_relaxed);
            }
        }
        if (tid == 0) {
            if (seg_k0 == 0 && P.mask_first) atomic_fetch_or_explicit(&sh[0], P.mask_first, memory_order_relaxed);
            if (valid <= SEG_K && P.mask_last) { uint kb = (uint)(valid - 1); atomic_fetch_or_explicit(&sh[kb >> 2], P.mask_last << (8 * (kb & 3)), memory_order_relaxed); }
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    device uint *dst = P.idxmode ? idxmap + seg_k0 / 4 : bitmap + (ulong)seg * SEG_WORDS;
    uint c = 0;
    for (uint w = tid; w < SEG_WORDS; w += nthr) { uint v = atomic_load_explicit(&sh[w], memory_order_relaxed); dst[w] = v; c += popcount(~v); }
    if (!P.idxmode) {
        c = simd_sum(c);
        if (lane == 0 && c) atomic_fetch_add_explicit(&segcnt[seg], c, memory_order_relaxed);
    }
}

/* run[0] = primes so far, run[1] = list length so far; resets the segment counters */
kernel void k_scan_primes(device uint *segcnt [[buffer(0)]], device ulong *segbase [[buffer(1)]], device ulong *run [[buffer(2)]],
                          constant ScanParams &P [[buffer(3)]], uint i [[thread_position_in_grid]])
{
    if (i) return;
    ulong r = run[0];
    for (uint s = 0; s < P.nseg; s++) { segbase[s] = r; r += segcnt[s]; segcnt[s] = 0; }
    run[0] = r;
}

static inline bool index_is_prime(ulong i, device const uchar *idxmap, ulong IK0)
{
    int wi = WIDX[(uint)(i % 30)];
    if (wi < 0) return false;
    return !((idxmap[i / 30 - IK0] >> wi) & 1);
}

/* threadgroup-wide exclusive scan of a uint */
static inline uint tg_excl_scan(uint v, threadgroup uint *s_sg, thread uint &total, uint lane, uint sg, uint nsg)
{
    uint x = simd_prefix_exclusive_sum(v);
    if (lane == 31) s_sg[sg] = x + v;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (sg == 0) {
        uint t = lane < nsg ? s_sg[lane] : 0;
        uint e = simd_prefix_exclusive_sum(t);
        if (lane < nsg) s_sg[lane] = e;
        if (lane == nsg - 1) s_sg[32] = e + t;
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    uint r = x + s_sg[sg];
    total = s_sg[32];
    threadgroup_barrier(mem_flags::mem_threadgroup);
    return r;
}

kernel void k_rank(device const uint *bitmap [[buffer(0)]], device const ulong *segbase [[buffer(1)]], device const uchar *idxmap [[buffer(2)]],
                   device ulong *scratch [[buffer(3)]], device uint *pipcnt [[buffer(4)]], device atomic_uint *overflow [[buffer(5)]],
                   constant RankParams &P [[buffer(6)]],
                   uint seg [[threadgroup_position_in_grid]], uint tid [[thread_index_in_threadgroup]], uint nthr [[threads_per_threadgroup]],
                   uint lane [[thread_index_in_simdgroup]], uint sg [[simdgroup_index_in_threadgroup]])
{
    threadgroup uint s_sg[33];
    const ulong seg_k0 = P.sub_lo + (ulong)seg * SEG_K;
    if (seg_k0 >= P.len) return;
    const uint wpt = SEG_WORDS / nthr, nsg = nthr / 32;
    device const uint *bm = bitmap + (ulong)seg * SEG_WORDS + tid * wpt;
    uint cnt = 0;
    for (uint i = 0; i < wpt; i++) cnt += popcount(~bm[i]);
    uint tot;
    uint ex = tg_excl_scan(cnt, s_sg, tot, lane, sg, nsg);
    const ulong base = segbase[seg] + ex;
    /* index id = 30 q + r, advanced incrementally (64-bit division is slow here) */
    const ulong q0 = base / 30 - P.IK0; const uint r0 = (uint)(base % 30);
    uint np = 0; ulong q = q0; uint r = r0;
    for (uint i = 0; i < wpt; i++) {
        uint x = ~bm[i];
        while (x) {
            x &= x - 1;
            if (++r == 30) { r = 0; q++; }
            int wi = WIDX[r];
            if (wi >= 0 && !((idxmap[q] >> wi) & 1)) np++;
        }
    }
    uint ptot;
    uint pex = tg_excl_scan(np, s_sg, ptot, lane, sg, nsg);
    if (ptot > SCAP) { if (tid == 0) atomic_fetch_max_explicit(overflow, ptot, memory_order_relaxed); return; }
    device ulong *out = scratch + (ulong)seg * SCAP + pex;
    q = q0; r = r0;
    const ulong kb = P.K0abs + seg_k0 + (ulong)tid * wpt * 4;
    for (uint i = 0; i < wpt; i++) {
        uint x = ~bm[i];
        while (x) {
            uint b = ctz(x); x &= x - 1;
            if (++r == 30) { r = 0; q++; }
            int wi = WIDX[r];
            if (wi >= 0 && !((idxmap[q] >> wi) & 1)) *out++ = 30 * (kb + 4 * i + (b >> 3)) + (ulong)W8[b & 7];
        }
    }
    if (tid == 0) pipcnt[seg] = ptot;
}

kernel void k_scan_pips(device const uint *pipcnt [[buffer(0)]], device ulong *segoff [[buffer(1)]], device ulong *run [[buffer(2)]],
                        device atomic_uint *overflow [[buffer(3)]], constant ScanParams &P [[buffer(4)]], uint i [[thread_position_in_grid]])
{
    if (i) return;
    ulong r = run[1];
    for (uint s = 0; s < P.nseg; s++) { segoff[s] = r; r += pipcnt[s]; }
    if (r > P.cap) atomic_fetch_max_explicit(overflow, 1u, memory_order_relaxed);
    run[1] = r;
}

kernel void k_copy(device const ulong *scratch [[buffer(0)]], device const uint *pipcnt [[buffer(1)]], device const ulong *segoff [[buffer(2)]],
                   device ulong *list [[buffer(3)]], constant ScanParams &P [[buffer(4)]],
                   uint seg [[threadgroup_position_in_grid]], uint tid [[thread_index_in_threadgroup]], uint nthr [[threads_per_threadgroup]])
{
    const uint n = pipcnt[seg]; const ulong off = segoff[seg];
    for (uint t = tid; t < n; t += nthr) if (off + t < P.cap) list[off + t] = scratch[(ulong)seg * SCAP + t];
}
