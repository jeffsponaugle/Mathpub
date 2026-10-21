// sieve.metal -- GPU bit sieve for A006558 (see ../a006558.c for the math).
// A bit is set for n if n has some prime exponent == 2 (mod 3) (exactly, for p <= 7)
// or p^2 | n for some prime p >= 11 (superset).  Runs of K set bits are candidates.
//
// Marking classes "n == r (mod m)" are split three ways:
//   patterns  : 2,3,5,7 (exact), periodic word tables
//   tile      : m <= 2^22, marked in threadgroup memory by tileB
//               (cooperatively by all threads if m <= 2^14, else one thread per class)
//   global    : m > 2^22, markA appends hits to per-tile buckets
// Per chunk of CH integers starting at cs (a multiple of TB): markA, tileB, clearC.
#include <metal_stdlib>
using namespace metal;

#define TBITS 17
#define TB (1u << TBITS)          /* integers per tile */
#define TBW (TB / 32)             /* 32-bit words per tile */
#define EXTW 4                    /* lookahead words past the tile */
#define EXTN (32u * EXTW)
#define NT 256                    /* threads per threadgroup */
#define STRIP (TBW / NT)          /* words per thread */
#define MAXCOOP 64

struct ParamsA { ulong cs; ulong ch; ulong extn; uint ncls; uint capt; };
struct ParamsB { ulong cs; ulong lo; ulong hi; uint ncoop; uint nsing; uint K; uint cap;
                 uint g2; uint g3; uint g5; uint g7; uint ntiles; uint capt; };

kernel void initA(device const ulong *cr [[buffer(0)]],
                  device const ulong *cm [[buffer(1)]],
                  device ulong *cnext [[buffer(2)]],
                  constant ulong &U [[buffer(3)]],
                  constant uint &ncls [[buffer(4)]],
                  uint id [[thread_position_in_grid]])
{
    if (id >= ncls) return;
    ulong m = cm[id], r = cr[id];
    ulong t = U % m;
    ulong n = U + ((r >= t) ? r - t : r + m - t);
    cnext[id] = n ? n : m;          /* n = 0 is never in a window; avoid piling every class onto it */
}

static inline void emit(ulong off, device atomic_uint *tcnt, device uint *tbuf, uint capt) {
    uint t = (uint)(off >> TBITS);
    uint i = atomic_fetch_add_explicit(&tcnt[t], 1u, memory_order_relaxed);
    if (i < capt) tbuf[t * capt + i] = (uint)(off & (TB - 1));
}

kernel void markA(device const ulong *cm [[buffer(0)]],
                  device ulong *cnext [[buffer(1)]],
                  device atomic_uint *tcnt [[buffer(2)]],
                  device uint *tbuf [[buffer(3)]],
                  constant ParamsA &P [[buffer(4)]],
                  uint id [[thread_position_in_grid]])
{
    if (id >= P.ncls) return;
    ulong n = cnext[id];
    ulong end = P.cs + P.ch;
    ulong ext = end + P.extn;
    if (n >= ext) return;
    ulong m = cm[id];
    for (; n < end; n += m) emit(n - P.cs, tcnt, tbuf, P.capt);
    cnext[id] = n;
    for (; n < ext; n += m) emit(n - P.cs, tcnt, tbuf, P.capt);
}

#define SH(a, b, k) (((a) >> (k)) | ((b) << (32 - (k))))
#define MARK(x) atomic_fetch_or_explicit(&bits[(x) >> 5], 1u << ((x) & 31), memory_order_relaxed)

/* fills bits[] with the complete mark set for tile tg of the chunk */
static inline void build_tile(threadgroup atomic_uint *bits, threadgroup uint *toff,
                              device const uint *P2, device const uint *P3,
                              device const uint *P5, device const uint *P7,
                              device const uint4 *cls, constant uint *csmod,
                              device const uint *tcnt, device const uint *tbuf,
                              constant ParamsB &P, uint tid, uint tg)
{
    const uint th = tg >> 8, tl = tg & 255;
    if (tid < P.ncoop) {
        uint4 c = cls[tid];                       /* m, r, TB mod m, 256*TB mod m */
        uint t = (csmod[tid] + tl * c.z + th * c.w) % c.x;
        toff[tid] = (c.y >= t) ? c.y - t : c.y + c.x - t;
    }
    const uint gb = tg * TBW;
    const uint w0 = tid * STRIP;
    uint i2 = (P.g2 + gb + w0) & 127;
    uint i3 = (P.g3 + gb + w0) % 729;
    uint i5 = (P.g5 + gb + w0) % 125;
    uint i7 = (P.g7 + gb + w0) % 343;
    for (uint k = 0; k < STRIP; k++) {
        atomic_store_explicit(&bits[w0 + k], P2[i2] | P3[i3] | P5[i5] | P7[i7], memory_order_relaxed);
        i2 = (i2 + 1) & 127;
        i3 = (i3 == 728) ? 0 : i3 + 1;
        i5 = (i5 == 124) ? 0 : i5 + 1;
        i7 = (i7 == 342) ? 0 : i7 + 1;
    }
    if (tid < EXTW) {
        uint w = TBW + tid;
        atomic_store_explicit(&bits[w], P2[(P.g2 + gb + w) & 127] | P3[(P.g3 + gb + w) % 729] |
                              P5[(P.g5 + gb + w) % 125] | P7[(P.g7 + gb + w) % 343], memory_order_relaxed);
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    for (uint j = 0; j < P.ncoop; j++) {
        uint m = cls[j].x;
        for (uint x = toff[j] + tid * m; x < TB + EXTN; x += NT * m) MARK(x);
    }
    for (uint j = P.ncoop + tid; j < P.ncoop + P.nsing; j += NT) {
        uint4 c = cls[j];
        uint t = (csmod[j] + tl * c.z + th * c.w) % c.x;
        uint x = (c.y >= t) ? c.y - t : c.y + c.x - t;
        for (; x < TB + EXTN; x += c.x) MARK(x);
    }
    uint n0 = min(tcnt[tg], P.capt);
    for (uint i = tid; i < n0; i += NT) { uint x = tbuf[tg * P.capt + i]; MARK(x); }
    uint n1 = min(tcnt[tg + 1], P.capt);
    for (uint i = tid; i < n1; i += NT) { uint x = tbuf[(tg + 1) * P.capt + i]; if (x < EXTN) MARK(TB + x); }
    threadgroup_barrier(mem_flags::mem_threadgroup);
}

kernel void tileB(device const uint *P2 [[buffer(0)]],
                  device const uint *P3 [[buffer(1)]],
                  device const uint *P5 [[buffer(2)]],
                  device const uint *P7 [[buffer(3)]],
                  device const uint4 *cls [[buffer(4)]],
                  constant uint *csmod [[buffer(5)]],
                  device const uint *tcnt [[buffer(6)]],
                  device const uint *tbuf [[buffer(7)]],
                  device atomic_uint *ccount [[buffer(8)]],
                  device ulong *cand [[buffer(9)]],
                  constant ParamsB &P [[buffer(10)]],
                  uint tid [[thread_index_in_threadgroup]],
                  uint tg [[threadgroup_position_in_grid]])
{
    threadgroup atomic_uint bits[TBW + EXTW];
    threadgroup uint toff[MAXCOOP];
    build_tile(bits, toff, P2, P3, P5, P7, cls, csmod, tcnt, tbuf, P, tid, tg);

    const uint gb = tg * TBW;
    const uint w0 = tid * STRIP;
#define LD(i) atomic_load_explicit(&bits[(i)], memory_order_relaxed)
    uint s0 = LD(w0), s1 = LD(w0 + 1), s2 = LD(w0 + 2), s3 = LD(w0 + 3);
    uint a0 = s0 & SH(s0, s1, 1), a1 = s1 & SH(s1, s2, 1), a2 = s2 & SH(s2, s3, 1);
    uint b0 = a0 & SH(a0, a1, 2), b1 = a1 & SH(a1, a2, 2);
    const uint K = P.K;
    for (uint k = 0; k < STRIP; k++) {
        uint c0 = b0 & SH(b0, b1, 4);
        uint r;
        switch (K) {
        case 8:  r = c0; break;
        case 9:  r = c0 & SH(s0, s1, 8); break;
        case 10: r = c0 & SH(a0, a1, 8); break;
        case 11: r = c0 & SH(a0, a1, 8) & SH(s0, s1, 10); break;
        case 12: r = c0 & SH(b0, b1, 8); break;
        case 13: r = c0 & SH(b0, b1, 8) & SH(s0, s1, 12); break;
        case 14: r = c0 & SH(b0, b1, 8) & SH(a0, a1, 12); break;
        default: r = c0 & SH(b0, b1, 8) & SH(a0, a1, 12) & SH(s0, s1, 14); break;
        }
        while (r) {
            uint bit = ctz(r);
            ulong n = P.cs + (ulong)(gb + w0 + k) * 32 + bit;
            if (n >= P.lo && n < P.hi) {
                uint idx = atomic_fetch_add_explicit(ccount, 1u, memory_order_relaxed);
                if (idx < P.cap) cand[idx] = n;
            }
            r &= r - 1;
        }
        s0 = s1; s1 = s2; s2 = s3; s3 = LD(w0 + k + 4);
        a0 = a1; a1 = a2; a2 = s2 & SH(s2, s3, 1);
        b0 = b1; b1 = a1 & SH(a1, a2, 2);
    }
#undef LD
}

/* reset per-tile hit counters for the next chunk, flagging any bucket overflow */
kernel void clearC(device uint *tcnt [[buffer(0)]],
                   device atomic_uint *flag [[buffer(1)]],
                   constant uint &ntiles [[buffer(2)]],
                   constant uint &capt [[buffer(3)]],
                   uint id [[thread_position_in_grid]])
{
    if (id > ntiles) return;
    if (tcnt[id] > capt) atomic_fetch_or_explicit(flag, 1u, memory_order_relaxed);
    tcnt[id] = 0;
}

/* debug: final bitmap of tiles tile0 + tgi */
kernel void dumpB(device const uint *P2 [[buffer(0)]],
                  device const uint *P3 [[buffer(1)]],
                  device const uint *P5 [[buffer(2)]],
                  device const uint *P7 [[buffer(3)]],
                  device const uint4 *cls [[buffer(4)]],
                  constant uint *csmod [[buffer(5)]],
                  device const uint *tcnt [[buffer(6)]],
                  device const uint *tbuf [[buffer(7)]],
                  device uint *out [[buffer(8)]],
                  constant uint &tile0 [[buffer(9)]],
                  constant ParamsB &P [[buffer(10)]],
                  uint tid [[thread_index_in_threadgroup]],
                  uint tgi [[threadgroup_position_in_grid]])
{
    threadgroup atomic_uint bits[TBW + EXTW];
    threadgroup uint toff[MAXCOOP];
    build_tile(bits, toff, P2, P3, P5, P7, cls, csmod, tcnt, tbuf, P, tid, tgi + tile0);
    for (uint w = tid; w < TBW + EXTW; w += NT)
        out[(ulong)tgi * (TBW + EXTW) + w] = atomic_load_explicit(&bits[w], memory_order_relaxed);
}
