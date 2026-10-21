// sieve.metal -- GPU bit sieve for A006558 (see ../a006558.c for the mathematics).
//
// A bit is set for integer n iff n is in the "mark set":
//     p in {2, 3}: v_p(n) == 2 (mod 3)        (exact)
//     p in {5, 7}: v_p(n) == 2 or v_p(n) >= 5   (superset)
//     p >= 11    : p^2 | n                      (superset)
// which contains every n whose divisor count is divisible by 3.  Every member of a run
// of K >= 8 consecutive integers with equal divisor counts is in the set, so windows of
// K consecutive set bits ("candidates") are the only places a run can be; the host
// verifies them by factorization.  The set is identical to the CPU program's.
//
// Marking classes "n == r (mod m)" are split three ways:
//   patterns  : 2,3,5,7 (exact), periodic word tables
//   tile      : m <= 2^22, marked in threadgroup memory by tileB
//               (cooperatively by all threads if m <= 2^14, else one thread per class)
//   global    : m > 2^22, markA appends hits to per-tile buckets
// Per chunk of CH integers starting at cs (a multiple of TB): markA, tileB, clearC.
//
// Layout: a chunk (2^32 integers) is split into tiles of TB = 2^17 integers; tile tg of
// the chunk covers [cs + tg*TB, cs + (tg+1)*TB).  Each tile is one threadgroup of NT = 256
// threads holding the tile's bitmap (TBW = 4096 words of 32 bits) plus EXTW = 4 lookahead
// words (the first 128 integers of the next tile) in threadgroup memory, about 16 KB.
// Thread tid owns the STRIP = 16 consecutive words starting at word tid*16.
// Bit b of word w of a tile describes the integer cs + tg*TB + 32*w + b.
//
// Correctness checks: the host's "test" mode compares the final bitmaps of the first and
// last 64 tiles of a chunk bit by bit with the mark set computed by factorization (16.8M
// bits, 0 mismatches), and full searches give the same candidate counts as the CPU program.
#include <metal_stdlib>
using namespace metal;

#define TBITS 17
#define TB (1u << TBITS)          /* integers per tile */
#define TBW (TB / 32)             /* 32-bit words per tile */
#define EXTW 4                    /* lookahead words past the tile */
#define EXTN (32u * EXTW)
#define NT 256                    /* threads per threadgroup */
#define STRIP (TBW / NT)          /* words per thread */
#define MAXCOOP 64                /* capacity of toff[]: number of cooperative classes must not exceed it */

/* Parameter blocks, passed by value from the host; must match ParamsA/ParamsB in
   a006558_gpu.m field for field. */
struct ParamsA { ulong cs; ulong ch; ulong extn; uint ncls; uint capt; };
struct ParamsB { ulong cs; ulong lo; ulong hi; uint ncoop; uint nsing; uint K; uint cap;
                 uint g2; uint g3; uint g5; uint g7; uint ntiles; uint capt; };

/*
 * initA -- for every global class (one thread each): first position >= U.
 *   in : cr[id], cm[id] = residue and modulus (r < m); U = start of the unit about to be
 *        processed; ncls = number of classes (threads with id >= ncls do nothing).
 *   out: cnext[id] = least n >= U with n == r (mod m); if that is 0 it is replaced by m.
 *        The value n = 0 is never inside a search window, and every r = 0 class would
 *        otherwise put a hit at n = 0, overflowing tile 0's bucket when U = 0.
 *   cost: one 64-bit modulo per class (software division on the GPU; ~1 ms per call for
 *        7.5M classes).  Called once per unit.
 */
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

/*
 * emit -- append one global-class hit to its tile's bucket.
 *   in : off = n - cs, the hit's offset within the chunk (0 <= off < CH + EXTN; offsets
 *        >= CH land in bucket ntiles, the lookahead past the chunk end).
 *   out: tbuf[t*capt + i] = off mod TB for the next free slot i of tile t = off / TB.
 *   failure mode: if a tile already has capt hits the hit is dropped, but the counter
 *        still increments, so clearC sees count > capt and raises the overflow flag; the
 *        host then aborts without recording the unit.  (Expected hits per tile ~8.4.)
 */
static inline void emit(ulong off, device atomic_uint *tcnt, device uint *tbuf, uint capt) {
    uint t = (uint)(off >> TBITS);
    uint i = atomic_fetch_add_explicit(&tcnt[t], 1u, memory_order_relaxed);
    if (i < capt) tbuf[t * capt + i] = (uint)(off & (TB - 1));
}

/*
 * markA -- for every global class (m > 2^22; one thread each): emit its hits in the
 *          chunk [cs, cs + ch) plus the lookahead [cs + ch, cs + ch + extn).
 *   in : cm[id] = modulus; cnext[id] = the class's next position, which must be >= cs
 *        (true when initA ran for this unit and every earlier chunk of the unit was
 *        processed in order); P = chunk parameters.
 *   out: hits appended through emit(); cnext[id] advanced to the first position >= cs + ch
 *        (lookahead hits are emitted again by the next chunk, from its own point of view).
 *   cost: most classes have no hit in a chunk and return after one comparison.
 *   failure mode: if a chunk were skipped, cnext could be < cs and n - cs would wrap
 *        around; the host never skips chunks within a unit.
 */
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

/* SH(a, b, k): bits k..k+31 of the 64-bit value b:a (funnel shift), 1 <= k <= 31.
   MARK(x): set bit x of the tile bitmap (threadgroup atomic OR). */
#define SH(a, b, k) (((a) >> (k)) | ((b) << (32 - (k))))
#define MARK(x) atomic_fetch_or_explicit(&bits[(x) >> 5], 1u << ((x) & 31), memory_order_relaxed)

/*
 * build_tile -- fill bits[] with the complete mark set of tile tg of the chunk,
 *               including the EXTW lookahead words.  Called by all NT threads.
 *   in : P2..P7 pattern tables; cls[0..ncoop) cooperative tile classes and
 *        cls[ncoop..ncoop+nsing) single-thread tile classes as uint4 (m, r, TB mod m,
 *        256*TB mod m); csmod[j] = cs mod m_j; tcnt/tbuf = buckets filled by markA;
 *        P = chunk parameters (g2..g7 = word index of cs modulo each pattern period).
 *   out: bits[0 .. TBW+EXTW) final; toff[0..ncoop) = first offset of each cooperative
 *        class in the tile.  Ends with a threadgroup barrier, so bits[] is ready.
 *   steps:
 *     1. threads 0..ncoop-1 compute their class's first offset in the tile using only
 *        32-bit arithmetic: tile start mod m = (cs mod m + (tg mod 256)*(TB mod m)
 *        + (tg / 256)*(256*TB mod m)) mod m, which stays below 2^31 for m <= 2^22 and
 *        tg < 2^15;
 *     2. every thread writes its 16-word strip from the pattern tables (indices
 *        advanced with wrap-around, no division per word); threads 0..3 also write the
 *        4 lookahead words; barrier;
 *     3. cooperative classes: each class's multiples are shared round-robin by all 256
 *        threads; single classes: one thread per class computes its offset and marks
 *        its (at most 9) positions; bucket hits of this tile, and the next tile's hits
 *        that fall in our lookahead (offset < EXTN); barrier.
 *   preconditions: ncoop <= MAXCOOP and ncoop <= NT (currently 28); the class split and
 *        the 32-bit bounds above (enforced by the host's TILEMAX/COOPMAX and CH/TB).
 */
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

/*
 * tileB -- one threadgroup per tile: build the tile's bitmap, then report every window
 *          of K consecutive set bits whose start lies in the tile and in [lo, hi).
 *   in : as build_tile, plus ccount/cand (candidate counter and buffer for this batch).
 *   out: for each qualifying window start n: cand[atomic slot] = n (slots beyond P.cap
 *        are dropped but still counted, and the host aborts if the count exceeds cap).
 *   detection: each thread scans its 16-word strip with run-length doubling kept in
 *        registers (a = runs of 2, b = runs of 4, c = runs of 8 starting at each bit;
 *        K = 8 + 4x + 2y + z is the AND of c with shifted copies of b, a and the bits),
 *        reading up to 3 words beyond its strip; the last strip's lookahead is the
 *        tile's EXTW extra words, so windows crossing into the next tile are found.
 *   notes: K values other than 8..14 take the K = 15 branch (the host only passes
 *        8..15).  The order of candidates in the buffer is nondeterministic.
 */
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

/*
 * clearC -- reset the per-tile hit counters for the next chunk, flagging any bucket
 *           overflow.  One thread per counter, ntiles + 1 counters (the last is the
 *           chunk-lookahead bucket).
 *   out: tcnt[id] = 0; *flag |= 1 if tcnt[id] exceeded capt (the host checks it after
 *        every batch and aborts before recording anything).
 *   Runs after tileB of the same chunk (dispatches in one encoder execute in order),
 *   so no tile still needs the counters.
 */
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

/*
 * dumpB -- test kernel: build tiles tile0 + tgi (tgi = 0..63) exactly as tileB does and
 *          copy each final bitmap (TBW + EXTW words) to out[tgi * (TBW + EXTW) ...].
 *          No detection, buckets untouched.  Used by the host's "test" mode.
 */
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
