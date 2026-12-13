// core.h - shared (C++ host / Metal device) core of the double-base palindrome search.
//
// Numbers are held in "base-Q limbs": N = sum l[i] * rho^i with rho = Q^c <= 2^63,
// so the base-Q digits of N can be read straight out of the limbs (no big division).
//
// Search model (see README.md for the full derivation):
//   N is a base-P palindrome of length L.  Fix the k outer digit pairs (a "node"):
//       N = C + M * P^k,   C = sum_i d_i (P^(L-1-i) + P^i),   M = middle palindrome of length m = L-2k.
//   The node interval [C, C + (P^m-1) P^k] fixes the top s base-Q digits T of N; if N is also a
//   base-Q palindrome its low s digits are rev(T), i.e.  M * P^k == rev(T) - C  (mod Q^s).
//   All middles M are pre-bucketed by V = M*P^k mod Q^c, so each node costs one bucket probe.
#pragma once

#ifdef __METAL_VERSION__
#include <metal_stdlib>
using namespace metal;
typedef ulong u64;
typedef uint u32;
typedef ushort u16;
typedef uchar u8;
#define PCONST constant
#define PDEV device
#define TH thread
#define FN inline
#define CLZ64(x) ((u32)clz(x))
#define MULHI64(a, b) mulhi(a, b)
#define RBIT64(x) reverse_bits(x)
#define UMIN(a, b) min(a, b)
#elif defined(__CUDACC_RTC__) || defined(__CUDACC__)
typedef unsigned long long u64;
typedef unsigned int u32;
typedef unsigned short u16;
typedef unsigned char u8;
#define PCONST
#define PDEV
#define TH
#define FN __device__ __forceinline__
#define CLZ64(x) ((u32)__clzll((long long)(x)))
#define MULHI64(a, b) __umul64hi((a), (b))
#define RBIT64(x) __brevll(x)
#define UMIN(a, b) ((a) < (b) ? (a) : (b))
#else
#include <cstdint>
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint16_t u16;
typedef uint8_t u8;
#define PCONST
#define PDEV
#define TH
#define FN static inline
#define CLZ64(x) ((u32)__builtin_clzll(x))
#define MULHI64(a, b) ((u64)(((unsigned __int128)(a) * (u64)(b)) >> 64))
#if defined(__clang__)
#define RBIT64(x) __builtin_bitreverse64(x)
#else  // gcc has no bit-reversal builtin
static inline u64 rbit64_portable(u64 x) {
  x = ((x >> 1) & 0x5555555555555555ull) | ((x & 0x5555555555555555ull) << 1);
  x = ((x >> 2) & 0x3333333333333333ull) | ((x & 0x3333333333333333ull) << 2);
  x = ((x >> 4) & 0x0f0f0f0f0f0f0f0full) | ((x & 0x0f0f0f0f0f0f0f0full) << 4);
  return __builtin_bswap64(x);
}
#define RBIT64(x) rbit64_portable(x)
#endif
#define UMIN(a, b) ((a) < (b) ? (a) : (b))
#endif

#ifndef NLIMB
#define NLIMB 3  // limbs per number: N < rho^3 (>= ~10^54 for every supported base); build with -DNLIMB=4 for more
#endif
#define MAXQP 66   // size of the Q^j tables (j = 0..c, c <= 63)
#define MAXSEG 6   // max number of base-Q lengths spanned by one base-P length
#define MAXCEN 64  // max number of allowed centre digits

// Division by an invariant d of numerators n < 2^63 (Granlund-Montgomery, N = 63):
//   kind 0: d = 2^sh            -> n >> sh
//   kind 1: m = ceil(2^(63+l)/d) -> mulhi(n, m) >> (l-1),  l = ceil(log2 d)
struct FastDiv {
  u64 m;
  u32 sh;
  u32 kind;
};

struct NumQ {
  u64 l[NLIMB];
};

// One base-Q length LQ inside the current base-P length.
struct SegInfo {
  NumQ lo;      // Q^(LQ-1)
  NumQ hi;      // Q^LQ - 1
  u32 LQ;       // number of base-Q digits
  u32 allowed;  // 0 => skip (parity / prime rules)
  u32 S;        // number of top digits extracted = min(c, LQ)
  u32 ia;       // top-S extraction: a = LQ - S, ia = a / c
  u32 oa;       //                   oa = a % c
  u32 iz;       // zeroing the low (LQ - t) digits: iz = (LQ-t)/c
  u32 oz;       //                                  oz = (LQ-t)%c
  u32 zt2;      // v2 fast stage-1 test: floor((Zb2 - 1) / Q^(LQ-S)) + 2
  u64 wmax2;    // v2 window path: W(Wmax) + 2 (W = top-S-digit window value, see AhiWin)
  u32 wslot;    // v2 window path: index of this segment's row of window values of the A_lo parts
  u32 pad;
};

struct Params {
  u64 rho;  // Q^c
  u64 Dt;   // number of table buckets
  u64 gt;   // gcd(P^k, Q^t)
  FastDiv gtdiv;
  u32 Q, c, P, k;
  u32 m, hm, hasCenter, NC;  // middle length, middle pairs, centre?, #centre digits
  u32 t, ueff, gmode, nseg;  // key digits, check digits, gcd(P,Q)>1?, #segments
  u32 qbits, revR, recLoN, pad1;  // Q = 2^qbits (0 if not), reversal chunk digits, #low reconstruction rows
  FastDiv recDiv;                  // division by recLoN (index -> (hi, lo) reconstruction split)
  u64 qpow[MAXQP];
  FastDiv qdiv[MAXQP];
  u64 gs[MAXQP];  // gcd(P^k, Q^s)
  FastDiv gsdiv[MAXQP];
  u32 ndlo[68];  // ndlo[b] = #base-Q digits of 2^(b-1)
  u32 centerDig[MAXCEN];
  NumQ Wmax;  // (P^m - 1) * P^k
  SegInfo seg[MAXSEG];
  // ---- v2 (residue-class partitioned) search; t = r + tp there --------------------------------
  u64 Qr;       // Q^r: number of classes (N mod Q^r)
  u32 r, tp;    // class digits, key digits inside a class
  u32 khi, klo; // outer digits split: A = (A_hi, A_lo)
  u32 h1, nB1;  // middle split: B = (B1: first h1 middle pairs, B2: the rest + centre)
  u32 nB2, w;   // |B2|, classes per batch
  u32 v2u, v2cb;  // check digits stored in an entry; width in bits of the entry's check field
  FastDiv nB2div;  // idxB -> (b1, b2)
  NumQ Zb2;        // bound on the B2 part of M * P^k: N in [C + B1part, C + B1part + Zb2)
  u32 r0;         // low base-Q digits skipped by the class (1 when Q = 2 and P is odd: N, V odd)
  u32 v2j;        // region build: a region is Q^v2j consecutive buckets of a batch table
  u32 v2rcap;     // region build: middles per region (0 = count/scan/scatter build)
  u32 v2fast;     // stage-1 test from the top digits of the B1 part only (recB1t, SegInfo.zt2):
                  // 1 = recB1t holds u32 values, 2 = u16 values (packed); 0 = full test (recB1)
  u32 v2mq;       // bucket masks: bit b of a bucket's mask byte is set when one of its entries has
                  // low v2mq check digits b (Q^v2mq <= 8); 0 = no masks
  u32 v2slots;    // 1: region-built batches use the slot table (see V2_SLOTK)
};

// Parameter access.  The GPU build defines SPEC_* (values of the current search) so that the
// Metal compiler sees constants; the CPU build reads the Params struct.
#ifdef SPEC_Q
#define PRM_R0 ((u32)SPEC_R0)
#define PRM_R ((u32)SPEC_R)
#define PRM_TP ((u32)SPEC_TP)
#define PRM_V2U ((u32)SPEC_V2U)
#define PRM_V2CB ((u32)SPEC_V2CB)
#define PRM_Q ((u32)SPEC_Q)
#define PRM_P ((u32)SPEC_P)
#define PRM_C ((u32)SPEC_C)
#define PRM_RHO ((u64)SPEC_RHO)
#define PRM_QBITS ((u32)SPEC_QBITS)
#define PRM_GMODE ((u32)SPEC_GMODE)
#define PRM_T ((u32)SPEC_T)
#define PRM_UEFF ((u32)SPEC_UEFF)
#define PRM_NSEG ((u32)SPEC_NSEG)
#define PRM_REVR ((u32)SPEC_REVR)
#else
#define PRM_R0 (p.r0)
#define PRM_R (p.r)
#define PRM_TP (p.tp)
#define PRM_V2U (p.v2u)
#define PRM_V2CB (p.v2cb)
#define PRM_Q (p.Q)
#define PRM_P (p.P)
#define PRM_C (p.c)
#define PRM_RHO (p.rho)
#define PRM_QBITS (p.qbits)
#define PRM_GMODE (p.gmode)
#define PRM_T (p.t)
#define PRM_UEFF (p.ueff)
#define PRM_NSEG (p.nseg)
#define PRM_REVR (p.revR)
#endif
// stage profiling of the v2 GPU kernels (DBPAL_V2PROF >= 3; 0 = normal operation)
#ifdef SPEC_PROF
#define V2PROF ((u32)SPEC_PROF)
#else
#define V2PROF 0u
#endif

FN u64 fdiv(u64 n, FastDiv d) { return d.kind ? (MULHI64(n, d.m) >> d.sh) : (n >> d.sh); }

// x / Q^j, x mod Q^j, x * Q^j  (shifts and masks when Q is a power of two)
#define QDIV(x, j) (PRM_QBITS ? ((x) >> ((j) * PRM_QBITS)) : fdiv((x), p.qdiv[(j)]))
#define QMUL(x, j) (PRM_QBITS ? ((x) << ((j) * PRM_QBITS)) : (x) * p.qpow[(j)])
#define QMOD(x, j) (PRM_QBITS ? ((x) & ((((u64)1) << ((j) * PRM_QBITS)) - 1)) : (x) - fdiv((x), p.qdiv[(j)]) * p.qpow[(j)])

// Powers of Q at the digit positions of the v2 hot paths.  The GPU build bakes them in (SPEC_QP_*),
// so a division by one of them is a division by a constant (compiled to a multiply-high, and to a
// 32-bit one when the operand is 32-bit); the CPU build reads the tables.  QDIVK(x, j, QPJ) = x / Q^j
// with QPJ = Q^j such a constant.
#ifdef SPEC_Q
#define QP_REVR ((u64)SPEC_QP_REVR)  // Q^revR (reversal chunk)
#define QP_R0R ((u64)SPEC_QP_R0R)    // Q^(r0 + r)
#define QP_TP ((u64)SPEC_QP_TP)      // Q^tp
#define QP_V2U ((u64)SPEC_QP_V2U)    // Q^v2u
#define QP_RT ((u64)SPEC_QP_RT)      // Q^(r0 + r + tp)
#define QP_NLOW ((u64)SPEC_QP_NLOW)  // Q^(r0 + r + tp + v2u)
#define QP_V2J ((u64)SPEC_QP_V2J)    // Q^v2j (region size)
#define PRM_K32 ((u32)SPEC_K32)        // largest k with Q^k < 2^32
#define QP_K32 ((u64)SPEC_QP_K32)      // Q^K32
// A 64-bit division by a constant stays a multiply-high by the precomputed reciprocal: Apple's GPU
// compiler turns a 64-bit x / constant into a software division (~50x slower).  32-bit divisions by a
// constant are cheap on both GPUs (one 32-bit multiply-high), hence the 32-bit variants.
#define QDIVK(x, j, QPJ) QDIV(x, j)
#define QDIV32K(x, j, QPJ) ((u32)(x) / (u32)(QPJ))  // x < 2^32
// x / Q^j with 32-bit arithmetic whenever x and Q^j fit (for operands that are small for every thread)
#define QDIVKS(x, j, QPJ) (PRM_QBITS ? ((x) >> ((j) * PRM_QBITS)) \
    : (((x) <= 0xffffffffull && (QPJ) <= 0xffffffffull) ? (u64)((u32)(x) / (u32)(QPJ)) : fdiv((x), p.qdiv[(j)])))
#else
#define QP_REVR (p.qpow[p.revR])
#define QP_R0R (p.qpow[p.r0 + p.r])
#define QP_TP (p.qpow[p.tp])
#define QP_V2U (p.qpow[p.v2u])
#define QP_RT (p.qpow[p.r0 + p.r + p.tp])
#define QP_NLOW (p.qpow[UMIN(p.r0 + p.r + p.tp + p.v2u, (u32)(MAXQP - 1))])
#define QP_V2J (p.qpow[p.v2j])
#define QDIVK(x, j, QPJ) QDIV(x, j)
#define QDIV32K(x, j, QPJ) ((u32)QDIV((u64)(x), j))
#define QDIVKS(x, j, QPJ) QDIV(x, j)
#endif

#if NLIMB == 3
FN u64 limb(NumQ x, u32 i) { return i == 0 ? x.l[0] : (i == 1 ? x.l[1] : x.l[2]); }
#else
FN u64 limb(NumQ x, u32 i) { return i == 0 ? x.l[0] : (i == 1 ? x.l[1] : (i == 2 ? x.l[2] : x.l[3])); }
#endif

FN NumQ nq_add(NumQ a, NumQ b, u64 rho) {
  NumQ r;
  u64 cy = 0;
  for (int i = 0; i < NLIMB; i++) {
    u64 s = a.l[i] + b.l[i] + cy;
    cy = (s >= rho) ? 1 : 0;
    r.l[i] = cy ? s - rho : s;
  }
  return r;
}

FN NumQ nq_sub1(NumQ a, u64 rho) {  // a - 1, a > 0
  bool borrow = true;
  for (int i = 0; i < NLIMB; i++) {
    if (borrow) {
      if (a.l[i] > 0) {
        a.l[i] -= 1;
        borrow = false;
      } else {
        a.l[i] = rho - 1;
      }
    }
  }
  return a;
}

FN int nq_cmp(NumQ a, NumQ b) {
  for (int i = NLIMB - 1; i >= 0; i--)
    if (a.l[i] != b.l[i]) return a.l[i] < b.l[i] ? -1 : 1;
  return 0;
}

// x with its low z digits cleared (z = iz*c + oz)
FN NumQ nq_zero_low(NumQ x, u32 iz, u32 oz, PCONST const Params& p) {
  NumQ r;
  for (int i = 0; i < NLIMB; i++) {
    u64 v = x.l[i];
    if ((u32)i < iz)
      v = 0;
    else if ((u32)i == iz)
      v = v - QMOD(v, oz);
    r.l[i] = v;
  }
  return r;
}

// Value of the top S digits of x (positions a..a+S-1, a = ia*c + oa), S <= c, x < Q^(a+S).
FN u64 nq_top(NumQ x, u32 ia, u32 oa, PCONST const Params& p) {
  u64 v = QDIV(limb(x, ia), oa);
  if (ia + 1 < NLIMB) v += QMUL(limb(x, ia + 1), PRM_C - oa);
  return v;
}

// Digits [pos, pos+cnt) of x as a number (cnt <= c).
FN u64 nq_get(NumQ x, u32 pos, u32 cnt, PCONST const Params& p) {
  u32 ia = pos / PRM_C, oa = pos - ia * PRM_C;
  u64 lo = QDIV(limb(x, ia), oa);
  u32 avail = PRM_C - oa;
  if (cnt <= avail) return QMOD(lo, cnt);
  u32 need = cnt - avail;
  u64 hi = (ia + 1 < NLIMB) ? limb(x, ia + 1) : 0;
  hi = QMOD(hi, need);
  return lo + QMUL(hi, avail);
}

// Number of base-Q digits of d >= 1 (d < rho).
FN u32 ndigits(u64 d, PCONST const Params& p) {
  u32 b = 64 - CLZ64(d);
  u32 j = p.ndlo[b];
  while (j < 64 && p.qpow[j] <= d) j++;
  return j;
}

// Shared leading digits of the S-digit numbers x <= y; T receives their common prefix.
FN u32 shared_prefix(u64 x, u64 y, u32 S, PCONST const Params& p, TH u64& T) {
  if (x == y) {
    T = x;
    return S;
  }
  if (PRM_QBITS) {
    u32 lb = 64 - CLZ64(x ^ y);
    u32 j = (lb + PRM_QBITS - 1) / PRM_QBITS;
    T = x >> (j * PRM_QBITS);
    return S - j;
  }
  u32 j = ndigits(y - x, p);
  for (;;) {
    // floor(y / Q^j) == qx  <=>  y - qx * Q^j < Q^j  (as qx * Q^j <= x <= y): one division, not two
    u64 qx = fdiv(x, p.qdiv[j]);
    if (y - qx * p.qpow[j] < p.qpow[j]) {
      T = qx;
      return S - j;
    }
    j++;
  }
}

// rev_s(T): the s-digit reversal of T (T < Q^s).
// rev_s(T) in 64-bit chunks of revR digits: for Q = 2^b every step is a shift or a mask
FN u64 rev_digits64(u64 T, u32 s, PCONST const Params& p, PDEV const u32* revtab) {
  u64 R = 0;
  const u32 r = PRM_REVR;
  while (s >= r) {
    u64 q = QDIV(T, r);
    R = QMUL(R, r) + revtab[T - QMUL(q, r)];
    T = q;
    s -= r;
  }
  if (s) R = QMUL(R, s) + QDIV((u64)revtab[T], r - s);
  return R;
}

// rev_s(t) of a 32-bit t (32-bit divisions by the constant Q^revR in the GPU build)
FN u64 rev_digits32(u32 t, u32 s, PCONST const Params& p, PDEV const u32* revtab) {
  u64 R = 0;
  const u32 r = PRM_REVR;
  while (s >= r) {
    u32 q = QDIV32K(t, r, QP_REVR);
    R = R * QP_REVR + revtab[t - q * (u32)QP_REVR];
    t = q;
    s -= r;
  }
  if (s) {  // revtab[t] = rev_r(t) = rev_s(t) * Q^(r - s)
    u32 x = revtab[t];
    for (u32 i = s; i < r; i++) x = QDIV32K(x, 1, PRM_Q);
    R = QMUL(R, s) + x;
  }
  return R;
}

// REV_CHUNK64 (kernel define, for measurements): the 64-bit chunk loop for every Q
#ifndef REV_CHUNK64
#define REV_CHUNK64 0
#endif

FN u64 rev_digits(u64 T, u32 s, PCONST const Params& p, PDEV const u32* revtab) {
  if (s == 0) return 0;
  if (PRM_Q == 2) return RBIT64(T) >> (64 - s);
#ifdef SPEC_Q
  // Q = 2^b: the 64-bit loop is all shifts, and the 32-bit splits only add branches and a
  // reciprocal multiply ((10,16) v1, Q = 16: 6% slower on CUDA, 30% on Metal with the splits)
  if (PRM_QBITS || REV_CHUNK64) return rev_digits64(T, s, p, revtab);
  // otherwise 32-bit divisions by constants where T fits (Metal divides 64-bit numbers in software)
  if (T <= 0xffffffffull) return rev_digits32((u32)T, s, p, revtab);
  if (s <= 2 * PRM_K32) {  // T = hi * Q^k + lo, hi and lo 32-bit (k = K32): rev_k(lo) * Q^(s-k) + rev_(s-k)(hi)
    u64 hi = fdiv(T, p.qdiv[PRM_K32]);
    u32 lo = (u32)(T - hi * QP_K32);
    return rev_digits32(lo, PRM_K32, p, revtab) * p.qpow[s - PRM_K32] + rev_digits32((u32)hi, s - PRM_K32, p, revtab);
  }
  u64 R = 0;
  u32 r = PRM_REVR;
  while (s >= r && T > 0xffffffffull) {  // 64-bit chunks while T is wide
    u64 q = QDIVK(T, r, QP_REVR);
    u64 ch = T - q * QP_REVR;
    R = R * QP_REVR + revtab[ch];
    T = q;
    s -= r;
  }
  u32 t = (u32)T;  // then 32-bit divisions by the constant Q^revR
  while (s >= r) {
    u32 q = QDIV32K(t, r, QP_REVR);
    R = R * QP_REVR + revtab[t - q * (u32)QP_REVR];
    t = q;
    s -= r;
  }
  if (s) R = QMUL(R, s) + QDIV((u64)revtab[t], r - s);
  return R;
#else
  return rev_digits64(T, s, p, revtab);
#endif
}

FN bool nq_is_pal(NumQ N, PCONST const Params& p, PDEV const u32* revtab) {
  int top = NLIMB - 1;
  while (top > 0 && N.l[top] == 0) top--;
  if (N.l[top] == 0) return true;
  u32 L = (u32)top * PRM_C + ndigits(N.l[top], p);
  u32 hlen = L / 2, pos = 0;
  while (pos < hlen) {
    u32 cnt = UMIN(PRM_C, hlen - pos);
    u64 lowv = nq_get(N, pos, cnt, p);
    u64 highv = nq_get(N, L - pos - cnt, cnt, p);
    if (rev_digits(highv, cnt, p, revtab) != lowv) return false;
    pos += cnt;
  }
  return true;
}

// N = C + M * P^k for the middle with table index idx = hi * recLoN + lo
// (recHi[hi] / recLo[lo] hold the precomputed contributions of the two halves of the middle).
FN NumQ reconstruct(NumQ C, u32 idx, PCONST const Params& p, PDEV const NumQ* recHi, PDEV const NumQ* recLo) {
  u32 hi = (u32)fdiv(idx, p.recDiv);
  u32 lo = idx - hi * p.recLoN;
  return nq_add(nq_add(C, recHi[hi], PRM_RHO), recLo[lo], PRM_RHO);
}

// A bucket probe prepared for one piece of a node interval.
struct ProbeReq {
  u64 key;  // bucket
  u64 dh;   // required check digits (mod Q^uu)
  u32 uu;   // number of usable check digits
  u32 flag; // 1 = probe, 2 = overflow (s < t; never produced by the planner's t)
};

// Piece [a, b] of a node interval, entirely inside one level-t block of segment sg.
FN ProbeReq prep_piece(NumQ C, NumQ a, NumQ b, PCONST const SegInfo& sg, PCONST const Params& p,
                       PDEV const u32* revtab) {
  ProbeReq rq;
  rq.key = 0;
  rq.dh = 0;
  rq.uu = 0;
  rq.flag = 0;
  u64 x = nq_top(a, sg.ia, sg.oa, p), y = nq_top(b, sg.ia, sg.oa, p);
  u64 T;
  u32 s = shared_prefix(x, y, sg.S, p, T);
  if (s < PRM_T) {
    rq.flag = 2;
    return rq;
  }
  u64 R = rev_digits(T, s, p, revtab);
  u64 c0 = C.l[0];
  u64 diff = (R >= c0) ? (R - c0) : (R + (PRM_RHO - c0));  // (rev(T) - C) mod Q^c
  if (PRM_GMODE) {
    u64 q = fdiv(diff, p.gsdiv[s]);
    if (diff != q * p.gs[s]) return rq;  // N == C (mod P^k) contradicts N == rev(T) (mod Q^s)
  }
  u64 qt = QDIV(diff, PRM_T);
  u64 lowt = diff - QMUL(qt, PRM_T);
  rq.key = PRM_GMODE ? fdiv(lowt, p.gtdiv) : lowt;
  rq.uu = UMIN(s - PRM_T, PRM_UEFF);
  rq.dh = QMOD(qt, rq.uu);
  rq.flag = 1;
  return rq;
}

// Full test of one candidate (entry index idx of node C).
template <typename Sink>
FN void check_candidate(NumQ C, u32 idx, PCONST const Params& p, PDEV const u32* revtab, PDEV const NumQ* recHi,
                        PDEV const NumQ* recLo, TH Sink& sink) {
  NumQ N = reconstruct(C, idx, p, recHi, recLo);
  if (nq_is_pal(N, p, revtab)) sink.emit(N);
}

// Scan bucket entries [beg, end) of a prepared probe; entries whose check digits agree are
// handed to sink.candidate(C, idx) (immediate full test on the CPU, deferred on the GPU).
template <typename Sink>
FN void scan_bucket(ProbeReq rq, u32 beg, u32 end, NumQ C, PCONST const Params& p, PDEV const u64* ents,
                    TH Sink& sink) {
  sink.probes += 1;
  for (u32 i = beg; i < end; i++) {
    u64 e = ents[i];
    u64 chk = e & 0xffffffffull;
    if (QMOD(chk, rq.uu) != rq.dh) continue;  // (a uu == 0 / uu == ueff shortcut here was 1.5% slower)
    sink.cands += 1;
    sink.candidate(C, (u32)(e >> 32));
  }
}

template <typename Sink>
FN void run_probe(ProbeReq rq, NumQ C, PCONST const Params& p, PDEV const u32* offs, PDEV const u64* ents,
                  TH Sink& sink) {
  scan_bucket(rq, offs[rq.key], offs[rq.key + 1], C, p, ents, sink);
}

// Enumerate the pieces of node C (split at base-Q length and level-t block boundaries)
// and hand each prepared probe to out.add(rq).
// The segment loop of node_requests, fully unrolled on the GPUs (PRM_NSEG is a constant there): each
// segment's fields become constants.  The compilers stopped unrolling it by themselves when the
// probe code grew (CUDA, (10,12) v1: 3.6% slower).  SEG_UNROLL= (empty) turns it off.
#ifndef SEG_UNROLL
#if defined(__METAL_VERSION__) || defined(__CUDACC_RTC__) || defined(__CUDACC__)
#define SEG_UNROLL _Pragma("unroll")
#else
#define SEG_UNROLL
#endif
#endif

template <typename Out>
FN void node_requests(NumQ C, PCONST const Params& p, PDEV const u32* revtab, TH Out& out) {
  NumQ lo = C, hi = nq_add(C, p.Wmax, PRM_RHO);
  SEG_UNROLL
  for (u32 si = 0; si < PRM_NSEG; si++) {
    PCONST const SegInfo& sg = p.seg[si];
    if (nq_cmp(hi, sg.lo) < 0) break;
    if (!sg.allowed || nq_cmp(lo, sg.hi) > 0) continue;
    NumQ a = nq_cmp(lo, sg.lo) < 0 ? sg.lo : lo;
    NumQ b = nq_cmp(hi, sg.hi) > 0 ? sg.hi : hi;
    for (;;) {  // top piece first
      NumQ beta = nq_zero_low(b, sg.iz, sg.oz, p);
      bool last = nq_cmp(beta, a) <= 0;
      ProbeReq rq = prep_piece(C, last ? a : beta, b, sg, p, revtab);
      if (rq.flag) out.add(rq);
      if (last) break;
      b = nq_sub1(beta, PRM_RHO);
    }
  }
}

// =============================================================================================
// v2: residue-class partitioned meet in the middle (coprime P, Q).
//
//   N = C_hi + C_lo + M * P^k.  Every N lies in one "A_hi piece" (A_hi interval cut at base-Q
//   length and level-r boundaries), whose top r digits fix N mod Q^r = Rr.  The class of N is
//   cls = V(B) mod Q^r = (Rr - C_hi - C_lo) mod Q^r.  Classes are processed in batches
//   [c0, c0 + w): only middles B and outer parts A_lo of those classes are generated, so the
//   bucket table of a batch is small (cache resident) while the total work stays ~ |A| + |B|.
// =============================================================================================
struct AhiPiece {
  NumQ C;   // C_hi
  NumQ a;   // piece range (one base-Q length, one level-(r0+r) block)
  NumQ b;
  u64 Rr;   // class base: ((N - C_hi) mod Q^(r0+r)) div Q^r0 for every N in the piece
  u32 seg;  // segment index
  u32 pad;
};

// region build: at most V2_QJMAX buckets per region (the pass-2 counters live in threadgroup memory)
#define V2_QJMAX 2048
// Slot table: bucket key is slots[key * V2_SLOTK ..] -- one aligned 64-byte line, so a probe costs one
// random line instead of an offset lookup plus an unaligned run (GPUs fetch random data by line).
// Unused slots hold ~0; a bucket with more than V2_SLOTK entries keeps V2_SLOTK - 1 of them and, in
// its last slot, a marker (bit 63 | start << 16 | count) for the rest in the batch's overflow area.
// Entries never have bit 63 set (the planner keeps index bits + check bits <= 63).
#define V2_SLOTK 8
// region pass 1: appends per thread whose atomics are issued together
#ifndef V2_BPU
#define V2_BPU 8
#endif

// v2 entry: (index of B << v2cb) | check digits (index < 2^(64 - v2cb); v2cb = 20 unless |B| >= 2^44)
#define V2_IDX(e) ((e) >> PRM_V2CB)
#define V2_CHK(e) ((e) & ((((u64)1) << PRM_V2CB) - 1))

// Stage-1 test of a candidate: N lies in [X, X + Zb2) with X = C + B1-part, so the shared top
// digits of X and X + Zb2 - 1 are N's top digits; their reversal must equal N's low digits,
// which are known from C and the entry ((C + V) mod Q^nlow).  Returns false if they differ.
FN bool v2_prefilter(NumQ C, u64 idxB, u64 Vlow, u32 nlow, PCONST const SegInfo& sg, PCONST const Params& p,
                     PDEV const u32* revtab, PDEV const NumQ* recB1) {
  u64 b1 = fdiv(idxB, p.nB2div);
  NumQ X = nq_add(C, recB1[b1], PRM_RHO);
  NumQ Y = nq_sub1(nq_add(X, p.Zb2, PRM_RHO), PRM_RHO);
  if (nq_cmp(X, sg.lo) < 0 || nq_cmp(Y, sg.hi) > 0) return true;  // not inside one base-Q length
  u64 x = nq_top(X, sg.ia, sg.oa, p), y = nq_top(Y, sg.ia, sg.oa, p);
  u64 T;
  u32 s = shared_prefix(x, y, sg.S, p, T);
  u64 R = rev_digits(T, s, p, revtab);
  u32 n = UMIN(s, nlow);
  u64 c0 = QMOD(C.l[0], nlow);
  u64 Nlow = c0 + QMOD(Vlow, nlow);
  return QMOD(Nlow, n) == QMOD(R, n);
}

// The same test from top digits only.  With a = LQ - S (the top-S window of segment sg),
// Ct = floor(C / Q^a) and recB1t[b1] = floor(B1part / Q^a), the window values of X = C + B1part and
// Y = X + Zb2 - 1 lie in [lo, lo + zt2] with lo = Ct + recB1t[b1] (zt2 covers both carries), so
// the digits shared by lo and lo + zt2 are top digits of N: never stricter than v2_prefilter.
// c0n = C mod Q^nlow (once per probe) and Vlow = V mod Q^nlow (both < Q^nlow, nlow = r0 + r + tp + v2u).
FN bool v2_prefilter_fast(u64 Ct, u64 c0n, u64 idxB, u64 Vlow, u32 nlow, PCONST const SegInfo& sg, u32 segi,
                          PCONST const Params& p, PDEV const u32* revtab, PDEV const u32* recB1t, u32 slack = 0) {
  u64 b1 = fdiv(idxB, p.nB2div);
  u64 i = (u64)segi * p.nB1 + b1;
  u64 lo = Ct + (p.v2fast == 2 ? (u64)((PDEV const u16*)recB1t)[i] : (u64)recB1t[i]);
  u64 hi = lo + sg.zt2 + slack;  // slack: Ct may be one less than floor(C / Q^a) (window path)
  if (lo < p.qpow[sg.S - 1] || hi >= p.qpow[sg.S]) return true;  // may leave the base-Q length
  u64 T;
  u32 s = shared_prefix(lo, hi, sg.S, p, T);
  u64 Nlow = c0n + Vlow;  // (C + V) mod Q^nlow
  if (Nlow >= QP_NLOW) Nlow -= QP_NLOW;
  if (s >= nlow) {  // the low nlow digits of rev_s(T) are the reversal of T's top nlow digits
    if (s > nlow) T = QDIV(T, s - nlow);
    return rev_digits(T, nlow, p, revtab) == Nlow;
  }
  return rev_digits(T, s, p, revtab) == QMOD(Nlow, s);
}

// Stage-1 test of the window path, as a range test.  N's top S digits (its window value W) lie in
// [lo, hi] with lo = Ct + recB1t[b1] and hi = lo + zt2 + 1 (as in v2_prefilter_fast, slack 1).  For N
// to be a palindrome its top n = min(S, nlow) digits must equal target = rev_n((C + V) mod Q^n), i.e.
// floor(W / Q^(S - n)) = target, which needs target * Q^d <= hi and (target + 1) * Q^d > lo (d = S - n).
// Only impossible candidates fail, and the test is at least as strict as comparing the shared prefix.
// With A = (C mod Q^nlow) + (V mod Q^rt) per probe, (C + V) mod Q^nlow = A_lo + ((Ah + chk) mod Q^v2u) * Q^rt
// (A_lo = A mod Q^rt, Ah = A / Q^rt < 2 Q^v2u), so target = rev_rt(A_lo) * Q^k + rev_k(...) with
// k = n - rt: RL = rev_rt(A_lo) once per probe, and only the k check digits are reversed per entry.
FN bool v2_stage1_w(u64 Ct, u64 RL, u64 Ah, u64 idxB, u64 chk, PCONST const SegInfo& sg, u32 segi,
                    PCONST const Params& p, PDEV const u32* revtab, PDEV const u32* recB1t) {
  const u32 rt = PRM_R0 + PRM_R + PRM_TP;
  u64 b1 = fdiv(idxB, p.nB2div);
  u64 i = (u64)segi * p.nB1 + b1;
  // (DBPAL_V2PROF=8, profiling: the same test without the B1 table read)
  u64 lo = Ct + (V2PROF == 8 ? (u64)(b1 & 1) : p.v2fast == 2 ? (u64)((PDEV const u16*)recB1t)[i] : (u64)recB1t[i]);
  u64 hi = lo + sg.zt2 + 1;
  if (lo < p.qpow[sg.S - 1] || hi >= p.qpow[sg.S]) return true;  // may leave the base-Q length
  const u32 n = UMIN(sg.S, rt + PRM_V2U);
  if (n < rt) return true;  // (the window always holds the key digits; stay conservative)
  const u32 k = n - rt;
  u64 Y = Ah + chk;  // < 3 Q^v2u
  while (Y >= QP_V2U) Y -= QP_V2U;
  if (k < PRM_V2U) Y = QMOD(Y, k);
  const u64 target = RL * p.qpow[k] + rev_digits(Y, k, p, revtab);
  const u64 qd = p.qpow[sg.S - n];
  return target * qd <= hi && (target + 1) * qd > lo;
}

// N = C + M * P^k for middle index idxB = b1 * nB2 + b2 (B2 part rebuilt from its digits).
FN NumQ v2_rebuild(NumQ C, u64 idxB, PCONST const Params& p, PDEV const NumQ* recB1, PDEV const NumQ* midW,
                   PDEV const NumQ* cenW) {
  u64 b1 = fdiv(idxB, p.nB2div);
  u32 b2 = (u32)(idxB - b1 * p.nB2);  // nB2 < 2^32: 32-bit digit arithmetic (64-bit / is slow on GPUs)
  NumQ N = nq_add(C, recB1[b1], PRM_RHO);
  if (p.hasCenter) {
    u32 q = b2 / p.NC;
    u32 cd = p.centerDig[b2 - q * p.NC];
    b2 = q;
    if (cd) N = nq_add(N, cenW[cd], PRM_RHO);
  }
  for (int j = (int)p.hm - 1; j >= (int)p.h1; j--) {
    u32 q = b2 / PRM_P;
    u32 e = b2 - q * PRM_P;
    b2 = q;
    if (e) N = nq_add(N, midW[(u32)j * PRM_P + e], PRM_RHO);
  }
  return N;
}

// Bucket ranges of a batch table: one u32 start per bucket (bucket key = [A[key], A[key+1])), or,
// after a region build, one u32 start per region plus u16 offsets inside it (Q^v2j + 1 per region):
// half the footprint for the first of a probe's two dependent random reads.
struct V2Tab {
  PDEV const u32* A;
  PDEV const u32* regBase;
  PDEV const u16* off16;
  PDEV const u8* mask;  // bucket masks (region-built batches with p.v2mq > 0)
  PDEV const u64* slots;  // slot table and its overflow area (region-built batches with p.v2slots)
  PDEV const u64* ovf;
  u32 regional, qj1, useMask, useSlots;
  u32 ovfCap;  // size of the overflow area (a batch that overran it is flagged and rebuilt: skip)
  u32 pad;
};

// The bits of a bucket mask that agree with a probe's uu known check digits dh: when the bucket's
// mask has none of them, no entry can pass the check and the bucket itself is not read (about half
// the probes find nothing, and the mask array is 1/8 of the size of the entries).
FN u32 v2_mask_pattern(u64 dh, u32 uu, PCONST const Params& p) {
  const u32 k = UMIN(uu, p.v2mq);
  const u32 step = (u32)p.qpow[k], top = (u32)p.qpow[p.v2mq];
  u32 pat = 0;
  for (u32 b = (u32)QMOD(dh, k); b < top; b += step) pat |= 1u << b;
  return pat;
}

FN void v2_bucket(V2Tab tab, u64 key, PCONST const Params& p, TH u32& beg, TH u32& end) {
  if (tab.regional) {
    u64 reg = QDIV(key, p.v2j);
    PDEV const u16* o = tab.off16 + reg * tab.qj1 + (key - QMUL(reg, p.v2j));
    u32 rb = tab.regBase[reg];
    beg = rb + o[0];
    end = rb + o[1];
  } else {
    beg = tab.A[key];
    end = tab.A[key + 1];
  }
}

// one bucket entry against a probe of node C: check digits, stage-1 test, candidate
template <typename Sink>
FN void v2_entry(u64 e, u64 dh, u32 uu, u64 dlow, u32 rt, NumQ C, u64 Ct, u64 c0l, PCONST const SegInfo& sg, u32 segi,
                 PCONST const Params& p, PDEV const u32* revtab, TH Sink& sink) {
  u64 chk = V2_CHK(e);
  if (uu && (uu >= PRM_V2U ? chk : QMOD(chk, uu)) != dh) return;  // chk < Q^v2u
  sink.cands += 1;
  if (V2PROF == 4) return;  // profiling: table access, no stage-1 test
  // stage 1: the leading middle digits (B1) fix more top digits of N than the node did;
  // compare them with the low digits of N = C + V known from the entry
  u64 Vlow = dlow + QMUL(chk, rt);
  if (p.v2fast ? !v2_prefilter_fast(Ct, QMOD(c0l, rt + PRM_V2U), V2_IDX(e), Vlow, rt + PRM_V2U, sg, segi, p, revtab, sink.recB1t)
               : !v2_prefilter(C, V2_IDX(e), Vlow, rt + PRM_V2U, sg, p, revtab, sink.recB1))
    return;
  sink.pre += 1;
  sink.candidate(C, V2_IDX(e));
}

// One node piece [a, b] (inside one level-(r+tp) block): probe the batch table.
template <typename Sink>
FN void v2_piece(NumQ C, NumQ a, NumQ b, PCONST const SegInfo& sg, u32 segi, u64 c0, PCONST const Params& p,
                 PDEV const u32* revtab, V2Tab tab, PDEV const u64* bents, TH Sink& sink) {
  u64 x = nq_top(a, sg.ia, sg.oa, p), y = nq_top(b, sg.ia, sg.oa, p);
  u64 T;
  u32 s = shared_prefix(x, y, sg.S, p, T);
  u32 rt = PRM_R0 + PRM_R + PRM_TP;
  if (s < rt) {
    sink.overflow();
    return;
  }
  u64 R = rev_digits(T, s, p, revtab);
  u64 c0l = C.l[0];
  u64 diff = (R >= c0l) ? (R - c0l) : (R + (PRM_RHO - c0l));
  // digit fields of diff: class [r0, r0 + r), key [r0 + r, rt), check [rt, rt + uu)
  u64 q1 = QDIVK(diff, PRM_R0 + PRM_R, QP_R0R);
  u64 la = diff - q1 * QP_R0R;
  u64 cls = QDIV(la, PRM_R0) - c0;  // in [0, w) by construction of the batch
  if (cls >= (u64)p.w) {           // cannot happen; never index outside the batch table
    sink.overflow();
    return;
  }
  u64 q2 = QDIVK(q1, PRM_TP, QP_TP);  // diff / Q^rt
  u64 kd = q1 - q2 * QP_TP;
  u64 key = QMUL(cls, PRM_TP) + kd;
  u32 uu = UMIN(s - rt, PRM_V2U);
  u64 dh = uu ? QMOD(q2, uu) : 0;
  u64 dlow = la + kd * QP_R0R;  // V mod Q^(r+tp) for every entry of this bucket
  if (V2PROF == 3) {  // profiling: node arithmetic only, no table access
    sink.probes += 1;
    sink.cands += (u32)((key ^ dh ^ dlow) == 0x123456789ull);
    return;
  }
  sink.probes += 1;
  const u64 Ct = nq_top(C, sg.ia, sg.oa, p);
  if (tab.useSlots) {
    PDEV const u64* sl = tab.slots + key * V2_SLOTK;
    for (u32 i = 0; i < V2_SLOTK; i++) {
      u64 e = sl[i];
      if (e >> 63) {
        if (e != ~(u64)0) {  // overflow marker: the rest of the bucket
          u64 st = (e >> 16) & ((((u64)1) << 47) - 1);
          u32 cnt = (u32)(e & 0xffffu);
          if (st + cnt <= tab.ovfCap)
            for (u32 j = 0; j < cnt; j++) v2_entry(tab.ovf[st + j], dh, uu, dlow, rt, C, Ct, c0l, sg, segi, p, revtab, sink);
        }
        break;
      }
      v2_entry(e, dh, uu, dlow, rt, C, Ct, c0l, sg, segi, p, revtab, sink);
    }
    return;
  }
  if (tab.useMask && !(tab.mask[key] & v2_mask_pattern(dh, uu, p))) return;
  u32 beg, end;
  v2_bucket(tab, key, p, beg, end);
  for (u32 i = beg; i < end; i++) v2_entry(bents[i], dh, uu, dlow, rt, C, Ct, c0l, sg, segi, p, revtab, sink);
}

// Node C = C_hi + C_lo, restricted to A_hi piece pc.
template <typename Sink>
FN void v2_node(NumQ C, NumQ pa, NumQ pb, u32 segi, u64 c0, PCONST const Params& p, PDEV const u32* revtab,
                V2Tab tab, PDEV const u64* bents, TH Sink& sink) {
  NumQ lo = C, hi = nq_add(C, p.Wmax, PRM_RHO);
  NumQ a = nq_cmp(lo, pa) < 0 ? pa : lo;
  NumQ b = nq_cmp(hi, pb) > 0 ? pb : hi;
  if (nq_cmp(a, b) > 0) return;
  PCONST const SegInfo& sg = p.seg[segi];
  for (;;) {  // split at level-(r+tp) blocks (iz/oz are set for t = r + tp)
    NumQ beta = nq_zero_low(b, sg.iz, sg.oz, p);
    bool last = nq_cmp(beta, a) <= 0;
    v2_piece(C, last ? a : beta, b, sg, segi, c0, p, revtab, tab, bents, sink);
    if (last) break;
    b = nq_sub1(beta, PRM_RHO);
  }
}

// ---- window path (GPU outer kernel) -----------------------------------------------------------
// A node C = C_hi + C_lo is handled through its segment's window W(x) = floor(x / Q^(LQ-S)) (the
// top-S-digit value) and its low limb C mod rho, both from one add of precomputed values.  Since
// W(C_hi) + W(C_lo) <= W(C) <= W(C_hi) + W(C_lo) + 1 and W(C + Wmax) <= W(C_hi) + W(C_lo) + W(Wmax) + 2,
// [X, X + wmax2] with X = W(C_hi) + W(C_lo) covers the node.  The node is clamped to the piece
// ([PL, PH] = window values of its ends: level-(r0+r) block or base-Q length boundaries, which are
// window-aligned; the A_hi interval's own ends never cut a node) and split at level-t block
// boundaries (window-aligned too), so every probe has s >= t exactly as in v2_node; the at most one
// extra window unit at either end can only add a probe or a candidate, never lose one.  The low limb
// is exact, so keys and check digits are unchanged.  Full numbers (AhiPiece, aloC) stay in memory
// for the deferred full tests.
struct AhiWin {
  u64 W;       // W(C_hi) in the piece's segment
  u64 lo;      // C_hi mod rho
  u64 PL, PH;  // the piece in window coordinates
  u32 seg, pad;
};

// one bucket entry against a window-path probe: check digits, stage-1 test, candidate
template <typename Sink>
FN void v2_entry_w(u64 e, u64 dh, u32 uu, u64 Ct, u64 RL, u64 Ah, PCONST const SegInfo& sg, u32 segi,
                   PCONST const Params& p, PDEV const u32* revtab, TH Sink& sink) {
  u64 chk = V2_CHK(e);
  if (uu && (uu >= PRM_V2U ? chk : QMOD(chk, uu)) != dh) return;  // chk < Q^v2u
  sink.cands += 1;
  if (V2PROF == 4 || V2PROF == 7) return;  // profiling: table access, no stage-1 test
  if (!v2_stage1_w(Ct, RL, Ah, V2_IDX(e), chk, sg, segi, p, revtab, sink.recB1t)) return;
  sink.pre += 1;
  sink.candidate_w(V2_IDX(e));
}

template <typename Sink>
FN void v2_piece_w(u64 Ct, u64 Clow, u64 x, u64 y, PCONST const SegInfo& sg, u32 segi, u64 c0,
                   PCONST const Params& p, PDEV const u32* revtab, V2Tab tab, PDEV const u64* bents, TH Sink& sink) {
  u64 T;
  u32 s = shared_prefix(x, y, sg.S, p, T);
  u32 rt = PRM_R0 + PRM_R + PRM_TP;
  if (s < rt) {
    sink.overflow();
    return;
  }
  u64 R = rev_digits(T, s, p, revtab);
  u64 diff = (R >= Clow) ? (R - Clow) : (R + (PRM_RHO - Clow));
  // digit fields of diff: class [r0, r0 + r), key [r0 + r, rt), check [rt, rt + uu)
  u64 q1 = QDIVK(diff, PRM_R0 + PRM_R, QP_R0R);
  u64 la = diff - q1 * QP_R0R;
  u64 cls = QDIV(la, PRM_R0) - c0;  // in [0, w) by construction of the batch
  if (cls >= (u64)p.w) {
    sink.overflow();
    return;
  }
  u64 q2 = QDIVK(q1, PRM_TP, QP_TP);  // diff / Q^rt
  u64 kd = q1 - q2 * QP_TP;
  u64 key = QMUL(cls, PRM_TP) + kd;
  u32 uu = UMIN(s - rt, PRM_V2U);
  u64 dh = uu ? QMOD(q2, uu) : 0;
  u64 dlow = la + kd * QP_R0R;
  if (V2PROF == 3) {  // profiling: node arithmetic only, no table access
    sink.probes += 1;
    sink.cands += (u32)((key ^ dh ^ dlow) == 0x123456789ull);
    return;
  }
  sink.probes += 1;
  const u64 c0n = Clow - QDIVK(Clow, rt + PRM_V2U, QP_NLOW) * QP_NLOW;  // C mod Q^nlow
  // stage-1 targets (v2_stage1_w): (C + V) mod Q^nlow = A_lo + ((A_hi + chk) mod Q^v2u) * Q^rt, A = c0n + dlow
  const u64 A = c0n + dlow;
  const u64 Ah = QDIVK(A, rt, QP_RT);
  // A mod Q^rt = R mod Q^rt (R = rev_s(T)), so rev_rt(A mod Q^rt) is just T's top rt digits
  const u64 RL = QDIV(T, s - rt);
  if (tab.useSlots) {
    PDEV const u64* sl = tab.slots + key * V2_SLOTK;
    for (u32 i = 0; i < V2_SLOTK; i++) {
      u64 e = sl[i];
      if (e >> 63) {
        if (e != ~(u64)0) {  // overflow marker: the rest of the bucket
          u64 st = (e >> 16) & ((((u64)1) << 47) - 1);
          u32 cnt = (u32)(e & 0xffffu);
          if (st + cnt <= tab.ovfCap)
            for (u32 j = 0; j < cnt; j++) v2_entry_w(tab.ovf[st + j], dh, uu, Ct, RL, Ah, sg, segi, p, revtab, sink);
        }
        break;
      }
      v2_entry_w(e, dh, uu, Ct, RL, Ah, sg, segi, p, revtab, sink);
    }
    return;
  }
  if (tab.useMask && !(tab.mask[key] & v2_mask_pattern(dh, uu, p))) return;
  u32 beg, end;
  v2_bucket(tab, key, p, beg, end);
  if (V2PROF == 6) {  // profiling: offsets only
    sink.cands += (u32)(beg == 0x7fffffffu);
    return;
  }
  for (u32 i = beg; i < end; i++) v2_entry_w(bents[i], dh, uu, Ct, RL, Ah, sg, segi, p, revtab, sink);
}

template <typename Sink>
FN void v2_node_w(u64 X, u64 Clow, u64 PL, u64 PH, u32 segi, u64 c0, PCONST const Params& p, PDEV const u32* revtab,
                  V2Tab tab, PDEV const u64* bents, TH Sink& sink) {
  PCONST const SegInfo& sg = p.seg[segi];
  u64 x = X > PL ? X : PL;
  u64 y = X + sg.wmax2;
  if (y > PH) y = PH;
  if (x > y) return;
  const u32 zb = sg.S - PRM_T;  // level-t blocks are Q^zb window units
  for (;;) {  // top piece first
    u64 beta = y - QMOD(y, zb);
    bool last = beta <= x;
    v2_piece_w(X, Clow, last ? x : beta, y, sg, segi, c0, p, revtab, tab, bents, sink);
    if (last) break;
    y = beta - 1;
  }
}

// key / check of a middle with V = M * P^k mod Q^c inside batch [c0, c0 + w)
FN u64 v2_key(u64 V, u64 c0, PCONST const Params& p) {
  return QMUL(QMOD(QDIV(V, PRM_R0), PRM_R) - c0, PRM_TP) + QMOD(QDIV(V, PRM_R0 + PRM_R), PRM_TP);
}
FN u64 v2_entry(u64 V, u64 idxB, PCONST const Params& p) {
  return (idxB << PRM_V2CB) | QMOD(QDIV(V, PRM_R0 + PRM_R + PRM_TP), PRM_V2U);
}
// Both at once (the GPU table build): one pass over V's digit fields, the same values as v2_key and
// v2_entry.  V / Q^rt < Q^(c - rt), so the check digits take a 32-bit division when that fits.
FN u64 v2_key_entry(u64 V, u64 c0, u64 idxB, PCONST const Params& p, TH u64& key) {
  u64 q1 = QDIVK(V, PRM_R0 + PRM_R, QP_R0R);
  u64 la = V - q1 * QP_R0R;
  u64 q2 = QDIVK(q1, PRM_TP, QP_TP);  // V / Q^rt
  key = QMUL(QDIV(la, PRM_R0) - c0, PRM_TP) + (q1 - q2 * QP_TP);
  return (idxB << PRM_V2CB) | (q2 - QDIVKS(q2, PRM_V2U, QP_V2U) * QP_V2U);
}
