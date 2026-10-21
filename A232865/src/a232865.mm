// =====================================================================================================
// a232865.mm -- search for new terms of OEIS A232865 / A125826 on Apple Silicon (CPU + Metal GPU)
// =====================================================================================================
//
// PROBLEM
//   A232865 lists the primes p = prime(m) such that m divides S(m) = prime(1)^7 + ... + prime(m)^7,
//   i.e. the average of the 7th powers of the first m primes is an integer. A125826 lists the indices
//   m. Heuristically S(m) mod m behaves like a random residue, so a hit happens with probability ~1/m
//   for odd m. Even m can never work: S(m) = 2^7 + (m-1 odd terms) == m-1 (mod 2), which is odd when
//   m is even. Terms are therefore very sparse (about (1/2)*ln(m2/m1) expected terms in (m1, m2]),
//   and every prime has to be enumerated.
//
// STATE
//   A search position is the triple (x, m, S):
//     x = all primes p <= x have been processed (x is a chunk boundary minus 1, normally odd),
//     m = pi(x), the number of those primes,
//     S = sum_{p <= x} p^7, exact. Near 1e17 this is ~2^450, so it is kept as a 512-bit integer
//         (8 x 64-bit limbs on the CPU, 16 x 32-bit limbs on the GPU).
//   The state file stores it as text ("x <dec>\nm <dec>\nS <hex>\n"). It is written atomically
//   (tmp + fsync + rename) every ~10 s, so a run can be killed at any moment and resumed exactly.
//   A starting state can come from a previous run or from the independent Lucy_Hedgehog computation
//   (src/lucy7.cpp + src/crt.py), which gives (x, pi(x), S(x)) for any x without sieving.
//
// PIPELINE (continuous; producers and the consumer run concurrently)
//   * The interval (x, end] is cut into chunks of C numbers (default 2^27); chunk c covers
//     [base0 + c*C, base0 + (c+1)*C) with base0 = x + 1. Chunk c lives in ring slot c % R.
//   * PRODUCERS fill ring slots. A producer claims a "segment" of LAMBDA consecutive chunks:
//       - CPU producer (cpu_segment): one primesieve iterator per segment, so the iterator is
//         initialised once per segment instead of once per chunk.
//       - GPU producer (gpu_segment): GPU segmented sieve (odd-only bitmap), compacted on the GPU.
//     Either way a chunk is stored as u16 prime gaps plus "group" descriptors. A group is up to G=512
//     consecutive primes with an anchor value, so each group can be processed independently.
//   * CONSUMER (main thread) takes the next B completed chunks in order (a "batch") and
//       1. pass 1 (GPU kernel group_sums, or CPU with --cpuarith): exact sum of p^7 of every group
//       2. CPU: exact prefix sums -> S before each group (pre[g])
//       3. pass 2 (GPU kernel group_test, or CPU with --cpuarith): walk every group again keeping
//          the exact running S, test m | S for every odd m, write the group's final S (ends[g])
//       4. checks (below), report hits, advance (x, m, S), save state / checkpoints.
//
// CORRECTNESS CHECKS (any failure aborts with a non-zero exit code; the state file is not advanced)
//   * every batch: ends[g] == pre[g+1] for all groups, and ends[last] == the new S. This proves pass 1
//     and pass 2 agree on every group sum.
//   * every batch: --spot random groups are recomputed on the CPU and compared with the pass-1 sums.
//   * --verify: the whole batch is recomputed single-threaded on the CPU (testing only, slow).
//   * outside this program: the final state of a range must equal the Lucy state at that boundary.
//
// OPTIONS (see struct Opts for defaults)
//   --x X --m M --S HEX   start state (or --state FILE, which takes precedence when the file exists)
//   --end E               last number to cover (inclusive)
//   --threads N           CPU sieve producers (default: all hardware threads)
//   --gpu N               GPU sieve producers (0..4)       --q1 Q   small/large sieving-prime split
//   --C --R --B --lambda --G   chunk size, ring slots, chunks per batch, chunks per segment, group size
//   --ppt N               large sieving primes per GPU thread
//   --qos 0/1             give GPU-feeding threads higher macOS QoS than CPU sieve threads
//   --cpuarith W          do the arithmetic on W CPU threads (independent of the GPU kernels)
//   --cpupass1 0/1        with --cpuarith: pass 1 on CPU (1) or on GPU (0, still verified per group)
//   --state --log --hits --checkpoints --ckevery --logevery   files and intervals
//   --spot K --verify     extra checks       --gpubench K   time each GPU sieve stage and exit
//
// EXIT CODES
//   0 done (prints "FINAL x .. m .. S .."); 1 bad options / Metal setup failure; 2 cannot write state;
//   4 sieve error (gap >= 2^16 or chunk capacity exceeded); 5 GPU command buffer failed;
//   6 pass-1/pass-2 mismatch; 7 GPU/CPU spot-check mismatch; 8 --verify mismatch;
//   9 group counts inconsistent; 10 group span >= 2^24 (power-sum kernel limit).
//
// LIMITS / ASSUMPTIONS
//   * p < 2^64 everywhere; the power-sum kernel needs the span of a group < 2^24 (checked, typical
//     ~2e4); prime gaps must fit in u16 (max prime gap below 2^64 is 1550).
//   * GPU sieving needs even chunk starts, x > 2^34, C a multiple of 2^19, LAMBDA*C/2 <= 2^31.
//     Otherwise the program falls back to CPU sieving.
//   * gapcap (ring capacity per chunk) is sized from the prime density at x with a 6% margin;
//     overflowing it is detected (exit 4), never silently ignored.
//
// BUILD
//   clang++ -O3 -mcpu=native -std=c++17 -fobjc-arc -I/opt/homebrew/include -L/opt/homebrew/lib
//           src/a232865.mm -lprimesieve -framework Metal -framework Foundation -o bin/a232865
//   The Metal shaders are compiled at run time from kShaderSrc, so no offline Metal toolchain is needed.
// =====================================================================================================
#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdarg>
#include <cmath>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <chrono>
#include <random>
#include <mutex>
#include <unistd.h>
#include <pthread/qos.h>


// ---- basic types ------------------------------------------------------------------------------------
typedef unsigned __int128 u128; typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16;

// Group: descriptor of up to G consecutive primes inside one chunk (24 bytes, layout shared with MSL).
//   anchor : the value the first gap is added to: the chunk start for the first group of a chunk,
//            otherwise the last prime of the previous group. prime_k = anchor + gaps[gstart..gstart+k].
//   pidx   : number of primes in the batch before this group. The consumer fills it; producers write
//            0. The m of the k-th prime (k = 0..count-1) of the group is m_batch + pidx + k + 1.
//   gstart : index of the group's first gap in the global gap ring (slot * gapcap + offset).
//   count  : number of primes in the group (0 for unused padding slots).
struct Group { u64 anchor; u64 pidx; u32 gstart; u32 count; };   // must match MSL struct


// ---- 512-bit unsigned integers on the CPU (little-endian 64-bit limbs) ------------------------------
// Big: value = sum w[i] * 2^(64 i). Used for S and for the per-group sums read back from the GPU
// (16 x u32 limbs on the GPU are the same bytes as 8 x u64 limbs on the little-endian CPU).
struct Big { u64 w[8]; };
// big_add: a += b (b = 8 limbs), modulo 2^512.
//   Failure modes: none detected; an overflow beyond 512 bits would wrap silently. S stays < 2^460
//   for x < 2.5e18, so this cannot happen in the intended range.
static inline void big_add(Big& a, const u64* b){ u64 c=0; for(int i=0;i<8;i++){ u128 z=(u128)a.w[i]+b[i]+c; a.w[i]=(u64)z; c=(u64)(z>>64);} }
// big_hex: lowercase hexadecimal of a without leading zeros ("0" for zero). Used for state files/logs.
static std::string big_hex(const Big& a){ char buf[17]; std::string s; for(int i=7;i>=0;i--){ snprintf(buf,sizeof buf,"%016llx",(unsigned long long)a.w[i]); s+=buf;} size_t k=s.find_first_not_of('0'); return k==std::string::npos? "0": s.substr(k); }
// big_from_hex: parse up to 128 hex digits (no "0x") into a.
//   Returns false (a partially filled) on an empty string, more than 128 digits, or a non-hex character.
static bool big_from_hex(Big& a, const std::string& h){ memset(&a,0,sizeof a); int n=(int)h.size(); if(n>128||n==0) return false; for(int i=0;i<n;i++){ char ch=h[n-1-i]; int v; if(ch>='0'&&ch<='9')v=ch-'0'; else if(ch>='a'&&ch<='f')v=ch-'a'+10; else if(ch>='A'&&ch<='F')v=ch-'A'+10; else return false; a.w[i/16]|=(u64)v<<(4*(i%16)); } return true; }

// ---- CPU reference arithmetic (spot checks / --verify) ----
// pow7_cpu: r = p^7 exactly as 7 x 64-bit limbs (p < 2^64 so p^7 < 2^448).
//   p -> p^2 (2 limbs) -> p^3 (3 limbs) -> p^6 = (p^3)^2 (6 limbs) -> p^7 = p^6 * p (7 limbs).
//   Inputs: p. Outputs: r[0..6]. The CPU reference implementation; it is independent of the GPU
//   pow7 and is used by the spot checks, --verify and --cpuarith. Callers pass an 8-limb buffer with
//   r[7] = 0 and add it to a Big. Failure modes: none (pure integer arithmetic).
static inline void pow7_cpu(u64 p, u64 r[7]){
  u128 t=(u128)p*p; u64 a[2]={(u64)t,(u64)(t>>64)};
  u64 b[3]; { u128 x=(u128)a[0]*p; b[0]=(u64)x; x>>=64; x+=(u128)a[1]*p; b[1]=(u64)x; b[2]=(u64)(x>>64); }
  u64 c[6]={0,0,0,0,0,0};
  for(int i=0;i<3;i++){ u128 cy=0; for(int j=0;j<3;j++){ u128 z=(u128)b[i]*b[j]+c[i+j]+cy; c[i+j]=(u64)z; cy=z>>64;} c[i+3]=(u64)cy; }
  u128 cy=0; for(int i=0;i<6;i++){ u128 z=(u128)c[i]*p+cy; r[i]=(u64)z; cy=z>>64; } r[6]=(u64)cy;
}
// inv64: multiplicative inverse of an odd m modulo 2^64.
//   (3m)^2 is correct to 5 bits; each Newton step x <- x(2 - m x) doubles the precision
//   (5 -> 10 -> 20 -> 40 -> 80 bits). Precondition: m odd (result meaningless for even m).
static inline u64 inv64(u64 m){ u64 x=(3*m)^2; x*=2-m*x; x*=2-m*x; x*=2-m*x; x*=2-m*x; return x; }
// divides_cpu: true iff m divides the 512-bit number S (8 limbs), for odd m < 2^63.
//   Exact-division ("Hensel") test, as in GMP's mpn_modexact_1_odd: for each limb s_i,
//     x = s_i - c (with borrow b),  q = x * m^-1 mod 2^64 (so q*m == x mod 2^64),  c = hi(q*m) + b.
//   Invariant: S = m * Q - c * 2^(64*8), with 0 <= c < m. So m | S exactly when the final c == 0
//   (2^512 is invertible mod odd m). Cost: 2 multiplies per limb plus the inverse. Even m must not be
//   passed; callers only test odd m.
static inline bool divides_cpu(const u64*S,u64 m){ u64 mi=inv64(m); u64 c=0; for(int i=0;i<8;i++){u64 s=S[i]; u64 x=s-c; u64 b=s<c; u64 q=x*mi; c=(u64)(((u128)q*m)>>64)+b;} return c==0; }


// =====================================================================================================
// Metal shader source (compiled at run time by newLibraryWithSource). Big integers on the GPU are
// arrays of 32-bit limbs, little-endian; 64-bit products come from (ulong)a * b. Apple GPUs have no
// 64-bit integer hardware, so ulong arithmetic is emulated and 32-bit limbs are the fast path.
// Contents: limb helpers, pow7, divides7, the two arithmetic kernels (group_sums, group_test) and
// the GPU sieve kernels (seg_init, sieve_large, sieve_small, count_blocks, scan_blocks, emit_primes,
// make_gaps, fill_groups).
// =====================================================================================================
static const char* kShaderSrc = R"MSL(
#include <metal_stdlib>
using namespace metal;
struct Group { ulong anchor; ulong pidx; uint gstart; uint count; };

// mul_nm<N,M>: r[0..N+M) = a[0..N) * b[0..M) (schoolbook). Inputs need not be normalised in any way.
//   Plain schoolbook loops measured faster on Apple GPUs than the "optimised" squaring routine below
//   (the compiler unrolls and schedules them better), so pow7 and the per-prime power sums use this.
template<int N, int M>
inline void mul_nm(thread const uint* a, thread const uint* b, thread uint* r) {
  for (int k = 0; k < N + M; k++) r[k] = 0;
  for (int i = 0; i < N; i++) {
    ulong carry = 0;
    for (int j = 0; j < M; j++) {
      ulong t = (ulong)a[i] * (ulong)b[j] + (ulong)r[i + j] + carry;
      r[i + j] = (uint)t; carry = t >> 32;
    }
    r[i + M] = (uint)carry;
  }
}
// sq_n<N>: r[0..2N) = a^2 using N(N+1)/2 products (cross terms doubled, then squares added).
//   Only used once per group (anchor powers in group_sums), where its speed does not matter.
template<int N>
inline void sq_n(thread const uint* a, thread uint* r) {      // r = a^2, 2N limbs, N(N+1)/2 products
  for (int k = 0; k < 2 * N; k++) r[k] = 0;
  for (int i = 0; i < N; i++) {
    ulong carry = 0;
    for (int j = i + 1; j < N; j++) {
      ulong t = (ulong)a[i] * (ulong)a[j] + (ulong)r[i + j] + carry;
      r[i + j] = (uint)t; carry = t >> 32;
    }
    r[i + N] = (uint)carry;
  }
  uint c = 0;
  for (int k = 0; k < 2 * N; k++) { uint v = r[k]; r[k] = (v << 1) | c; c = v >> 31; }
  ulong carry = 0;
  for (int i = 0; i < N; i++) {
    ulong t = (ulong)a[i] * (ulong)a[i] + (ulong)r[2 * i] + carry; r[2 * i] = (uint)t; carry = t >> 32;
    t = (ulong)r[2 * i + 1] + carry; r[2 * i + 1] = (uint)t; carry = t >> 32;
  }
}
// mul_acc16<N,M>: acc (16 limbs) += a * b, carries propagated to limb 15 (wraps mod 2^512).
//   Precondition: N + M <= 16 and the true result < 2^512 (true for sums of p^7 with p < 2^64).
// acc(16 limbs) += a(N limbs) * b(M limbs)
template<int N, int M>
inline void mul_acc16(thread uint* acc, thread const uint* a, thread const uint* b) {
  for (int i = 0; i < N; i++) {
    ulong carry = 0;
    for (int j = 0; j < M; j++) {
      ulong t = (ulong)a[i] * (ulong)b[j] + (ulong)acc[i + j] + carry;
      acc[i + j] = (uint)t; carry = t >> 32;
    }
    for (int k = i + M; k < 16; k++) { ulong t = (ulong)acc[k] + carry; acc[k] = (uint)t; carry = t >> 32; }
  }
}
// mul_small<N>: r[0..N] = c * a[0..N) for a 32-bit constant c (binomial coefficients 7, 21, 35).
template<int N>
inline void mul_small(thread const uint* a, uint c, thread uint* r) {   // r (N+1 limbs) = c * a
  ulong carry = 0;
  for (int i = 0; i < N; i++) { ulong t = (ulong)a[i] * c + carry; r[i] = (uint)t; carry = t >> 32; }
  r[N] = (uint)carry;
}
// add_n<N>: acc += x modulo 2^(32N). The callers size N so that no overflow can occur (see group_sums).
template<int N>
inline void add_n(thread uint* acc, thread const uint* x) {             // acc (N limbs) += x (N limbs), mod 2^(32N)
  ulong c = 0;
  for (int i = 0; i < N; i++) { c += (ulong)acc[i] + (ulong)x[i]; acc[i] = (uint)c; c >>= 32; }
}
// pow7: r[0..14) = p^7 exactly, for any p < 2^64. Same chain as pow7_cpu (p^2, p^3, p^6, p^7), with
//   32-bit limbs: 4 + 8 + 36 + 24 = 72 32x32->64 products. Used by group_test (pass 2).
// p < 2^64 ; result 14 limbs (p^7 < 2^448)
inline void pow7(ulong p, thread uint* r) {
  uint a[2] = { (uint)p, (uint)(p >> 32) };
  uint p2[4]; mul_nm<2,2>(a, a, p2);
  uint p3[6]; mul_nm<4,2>(p2, a, p3);
  uint p6[12]; mul_nm<6,6>(p3, p3, p6);
  mul_nm<12,2>(p6, a, r);
}
// add_to: acc (16 limbs, the running S) += r (14 limbs, a p^7), modulo 2^512.
inline void add_to(thread uint* acc, thread const uint* r) {
  ulong c = 0;
  for (int i = 0; i < 14; i++) { c += (ulong)acc[i] + (ulong)r[i]; acc[i] = (uint)c; c >>= 32; }
  for (int i = 14; i < 16; i++) { c += (ulong)acc[i]; acc[i] = (uint)c; c >>= 32; }
}
// divides7: GPU version of divides_cpu. True iff odd m divides the 512-bit S (16 x u32 limbs, read as
//   8 x u64). Same exact-division algorithm, using ulong arithmetic and mulhi(q, m).
//   Precondition: m odd. Named divides7 to avoid clashing with metal::divides.
inline bool divides7(thread const uint* S, ulong m) {
  ulong inv = (3 * m) ^ 2;
  inv *= 2 - m * inv; inv *= 2 - m * inv; inv *= 2 - m * inv; inv *= 2 - m * inv;
  ulong c = 0;
  for (int i = 0; i < 8; i++) {
    ulong s = (ulong)S[2 * i] | ((ulong)S[2 * i + 1] << 32);
    ulong x = s - c; ulong b = (s < c) ? 1ul : 0ul;
    ulong q = x * inv;
    c = mulhi(q, m) + b;
  }
  return c == 0;
}
// -----------------------------------------------------------------------------------------------------
// group_sums (pass 1): for each group g, sums[g] = sum over its primes of p^7, exactly (16 limbs).
//   Inputs : gaps (u16 ring), groups (descriptors of this batch), ngroups, aerr (error flag).
//   Output : sums[16*g .. 16*g+15]. Padding groups (count 0) give 0.
//   Method : with p = A + d (A = group anchor, d = offset of the prime from the anchor),
//            sum p^7 = sum_{k=0..7} C(7,k) A^(7-k) D_k  where  D_k = sum d^k.
//            The per-prime work is only the small powers d^2..d^7 (d < 2^24, about 24 small products)
//            instead of a full 72-product p^7. The expansion with the anchor powers runs once per group.
//   Limb sizing (d < 2^24, <= 512 primes per group): D1 < 2^33 (2 limbs), D2 < 2^57 (2), D3 < 2^81 (3),
//            D4 < 2^105 (4), D5 < 2^129 (5), D6 < 2^153 (5), D7 < 2^177 (6).
//   Failure: d >= 2^24 sets *aerr = 1 and stops summing that group. The host checks aerr and aborts
//            (exit 10). Any other arithmetic error is caught by the ends[g] == pre[g+1] check, because
//            pass 2 recomputes every p^7 directly.
// Group sum of p^7 via power sums: p = A + d (A = anchor, d < 2^24 checked),
// sum p^7 = sum_k C(7,k) A^(7-k) D_k with D_k = sum d^k.
kernel void group_sums(device const ushort* gaps [[buffer(0)]],
                       device const Group* groups [[buffer(1)]],
                       device uint* sums [[buffer(2)]],
                       constant uint& ngroups [[buffer(3)]],
                       device atomic_uint* aerr [[buffer(4)]],
                       uint gid [[thread_position_in_grid]]) {
  if (gid >= ngroups) return;
  Group g = groups[gid];
  uint acc[16];
  for (int i = 0; i < 16; i++) acc[i] = 0;
  if (g.count != 0) {
    uint D1[2] = {0,0}, D2[2] = {0,0}, D3[3] = {0,0,0}, D4[4] = {0,0,0,0}, D5[5] = {0,0,0,0,0}, D6[5] = {0,0,0,0,0}, D7[6] = {0,0,0,0,0,0};
    uint d = 0;
    for (uint k = 0; k < g.count; k++) {
      d += gaps[g.gstart + k];
      if (d >= (1u << 24)) { atomic_store_explicit(aerr, 1u, memory_order_relaxed); break; }
      uint dd[1] = { d };
      ulong t2 = (ulong)d * (ulong)d; uint d2[2] = { (uint)t2, (uint)(t2 >> 32) };
      uint d3[3]; mul_nm<2,1>(d2, dd, d3);
      uint d4[4]; mul_nm<2,2>(d2, d2, d4);
      uint d5[4]; mul_nm<3,1>(d4, dd, d5);
      uint d6[6]; mul_nm<3,3>(d3, d3, d6);
      uint d7[6]; mul_nm<5,1>(d6, dd, d7);
      uint e1[2] = { d, 0u };
      add_n<2>(D1, e1); add_n<2>(D2, d2);
      add_n<3>(D3, d3);
      uint e4[4] = { d4[0], d4[1], d4[2], 0u }; add_n<4>(D4, e4);
      uint e5[5] = { d5[0], d5[1], d5[2], d5[3], 0u }; add_n<5>(D5, e5);
      add_n<5>(D6, d6);
      add_n<6>(D7, d7);
    }
    uint A[2] = { (uint)g.anchor, (uint)(g.anchor >> 32) };
    uint A2[4]; sq_n<2>(A, A2);
    uint A3[6]; mul_nm<4,2>(A2, A, A3);
    uint A4[8]; sq_n<4>(A2, A4);
    uint A5[10]; mul_nm<8,2>(A4, A, A5);
    uint A6[12]; sq_n<6>(A3, A6);
    uint A7[14]; mul_nm<12,2>(A6, A, A7);
    uint cnt[1] = { g.count };
    mul_acc16<14,1>(acc, A7, cnt);
    uint T1[3]; mul_small<2>(D1, 7u, T1);  mul_acc16<12,3>(acc, A6, T1);
    uint T2[3]; mul_small<2>(D2, 21u, T2); mul_acc16<10,3>(acc, A5, T2);
    uint T3[4]; mul_small<3>(D3, 35u, T3); mul_acc16<8,4>(acc, A4, T3);
    uint T4[5]; mul_small<4>(D4, 35u, T4); mul_acc16<6,5>(acc, A3, T4);
    uint T5[6]; mul_small<5>(D5, 21u, T5); mul_acc16<4,6>(acc, A2, T5);
    uint T6[6]; mul_small<5>(D6, 7u, T6);  mul_acc16<2,6>(acc, A, T6);
    uint one[1] = { 1u }; mul_acc16<6,1>(acc, D7, one);
  }
  for (int i = 0; i < 16; i++) sums[gid * 16 + i] = acc[i];
}
// -----------------------------------------------------------------------------------------------------
// group_test (pass 2): for each group, start from pre[g] (exact S before the group, computed by the
//   CPU from the pass-1 sums). Add p^7 for every prime of the group (direct pow7) and, for every odd m,
//   test m | S with divides7.
//   Inputs : gaps, groups (pidx filled by the host), pre, ngroups, mbatch (= m before the batch).
//   Outputs: ends[g] = exact S after the group's last prime (the host compares with pre[g+1]);
//            hits: (m, p) pairs appended via an atomic counter nhits (at most 1024 stored per batch).
//   Failure: more than 1024 hits in one batch would lose the extra ones. A hit has probability ~1/m
//            ~ 1e-15, so this cannot happen in practice.
kernel void group_test(device const ushort* gaps [[buffer(0)]],
                       device const Group* groups [[buffer(1)]],
                       device const uint* pre [[buffer(2)]],
                       device uint* ends [[buffer(3)]],
                       device atomic_uint* nhits [[buffer(4)]],
                       device ulong* hits [[buffer(5)]],
                       constant uint& ngroups [[buffer(6)]],
                       constant ulong& mbatch [[buffer(7)]],
                       uint gid [[thread_position_in_grid]]) {
  if (gid >= ngroups) return;
  Group g = groups[gid];
  uint S[16];
  for (int i = 0; i < 16; i++) S[i] = pre[gid * 16 + i];
  ulong p = g.anchor;
  ulong m = mbatch + g.pidx;
  for (uint k = 0; k < g.count; k++) {
    p += gaps[g.gstart + k];
    uint r[14]; pow7(p, r);
    add_to(S, r);
    m += 1;
    if ((m & 1ul) && divides7(S, m)) {
      uint h = atomic_fetch_add_explicit(nhits, 1u, memory_order_relaxed);
      if (h < 1024) { hits[2 * h] = m; hits[2 * h + 1] = p; }
    }
  }
  for (int i = 0; i < 16; i++) ends[gid * 16 + i] = S[i];
}

// =====================================================================================================
// GPU SIEVE. Produces exactly what cpu_segment produces (u16 gaps + group descriptors in a ring slot)
// for one chunk of C numbers, so the consumer cannot tell who sieved a chunk.
//   seg_init     once per segment: residues of the segment start mod every sieving prime
//   [blit]       clear the chunk bitmap
//   sieve_large  primes >= Q1: mark multiples with device-memory atomics, carry the next hit to the
//                next chunk in state[]
//   sieve_small  primes < Q1: per 2^18-bit tile in threadgroup memory, on top of precomputed
//                patterns for 3,5,7,11,13 and 17,19,23; then OR the tile into the bitmap
//   count_blocks / scan_blocks / emit_primes   bitmap -> sorted list of prime bit positions
//   make_gaps / fill_groups                    positions -> u16 gaps + group descriptors
// Sieving primes are 17 <= q <= sqrt(end), sorted. 2 is excluded by the odd-only bitmap, 3..13 by
// pattern 1 and 17,19,23 by pattern 2. Only valid for chunks above all sieving primes (x > 2^34).
// =====================================================================================================
// ---------------- GPU sieve (odd-only bitmap, bit = 1 means composite) ----------------
// bit i of a chunk <-> number chunkStart + 2i + 1  (chunkStart even).
// primes[0..nsmall) : 17 <= q < Q1, sieved in threadgroup tiles on top of a 3*5*7*11*13 pattern
// primes[nsmall..nprimes) : Q1 <= q <= sqrt(end), device atomics; state[] carries the next hit
// (bit offset relative to the current chunk) from chunk to chunk within a segment.
constant uint TILE_WORDS = 8192;            // 32 KB threadgroup memory
constant uint TILE_BITS = TILE_WORDS * 32;  // 262144 bits = 524288 numbers
// SieveParams: per-chunk parameters (layout shared with the host struct of the same name).
//   segStart/chunkStart : first number of the segment / chunk (both even)
//   nbits               : bits per chunk = C/2 (odd numbers only)
//   chunkBitOff         : bit offset of the chunk inside its segment (< 2^31)
//   nsmall / nprimes    : primes[0..nsmall) are "small" (< Q1), primes[nsmall..nprimes) "large"
//   gapcap / grpcap / G : ring capacities per chunk and group size
//   goff / grpoff       : offsets of this chunk's slot in the gap ring / group ring
//   nitems / itemEnd    : balanced work items for primes 29..2047; primes[itemEnd..nsmall) one per thread
struct SieveParams {
  ulong segStart; ulong chunkStart;
  uint nbits; uint chunkBitOff; uint nsmall; uint nprimes;
  uint gapcap; uint grpcap; uint G; uint goff; uint grpoff; uint nitems; uint itemEnd; uint pad;
};
// seg_init: once per segment, for every sieving prime q (one thread each):
//   r0[q]    = (segStart + 1) mod q  (used by sieve_small to place multiples in any tile)
//   state[q] (large primes only) = bit offset, relative to the segment start, of the first odd multiple
//            of q that is >= max(segStart + 1, q^2). Capped at 0xFFFFFFFF ("beyond this segment").
//   The cap is safe because a segment has <= 2^31 bits and sieve_large only ever subtracts nbits.
//   Cost: one 64-bit modulo per prime (emulated, ~2-3 ms per segment for 1.4e7 primes).
kernel void seg_init(device const uint* primes [[buffer(0)]], device uint* r0 [[buffer(1)]], device uint* state [[buffer(2)]],
                     constant SieveParams& P [[buffer(3)]], uint tid [[thread_position_in_grid]]) {
  if (tid >= P.nprimes) return;
  ulong q = primes[tid];
  ulong s1 = P.segStart + 1;
  uint r = (uint)(s1 % q);
  r0[tid] = r;
  if (tid >= P.nsmall) {
    uint d = (r == 0) ? 0u : (uint)q - r;
    if (d & 1u) d += (uint)q;
    ulong j = s1 + d; ulong q2 = q * q;
    ulong bo = (j < q2) ? ((q2 - s1) >> 1) : (ulong)(d >> 1);
    state[tid] = (bo > 0xFFFFFFFFul) ? 0xFFFFFFFFu : (uint)bo;
  }
}
// sieve_large: primes q >= Q1 (each has few hits per chunk). Grid-stride loop: each thread handles
//   several primes (--ppt, default 32). That amortises thread start-up, which dominated with one prime
//   per thread. Each prime sets bit i, i+q, i+2q, ... (stride q bits = 2q numbers, the odd multiples)
//   with atomic OR into the device bitmap, then stores state = next hit relative to the next chunk.
//   The chunk bitmap (2^26 bits = 8 MB for C = 2^27) is sized to stay in the GPU's last-level cache;
//   larger chunks made these random atomics several times slower.
kernel void sieve_large(device const uint* primes [[buffer(0)]], device uint* state [[buffer(1)]], device atomic_uint* bits [[buffer(2)]],
                        constant SieveParams& P [[buffer(3)]], uint tid [[thread_position_in_grid]], uint nthr [[threads_per_grid]]) {
  uint nb = P.nbits;
  for (uint idx = P.nsmall + tid; idx < P.nprimes; idx += nthr) {     // several primes per thread (grid-stride)
    uint q = primes[idx];
    uint i = state[idx];
    for (; i < nb; i += q) atomic_fetch_or_explicit(&bits[i >> 5], 1u << (i & 31), memory_order_relaxed);
    state[idx] = i - nb;
  }
}
// sieve_small: one threadgroup (1024 threads) per tile of 2^18 bits (32 KB threadgroup memory):
//   1. initialise the tile from two periodic patterns: 3*5*7*11*13 (period 15015 bits) and 17*19*23
//      (period 7429 bits). Pattern index of tile bit w = ((chunkStart/2) + bit0 + w) mod period.
//   2. primes 29..2047: precomputed work items (prime index, start bit) of at most 64 hits each, so
//      all threads get similar work. With one thread per prime, the q = 17 thread did ~40x the average
//      work and the whole threadgroup waited for it; balancing made this kernel ~6x faster.
//   3. primes 2048..Q1: one thread per prime (at most 128 hits per tile).
//   4. OR the tile into the device bitmap, which already holds the sieve_large marks.
//   Offsets: the first odd multiple in the tile comes from r0[q] and the tile's offset in the segment
//   (32-bit arithmetic only). Valid only for tiles above q^2, guaranteed by x > 2^34.
kernel void sieve_small(device const uint* primes [[buffer(0)]], device const uint* r0 [[buffer(1)]], device uint* bits [[buffer(2)]],
                        device const uint* pat [[buffer(3)]], constant SieveParams& P [[buffer(4)]],
                        device const uint* pat2 [[buffer(5)]], device const uint2* items [[buffer(6)]],
                        uint tg [[threadgroup_position_in_grid]], uint lid [[thread_position_in_threadgroup]],
                        uint tgs [[threads_per_threadgroup]]) {
  threadgroup atomic_uint tile[TILE_WORDS];
  uint bit0 = tg * TILE_BITS;
  ulong hb = (P.chunkStart >> 1) + (ulong)bit0;          // (n-1)/2 of the tile's first number
  uint ph1 = (uint)(hb % 15015ul), ph2 = (uint)(hb % 7429ul);
  for (uint w = lid; w < TILE_WORDS; w += tgs) {         // presieve 3,5,7,11,13 and 17,19,23
    uint s1 = (ph1 + 32u * w) % 15015u; uint wi = s1 >> 5, sh = s1 & 31u;
    uint v = pat[wi] >> sh; if (sh) v |= pat[wi + 1] << (32u - sh);
    uint s2 = (ph2 + 32u * w) % 7429u; uint wi2 = s2 >> 5, sh2 = s2 & 31u;
    uint v2 = pat2[wi2] >> sh2; if (sh2) v2 |= pat2[wi2 + 1] << (32u - sh2);
    atomic_store_explicit(&tile[w], v | v2, memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint off2 = 2u * (P.chunkBitOff + bit0);    // number offset of tile start within segment (< 2^32)
  // primes 29 <= q < QB: fixed work items of <= 64 hits each (balanced across threads)
  for (uint it = lid; it < P.nitems; it += tgs) {
    uint2 itm = items[it]; uint q = primes[itm.x];
    uint r = r0[itm.x] + off2 % q; if (r >= q) r -= q;
    uint d = (r == 0) ? 0u : q - r; if (d & 1u) d += q;
    uint b0 = d >> 1;
    uint s = itm.y; uint e = min(s + 64u * q, TILE_BITS);
    uint i = (s <= b0) ? b0 : b0 + ((s - b0 + q - 1u) / q) * q;
    for (; i < e; i += q) atomic_fetch_or_explicit(&tile[i >> 5], 1u << (i & 31), memory_order_relaxed);
  }
  // primes QB <= q < Q1: one thread per prime (<= TILE_BITS/QB hits each)
  for (uint idx = P.itemEnd + lid; idx < P.nsmall; idx += tgs) {
    uint q = primes[idx];
    uint r = r0[idx] + off2 % q; if (r >= q) r -= q;
    uint d = (r == 0) ? 0u : q - r;
    if (d & 1u) d += q;
    for (uint i = d >> 1; i < TILE_BITS; i += q) atomic_fetch_or_explicit(&tile[i >> 5], 1u << (i & 31), memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint wbase = bit0 >> 5; uint nw = P.nbits >> 5;
  for (uint w = lid; w < TILE_WORDS; w += tgs) if (wbase + w < nw) bits[wbase + w] |= atomic_load_explicit(&tile[w], memory_order_relaxed);
}
// count_blocks: cnt[t] = number of primes (zero bits) in bitmap block t (4096 bits = 128 words).
kernel void count_blocks(device const uint* bits [[buffer(0)]], device uint* cnt [[buffer(1)]], constant SieveParams& P [[buffer(2)]],
                         uint t [[thread_position_in_grid]]) {
  uint nblk = P.nbits >> 12; if (t >= nblk) return;
  uint c = 0; for (uint w = 0; w < 128; w++) c += 32u - popcount(bits[t * 128 + w]);
  cnt[t] = c;
}
// scan_blocks: one threadgroup of 1024 threads. off[t] = exclusive prefix sum of cnt (first output
//   index of block t's primes); total[0] = number of primes in the chunk. Each thread sums a run of
//   blocks, then a Hillis-Steele scan over the 1024 partial sums.
kernel void scan_blocks(device const uint* cnt [[buffer(0)]], device uint* off [[buffer(1)]], device uint* total [[buffer(2)]],
                        constant SieveParams& P [[buffer(3)]], uint lid [[thread_position_in_threadgroup]], uint tgs [[threads_per_threadgroup]]) {
  threadgroup uint part[1024];
  uint nblk = P.nbits >> 12;
  uint per = (nblk + tgs - 1) / tgs;
  uint b0 = min(lid * per, nblk), b1 = min(b0 + per, nblk);
  uint s = 0; for (uint b = b0; b < b1; b++) s += cnt[b];
  part[lid] = s;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint o = 1; o < tgs; o <<= 1) {
    uint v = (lid >= o) ? part[lid - o] : 0u;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    part[lid] += v;
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }
  uint incl = part[lid];
  if (lid == tgs - 1) total[0] = incl;
  uint acc = incl - s; for (uint b = b0; b < b1; b++) { off[b] = acc; acc += cnt[b]; }
}
// emit_primes: pbuf[off[t] + k] = bit index of the k-th prime of block t, in increasing order. Writes
//   beyond gapcap are dropped; make_gaps then reports the overflow (err = 1) and the host aborts.
kernel void emit_primes(device const uint* bits [[buffer(0)]], device const uint* off [[buffer(1)]], device uint* pbuf [[buffer(2)]],
                        constant SieveParams& P [[buffer(3)]], uint t [[thread_position_in_grid]]) {
  uint nblk = P.nbits >> 12; if (t >= nblk) return;
  uint o = off[t];
  for (uint w = 0; w < 128; w++) {
    uint v = ~bits[t * 128 + w];
    while (v) { uint b = ctz(v); v &= v - 1; if (o < P.gapcap) pbuf[o] = (t * 128 + w) * 32 + b; o++; }
  }
}
// make_gaps: gaps[goff + i] = prime_i - prime_{i-1} (the first gap is relative to the chunk start). The
//   prime for bit b is chunkStart + 2b + 1. Errors: total > gapcap -> err = 1; a gap > 65535 -> err = 2.
//   Either makes the producer stop the run with exit code 4.
kernel void make_gaps(device const uint* pbuf [[buffer(0)]], device const uint* total [[buffer(1)]], device ushort* gaps [[buffer(2)]],
                      device atomic_uint* err [[buffer(3)]], constant SieveParams& P [[buffer(4)]], uint i [[thread_position_in_grid]]) {
  uint n = total[0];
  if (n > P.gapcap) { if (i == 0) atomic_store_explicit(err, 1u, memory_order_relaxed); return; }
  if (i >= n) return;
  uint g = (i == 0) ? (2u * pbuf[0] + 1u) : 2u * (pbuf[i] - pbuf[i - 1]);
  if (g > 65535u) atomic_store_explicit(err, 2u, memory_order_relaxed);
  gaps[P.goff + i] = (ushort)g;
}
// fill_groups: writes all grpcap group descriptors of the slot. Group j covers primes [jG, jG+G) of the
//   chunk; its anchor is the chunk start (j = 0) or the prime just before it. Unused slots get count 0.
kernel void fill_groups(device const uint* pbuf [[buffer(0)]], device const uint* total [[buffer(1)]], device Group* groups [[buffer(2)]],
                        constant SieveParams& P [[buffer(3)]], uint j [[thread_position_in_grid]]) {
  if (j >= P.grpcap) return;
  uint n = min(total[0], P.gapcap);
  uint i = j * P.G;
  Group g;
  if (i < n) { g.anchor = (i == 0) ? P.chunkStart : P.chunkStart + 1 + 2ul * (ulong)pbuf[i - 1]; g.pidx = 0; g.gstart = P.goff + i; g.count = min(P.G, n - i); }
  else { g.anchor = 0; g.pidx = 0; g.gstart = P.goff; g.count = 0; }
  groups[P.grpoff + j] = g;
}
)MSL";

// Host copy of the MSL SieveParams (passed with setBytes; field order and sizes must match).
struct SieveParams { u64 segStart, chunkStart; u32 nbits, chunkBitOff, nsmall, nprimes, gapcap, grpcap, G, goff, grpoff, nitems, itemEnd, pad; };

// Opts: command-line options with their defaults (tuned on an M4 Max and an M2 Ultra; see README).
//   x, m, S, haveS : start state;  endx: last number to cover;  threads: CPU sieve producers (-1 = all)
//   C: numbers per chunk;  LAMBDA: chunks per segment;  R: ring slots;  B: chunks per batch;  G: group size
//   gpu: GPU sieve producers;  Q1: small/large prime split;  gpubench: benchmark mode
//   ppt: large primes per GPU thread;  qos: thread priorities;  cpuarith/cpupass1: CPU arithmetic mode
//   state/log/hitsfile/ckfile: files;  verify/spot: extra checks;  logevery (s) / ckevery (numbers)
struct Opts {
  u64 x=0, m=0; Big S{}; bool haveS=false;
  u64 endx=0; int threads=-1; u64 C=1ull<<27; int LAMBDA=16; int R=512; int B=64; u32 G=512;
  int gpu=0; u32 Q1=2097152; int gpubench=0; u32 ppt=32; int qos=1; int cpuarith=0; int cpupass1=1;
  std::string state, log, hitsfile, ckfile; bool verify=false; int spot=8; double logevery=60; u64 ckevery=10000000000000ull;
};

// logmsg: printf-style message with a timestamp, to stderr and (if --log) appended to the log file.
//   Both streams are flushed immediately, so the log is useful even if the process is killed.
static FILE* g_log=nullptr;
static void logmsg(const char* fmt, ...) __attribute__((format(printf,1,2)));
static void logmsg(const char* fmt, ...){
  char buf[4096]; va_list ap; va_start(ap,fmt); vsnprintf(buf,sizeof buf,fmt,ap); va_end(ap);
  time_t t=time(nullptr); char ts[64]; strftime(ts,sizeof ts,"%Y-%m-%d %H:%M:%S",localtime(&t));
  fprintf(stderr,"[%s] %s\n",ts,buf); fflush(stderr);
  if(g_log){ fprintf(g_log,"[%s] %s\n",ts,buf); fflush(g_log); }
}
// load_state: read "x <dec>", "m <dec>", "S <hex>" (any order) from fn.
//   Returns true only if all three were present and S parsed. A missing file or incomplete content
//   returns false, so the command-line --x/--m/--S are used instead.
static bool load_state(const std::string& fn, u64& x, u64& m, Big& S){
  FILE* f=fopen(fn.c_str(),"r"); if(!f) return false;
  char key[64], val[256]; bool hx=false,hm=false,hs=false;
  while(fscanf(f,"%63s %255s",key,val)==2){
    if(!strcmp(key,"x")){ x=strtoull(val,0,10); hx=true; }
    else if(!strcmp(key,"m")){ m=strtoull(val,0,10); hm=true; }
    else if(!strcmp(key,"S")){ hs=big_from_hex(S,val); }
  }
  fclose(f); return hx&&hm&&hs;
}
// save_state: atomically replace fn with the state (write fn.tmp, fflush, fsync, rename).
//   A crash at any moment leaves either the old or the new complete state, never a torn file.
//   Failure: cannot create or rename the file -> log and exit(2).
static void save_state(const std::string& fn, u64 x, u64 m, const Big& S){
  std::string tmp=fn+".tmp";
  FILE* f=fopen(tmp.c_str(),"w"); if(!f){ logmsg("ERROR cannot write %s",tmp.c_str()); exit(2); }
  fprintf(f,"x %llu\nm %llu\nS %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  fflush(f); fsync(fileno(f)); fclose(f);
  if(rename(tmp.c_str(),fn.c_str())!=0){ logmsg("ERROR rename state"); exit(2); }
}

// =====================================================================================================
// main: parse options, set up Metal and the ring, start producers, run the consumer loop.
//   Returns 0 when (x, end] has been fully processed (prints FINAL x m S), otherwise an exit code
//   from the table in the file header.
// =====================================================================================================
int main(int argc, char** argv){
  @autoreleasepool {
  // ---- command line (see the header) ----
  Opts o;
  for(int i=1;i<argc;i++){
    std::string a=argv[i]; auto nx=[&](){ if(i+1>=argc){fprintf(stderr,"missing value for %s\n",a.c_str()); exit(1);} return std::string(argv[++i]); };
    if(a=="--x") o.x=strtoull(nx().c_str(),0,10);
    else if(a=="--m") o.m=strtoull(nx().c_str(),0,10);
    else if(a=="--S"){ if(!big_from_hex(o.S,nx())){fprintf(stderr,"bad S\n");return 1;} o.haveS=true; }
    else if(a=="--end") o.endx=strtoull(nx().c_str(),0,10);
    else if(a=="--threads") o.threads=atoi(nx().c_str());
    else if(a=="--C") o.C=strtoull(nx().c_str(),0,10);
    else if(a=="--lambda") o.LAMBDA=atoi(nx().c_str());
    else if(a=="--R") o.R=atoi(nx().c_str());
    else if(a=="--B") o.B=atoi(nx().c_str());
    else if(a=="--G") o.G=(u32)atoi(nx().c_str());
    else if(a=="--state") o.state=nx();
    else if(a=="--log") o.log=nx();
    else if(a=="--hits") o.hitsfile=nx();
    else if(a=="--checkpoints") o.ckfile=nx();
    else if(a=="--ckevery") o.ckevery=strtoull(nx().c_str(),0,10);
    else if(a=="--logevery") o.logevery=atof(nx().c_str());
    else if(a=="--verify") o.verify=true;
    else if(a=="--spot") o.spot=atoi(nx().c_str());
    else if(a=="--gpu") o.gpu=atoi(nx().c_str());
    else if(a=="--q1") o.Q1=(u32)atoi(nx().c_str());
    else if(a=="--gpubench") o.gpubench=atoi(nx().c_str());
    else if(a=="--ppt") o.ppt=(u32)std::max(1,atoi(nx().c_str()));
    else if(a=="--qos") o.qos=atoi(nx().c_str());
    else if(a=="--cpuarith") o.cpuarith=atoi(nx().c_str());
    else if(a=="--cpupass1") o.cpupass1=atoi(nx().c_str());
    else { fprintf(stderr,"unknown option %s\n",a.c_str()); return 1; }
  }
  // ---- start state and sanity checks. A state file, when present, overrides --x/--m/--S, so a
  //      restart with the same command line resumes exactly where the run stopped. ----
  if(!o.log.empty()) g_log=fopen(o.log.c_str(),"a");
  if(!o.state.empty()){
    u64 sx,sm; Big sS; if(load_state(o.state,sx,sm,sS)){ o.x=sx; o.m=sm; o.S=sS; o.haveS=true; logmsg("resumed from %s: x=%llu m=%llu",o.state.c_str(),(unsigned long long)o.x,(unsigned long long)o.m); }
  }
  if(!o.haveS){ fprintf(stderr,"need --x --m --S (or a state file)\n"); return 1; }
  if(o.endx<=o.x){ logmsg("nothing to do: x=%llu end=%llu",(unsigned long long)o.x,(unsigned long long)o.endx); return 0; }
  if(o.R % o.B){ fprintf(stderr,"R must be a multiple of B\n"); return 1; }
  if(o.G>512 || o.G==0){ fprintf(stderr,"G must be in 1..512\n"); return 1; }
  if(o.threads<0) o.threads=(int)std::thread::hardware_concurrency();
  if(o.gpu>4) o.gpu=4;
  primesieve::set_sieve_size(2048);

  // ---- Metal device, shader library, arithmetic pipelines (failures -> exit 1) ----
  id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
  if(!dev){ fprintf(stderr,"no Metal device\n"); return 1; }
  NSError* err=nil;
  id<MTLLibrary> lib=[dev newLibraryWithSource:[NSString stringWithUTF8String:kShaderSrc] options:[MTLCompileOptions new] error:&err];
  if(!lib){ fprintf(stderr,"shader compile failed: %s\n",[[err description] UTF8String]); return 1; }
  id<MTLComputePipelineState> psSum=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"group_sums"] error:&err];
  id<MTLComputePipelineState> psTest=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"group_test"] error:&err];
  if(!psSum||!psTest){ fprintf(stderr,"pipeline failed: %s\n",[[err description] UTF8String]); return 1; }
  id<MTLCommandQueue> q=[dev newCommandQueue];

  // ---- geometry. gapcap = primes per chunk (density 1/(ln x - 1.2) + 6% + 20000 slack); grpcap =
  //      groups per chunk. gap indices are u32, so the whole gap ring must stay below 2^32 entries. ----
  const u64 C=o.C; const int R=o.R, B=o.B, LAMBDA=o.LAMBDA; const u32 G=o.G;
  const u64 base0=o.x+1;
  const u64 nchunks=(o.endx - o.x + C - 1)/C;
  double lnx = log((double)std::max<u64>(o.x, 1000));
  const u64 gapcap = (u64)((double)C/(lnx-1.2)*1.06) + 20000;
  const u64 grpcap = gapcap / G + 2;
  if(gapcap*R >= (1ull<<32)){ fprintf(stderr,"gap ring too large for u32 index; reduce R or C\n"); return 1; }
  logmsg("device %s; threads=%d C=%llu lambda=%d R=%d B=%d G=%u gapcap=%llu grpcap=%llu ring=%.2f GB; x=%llu end=%llu chunks=%llu",
       [[dev name] UTF8String], o.threads,(unsigned long long)C,LAMBDA,R,B,G,(unsigned long long)gapcap,(unsigned long long)grpcap,
       (gapcap*2.0*R + grpcap*(sizeof(Group)+64*3.0)*R)/1e9,(unsigned long long)o.x,(unsigned long long)o.endx,(unsigned long long)nchunks);

  // ---- ring buffers in unified (shared) memory: written by producers / CPU, read by the GPU ----
  //   gapsBuf  R*gapcap u16 gaps           grpBuf  R*grpcap Group descriptors
  //   sumsBuf  pass-1 group sums (16 limbs) preBuf  S before each group      endsBuf  S after each group
  //   hitsBuf/nhitsBuf  pass-2 hits          aerrBuf  power-sum span error flag
  id<MTLBuffer> gapsBuf=[dev newBufferWithLength:gapcap*2*R options:MTLResourceStorageModeShared];
  id<MTLBuffer> grpBuf=[dev newBufferWithLength:grpcap*sizeof(Group)*R options:MTLResourceStorageModeShared];
  id<MTLBuffer> sumsBuf=[dev newBufferWithLength:grpcap*64*R options:MTLResourceStorageModeShared];
  id<MTLBuffer> preBuf=[dev newBufferWithLength:grpcap*64*R options:MTLResourceStorageModeShared];
  id<MTLBuffer> endsBuf=[dev newBufferWithLength:grpcap*64*R options:MTLResourceStorageModeShared];
  id<MTLBuffer> hitsBuf=[dev newBufferWithLength:1024*16 options:MTLResourceStorageModeShared];
  id<MTLBuffer> nhitsBuf=[dev newBufferWithLength:16 options:MTLResourceStorageModeShared];
  id<MTLBuffer> aerrBuf=[dev newBufferWithLength:16 options:MTLResourceStorageModeShared];
  *(u32*)[aerrBuf contents]=0;
  if(!gapsBuf||!grpBuf||!sumsBuf||!preBuf||!endsBuf){ fprintf(stderr,"buffer alloc failed\n"); return 1; }
  u16* gapsAll=(u16*)[gapsBuf contents]; Group* grpAll=(Group*)[grpBuf contents];

  // ---- producer/consumer synchronisation ----
  //   slotChunk[s] = c+1 when chunk c is complete in slot s (release store; consumer acquire-loads).
  //   consumed     = number of chunks the consumer has finished; chunk c may only be written once
  //                  c < consumed + R (its slot is free).
  //   nextSeg      = next segment to claim (shared by CPU and GPU producers).
  //   stop/sieveErr = shutdown request / producer error flag.
  std::vector<std::atomic<u64>> slotChunk(R);     // chunk index + 1 stored in slot when complete
  for(auto& s: slotChunk) s.store(0);
  std::vector<u64> slotCount(R,0);
  std::atomic<u64> consumed{0};                    // chunks consumed by GPU
  std::atomic<u64> nextSeg{0};
  std::atomic<bool> stop{false}, sieveErr{false};
  const u64 nseg=(nchunks + LAMBDA - 1)/LAMBDA;

  // wait_slot(c): block until ring slot c % R may be overwritten. Returns false if stop was requested.
  //   Cannot deadlock: chunk `consumed` itself is always writable, so the consumer always progresses.
  auto wait_slot=[&](u64 c)->bool{ while(c >= consumed.load(std::memory_order_acquire) + (u64)R){ if(stop) return false; usleep(500); } return true; };
  // cpu_segment(c0, c1): CPU producer for chunks [c0, c1).
  //   Uses one primesieve::iterator over the whole segment. Primes that run past a chunk boundary stay
  //   in the iterator buffer and are used by the next chunk. For each chunk it writes u16 gaps (the
  //   first relative to the chunk start), a Group every G primes, and padding groups up to grpcap,
  //   then publishes slotCount/slotChunk.
  //   Failures: gap > 65535, more primes than gapcap, or more groups than grpcap -> sieveErr + stop
  //   (the consumer then exits with code 4). Handles partial chunks at the end of the range.
  // CPU: sieve chunks [c0,c1) with one primesieve iterator
  auto cpu_segment=[&](u64 c0, u64 c1){
    u64 segStart=base0+c0*C, segEnd=std::min<u64>(base0+c1*C, o.endx+1);
    primesieve::iterator it(segStart, segEnd);
    it.generate_next_primes(); size_t pi=0;
    for(u64 c=c0;c<c1;c++){
      if(!wait_slot(c)) return;
      u64 s=c%R; u64 a=base0+c*C, b=std::min<u64>(a+C, o.endx+1);
      u16* gp=gapsAll+s*gapcap; Group* gr=grpAll+s*grpcap; u32 goff=(u32)(s*gapcap);
      u64 prev=a, cnt=0, ganchor=a, gstart=0; u32 ng=0, gcount=0;
      for(;;){
        if(pi>=it.size_){ it.generate_next_primes(); pi=0; }
        u64 p=it.primes_[pi]; if(p>=b) break; pi++;
        u64 d=p-prev; if(d>65535 || cnt>=gapcap){ sieveErr=true; stop=true; return; }
        gp[cnt++]=(u16)d; prev=p;
        if(++gcount==G){ gr[ng++]=Group{ganchor,0,(u32)(goff+gstart),gcount}; ganchor=p; gstart=cnt; gcount=0; }
      }
      if(gcount) gr[ng++]=Group{ganchor,0,(u32)(goff+gstart),gcount};
      if(ng>grpcap){ sieveErr=true; stop=true; return; }
      for(u64 k=ng;k<grpcap;k++) gr[k]=Group{0,0,goff,0};
      slotCount[s]=cnt;
      slotChunk[s].store(c+1, std::memory_order_release);
    }
  };

  // ---- GPU sieve set-up (only with --gpu N and when the range qualifies, see gpuOK) ----
  //   Shared read-only: sieving primes (17..sqrt(end)), the two presieve patterns, the work items.
  //   Per GPU producer: r0, state, bitmap, block counts/offsets, total, prime positions, error flag,
  //   command queue. Each producer has its own buffers, so several producers keep the GPU busy.
  // GPU sieve resources (only if requested)
  const u32 nbitsC=(u32)(C/2);
  bool gpuOK = o.gpu>0 && (base0%2==0) && base0 > (1ull<<34) && (C % (2*262144))==0 && (u64)LAMBDA*nbitsC <= (1ull<<31);
  if(o.gpu>0 && !gpuOK) logmsg("GPU sieve disabled (needs even chunk starts, x > 2^34, C multiple of 2^19, lambda*C/2 <= 2^31)");
  id<MTLComputePipelineState> psInit=nil,psLarge=nil,psSmall=nil,psCount=nil,psScan=nil,psEmit=nil,psGaps=nil,psFill=nil;
  id<MTLBuffer> gPat2=nil,gItems=nil; u32 gNitems=0, gItemEnd=0;
  id<MTLBuffer> gPrimes=nil,gR0=nil,gState=nil,gPat=nil,gBits=nil,gCnt=nil,gOff=nil,gTotal=nil,gPbuf=nil,gErr=nil;
  u32 gNprimes=0, gNsmall=0;
  id<MTLCommandQueue> gq=nil;
  std::vector<id<MTLBuffer>> vR0,vState,vBits,vCnt,vOff,vTotal,vPbuf,vErr; std::vector<id<MTLCommandQueue>> vQ;
  if(gpuOK){
    auto mk=[&](NSString* n){ id<MTLComputePipelineState> p=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:n] error:nil]; if(!p){ fprintf(stderr,"pipeline %s failed\n",[n UTF8String]); exit(1);} return p; };
    psInit=mk(@"seg_init"); psLarge=mk(@"sieve_large"); psSmall=mk(@"sieve_small"); psCount=mk(@"count_blocks");
    psScan=mk(@"scan_blocks"); psEmit=mk(@"emit_primes"); psGaps=mk(@"make_gaps"); psFill=mk(@"fill_groups");
    std::vector<u32> pr; primesieve::generate_primes(17, (u64)sqrtl((long double)o.endx)+2, &pr);
    gNprimes=(u32)pr.size(); while(gNsmall<gNprimes && pr[gNsmall]<o.Q1) gNsmall++;
    std::vector<u32> pat((15015+64)/32+2,0);
    for(u32 k=0;k<15015+64;k++){ u64 n=2*(u64)k+1; if(n%3==0||n%5==0||n%7==0||n%11==0||n%13==0) pat[k>>5]|=1u<<(k&31); }
    std::vector<u32> pat2((7429+64)/32+2,0);
    for(u32 k=0;k<7429+64;k++){ u64 n=2*(u64)k+1; if(n%17==0||n%19==0||n%23==0) pat2[k>>5]|=1u<<(k&31); }
    if(pr.size()<3 || pr[0]!=17 || pr[1]!=19 || pr[2]!=23){ fprintf(stderr,"unexpected sieving prime list\n"); exit(1); }
    std::vector<u32> items;   // (prime index, start bit) pairs: work items of <= 64 hits for 29 <= q < 2048
    u32 ie=3; while(ie<gNsmall && pr[ie]<2048) ie++;
    for(u32 k=3;k<ie;k++){ u32 q=pr[k]; for(u32 st=0; st<262144; st+=64*q){ items.push_back(k); items.push_back(st);} }
    gItemEnd=ie; gNitems=(u32)(items.size()/2);
    gPat2=[dev newBufferWithBytes:pat2.data() length:pat2.size()*4 options:MTLResourceStorageModeShared];
    gItems=[dev newBufferWithBytes:items.data() length:std::max<size_t>(items.size(),2)*4 options:MTLResourceStorageModeShared];
    gPrimes=[dev newBufferWithBytes:pr.data() length:pr.size()*4 options:MTLResourceStorageModeShared];
    gPat=[dev newBufferWithBytes:pat.data() length:pat.size()*4 options:MTLResourceStorageModeShared];
    for(int gi=0; gi<o.gpu; gi++){   // one buffer set + queue per GPU producer thread
      vR0.push_back([dev newBufferWithLength:pr.size()*4 options:MTLResourceStorageModeShared]);
      vState.push_back([dev newBufferWithLength:pr.size()*4 options:MTLResourceStorageModeShared]);
      vBits.push_back([dev newBufferWithLength:nbitsC/8 options:MTLResourceStorageModeShared]);
      vCnt.push_back([dev newBufferWithLength:(nbitsC/1024+16)*4 options:MTLResourceStorageModeShared]);
      vOff.push_back([dev newBufferWithLength:(nbitsC/1024+16)*4 options:MTLResourceStorageModeShared]);
      vTotal.push_back([dev newBufferWithLength:16 options:MTLResourceStorageModeShared]);
      vPbuf.push_back([dev newBufferWithLength:gapcap*4 options:MTLResourceStorageModeShared]);
      vErr.push_back([dev newBufferWithLength:16 options:MTLResourceStorageModeShared]);
      vQ.push_back([dev newCommandQueue]);
    }
    gR0=vR0[0]; gState=vState[0]; gBits=vBits[0]; gCnt=vCnt[0]; gOff=vOff[0]; gTotal=vTotal[0]; gPbuf=vPbuf[0]; gErr=vErr[0]; gq=vQ[0];
    logmsg("GPU sieve enabled: %u sieving primes (%u small < Q1=%u, %u work items)",gNprimes,gNsmall,o.Q1,gNitems);
  }
  // gpu_segment(gi, c0, c1): GPU producer gi sieves chunks [c0, c1) (a full segment).
  //   seg_init once, then per chunk one command buffer: clear bitmap, sieve_large, sieve_small,
  //   count/scan/emit, make_gaps, fill_groups, written straight into the chunk's ring slot. The host
  //   waits for completion, checks the error flag and total <= gapcap, then publishes the slot.
  //   Failures: command buffer error, gap or capacity error -> sieveErr + stop (consumer exits 4).
  //   gpuChunks counts GPU-sieved chunks for the progress log.
  std::atomic<u64> gpuChunks{0};
  auto gpu_segment=[&](int gi, u64 c0, u64 c1){
    id<MTLBuffer> gR0=vR0[gi], gState=vState[gi], gBits=vBits[gi], gCnt=vCnt[gi], gOff=vOff[gi], gTotal=vTotal[gi], gPbuf=vPbuf[gi], gErr=vErr[gi];
    id<MTLCommandQueue> gq=vQ[gi];
    SieveParams P{}; P.segStart=base0+c0*C; P.nsmall=gNsmall; P.nprimes=gNprimes; P.nitems=gNitems; P.itemEnd=gItemEnd; P.gapcap=(u32)gapcap; P.grpcap=(u32)grpcap; P.G=G; P.nbits=nbitsC;
    {
      id<MTLCommandBuffer> cb=[gq commandBuffer]; id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder];
      [e setComputePipelineState:psInit]; [e setBuffer:gPrimes offset:0 atIndex:0]; [e setBuffer:gR0 offset:0 atIndex:1]; [e setBuffer:gState offset:0 atIndex:2];
      [e setBytes:&P length:sizeof P atIndex:3];
      [e dispatchThreads:MTLSizeMake(gNprimes,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
    }
    for(u64 c=c0;c<c1;c++){
      if(!wait_slot(c)) return;
      u64 s=c%R;
      P.chunkStart=base0+c*C; P.chunkBitOff=(u32)((c-c0)*nbitsC); P.goff=(u32)(s*gapcap); P.grpoff=(u32)(s*grpcap);
      *(u32*)[gErr contents]=0;
      id<MTLCommandBuffer> cb=[gq commandBuffer];
      { id<MTLBlitCommandEncoder> bl=[cb blitCommandEncoder]; [bl fillBuffer:gBits range:NSMakeRange(0,nbitsC/8) value:0]; [bl endEncoding]; }
      id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder];
      [e setComputePipelineState:psLarge]; [e setBuffer:gPrimes offset:0 atIndex:0]; [e setBuffer:gState offset:0 atIndex:1]; [e setBuffer:gBits offset:0 atIndex:2];
      [e setBytes:&P length:sizeof P atIndex:3];
      [e dispatchThreads:MTLSizeMake(std::max<u32>(1,(gNprimes-gNsmall+o.ppt-1)/o.ppt),1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
      [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
      [e setComputePipelineState:psSmall]; [e setBuffer:gPrimes offset:0 atIndex:0]; [e setBuffer:gR0 offset:0 atIndex:1]; [e setBuffer:gBits offset:0 atIndex:2];
      [e setBuffer:gPat offset:0 atIndex:3]; [e setBytes:&P length:sizeof P atIndex:4]; [e setBuffer:gPat2 offset:0 atIndex:5]; [e setBuffer:gItems offset:0 atIndex:6];
      [e dispatchThreadgroups:MTLSizeMake(nbitsC/262144,1,1) threadsPerThreadgroup:MTLSizeMake(1024,1,1)];
      [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
      [e setComputePipelineState:psCount]; [e setBuffer:gBits offset:0 atIndex:0]; [e setBuffer:gCnt offset:0 atIndex:1]; [e setBytes:&P length:sizeof P atIndex:2];
      [e dispatchThreads:MTLSizeMake(nbitsC/4096,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
      [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
      [e setComputePipelineState:psScan]; [e setBuffer:gCnt offset:0 atIndex:0]; [e setBuffer:gOff offset:0 atIndex:1]; [e setBuffer:gTotal offset:0 atIndex:2];
      [e setBytes:&P length:sizeof P atIndex:3];
      [e dispatchThreadgroups:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(1024,1,1)];
      [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
      [e setComputePipelineState:psEmit]; [e setBuffer:gBits offset:0 atIndex:0]; [e setBuffer:gOff offset:0 atIndex:1]; [e setBuffer:gPbuf offset:0 atIndex:2];
      [e setBytes:&P length:sizeof P atIndex:3];
      [e dispatchThreads:MTLSizeMake(nbitsC/4096,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
      [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
      [e setComputePipelineState:psGaps]; [e setBuffer:gPbuf offset:0 atIndex:0]; [e setBuffer:gTotal offset:0 atIndex:1]; [e setBuffer:gapsBuf offset:0 atIndex:2];
      [e setBuffer:gErr offset:0 atIndex:3]; [e setBytes:&P length:sizeof P atIndex:4];
      [e dispatchThreads:MTLSizeMake(gapcap,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
      [e setComputePipelineState:psFill]; [e setBuffer:gPbuf offset:0 atIndex:0]; [e setBuffer:gTotal offset:0 atIndex:1]; [e setBuffer:grpBuf offset:0 atIndex:2];
      [e setBytes:&P length:sizeof P atIndex:3];
      [e dispatchThreads:MTLSizeMake(grpcap,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)];
      [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
      u32 total=*(u32*)[gTotal contents]; u32 gerr=*(u32*)[gErr contents];
      if(cb.status!=MTLCommandBufferStatusCompleted || gerr || total>gapcap){ logmsg("ERROR: GPU sieve failed (status %ld err %u total %u)",(long)cb.status,gerr,total); sieveErr=true; stop=true; return; }
      slotCount[s]=total;
      slotChunk[s].store(c+1, std::memory_order_release);
      gpuChunks++;
    }
  };
  // ---- --gpubench K: time every GPU sieve stage on its own (one command buffer per stage) over K
  //      chunks starting at x, print ms/chunk and exit. Writes into ring slot 0 only. ----
  if(o.gpubench>0 && gpuOK){
    // time each GPU sieve stage separately (separate command buffers) over gpubench chunks
    SieveParams P{}; P.segStart=base0; P.nsmall=gNsmall; P.nprimes=gNprimes; P.nitems=gNitems; P.itemEnd=gItemEnd; P.gapcap=(u32)gapcap; P.grpcap=(u32)grpcap; P.G=G; P.nbits=nbitsC;
    double tt[9]={0}; const char* nm[9]={"seg_init","clear","large","small","count","scan","emit","gaps","groups"};
    auto run1=[&](int k, void (^enc)(id<MTLComputeCommandEncoder>)){
      id<MTLCommandBuffer> cb=[gq commandBuffer]; id<MTLComputeCommandEncoder> e=[cb computeCommandEncoder]; enc(e); [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
      tt[k]+=cb.GPUEndTime-cb.GPUStartTime; };
    run1(0, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psInit]; [e setBuffer:gPrimes offset:0 atIndex:0]; [e setBuffer:gR0 offset:0 atIndex:1]; [e setBuffer:gState offset:0 atIndex:2];
      [e setBytes:&P length:sizeof P atIndex:3]; [e dispatchThreads:MTLSizeMake(gNprimes,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; });
    for(int c=0;c<o.gpubench;c++){
      P.chunkStart=base0+(u64)c*C; P.chunkBitOff=(u32)(c*nbitsC); P.goff=0; P.grpoff=0;
      { id<MTLCommandBuffer> cb=[gq commandBuffer]; id<MTLBlitCommandEncoder> bl=[cb blitCommandEncoder]; [bl fillBuffer:gBits range:NSMakeRange(0,nbitsC/8) value:0]; [bl endEncoding]; [cb commit]; [cb waitUntilCompleted]; tt[1]+=cb.GPUEndTime-cb.GPUStartTime; }
      run1(2, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psLarge]; [e setBuffer:gPrimes offset:0 atIndex:0]; [e setBuffer:gState offset:0 atIndex:1]; [e setBuffer:gBits offset:0 atIndex:2];
        [e setBytes:&P length:sizeof P atIndex:3]; [e dispatchThreads:MTLSizeMake(std::max<u32>(1,(gNprimes-gNsmall+o.ppt-1)/o.ppt),1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; });
      run1(3, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psSmall]; [e setBuffer:gPrimes offset:0 atIndex:0]; [e setBuffer:gR0 offset:0 atIndex:1]; [e setBuffer:gBits offset:0 atIndex:2];
        [e setBuffer:gPat offset:0 atIndex:3]; [e setBytes:&P length:sizeof P atIndex:4]; [e setBuffer:gPat2 offset:0 atIndex:5]; [e setBuffer:gItems offset:0 atIndex:6]; [e dispatchThreadgroups:MTLSizeMake(nbitsC/262144,1,1) threadsPerThreadgroup:MTLSizeMake(1024,1,1)]; });
      run1(4, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psCount]; [e setBuffer:gBits offset:0 atIndex:0]; [e setBuffer:gCnt offset:0 atIndex:1]; [e setBytes:&P length:sizeof P atIndex:2];
        [e dispatchThreads:MTLSizeMake(nbitsC/4096,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; });
      run1(5, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psScan]; [e setBuffer:gCnt offset:0 atIndex:0]; [e setBuffer:gOff offset:0 atIndex:1]; [e setBuffer:gTotal offset:0 atIndex:2];
        [e setBytes:&P length:sizeof P atIndex:3]; [e dispatchThreadgroups:MTLSizeMake(1,1,1) threadsPerThreadgroup:MTLSizeMake(1024,1,1)]; });
      run1(6, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psEmit]; [e setBuffer:gBits offset:0 atIndex:0]; [e setBuffer:gOff offset:0 atIndex:1]; [e setBuffer:gPbuf offset:0 atIndex:2];
        [e setBytes:&P length:sizeof P atIndex:3]; [e dispatchThreads:MTLSizeMake(nbitsC/4096,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; });
      run1(7, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psGaps]; [e setBuffer:gPbuf offset:0 atIndex:0]; [e setBuffer:gTotal offset:0 atIndex:1]; [e setBuffer:gapsBuf offset:0 atIndex:2];
        [e setBuffer:gErr offset:0 atIndex:3]; [e setBytes:&P length:sizeof P atIndex:4]; [e dispatchThreads:MTLSizeMake(gapcap,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; });
      run1(8, ^(id<MTLComputeCommandEncoder> e){ [e setComputePipelineState:psFill]; [e setBuffer:gPbuf offset:0 atIndex:0]; [e setBuffer:gTotal offset:0 atIndex:1]; [e setBuffer:grpBuf offset:0 atIndex:2];
        [e setBytes:&P length:sizeof P atIndex:3]; [e dispatchThreads:MTLSizeMake(grpcap,1,1) threadsPerThreadgroup:MTLSizeMake(256,1,1)]; });
    }
    double tot=0; for(int k=1;k<9;k++) tot+=tt[k];
    printf("GPU sieve bench: %d chunks of %llu numbers, Q1=%u\n",o.gpubench,(unsigned long long)C,o.Q1);
    for(int k=0;k<9;k++) printf("  %-9s %8.3f ms/chunk%s\n",nm[k],1e3*tt[k]/(k==0?1:o.gpubench),k==0?" (once per segment)":"");
    printf("  total    %8.3f ms/chunk -> %.3e numbers/s (excluding seg_init)\n",1e3*tot/o.gpubench,(double)C*o.gpubench/tot);
    return 0;
  }
  // producer(gi): thread body. Repeatedly claims the next segment and sieves it, on the CPU (gi < 0)
  //   or on GPU buffer set gi. The last, partial segment always goes to the CPU path. With --qos the GPU
  //   producers get USER_INTERACTIVE and the CPU sieve threads USER_INITIATED -15. That keeps the
  //   GPU fed when all cores are busy (+12-30% measured).
  auto producer=[&](int gi){             // gi < 0: CPU producer, else GPU producer with buffer set gi
    // GPU producers only feed the GPU; give them priority over the CPU sieve threads so the GPU never starves
    if(o.qos){ if(gi<0) pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, -15); else pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0); }
    for(;;){
      u64 sg=nextSeg++; if(sg>=nseg || stop) return;
      u64 c0=sg*LAMBDA, c1=std::min<u64>(c0+LAMBDA, nchunks);
      bool full = base0+c1*C-1 <= o.endx;     // every chunk of the segment is complete
      if(gi>=0 && full) gpu_segment(gi,c0,c1); else cpu_segment(c0,c1);
      if(stop) return;
    }
  };
  std::vector<std::thread> prod;
  for(int t=0;t<o.threads;t++) prod.emplace_back(producer,-1);
  if(gpuOK) for(int t=0;t<o.gpu;t++) prod.emplace_back(producer,t);

  // =================================================================================================
  // CONSUMER LOOP: process batches of B consecutive chunks in order. For each batch:
  //   wait for its chunks -> fill pidx -> pass 1 -> prefix sums -> pass 2 -> checks -> hits -> advance.
  // Statistics: sum_wait (waiting for producers), sum_k1/sum_k2 (pass-1/pass-2 time), sum_gpu (total).
  // =================================================================================================
  if(o.qos) pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);   // consumer feeds the GPU too
  auto t_start=std::chrono::steady_clock::now(); auto t_lastlog=t_start, t_lastsave=t_start;
  std::mt19937_64 rng(0x5eed ^ o.x);
  u64 x=o.x, m=o.m; Big S=o.S; const u64 x0=o.x;
  u64 batches=0; double sum_gpu=0, sum_wait=0, sum_k1=0, sum_k2=0; u64 nextCk = o.ckevery ? (x/o.ckevery+1)*o.ckevery : ~0ull;
  u64 next_c=0; int rc=0;
  while(next_c<nchunks){
    u64 nb=std::min<u64>(B, nchunks-next_c);
    u64 s0=next_c%R;
    // wait for chunks next_c .. next_c+nb-1
    auto w0=std::chrono::steady_clock::now();
    for(u64 k=0;k<nb;k++){ while(slotChunk[s0+k].load(std::memory_order_acquire)!=next_c+k+1){ if(sieveErr){ logmsg("ERROR: sieve buffer overflow / gap too large"); stop=true; rc=4; goto out; } usleep(200);} }
    sum_wait+=std::chrono::duration<double>(std::chrono::steady_clock::now()-w0).count();
    {
      auto g0=std::chrono::steady_clock::now();
      Group* grp=grpAll+s0*grpcap; u64 ngr=nb*grpcap; u32 ngroups=(u32)ngr;
      u64 pidx=0, total=0;
      for(u64 k=0;k<nb;k++){ Group* gr=grp+k*grpcap; for(u64 j=0;j<grpcap;j++){ gr[j].pidx=pidx; pidx+=gr[j].count; } total+=slotCount[s0+k]; }
      if(pidx!=total){ logmsg("ERROR: group counts inconsistent"); stop=true; rc=9; goto out; }
      NSUInteger offG=s0*grpcap*sizeof(Group), off64=s0*grpcap*64;
      u64* sumsW=(u64*)[sumsBuf contents]+s0*grpcap*8;
      u64* endsW=(u64*)[endsBuf contents]+s0*grpcap*8;
      // Pass 1 produces sums[g] for every group of the batch:
      //   --cpuarith W with --cpupass1 1 : W CPU threads, pow7_cpu (independent of the GPU code)
      //   otherwise                       : GPU kernel group_sums (power sums), aerr checked afterwards
      std::vector<std::pair<u64,u64>> bhits;   // hits of this batch: (m, p)
      if(o.cpuarith>0 && o.cpupass1){
        // independent CPU arithmetic path (pow7_cpu / divides_cpu); pass 1: group sums on W threads
        auto c0=std::chrono::steady_clock::now();
        const int W=o.cpuarith;
        { std::vector<std::thread> ws; for(int w=0;w<W;w++) ws.emplace_back([&,w](){
            if(o.qos) pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
            u64 lo=ngr*w/W, hi=ngr*(w+1)/W;
            for(u64 g=lo; g<hi; g++){ Big acc{}; u64 p=grp[g].anchor;
              for(u32 k=0;k<grp[g].count;k++){ p+=gapsAll[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(acc,r); }
              memcpy(sumsW+8*g, acc.w, 64); }
          }); for(auto& t:ws) t.join(); }
        sum_k1+=std::chrono::duration<double>(std::chrono::steady_clock::now()-c0).count();
      } else {
        {
          id<MTLCommandBuffer> cb=[q commandBuffer]; id<MTLComputeCommandEncoder> enc=[cb computeCommandEncoder];
          [enc setComputePipelineState:psSum];
          [enc setBuffer:gapsBuf offset:0 atIndex:0]; [enc setBuffer:grpBuf offset:offG atIndex:1]; [enc setBuffer:sumsBuf offset:off64 atIndex:2];
          [enc setBytes:&ngroups length:4 atIndex:3]; [enc setBuffer:aerrBuf offset:0 atIndex:4];
          NSUInteger tg=std::min<NSUInteger>(256, psSum.maxTotalThreadsPerThreadgroup);
          [enc dispatchThreads:MTLSizeMake(ngroups,1,1) threadsPerThreadgroup:MTLSizeMake(tg,1,1)];
          [enc endEncoding]; [cb commit]; [cb waitUntilCompleted];
          if(cb.status!=MTLCommandBufferStatusCompleted){ logmsg("ERROR GPU kernel1 status %ld",(long)cb.status); stop=true; rc=5; goto out; }
          sum_k1+=cb.GPUEndTime-cb.GPUStartTime;
        }
      }
      if(*(u32*)[aerrBuf contents]){ logmsg("ERROR: group span >= 2^24 in group_sums"); stop=true; rc=10; goto out; }
      // Exact prefix sums on the CPU: pre[g] = S + sums[0] + ... + sums[g-1]; run = S after the batch.
      // Pass 2 then recomputes every group from pre[g]:
      //   --cpuarith W : W CPU threads, pow7_cpu + divides_cpu (fully independent of the GPU kernels)
      //   otherwise    : GPU kernel group_test
      const u64* sums=sumsW; u64* pre=(u64*)[preBuf contents]+s0*grpcap*8;
      Big run=S;
      for(u64 g=0; g<ngr; g++){ memcpy(pre+8*g, run.w, 64); big_add(run, sums+8*g); }
      if(o.cpuarith>0){
        // pass 2: running exact S per group, divisibility test for odd m
        auto c0=std::chrono::steady_clock::now();
        const int W=o.cpuarith; std::mutex hmu; const u64 mb=m;
        { std::vector<std::thread> ws; for(int w=0;w<W;w++) ws.emplace_back([&,w](){
            if(o.qos) pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
            u64 lo=ngr*w/W, hi=ngr*(w+1)/W;
            for(u64 g=lo; g<hi; g++){ Big sg; memcpy(sg.w, pre+8*g, 64); u64 mm=mb+grp[g].pidx; u64 p=grp[g].anchor;
              for(u32 k=0;k<grp[g].count;k++){ p+=gapsAll[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(sg,r); mm++;
                if((mm&1) && divides_cpu(sg.w,mm)){ std::lock_guard<std::mutex> lk(hmu); bhits.push_back({mm,p}); } }
              memcpy(endsW+8*g, sg.w, 64); }
          }); for(auto& t:ws) t.join(); }
        sum_k2+=std::chrono::duration<double>(std::chrono::steady_clock::now()-c0).count();
      } else {
        *(u32*)[nhitsBuf contents]=0;
        {
          u64 mb=m;
          id<MTLCommandBuffer> cb=[q commandBuffer]; id<MTLComputeCommandEncoder> enc=[cb computeCommandEncoder];
          [enc setComputePipelineState:psTest];
          [enc setBuffer:gapsBuf offset:0 atIndex:0]; [enc setBuffer:grpBuf offset:offG atIndex:1]; [enc setBuffer:preBuf offset:off64 atIndex:2];
          [enc setBuffer:endsBuf offset:off64 atIndex:3]; [enc setBuffer:nhitsBuf offset:0 atIndex:4]; [enc setBuffer:hitsBuf offset:0 atIndex:5];
          [enc setBytes:&ngroups length:4 atIndex:6]; [enc setBytes:&mb length:8 atIndex:7];
          NSUInteger tg=std::min<NSUInteger>(256, psTest.maxTotalThreadsPerThreadgroup);
          [enc dispatchThreads:MTLSizeMake(ngroups,1,1) threadsPerThreadgroup:MTLSizeMake(tg,1,1)];
          [enc endEncoding]; [cb commit]; [cb waitUntilCompleted];
          if(cb.status!=MTLCommandBufferStatusCompleted){ logmsg("ERROR GPU kernel2 status %ld",(long)cb.status); stop=true; rc=5; goto out; }
          sum_k2+=cb.GPUEndTime-cb.GPUStartTime;
        }
        u32 gnh=*(u32*)[nhitsBuf contents]; const u64* hv=(const u64*)[hitsBuf contents];
        for(u32 h=0; h<gnh && h<1024; h++) bhits.push_back({hv[2*h], hv[2*h+1]});
      }
      sum_gpu+=std::chrono::duration<double>(std::chrono::steady_clock::now()-g0).count();
      // ---- batch checks (abort without advancing the state on any failure) ----
      //   ends[g] == pre[g+1] for every group, and ends[last] == run: pass 1 and pass 2 agree exactly.
      //   --spot: random groups recomputed with pow7_cpu must equal sums[g].
      //   --verify: full single-threaded CPU recomputation of the batch (testing only).
      const u64* ends=endsW;
      for(u64 g=0; g+1<ngr; g++){ if(memcmp(ends+8*g, pre+8*(g+1), 64)!=0){ logmsg("ERROR: kernel mismatch at group %llu",(unsigned long long)g); stop=true; rc=6; goto out; } }
      if(memcmp(ends+8*(ngr-1), run.w, 64)!=0){ logmsg("ERROR: final S mismatch"); stop=true; rc=6; goto out; }
      for(int t=0;t<o.spot;t++){
        u64 g=rng()%ngr; if(grp[g].count==0) continue;
        Big acc{}; u64 p=grp[g].anchor; for(u32 k=0;k<grp[g].count;k++){ p+=gapsAll[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(acc,r); }
        if(memcmp(acc.w, sums+8*g, 64)!=0){ logmsg("ERROR: GPU/CPU group sum mismatch at group %llu",(unsigned long long)g); stop=true; rc=7; goto out; }
      }
      if(o.verify){
        Big s2=S; u64 mm=m; u64 nh=0;
        for(u64 g=0; g<ngr; g++){ u64 p=grp[g].anchor; for(u32 k=0;k<grp[g].count;k++){ p+=gapsAll[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(s2,r); mm++; if((mm&1) && divides_cpu(s2.w,mm)){ nh++; logmsg("  cpu-verify hit m=%llu p=%llu",(unsigned long long)mm,(unsigned long long)p);} } }
        if(memcmp(s2.w,run.w,64)!=0 || mm!=m+total){ logmsg("ERROR: CPU verify mismatch"); stop=true; rc=8; goto out; }
      }
      u32 nh=(u32)bhits.size();
      for(auto& hp: bhits){
        logmsg("HIT m=%llu p=%llu",(unsigned long long)hp.first,(unsigned long long)hp.second);
        if(!o.hitsfile.empty()){ FILE* f=fopen(o.hitsfile.c_str(),"a"); if(f){ fprintf(f,"%llu %llu\n",(unsigned long long)hp.first,(unsigned long long)hp.second); fclose(f);} }
      }
      // ---- hits were logged as "HIT m=.. p=.." and appended to --hits. Now advance the state:
      //      S += batch sum, m += primes in batch, x = end of the batch's last chunk. Free the ring
      //      slots, save the state (every ~10 s and at the end), append a checkpoint line every
      //      --ckevery numbers, and log progress every --logevery seconds. ----
      // advance
      S=run; m+=total; x=std::min<u64>(base0+(next_c+nb)*C-1, o.endx); batches++;
      next_c+=nb;
      consumed.store(next_c, std::memory_order_release);
      auto now=std::chrono::steady_clock::now();
      bool last = next_c>=nchunks;
      if(!o.state.empty() && (last || std::chrono::duration<double>(now-t_lastsave).count()>10)){ save_state(o.state,x,m,S); t_lastsave=now; }
      if(!o.ckfile.empty() && (x>=nextCk || last)){
        FILE* f=fopen(o.ckfile.c_str(),"a"); if(f){ fprintf(f,"x %llu m %llu S %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str()); fclose(f);}
        while(nextCk<=x) nextCk+=o.ckevery;
      }
      double el=std::chrono::duration<double>(now-t_start).count();
      if(last || nh || std::chrono::duration<double>(now-t_lastlog).count()>=o.logevery){
        logmsg("x=%llu m=%llu batches=%llu gpuchunks=%llu | %.3e num/s, gpu %.3fs/batch (k1 %.3f k2 %.3f), wait %.3fs/batch",
             (unsigned long long)x,(unsigned long long)m,(unsigned long long)batches,(unsigned long long)gpuChunks.load(),(double)(x-x0)/el, sum_gpu/batches, sum_k1/batches, sum_k2/batches, sum_wait/batches);
        t_lastlog=now;
      }
    }
  }
  // ---- shutdown: on success or error, stop the producers and join them. Return the exit code. ----
out:
  stop=true;
  for(auto& t:prod) t.join();
  if(rc) return rc;
  logmsg("DONE x=%llu m=%llu S=%s",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  printf("FINAL x %llu m %llu S %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  }
  return 0;
}
