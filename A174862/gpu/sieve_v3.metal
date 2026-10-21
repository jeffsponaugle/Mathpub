// sieve_v3.metal — Metal compute kernels for the A174862 GPU scanner (host: a174862_gpu.mm).
//
// THEORY OF OPERATION
// -------------------
// Goal: for every prime p in a chunk [lo, hi), in increasing order, form S(p) = sum of q^2 over
// primes q <= p (mod 10^18) and report p if S(p) has >= rmin trailing decimal zeros.
//
// Wheel-30 layout. Numbers coprime to 30 are n = B0 + 30*j + r_k with r_k in RK[] (8 residue
// classes, B0 a multiple of 30). Each class is its own bit array indexed by j ("class array"), so a
// sieving prime p hits class k exactly at j = j0(p,k) + m*p, a plain arithmetic progression with
// one start offset per (prime, class). A "round" covers L = 2^LOGL indices per class
// (30*L ~ 1.0e9 numbers). Round state per (prime, class) is "next hit index relative to the round
// start" (med_j0 / large_st).
//
// Sieving, per round:
//   large primes  (p > PL):  large_mark     each (prime, class) walks its hits and atomically ORs
//                            them into a device bitmap (one 4 MB bitmap per class).
//   small/medium (p <= PL):  block_sieve    one threadgroup per (class, block of BLK = 2^18
//                            indices). It loads the block's large marks into 32 KB of threadgroup
//                            memory, crosses off small/medium primes with threadgroup atomics, and
//                            writes the complement ("fin": 1 = prime) to device memory.
//                            Small primes (< 1024) have many hits per block, so the host splits
//                            each one into several "tasks" (phase, stride) to balance threads.
// Prefix sums, per round. Thread t owns word t of all 8 class arrays, i.e. the 32 consecutive
// wheel positions jj = 0..31: numbers [B0 + 960t, B0 + 960(t+1)), with in-order position
// u = 30*jj + r_k.
//   scanA  per-thread sums via popcounts (no per-prime loop), reduced to one total per threadgroup
//   scanB  one threadgroup: exclusive prefix of the threadgroup totals plus the running S of
//          previous rounds; advances the running S; resets the candidate counter
//   scanC  per thread: exclusive prefix inside the threadgroup, then walk the thread's primes in
//          numeric order keeping only S mod 2^32. Since 2^18 | 10^18, its low 18 bits are exact,
//          so (S & mask) == 0 is a necessary condition for v >= rmin. Passing primes are queued.
//   scanD  for each queued candidate, recompute S exactly mod 10^18 and test the trailing zeros.
// Between rounds med_update shifts medium offsets by -L. Between chunks the host either re-inits
// all offsets (init_offsets) or shifts them with rebase.
//
// Exact small integers instead of 64-bit modular arithmetic (which needs slow software division
// on GPUs): with base_t = Btg + v (Btg = first number of the threadgroup, v = 960*lid) a thread's
// sum over its primes n = base_t + u is
//   sum (Btg + v + u)^2 = Btg^2*A + 2*Btg*B + C,  A = cnt,  B = v*cnt + su,
//                         C = v^2*cnt + 2*v*su + su2   (su = sum u, su2 = sum u^2).
// A, B, C are small and exact (threadgroup totals < 2^18, 2.6e11, 2.6e17), so only ONE thread per
// threadgroup (and each rare candidate) does mod-10^18 multiplications.
//
// Limits: sieving primes and offsets are 32-bit (stop < ~1.8e19); the scanned range must start
// above sqrt(stop) so no sieving prime is itself scanned (host enforces this).
#include <metal_stdlib>
using namespace metal;

#define LOGL 25
#define L (1u << LOGL)          // indices per class per round
#define LW (L / 32)             // 32-bit words per class per round (= scan threads per round)
#define BLK (1u << 18)          // indices per sieve block (32 KB of threadgroup bits)
#define BLKW (BLK / 32)
#define NBLK (L / BLK)          // blocks per class per round

constant ulong MOD = 1000000000000000000ul;
constant ulong E9 = 1000000000ul;
constant uint RK[8] = {1, 7, 11, 13, 17, 19, 23, 29};   // residues coprime to 30, in increasing order

// Must match struct Params in a174862_gpu.mm byte for byte.
struct Params {
  ulong B0, lo, hi;     // round base (multiple of 30); numbers outside [lo, hi) are ignored
  uint ntasks, nsmall, nmed, nlarge, mask, rmin, pad0, pad1;
};

// (a + b) mod 10^18 for a, b < 10^18.
inline ulong addmod(ulong a, ulong b) { ulong r = a + b; return r >= MOD ? r - MOD : r; }

// (a * b) mod 10^18 for a, b < 10^18, in 64-bit arithmetic: split a = a1*10^9 + a0 (likewise b);
// the a1*b1*10^18 term vanishes and every remaining product is < 2*10^18 < 2^64.
inline ulong mulmod(ulong a, ulong b) {
  ulong a1 = a / E9, a0 = a - a1 * E9;
  ulong b1 = b / E9, b0 = b - b1 * E9;
  ulong mid = (a1 * b0 + a0 * b1) % E9;
  ulong r = mid * E9 + a0 * b0;
  return r >= MOD ? r - MOD : r;
}

// Trailing decimal zeros of a residue mod 10^18 ("v"); 0 counts as 18.
inline uint tzdec(ulong r) {
  if (r == 0) return 18;
  uint v = 0;
  while (r % 10 == 0) { r /= 10; v++; }
  return v;
}

// One thread per sieving prime: compute, for each class k, the first index j >= 0 with
// p | B0 + 30*j + r_k, i.e. j0 = -(B0 + r_k) * 30^{-1} mod p (inv30 precomputed on the host).
kernel void init_offsets(device const uint* primes [[buffer(0)]],
                         device const uint* inv30 [[buffer(1)]],
                         device uint* med_j0 [[buffer(2)]],      // [8][nmed]
                         device uint* large_st [[buffer(3)]],    // [8][nlarge]
                         constant Params& P [[buffer(4)]],
                         uint i [[thread_position_in_grid]]) {
  uint n = P.nmed + P.nlarge;
  if (i >= n) return;
  uint p = primes[i];
  uint rB = uint(P.B0 % ulong(p));
  ulong iv = inv30[i];
  for (uint k = 0; k < 8; k++) {
    uint a = (rB + RK[k]) % p;
    a = a ? p - a : 0;
    uint j0 = uint((ulong(a) * iv) % ulong(p));
    if (i < P.nmed) med_j0[k * P.nmed + i] = j0;
    else large_st[k * P.nlarge + (i - P.nmed)] = j0;
  }
}

// Re-express all offsets relative to a new base that lies delta indices BEFORE the old one (the
// next chunk starts inside the previous chunk's last round). Hits continue with period p, so the
// first hit at or after the new base is (j + delta) mod p. This is cheaper than init_offsets'
// 64-bit modulo.
kernel void rebase(device const uint* primes [[buffer(0)]],
                   device uint* med_j0 [[buffer(1)]],
                   device uint* large_st [[buffer(2)]],
                   constant Params& P [[buffer(3)]],
                   constant uint& delta [[buffer(4)]],
                   uint g [[thread_position_in_grid]]) {
  uint nm = 8 * P.nmed;
  if (g < nm) {
    uint p = primes[g % P.nmed];
    med_j0[g] = (med_j0[g] + delta) % p;
  } else if (g < nm + 8 * P.nlarge) {
    uint i = g - nm;
    uint p = primes[P.nmed + i % P.nlarge];
    large_st[i] = (large_st[i] + delta) % p;
  }
}

// Advance medium offsets to the next round: j0 <- (j0 - L) mod p.
kernel void med_update(device const uint* primes [[buffer(0)]],
                       device uint* med_j0 [[buffer(1)]],
                       constant Params& P [[buffer(2)]],
                       uint g [[thread_position_in_grid]]) {
  if (g >= 8 * P.nmed) return;
  uint p = primes[g % P.nmed];
  int o = int(med_j0[g]) - int(L % p);
  if (o < 0) o += int(p);
  med_j0[g] = uint(o);
}

// Large primes, one class per dispatch: every (prime, class) marks all its hits in this round in
// the class bitmap (atomic OR, since hits of different primes share words), then stores its next
// hit relative to the next round (st = j - L; the round end is where the state continues).
kernel void large_mark(device const uint* lprimes [[buffer(0)]],
                       device uint* st [[buffer(1)]],
                       device atomic_uint* bm [[buffer(2)]],
                       constant Params& P [[buffer(3)]],
                       uint i [[thread_position_in_grid]]) {
  if (i >= P.nlarge) return;
  uint p = lprimes[i];
  uint j = st[i];
  while (j < L) {
    atomic_fetch_or_explicit(&bm[j >> 5], 1u << (j & 31), memory_order_relaxed);
    j += p;
  }
  st[i] = j - L;
}

// First hit at or after block start x (x = b*BLK < 2^25, exact as a float) of the progression
// j0 + m*p: (j0 - x mod p) mod p. x mod p uses a float quotient: its error is < 1 unit, and the
// loops correct it, so this avoids a slow integer division.
inline uint blk_off(uint j0, uint x, uint p) {
  uint q = uint(float(x) / float(p));
  int r = int(x) - int(q * p);
  while (r < 0) r += int(p);
  while (r >= int(p)) r -= int(p);
  int o = int(j0) - r;
  if (o < 0) o += int(p);
  return uint(o);
}

// One threadgroup per (class, block): start from the block's large-prime marks (clearing them
// for the next round), cross off small primes (balanced task list) and medium primes (one prime
// per thread at a time) in threadgroup memory, and emit fin = ~marks (1 = prime).
kernel void block_sieve(device const uint* primes [[buffer(0)]],
                        device const uint* med_j0 [[buffer(1)]],
                        device const uint4* tasks [[buffer(2)]],      // (prime index, phase, stride, 0)
                        device uint* bm [[buffer(3)]],
                        device uint* fin [[buffer(4)]],
                        constant Params& P [[buffer(5)]],
                        uint tgid [[threadgroup_position_in_grid]],
                        uint lid [[thread_index_in_threadgroup]],
                        uint tgs [[threads_per_threadgroup]]) {
  threadgroup atomic_uint sh[BLKW];
  uint k = tgid / NBLK, b = tgid % NBLK;
  uint wb = k * LW + b * BLKW;           // first word of this block in bm / fin
  uint x = b * BLK;                      // first class index of this block
  device const uint* j0k = med_j0 + k * P.nmed;
  for (uint w = lid; w < BLKW; w += tgs) {
    atomic_store_explicit(&sh[w], bm[wb + w], memory_order_relaxed);
    bm[wb + w] = 0;
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint t = lid; t < P.ntasks; t += tgs) {
    uint4 tk = tasks[t];
    uint p = primes[tk.x];
    uint o = blk_off(j0k[tk.x], x, p) + tk.y * p;
    uint step = p * tk.z;
    for (; o < BLK; o += step)
      atomic_fetch_or_explicit(&sh[o >> 5], 1u << (o & 31), memory_order_relaxed);
  }
  for (uint i = P.nsmall + lid; i < P.nmed; i += tgs) {
    uint p = primes[i];
    for (uint o = blk_off(j0k[i], x, p); o < BLK; o += p)
      atomic_fetch_or_explicit(&sh[o >> 5], 1u << (o & 31), memory_order_relaxed);
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint w = lid; w < BLKW; w += tgs)
    fin[wb + w] = ~atomic_load_explicit(&sh[w], memory_order_relaxed);
}

// Sums over the primes of one thread via popcounts. For class k with word x (bit jj set <=> prime
// at u = 30*jj + r_k): cnt += |x|, su += 30*S1 + r*|x|, su2 += 900*S2 + 60*r*S1 + r^2*|x|, where
// S1 = sum of jj and S2 = sum of jj^2 over the set bits. Writing jj = sum_b 2^b*beta_b:
//   S1 = sum_b 2^b * |x & M_b|,  S2 = sum_b 4^b * |x & M_b| + 2 * sum_{b<b'} 2^(b+b') * |x & M_b & M_b'|
// where M_b = positions whose bit b is set (0xAAAAAAAA, 0xCCCCCCCC, 0xF0F0F0F0, 0xFF00FF00, 0xFFFF0000).
// Bounds: su < 2^17, su2 < 2^27 per thread.
inline void popsums(thread const uint* w, thread uint& cnt, thread uint& su, thread uint& su2) {
  cnt = 0; su = 0; su2 = 0;
  for (uint k = 0; k < 8; k++) {
    uint x = w[k];
    uint c = popcount(x);
    uint p0 = popcount(x & 0xAAAAAAAAu), p1 = popcount(x & 0xCCCCCCCCu), p2 = popcount(x & 0xF0F0F0F0u),
         p3 = popcount(x & 0xFF00FF00u), p4 = popcount(x & 0xFFFF0000u);
    uint s1 = p0 + 2 * p1 + 4 * p2 + 8 * p3 + 16 * p4;
    uint s2 = p0 + 4 * p1 + 16 * p2 + 64 * p3 + 256 * p4
            + 2 * (2 * popcount(x & 0x88888888u) + 4 * popcount(x & 0xA0A0A0A0u) + 8 * popcount(x & 0xAA00AA00u)
                 + 16 * popcount(x & 0xAAAA0000u) + 8 * popcount(x & 0xC0C0C0C0u) + 16 * popcount(x & 0xCC00CC00u)
                 + 32 * popcount(x & 0xCCCC0000u) + 32 * popcount(x & 0xF000F000u) + 64 * popcount(x & 0xF0F00000u)
                 + 128 * popcount(x & 0xFF000000u));
    uint r = RK[k];
    cnt += c;
    su += 30 * s1 + r * c;
    su2 += 900 * s2 + 60 * r * s1 + r * r * c;
  }
}

// Slow path for hit candidates (scanD): cnt/su/su2 over the thread's primes in [lo, hi) up to and
// including position (jlim, klim) in numeric order.
inline void loopsums(thread const uint* w, ulong base, ulong lo, ulong hi, uint jlim, uint klim,
                     thread uint& cnt, thread uint& su, thread uint& su2) {
  cnt = 0; su = 0; su2 = 0;
  for (uint jj = 0; jj <= jlim; jj++) {
    for (uint k = 0; k < 8; k++) {
      if (jj == jlim && k > klim) break;
      if (((w[k] >> jj) & 1u) == 0) continue;
      uint u = 30 * jj + RK[k];
      ulong n = base + u;
      if (n < lo || n >= hi) continue;
      cnt++; su += u; su2 += u * u;
    }
  }
}

// Load thread t's word from each class array. Threads straddling the chunk edge [lo, hi) clear the
// bits of out-of-range numbers, so every later sum or walk sees exactly the chunk's primes.
inline void load_words(device const uint* fin, uint t, ulong base, constant Params& P, thread uint* w) {
  for (uint k = 0; k < 8; k++) w[k] = fin[k * LW + t];
  if (base < P.lo || base + 960 > P.hi) {
    for (uint k = 0; k < 8; k++)
      for (uint jj = 0; jj < 32; jj++) {
        ulong n = base + 30 * jj + RK[k];
        if (n < P.lo || n >= P.hi) w[k] &= ~(1u << jj);
      }
  }
}

// Per-thread exact components (see header): contribution = Btg^2*A + 2*Btg*B + C.
inline void abc(thread const uint* w, uint lid, thread uint& A, thread ulong& B, thread ulong& C) {
  uint cnt, su, su2;
  popsums(w, cnt, su, su2);
  ulong v = 960ul * lid;
  A = cnt;
  B = v * cnt + su;
  C = v * v * cnt + 2 * v * su + su2;
}

// Per-threadgroup total of p^2 mod 10^18: tree-reduce A, B, C exactly, then one thread applies Btg.
kernel void scanA(device const uint* fin [[buffer(0)]],
                  device ulong* tgsum [[buffer(2)]],
                  constant Params& P [[buffer(3)]],
                  uint t [[thread_position_in_grid]],
                  uint lid [[thread_index_in_threadgroup]],
                  uint tgs [[threads_per_threadgroup]],
                  uint tgid [[threadgroup_position_in_grid]]) {
  threadgroup uint shA[1024];
  threadgroup ulong shB[1024], shC[1024];
  ulong base = P.B0 + 960ul * t;
  uint w[8];
  load_words(fin, t, base, P, w);
  uint A; ulong B, C;
  abc(w, lid, A, B, C);
  shA[lid] = A; shB[lid] = B; shC[lid] = C;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint s = tgs / 2; s > 0; s >>= 1) {            // tgs is a power of two
    if (lid < s) { shA[lid] += shA[lid + s]; shB[lid] += shB[lid + s]; shC[lid] += shC[lid + s]; }
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }
  if (lid == 0) {
    ulong bt = (P.B0 + 960ul * (t - lid)) % MOD;
    tgsum[tgid] = addmod(addmod(mulmod(mulmod(bt, bt), shA[0]), mulmod((2 * bt) % MOD, shB[0])), shC[0]);
  }
}

// Single threadgroup: exclusive prefix of the NT threadgroup totals (each thread first sums a
// contiguous run, then a Hillis-Steele scan over threads), offset by the running S; then advance
// the running S by the round total and reset the candidate counter for scanC.
kernel void scanB(device const ulong* tgsum [[buffer(0)]],
                  device ulong* tgoff [[buffer(1)]],
                  device ulong* Scur [[buffer(2)]],
                  constant uint& NT [[buffer(3)]],
                  device atomic_uint* ccnt [[buffer(4)]],
                  uint lid [[thread_index_in_threadgroup]],
                  uint tgs [[threads_per_threadgroup]]) {
  threadgroup ulong sh[1024];
  uint per = (NT + tgs - 1) / tgs;
  uint s0 = lid * per, s1 = min(s0 + per, NT);
  ulong loc = 0;
  for (uint i = s0; i < s1; i++) loc = addmod(loc, tgsum[i]);
  sh[lid] = loc;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint d = 1; d < tgs; d <<= 1) {
    ulong v = (lid >= d) ? sh[lid - d] : 0;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sh[lid] = addmod(sh[lid], v);
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }
  ulong S0 = Scur[0];
  ulong run = addmod(S0, lid > 0 ? sh[lid - 1] : 0);
  for (uint i = s0; i < s1; i++) { tgoff[i] = run; run = addmod(run, tgsum[i]); }
  threadgroup_barrier(mem_flags::mem_device);           // everyone has read S0 before it changes
  if (lid == tgs - 1) Scur[0] = addmod(S0, sh[tgs - 1]);
  if (lid == 0) atomic_store_explicit(ccnt, 0u, memory_order_relaxed);
}

// Per-prime prefix test. Exclusive prefix of (A, B, C) inside the threadgroup gives the running S
// before this thread mod 2^32 (exact in its low 18 bits). Then walk the thread's primes in numeric
// order (jj outer, class inner = increasing u), branch-free except for the rare queue push.
// Candidates store (t | pos << 32, Ae, Be, Ce) so scanD can rebuild S exactly.
kernel void scanC(device const uint* fin [[buffer(0)]],
                  device const ulong* tgoff [[buffer(2)]],
                  device atomic_uint* ccnt [[buffer(3)]],
                  device ulong4* cand [[buffer(4)]],
                  constant Params& P [[buffer(5)]],
                  constant uint& maxc [[buffer(6)]],
                  uint t [[thread_position_in_grid]],
                  uint lid [[thread_index_in_threadgroup]],
                  uint tgs [[threads_per_threadgroup]],
                  uint tgid [[threadgroup_position_in_grid]]) {
  threadgroup uint shA[1024];
  threadgroup ulong shB[1024], shC[1024];
  ulong base = P.B0 + 960ul * t;
  uint w[8];
  load_words(fin, t, base, P, w);
  uint A; ulong B, C;
  abc(w, lid, A, B, C);
  shA[lid] = A; shB[lid] = B; shC[lid] = C;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint d = 1; d < tgs; d <<= 1) {
    uint va = 0; ulong vb = 0, vc = 0;
    if (lid >= d) { va = shA[lid - d]; vb = shB[lid - d]; vc = shC[lid - d]; }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    shA[lid] += va; shB[lid] += vb; shC[lid] += vc;
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }
  uint Ae = shA[lid] - A;          // exclusive prefix within the threadgroup
  ulong Be = shB[lid] - B, Ce = shC[lid] - C;
  uint lbt = uint(P.B0 + 960ul * (t - lid));
  uint acc = uint(tgoff[tgid]) + lbt * lbt * Ae + 2 * lbt * uint(Be) + uint(Ce);   // = S_t mod 2^32 (low 18 bits exact)
  uint lb = uint(base);
  uint lb2 = lb * lb, lb1 = 2 * lb;                   // (base + u)^2 mod 2^32 = lb2 + lb1*u + u^2
  uint mask = P.mask;
  for (uint jj = 0; jj < 32; jj++) {
    uint u0 = 30 * jj;
    #pragma unroll
    for (uint k = 0; k < 8; k++) {
      uint u = u0 + RK[k];
      uint bit = (w[k] >> jj) & 1u;
      acc += bit * (lb2 + lb1 * u + u * u);
      if (bit != 0 && (acc & mask) == 0) {
        uint idx = atomic_fetch_add_explicit(ccnt, 1u, memory_order_relaxed);
        if (idx < maxc) cand[idx] = ulong4(ulong(t) | (ulong(jj * 8 + k) << 32), ulong(Ae), Be, Ce);
      }
    }
  }
}

// Exact test of queued candidates: rebuild S at the start of the thread (mod 10^18), add the
// thread's primes up to and including the candidate, count trailing zeros. If scanC produced
// more candidates than the queue holds, flag it (thread 0) so the host fails loudly instead of
// silently missing hits.
kernel void scanD(device const uint* fin [[buffer(0)]],
                  device atomic_uint* ccnt [[buffer(1)]],
                  device const ulong4* cand [[buffer(2)]],
                  device atomic_uint* hitcnt [[buffer(3)]],
                  device ulong2* hits [[buffer(4)]],
                  constant Params& P [[buffer(5)]],
                  constant uint& maxh [[buffer(6)]],
                  device const ulong* tgoff [[buffer(7)]],
                  constant uint& tgs [[buffer(8)]],
                  device atomic_uint* covf [[buffer(9)]],
                  constant uint& maxc [[buffer(10)]],
                  uint i [[thread_position_in_grid]]) {
  uint nc = atomic_load_explicit(ccnt, memory_order_relaxed);
  if (i == 0 && nc > maxc) atomic_store_explicit(covf, 1u, memory_order_relaxed);
  if (i >= nc) return;
  ulong4 c = cand[i];
  uint t = uint(c.x & 0xFFFFFFFFul), pos = uint(c.x >> 32);
  uint jj = pos >> 3, k = pos & 7;
  ulong bt = (P.B0 + 960ul * (t - t % tgs)) % MOD;
  ulong St = addmod(tgoff[t / tgs], addmod(addmod(mulmod(mulmod(bt, bt), c.y), mulmod((2 * bt) % MOD, c.z)), c.w % MOD));
  ulong base = P.B0 + 960ul * t;
  uint w[8];
  for (uint q = 0; q < 8; q++) w[q] = fin[q * LW + t];
  uint cnt, su, su2;
  loopsums(w, base, P.lo, P.hi, jj, k, cnt, su, su2);
  ulong bm = base % MOD;
  ulong R = addmod(St, addmod(addmod(mulmod(mulmod(bm, bm), cnt), mulmod((2 * bm) % MOD, su)), su2));
  uint v = tzdec(R);
  if (v >= P.rmin) {
    uint idx = atomic_fetch_add_explicit(hitcnt, 1u, memory_order_relaxed);
    if (idx < maxh) hits[idx] = ulong2(base + 30 * jj + RK[k], ulong(v));
  }
}
