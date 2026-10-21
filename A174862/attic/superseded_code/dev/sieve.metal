// Metal kernels for A174862: wheel-30 segmented sieve + prefix sums of p^2 (mod 10^18).
// Layout: 8 residue classes r_k (mod 30); class array index j <-> n = B0 + 30*j + r_k.
// A round covers L = 2^LOGL indices per class. Bits are 1 = composite during sieving.
#include <metal_stdlib>
using namespace metal;

#define LOGL 25
#define L (1u << LOGL)
#define LW (L / 32)
#define BLK (1u << 18)          // indices per block (32KB of threadgroup bits)
#define BLKW (BLK / 32)
#define NBLK (L / BLK)          // blocks per class per round

constant ulong MOD = 1000000000000000000ul;
constant ulong E9 = 1000000000ul;
constant uint RK[8] = {1, 7, 11, 13, 17, 19, 23, 29};

struct Params {
  ulong B0, lo, hi;
  uint ntasks, nsmall, nmed, nlarge, mask, rmin, pad0, pad1;
};

inline ulong addmod(ulong a, ulong b) { ulong r = a + b; return r >= MOD ? r - MOD : r; }
// a, b < 10^18
inline ulong mulmod(ulong a, ulong b) {
  ulong a1 = a / E9, a0 = a - a1 * E9;
  ulong b1 = b / E9, b0 = b - b1 * E9;
  ulong mid = (a1 * b0 + a0 * b1) % E9;
  ulong r = mid * E9 + a0 * b0;
  return r >= MOD ? r - MOD : r;
}
inline uint tzdec(ulong r) {
  if (r == 0) return 18;
  uint v = 0;
  while (r % 10 == 0) { r /= 10; v++; }
  return v;
}

// first j0 for each (prime, class) relative to B0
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

// advance medium offsets to the next round: j0 <- (j0 - L) mod p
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

// large primes (one class per dispatch): scatter marks into the class bitmap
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

// offset of first hit at or after x for progression j0 (mod p)
inline uint blk_off(uint j0, uint x, uint p) {
  uint q = uint(float(x) / float(p));
  int r = int(x) - int(q * p);
  while (r < 0) r += int(p);
  while (r >= int(p)) r -= int(p);
  int o = int(j0) - r;
  if (o < 0) o += int(p);
  return uint(o);
}

// one threadgroup per (class, block): small + medium primes in threadgroup memory
kernel void block_sieve(device const uint* primes [[buffer(0)]],
                        device const uint* med_j0 [[buffer(1)]],
                        device const uint4* tasks [[buffer(2)]],
                        device uint* bm [[buffer(3)]],
                        device uint* fin [[buffer(4)]],
                        constant Params& P [[buffer(5)]],
                        uint tgid [[threadgroup_position_in_grid]],
                        uint lid [[thread_index_in_threadgroup]],
                        uint tgs [[threads_per_threadgroup]]) {
  threadgroup atomic_uint sh[BLKW];
  uint k = tgid / NBLK, b = tgid % NBLK;
  uint wb = k * LW + b * BLKW;
  for (uint w = lid; w < BLKW; w += tgs) {
    atomic_store_explicit(&sh[w], bm[wb + w], memory_order_relaxed);
    bm[wb + w] = 0;
  }
  threadgroup_barrier(mem_flags::mem_threadgroup);
  uint x = b * BLK;
  device const uint* j0k = med_j0 + k * P.nmed;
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

// thread t owns index word t of every class: numbers [B0 + 960t, B0 + 960(t+1))
// sums over the primes of one thread via popcounts: for class k with word x (bit jj set <=> prime at
// u = 30*jj + r_k): cnt += |x|, su += 30*S1 + r*|x|, su2 += 900*S2 + 60*r*S1 + r^2*|x|,
// where S1 = sum jj and S2 = sum jj^2 over set bits, computed from popcounts of x & (bit-b masks).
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

// slow path (chunk-edge threads, hit candidates): sums over primes in [lo, hi) up to and including
// position (jlim, klim) in numeric order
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

// thread t owns index word t of every class: numbers [B0 + 960t, B0 + 960(t+1))
kernel void scanA(device const uint* fin [[buffer(0)]],
                  device ulong* Ct [[buffer(1)]],
                  device ulong* tgsum [[buffer(2)]],
                  constant Params& P [[buffer(3)]],
                  uint t [[thread_position_in_grid]],
                  uint lid [[thread_index_in_threadgroup]],
                  uint tgs [[threads_per_threadgroup]],
                  uint tgid [[threadgroup_position_in_grid]]) {
  threadgroup ulong sh[1024];
  ulong base = P.B0 + 960ul * t;
  uint w[8];
  for (uint k = 0; k < 8; k++) w[k] = fin[k * LW + t];
  bool edge = base < P.lo || base + 960 > P.hi;
  uint cnt, su, su2;
  if (edge) loopsums(w, base, P.lo, P.hi, 31, 7, cnt, su, su2);
  else popsums(w, cnt, su, su2);
  ulong bm = base % MOD;
  ulong c = addmod(addmod(mulmod(mulmod(bm, bm), cnt), mulmod((2 * bm) % MOD, su)), su2);
  Ct[t] = c;
  sh[lid] = c;
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint s = tgs / 2; s > 0; s >>= 1) {
    if (lid < s) sh[lid] = addmod(sh[lid], sh[lid + s]);
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }
  if (lid == 0) tgsum[tgid] = sh[0];
}

// single threadgroup: exclusive prefix of threadgroup sums, offset by running S
kernel void scanB(device const ulong* tgsum [[buffer(0)]],
                  device ulong* tgoff [[buffer(1)]],
                  device ulong* Scur [[buffer(2)]],
                  constant uint& NT [[buffer(3)]],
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
  threadgroup_barrier(mem_flags::mem_device);
  if (lid == tgs - 1) Scur[0] = addmod(S0, sh[tgs - 1]);
}

// 8x8 bit-matrix transpose: bit (8r + c) -> bit (8c + r)
inline ulong transpose8(ulong x) {
  ulong t;
  t = (x ^ (x >> 7)) & 0x00AA00AA00AA00AAul;  x = x ^ t ^ (t << 7);
  t = (x ^ (x >> 14)) & 0x0000CCCC0000CCCCul; x = x ^ t ^ (t << 14);
  t = (x ^ (x >> 28)) & 0x00000000F0F0F0F0ul; x = x ^ t ^ (t << 28);
  return x;
}

// per-prime prefix check; 2-adic low-bit filter then full test mod 10^18
kernel void scanC(device const uint* fin [[buffer(0)]],
                  device const ulong* Ct [[buffer(1)]],
                  device const ulong* tgoff [[buffer(2)]],
                  device atomic_uint* hitcnt [[buffer(3)]],
                  device ulong2* hits [[buffer(4)]],
                  constant Params& P [[buffer(5)]],
                  constant uint& maxh [[buffer(6)]],
                  uint t [[thread_position_in_grid]],
                  uint lid [[thread_index_in_threadgroup]],
                  uint tgs [[threads_per_threadgroup]],
                  uint tgid [[threadgroup_position_in_grid]]) {
  threadgroup ulong sh[1024];
  sh[lid] = Ct[t];
  threadgroup_barrier(mem_flags::mem_threadgroup);
  for (uint d = 1; d < tgs; d <<= 1) {
    ulong v = (lid >= d) ? sh[lid - d] : 0;
    threadgroup_barrier(mem_flags::mem_threadgroup);
    sh[lid] = addmod(sh[lid], v);
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }
  ulong St = addmod(tgoff[tgid], lid > 0 ? sh[lid - 1] : 0);
  ulong base = P.B0 + 960ul * t;
  uint w[8];
  for (uint k = 0; k < 8; k++) w[k] = fin[k * LW + t];
  bool edge = base < P.lo || base + 960 > P.hi;
  uint acc = uint(St);
  uint lb = uint(base);
  for (uint g = 0; g < 4; g++) {
    ulong X = 0;
    for (uint k = 0; k < 8; k++) X |= ulong((w[k] >> (8 * g)) & 0xFFu) << (8 * k);
    if (X == 0) continue;
    X = transpose8(X);            // now bit 8*jb + k <=> prime at jj = 8g + jb, class k
    for (uint h = 0; h < 2; h++) {
      uint y = uint(X >> (32 * h));
      while (y) {
        uint b = ctz(y) + 32 * h;
        y &= y - 1;
        uint jj = 8 * g + (b >> 3), k = b & 7;
        uint u = 30 * jj + RK[k];
        if (edge) { ulong n = base + u; if (n < P.lo || n >= P.hi) continue; }
        uint pl = lb + u;
        acc += pl * pl;
        if ((acc & P.mask) == 0) {
          uint cnt, su, su2;
          loopsums(w, base, P.lo, P.hi, jj, k, cnt, su, su2);
          ulong bm = base % MOD;
          ulong R = addmod(St, addmod(addmod(mulmod(mulmod(bm, bm), cnt), mulmod((2 * bm) % MOD, su)), su2));
          uint v = tzdec(R);
          if (v >= P.rmin) {
            uint idx = atomic_fetch_add_explicit(hitcnt, 1u, memory_order_relaxed);
            if (idx < maxh) hits[idx] = ulong2(base + u, ulong(v));
          }
        }
      }
    }
  }
}
