// strob.metal - GPU part of the strobogrammatic-square search (see strobgpu.m).
//
// The host prepends "#define LL <levels>" before compiling, and embeds this file in
// the strobgpu binary at build time (make generates strob_metal.h with xxd), so the
// binary and the kernel always match.  Rebuild with make after editing this file.
//
// Must be compiled WITHOUT fast math: the float-float arithmetic relies on
// exact IEEE rounding and on the compiler not reassociating.  The host sets
// MTLMathModeSafe and precise math functions.
//
// Two kernels per batch of tasks:
//   expand   - one thread per task: walks digits j0..jL-1 of n (LL levels) and
//              writes one compact Leaf record per surviving node at depth jL;
//   leafscan - one thread per leaf: enumerates n == r (mod 10^jL) in the leaf's
//              top-digit window and tests four more digit pairs.
//
// Splitting the work this way keeps the 32 threads of a SIMD group doing the same
// kind of work.  A single kernel that walked its subtree and scanned its leaves
// ran about 3x slower, because whenever one thread was in a (long) leaf loop the
// others had to wait.
//
// NOTATION (shared with strobsq2.c and strobgpu.m)
//   D        number of decimal digits of n^2.
//   j0       depth at which the CPU hands a subtree to the GPU (a "task").
//   LL       levels searched on the GPU per task; jL = j0 + LL is the leaf depth.
//   r        n mod 10^j at depth j.  The low j digits of n^2 equal those of r^2 and
//            are all rotatable.
//   H        floor(r^2 / 10^j).  For the child r' = r + c*10^j,
//            floor(r'^2/10^j) = H + 2rc + c^2*10^j, whose last digit is digit j of n^2.
//   T0, P    the top digits of n^2 forced by rotation: T0 (j0 digits) is fixed by the
//            CPU; P holds the next jL-j0 digits.
//   q, Q     candidates in a task are n = r0 + Q*10^j0 with Q = q0 + q, 0 <= q <= K0.
//   v(q)     (n^2 - T0*10^(D-j0)) / 10^(D-j0) = e + A*q + C*q^2.  Its digits after the
//            point are the digits of n^2 just below the top j0; 0 <= v < 1 inside
//            the task's window.
#include <metal_stdlib>
using namespace metal;

// Layout must match the host's Task struct in strobgpu.m exactly (72 bytes).
struct Task {             // one subtree rooted at depth j0 (n == r0 mod 10^j0)
    ulong r0;             // n mod 10^j0
    ulong H0;             // floor(r0^2 / 10^j0)
    ulong q0mod;          // q0 mod 10^12, where candidates are n = r0 + (q0 + q)*10^j0
    ulong K0;             // q ranges over [0, K0]
    float eh, el;         // e = (n_q0^2 - T0*10^(D-j0)) / 10^(D-j0)    (float-float)
    float ah, al;         // A = 2*n_q0*10^j0 / 10^(D-j0)
    float ch, cl;         // C = 10^(2*j0) / 10^(D-j0)
    float a2h, a2l;       // A^2;  delta(q)/10^(D-j0) = e + A*q + C*q^2
    uint r0mod1e4;        // r0 mod 10^4
    uint H0mod10;         // H0 mod 10
};

// Per-batch constants.  Layout must match the host's Params struct (208 bytes).
struct Params {
    uint D, j0, L, ntasks, maxhits, maxleaves, pad1, pad2;
    float inv10Lh, inv10Ll;   // 10^-L
    float s4h, s4l;           // 10^(L+4)
    ulong p10[20];            // p10[i] = 10^i
};

// A surviving node at depth jL, written by expand and read by leafscan (16 bytes):
//   task   index of its Task in the batch
//   sL     Q mod 10^LL (the digits j0..jL-1 of n)
//   PL     the LL top digits of n^2 below T0 (as an integer < 10^LL)
//   a4hl4  (n mod 10^4) | (H mod 10^4) << 16, with H = floor(r^2 / 10^jL)
struct Leaf { uint task, sL, PL, a4hl4; };   // a4hl4 = (n mod 10^4) | (H mod 10^4) << 16
// A candidate that passed every GPU test: n = r0 + (q0 + q)*10^j0 of task `task`.
// The host checks it exactly (16 bytes, layout shared with strobgpu.m).
struct Hit { uint task; uint pad; ulong q; };

// ROT[d] = digit d turned upside down, or -1 when d has no upside-down form.
constant int ROT[10] = {0, 1, -1, -1, -1, -1, 9, -1, 8, 6};
constant uint P10U[10] = {1u, 10u, 100u, 1000u, 10000u, 100000u, 1000000u, 10000000u, 100000000u, 1000000000u};
#define MLOC P10U[LL]       // 10^LL, a compile-time constant
#define VALID_MASK 0x343u   // digits 0,1,6,8,9

// div10, div1e4 - exact x / 10 and x / 10^4 for every 64-bit x, by multiply-high
// (Apple GPUs have no hardware 64-bit divide; the generic routine is very slow).
// Inputs: any ulong x.  Output: floor(x / 10) or floor(x / 10^4).  No failure modes;
// the constants were checked against true division on 2e8 random and edge values.
static inline ulong div10(ulong x) { return mulhi(x, 0xCCCCCCCCCCCCCCCDUL) >> 3; }
static inline ulong div1e4(ulong x) { return mulhi(x >> 4, 0x346DC5D63886594BUL) >> 7; }

// ---- float-float ----
//
// Apple GPUs have no double precision.  A float-float value is an unevaluated sum
// hi + lo of two floats with |lo| <= ulp(hi)/2, giving about 48 significant bits
// (relative error ~ 2^-48 ~ 3.6e-15).  The algorithms are the classic error-free
// transformations (Dekker / Knuth / Shewchuk); they are only correct when the
// compiler keeps IEEE rounding and evaluation order (no fast math).
struct ff { float hi, lo; };

// quick_two_sum - exact a + b as a normalized float-float.
// Inputs: floats a, b with |a| >= |b| (or a == 0).  Output: {s, err}, s = fl(a + b),
// s + err == a + b exactly.  Failure: wrong (not exact) if |a| < |b|.
static inline ff quick_two_sum(float a, float b) { float s = a + b; return ff{s, b - (s - a)}; }

// two_sum - exact a + b for any floats a, b.  Output: {s, err} with s + err == a + b.
static inline ff two_sum(float a, float b) {
    float s = a + b, bb = s - a;
    return ff{s, (a - (s - bb)) + (b - bb)};
}

// ff_add - x + y in float-float.  Relative error ~ 2^-47 (except near cancellation,
// where the absolute error stays ~ 2^-47 * max(|x|, |y|)).  Inputs: normalized x, y.
static inline ff ff_add(ff x, ff y) {
    ff s = two_sum(x.hi, y.hi);
    return quick_two_sum(s.hi, s.lo + x.lo + y.lo);
}

// ff_neg - exact negation.
static inline ff ff_neg(ff x) { return ff{-x.hi, -x.lo}; }

// ff_mul - x * y in float-float, using fma for the exact low part of hi*hi.
// Relative error ~ 2^-46.  Failure: results beyond the float range (~1e-38 .. 3e38)
// overflow or underflow, and the lo part of values below ~1e-31 underflows, leaving
// only float precision.  The smallest value used is C = 10^(3*j0 - D) (~1e-32 at the
// largest allowed D), whose precision barely matters: C*q^2 is a tiny correction.
static inline ff ff_mul(ff x, ff y) {
    float p = x.hi * y.hi, e = fma(x.hi, y.hi, -p);
    return quick_two_sum(p, e + x.hi * y.lo + x.lo * y.hi);
}

// ff_div - x / y in float-float: a float quotient plus one correction step.
// Relative error ~ 2^-46.  Failure: y == 0 gives inf/NaN.
static inline ff ff_div(ff x, ff y) {
    float q1 = x.hi / y.hi;
    ff r = ff_add(x, ff_neg(ff_mul(ff{q1, 0}, y)));
    float q2 = r.hi / y.hi;
    return quick_two_sum(q1, q2);
}

// ff_sqrt - square root of a float-float: float sqrt plus one Newton correction.
// Relative error ~ 2^-46.  Failure: x < 0 gives NaN; x == 0 divides by zero.
static inline ff ff_sqrt(ff x) {
    float s = sqrt(x.hi);
    float p = s * s, pe = fma(s, s, -p);
    ff r = ff_add(x, ff{-p, -pe});
    return quick_two_sum(s, r.hi / (2.0f * s));
}

// ff_from_ulong - convert an integer to float-float.  Exact for v < 2^48 (all values
// converted here: q <= K0 < 7e13 < 2^47, P < 10^5).  Larger v lose low bits.
static inline ff ff_from_ulong(ulong v) { // exact for v < 2^48
    float hi = (float)v;
    long rem = (long)v - (long)hi;
    return quick_two_sum(hi, (float)rem);
}

// ff_floor - floor of a float-float as a long.  Inputs: normalized x, |x| < 2^62.
// Output: floor(hi + lo).  Failure: NaN or |x| >= 2^62 give an undefined result,
// which leafscan clamps to [0, K0].
static inline long ff_floor(ff x) { // floor of a float-float, |x| < 2^62
    float fh = floor(x.hi);
    long r = (long)fh;
    if (fh == x.hi) r += (long)floor(x.lo);
    return r;
}

// solve_q - the q >= 0 at which v(q) = e + A*q + C*q^2 reaches a level y.
// Inputs:  u = y - e, A > 0, A2 = A^2, C4 = 4C (C > 0), all float-float.
// Output:  q = 2u / (A + sqrt(A^2 + 4Cu)), the root of C q^2 + A q = u.  This form has
//          no cancellation (the textbook (-A + sqrt(...)) / 2C loses all precision
//          when C is tiny, which it is).  Relative error ~ 1e-14; callers add +-2.
// Failure: A^2 + 4Cu < 0 gives NaN (impossible for u > -A^2/(4C), i.e. any level in
//          or near the task's window).
static inline ff solve_q(ff u, ff A, ff A2, ff C4) {
    ff disc = ff_add(A2, ff_mul(C4, u));
    ff den = ff_add(A, ff_sqrt(disc));
    return ff_div(ff{2.0f * u.hi, 2.0f * u.lo}, den);
}

// rotd - digit d turned upside down, for d in {0,1,6,8,9} (other digits come back
// unchanged; callers check VALID_MASK first).
static inline uint rotd(uint d) { return d == 6 ? 9u : (d == 9 ? 6u : d); }

// ---------------------------------------------------------------- expand

// r = n mod 10^j, H = floor(r^2/10^j), hm = H mod 10, a4 = r mod 10^4,
// P = top digits of n^2 after T0, s = Q mod 10^lvl
struct Node { ulong r, H; uint hm, a4, P, s; };

// DFS<K, WRITE>::run - depth-first walk of the K remaining levels below node nd,
// unrolled at compile time (template recursion) so that all state stays in registers.
//
// Inputs:  nd    the current node (see Node)
//          j     its depth (number of low digits of n fixed), j0 <= j < jL
//          lvl   j - j0, the GPU level (0 .. LL-1)
//          r0d   n mod 10 (fixed for the whole task)
//          Pm    batch constants (p10[] is used)
//          cnt   WRITE = false: incremented once per leaf (counting pass);
//                WRITE = true:  index of the next leaf slot in out[] (incremented)
//          out   the batch's leaf buffer;  tid  this task's index
// Output:  in the writing pass, one Leaf per surviving node at depth jL.
// Method:  digit j of n^2 for the child n == r + c*10^j is (H + 2*r*c) mod 10, which
//          needs only H mod 10 and r mod 10 (j >= 1).  Children whose digit is not
//          rotatable are skipped; for the others the exact 64-bit H, r are updated.
//          Every node has 4 or 6 children (r0d is 1,3,4,6,7 or 9, so 2*r0d*c runs
//          twice through the 5 residues of one parity), so a task has <= 6^LL leaves.
// Failure: X = H + 2rc + c^2*10^j < 100*10^j must fit in 64 bits: needs j <= 17
//          (the host enforces jL <= 16).
template <int K, bool WRITE> struct DFS {
    static inline void run(Node nd, uint j, uint lvl, uint r0d, constant Params &Pm,
                           thread uint &cnt, device Leaf *out, uint tid) {
        const ulong Mj = Pm.p10[j];
        for (uint c = 0; c < 10; c++) {
            // digit j of n^2 for n == r + c*10^j:  (H + 2rc) mod 10   (j >= 1)
            int tt = ROT[(nd.hm + 2u * r0d * c) % 10u];
            if (tt < 0) continue;
            ulong X = nd.H + 2 * nd.r * (ulong)c + (ulong)(c * c) * Mj;
            Node ch;
            ch.H = div10(X);
            ch.hm = (uint)(ch.H - 10 * div10(ch.H));
            ch.r = nd.r + (ulong)c * Mj;
            ch.a4 = j < 4 ? (nd.a4 + c * (uint)Mj) % 10000u : nd.a4;
            ch.P = nd.P * 10u + (uint)tt;
            ch.s = nd.s + c * P10U[lvl];
            DFS<K - 1, WRITE>::run(ch, j + 1, lvl + 1, r0d, Pm, cnt, out, tid);
        }
    }
};
// DFS<0, WRITE>::run - a leaf (depth jL): count it, or write its Leaf record.
// Failure: slots at or beyond maxleaves are not written (the host detects the
// overflow from the total count and aborts the run).
template <bool WRITE> struct DFS<0, WRITE> {
    static inline void run(Node nd, uint j, uint lvl, uint r0d, constant Params &Pm,
                           thread uint &cnt, device Leaf *out, uint tid) {
        if (WRITE && cnt < Pm.maxleaves) {
            uint hl4 = (uint)(nd.H - 10000 * div1e4(nd.H));
            out[cnt] = Leaf{tid, nd.s, nd.P, nd.a4 | (hl4 << 16)};
        }
        cnt++;
    }
};

// expand - one thread per task: emit the task's leaves at depth jL.
//
// Inputs:  tasks[0 .. Pm.ntasks-1], Pm (batch constants), *nleaves = 0 at start.
// Outputs: leaves[] gets one record per surviving depth-jL node (each task's leaves
//          are contiguous); *nleaves = total number of leaves in the batch.
// Method:  a counting pass, one atomic add to reserve space, then a writing pass.
//          Walking the small subtree twice avoids an atomic operation per leaf.
// Failure: if the total exceeds Pm.maxleaves the extra leaves are dropped but still
//          counted; the host sees *nleaves > maxleaves and aborts.
kernel void expand(device const Task *tasks [[buffer(0)]],
                   constant Params &Pm [[buffer(1)]],
                   device Leaf *leaves [[buffer(2)]],
                   device atomic_uint *nleaves [[buffer(3)]],
                   uint tid [[thread_position_in_grid]]) {
    if (tid >= Pm.ntasks) return;
    const Task t = tasks[tid];
    Node root{t.r0, t.H0, t.H0mod10, t.r0mod1e4, 0u, 0u};
    const uint r0d = t.r0mod1e4 % 10u;
    uint cnt = 0;
    DFS<LL, false>::run(root, Pm.j0, 0, r0d, Pm, cnt, leaves, tid);
    uint base = atomic_fetch_add_explicit(nleaves, cnt, memory_order_relaxed);
    DFS<LL, true>::run(root, Pm.j0, 0, r0d, Pm, base, leaves, tid);
}

// ---------------------------------------------------------------- leafscan

// leafscan - one thread per leaf: test every candidate of the leaf on four more
// digit pairs and report the survivors.
//
// Inputs:  tasks[], Pm, leaves[0 .. min(*nleaves, maxleaves)-1] from expand.
//          Threads with gid beyond the leaf count exit immediately (the host
//          dispatches an upper bound because the count is only known on the GPU).
// Outputs: hits[] gets (task, q) for every candidate that passes; *nhits counts them.
//
// Method, for the leaf with n == rL (mod 10^jL) and top-digit prefix T0, PL:
//   1. Window.  n^2 has the right top jL digits iff v(q) lies in
//      [PL, PL+1) * 10^-LL.  solve_q gives the q-range, widened by +-2 and clipped
//      to [0, K0].
//   2. Candidates.  Step q so that Q = q0 + q == sL (mod 10^LL), i.e. n == rL
//      (mod 10^jL); each step adds 10^LL to q and 10^jL to n.
//   3. Low digits jL..jL+3 of n^2, exactly with 32-bit integers.  With
//      n = rL + b*10^jL,  floor(n^2 / 10^jL) = H + 2*rL*b + b^2*10^jL, so for jL >= 4
//          digits jL..jL+3 of n^2 = (H + 2*rL*b) mod 10^4
//                                 = (hl4 + 2*aa*(b mod 10^4)) mod 10^4,
//      and b goes up by exactly 1 per candidate, so this value just adds 2*aa
//      (mod 10^4) each step.  All four digits must be rotatable (1 in 16 pass).
//   4. High digits D-1-jL .. D-4-jL of n^2, in float-float:
//          w = (v(q) - PL*10^-LL) * 10^(LL+4)
//      has those four digits as its integer part.  They must equal the rotation tt
//      of the four low digits (1 in 10^4 pass), with a tolerance of 2e-3 for rounding
//      (the float-float error in w is below ~1e-5 for LL <= 5, independent of D).
//   Only about 1 candidate in 160000 is reported; the host checks it exactly.
//
// Failure: needs jL >= 4 (the host refuses smaller D).  Hits beyond Pm.maxhits are
//          counted but not stored; the host detects that and aborts.  NaN or garbage
//          bounds (only possible with corrupted inputs) are clamped to [0, K0], so a
//          thread can never loop more than K0 / 10^LL + 1 times.
kernel void leafscan(device const Task *tasks [[buffer(0)]],
                     constant Params &Pm [[buffer(1)]],
                     device const Leaf *leaves [[buffer(2)]],
                     device const uint *nleaves [[buffer(3)]],
                     device Hit *hits [[buffer(4)]],
                     device atomic_uint *nhits [[buffer(5)]],
                     uint gid [[thread_position_in_grid]]) {
    if (gid >= min(*nleaves, Pm.maxleaves)) return;
    const Leaf lf = leaves[gid];
    const Task t = tasks[lf.task];
    const ff e = ff{t.eh, t.el}, A = ff{t.ah, t.al}, C = ff{t.ch, t.cl}, A2 = ff{t.a2h, t.a2l};
    const ff C4 = ff{4.0f * C.hi, 4.0f * C.lo};
    const ff inv10L = ff{Pm.inv10Lh, Pm.inv10Ll}, S4 = ff{Pm.s4h, Pm.s4l};
    const uint MOD = MLOC * 10000u;          // 10^(LL+4) <= 10^9
    const uint PL = lf.PL, sL = lf.sL;
    const uint aa = lf.a4hl4 & 0xFFFFu, hl4 = lf.a4hl4 >> 16;

    // window for the top jL digits: delta/10^(D-j0) in [PL, PL+1) * 10^-LL
    ff ylo = ff_mul(ff_from_ulong(PL), inv10L);
    ff yhi = ff_mul(ff_from_ulong(PL + 1), inv10L);
    ff ulo = ff_add(ylo, ff_neg(e)), uhi = ff_add(yhi, ff_neg(e));
    long qa = ff_floor(solve_q(ulo, A, A2, C4)) - 2;
    long qb = ff_floor(solve_q(uhi, A, A2, C4)) + 2;
    if (qa < 0) qa = 0;
    if (qb > (long)t.K0) qb = (long)t.K0;
    if (qa > qb) return;

    // first q >= qa with Q = q0 + q == sL (mod 10^LL)
    uint x = (uint)((t.q0mod + (ulong)qa) % (ulong)MOD);
    uint cur = x % MLOC;
    uint delta = (sL + MLOC - cur) % MLOC;
    const ulong qfirst = (ulong)qa + delta;
    if (qfirst > (ulong)qb) return;
    x += delta; if (x >= MOD) x -= MOD;
    const uint b4 = x / MLOC;                      // digits jL..jL+3 of n
    const uint niter = (uint)(((ulong)qb - qfirst) / MLOC) + 1;
    // digits jL..jL+3 of n^2 = (H + 2*r*b) mod 10^4 with b = floor(n / 10^jL); b += 1 per step
    uint low4 = (hl4 + 2u * aa * b4) % 10000u;
    const uint inc = (2u * aa) % 10000u;
    for (uint i = 0; i < niter; i++) {
        uint v = low4;
        low4 += inc; if (low4 >= 10000u) low4 -= 10000u;
        // the four low digits d0 (position jL) .. d3 (position jL+3) must be rotatable
        uint d0 = v % 10u;                 if (!((VALID_MASK >> d0) & 1u)) continue;
        uint v1 = v / 10u, d1 = v1 % 10u;  if (!((VALID_MASK >> d1) & 1u)) continue;
        uint v2 = v1 / 10u, d2 = v2 % 10u; if (!((VALID_MASK >> d2) & 1u)) continue;
        uint d3 = v2 / 10u;                if (!((VALID_MASK >> d3) & 1u)) continue;
        // ... and the four digits mirroring them at the top must be their rotations
        uint tt = rotd(d0) * 1000u + rotd(d1) * 100u + rotd(d2) * 10u + rotd(d3);
        // w = (e + A q + C q^2 - ylo) * 10^(LL+4): its integer part is the 4 digits of n^2
        // just below the top jL; it must equal tt
        ulong q = qfirst + (ulong)i * MLOC;
        ff qf = ff_from_ulong(q);
        ff vq = ff_add(ff_neg(ulo), ff_mul(qf, ff_add(A, ff_mul(C, qf))));
        ff w = ff_add(ff_mul(vq, S4), ff{-(float)tt, 0.0f});
        float dv = w.hi + w.lo;
        if (dv < -2e-3f || dv >= 1.002f) continue;
        uint k = atomic_fetch_add_explicit(nhits, 1u, memory_order_relaxed);
        if (k < Pm.maxhits) { hits[k].task = lf.task; hits[k].pad = 0; hits[k].q = q; }
    }
}
