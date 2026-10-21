/*
 * gapsieve_cuda.cu -- the CUDA half of gapsieve, for NVIDIA GPUs (written for
 * the DGX Spark's GB10).  The kernels are gapsieve.metal's, ported: for each
 * unit of consecutive segments and each shape, roffs_kernel works out where
 * each class starts in each pattern group, sieve_kernel ANDs the rotated
 * patterns in two phases and lists the candidates that survive, then a few
 * rounds of pass_kernel test one member each with the base-2 strong test,
 * and tail_kernel tests the members left.  The host (gapsieve_cuda_host.c)
 * proves the rare survivors on the CPU.
 *
 * Every unit goes on one stream, so units run one after another with the
 * next already queued: on Apple GPUs, units running side by side slowed each
 * other badly.  The screening kernels read their candidate count from device
 * memory and loop over it, so a unit needs no round trip to the host.
 *
 * Numbers stay below 2^82 (PSI13 in gapsieve.c), in three 32-bit limbs.
 *
 * One unit, as cu_submit queues it on g_stream:
 *
 *   copy          bq, each segment's base mod each pre-sieve prime, from
 *                 the slot's pinned buffer to the device
 *   then for each shape the unit needs:
 *   roffs_kernel  bq, the shape's residues, q, qinv, crt and the group
 *                 table -> roff: for every segment, class and pattern
 *                 group, the bit R of the group's pattern where the class
 *                 starts
 *   sieve_kernel  roff and the shape's patterns -> list 0: the offset from
 *                 the unit's base of every candidate no pattern strikes,
 *                 and their count, which keeps rising past the lists'
 *                 capacity (cap)
 *   copy          that raw count to stat, before the rounds reuse its
 *                 counter
 *   pass_kernel   split rounds (at most k), each running the base-2 strong
 *                 test on one member (0, 1, ...) of every candidate in one
 *                 list and putting those that pass in the other; the two
 *                 lists swap roles every round
 *   tail_kernel   every member left, if any, for each candidate still
 *                 standing
 *   copies        stat, the survivors' count and the first HLIST survivors
 *                 to the slot's pinned host buffers
 *   and last
 *   event         the slot's event, which cu_wait waits on
 *
 * The stream runs all of it in order, unit after unit, so each kernel finds
 * its input complete.  The host keeps up to CU_MAXSLOT units in flight, one
 * per slot (struct slot), so the next unit is queued while it collects the
 * last one's results.  Results go back through cu_wait (per shape, the
 * sieve's raw count and the survivors' count) and cu_list (the survivors,
 * as offsets from the unit's base); gapsieve_cuda_host.c proves them with
 * gapsieve.c's chain_verify_inc and chain_verify_dec and completes the
 * unit's segments as the CPU workers complete their own.
 *
 * Memory.  Kept for the whole run: the group table, the pre-sieve primes
 * with W^-1 mod q and their CRT coefficients (cu_tables), and per shape the
 * patterns and admissible residues (cu_shape) and the member offsets, in
 * constant memory (c_moffs).  Per slot (cu_slot, cu_grow): see struct slot.
 * Candidates are 64-bit offsets from their unit's base, and counts are 32
 * bits.
 *
 * Numeric limits.  sprp3 needs odd n, 2 < n < 2^94, so that R = 2^96 is
 * above 4n; the numbers searched stay below 2^82.  A shape has at most
 * CU_MAXK members.  A unit's sieve count must stay below 2^32, which
 * nothing checks; gapsieve_cuda_host.c sizes units to expect about 2^23
 * candidates, though never less than one segment.  KBLOCKS must equal
 * gapsieve.c's.
 *
 * Errors.  The C interface returns -1 (cu_list NULL) when a CUDA call fails,
 * through CK, without printing anything or freeing what it allocated; the
 * host decides what to do.  A candidate list that overflows is not an error
 * here: the sieve stores the first cap candidates but counts them all, the
 * rounds read only the first cap, and the host, seeing a raw count above
 * cap, enlarges the lists with cu_grow and submits the unit again.  The
 * rounds' lists can't overflow: each round keeps at most as many candidates
 * as it reads.
 *
 * Build: make CUDA=1 has nvcc compile this file with -O3 $(CUDA_ARCH)
 * (default -arch=native, for the GPU in the building machine, which needs
 * CUDA 11.5 or later) and link it with gapsieve_cuda_host.o.  It was built
 * and validated on the DGX Spark's GB10, compute capability 12.1.
 */
#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gapsieve_cuda.h"

/*
 * KBLOCKS must match gapsieve.c's, which this file does not include: a
 * class of one segment is KBLOCKS candidates, a bitmap of KBLOCKS / 32 =
 * 4096 32-bit words.  A sieve block of TPG threads with WPT words each
 * covers 1024 of them, so each class of each segment takes
 * KBLOCKS / 32 / WPT / TPG = 4 blocks.  HLIST survivors per shape come back
 * with every unit in pinned memory; cu_list copies more, when there are
 * more, separately.
 */
#define KBLOCKS (1u << 17)      /* candidates per class per segment: gapsieve.c */
#define WPT 4                   /* 32-bit words per thread, first sieve phase */
#define TPG 256                 /* threads per sieve block: 1024 words */
#define HLIST 4096              /* survivors copied back with every unit */

/* ---------- arithmetic: gapsieve.metal's, in CUDA ---------- */

/*
 * The base-2 strong test works in three 32-bit limbs, as in gapsieve.metal,
 * where Apple GPUs' 32-bit multiplies made it need about half the
 * instructions of two 64-bit words.  A 32 x 32-bit product plus two 32-bit
 * addends fits a 64-bit integer, so each carry is just the high half of a
 * 64-bit sum.  Montgomery arithmetic uses R = 2^96: for n < 2^94, products
 * of values below 2n stay below 2n, so they are reduced below n only for
 * the final comparisons.
 */

/* a 96-bit number in 32-bit limbs, least significant first:
   l0 + l1 * 2^32 + l2 * 2^64 */
struct u96 { uint32_t l0, l1, l2; };

/*
 * to96 -- the low 96 bits of the 128-bit number (lo, hi), as three limbs.
 *
 * Splits lo into the two low limbs and keeps hi's low 32 bits as the top
 * one.  pass_kernel, tail_kernel and sprp_kernel use it to hand a number to
 * sprp3.
 *
 * Inputs:
 *   lo, hi   the number's low and high 64-bit words; hi below 2^32
 * Outputs:
 *   the number as a u96
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: bits 96 and up are dropped silently.  The numbers
 *   searched are below 2^82.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline u96 to96(uint64_t lo, uint64_t hi)
{
    u96 r;
    r.l0 = (uint32_t)lo;
    r.l1 = (uint32_t)(lo >> 32);
    r.l2 = (uint32_t)hi;
    return r;
}

/*
 * add3 -- base + off + moff, as (lo, hi).
 *
 * A candidate's member: the unit's 128-bit base plus the candidate's offset
 * from it plus the member's offset from the candidate.  Each 64-bit
 * addition carries into the high word when its sum comes out smaller than
 * what was added, which happens exactly when it wrapped.
 *
 * Inputs:
 *   blo, bhi  the unit's base (cu_params base_lo, base_hi)
 *   off       the candidate's offset from the base
 *   moff      the member's offset from the candidate (c_moffs)
 * Outputs:
 *   *lo, *hi  the sum's low and high words
 * Side effects:
 *   None.
 * Failure modes:
 *   None: the sum is exact below 2^128, and the numbers searched are below
 *   2^82.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline void add3(uint64_t blo, uint64_t bhi, uint64_t off,
                                   uint32_t moff, uint64_t *lo, uint64_t *hi)
{
    uint64_t l = blo + off, h = bhi + (l < off);
    uint64_t l2 = l + moff;
    h += l2 < l;
    *lo = l2;
    *hi = h;
}

/*
 * add96 -- a + b mod 2^96.
 *
 * Limb by limb: each limb's sum is formed in 64 bits, and bit 32 of it is
 * the carry into the next limb.  A carry out of the top limb is lost.
 *
 * Inputs:
 *   a, b   96-bit numbers.  sprp3 keeps every sum below 2^96: it adds
 *          values below 2n, and n < 2^94.
 * Outputs:
 *   a + b, exact when below 2^96
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: a sum of 2^96 or more wraps silently.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline u96 add96(u96 a, u96 b)
{
    u96 r;
    uint64_t c = (uint64_t)a.l0 + b.l0;
    r.l0 = (uint32_t)c;
    c = (uint64_t)a.l1 + b.l1 + (c >> 32);
    r.l1 = (uint32_t)c;
    r.l2 = a.l2 + b.l2 + (uint32_t)(c >> 32);
    return r;
}

/*
 * sub96 -- a - b mod 2^96.
 *
 * Limb by limb in 64-bit arithmetic: a limb difference that goes below zero
 * wraps to a value with bit 63 set, and that bit is the borrow from the next
 * limb.  (A difference that doesn't go below zero is under 2^32, so bit 63
 * is clear.)
 *
 * Inputs:
 *   a, b   96-bit numbers; a >= b wherever sprp3 uses it
 * Outputs:
 *   a - b, exact when a >= b
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: with a < b the result wraps mod 2^96.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline u96 sub96(u96 a, u96 b)
{
    u96 r;
    uint64_t c = (uint64_t)a.l0 - b.l0;
    r.l0 = (uint32_t)c;
    c = (uint64_t)a.l1 - b.l1 - (c >> 63);
    r.l1 = (uint32_t)c;
    r.l2 = a.l2 - b.l2 - (uint32_t)(c >> 63);
    return r;
}

/*
 * ge96 -- whether a >= b.
 *
 * Compares from the top limb down; the first limb that differs decides.
 *
 * Inputs:
 *   a, b   96-bit numbers
 * Outputs:
 *   true if a >= b
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline bool ge96(u96 a, u96 b)
{
    if (a.l2 != b.l2)
        return a.l2 > b.l2;
    if (a.l1 != b.l1)
        return a.l1 > b.l1;
    return a.l0 >= b.l0;
}

/*
 * eq96 -- whether a == b.
 *
 * Inputs:
 *   a, b   96-bit numbers
 * Outputs:
 *   true if every limb matches
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline bool eq96(u96 a, u96 b)
{
    return a.l0 == b.l0 && a.l1 == b.l1 && a.l2 == b.l2;
}

/*
 * mmul3 -- a*b/2^96 mod n, less than 2n, for a, b < 2n (CIOS, three limbs).
 *
 * Montgomery multiplication, coarsely integrated operand scanning: for each
 * 32-bit limb b[i] of b, the accumulator t gains a * b[i], then the multiple
 * m * n of n that makes it divisible by 2^32 (m = t0 * ninv mod 2^32), and
 * drops its low limb.  After three steps t = (a*b + M*n) / 2^96 for some
 * M < 2^96, so t = a*b/2^96 mod n, and t < a*b/2^96 + n < 2n because
 * a*b < 4n^2 <= n * 2^96 when n < 2^94.  The result is not reduced below n;
 * sprp3 does that only where it compares.
 *
 * Inputs:
 *   a, b    factors below 2n
 *   n       odd modulus below 2^94
 *   ninv    -n^-1 mod 2^32
 * Outputs:
 *   a*b/2^96 mod n, below 2n
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: inputs outside these bounds give wrong results silently.
 * Thread safety:
 *   Pure: depends only on its arguments.
 */
__device__ static inline u96 mmul3(u96 a, u96 b, u96 n, uint32_t ninv)
{
    /*
     * t is t0..t3, least significant first, and t4 catches a carry out of
     * t3.  Under the bounds above, t is below 2^96 between steps and below
     * 2^128 within one, so t3 is 0 after every step and t4 always is: they
     * are CIOS's usual spare words.
     */
    uint32_t t0 = 0, t1 = 0, t2 = 0, t3 = 0;
    uint32_t bl[3] = { b.l0, b.l1, b.l2 };
#pragma unroll
    for (int i = 0; i < 3; i++) {
        /*
         * Each 64-bit sum below is at most (2^32 - 1)^2 + 2 (2^32 - 1) =
         * 2^64 - 1, so none overflows, and x >> 32 is the carry.
         */
        uint32_t bi = bl[i];
        uint64_t x = (uint64_t)a.l0 * bi + t0;          /* t += a*b[i] */
        t0 = (uint32_t)x;
        x = (uint64_t)a.l1 * bi + t1 + (x >> 32);
        t1 = (uint32_t)x;
        x = (uint64_t)a.l2 * bi + t2 + (x >> 32);
        t2 = (uint32_t)x;
        x = (uint64_t)t3 + (x >> 32);
        t3 = (uint32_t)x;
        uint32_t t4 = (uint32_t)(x >> 32);
        /*
         * m * n.l0 = -t0 mod 2^32, so the low limb of t + m*n is 0: only the
         * first sum's carry is kept.  Each later limb is stored one place
         * down, which divides by 2^32.
         */
        uint32_t m = t0 * ninv;                         /* t = (t + m*n) / 2^32 */
        x = (uint64_t)m * n.l0 + t0;
        x = (uint64_t)m * n.l1 + t1 + (x >> 32);
        t0 = (uint32_t)x;
        x = (uint64_t)m * n.l2 + t2 + (x >> 32);
        t1 = (uint32_t)x;
        x = (uint64_t)t3 + (x >> 32);
        t2 = (uint32_t)x;
        t3 = t4 + (uint32_t)(x >> 32);
    }
    /* the result is below 2n < 2^95, so it fits in t0..t2 */
    u96 r;                                              /* t3 is 0 here */
    r.l0 = t0;
    r.l1 = t1;
    r.l2 = t2;
    return r;
}

/*
 * sprp3 -- base-2 strong probable-prime test for odd n, 2 < n < 2^94.
 *
 * Writes n - 1 = d * 2^s with d odd and passes n when 2^d = 1 or
 * 2^(d * 2^j) = -1 mod n for some j < s.  Everything is in Montgomery form
 * with R = 2^96.  Multiplying by the base 2 is a doubling, so there is no
 * R^2 constant (as in gapsieve.c's sprp2w), and 1, which is 2^96 mod n,
 * comes from doubling too, so nothing divides.  This is gapsieve.metal's
 * sprp3 with CUDA's intrinsics (__clz, __ffs, __clzll) in place of Metal's.
 * pass_kernel, tail_kernel and sprp_kernel call it, one number per thread.
 *
 * Inputs:
 *   n   the number to test: odd, above 2 and below 2^94 (the members
 *       searched are below 2^82)
 * Outputs:
 *   false if n is composite, which is then proved; true if n is a base-2
 *   strong probable prime, which is likely but not proved prime
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: for even n, n <= 2 or n >= 2^94 the answer means
 *   nothing.
 * Thread safety:
 *   Pure: depends only on its argument.
 */
__device__ static bool sprp3(u96 n)
{
    /*
     * Newton's iteration for n^-1 mod 2^32: odd n is its own inverse mod 8,
     * and each step doubles the number of correct low bits (3, 6, 12, 24,
     * 48).  mmul3 wants the negated inverse.
     */
    uint32_t inv = n.l0;                                /* n^-1 mod 2^32 */
    for (int i = 0; i < 4; i++)
        inv *= 2 - n.l0 * inv;
    uint32_t ninv = 0 - inv;
    /* the index of n's top bit (__clz counts a limb's leading zeros) */
    int top = n.l2 ? 95 - __clz(n.l2) : n.l1 ? 63 - __clz(n.l1) : 31 - __clz(n.l0);
    /*
     * 2^96 mod n, the Montgomery form of 1: start from 2^top, which is below
     * n (odd n above 2 is no power of two), and double it up to 2^96,
     * subtracting n whenever it reaches n.  Each value is below n, so each
     * double is below 2n.  (gapsieve.metal does this because Apple GPUs lack
     * the 64-bit floating point of the CPU's mont_one2.)
     */
    u96 one = { 0, 0, 0 };                              /* 2^96 mod n, by doubling */
    if (top >= 64)
        one.l2 = 1u << (top - 64);
    else if (top >= 32)
        one.l1 = 1u << (top - 32);
    else
        one.l0 = 1u << top;
    for (int i = top; i < 96; i++) {
        one = add96(one, one);
        if (ge96(one, n))
            one = sub96(one, n);
    }
    /* n - 2^96 mod n is (n - 1) * 2^96 mod n */
    u96 nm1 = sub96(n, one);                            /* Montgomery form of -1 */
    u96 n2 = add96(n, n);

    /*
     * n is odd, so clearing bit 0 gives n - 1, and s >= 1.  __ffs gives the
     * 1-based index of a limb's lowest set bit, so s is that less one, plus
     * 32 for each zero limb below it.  d is then shifted down by s within a
     * 128-bit (dlo, dhi) pair; the s ? test only guards against a shift by
     * 64, which C and C++ leave undefined.
     */
    u96 d = n;                                          /* n - 1 = d * 2^s */
    d.l0 &= ~1u;
    int s = d.l0 ? __ffs(d.l0) - 1 : d.l1 ? 31 + __ffs(d.l1) : 63 + __ffs(d.l2);
    uint64_t dlo = (uint64_t)d.l1 << 32 | d.l0, dhi = d.l2;
    dlo = s >= 64 ? dhi >> (s - 64) : (dlo >> s) | (s ? dhi << (64 - s) : 0);
    dhi = s >= 64 ? 0 : dhi >> s;
    /* the index of d's top bit */
    int b = dhi ? 127 - __clzll(dhi) : 63 - __clzll(dlo);

    /*
     * 2^d mod n, left to right.  r starts at 2, which accounts for d's top
     * bit.  Each lower bit squares r and, if the bit is set, multiplies it
     * by 2: a doubling, brought below 2n by subtracting 2n.  The doubling is
     * computed for every bit and kept only where the bit is set, a select
     * in place of a branch on the exponent's bits (as in gapsieve.c's
     * sprp2_xN).  r stays below 2n throughout.
     */
    u96 r = add96(one, one);                            /* 2, below 2n */
    while (--b >= 0) {
        r = mmul3(r, r, n, ninv);
        uint64_t bit = b >= 64 ? (dhi >> (b - 64)) & 1 : (dlo >> b) & 1;
        u96 dbl = add96(r, r);
        if (ge96(dbl, n2))
            dbl = sub96(dbl, n2);
        r = bit ? dbl : r;
    }
    /*
     * Reduce below n to compare: 2^d = 1 or -1 passes.  Otherwise square up
     * to s - 1 times, passing if -1 appears; each square of a value below n
     * is below 2n and is reduced again.
     */
    if (ge96(r, n))
        r = sub96(r, n);
    if (eq96(r, one) || eq96(r, nm1))
        return true;
    while (--s > 0) {
        r = mmul3(r, r, n, ninv);
        if (ge96(r, n))
            r = sub96(r, n);
        if (eq96(r, nm1))
            return true;
    }
    return false;
}

/* ---------- kernels ---------- */

/*
 * c_moffs[d][m] is member m's offset from a chain's head in shape d
 * (gapsieve.c's g_sh[d].offs), for m below the chain length; cu_shape
 * writes a shape's row.  Constant memory: pass_kernel's threads all read
 * one entry, and tail_kernel's read the same entries in the same order, the
 * access the constant cache serves best (one address for the whole warp).
 * Two rows of CU_MAXK words are 8 KB of the 64 KB available.
 */
__constant__ uint32_t c_moffs[2][CU_MAXK];              /* member offsets, per shape */

/*
 * roffs_kernel -- one thread per (group, class, segment): class_bitmap's R,
 * where the class starts; bq holds each segment's base mod each prime.
 *
 * Candidate k of class j in the unit's segment sg is base_sg + s0 + k*W,
 * where base_sg is the segment's base and s0 the class's first offset.  For
 * each prime q of a pattern group, r_q = W^-1 (base_sg + s0) mod q is where
 * the class starts in q's pattern, and the group's CRT coefficients combine
 * the r_q into R mod P, where it starts in the group's pattern: candidate k
 * is bit R + k of it (see presieve_init in gapsieve.c).  sieve_kernel reads
 * the patterns from there.
 *
 * Launch: a 1-D grid of 256-thread blocks covering nseg * A * ngroups
 * threads; thread id = (sg * A + j) * ngroups + gi, which is also the entry
 * of roff it writes.  Threads past the end return at once.
 *
 * Inputs:
 *   sp      the unit: nseg, A, ngroups, nps, W, bmodW
 *   res     the shape's admissible residues mod W, A of them
 *   bq      bq[sg * nps + i] = segment sg's base mod q[i]
 *   q, qinv, crt  each pre-sieve prime, W^-1 mod it, and its CRT
 *           coefficient in its group
 *   ginfo   per group: x = P, y = the index of its first prime, z = its
 *           number of primes (w, its pattern's word offset, isn't used here)
 * Outputs:
 *   roff    roff[(sg * A + j) * ngroups + gi] = R for that segment, class
 *           and group, below the group's P
 * Side effects:
 *   None besides roff.
 * Failure modes:
 *   None: nothing is checked.  R cannot overflow: each term is below
 *   q * P <= 2^16 * 2^24, and a group has only a few primes.
 * Thread safety:
 *   Each thread writes only its own entry.  Relies on stream order for bq.
 */
__global__ void roffs_kernel(cu_params sp, const uint32_t *res, const uint32_t *bq,
                             const uint32_t *q, const uint32_t *qinv,
                             const uint32_t *crt, const uint4 *ginfo, uint32_t *roff)
{
    uint64_t id = (uint64_t)blockIdx.x * blockDim.x + threadIdx.x;
    uint64_t total = (uint64_t)sp.nseg * sp.A * sp.ngroups;
    if (id >= total)
        return;
    /* id = (sg * A + j) * ngroups + gi, gi varying fastest */
    uint32_t gi = (uint32_t)(id % sp.ngroups);
    uint64_t rest = id / sp.ngroups;
    uint32_t j = (uint32_t)(rest % sp.A), sg = (uint32_t)(rest / sp.A);
    /*
     * s0, below W, is the class's first offset from the unit's base:
     * base + s0 = res[j] mod W.  Every segment of the unit has the same base
     * mod W, so the same s0 serves them all.
     */
    uint32_t r = res[j];
    uint32_t s0 = r >= sp.bmodW ? r - sp.bmodW : r + sp.W - sp.bmodW;
    uint4 g = ginfo[gi];
    const uint32_t *b = bq + (size_t)sg * sp.nps;
    /*
     * For the group's primes q[g.y .. g.y + g.z - 1]: t = base_sg + s0 mod
     * q (both terms are below q, so one subtraction reduces their sum),
     * then r_q = W^-1 t mod q, added in times the prime's CRT coefficient.
     */
    uint64_t R = 0;
    for (uint32_t i = g.y; i < g.y + g.z; i++) {
        uint32_t qq = q[i];
        uint32_t t = b[i] + s0 % qq;
        if (t >= qq)
            t -= qq;
        R += (uint64_t)((uint64_t)qinv[i] * t % qq) * crt[i];
    }
    roff[((size_t)sg * sp.A + j) * sp.ngroups + gi] = (uint32_t)(R % g.x);
}

/*
 * sieve_kernel -- sieve every class of every segment of the unit with the
 * patterns, and list the candidates that survive.
 *
 * One block per 1024 words of one class of one segment.  Phase one: each
 * thread ANDs the first sp.dense rotated patterns into its WPT words.  The
 * first patterns hold the smallest primes and strike the most, so the words
 * still standing are then gathered in shared memory (one atomic per warp),
 * and phase two gives each of them a thread for the remaining patterns.
 * Surviving candidates go on the list as offsets from the unit's base; the
 * count keeps rising past cap so the host can see an overflow.
 *
 * Bit k of a class's KBLOCKS-bit bitmap (candidate base_sg + s0 + k*W) is
 * bit R + k of each group's pattern, with R from roffs_kernel, so a 32-bit
 * word of the bitmap is a 32-bit window of the pattern starting at any bit,
 * pieced together from two neighbouring pattern words.  A bit that survives
 * every pattern is a candidate none of whose members has a factor among
 * the pre-sieve primes.
 *
 * Launch: grid (KBLOCKS / 32 / WPT / TPG, A, nseg) = (4, A, nseg) blocks of
 * TPG = 256 threads.  blockIdx.x picks the quarter of the class's 4096-word
 * bitmap, blockIdx.y the class j and blockIdx.z the segment sg; thread lid
 * starts phase one at word w0 = (blockIdx.x * TPG + lid) * WPT.  The grid is
 * exact: every block and warp is full and no thread returns early, as the
 * barriers and full-mask warp shuffles require.  A is at most 24000
 * (gapsieve.c's A_CAP) and nseg at most 64 (the host's GPU_MAXUNIT), within
 * CUDA's limit of 65535 on the grid's y and z.  __launch_bounds__ tells nvcc
 * the kernel runs with at most TPG threads a block.
 *
 * Inputs:
 *   sp      the unit: A, ngroups, dense (at most ngroups), segsize, W,
 *           bmodW, lim and cap
 *   res     the shape's admissible residues, for each class's s0
 *   pat32   the shape's patterns as 32-bit words (cu_shape); every read
 *           stays inside a group's P + KBLOCKS + 128 bits, since R < P
 *   ginfo   per group: w, its pattern's offset in 64-bit words
 *   roff    the rotations from roffs_kernel
 *   count   zeroed before the launch
 * Outputs:
 *   cand    the offsets from the unit's base of the first cap candidates,
 *           in no particular order: those whose bit survives every pattern
 *           and whose offset is at most lim
 *   count   the number of such candidates, including any past cap that were
 *           not stored
 * Side effects:
 *   None besides cand and count (shared memory is the block's own).
 * Failure modes:
 *   Overflow is not an error here: a count above cap tells the host, through
 *   cu_wait's stat, that cand is incomplete, and the unit is redone with
 *   larger lists.  count is 32 bits and nothing guards against it wrapping,
 *   so a unit must leave fewer than 2^32 candidates.
 * Thread safety:
 *   Two __syncthreads barriers: the first makes tn = 0 visible before any
 *   warp adds to it, the second makes the gathered words and their count
 *   visible to phase two.  The gather's shuffles assume all 32 lanes of the
 *   warp take part.  Candidates get distinct list slots from the atomicAdd
 *   on count.  Relies on stream order for roff and the zeroed count.
 */
__global__ void __launch_bounds__(TPG)
sieve_kernel(cu_params sp, const uint32_t *res, const uint32_t *pat32,
             const uint4 *ginfo, const uint32_t *roff, uint64_t *cand, uint32_t *count)
{
    /*
     * Phase one's survivors, gathered: tw holds each nonzero word's index in
     * the class's bitmap and tv its value; tn counts them, at most
     * TPG * WPT.
     */
    __shared__ uint32_t tw[TPG * WPT], tv[TPG * WPT];
    __shared__ uint32_t tn;
    uint32_t lid = threadIdx.x, lane = lid & 31;
    uint32_t w0 = (blockIdx.x * TPG + lid) * WPT, j = blockIdx.y, sg = blockIdx.z;
    /* zeroed here, first added to after the barrier below */
    if (lid == 0)
        tn = 0;
    /* this class's rotations in this segment, one per group */
    const uint32_t *ro = roff + ((size_t)sg * sp.A + j) * sp.ngroups;
    uint32_t acc[WPT];
#pragma unroll
    for (int t = 0; t < WPT; t++)
        acc[t] = ~0u;
    /*
     * Phase one.  Bitmap word w is pattern bits R + 32w .. R + 32w + 31:
     * bits sh..31 of pattern word (R >> 5) + w, then bits 0..sh-1 of the
     * next.  ginfo's word offsets count 64-bit words, hence the 2 *.
     * (nxt << 1) << (31 - sh) is nxt << (32 - sh) without a shift by 32,
     * which C and C++ leave undefined: at sh = 0 it is 0, and the window is
     * cur.
     */
    for (uint32_t gi = 0; gi < sp.dense; gi++) {
        uint32_t R = ro[gi];
        const uint32_t *src = pat32 + 2 * (size_t)ginfo[gi].w + (R >> 5) + w0;
        uint32_t sh = R & 31, cur = src[0];
#pragma unroll
        for (int t = 0; t < WPT; t++) {
            uint32_t nxt = src[t + 1];
            acc[t] &= (cur >> sh) | ((nxt << 1) << (31 - sh));
            cur = nxt;
        }
    }
    __syncthreads();
    /*
     * The gather.  nz is how many of this thread's words are still nonzero.
     * An inclusive scan across the warp (at step o each lane adds the
     * running sum of the lane o below it) leaves in x the sum of nz over
     * lanes 0..lane, so lane 31 has the warp's total.  Lane 0 reserves that
     * many entries of tw and tv with one atomicAdd and broadcasts where
     * they start; this thread's entries then begin x - nz further on, past
     * those of the lanes below it.  The warps' ranges don't overlap and hold
     * at most TPG * WPT words in all.
     */
    uint32_t nz = 0;                        /* gather: one atomic per warp */
#pragma unroll
    for (int t = 0; t < WPT; t++)
        nz += acc[t] != 0;
    uint32_t x = nz;
#pragma unroll
    for (int o = 1; o < 32; o <<= 1) {
        uint32_t y = __shfl_up_sync(0xffffffffu, x, o);
        if (lane >= (uint32_t)o)
            x += y;
    }
    uint32_t tot = __shfl_sync(0xffffffffu, x, 31), at = 0;
    if (lane == 0 && tot)
        at = atomicAdd(&tn, tot);
    uint32_t k = __shfl_sync(0xffffffffu, at, 0) + x - nz;
#pragma unroll
    for (int t = 0; t < WPT; t++)
        if (acc[t]) {
            tw[k] = w0 + t;
            tv[k++] = acc[t];
        }
    __syncthreads();

    /*
     * Phase two: the block's threads share out the gathered words.  s0 is
     * now the class's first offset in segment sg, from the unit's base.
     * The remaining groups are ANDed in, stopping as soon as the word is
     * zero; then each set bit (lowest first: __ffs is 1-based) is the
     * candidate k = 32w + bit, at offset s0 + k*W.  Offsets past lim, whose
     * heads lie above the range, are dropped.  The atomicAdd hands out list
     * slots, and a slot at or past cap is counted but not stored.
     */
    uint32_t n = tn, r = res[j];
    uint64_t s0 = (uint64_t)sg * sp.segsize +
                  (r >= sp.bmodW ? r - sp.bmodW : r + sp.W - sp.bmodW);
    for (uint32_t i = lid; i < n; i += TPG) {
        uint32_t w = tw[i], a = tv[i];
        for (uint32_t gi = sp.dense; gi < sp.ngroups && a; gi++) {
            uint32_t R = ro[gi];
            const uint32_t *src = pat32 + 2 * (size_t)ginfo[gi].w + (R >> 5) + w;
            uint32_t sh = R & 31;
            a &= (src[0] >> sh) | ((src[1] << 1) << (31 - sh));
        }
        for (; a; a &= a - 1) {
            uint64_t off = s0 + (uint64_t)(w * 32 + __ffs(a) - 1) * sp.W;
            if (off <= sp.lim) {
                uint32_t idx = atomicAdd(count, 1);
                if (idx < sp.cap)
                    cand[idx] = off;
            }
        }
    }
}

/*
 * pass_kernel -- one screening round: member m for every remaining
 * candidate; keep those whose member passes.
 *
 * For each candidate offset off in the input list, tests base + off +
 * c_moffs[d][m] with the base-2 strong test and appends off to the output
 * list if it passes.  cu_submit queues split of these rounds (at most k),
 * one member each, the lists swapping roles between rounds.  Testing one
 * member of every candidate, rather than all of one candidate's members in
 * a thread, keeps a warp's threads from idling while a few of them keep
 * passing (near 10^20, README_SIEVE.md says, about a fifth of candidates
 * pass each test).
 *
 * Launch: g_blocks blocks of 256 threads, about enough to fill the GPU once,
 * whatever the count; each thread strides through the list by the size of
 * the grid.  The count is read from device memory when the kernel runs, so
 * the host never needs it.
 *
 * Inputs:
 *   sp       the unit: base_lo, base_hi and cap
 *   in       the candidates, as offsets from the unit's base
 *   cnt_in   their count: only the first min(*cnt_in, cap) entries are
 *            read, since the sieve's count may exceed cap
 *   d, m     the shape and the member; its offset is c_moffs[d][m]
 *   cnt_out  zeroed before the launch
 * Outputs:
 *   out      the candidates whose member passed, in no particular order
 *   cnt_out  their count, at most min(*cnt_in, cap), so out (cap entries)
 *            cannot overflow
 * Side effects:
 *   None besides out and cnt_out.
 * Failure modes:
 *   None reported.  A failed test proves the member composite; a pass does
 *   not prove it prime, which is why the CPU proves the survivors.
 * Thread safety:
 *   Each passing candidate gets its own slot of out from the atomicAdd on
 *   cnt_out.  in and out must be different lists.  Relies on stream order:
 *   the round before, and the zeroing of cnt_out, are complete.
 */
__global__ void pass_kernel(cu_params sp, const uint64_t *in, const uint32_t *cnt_in,
                            uint64_t *out, uint32_t *cnt_out, int d, uint32_t m)
{
    /* the entries actually stored: the sieve's count may exceed cap */
    uint32_t n = min(*cnt_in, sp.cap), moff = c_moffs[d][m];
    for (uint32_t i = blockIdx.x * blockDim.x + threadIdx.x; i < n;
         i += gridDim.x * blockDim.x) {
        uint64_t off = in[i], lo, hi;
        add3(sp.base_lo, sp.base_hi, off, moff, &lo, &hi);
        if (sprp3(to96(lo, hi)))
            out[atomicAdd(cnt_out, 1)] = off;
    }
}

/*
 * tail_kernel -- every member left, for each remaining candidate, stopping
 * at the first that fails: by now few candidates remain.
 *
 * Tests members m0 .. m0 + nm - 1 of each candidate in turn and appends the
 * offset of each candidate whose members all pass.  After the pass rounds
 * so few candidates remain that the lanes left idle while a few keep
 * passing cost less than more rounds would (README_SIEVE.md has the
 * measurements).  cu_submit queues one after split pass rounds, unless every
 * member has had a round of its own.
 *
 * Launch: as pass_kernel: g_blocks blocks of 256 threads, striding through
 * the list by the size of the grid.
 *
 * Inputs:
 *   sp, in, cnt_in, cnt_out, d  as for pass_kernel
 *   m0, nm   the members to test: c_moffs[d][m0 .. m0 + nm - 1].  cu_submit
 *            passes m0 + nm = k, the chain length, with nm at least 1.
 * Outputs:
 *   out      the candidates all of whose tested members passed (with nm = 0,
 *            all of them), in no particular order
 *   cnt_out  their count, at most min(*cnt_in, cap)
 * Side effects:
 *   None besides out and cnt_out.
 * Failure modes:
 *   None reported, as for pass_kernel.
 * Thread safety:
 *   As for pass_kernel.
 */
__global__ void tail_kernel(cu_params sp, const uint64_t *in, const uint32_t *cnt_in,
                            uint64_t *out, uint32_t *cnt_out, int d, uint32_t m0,
                            uint32_t nm)
{
    uint32_t n = min(*cnt_in, sp.cap);
    for (uint32_t i = blockIdx.x * blockDim.x + threadIdx.x; i < n;
         i += gridDim.x * blockDim.x) {
        uint64_t off = in[i], lo, hi;
        bool ok = true;
        for (uint32_t m = 0; m < nm && ok; m++) {
            add3(sp.base_lo, sp.base_hi, off, c_moffs[d][m0 + m], &lo, &hi);
            ok = sprp3(to96(lo, hi));
        }
        if (ok)
            out[atomicAdd(cnt_out, 1)] = off;
    }
}

/*
 * sprp_kernel -- sprp3 on a batch of numbers, for cu_sprp_batch.
 *
 * Launch: one thread per number, ceil(count / 256) blocks of 256 threads on
 * the default stream; thread i tests number i, and threads past count do
 * nothing.
 *
 * Inputs:
 *   n       count numbers: number i is n[2i] (low word) and n[2i + 1] (high
 *           word), odd, above 2 and below 2^94
 *   count   how many
 * Outputs:
 *   ok      ok[i] = 1 if number i is a base-2 strong probable prime, else 0
 * Side effects:
 *   None besides ok.
 * Failure modes:
 *   None reported: numbers outside the range get meaningless verdicts.
 * Thread safety:
 *   Each thread writes only its own verdict.
 */
__global__ void sprp_kernel(const uint64_t *n, size_t count, uint8_t *ok)
{
    size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count)
        ok[i] = sprp3(to96(n[2 * i], n[2 * i + 1])) ? 1 : 0;
}

/* ---------- device memory and the C interface ---------- */

/*
 * What every unit shares, set up once by cu_init, cu_tables and cu_shape:
 *
 *   g_stream    the one stream every unit is queued on, so units run in
 *               order.  It is created non-blocking: it neither waits for
 *               nor holds up the legacy default stream, which the setup
 *               copies, cu_list's large copies and cu_sprp_batch use.
 *   g_blocks    the grid of pass_kernel and tail_kernel: enough 256-thread
 *               blocks to fill every multiprocessor's thread slots once
 *   g_ngroups, g_nps  pattern groups and pre-sieve primes (cu_tables):
 *               this file's own copies, not gapsieve.c's statics of the same
 *               names, which it never sees
 *   g_A[d]      shape d's classes (cu_shape)
 *   d_ginfo     the group table: per group P, first prime, number of
 *               primes, and its pattern's offset in 64-bit words
 *   d_q, d_qinv, d_crt  the pre-sieve primes, W^-1 mod each, and their CRT
 *               coefficients
 *   d_pat[d]    shape d's patterns as 32-bit words.  NULL until cu_shape
 *               loads the shape, and cu_slot and cu_grow give lists only to
 *               shapes whose patterns are loaded.
 *   d_res[d]    shape d's admissible residues mod W
 */
static cudaStream_t g_stream;
static int g_blocks;                    /* grid for the screening kernels */
static uint32_t g_ngroups, g_nps, g_A[2];
static uint4 *d_ginfo;
static uint32_t *d_q, *d_qinv, *d_crt, *d_pat[2], *d_res[2];

/*
 * One unit in flight: the buffers cu_submit queues work on, and cu_wait and
 * cu_list read back.  Slot k is S[k]; gapsieve_cuda_host.c uses slots 0 to
 * its depth - 1 in turn, and keeps its own bookkeeping for each in its
 * struct gpu_slot.  S is static, so every pointer starts NULL.
 *
 *   unit       the most segments a unit in this slot may span, which sizes
 *              bq and roff
 *   cap        entries in each of l0[d] and l1[d] (cu_grow)
 *   bq         device: unit * nps words, segment g's base mod prime i at
 *              g * nps + i
 *   roff[d]    device: unit * A[d] * ngroups rotations from roffs_kernel
 *   cnt        device: 8 words, 4 per shape from cnt + 4 * d: the counts of
 *              list 0 and list 1, then stat, the sieve's raw count, saved
 *              before the rounds reuse list 0's counter; the fourth is
 *              unused
 *   l0[d], l1[d]  device: shape d's candidate lists, cap offsets each; the
 *              sieve fills l0, then the rounds alternate
 *   h_bq       pinned: cu_submit copies the caller's bq here, so its copy
 *              to the device can run asynchronously
 *   h_cnt      pinned: stat[0], stat[1], nfin[0], nfin[1]
 *   h_list[d]  pinned: the first min(HLIST, cap) entries of shape d's final
 *              list
 *   fin[d]     which of shape d's lists holds the survivors: 1 for l1[d],
 *              0 for l0[d]
 *   done       recorded after the unit's last copy; cu_wait waits for it
 *              (made with cudaEventDisableTiming: only completion matters)
 *   dfin[d]    never used
 */
static struct slot {
    uint32_t unit, cap;
    uint32_t *bq, *roff[2], *cnt;       /* cnt: per shape, c0 c1 stat */
    uint64_t *l0[2], *l1[2];
    uint32_t *h_bq, *h_cnt;             /* pinned: stat[2], nfin[2] */
    uint64_t *h_list[2];                /* pinned: HLIST survivors per shape */
    int fin[2];                         /* the survivors are in list 1 */
    cudaEvent_t done;
    const uint64_t *dfin[2];
} S[CU_MAXSLOT];

/*
 * CK -- evaluate a CUDA runtime call and return -1 from the enclosing
 * function if it did not succeed.  Nothing is printed, and nothing the
 * function allocated earlier is freed; the caller of the interface function
 * decides what the failure means.
 */
#define CK(x) do { if ((x) != cudaSuccess) return -1; } while (0)

/*
 * cu_init -- select the device; its name goes in name.  0 on success.
 *
 * Selects device 0, reads its properties for the name and for g_blocks
 * (multiprocessors times the 256-thread blocks each can hold by thread
 * count), and creates g_stream.
 *
 * Inputs:
 *   name, n   a buffer of n bytes for the device's name
 * Outputs:
 *   0 on success, -1 if a CUDA call failed; name holds the device's name
 *   (snprintf: cut to fit) once the properties have been read.
 * Side effects:
 *   Makes device 0 current for the calling thread; sets g_blocks and
 *   g_stream.
 * Failure modes:
 *   -1 if there is no usable device or driver, or the stream cannot be
 *   created.
 * Thread safety:
 *   Call once, before everything else here.
 */
int cu_init(char *name, size_t n)
{
    cudaDeviceProp p;
    int dev = 0;
    CK(cudaSetDevice(dev));
    CK(cudaGetDeviceProperties(&p, dev));
    snprintf(name, n, "%s", p.name);
    g_blocks = p.multiProcessorCount * (p.maxThreadsPerMultiProcessor / 256);
    CK(cudaStreamCreateWithFlags(&g_stream, cudaStreamNonBlocking));
    return 0;
}

/*
 * cu_tables -- copy the shared tables to the GPU.  0 on success.
 *
 * Allocates d_ginfo, d_q, d_qinv and d_crt and fills them with cudaMemcpy
 * on the legacy default stream, then waits for the device to finish
 * (cudaDeviceSynchronize): a copy from pageable memory can return before
 * its transfer is done, and g_stream does not wait for the legacy stream,
 * so this is what guarantees the tables are in place before the first
 * unit.  It also records ngroups and nps for cu_slot.
 *
 * Inputs:
 *   ngroups, ginfo, nps, q, qinv, crt  as in gapsieve_cuda.h: ginfo is four
 *            words per group (P, first, n, 64-bit word offset), read on the
 *            device as one uint4
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.
 * Side effects:
 *   Sets g_ngroups and g_nps; allocates the four device tables, never
 *   freed.
 * Failure modes:
 *   -1 for any CUDA error; tables allocated before it stay allocated.
 * Thread safety:
 *   Setup only, once, before cu_slot.
 */
int cu_tables(uint32_t ngroups, const uint32_t *ginfo, uint32_t nps,
              const uint32_t *q, const uint32_t *qinv, const uint32_t *crt)
{
    g_ngroups = ngroups;
    g_nps = nps;
    CK(cudaMalloc(&d_ginfo, ngroups * sizeof(uint4)));
    CK(cudaMemcpy(d_ginfo, ginfo, ngroups * sizeof(uint4), cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_q, nps * 4));
    CK(cudaMalloc(&d_qinv, nps * 4));
    CK(cudaMalloc(&d_crt, nps * 4));
    CK(cudaMemcpy(d_q, q, nps * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_qinv, qinv, nps * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(d_crt, crt, nps * 4, cudaMemcpyHostToDevice));
    /* a copy from pageable memory may return before its transfer is done,
       and g_stream does not wait for the legacy stream: finish them here */
    CK(cudaDeviceSynchronize());
    return 0;
}

/*
 * cu_shape -- copy one shape's patterns, residues and member offsets to the
 * GPU.  0 on success.
 *
 * Allocates d_pat[d] and d_res[d] and fills them with cudaMemcpy, and
 * writes the k member offsets into c_moffs[d] (cudaMemcpyToSymbol, at a
 * byte offset of d * CU_MAXK * 4); then, as cu_tables does, waits for the
 * device so the copies are complete before any unit runs.  A non-NULL
 * d_pat[d] is what marks the shape as loaded for cu_slot and cu_grow.
 *
 * Inputs:
 *   d, pat, npat, res, A, offs, k  as in gapsieve_cuda.h; d is 0 or 1
 * Outputs:
 *   0 on success; -1 if k > CU_MAXK, before anything is touched, or if a
 *   CUDA call failed.
 * Side effects:
 *   Sets g_A[d], d_pat[d] and d_res[d] (never freed) and c_moffs[d].  The
 *   pattern buffer has 64 bytes of slack past the patterns, never written;
 *   the sieve's reads stay inside each group's own words.
 * Failure modes:
 *   -1 as above; buffers allocated before a failure stay allocated, and
 *   d_pat[d] may already be set.
 * Thread safety:
 *   Setup only, once per shape, before cu_slot.
 */
int cu_shape(int d, const uint32_t *pat, size_t npat, const uint32_t *res,
             uint32_t A, const uint32_t *offs, uint32_t k)
{
    if (k > CU_MAXK)
        return -1;
    g_A[d] = A;
    CK(cudaMalloc(&d_pat[d], npat * 4 + 64));
    CK(cudaMemcpy(d_pat[d], pat, npat * 4, cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_res[d], A * 4));
    CK(cudaMemcpy(d_res[d], res, A * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpyToSymbol(c_moffs, offs, k * 4, (size_t)d * CU_MAXK * 4));
    /* as in cu_tables: the copies are complete before any unit runs */
    CK(cudaDeviceSynchronize());
    return 0;
}

/*
 * cu_grow -- reallocate a slot's candidate lists with cap entries.  0 on
 * success.
 *
 * Allocates two lists of cap entries for every loaded shape, and only once
 * all of them exist frees the old lists (cudaFree of NULL does nothing, so
 * this serves for the first lists too) and puts the new ones in place.  The
 * old contents are not kept.  Both sets exist for a moment, so a growth
 * needs room for both.
 *
 * Inputs:
 *   k     the slot, set up by cu_slot (or being set up) and idle
 *   cap   entries in each new list
 * Outputs:
 *   0 on success, -1 if an allocation failed.
 * Side effects:
 *   Allocates and frees device memory; on success sets S[k].l0, S[k].l1
 *   and S[k].cap.  cudaFree's results are not checked.
 * Failure modes:
 *   -1 if an allocation fails: whatever was allocated is freed, the
 *   allocation's error is cleared (cudaGetLastError), and the slot keeps
 *   its old lists and capacity, so its later units still run.
 * Thread safety:
 *   The slot must have no unit in flight: its kernels would use the freed
 *   lists.
 */
int cu_grow(int k, uint32_t cap)
{
    struct slot *X = &S[k];
    uint64_t *n0[2] = { NULL, NULL }, *n1[2] = { NULL, NULL };
    int ok = 1;
    for (int d = 0; d < 2 && ok; d++) {
        if (!d_pat[d])
            continue;
        if (cudaMalloc(&n0[d], (size_t)cap * 8) != cudaSuccess) {
            n0[d] = NULL;
            ok = 0;
        } else if (cudaMalloc(&n1[d], (size_t)cap * 8) != cudaSuccess) {
            n1[d] = NULL;
            ok = 0;
        }
    }
    if (!ok) {
        /* undo, keep the old lists, and clear the allocation's error so the
           next cu_submit doesn't see it */
        for (int d = 0; d < 2; d++) {
            cudaFree(n0[d]);
            cudaFree(n1[d]);
        }
        cudaGetLastError();
        return -1;
    }
    for (int d = 0; d < 2; d++) {
        cudaFree(X->l0[d]);
        cudaFree(X->l1[d]);
        X->l0[d] = n0[d];
        X->l1[d] = n1[d];
    }
    X->cap = cap;
    return 0;
}

/*
 * cu_slot -- buffers for one unit in flight: up to unit segments, lists of
 * cap entries.  0 on success.
 *
 * Allocates the slot's buffers (see struct slot) and its event, then the
 * lists through cu_grow.  The counters need no initial value: cu_submit
 * zeroes each before it is used.
 *
 * Inputs:
 *   k      the slot, 0 to CU_MAXSLOT - 1
 *   unit   the most segments a unit in it may have
 *   cap    entries in each candidate list
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.
 * Side effects:
 *   Fills S[k]: device buffers bq and cnt, pinned host buffers h_bq and
 *   h_cnt, for each loaded shape roff[d], h_list[d] and the two lists, and
 *   the event.  None is ever freed.
 * Failure modes:
 *   -1 for any CUDA error, such as running out of device or pinned memory;
 *   what was allocated stays allocated.
 * Thread safety:
 *   Setup only: once per slot, after cu_tables and every cu_shape.
 */
int cu_slot(int k, uint32_t unit, uint32_t cap)
{
    struct slot *X = &S[k];
    X->unit = unit;
    CK(cudaMalloc(&X->bq, (size_t)unit * g_nps * 4));
    CK(cudaMallocHost(&X->h_bq, (size_t)unit * g_nps * 4));
    CK(cudaMalloc(&X->cnt, 2 * 4 * 4));
    CK(cudaMallocHost(&X->h_cnt, 4 * 4));
    for (int d = 0; d < 2; d++) {
        if (!d_pat[d])
            continue;
        CK(cudaMalloc(&X->roff[d], (size_t)unit * g_A[d] * g_ngroups * 4));
        CK(cudaMallocHost(&X->h_list[d], HLIST * 8));
    }
    CK(cudaEventCreateWithFlags(&X->done, cudaEventDisableTiming));
    return cu_grow(k, cap);
}

/*
 * cu_submit -- queue a unit on g_stream.  0 if everything was queued.
 *
 * Stages bq in the slot's pinned buffer and queues its copy to the device;
 * then, for each shape with p[d] set: roffs_kernel, sieve_kernel into list
 * 0, a device-to-device copy of the sieve's raw count to stat, the screening
 * rounds, and copies of stat, the survivors' count and the first
 * min(HLIST, cap) entries of the final list to the slot's pinned host
 * buffers.  Then it checks for rejected launches and records the slot's
 * event.  Nothing here waits for the GPU.
 *
 * The rounds: each zeroes its output list's counter, then runs on list in,
 * writing list in ^ 1, and in flips after it.  Members below split get a
 * pass_kernel round each; at the first member at or past split, tail_kernel
 * tests it and all those after it, which ends the loop.  So with split >= k
 * there are k pass rounds and no tail kernel, and with split <= 0 the tail
 * kernel alone.
 *
 * Inputs:
 *   k        the slot, idle: the unit reuses its buffers, and h_bq is
 *            overwritten at once
 *   bq, nseg, nps, p, split  as in gapsieve_cuda.h; nseg must not exceed
 *            S[k].unit and p[d]->cap must not exceed S[k].cap, neither of
 *            which is checked
 * Outputs:
 *   0 if everything was queued, -1 if a CUDA call failed.
 * Side effects:
 *   Writes S[k].h_bq and S[k].fin[d]; queues work on g_stream that later
 *   writes the slot's device buffers and h_cnt and h_list[d]; records
 *   S[k].done.
 * Failure modes:
 *   -1 at the first queueing call that fails, or if cudaGetLastError
 *   reports a rejected launch (bad configuration, say), which is only
 *   looked at once, after everything is queued.  Work already queued is not
 *   withdrawn, and S[k].done is not recorded.  Faults while the kernels run
 *   surface in cu_wait.
 * Thread safety:
 *   One host thread.  Within a unit and between units, stream order
 *   provides every dependency: each kernel and copy starts only after
 *   everything queued before it has finished.
 */
int cu_submit(int k, const uint32_t *bq, uint32_t nseg, uint32_t nps,
              const struct cu_params *p[2], int split)
{
    struct slot *X = &S[k];
    /*
     * The caller may reuse bq at once.  Copying from pinned memory lets
     * cudaMemcpyAsync return without waiting; nothing still reads h_bq,
     * since the slot's last unit has finished.
     */
    memcpy(X->h_bq, bq, (size_t)nseg * nps * 4);
    CK(cudaMemcpyAsync(X->bq, X->h_bq, (size_t)nseg * nps * 4,
                       cudaMemcpyHostToDevice, g_stream));
    for (int d = 0; d < 2; d++) {
        if (!p[d])
            continue;
        /* passed by value: each launch keeps its own copy of the parameters */
        cu_params sp = *p[d];
        /* shape d's counters: c[0] for list 0, c[1] for list 1, and stat */
        uint32_t *c[2] = { X->cnt + 4 * d, X->cnt + 4 * d + 1 }, *stat = X->cnt + 4 * d + 2;
        uint64_t *l[2] = { X->l0[d], X->l1[d] };
        uint64_t total = (uint64_t)sp.nseg * sp.A * sp.ngroups;
        roffs_kernel<<<(unsigned)((total + 255) / 256), 256, 0, g_stream>>>(
            sp, d_res[d], X->bq, d_q, d_qinv, d_crt, d_ginfo, X->roff[d]);
        CK(cudaMemsetAsync(c[0], 0, 4, g_stream));
        sieve_kernel<<<dim3(KBLOCKS / 32 / WPT / TPG, sp.A, sp.nseg), TPG, 0, g_stream>>>(
            sp, d_res[d], d_pat[d], d_ginfo, X->roff[d], l[0], c[0]);
        /* the raw count, which may exceed cap; the second round reuses c[0] */
        CK(cudaMemcpyAsync(stat, c[0], 4, cudaMemcpyDeviceToDevice, g_stream));
        int in = 0;
        for (uint32_t m = 0; m < sp.k; in ^= 1) {
            CK(cudaMemsetAsync(c[in ^ 1], 0, 4, g_stream));
            if ((int)m < split) {
                pass_kernel<<<g_blocks, 256, 0, g_stream>>>(sp, l[in], c[in], l[in ^ 1],
                                                              c[in ^ 1], d, m);
                m++;
            } else {
                tail_kernel<<<g_blocks, 256, 0, g_stream>>>(sp, l[in], c[in], l[in ^ 1],
                                                              c[in ^ 1], d, m, sp.k - m);
                m = sp.k;
            }
        }
        X->fin[d] = in;                 /* the last round's output */
        /*
         * Back to pinned host memory: stat, the survivors' count, and the
         * first min(HLIST, cap) entries of the final list, however many of
         * them are survivors (cu_list reads only the survivors).
         */
        CK(cudaMemcpyAsync(X->h_cnt + d, stat, 4, cudaMemcpyDeviceToHost, g_stream));
        CK(cudaMemcpyAsync(X->h_cnt + 2 + d, c[in], 4, cudaMemcpyDeviceToHost, g_stream));
        CK(cudaMemcpyAsync(X->h_list[d], l[in], HLIST * 8 < (size_t)sp.cap * 8 ? HLIST * 8
                           : (size_t)sp.cap * 8, cudaMemcpyDeviceToHost, g_stream));
    }
    /* a launch rejected outright is only reported here */
    CK(cudaGetLastError());
    CK(cudaEventRecord(X->done, g_stream));
    return 0;
}

/*
 * cu_wait -- wait for a slot: 0 done, -1 failed.
 *
 * cudaEventSynchronize on the slot's event, then cudaGetLastError for any
 * error still pending, then the counts from the slot's pinned h_cnt, which
 * the unit's last copies filled before the event.
 *
 * Inputs:
 *   k      a slot whose last cu_submit returned 0, not waited for since
 * Outputs:
 *   0 or -1; stat[d] = h_cnt[d] and nfin[d] = h_cnt[2 + d] for both shapes
 *   (stale for a shape the unit didn't include: whatever an earlier unit
 *   left, or never set).
 * Side effects:
 *   Blocks the calling thread until the unit, and every unit queued before
 *   it, has finished.  The event has no cudaEventBlockingSync flag, which
 *   CUDA documents as a busy wait.
 * Failure modes:
 *   -1 if the event's work, or anything before it, failed (faults are
 *   sticky), or an error was pending; stat and nfin are then not written.
 * Thread safety:
 *   One host thread.
 */
int cu_wait(int k, uint32_t stat[2], uint32_t nfin[2])
{
    struct slot *X = &S[k];
    CK(cudaEventSynchronize(X->done));
    CK(cudaGetLastError());
    for (int d = 0; d < 2; d++) {
        stat[d] = X->h_cnt[d];
        nfin[d] = X->h_cnt[2 + d];
    }
    return 0;
}

/*
 * cu_list -- shape d's survivors after cu_wait: n of them.
 *
 * Up to HLIST, they are already in the slot's pinned h_list[d].  More are
 * copied from the final device list (fin[d]) into a host buffer kept for
 * shape d.
 *
 * Inputs:
 *   k, d, n   as in gapsieve_cuda.h; n is at most nfin[d], so at most cap
 * Outputs:
 *   n survivors' offsets, or NULL if the buffer could not be allocated or
 *   the copy failed.
 * Side effects:
 *   For n > HLIST: may free and allocate big[d], which is kept for later
 *   calls and never freed, and copies synchronously.
 * Failure modes:
 *   NULL, with nothing printed.  After a failed malloc the old buffer is
 *   gone too, and nbig[d] is 0.
 * Thread safety:
 *   One host thread; big[d] is shared by every slot.
 */
const uint64_t *cu_list(int k, int d, uint32_t n)
{
    struct slot *X = &S[k];
    if (n > HLIST) {                    /* rare: many survivors (short chains) */
        /* grown when too small; the old contents need not survive */
        static uint64_t *big[2];
        static size_t nbig[2];
        if (n > nbig[d]) {
            free(big[d]);
            big[d] = (uint64_t *)malloc((size_t)n * 8);
            nbig[d] = big[d] ? n : 0;
            if (!big[d])
                return NULL;
        }
        /*
         * A plain cudaMemcpy, on the legacy default stream, which g_stream
         * doesn't synchronize with: the copy needs only this slot's unit,
         * which cu_wait saw finish, so it need not wait for the units still
         * in flight, which use other slots.  big[d] is ordinary memory, so
         * the copy completes before cudaMemcpy returns.
         */
        uint64_t *src = X->fin[d] ? X->l1[d] : X->l0[d];
        if (cudaMemcpy(big[d], src, (size_t)n * 8, cudaMemcpyDeviceToHost) != cudaSuccess)
            return NULL;
        return big[d];
    }
    return X->h_list[d];
}

/*
 * cu_sprp_batch -- the base-2 strong test on count numbers, on the GPU.  0
 * on success.
 *
 * Allocates device copies, copies the numbers over, runs sprp_kernel and
 * copies the verdicts back, all with plain cudaMemcpy on the legacy default
 * stream, and frees the device copies.  The copy back waits for the kernel.
 *
 * Inputs:
 *   n, count, ok   as in gapsieve_cuda.h: count (lo, hi) pairs in, count
 *                  bytes out
 * Outputs:
 *   0 on success, -1 if a CUDA call failed; ok[i] as in sprp_kernel.
 * Side effects:
 *   Allocates and frees device memory.
 * Failure modes:
 *   -1 for any CUDA error; the device copies are freed either way.  count
 *   = 0 returns -1 too: at the latest, the launch of no blocks is
 *   rejected.
 * Thread safety:
 *   Touches no slot and not g_stream.
 */
int cu_sprp_batch(const uint64_t *n, size_t count, uint8_t *ok)
{
    uint64_t *dn = NULL;
    uint8_t *dok = NULL;
    int r = -1;
    if (cudaMalloc(&dn, count * 16) != cudaSuccess)
        dn = NULL;
    else if (cudaMalloc(&dok, count) != cudaSuccess)
        dok = NULL;
    else if (cudaMemcpy(dn, n, count * 16, cudaMemcpyHostToDevice) == cudaSuccess) {
        sprp_kernel<<<(unsigned)((count + 255) / 256), 256>>>(dn, count, dok);
        if (cudaGetLastError() == cudaSuccess &&
            cudaMemcpy(ok, dok, count, cudaMemcpyDeviceToHost) == cudaSuccess)
            r = 0;
    }
    cudaFree(dn);
    cudaFree(dok);
    return r;
}
