/*
 * gapsieve.metal -- the GPU half of gapsieve (macOS, Metal).  The GPU works
 * on units of consecutive segments of one shape (a segment is a whole number
 * of wheel turns, so a unit's segments share their classes): roffs_kernel
 * (where each class starts in each pattern group, per segment), sieve_kernel
 * (AND the rotated patterns, 32-bit words, in two phases, and list the
 * candidates that survive), then a few rounds of prep_kernel and pass_kernel
 * (the base-2 strong test of one member for every remaining candidate,
 * keeping those that pass), and tail_kernel for the members left, once few
 * candidates remain.  The host proves the rare survivors on the CPU.
 *
 * Numbers stay below 2^82.  MSL has no 128-bit integers, and Apple GPUs have
 * no FP64 for the CPU's shortcut to 2^128 mod n.  sprp2w is gapsieve.c's
 * two-word arithmetic, ported, on (lo, hi) pairs of 64-bit words; the
 * kernels use sprp3, the same test in three 32-bit limbs, which is faster
 * (sprp2w stays as the reference it was checked against).
 *
 * The host side is gapsieve_gpu.m.  Its gpu_encode records a unit as one
 * command buffer (two under GAPSIEVE_GPU_PROF or GAPSIEVE_GPU_ORDER=2: the
 * sieves, then the screening): steps 1 and 2 for each shape the unit
 * needs, then steps 3 and 4 for each (buffer numbers are the kernels'
 * [[buffer(n)]] bindings):
 *
 *   1. roffs_kernel, one thread per (pattern group, class, segment), turns
 *      bq (each segment's base mod each sieve prime) into roff: the
 *      rotation R at which each class reads each group's pattern.
 *   2. sieve_kernel, one threadgroup per 1024 words of one class of one
 *      segment, ANDs the rotated patterns and appends the survivors at or
 *      below sp.lim to list 0, counting them all in count 0 (which the
 *      host zeroes first).
 *   3. GPU_SPLIT rounds (3 by default, at most one per member), one member
 *      each, in member order:
 *      prep_kernel, one thread, sizes the round from the input count and
 *      zeroes the output count, and in the first round saves the sieve's
 *      raw count in stat; then pass_kernel, one thread per candidate,
 *      keeps the candidates whose member passes the base-2 strong test.
 *   4. prep_kernel once more, then tail_kernel, one thread per candidate
 *      left, for all the remaining members, stopping at the first failure.
 *
 * Each round reads one list and its count and writes the other, so lists 0
 * and 1 swap roles every round; the host records which one ends with the
 * survivors.  pass_kernel and tail_kernel are dispatched indirectly, with
 * the threadgroup count prep_kernel wrote, so the unit needs no round trip
 * to the host, and the host puts a buffer memory barrier between dependent
 * dispatches.  roffs_kernel and prep_kernel also write a one-word "order"
 * buffer: when that is g_bOrder, which every unit writes, Metal's hazard
 * tracking makes each unit wait for the one before it (see gpu_encode).
 * GAPSIEVE_GPU_SPLIT, _DENSE, _ORDER and _CAP reach the kernels as the
 * number of rounds, sp.dense, that buffer's binding and sp.cap.
 *
 * Memory: every buffer is shared with the host, laid out as follows.
 *
 *   sp       segparams, one per unit and shape
 *   res      the shape's A admissible residues mod W
 *   bq       nseg x nps: [sg * nps + i] = segment sg's base mod q[i]
 *   q, qinv, crt   per sieve prime: q, W^-1 mod q, and q's CRT coefficient
 *            in its group (below the group's period P)
 *   ginfo    per pattern group: P, first, n (the primes q[first ..
 *            first+n), whose product is P) and the pattern's offset in
 *            64-bit words
 *   pat32    the shape's patterns, back to back, each P + KBLOCKS + 128
 *            bits rounded up to 64-bit words, read as 32-bit words: bit x
 *            of a pattern is bit x & 31 of word 2 * offset + (x >> 5) (the
 *            host's 64-bit words, little-endian); a set bit means
 *            "allowed", a clear one that some member has a factor q
 *   roff     nseg x A x ngroups: [(sg * A + j) * ngroups + gi] = R
 *   lists    cap ulong offsets from the unit's base, in no particular
 *            order, each with an atomic_uint count
 *   args     3 uint: the indirect dispatch's threadgroup counts
 *   stat     the sieve's raw count; above cap, list 0 overflowed
 *
 * Limits.  Candidates are 64-bit offsets from the unit's base (a unit
 * spans under 2^48).  Every number tested is odd, above the sieve depth and
 * below PSI13 < 2^82, as the host guarantees; sprp3 needs odd n with
 * 2 < n < 2^94.  Counts are 32-bit.  Only list 0 can overflow (a screening
 * round keeps at most what it reads): it keeps its first cap entries while
 * its count keeps rising, so the host can see it and redo the unit with
 * longer lists.  The GPU reports nothing else: input outside these limits
 * would give wrong answers silently.
 *
 * A "composite" verdict from the base-2 strong test is a proof, so no
 * candidate the GPU drops can head a chain; every survivor is proved again
 * on the CPU (chain_verify) before anything is reported.
 *
 * Build: this file is not compiled at build time.  make embeds its text in
 * the binary with xxd -i (gapsieve_metal.h, generated: never edit it), and
 * gpu_setup compiles it at run time with newLibraryWithSource.  So make
 * must run after every change, even to a comment, and a mistake here shows
 * up only when gapsieve runs with --gpu, as "cannot use the GPU: kernel
 * compile failed: ...".
 */
#include <metal_stdlib>
using namespace metal;

/*
 * struct u128 -- an unsigned 128-bit number as two 64-bit words, since MSL
 * has no 128-bit integers: lo holds bits 0..63 and hi bits 64..127.  (The
 * host's u128 in gapsieve.c is unsigned __int128; this is a separate type
 * with the same name and the same values.)
 */
struct u128 { ulong lo, hi; };

/*
 * mk -- a u128 from its two words.
 *
 * Inputs:
 *   lo, hi   the low and high 64 bits
 * Outputs:
 *   the u128 hi * 2^64 + lo.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure, like every helper up to segparams: it reads only its arguments.
 */
static inline u128 mk(ulong lo, ulong hi) { u128 r; r.lo = lo; r.hi = hi; return r; }

/*
 * mul64 -- the full 128-bit product of two 64-bit words.
 *
 * The low word is the wrapped product a * b, the high word mulhi(a, b).
 * Used by mmul2 only.
 *
 * Inputs:
 *   a, b     any 64-bit values
 * Outputs:
 *   a * b exactly (at most (2^64 - 1)^2).
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure.
 */
static inline u128 mul64(ulong a, ulong b) { return mk(a * b, mulhi(a, b)); }

/*
 * add64 -- a u128 plus a 64-bit word.
 *
 * The low words add with wraparound; the sum wrapped (a carry) exactly when
 * it came out below b, and then 1 goes into the high word.
 *
 * Inputs:
 *   a        a u128
 *   b        a 64-bit word
 * Outputs:
 *   a + b mod 2^128.
 * Side effects:
 *   None.
 * Failure modes:
 *   A carry out of the high word is lost.  No caller produces one: mmul2's
 *   sums stay below 2^128, and the kernels' base + offset + member offset
 *   stays below 2^82.
 * Thread safety:
 *   Pure.
 */
static inline u128 add64(u128 a, ulong b)
{
    u128 r;
    r.lo = a.lo + b;
    r.hi = a.hi + (r.lo < b ? 1ul : 0ul);
    return r;
}

/*
 * sub128 -- the difference of two u128s.
 *
 * The low words subtract with wraparound, borrowing 1 from the high word
 * when a.lo < b.lo.
 *
 * Inputs:
 *   a, b     u128s
 * Outputs:
 *   a - b mod 2^128: the true difference when a >= b.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.  When a < b the result wraps, which mmul2's last step relies on
 *   (a 129-bit t, whose top bit is dropped, minus n).
 * Thread safety:
 *   Pure.
 */
static inline u128 sub128(u128 a, u128 b)
{
    u128 r;
    r.lo = a.lo - b.lo;
    r.hi = a.hi - b.hi - (a.lo < b.lo ? 1ul : 0ul);
    return r;
}

/*
 * ge128 -- whether a >= b, for u128s.
 *
 * Inputs:
 *   a, b     u128s
 * Outputs:
 *   true iff a >= b, comparing the high words first.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure.
 */
static inline bool ge128(u128 a, u128 b) { return a.hi > b.hi || (a.hi == b.hi && a.lo >= b.lo); }

/*
 * eq128 -- whether a == b, for u128s.
 *
 * Inputs:
 *   a, b     u128s
 * Outputs:
 *   true iff both words are equal.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure.
 */
static inline bool eq128(u128 a, u128 b) { return a.hi == b.hi && a.lo == b.lo; }

/*
 * top128 -- the index of the highest set bit of a u128.
 *
 * Inputs:
 *   x        a u128, not 0
 * Outputs:
 *   0..127: 127 - clz(hi) if hi is nonzero, else 63 - clz(lo).
 * Side effects:
 *   None.
 * Failure modes:
 *   x = 0 gives -1 (clz of a zero word is 64); the callers (r128mod,
 *   sprp2w) pass n > 2 and d >= 1.
 * Thread safety:
 *   Pure.
 */
static inline int top128(u128 x) { return x.hi ? 127 - (int)clz(x.hi) : 63 - (int)clz(x.lo); }

/*
 * addmod2 -- modular addition on u128s.
 *
 * a + b mod n, for a, b < n < 2^127.  Rather than form a + b and compare it
 * with n, it compares a with y = n - b: a >= y exactly when a + b >= n, and
 * then a - y = a + b - n.  Otherwise a + b < n needs no reduction (and
 * cannot overflow, as n < 2^127).  Used by r128mod and sprp2w.
 *
 * Inputs:
 *   a, b     addends, each below n
 *   n        the modulus, below 2^127
 * Outputs:
 *   (a + b) mod n, below n.
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: with a or b >= n the result may not be reduced.
 * Thread safety:
 *   Pure.
 */
static inline u128 addmod2(u128 a, u128 b, u128 n)
{
    u128 y = sub128(n, b);
    if (ge128(a, y))
        return sub128(a, y);
    u128 r;
    r.lo = a.lo + b.lo;
    r.hi = a.hi + b.hi + (r.lo < a.lo ? 1ul : 0ul);
    return r;
}

/*
 * mmul2 -- two-word Montgomery product, as in gapsieve.c.
 *
 * Montgomery product a*b/2^128 mod n: gapsieve.c's mmul2 (CIOS, two words),
 * with MSL's u128 pairs in place of the CPU's unsigned __int128.  Each of
 * the two passes adds one word of a*b (a*b0, then a*b1) into the running
 * total t = t2:t1:t0, then adds the multiple m*n of n that clears t's low
 * word, and drops that word (a division by 2^64).  Each step is a 64x64-bit
 * product plus at most two 64-bit words, at most (2^64 - 1)^2 + 2(2^64 - 1)
 * = 2^128 - 1, so it fits in a u128, whose high word is the carry into the
 * next step.  Used only by sprp2w.
 *
 * Inputs:
 *   a, b     factors in Montgomery form, each below n
 *   n        odd modulus, below 2^127
 *   ninv     -n^-1 mod 2^64
 * Outputs:
 *   a * b * 2^-128 mod n, below n.
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: outside these bounds the result is wrong.
 * Thread safety:
 *   Pure.
 */
static inline u128 mmul2(u128 a, u128 b, u128 n, ulong ninv)
{
    u128 c = mul64(a.lo, b.lo);                     /* t = a*b0 */
    ulong t0 = c.lo;
    c = add64(mul64(a.hi, b.lo), c.hi);
    ulong t1 = c.lo, t2 = c.hi;
    /* m*n.lo + t0 is 0 mod 2^64 by the choice of m, so only its carry,
       c.hi, moves on; every later word lands one place lower */
    ulong m = t0 * ninv;                            /* t = (t + m*n) / 2^64 */
    c = add64(mul64(m, n.lo), t0);
    c = add64(add64(mul64(m, n.hi), t1), c.hi);
    t0 = c.lo;
    c = add64(mk(c.hi, 0), t2);
    t1 = c.lo;
    t2 = c.hi;

    c = add64(mul64(a.lo, b.hi), t0);               /* t += a*b1 */
    t0 = c.lo;
    c = add64(add64(mul64(a.hi, b.hi), t1), c.hi);
    t1 = c.lo;
    c = add64(mk(c.hi, 0), t2);
    t2 = c.lo;
    m = t0 * ninv;                                  /* t = (t + m*n) / 2^64 */
    c = add64(mul64(m, n.lo), t0);
    c = add64(add64(mul64(m, n.hi), t1), c.hi);
    t0 = c.lo;
    c = add64(mk(c.hi, 0), t2);
    t1 = c.lo;
    t2 = c.hi;

    /* t < 2n, in 129 bits (t2 is the top one): one subtraction of n, done
       mod 2^128 when t2 is set, leaves it below n */
    u128 t = mk(t0, t1);
    return (t2 != 0 || ge128(t, n)) ? sub128(t, n) : t;
}

/*
 * r128mod -- 2^128 mod n, the Montgomery form of 1 for R = 2^128.
 *
 * 2^128 mod n by doubling up from n's top bit: no FP64 here (the CPU's
 * mont_one2 estimates the quotient in double precision instead).  With b
 * the index of n's top bit, x starts at 2^b, which is below n because odd
 * n > 2 is no power of two, and 128 - b modular doublings take it to
 * 2^128 mod n.  Used only by sprp2w.
 *
 * Inputs:
 *   n        odd modulus, 2 < n < 2^127
 * Outputs:
 *   2^128 mod n, below n.
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: a power of two or n >= 2^127 gives a wrong result.
 * Thread safety:
 *   Pure.
 */
static inline u128 r128mod(u128 n)
{
    int b = top128(n);
    u128 x = b >= 64 ? mk(0, 1ul << (b - 64)) : mk(1ul << b, 0);
    for (int i = b; i < 128; i++)
        x = addmod2(x, x, n);
    return x;
}

/*
 * sprp2w -- base-2 strong probable-prime test in two 64-bit words.
 *
 * gapsieve.c's sprp2w: base-2 strong probable-prime test, odd n > 2.  No
 * kernel calls it: it stays as the reference sprp3 was checked against (see
 * the header).  The method is sprp3's, with
 * R = 2^128 and every value fully reduced: write n - 1 = d * 2^s with d
 * odd; compute 2^d mod n left to right, where "multiply by the base" is a
 * modular doubling; n passes if 2^d = 1 or -1, or 2^(d * 2^i) = -1 for
 * some 0 < i < s.
 *
 * Inputs:
 *   n        odd, 2 < n < 2^127 (addmod2's and mmul2's bound)
 * Outputs:
 *   true if n is a base-2 strong probable prime; false proves n composite.
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: even n, n <= 2 or n >= 2^127 give wrong answers.
 * Thread safety:
 *   Pure.
 */
static inline bool sprp2w(u128 n)
{
    /* Newton's iteration for n^-1 mod 2^64: inv = n is right to 3 bits
       (n * n = 1 mod 8 for odd n), and each step doubles the correct bits:
       6, 12, 24, 48, 96 >= 64.  ninv = -n^-1 mod 2^64 */
    ulong n0 = n.lo, inv = n0;
    for (int i = 0; i < 5; i++)
        inv *= 2 - n0 * inv;
    ulong ninv = 0 - inv;
    u128 one = r128mod(n);
    u128 nm1 = sub128(n, one);
    /* n - 1 = d * 2^s, d odd; the shift avoids shifting by 64 at s = 0 */
    u128 d = sub128(n, mk(1, 0));
    int s = d.lo ? (int)ctz(d.lo) : 64 + (int)ctz(d.hi);
    d = s >= 64 ? mk(d.hi >> (s - 64), 0)
                : mk((d.lo >> s) | (s ? d.hi << (64 - s) : 0), d.hi >> s);
    /* r = 2 = 2^1 covers d's top bit; then, bit by bit down, square, and
       double where the bit is set */
    int b = top128(d);
    u128 r = addmod2(one, one, n);                  /* 2 */
    while (--b >= 0) {
        r = mmul2(r, r, n, ninv);
        ulong bit = b >= 64 ? (d.hi >> (b - 64)) & 1 : (d.lo >> b) & 1;
        u128 dbl = addmod2(r, r, n);
        r = bit ? dbl : r;                          /* a select, not a branch */
    }
    if (eq128(r, one) || eq128(r, nm1))
        return true;
    while (--s > 0) {
        r = mmul2(r, r, n, ninv);
        if (eq128(r, nm1))
            return true;
    }
    return false;
}

/*
 * The same test in three 32-bit limbs, which the kernels use.  Apple GPUs
 * multiply 32 bits at a time, so each 64-bit product above costs several
 * multiplies; limbs of 32 bits, with 64-bit sums that cannot overflow,
 * need about half as many instructions.  With R = 2^96 and n < 2^94,
 * Montgomery products of values below 2n stay below 2n, so they are
 * reduced only for the final comparisons.  Every number tested is below
 * 2^82 (PSI13 in gapsieve.c).
 *
 * struct u96 -- an unsigned 96-bit number in three 32-bit limbs, least
 * significant first: the value is l0 + l1 * 2^32 + l2 * 2^64.
 */
struct u96 { uint l0, l1, l2; };

/*
 * to96 -- the low 96 bits of a u128, as limbs.
 *
 * Inputs:
 *   x        a u128; only values below 2^96 convert exactly
 * Outputs:
 *   x mod 2^96: l0, l1 = x.lo's halves, l2 = x.hi's low half.
 * Side effects:
 *   None.
 * Failure modes:
 *   Bits 96..127 are dropped without notice; the kernels pass numbers
 *   below 2^82.
 * Thread safety:
 *   Pure.
 */
static inline u96 to96(u128 x)
{
    u96 r;
    r.l0 = (uint)x.lo;
    r.l1 = (uint)(x.lo >> 32);
    r.l2 = (uint)x.hi;
    return r;
}

/*
 * add96 -- the sum of two u96s.
 *
 * Limb by limb, low first, each sum taken in 64 bits so that its high half
 * is the carry into the next limb.
 *
 * Inputs:
 *   a, b     u96s
 * Outputs:
 *   a + b mod 2^96.
 * Side effects:
 *   None.
 * Failure modes:
 *   A carry out of l2 is lost.  sprp3 never makes one: its sums stay below
 *   4n < 2^96.
 * Thread safety:
 *   Pure.
 */
static inline u96 add96(u96 a, u96 b)
{
    u96 r;
    ulong c = (ulong)a.l0 + b.l0;
    r.l0 = (uint)c;
    c = (ulong)a.l1 + b.l1 + (c >> 32);
    r.l1 = (uint)c;
    r.l2 = a.l2 + b.l2 + (uint)(c >> 32);
    return r;
}

/*
 * sub96 -- the difference of two u96s.
 *
 * Limb by limb, low first, each difference taken in 64 bits.  A limb
 * difference less a borrow lies in -2^32 .. 2^32 - 1, so it is negative
 * exactly when the 64-bit result wraps, which sets bit 63: c >> 63 is the
 * borrow into the next limb.
 *
 * Inputs:
 *   a, b     u96s
 * Outputs:
 *   a - b mod 2^96: the true difference when a >= b.
 * Side effects:
 *   None.
 * Failure modes:
 *   None: sprp3 subtracts only from values at least as large.
 * Thread safety:
 *   Pure.
 */
static inline u96 sub96(u96 a, u96 b)
{
    u96 r;
    ulong c = (ulong)a.l0 - b.l0;
    r.l0 = (uint)c;
    c = (ulong)a.l1 - b.l1 - (c >> 63);
    r.l1 = (uint)c;
    r.l2 = a.l2 - b.l2 - (uint)(c >> 63);
    return r;
}

/*
 * ge96 -- whether a >= b, for u96s.
 *
 * Inputs:
 *   a, b     u96s
 * Outputs:
 *   true iff a >= b, comparing from the top limb down.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure.
 */
static inline bool ge96(u96 a, u96 b)
{
    if (a.l2 != b.l2)
        return a.l2 > b.l2;
    if (a.l1 != b.l1)
        return a.l1 > b.l1;
    return a.l0 >= b.l0;
}

/*
 * eq96 -- whether a == b, for u96s.
 *
 * Inputs:
 *   a, b     u96s
 * Outputs:
 *   true iff all three limbs are equal; only fully reduced values compare
 *   meaningfully, which is why sprp3 reduces before comparing.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Pure.
 */
static inline bool eq96(u96 a, u96 b) { return a.l0 == b.l0 && a.l1 == b.l1 && a.l2 == b.l2; }

/*
 * mmul3 -- three-limb Montgomery product with lazy reduction.
 *
 * a*b/2^96 mod n, less than 2n, for a, b < 2n (CIOS, three limbs).  Each
 * pass i adds a * b[i] into the running total t = t4:t3:t2:t1:t0, then
 * adds m*n, where m = t0 * ninv mod 2^32 makes t0 + m*n.l0 = 0 mod 2^32,
 * and drops the zero limb (a division by 2^32).  Every 64-bit step is a
 * 32x32-bit product plus at most two 32-bit limbs, at most
 * (2^32 - 1)^2 + 2(2^32 - 1) = 2^64 - 1, so none overflows, and its high
 * half is the carry into the next limb.
 *
 * Why the result stays below 2n: after each pass t < a + n (true at the
 * start, and (t + a*b[i] + m*n) / 2^32 < (a + n) * 2^32 / 2^32), so in the
 * end t = (a*b + M*n) / 2^96 with M < 2^96 is below a*b / 2^96 + n, and
 * a*b < 4n^2 <= n * 2^96 when n < 2^94.  So no final subtraction is
 * needed while values are kept below 2n.  After every pass t < a + n < 3n
 * < 2^96, so t3 is then 0; within a pass t < (a + n) * 2^32 < 2^128, so t4
 * is always 0.
 *
 * Inputs:
 *   a, b     factors in Montgomery form, each below 2n (not fully reduced)
 *   n        odd modulus, below 2^94
 *   ninv     -n^-1 mod 2^32
 * Outputs:
 *   a * b * 2^-96 mod n, as a value below 2n (not necessarily below n).
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: for n >= 2^94 or inputs >= 2n the bound fails and the
 *   result can be wrong (t3, which is not returned, may be nonzero).
 * Thread safety:
 *   Pure.
 */
static inline u96 mmul3(u96 a, u96 b, u96 n, uint ninv)
{
    uint t0 = 0, t1 = 0, t2 = 0, t3 = 0;
    uint bl[3] = { b.l0, b.l1, b.l2 };
    for (int i = 0; i < 3; i++) {
        uint bi = bl[i];
        ulong x = (ulong)a.l0 * bi + t0;            /* t += a*b[i] */
        t0 = (uint)x;
        x = (ulong)a.l1 * bi + t1 + (x >> 32);
        t1 = (uint)x;
        x = (ulong)a.l2 * bi + t2 + (x >> 32);
        t2 = (uint)x;
        x = (ulong)t3 + (x >> 32);
        t3 = (uint)x;
        uint t4 = (uint)(x >> 32);
        /* m*n.l0 + t0 is 0 mod 2^32, so the first x keeps only its carry;
           each later limb is stored one place lower (t1 into t0, ...) */
        uint m = t0 * ninv;                         /* t = (t + m*n) / 2^32 */
        x = (ulong)m * n.l0 + t0;
        x = (ulong)m * n.l1 + t1 + (x >> 32);
        t0 = (uint)x;
        x = (ulong)m * n.l2 + t2 + (x >> 32);
        t1 = (uint)x;
        x = (ulong)t3 + (x >> 32);
        t2 = (uint)x;
        t3 = t4 + (uint)(x >> 32);
    }
    u96 r;                                          /* t3 is 0 here */
    r.l0 = t0;
    r.l1 = t1;
    r.l2 = t2;
    return r;
}

/*
 * sprp3 -- base-2 strong probable-prime test in three 32-bit limbs.
 *
 * The GPU's screen, called by pass_kernel and tail_kernel for every member
 * they test.  Write n - 1 = d * 2^s with d odd.  n passes if 2^d = 1 or -1
 * (mod n), or 2^(d * 2^i) = -1 for some 0 < i < s; a prime always passes,
 * so a failure proves n composite.  The work is in Montgomery form with
 * R = 2^96: "one" is R mod n, found by doubling (Apple GPUs have no FP64
 * for the CPU's estimate, and nothing here divides).  2^d is computed left
 * to right over d's bits, starting from 2 for the top bit, and the base
 * being 2, "multiply by the base" is a modular doubling, so no R^2 mod n
 * is needed.  Values stay below 2n between steps (see mmul3) and are
 * reduced below n only to be compared.  It mirrors gapsieve.c's sprp2 and
 * sprp2w and gave the same answers as the CPU's two-word test on 18.9
 * million numbers up to 2^93 (README_SIEVE.md).
 *
 * Inputs:
 *   n        odd, 2 < n < 2^94; the kernels pass members below 2^82
 * Outputs:
 *   true if n is a base-2 strong probable prime; false proves n composite.
 * Side effects:
 *   None.
 * Failure modes:
 *   None detected: even n (no inverse mod 2^32), n <= 2 or n >= 2^94 give
 *   wrong answers, which could drop a real chain; the host keeps every
 *   number odd, above the sieve depth and below PSI13.
 * Thread safety:
 *   Pure.  Its loops run as many times as n's bits require, so the lanes
 *   of a SIMD group testing different n may wait for each other.
 */
static inline bool sprp3(u96 n)
{
    /* Newton's iteration: inv = n is right to 3 bits (n * n = 1 mod 8 for
       odd n), and each step doubles the correct bits: 6, 12, 24, 48 >= 32.
       ninv = -n^-1 mod 2^32, the constant mmul3 needs */
    uint inv = n.l0;                                /* n^-1 mod 2^32 */
    for (int i = 0; i < 4; i++)
        inv *= 2 - n.l0 * inv;
    uint ninv = 0 - inv;
    /* one = 2^96 mod n, fully reduced: start from 2^top, n's top bit, which
       is below n (odd n > 2 is no power of two), and double 96 - top times,
       subtracting n whenever the value reaches n; it stays below 2n < 2^95,
       so add96 never overflows */
    int top = n.l2 ? 95 - (int)clz(n.l2) : n.l1 ? 63 - (int)clz(n.l1)
                                                : 31 - (int)clz(n.l0);
    u96 one = { 0, 0, 0 };                          /* 2^96 mod n, by doubling */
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
    /* nm1 = n - one = -R mod n, fully reduced since 0 < one < n; n2 = 2n
       is the bound the lazily reduced values are kept under */
    u96 nm1 = sub96(n, one);                        /* Montgomery form of -1 */
    u96 n2 = add96(n, n);

    /* n is odd, so n - 1 is n with bit 0 cleared.  s counts its trailing
       zero bits (n - 1 >= 2, so some limb is nonzero), and d = (n - 1) >> s
       goes into dlo (bits 0..63) and dhi (bits 64..95); dlo is computed
       from dhi before dhi shifts, and at s = 0 dhi is not shifted left by
       64.  b is the index of d's top bit */
    u96 d = n;                                      /* n - 1 = d * 2^s */
    d.l0 &= ~1u;
    int s = d.l0 ? (int)ctz(d.l0) : d.l1 ? 32 + (int)ctz(d.l1) : 64 + (int)ctz(d.l2);
    ulong dlo = ((ulong)d.l1 << 32 | d.l0), dhi = d.l2;
    dlo = s >= 64 ? dhi >> (s - 64) : (dlo >> s) | (s ? dhi << (64 - s) : 0ul);
    dhi = s >= 64 ? 0 : dhi >> s;
    int b = dhi ? 127 - (int)clz(dhi) : 63 - (int)clz(dlo);

    /* 2^d, left to right: r = 2 = 2^1 accounts for the top bit; for each
       lower bit, square, then double if the bit is set.  A doubled value
       below 4n is brought below 2n by subtracting 2n, which leaves it the
       same mod n, so r < 2n holds throughout */
    u96 r = add96(one, one);                        /* 2, below 2n */
    while (--b >= 0) {
        r = mmul3(r, r, n, ninv);
        ulong bit = b >= 64 ? (dhi >> (b - 64)) & 1 : (dlo >> b) & 1;
        u96 dbl = add96(r, r);
        if (ge96(dbl, n2))
            dbl = sub96(dbl, n2);
        r = bit ? dbl : r;                          /* a select, not a branch */
    }
    /* reduce below n, as one and nm1 are, then 2^d = 1 or -1 passes */
    if (ge96(r, n))
        r = sub96(r, n);
    if (eq96(r, one) || eq96(r, nm1))
        return true;
    /* square up to s - 1 more times: 2^(d * 2^i) = -1 passes; if -1 never
       appears, n is composite */
    while (--s > 0) {
        r = mmul3(r, r, n, ninv);
        if (ge96(r, n))
            r = sub96(r, n);
        if (eq96(r, nm1))
            return true;
    }
    return false;
}

/*
 * struct segparams -- one unit of one shape: gpu_params in gapsieve_gpu.m.
 *
 * gpu_encode fills one per shape the unit needs and binds it as buffer 0 of
 * roffs_kernel, sieve_kernel, pass_kernel and tail_kernel (prep_kernel does
 * not use it).  Its layout must match struct gpu_params field for field:
 * four 64-bit fields, then ten 32-bit ones, 72 bytes with no hidden
 * padding.  Field by field:
 *
 *   base_lo, base_hi   the unit's base (its first segment's start), low and
 *                      high 64 bits
 *   lim                the largest offset from the base a listed candidate
 *                      may have: min(g_hi - base, nseg * segsize - 1), so
 *                      no head passes --end
 *   segsize            a segment's length, KBLOCKS * W; segment sg of the
 *                      unit starts at offset sg * segsize
 *   W                  the wheel modulus (below 3e7)
 *   bmodW              base mod W; class r's first candidate is at offset
 *                      (r - bmodW) mod W from every segment's start
 *   A                  the shape's number of classes
 *   ngroups            pattern groups
 *   nps                sieve primes (all of them pre-sieved): the length
 *                      of each of bq's rows
 *   k                  the chain length; no kernel reads it
 *   cap                capacity of each candidate list
 *   nseg               segments in the unit; no kernel reads it (the
 *                      grid's third dimension carries it)
 *   dense              pattern groups sieved before compacting (1 ..
 *                      ngroups)
 *   pad                0; brings the 32-bit fields to an even number
 */
struct segparams {
    ulong base_lo, base_hi;     /* the unit's start */
    ulong lim;                  /* the largest candidate offset in range */
    ulong segsize;              /* a unit is nseg segments of this length */
    uint W, bmodW, A, ngroups, nps, k;
    uint cap;                   /* capacity of each candidate list */
    uint nseg;
    uint dense, pad;            /* pattern groups sieved before compacting */
};

/*
 * roffs_kernel -- where each class reads each pattern, per segment.
 *
 * one thread per (group, class, segment): class_bitmap's R, where the class
 * starts; bq holds each segment's base mod each prime.  Candidate k of
 * class j in segment sg is p = segbase + s0 + k*W, and bit k of the class
 * is bit R + k of group gi's pattern, where R is the CRT combination of
 * r_q = W^-1 (segbase + s0) mod q over the group's primes (see
 * presieve_init in gapsieve.c for the derivation).  The first kernel of
 * every unit and shape; sieve_kernel reads its output.
 *
 * Launch (gpu_encode): dispatchThreads over ngroups x A x nseg threads, in
 * threadgroups ngroups wide and max(256 / ngroups, 1) tall; thread
 * (gi, j, sg) handles pattern group gi, class j and segment sg of the
 * unit.  dispatchThreads launches exactly that grid, so the bounds check
 * below only guards against a larger one.
 *
 * Inputs:
 *   sp       buffer 0, the unit's segparams: W, bmodW, A, ngroups, nps
 *   res      buffer 1, the shape's A residues mod W
 *   bq       buffer 2, nseg x nps: [sg * nps + i] = segment sg's base mod
 *            q[i]
 *   q        buffer 3, the sieve primes
 *   qinv     buffer 4, W^-1 mod q[i]
 *   crt      buffer 5, q[i]'s CRT coefficient in its group: 1 mod q[i],
 *            0 mod the group's other primes, below P
 *   ginfo    buffer 6, per group: x = P, y = first, z = n (the primes
 *            q[first .. first+n), whose product is P), w = word offset
 * Outputs:
 *   roff     buffer 7, [(sg * A + j) * ngroups + gi] = R, below P
 *   order    buffer 8, g_bOrder or the slot's own word: thread (0, 0, 0)
 *            writes 1 so that Metal orders the unit behind the last one
 *            that wrote the same buffer (see gpu_encode); nobody reads it
 * Side effects:
 *   None beyond the outputs.
 * Failure modes:
 *   None detected.  R stays exact: every term is below q * P < 2^40 (P is
 *   at most 2^24, and q < 2^16), and a group holds at most five primes.
 * Thread safety:
 *   Threads write disjoint roff entries; only thread (0, 0, 0) writes
 *   order, and the value written does not matter.
 */
kernel void roffs_kernel(constant segparams &sp [[buffer(0)]],
                         device const uint *res [[buffer(1)]],
                         device const uint *bq [[buffer(2)]],
                         device const uint *q [[buffer(3)]],
                         device const uint *qinv [[buffer(4)]],
                         device const uint *crt [[buffer(5)]],
                         device const uint4 *ginfo [[buffer(6)]],   /* P, first, n, word offset */
                         device uint *roff [[buffer(7)]],
                         device uint *order [[buffer(8)]],
                         uint3 id [[thread_position_in_grid]])
{
    uint gi = id.x, j = id.y, sg = id.z;
    if (gi == 0 && j == 0 && sg == 0)
        order[0] = 1;           /* see gpu_encode */
    if (gi >= sp.ngroups || j >= sp.A)
        return;
    /* s0 = (r - base) mod W: class j's first candidate, as an offset from
       the unit's base and from every segment's start, since a segment is
       a whole number of wheel turns */
    uint r = res[j];
    uint s0 = r >= sp.bmodW ? r - sp.bmodW : r + sp.W - sp.bmodW;
    uint4 g = ginfo[gi];
    device const uint *b = bq + sg * sp.nps;
    /* as class_bitmap: t = (segment base + s0) mod q, r_q = W^-1 t mod q,
       and R = sum of r_q * crt[i] (mod P), the CRT combination */
    ulong R = 0;
    for (uint i = g.y; i < g.y + g.z; i++) {
        uint qq = q[i];
        uint t = b[i] + s0 % qq;
        if (t >= qq)
            t -= qq;
        R += (ulong)((ulong)qinv[i] * t % qq) * crt[i];
    }
    roff[(sg * sp.A + j) * sp.ngroups + gi] = (uint)(R % g.x);
}

/*
 * sieve_kernel's launch shape.  Its threadgroup arrays are sized from
 * these, and gpu_encode hard-codes the matching launch: KBLOCKS / 32 / 4
 * threads per class and segment, in threadgroups of 256.  Change them
 * together.
 *
 *   WPT   32-bit words per thread in phase one: 4, so a thread covers 128
 *         candidates and a threadgroup TPG * WPT = 1024 words (32768
 *         candidates), a quarter of a class's KBLOCKS-bit bitmap
 *   TPG   threads per threadgroup; phase two strides by it
 */
#define WPT 4                   /* 32-bit words per thread, first phase */
#define TPG 256                 /* threads per threadgroup: 1024 words */

/*
 * sieve_kernel -- sieve the classes and list the candidates that survive.
 *
 * One threadgroup per 1024 words of one class of one segment.  Phase one:
 * each thread ANDs the first sp.dense rotated patterns into its WPT words,
 * 32 bits at a time (Apple GPUs are 32-bit machines).  The first patterns
 * hold the smallest primes and strike the most: after three, about 90% of
 * words are already zero.  So the words still standing are gathered in
 * threadgroup memory, and phase two gives each of them one thread for the
 * remaining patterns, with no lane left idle on a zero word.  Surviving
 * candidates go on the list as offsets from the unit's base; the count
 * keeps rising past cap so the host can see an overflow.
 *
 * Bit b of 32-bit word w of a class's bitmap is candidate k = 32w + b, the
 * number p = segbase + s0 + k*W (segbase the segment's start, s0 the
 * class's offset in it); it is set when no member p + offs[m] has a factor
 * among the pattern primes,
 * exactly as class_bitmap computes it on the CPU (which has no strike
 * stage either when, as the GPU requires, every sieve prime is in a
 * pattern).
 *
 * Launch (gpu_encode): dispatchThreads over (KBLOCKS / 128) x A x nseg
 * threads, that is 1024 per class and segment, in threadgroups of TPG x 1
 * x 1; thread id.x covers words WPT * id.x .. WPT * id.x + 3 of class id.y
 * in segment id.z, and lid = id.x mod TPG.  The grid is exact (1024 is a
 * multiple of TPG), so every thread of a threadgroup exists and reaches
 * both barriers.
 *
 * Inputs:
 *   sp       buffer 0: dense, ngroups, A, segsize, W, bmodW, lim, cap
 *   res      buffer 1, the shape's residues mod W
 *   pat32    buffer 2, the shape's patterns as 32-bit words
 *   ginfo    buffer 3, per group: .w = the pattern's offset in 64-bit words
 *   roff     buffer 4, from roffs_kernel
 *   count    buffer 6, the list's count, zeroed by the host
 * Outputs:
 *   cand     buffer 5, list 0: the offsets from the unit's base of the
 *            candidates at or below sp.lim, in no particular order, the
 *            first cap of them
 *   count    buffer 6: how many there were, even beyond cap
 * Side effects:
 *   Threadgroup memory: tw, tv (TPG * WPT words each) and tn.
 * Failure modes:
 *   A list overflow drops every candidate past cap, and count > cap tells
 *   the host (prep_kernel saves it in stat).  Nothing else is checked: the
 *   host must launch threadgroups of exactly TPG threads, and every word
 *   read lies within KBLOCKS + 31 bits past the pattern's period, inside
 *   the KBLOCKS + 128 the host provides.
 * Thread safety:
 *   The first barrier makes lid 0's reset of tn visible before any SIMD
 *   group adds to it; the second makes every thread's gathered words, and
 *   tn's final value, visible to all for phase two.  The gather needs
 *   every lane of each SIMD group active at the prefix sum, which holds
 *   since no thread returns early.  The global count is a relaxed atomic:
 *   only the uniqueness of the indices matters, and the next dispatch sees
 *   the list after the host's buffer barrier.
 */
kernel void sieve_kernel(constant segparams &sp [[buffer(0)]],
                         device const uint *res [[buffer(1)]],
                         device const uint *pat32 [[buffer(2)]],
                         device const uint4 *ginfo [[buffer(3)]],
                         device const uint *roff [[buffer(4)]],
                         device ulong *cand [[buffer(5)]],
                         device atomic_uint *count [[buffer(6)]],
                         uint3 id [[thread_position_in_grid]],
                         uint lid [[thread_index_in_threadgroup]])
{
    /* the gathered words: tw[i] is a word's index in the class bitmap and
       tv[i] its bits after phase one; tn counts them.  A thread adds at
       most WPT, so TPG * WPT entries always suffice */
    threadgroup uint tw[TPG * WPT], tv[TPG * WPT];
    threadgroup atomic_uint tn;
    uint w0 = id.x * WPT, j = id.y, sg = id.z;  /* the grid is exact */
    if (lid == 0)
        atomic_store_explicit(&tn, 0, memory_order_relaxed);
    /* ro[gi]: where this class of this segment reads group gi's pattern */
    device const uint *ro = roff + (sg * sp.A + j) * sp.ngroups;
    uint acc[WPT];
    for (int t = 0; t < WPT; t++)
        acc[t] = ~0u;
    /*
     * Phase one.  Word w0 + t of the class is pattern bits R + 32(w0 + t)
     * .. + 31, which straddle two 32-bit pattern words: (cur >> sh) |
     * (nxt << (32 - sh)), with sh = R & 31.  (nxt << 1) << (31 - sh) is
     * that left shift, and 0 at sh = 0, avoiding a shift by 32.  ginfo's
     * offsets count 64-bit words, hence 2 * w; word 2i is the low half of
     * 64-bit word i.  Each pattern word is loaded once.
     */
    for (uint gi = 0; gi < sp.dense; gi++) {
        uint R = ro[gi];
        device const uint *src = pat32 + 2 * ginfo[gi].w + (R >> 5) + w0;
        uint sh = R & 31, cur = src[0];
        for (int t = 0; t < WPT; t++) {
            uint nxt = src[t + 1];
            acc[t] &= (cur >> sh) | ((nxt << 1) << (31 - sh));
            cur = nxt;
        }
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    /*
     * The gather.  nz is this thread's count of nonzero words.  Within its
     * SIMD group, the exclusive prefix sum gives each lane its place in the
     * group's block, and the first active lane reserves the whole block
     * (tot entries) with one atomic add on tn.  simd_broadcast_first then
     * hands that lane's at, the block's start, to every lane: the same
     * first lane, the only one where at was set.  Blocks land in whatever
     * order the atomics run, so tw's order varies; nothing depends on it.
     */
    uint nz = 0;                    /* gather: one atomic per SIMD group */
    for (int t = 0; t < WPT; t++)
        nz += acc[t] != 0;
    uint k = simd_prefix_exclusive_sum(nz), tot = simd_sum(nz), at = 0;
    if (simd_is_first() && tot)
        at = atomic_fetch_add_explicit(&tn, tot, memory_order_relaxed);
    k += simd_broadcast_first(at);
    for (int t = 0; t < WPT; t++)
        if (acc[t]) {
            tw[k] = w0 + t;
            tv[k++] = acc[t];
        }
    threadgroup_barrier(mem_flags::mem_threadgroup);

    /* phase two: n words survive phase one (about a tenth of the 1024,
       with three dense groups); s0 = this class's first candidate in
       segment sg, as an offset from the unit's base: the segment's start
       plus (r - base) mod W */
    uint n = atomic_load_explicit(&tn, memory_order_relaxed);
    uint r = res[j];
    ulong s0 = (ulong)sg * sp.segsize +
               (r >= sp.bmodW ? r - sp.bmodW : r + sp.W - sp.bmodW);
    /* thread lid takes words lid, lid + TPG, ...: the busy lanes are the
       lowest, so SIMD groups are mostly all busy or all idle.  The other
       patterns are ANDed in as in phase one, stopping once a word is 0 */
    for (uint i = lid; i < n; i += TPG) {
        uint w = tw[i], a = tv[i];
        for (uint gi = sp.dense; gi < sp.ngroups && a; gi++) {
            uint R = ro[gi];
            device const uint *src = pat32 + 2 * ginfo[gi].w + (R >> 5) + w;
            uint sh = R & 31;
            a &= (src[0] >> sh) | ((src[1] << 1) << (31 - sh));
        }
        /* each set bit, lowest first (a &= a - 1 clears it), is candidate
           k = 32w + ctz(a): the offset s0 + k*W.  Those past lim (beyond
           --end) are skipped; the rest all count, but only the first cap
           are stored */
        for (; a; a &= a - 1) {
            ulong off = s0 + (ulong)(w * 32 + ctz(a)) * sp.W;
            if (off <= sp.lim) {
                uint idx = atomic_fetch_add_explicit(count, 1, memory_order_relaxed);
                if (idx < sp.cap)
                    cand[idx] = off;
            }
        }
    }
}

/*
 * prep_kernel -- set up one screening round.
 *
 * size the next pass from the last one's count; the first pass also
 * records the sieve's raw count, for the overflow check.  It runs before
 * every pass_kernel and tail_kernel round: the round's thread count comes
 * from args (indirect dispatch), so the GPU sizes each round itself and
 * the unit needs no trip to the host.  The input count is clamped to cap,
 * since past cap the sieve's list holds nothing.
 *
 * Launch (gpu_encode): one thread (a 1 x 1 x 1 grid); i is always 0 and
 * unused.
 *
 * Inputs:
 *   cnt_in   buffer 0, the count of the list the round reads: the sieve's
 *            raw count (possibly above cap) in the first round, then the
 *            last round's output count
 *   cap      buffer 3 (setBytes), each list's capacity
 *   first    buffer 5 (setBytes), 1 for the shape's first round, else 0
 * Outputs:
 *   cnt_out  buffer 1, the count the round will write: set to 0
 *   args     buffer 2, MTLDispatchThreadgroupsIndirectArguments: x = the
 *            threadgroups of 256 threads needed for min(cnt_in, cap)
 *            candidates, at least 1; y = z = 1
 *   stat     buffer 4, first round only: the sieve's raw count, which the
 *            host compares with cap after the unit (gpu_wait)
 *   order    buffer 6, g_bOrder when whole units are ordered, else the
 *            slot's own word: written with 1, never read
 * Side effects:
 *   None beyond the outputs.
 * Failure modes:
 *   None.  An empty list still gets one threadgroup, whose threads all
 *   exit at once.  The 256 must match the threadgroup size of the indirect
 *   dispatch in gpu_encode.
 * Thread safety:
 *   A single thread.  The host puts a buffer memory barrier between this
 *   dispatch and the round, which reads args and the zeroed count.
 */
kernel void prep_kernel(device const uint *cnt_in [[buffer(0)]],
                        device atomic_uint *cnt_out [[buffer(1)]],
                        device uint *args [[buffer(2)]],
                        constant uint &cap [[buffer(3)]],
                        device uint *stat [[buffer(4)]],
                        constant uint &first [[buffer(5)]],
                        device uint *order [[buffer(6)]],
                        uint i [[thread_position_in_grid]])
{
    order[0] = 1;
    uint n = min(cnt_in[0], cap);
    if (first)
        stat[0] = cnt_in[0];
    args[0] = max((n + 255) / 256, 1u);
    args[1] = 1;
    args[2] = 1;
    atomic_store_explicit(cnt_out, 0, memory_order_relaxed);
}

/*
 * pass_kernel -- one screening round: one member of every candidate.
 *
 * one member for every remaining candidate; keep those whose member passes.
 * Candidate i is the offset in[i] from the unit's base; its member is
 * base + offset + moff, tested with sprp3.  The first GPU_SPLIT rounds of
 * a shape use it, members 0, 1, 2, ... in turn: about a fifth of the
 * candidates pass each test (README_SIEVE.md), so the list shrinks fast.
 *
 * Launch (gpu_encode): indirect, with the threadgroups prep_kernel wrote,
 * of 256 threads each; thread i takes candidate i, and the threads past
 * min(cnt_in, cap) return at once.
 *
 * Inputs:
 *   sp       buffer 0: base_lo, base_hi, cap
 *   in       buffer 1, the list the round reads
 *   cnt_in   buffer 2, its count (clamped to cap here)
 *   moff     buffer 5 (setBytes), the member's offset from the head
 * Outputs:
 *   out      buffer 3, the candidates whose member passed, in no
 *            particular order
 *   cnt_out  buffer 4, their count (zeroed by prep_kernel)
 * Side effects:
 *   None beyond the outputs.
 * Failure modes:
 *   None detected.  out cannot overflow: at most min(cnt_in, cap) <= cap
 *   candidates are kept.  sprp3's limits (odd, 2 < n < 2^94) are the
 *   host's to keep.
 * Thread safety:
 *   Each thread reads its own entry; output slots come from a relaxed
 *   atomic, which only has to make them unique.
 */
kernel void pass_kernel(constant segparams &sp [[buffer(0)]],
                        device const ulong *in [[buffer(1)]],
                        device const uint *cnt_in [[buffer(2)]],
                        device ulong *out [[buffer(3)]],
                        device atomic_uint *cnt_out [[buffer(4)]],
                        constant uint &moff [[buffer(5)]],
                        uint i [[thread_position_in_grid]])
{
    if (i >= min(cnt_in[0], sp.cap))
        return;
    ulong off = in[i];
    if (sprp3(to96(add64(add64(mk(sp.base_lo, sp.base_hi), off), moff))))
        out[atomic_fetch_add_explicit(cnt_out, 1, memory_order_relaxed)] = off;
}

/*
 * tail_kernel -- the last screening round: every member left.
 *
 * every member left, for each remaining candidate, stopping at the first
 * that fails: by now few candidates remain, and a round each would cost
 * more in dispatches than the idle lanes cost here.  A candidate whose
 * members all pass is kept; it goes to the CPU for exact proof.
 *
 * Launch (gpu_encode): as pass_kernel's, indirect with 256 threads per
 * threadgroup, thread i for candidate i.  Lanes whose candidate fails
 * early sit idle while the rest of their SIMD group keeps testing.
 *
 * Inputs:
 *   sp       buffer 0: base_lo, base_hi, cap
 *   in       buffer 1, the list the round reads
 *   cnt_in   buffer 2, its count (clamped to cap here)
 *   moffs    buffer 5 (setBytes), the offsets of the members not yet
 *            tested, members GPU_SPLIT .. k - 1 (all k when GPU_SPLIT is 0);
 *            at most 1000 * 4 bytes
 *   nm       buffer 6 (setBytes), how many, at least 1
 * Outputs:
 *   out      buffer 3, the candidates whose members all passed, in no
 *            particular order: the GPU's survivors
 *   cnt_out  buffer 4, their count (zeroed by prep_kernel)
 * Side effects:
 *   None beyond the outputs.
 * Failure modes:
 *   As pass_kernel: out cannot overflow, and sprp3's limits are the
 *   host's to keep.
 * Thread safety:
 *   As pass_kernel.
 */
kernel void tail_kernel(constant segparams &sp [[buffer(0)]],
                        device const ulong *in [[buffer(1)]],
                        device const uint *cnt_in [[buffer(2)]],
                        device ulong *out [[buffer(3)]],
                        device atomic_uint *cnt_out [[buffer(4)]],
                        constant uint *moffs [[buffer(5)]],
                        constant uint &nm [[buffer(6)]],
                        uint i [[thread_position_in_grid]])
{
    if (i >= min(cnt_in[0], sp.cap))
        return;
    ulong off = in[i];
    u128 p = add64(mk(sp.base_lo, sp.base_hi), off);
    for (uint m = 0; m < nm; m++)
        if (!sprp3(to96(add64(p, moffs[m]))))
            return;
    out[atomic_fetch_add_explicit(cnt_out, 1, memory_order_relaxed)] = off;
}
