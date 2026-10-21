// Metal GPU search for strobogrammatic squares n^2 with exactly D digits (OEIS A018848).
//
// The CPU walks r = n mod 10^j depth-first (as in strobsq2.c) down to depth j0 and
// emits one task per surviving node, with exact starting data computed in 256-bit
// binary.  Each GPU thread searches digits j0..jL-1 of n (pure 64-bit integer
// arithmetic for the low digits), then at depth jL enumerates the candidates
// n == r (mod 10^jL) in the top-digit window and tests four more digit pairs:
// the low ones exactly with 32-bit integers, the high ones in float-float.
// Every GPU hit is verified exactly on the CPU.
//
// See strob.metal for the kernels and the notation (D, j0, jL, LL, r, H, q, Q, v).
// In this file the task depth j0 is called `jr`, because <math.h> already declares a
// function j0 (a Bessel function).
//
// PIPELINE
//   rec() -> emit_task() fills a batch of tasks in shared memory; when the batch is
//   full, flush_batch() encodes the two kernels (expand, then leafscan) in one
//   command buffer and commits it.  Two buffer sets are used in turn, so the CPU
//   builds batch k+1 (and checks the hits of batch k-1) while the GPU runs batch k.
//   process_results() waits for a batch, checks its counters, and verifies every hit
//   exactly with base-10^9 arithmetic before printing it.
//
// Usage: strobgpu D [L [leafK [parts index]]]
//   L      levels searched on the GPU per task (default 4)
//   leafK  leaf-size target, as in strobsq2 (default 64)
//   parts index   search only part `index` of `parts` (split at depth 7, as strobsq2)
// Env STROB_VERIFY=P: also count hits whose low/high P digit pairs match exactly
// (testing: every n with at least jL+4 matching pairs must be among the hits).
// Env STROB_LIST (with STROB_VERIFY): also print those hits ("HIT n") on stderr.
//
// Output: "D n n^2" on stdout for each strobogrammatic square; on stderr one line
//   "D=.. part=i/p done j0=.. jL=.. tasks=.. leaves=.. hits=.. found=.. gpu=..s"
//   (gpu = summed GPU busy time; batches overlap, so it can exceed the wall time).
//
// Requirements and limits:
//   - D from 17 to 68 with the default leafK (jL must be 4..16; other D are refused).
//   - macOS with Metal; macOS 15+ for MTLMathModeSafe (older systems fall back to
//     fastMathEnabled = NO).  Fast math must stay off for float-float arithmetic.
//   - Build with make: the kernel source is embedded from strob.metal at build time.
//   - Each command buffer is kept short (one batch, ~0.1 s), well below the macOS GPU
//     watchdog.
//
// Validation (see README.md): for D = 18..56 the number of hits with >= jL+4 matching
// pairs equalled an exact CPU count in every configuration tested (L = 1..5, several
// leafK), e.g. 884608 of 884608 at D = 56.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include "strob_metal.h"   // kernel source, generated from strob.metal by make
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
#define B 1000000000ULL                  /* limb base for exact decimal arithmetic */

// One subtree for the GPU.  Must match struct Task in strob.metal exactly (72 bytes).
typedef struct {
    u64 r0, H0, q0mod, K0;               // n mod 10^j0, floor(r0^2/10^j0), q0 mod 10^12, q-range
    float eh, el, ah, al, ch, cl, a2h, a2l;  // e, A, C, A^2 as float-float (hi, lo)
    uint32_t r0mod1e4, H0mod10;          // r0 mod 10^4, H0 mod 10
} Task;
// Per-batch constants.  Must match struct Params in strob.metal exactly (208 bytes).
typedef struct {
    uint32_t D, j0, L, ntasks, maxhits, maxleaves, pad1, pad2;
    float inv10Lh, inv10Ll, s4h, s4l;    // 10^-L and 10^(L+4) as float-float
    u64 p10[20];                         // 10^i
} Params;
// A GPU survivor: candidate n = r0 + (q0 + q)*10^j0 of task `task` (16 bytes).
typedef struct { uint32_t task, pad; u64 q; } Hit;
typedef struct { u128 q0; } TaskExtra; // CPU-side data needed to rebuild n

/* rot[d] = digit d turned upside down, or -1 when d has no upside-down form. */
static const int rot[10] = {0, 1, -1, -1, -1, -1, 9, -1, 8, 6};
/* D: digits of n^2;  jr: task depth j0;  jL: leaf depth;  L: GPU levels (jL - jr);
   parts/part/splitdepth: optional split of the search;  verifyP: STROB_VERIFY */
static int D, jr, jL, L = 4, parts = 1, part = 0, splitdepth = 7, verifyP = 0;
static double leafK = 64;                /* leaf-size target used to choose jL */
static u128 p10[39];                     /* 10^i exactly, i <= 38 */
static double dp10[80];                  /* 10^i in double (exact up to 10^22) */
static double gpu_seconds;               /* summed GPU busy time of all batches */
static long long nleaves_total;          /* statistics, printed at the end */
static long long nodes, ntasks_total, nhits_total, nfound, nverified, splitctr;

// ---- exact base-10^9 verification ----
//
// Same routines as in strobsq2.c: numbers are 8 limbs in base 10^9, least
// significant first (any value below 10^72).

/*
 * digit - decimal digit p of a limb number.
 * Inputs: s limbs; p position (0 = units, must be < 72).  Output: the digit 0..9.
 * Failure: no bounds check.
 */
static inline int digit(const u64 *s, int p) {
    static const u64 pw[9] = {1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000};
    return (int)((s[p / 9] / pw[p % 9]) % 10);
}
/*
 * tolimbs - 128-bit integer to 8 limbs.  Inputs: any x.  Outputs: l[0..7].
 * Failure: none.
 */
static void tolimbs(u128 x, u64 *l) { for (int k = 0; k < 8; k++) { l[k] = (u64)(x % B); x /= B; } }
/*
 * square - t = n^2 exactly, for n < 10^36 (only n[0..3] are read).
 * Outputs: t[0..7].  Failure: limbs n[4..] are ignored, so n >= 10^36 gives a wrong t.
 */
static void square(const u64 *n, u64 *t) {
    for (int k = 0; k < 8; k++) t[k] = 0;
    for (int a = 0; a < 4; a++) {
        if (!n[a]) continue;
        u64 carry = 0;
        for (int b = 0; b < 4; b++) {
            u64 v = n[a] * n[b] + t[a + b] + carry;
            t[a + b] = v % B; carry = v / B;
        }
        for (int k = a + 4; carry; k++) { u64 v = t[k] + carry; t[k] = v % B; carry = v / B; }
    }
}
/*
 * printlimbs - print a limb number in decimal without leading zeros (stdout).
 */
static void printlimbs(const u64 *l) {
    int i = 7; while (i > 0 && !l[i]) i--;
    printf("%llu", (unsigned long long)l[i]);
    for (i--; i >= 0; i--) printf("%09llu", (unsigned long long)l[i]);
}
/*
 * pairs_ok - exact check of a candidate.
 *
 * Inputs:   nv  the candidate n (< 10^36).
 * Outputs:  n[0..7] = limbs of n, s[0..7] = limbs of n^2 (for printing).
 * Returns:  -1 if n^2 does not have exactly D digits; otherwise the number p of
 *           consecutive digit pairs, from the outside in (positions 0 and D-1,
 *           then 1 and D-2, ...), that match under rotation.  n^2 is strobogrammatic
 *           iff the result exceeds (D-1)/2 (every pair matched).
 * Failure:  none.
 */
// returns number of leading digit pairs (p = 0,1,...) that match, or -1 if not D digits
static int pairs_ok(u128 nv, u64 *n, u64 *s) {
    tolimbs(nv, n);
    square(n, s);
    int top = D - 1, topl = top / 9;
    for (int k = topl + 1; k < 8; k++) if (s[k]) return -1;
    if (s[topl] >= (u64)dp10[(top % 9) + 1]) return -1;
    if (digit(s, top) == 0) return -1;
    int p = 0;
    while (p <= top - p && rot[digit(s, p)] == digit(s, top - p)) p++;
    return p;
}

// ---- 256-bit binary helpers ----
//
// Same routines as in strobsq2.c (see the comments there).

/* Unsigned 256-bit integer, least significant word first. */
typedef struct { u64 w[4]; } u256;
/* P10b[e] = 10^e; exact for e <= 77 (larger entries wrap and are never used). */
static u256 P10b[80];
/*
 * mul256_u64 - *r = a*m mod 2^256 (r may alias a).  Failure: bits beyond 256 are
 * dropped; callers keep products below 10^77.
 */
static void mul256_u64(const u256 *a, u64 m, u256 *r) {
    u128 c = 0;
    for (int k = 0; k < 4; k++) { c += (u128)a->w[k] * m; r->w[k] = (u64)c; c >>= 64; }
}
/*
 * sq128 - *r = x^2 exactly for any 128-bit x.  No failure modes.
 */
static void sq128(u128 x, u256 *r) {
    u64 lo = (u64)x, hi = (u64)(x >> 64);
    u128 ll = (u128)lo * lo, lh = (u128)lo * hi, hh = (u128)hi * hi;
    u128 t = (ll >> 64) + (u64)lh + (u64)lh;
    r->w[0] = (u64)ll;
    r->w[1] = (u64)t;
    u128 t2 = (t >> 64) + (lh >> 64) + (lh >> 64) + (u64)hh;
    r->w[2] = (u64)t2;
    r->w[3] = (u64)((t2 >> 64) + (hh >> 64));
}
/*
 * diff256 - a - b rounded to double (formed exactly, then rounded; relative error
 * < 5e-16, exact when |a - b| < 2^53).  No failure modes.
 */
static double diff256(const u256 *a, const u256 *b) {
    int cmp = 0;
    for (int k = 3; k >= 0 && !cmp; k--) if (a->w[k] != b->w[k]) cmp = a->w[k] > b->w[k] ? 1 : -1;
    if (!cmp) return 0;
    const u256 *x = cmp > 0 ? a : b, *y = cmp > 0 ? b : a;
    u64 d[4], br = 0;
    for (int k = 0; k < 4; k++) {
        u64 xv = x->w[k], yv = y->w[k];
        d[k] = xv - yv - br;
        br = (xv < yv) || (xv - yv < br);
    }
    double r = 0;
    for (int k = 3; k >= 0; k--) r = r * 18446744073709551616.0 + (double)d[k];
    return cmp * r;
}
/*
 * toff - split a double into a float-float pair: hi = (float)x, lo = (float)(x - hi).
 * The pair carries about 48 of the double's 53 bits (enough for the kernel).
 * Failure: |x| beyond float range gives inf; tiny lo parts may round to zero.
 */
static void toff(double x, float *hi, float *lo) { *hi = (float)x; *lo = (float)(x - (double)*hi); }

// ---- GPU batching ----
static id<MTLDevice> dev;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> psoExpand, psoScan;
#define NBUF 2                                /* buffer sets used in turn */
static const uint32_t MAXLEAVES = 1u << 24;   // leaf records per batch (16 bytes each)
static const uint32_t MAXHITS = 1u << 22;     // hits per batch (16 bytes each)
static uint32_t BATCH;                        // tasks per batch: MAXLEAVES / 6^L
static uint32_t maxChildren;                  // 6^L: at most 6 children per node
static id<MTLBuffer> taskBuf[NBUF], hitBuf[NBUF], cntBuf[NBUF], parBuf[NBUF], leafBuf[NBUF], nleafBuf[NBUF];
static TaskExtra *extra[NBUF];                /* full q0 of each task (CPU only) */
static id<MTLCommandBuffer> inflight[NBUF];   /* committed, not yet processed (or nil) */
static uint32_t nInBuf[NBUF];                 /* tasks stored in each buffer set */
static int curBuf = 0;                        /* buffer set being filled */

/*
 * process_results - finish one batch: wait for the GPU, then verify its hits.
 *
 * Inputs:   b  buffer set whose command buffer was committed (inflight[b] != nil).
 * Outputs:  prints "D n n^2" for every hit that is a strobogrammatic square;
 *           updates gpu_seconds, nleaves_total, nhits_total, nfound, nverified;
 *           sets inflight[b] = nil.
 * Method:   n = r0 + (q0 + q)*10^j0 is rebuilt from the task and the hit, then
 *           checked exactly by pairs_ok().  With STROB_VERIFY=P, hits with at least
 *           P matching pairs are also counted (and listed with STROB_LIST).
 * Failure:  exits with status 1 if the command buffer failed (GPU error or watchdog
 *           timeout), or if the leaf or hit buffer overflowed: the batch would then be
 *           incomplete, and a silently incomplete search must never look like a
 *           finished one.
 */
static void process_results(int b) {
    [inflight[b] waitUntilCompleted];
    if (inflight[b].status != MTLCommandBufferStatusCompleted) {
        fprintf(stderr, "GPU error: %s\n", inflight[b].error.localizedDescription.UTF8String); exit(1);
    }
    gpu_seconds += inflight[b].GPUEndTime - inflight[b].GPUStartTime;
    inflight[b] = nil;
    uint32_t nl = *(uint32_t *)nleafBuf[b].contents;
    if (nl > MAXLEAVES) { fprintf(stderr, "leaf buffer overflow (%u)\n", nl); exit(1); }
    nleaves_total += nl;
    uint32_t nh = *(uint32_t *)cntBuf[b].contents;
    if (nh > MAXHITS) { fprintf(stderr, "hit buffer overflow (%u)\n", nh); exit(1); }
    nhits_total += nh;
    Hit *h = (Hit *)hitBuf[b].contents;
    Task *t = (Task *)taskBuf[b].contents;
    for (uint32_t i = 0; i < nh; i++) {
        u128 n = (u128)t[h[i].task].r0 + (extra[b][h[i].task].q0 + h[i].q) * p10[jr];
        u64 nl[8], sl[8];
        int p = pairs_ok(n, nl, sl);
        if (verifyP && p >= verifyP) { nverified++; if (getenv("STROB_LIST")) { fprintf(stderr, "HIT "); u64 *x = nl; int i = 7; while (i > 0 && !x[i]) i--; fprintf(stderr, "%llu", (unsigned long long)x[i]); for (i--; i >= 0; i--) fprintf(stderr, "%09llu", (unsigned long long)x[i]); fprintf(stderr, "\n"); } }
        if (p >= 0 && p > (D - 1) / 2) {
            nfound++;
            printf("%d ", D); printlimbs(nl); printf(" "); printlimbs(sl); printf("\n");
            fflush(stdout);
        }
    }
}

/*
 * flush_batch - send the current batch of tasks to the GPU.
 *
 * Inputs:   the tasks in buffer set curBuf (nInBuf[curBuf] of them; does nothing if 0).
 * Outputs:  one committed command buffer running expand then leafscan on that set;
 *           curBuf moves to the other set, which is first drained with
 *           process_results() if it still has a batch in flight.
 * Notes:    leafscan is dispatched with an upper bound of tasks * 6^L threads
 *           (capped at MAXLEAVES) because the true leaf count is only known on the
 *           GPU; the surplus threads exit at once.  The two encoders run in order,
 *           and Metal's hazard tracking makes leafscan see expand's writes.
 * Failure:  none here; GPU failures are reported by process_results().
 */
static void flush_batch(void) {
    int b = curBuf;
    if (nInBuf[b] == 0) return;
    Params *P = (Params *)parBuf[b].contents;
    P->D = D; P->j0 = jr; P->L = L; P->ntasks = nInBuf[b]; P->maxhits = MAXHITS; P->maxleaves = MAXLEAVES;
    for (int i = 0; i < 20; i++) P->p10[i] = (u64)p10[i];
    toff(1.0 / dp10[L], &P->inv10Lh, &P->inv10Ll);
    toff(dp10[L + 4], &P->s4h, &P->s4l);
    *(uint32_t *)cntBuf[b].contents = 0;
    *(uint32_t *)nleafBuf[b].contents = 0;
    id<MTLCommandBuffer> cb = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:psoExpand];
    [enc setBuffer:taskBuf[b] offset:0 atIndex:0];
    [enc setBuffer:parBuf[b] offset:0 atIndex:1];
    [enc setBuffer:leafBuf[b] offset:0 atIndex:2];
    [enc setBuffer:nleafBuf[b] offset:0 atIndex:3];
    [enc dispatchThreads:MTLSizeMake(nInBuf[b], 1, 1) threadsPerThreadgroup:MTLSizeMake(64, 1, 1)];
    [enc endEncoding];
    enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:psoScan];
    [enc setBuffer:taskBuf[b] offset:0 atIndex:0];
    [enc setBuffer:parBuf[b] offset:0 atIndex:1];
    [enc setBuffer:leafBuf[b] offset:0 atIndex:2];
    [enc setBuffer:nleafBuf[b] offset:0 atIndex:3];
    [enc setBuffer:hitBuf[b] offset:0 atIndex:4];
    [enc setBuffer:cntBuf[b] offset:0 atIndex:5];
    uint64_t nthreads = (uint64_t)nInBuf[b] * maxChildren;   // upper bound on leaves
    if (nthreads > MAXLEAVES) nthreads = MAXLEAVES;
    [enc dispatchThreads:MTLSizeMake(nthreads, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
    [enc endEncoding];
    [cb commit];
    inflight[b] = cb;
    ntasks_total += nInBuf[b];
    // switch to the other buffer, draining it first
    curBuf = (b + 1) % NBUF;
    if (inflight[curBuf]) process_results(curBuf);
    nInBuf[curBuf] = 0;
}

/*
 * emit_task - turn a depth-j0 node into a GPU task and append it to the batch.
 *
 * Inputs:   r = n mod 10^j0, H = floor(r^2 / 10^j0), T = the top j0 digits of n^2
 *           (all from rec()).
 * Outputs:  one Task in the current buffer set (plus its full q0 in extra[]);
 *           flushes the batch when it reaches BATCH tasks.  Returns without a task
 *           if the interval for n is empty.
 * Method:   as in strobsq2.c, the interval [a, b] for n comes from double sqrt and
 *           becomes a q-range [qa, qb] with a 1e-15 relative safety margin
 *           (n = r + q*10^j0).  Then, exactly in 256-bit and scaled by 10^(D-j0):
 *               e = (n0^2 - T*10^(D-j0)) / 10^(D-j0)   with n0 = r + qa*10^j0,
 *               A = 2*n0*10^j0 / 10^(D-j0),   C = 10^(2*j0) / 10^(D-j0),
 *           so that v(q) = e + A*q + C*q^2 for n = n0 + q*10^j0.  They are stored as
 *           float-float, with A^2, r mod 10^4 and H mod 10 for the kernels.
 * Failure:  exits with status 1 ("task too large") if the q-range exceeds 7e13
 *           (float-float can no longer place q to within the +-2 margin); use a
 *           larger L.  q0 is kept as 128 bits on the CPU, so any D <= 72 fits.
 */
static void emit_task(u64 r, u64 H, u64 T) {
    double lo = (double)T * dp10[D - jr], hi = (double)(T + 1) * dp10[D - jr];
    double a = sqrt(lo), b = sqrt(hi), M = dp10[jr];
    double margin = b * 1e-15 / M + 1e-9;
    double qa = floor((a - (double)r) / M - margin), qb = ceil((b - (double)r) / M + margin);
    if (qa < 0) qa = 0;
    if (qb < qa) return;
    if (qb - qa > 7e13) { fprintf(stderr, "task too large (K0=%.3g); increase L\n", qb - qa); exit(1); }
    u128 q0 = (u128)qa;                      // n < 10^36, so q0 < 2^128
    u64 K0 = (u64)(qb - qa);
    u128 n0 = q0 * p10[jr] + r;
    u256 sq, Lb;
    sq128(n0, &sq);
    mul256_u64(&P10b[D - jr], T, &Lb);
    double U0 = dp10[D - jr];
    double e = diff256(&sq, &Lb) / U0;
    double A = 2 * ((double)q0 * M + (double)r) * M / U0;
    double C = M * M / U0;
    int b0 = curBuf;
    Task *t = (Task *)taskBuf[b0].contents + nInBuf[b0];
    t->r0 = r; t->H0 = H; t->q0mod = (u64)(q0 % 1000000000000ULL); t->K0 = K0;
    toff(e, &t->eh, &t->el); toff(A, &t->ah, &t->al); toff(C, &t->ch, &t->cl);
    toff(A * A, &t->a2h, &t->a2l);
    t->r0mod1e4 = (uint32_t)(r % 10000); t->H0mod10 = (uint32_t)(H % 10);
    extra[b0][nInBuf[b0]].q0 = q0;
    if (++nInBuf[b0] == BATCH) flush_batch();
}

/*
 * rec - CPU part of the search: depth-first over the low digits of n down to the
 *       task depth jr, then emit_task().
 *
 * Inputs:   j (depth), r = n mod 10^j, H = floor(r^2/10^j), T = forced top digits,
 *           exactly as in strobsq2.c's rec().
 * Output:   tasks via emit_task().  Nodes at depth splitdepth are skipped unless
 *           they belong to this process's part (parts/index arguments).
 * Failure:  none (jr <= 16, so X < 10^19 fits in 64 bits).
 */
static void rec(int j, u64 r, u64 H, u64 T) {
    nodes++;
    if (j == splitdepth && parts > 1 && (splitctr++ % parts) != part) return;
    if (j == jr) { emit_task(r, H, T); return; }
    u64 Mj = (u64)p10[j];
    for (int c = 0; c < 10; c++) {
        // floor((r + c*10^j)^2 / 10^j) = H + 2rc + c^2*10^j; its last digit is digit j of n^2
        u64 X = H + 2 * r * c + (u64)(c * c) * Mj;
        int t = rot[X % 10];
        if (t < 0 || (j == 0 && t == 0)) continue;
        rec(j + 1, r + c * Mj, X / 10, T * 10 + t);
    }
}

/*
 * main - parse arguments, choose depths, set up Metal, run the search.
 *
 * Inputs:   argv: D [L [leafK [parts index]]]; env STROB_VERIFY, STROB_LIST.
 * Output:   solutions on stdout, statistics on stderr; exit status 0.
 * Steps:    1. jL = smallest depth at which a typical interval holds <= leafK
 *              candidates per residue; L is reduced to jL - 1 if needed; jr = jL - L.
 *           2. Compile the embedded kernel source with "#define LL L" prepended, in
 *              safe (IEEE) math mode, and build the two pipelines.
 *           3. Allocate NBUF buffer sets; BATCH = MAXLEAVES / 6^L tasks per batch, so
 *              a batch can never produce more leaves than the leaf buffer holds.
 *           4. Run rec(), flush the last batch, and wait for everything in flight.
 * Failure:  exits with status 1 and a message when: D is missing; jL < 4 (D too
 *           small: the kernel needs four digits below jL); L is outside 1..5; D > 72
 *           or jL > 16 (64-bit limits); the split depth is not above the task depth;
 *           the kernel fails to compile or link; or (later) any GPU or buffer error.
 *           Note that MTLCreateSystemDefaultDevice() is not checked for nil (a Mac
 *           without Metal would crash).
 */
int main(int argc, char **argv) {
    @autoreleasepool {
        if (argc < 2) { fprintf(stderr, "usage: %s D [L [leafK [parts index]]]\n", argv[0]); return 1; }
        D = atoi(argv[1]);
        if (argc > 2) L = atoi(argv[2]);
        if (argc > 3) leafK = atof(argv[3]);
        if (argc > 5) { parts = atoi(argv[4]); part = atoi(argv[5]); }
        if (getenv("STROB_VERIFY")) verifyP = atoi(getenv("STROB_VERIFY"));
        p10[0] = 1; for (int i = 1; i < 39; i++) p10[i] = p10[i - 1] * 10;
        dp10[0] = 1; for (int i = 1; i < 80; i++) dp10[i] = dp10[i - 1] * 10;
        P10b[0].w[0] = 1; for (int i = 1; i < 80; i++) mul256_u64(&P10b[i - 1], 10, &P10b[i]);

        // leaf depth: smallest j with (interval width)/10^j <= leafK, for a mid-range T
        jL = 1;
        while (0.5 * pow(10.0, D / 2.0 - 2 * jL) / sqrt(3.0) > leafK) jL++;
        if (L > jL - 1) L = jL - 1;
        if (jL < 4) { fprintf(stderr, "D=%d too small for the GPU kernel (jL=%d < 4)\n", D, jL); return 1; }
        if (L < 1 || L > 5) { fprintf(stderr, "bad L=%d for D=%d\n", L, D); return 1; }
        jr = jL - L;
        if (D > 72 || jL + 1 > 17) { fprintf(stderr, "D too large\n"); return 1; }
        if (parts > 1 && splitdepth >= jr) { fprintf(stderr, "split depth %d must be < jr=%d\n", splitdepth, jr); return 1; }

        dev = MTLCreateSystemDefaultDevice();
        NSError *err = nil;
        NSString *src = [[NSString alloc] initWithBytes:strob_metal length:strob_metal_len
                                               encoding:NSUTF8StringEncoding];
        // IEEE-exact float math is required by the float-float code in the kernel
        MTLCompileOptions *opt = [MTLCompileOptions new];
        if (@available(macOS 15.0, *)) {
            opt.mathMode = MTLMathModeSafe;
            opt.mathFloatingPointFunctions = MTLMathFloatingPointFunctionsPrecise;
        } else {
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"
            opt.fastMathEnabled = NO;
#pragma clang diagnostic pop
        }
        src = [[NSString stringWithFormat:@"#define LL %d\n", L] stringByAppendingString:src];
        id<MTLLibrary> lib = [dev newLibraryWithSource:src options:opt error:&err];
        if (!lib) { fprintf(stderr, "compile error: %s\n", err.localizedDescription.UTF8String); return 1; }
        psoExpand = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"expand"] error:&err];
        if (!psoExpand) { fprintf(stderr, "pipeline error: %s\n", err.localizedDescription.UTF8String); return 1; }
        psoScan = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"leafscan"] error:&err];
        if (!psoScan) { fprintf(stderr, "pipeline error: %s\n", err.localizedDescription.UTF8String); return 1; }
        maxChildren = 1; for (int i = 0; i < L; i++) maxChildren *= 6;
        BATCH = MAXLEAVES / maxChildren;
        if (BATCH > (1u << 18)) BATCH = 1u << 18;
        queue = [dev newCommandQueue];
        for (int b = 0; b < NBUF; b++) {
            taskBuf[b] = [dev newBufferWithLength:sizeof(Task) * BATCH options:MTLResourceStorageModeShared];
            hitBuf[b] = [dev newBufferWithLength:sizeof(Hit) * MAXHITS options:MTLResourceStorageModeShared];
            cntBuf[b] = [dev newBufferWithLength:4 options:MTLResourceStorageModeShared];
            parBuf[b] = [dev newBufferWithLength:sizeof(Params) options:MTLResourceStorageModeShared];
            leafBuf[b] = [dev newBufferWithLength:16ull * MAXLEAVES options:MTLResourceStorageModePrivate];
            nleafBuf[b] = [dev newBufferWithLength:4 options:MTLResourceStorageModeShared];
            extra[b] = malloc(sizeof(TaskExtra) * BATCH);
        }

        rec(0, 0, 0, 0);
        flush_batch();
        for (int b = 0; b < NBUF; b++) if (inflight[b]) process_results(b);

        fprintf(stderr, "D=%d part=%d/%d done j0=%d jL=%d tasks=%lld leaves=%lld hits=%lld found=%lld gpu=%.2fs",
                D, part, parts, jr, jL, ntasks_total, nleaves_total, nhits_total, nfound, gpu_seconds);
        if (verifyP) fprintf(stderr, " pairs>=%d:%lld", verifyP, nverified);
        fprintf(stderr, "\n");
    }
    return 0;
}
