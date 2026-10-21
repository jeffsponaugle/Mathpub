// a006558_gpu.m -- Metal (Apple GPU) version of the A006558 run search.
//
// Same algorithm and EXACTLY the same mark set as the CPU program (../a006558.c; read
// its header for the mathematics), so on any range the two programs must report the
// same candidate count and the same runs.  This was checked on many ranges (for
// example 25,688 candidates for K=8 on [1, 1.1e12] from both programs).
//
// Division of labour:
//   GPU (sieve.metal): builds the mark bitmap and finds windows of K consecutive marked
//                      integers ("candidates"), writing their starts to a buffer.
//   CPU (this file)  : prepares tables, drives the GPU in batches, verifies candidates by
//                      factorization (numdiv.h), writes RUN lines and checkpoints.
//
// Work units and checkpointing are identical to the CPU program: unit u covers
// [base0 + u*2^unitbits, base0 + (u+1)*2^unitbits), base0 = lo & ~(2^unitbits - 1),
// so CPU and GPU processes can share one search through each other's done files.
// Each unit is processed as UNIT/CH chunks of CH = 2^32 integers; each chunk is one
// markA + tileB + clearC dispatch round on the GPU.
//
// usage:
//   a006558_gpu K lo hi [unitbits=36] [donefile] [outfile] [extdone,...|-] [asc|desc] [ufrom:uto|-]
//       K        run length, 8..15;  window starts n in [lo, hi) are reported
//       donefile finished unit indices are appended; units listed are skipped (resume)
//       outfile  "RUN start=.. len=.. D=.." lines are appended (also printed on stdout)
//       extdone  comma-separated done files of other processes; their units are skipped;
//                re-read every A6_EXT_INTERVAL seconds (default 60)
//       desc     process units from the top down (default ascending)
//       ufrom:uto only process units u with ufrom <= u < uto
//   a006558_gpu test base
//       bit-exact check: the GPU bitmap of the first 64 and the last 64 tiles of the
//       2^32-chunk containing base (the last tiles' lookahead lies in the next chunk)
//       is compared bit by bit with the mark set computed by factorization.
// environment:
//   A6_NB=n          chunks per command buffer (default 4)
//   A6_GPU_DUTY=f    0 < f <= 1: idle between batches so the GPU is busy only a fraction
//                    f of the time (keeps a shared machine's display and network usable)
//   A6_EXT_INTERVAL  seconds between re-reads of the extdone files
//   A6_PROF=1        print per-kernel GPU time for 8 chunks at lo, then exit
//   A6_DEFS=a,b      preprocessor macros for the Metal compile (profiling experiments)
// The kernel source sieve.metal is compiled at run time and must sit next to the binary.
//
// Build: clang -O3 -mcpu=native -fobjc-arc -framework Foundation -framework Metal \
//            a006558_gpu.m -o a006558_gpu
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <libgen.h>
#include <unistd.h>
#include <mach-o/dyld.h>
#include "../numdiv.h"

typedef uint64_t u64;
typedef uint32_t u32;

/* Geometry.  TBITS, EXTW and NT must match sieve.metal.  The 32-bit tile-offset
   arithmetic in the kernels needs: tiles per chunk (CH/TB) <= 2^15 and TILEMAX <= 2^22
   (so csmod + (tg & 255)*(TB mod m) + (tg >> 8)*(256*TB mod m) < 2^31). */
#define TBITS 17
#define TB (1u << TBITS)           /* integers per tile = per threadgroup (16 KB of bits) */
#define TBW (TB / 32)              /* 32-bit words per tile */
#define EXTW 4                     /* lookahead words built past each tile */
#define EXTN (32u * EXTW)
#define NT 256                     /* threads per threadgroup */
#define COOPMAX (1u << 14)         /* tile classes with m <= this: all threads share marks */
#define TILEMAX (1u << 22)         /* tile classes with m <= this: marked inside tiles */
#define CAPT 64                    /* hit slots per tile bucket (mean ~8.4) */
#define CHBITS 32
#define CH (1ull << CHBITS)        /* integers per chunk (one markA/tileB/clearC round) */
#define NTILES (u32)(CH / TB)
static u64 NB = 4;                 /* chunks per command buffer (env A6_NB) */
#define CAP (1u << 20)             /* candidate slots per command buffer */

/* Kernel parameter blocks.  Field order, types and padding must match the structs of
   the same names in sieve.metal exactly (passed by value with setBytes). */
typedef struct { u64 cs, ch, extn; u32 ncls, capt; } ParamsA;
typedef struct { u64 cs, lo, hi; u32 ncoop, nsing, K, cap, g2, g3, g5, g7, ntiles, capt; } ParamsB;

/* now -- monotonic wall-clock seconds. */
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }

static u32 *primes; static size_t nprimes;
/*
 * gen_primes -- odd-only sieve of Eratosthenes: primes[0..nprimes) = primes <= limit.
 *   in : limit < 2^32.  Uses limit/2 bytes temporarily (about 1 GB for limit = 2e9).
 *   failure modes: allocation results are not checked (crash on out-of-memory).
 */
static void gen_primes(u64 limit) {
    size_t n = limit / 2 + 1;
    uint8_t *comp = calloc(n, 1);
    for (u64 i = 3; i * i <= limit; i += 2)
        if (!comp[i / 2]) for (u64 j = i * i; j <= limit; j += 2 * i) comp[j / 2] = 1;
    size_t cnt = 1;
    for (u64 i = 3; i <= limit; i += 2) cnt += !comp[i / 2];
    primes = malloc(cnt * sizeof(u32));
    nprimes = 0; primes[nprimes++] = 2;
    for (u64 i = 3; i <= limit; i += 2) if (!comp[i / 2]) primes[nprimes++] = (u32)i;
    free(comp);
}

/* vp -- p-adic valuation of n > 0 (n = 0 would loop forever; never passed). */
static int vp(u64 n, u64 p) { int e = 0; while (n % p == 0) { n /= p; e++; } return e; }

/* Pattern tables for p = 2, 3, 5, 7 in 32-bit words: bit b of word g describes the
   integer 32*g + b modulo the period.  P2: 128 words = 4096 integers, v2 in {2,5,8,11};
   P3: 729 words, v3 in {2,5}; P5: 125 words, v5 = 2; P7: 343 words, v7 = 2.
   (Same sets as the CPU tables, which use 64-bit words.) */
static u32 P2[128], P3[729], P5[125], P7[343];
/* build_patterns -- fill P2, P3, P5, P7 (static storage starts zeroed; call once). */
static void build_patterns(void) {
    for (u64 g = 0; g < 128; g++) for (int b = 0; b < 32; b++) {
        u64 n = 32 * g + b; if (!n) continue;
        int e = vp(n, 2); if (e == 2 || e == 5 || e == 8 || e == 11) P2[g] |= 1u << b;
    }
    for (u64 g = 0; g < 729; g++) for (int b = 0; b < 32; b++) {
        u64 n = (32 * g + b) % 729; if (!n) continue;
        int e = vp(n, 3); if (e == 2 || e == 5) P3[g] |= 1u << b;
    }
    for (u64 g = 0; g < 125; g++) for (int b = 0; b < 32; b++) { u64 n = (32 * g + b) % 125; if (n && vp(n, 5) == 2) P5[g] |= 1u << b; }
    for (u64 g = 0; g < 343; g++) for (int b = 0; b < 32; b++) { u64 n = (32 * g + b) % 343; if (n && vp(n, 7) == 2) P7[g] |= 1u << b; }
}

/* Residue classes "n == r (mod m)" of the mark set, split by modulus:
     global classes (m > TILEMAX): cls_r/cls_m, handled by markA (one GPU thread each)
     tile classes   (m <= TILEMAX): tcls[], handled inside tileB; the first ncoop
                    entries (m <= COOPMAX) are marked cooperatively by all threads of a
                    tile, the following nsing entries by one thread each.
   tcls_t carries (m, r, TB mod m, 256*TB mod m) so the kernel can find each class's
   first position in a tile with 32-bit arithmetic only. */
static u64 *cls_r, *cls_m; static size_t ncls, capcls;     /* global classes (m > TILEMAX) */
typedef struct { u32 m, r, a1, a2; } tcls_t;                 /* tile classes */
static tcls_t tcls[1024]; static u32 ncoop, nsing;
static tcls_t tsing[1024];
/*
 * add_cls -- add class r mod m (r < m) to the right list; skipped if r >= limit.
 *   failure modes: tcls/tsing have 1024 slots and are not bounds-checked; with the
 *   current limits there are 28 cooperative and 286 single tile classes.  Global
 *   arrays grow by realloc (unchecked).
 */
static void add_cls(u64 r, u64 m, u64 limit) {
    if (r >= limit) return;
    if (m <= TILEMAX) {
        tcls_t c = { (u32)m, (u32)r, (u32)(TB % m), (u32)((256ull * TB) % m) };
        if (m <= COOPMAX) tcls[ncoop++] = c; else tsing[nsing++] = c;
        return;
    }
    if (ncls == capcls) { capcls = capcls ? 2 * capcls : 1 << 20; cls_r = realloc(cls_r, capcls * 8); cls_m = realloc(cls_m, capcls * 8); }
    cls_r[ncls] = r; cls_m[ncls] = m; ncls++;
}
/*
 * build_classes -- all classes of the mark set not covered by the patterns:
 *   2^e mod 2^(e+1) for e = 14, 17, ...;  3^e, 2*3^e mod 3^(e+1) for e = 8, 11, ...;
 *   multiples of 5^5 and 7^5;  multiples of p^2 for every prime 11 <= p with p^2 < limit.
 *   Afterwards tcls[] = cooperative classes followed by single-thread classes (the
 *   kernel relies on this order).
 *   in : limit = one past the largest integer ever sieved; primes[] up to sqrt(limit).
 *   out: cls_r/cls_m/ncls (7.5M classes for hi = 1.77e16), tcls/ncoop/nsing.
 */
static void build_classes(u64 limit) {
    for (int e = 14; e < 63 && (1ull << e) < limit; e += 3) add_cls(1ull << e, 1ull << (e + 1), limit);
    for (u64 pe = 6561; pe < limit; pe *= 27) { add_cls(pe, 3 * pe, limit); add_cls(2 * pe, 3 * pe, limit); if (pe > limit / 27) break; }
    add_cls(0, 3125, limit);
    add_cls(0, 16807, limit);
    for (size_t i = 4; i < nprimes; i++) {
        u64 p = primes[i];
        if (p * p >= limit) break;
        add_cls(0, p * p, limit);
    }
    for (u32 j = 0; j < nsing; j++) tcls[ncoop + j] = tsing[j];     /* coop first, then single */
}

/*
 * expected_mark -- the mark set, computed by factoring n (test mode only).
 *   in : 1 <= n < 2^62, nd_init() done.   out: 1 iff some p^e || n with
 *        p in {2,3}: e == 2 mod 3;  p in {5,7}: e == 2 or e >= 5;  p >= 11: e >= 2.
 *   Large prime factors (> 4100) come from nd_factor_big; a repeated one means p^2 | n.
 */
static int expected_mark(u64 n) {
    u64 m = n;
    int e = __builtin_ctzll(m); m >>= e;
    if (e % 3 == 2) return 1;
    for (int i = 0; i < nd_ntd; i++) {
        u64 p = nd_td_p[i];
        if (p * p > m) break;
        if (m * nd_td_inv[i] <= nd_td_lim[i]) {
            e = 0; do { m *= nd_td_inv[i]; e++; } while (m * nd_td_inv[i] <= nd_td_lim[i]);
            if (p == 3 && e % 3 == 2) return 1;
            if ((p == 5 || p == 7) && (e == 2 || e >= 5)) return 1;
            if (p >= 11 && e >= 2) return 1;
        }
    }
    if (m < 4100ull * 4100ull) return 0;
    u64 fac[64]; int nf = nd_factor_big(m, fac, 0);
    for (int i = 0; i < nf; i++) for (int j = i + 1; j < nf; j++) if (fac[i] == fac[j]) return 1;
    return 0;
}

/*
 * main -- see the usage block above.
 *
 * Search pipeline.  For each unit to process (ascending or descending, inside
 * [ufrom, uto), not yet done), its UNIT/CH chunks are encoded in batches of NB chunks
 * per command buffer:
 *     [initA, first batch of a unit only]  then per chunk  markA -> tileB -> clearC
 * Dispatches in one compute encoder run in order, and command buffers on the queue run
 * in order, so markA's per-class state (cnext) and the per-tile buckets flow correctly
 * from chunk to chunk.  Two candidate buffers alternate ("slot"), so while the GPU runs
 * batch i the CPU verifies batch i-1: wait for it, check its status, the bucket-overflow
 * flag and the candidate count, factor-check the candidates, print RUN lines, and append
 * the unit to donefile if batch i-1 was the unit's last.  A unit is therefore recorded
 * only after all its batches completed and were verified.  Chunks of a unit that lie
 * outside [lo, hi) are still sieved (tileB must consume the buckets); the kernel's lo/hi
 * test discards their candidates.
 *
 * Exit status 0 on completion; 1 on: bad usage, K outside 8..15, missing or uncompilable
 * sieve.metal, pipeline creation failure, a GPU command-buffer error, tile-bucket overflow
 * (FATAL), or candidate-buffer overflow.  In every error case the failed batch's unit is
 * not recorded as done, so a restart redoes it.
 * Other failure modes: MTLCreateSystemDefaultDevice() returning nil (no Metal GPU) is not
 * checked and crashes; allocation failures crash; donefile/outfile write errors are
 * ignored (an unrecorded unit is just redone after a restart).
 */
int main(int argc, char **argv) {
  @autoreleasepool {
    if (argc < 3) { fprintf(stderr, "usage: %s K lo hi [unitbits] [donefile] [outfile] [extdone,files|-] [asc|desc] [ufrom:uto|-] | test base\n", argv[0]); return 1; }
    nd_init();
    int test = !strcmp(argv[1], "test");
    int K = test ? 11 : atoi(argv[1]);
    u64 LO = test ? strtoull(argv[2], NULL, 10) & ~(CH - 1) : strtoull(argv[2], NULL, 10);
    u64 HI = test ? LO + CH : strtoull(argv[3], NULL, 10);
    u64 UNITBITS = (!test && argc > 4) ? strtoull(argv[4], NULL, 10) : 36;
    const char *donefile = (!test && argc > 5) ? argv[5] : NULL;
    const char *outfile = (!test && argc > 6) ? argv[6] : NULL;
    const char *extdone = (!test && argc > 7 && strcmp(argv[7], "-")) ? argv[7] : NULL;   /* other process's done units */
    int desc = (!test && argc > 8 && !strcmp(argv[8], "desc"));                         /* process units top-down */
    u64 UFROM = 0, UTO = ~0ull;                                                           /* unit range [UFROM, UTO) */
    if (!test && argc > 9 && strcmp(argv[9], "-")) { unsigned long long a, b; if (sscanf(argv[9], "%llu:%llu", &a, &b) == 2) { UFROM = a; UTO = b; } }
    double EXT_INTERVAL = getenv("A6_EXT_INTERVAL") ? atof(getenv("A6_EXT_INTERVAL")) : 60.0;
    if (getenv("A6_NB")) NB = strtoull(getenv("A6_NB"), NULL, 10);
    if (NB < 1) NB = 1;
    /* A6_GPU_DUTY in (0,1]: after each batch, idle so the GPU is busy only this fraction of the time
       (keeps a shared machine's display and network responsive) */
    double DUTY = getenv("A6_GPU_DUTY") ? atof(getenv("A6_GPU_DUTY")) : 1.0;
    if (DUTY <= 0 || DUTY > 1) DUTY = 1.0;
    if (UNITBITS < CHBITS) UNITBITS = CHBITS;
    u64 UNIT = 1ull << UNITBITS;
    if (K < 8 || K > 15) { fprintf(stderr, "K must be 8..15\n"); return 1; }
    u64 base0 = LO & ~(UNIT - 1);
    u64 nunits = (HI - base0 + UNIT - 1) / UNIT;
    u64 limit = base0 + nunits * UNIT + EXTN + 64;

    /* ---- host tables */
    double t0 = now();
    gen_primes(nd_isqrt(limit) + 2);
    build_patterns();
    build_classes(limit);
    fprintf(stderr, "primes to %u (%zu), tile classes %u+%u, global classes %zu, init %.2fs\n",
            primes[nprimes - 1], nprimes, ncoop, nsing, ncls, now() - t0);

    /* ---- Metal setup: compile sieve.metal (found next to this executable) at run time */
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    char exe[4096]; uint32_t sz = sizeof exe; _NSGetExecutablePath(exe, &sz);
    NSString *dir = [[NSString stringWithUTF8String:exe] stringByDeletingLastPathComponent];
    NSString *path = [dir stringByAppendingPathComponent:@"sieve.metal"];
    NSError *err = nil;
    NSString *src = [NSString stringWithContentsOfFile:path encoding:NSUTF8StringEncoding error:&err];
    if (!src) { fprintf(stderr, "cannot read %s\n", path.UTF8String); return 1; }
    MTLCompileOptions *opt = [MTLCompileOptions new];
    opt.mathMode = MTLMathModeSafe;
    {
        NSMutableDictionary *mac = [NSMutableDictionary dictionary];
        const char *defs = getenv("A6_DEFS");          /* e.g. "NO_G,NO_SMALL" for profiling */
        if (defs) for (NSString *d in [[NSString stringWithUTF8String:defs] componentsSeparatedByString:@","]) if (d.length) mac[d] = @"1";
        opt.preprocessorMacros = mac;
    }
    id<MTLLibrary> lib = [dev newLibraryWithSource:src options:opt error:&err];
    if (!lib) { fprintf(stderr, "compile: %s\n", err.localizedDescription.UTF8String); return 1; }
    id<MTLComputePipelineState> psInit = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"initA"] error:&err];
    id<MTLComputePipelineState> psA = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"markA"] error:&err];
    id<MTLComputePipelineState> psB = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"tileB"] error:&err];
    id<MTLComputePipelineState> psC = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"clearC"] error:&err];
    id<MTLComputePipelineState> psD = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"dumpB"] error:&err];
    if (!psInit || !psA || !psB || !psC || !psD) { fprintf(stderr, "pipeline: %s\n", err.localizedDescription.UTF8String); return 1; }

    /* ---- GPU buffers (shared storage: unified memory, visible to CPU and GPU)
       bP2..bP7  pattern tables          bTcls  tile classes (uint4 each)
       bCr/bCm   global class r and m    bCn    global class "next position" state
       bTcnt     per-tile hit counters (NTILES+1 used: the last is the chunk lookahead)
       bTbuf     per-tile hit slots, CAPT per tile, offsets within the tile
       bFlag     set by clearC if any bucket overflowed
       bCand/bCnt  two candidate buffers + counters, alternating between batches */
    MTLResourceOptions sh = MTLResourceStorageModeShared;
    id<MTLBuffer> bP2 = [dev newBufferWithBytes:P2 length:sizeof P2 options:sh];
    id<MTLBuffer> bP3 = [dev newBufferWithBytes:P3 length:sizeof P3 options:sh];
    id<MTLBuffer> bP5 = [dev newBufferWithBytes:P5 length:sizeof P5 options:sh];
    id<MTLBuffer> bP7 = [dev newBufferWithBytes:P7 length:sizeof P7 options:sh];
    id<MTLBuffer> bTcls = [dev newBufferWithBytes:tcls length:(ncoop + nsing) * sizeof(tcls_t) options:sh];
    id<MTLBuffer> bCr = [dev newBufferWithBytes:cls_r length:ncls * 8 options:sh];
    id<MTLBuffer> bCm = [dev newBufferWithBytes:cls_m length:ncls * 8 options:sh];
    id<MTLBuffer> bCn = [dev newBufferWithLength:ncls * 8 options:sh];
    id<MTLBuffer> bTcnt = [dev newBufferWithLength:(NTILES + 2) * 4 options:sh];
    id<MTLBuffer> bTbuf = [dev newBufferWithLength:(u64)(NTILES + 2) * CAPT * 4 options:sh];
    id<MTLBuffer> bFlag = [dev newBufferWithLength:64 options:sh];
    memset(bTcnt.contents, 0, (NTILES + 2) * 4);
    memset(bFlag.contents, 0, 64);
    id<MTLBuffer> bCand[2], bCnt[2];
    for (int i = 0; i < 2; i++) {
        bCand[i] = [dev newBufferWithLength:(u64)CAP * 8 options:sh];
        bCnt[i] = [dev newBufferWithLength:64 options:sh];
    }
    id<MTLCommandQueue> q = [dev newCommandQueue];
    u32 ncls32 = (u32)ncls, ntiles = NTILES, capt = CAPT;

    /* encInit -- encode initA: every global class's first position >= U (unit start)
       into bCn.  Must precede the first markA of each unit (units may be visited in any
       order, so the state is re-initialised per unit). */
    void (^encInit)(id<MTLComputeCommandEncoder>, u64) = ^(id<MTLComputeCommandEncoder> e, u64 U) {
        [e setComputePipelineState:psInit];
        [e setBuffer:bCr offset:0 atIndex:0]; [e setBuffer:bCm offset:0 atIndex:1]; [e setBuffer:bCn offset:0 atIndex:2];
        [e setBytes:&U length:8 atIndex:3]; [e setBytes:&ncls32 length:4 atIndex:4];
        [e dispatchThreads:MTLSizeMake(ncls, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
    };
    /* encA -- encode markA for the chunk starting at cs: each global class appends its
       hits in [cs, cs + CH + EXTN) to the per-tile buckets and advances its state.
       Chunks of a unit must be encoded in increasing order with none skipped. */
    void (^encA)(id<MTLComputeCommandEncoder>, u64) = ^(id<MTLComputeCommandEncoder> e, u64 cs) {
        ParamsA pa = { cs, CH, EXTN, ncls32, capt };
        [e setComputePipelineState:psA];
        [e setBuffer:bCm offset:0 atIndex:0]; [e setBuffer:bCn offset:0 atIndex:1];
        [e setBuffer:bTcnt offset:0 atIndex:2]; [e setBuffer:bTbuf offset:0 atIndex:3];
        [e setBytes:&pa length:sizeof pa atIndex:4];
        [e dispatchThreads:MTLSizeMake(ncls, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
    };
    __block u32 dump_tile0 = 0;
    /* encB -- encode tileB (search) or dumpB (test, when out != nil) for chunk cs.
       Computes the chunk's pattern phases (word index of cs modulo 128, 729, 125, 343) and
       csm[j] = cs mod m_j for every tile class, passed by value with setBytes (limit 4 KB,
       i.e. at most 1024 tile classes).  Search: one threadgroup per tile, candidates into
       candb/cntb.  Test: 64 threadgroups dump tiles dump_tile0 .. dump_tile0+63 into out. */
    void (^encB)(id<MTLComputeCommandEncoder>, u64, id<MTLBuffer>, id<MTLBuffer>, id<MTLComputePipelineState>, id<MTLBuffer>) =
      ^(id<MTLComputeCommandEncoder> e, u64 cs, id<MTLBuffer> cntb, id<MTLBuffer> candb, id<MTLComputePipelineState> ps, id<MTLBuffer> out) {
        u64 g = cs >> 5;
        ParamsB pb = { cs, LO, HI, ncoop, nsing, (u32)K, CAP, (u32)(g & 127), (u32)(g % 729), (u32)(g % 125), (u32)(g % 343), ntiles, capt };
        u32 csm[1024];
        for (u32 j = 0; j < ncoop + nsing; j++) csm[j] = (u32)(cs % tcls[j].m);
        [e setComputePipelineState:ps];
        [e setBuffer:bP2 offset:0 atIndex:0]; [e setBuffer:bP3 offset:0 atIndex:1];
        [e setBuffer:bP5 offset:0 atIndex:2]; [e setBuffer:bP7 offset:0 atIndex:3];
        [e setBuffer:bTcls offset:0 atIndex:4]; [e setBytes:csm length:4 * (ncoop + nsing) atIndex:5];
        [e setBuffer:bTcnt offset:0 atIndex:6]; [e setBuffer:bTbuf offset:0 atIndex:7];
        if (out) { [e setBuffer:out offset:0 atIndex:8]; [e setBytes:&dump_tile0 length:4 atIndex:9]; }
        else { [e setBuffer:cntb offset:0 atIndex:8]; [e setBuffer:candb offset:0 atIndex:9]; }
        [e setBytes:&pb length:sizeof pb atIndex:10];
        [e dispatchThreadgroups:MTLSizeMake(out ? 64 : ntiles, 1, 1) threadsPerThreadgroup:MTLSizeMake(NT, 1, 1)];
    };
    /* encC -- encode clearC: reset the per-tile hit counters for the next chunk and raise
       bFlag if any tile received more than CAPT hits (results of that chunk incomplete). */
    void (^encC)(id<MTLComputeCommandEncoder>) = ^(id<MTLComputeCommandEncoder> e) {
        [e setComputePipelineState:psC];
        [e setBuffer:bTcnt offset:0 atIndex:0]; [e setBuffer:bFlag offset:0 atIndex:1];
        [e setBytes:&ntiles length:4 atIndex:2]; [e setBytes:&capt length:4 atIndex:3];
        [e dispatchThreads:MTLSizeMake(ntiles + 1, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
    };

    /* ---- test mode: bit-exact comparison with expected_mark() */
    if (test) {
        /* bit-exact check of the first 64 tiles and the last 64 tiles (whose lookahead is the chunk extension) */
        u64 cs = LO;
        u64 outw = 64ull * (TBW + EXTW);
        id<MTLBuffer> bOut = [dev newBufferWithLength:outw * 4 options:sh];
        u64 bad = 0, ones = 0, tot = 0;
        for (int pass = 0; pass < 2; pass++) {
            dump_tile0 = pass ? ntiles - 64 : 0;
            id<MTLCommandBuffer> cb = [q commandBuffer];
            id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
            if (pass == 0) { encInit(e, cs); encA(e, cs); }
            encB(e, cs, nil, nil, psD, bOut);
            [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
            u32 *o = bOut.contents;
            for (u32 t = 0; t < 64; t++) for (u32 w = 0; w < TBW + EXTW; w++) for (int b = 0; b < 32; b++) {
                u64 n = cs + (u64)(t + dump_tile0) * TB + 32ull * w + b; if (!n) continue;
                int bit = (o[(u64)t * (TBW + EXTW) + w] >> b) & 1;
                ones += bit; tot++;
                if (bit != expected_mark(n)) { if (bad < 5) fprintf(stderr, "MISMATCH n=%llu gpu=%d\n", (unsigned long long)n, bit); bad++; }
            }
        }
        fprintf(stderr, "test base %llu: %llu bits, %llu set (%.4f), %llu mismatches\n",
                (unsigned long long)cs, (unsigned long long)tot, (unsigned long long)ones, (double)ones / tot, (unsigned long long)bad);
        return bad ? 1 : 0;
    }

    /* ---- profiling mode: time each kernel separately (each in its own command buffer;
       absolute numbers are noisy because the GPU clock ramps; use for rough ratios) */
    if (getenv("A6_PROF")) {   /* per-kernel GPU time over 8 chunks starting at LO */
        double tA = 0, tB = 0, tC = 0;
        id<MTLCommandBuffer> cb0 = [q commandBuffer];
        id<MTLComputeCommandEncoder> e0 = [cb0 computeCommandEncoder];
        u64 U = LO & ~(CH - 1);
        encInit(e0, U); [e0 endEncoding]; [cb0 commit]; [cb0 waitUntilCompleted];
        for (int c = 0; c < 8; c++) {
            u64 cs = U + (u64)c * CH;
            for (int k = 0; k < 3; k++) {
                id<MTLCommandBuffer> cb = [q commandBuffer];
                id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
                if (k == 0) encA(e, cs); else if (k == 1) encB(e, cs, bCnt[0], bCand[0], psB, nil); else encC(e);
                [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
                double t = cb.GPUEndTime - cb.GPUStartTime;
                if (k == 0) tA += t; else if (k == 1) tB += t; else tC += t;
            }
        }
        fprintf(stderr, "per chunk (2^32 ints): markA %.3f ms  tileB %.3f ms  clearC %.3f ms  => %.3e ints/s\n",
                tA / 8 * 1e3, tB / 8 * 1e3, tC / 8 * 1e3, 8.0 * CH / (tA + tB + tC));
        return 0;
    }

    /* ---- search mode */
    uint8_t *done = calloc(nunits, 1);
    if (donefile) { FILE *f = fopen(donefile, "r"); if (f) { unsigned long long u; while (fscanf(f, "%llu", &u) == 1) if (u < nunits) done[u] = 1; fclose(f); } }
    FILE *outf = outfile ? fopen(outfile, "a") : NULL;
    u64 todo = 0; for (u64 u = UFROM; u < nunits && u < UTO; u++) todo += !done[u];
    fprintf(stderr, "K=%d [%llu, %llu) units=%llu todo=%llu (2^%llu each), chunk 2^%d\n", K,
            (unsigned long long)LO, (unsigned long long)HI, (unsigned long long)nunits, (unsigned long long)todo,
            (unsigned long long)UNITBITS, CHBITS);
    if (outf) { fprintf(outf, "# GPU K=%d LO=%llu HI=%llu UNITBITS=%llu\n", K, (unsigned long long)LO, (unsigned long long)HI, (unsigned long long)UNITBITS); fflush(outf); }

    /* readext -- merge the extdone files into done[] (complete, newline-terminated lines
       only, so a file being written or copied concurrently can never yield a truncated
       unit number).  Missing files are skipped.  Note: 'todo' (for the ETA display) is
       computed before the first call, so it does not subtract external units. */
    void (^readext)(void) = ^{
        if (!extdone) return;
        char list[4096]; snprintf(list, sizeof list, "%s", extdone);
        for (char *tok = strtok(list, ","); tok; tok = strtok(NULL, ",")) {
            FILE *f = fopen(tok, "r");
            if (!f) continue;
            char line[64];
            while (fgets(line, sizeof line, f)) {           /* only complete, newline-terminated lines */
                size_t L = strlen(line);
                if (L < 2 || line[L - 1] != '\n') continue;
                unsigned long long x = strtoull(line, NULL, 10);
                if (x < nunits) done[x] = 1;
            }
            fclose(f);
        }
    };
    readext();
    double last_ext = now();
    u64 cpu = UNIT / CH;                          /* chunks per unit */
    u64 stat_cand = 0, stat_runs = 0, units_done = 0;
    double tstart = now(), last = tstart;
    /* the batch in flight on the GPU, awaiting CPU verification */
    id<MTLCommandBuffer> pend = nil; int pend_slot = 0; long long pend_unit = -1; u64 pend_ints = 0;
    u64 ints_done = 0;
    int slot = 0;

    /* Iterate over unit positions; the extra final iteration (ui == nunits) commits
       nothing and only drains the last pending batch. */
    for (u64 ui = 0; ui <= nunits; ui++) {
        int final = (ui == nunits);
        u64 u = final ? 0 : (desc ? nunits - 1 - ui : ui);
        if (!final && (u < UFROM || u >= UTO)) continue;
        if (!final && now() - last_ext > EXT_INTERVAL) { readext(); last_ext = now(); }
        if (!final && done[u]) continue;
        u64 U = base0 + u * UNIT;
        for (u64 c0 = 0; final ? c0 == 0 : c0 < cpu; c0 += NB) {
            /* 1. encode and commit the batch of chunks c0 .. c0+NB-1 of unit u */
            id<MTLCommandBuffer> cb = nil;
            if (!final) {
                *(u32 *)bCnt[slot].contents = 0;
                cb = [q commandBuffer];
                id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
                if (c0 == 0) encInit(e, U);
                for (u64 c = c0; c < c0 + NB && c < cpu; c++) {
                    u64 cs = U + c * CH;
                    encA(e, cs);
                    encB(e, cs, bCnt[slot], bCand[slot], psB, nil);   /* also when outside [LO,HI): consumes and clears G */
                    encC(e);
                }
                [e endEncoding];
                if (DUTY < 1.0 && pend) {      /* let the GPU go idle before queueing more work */
                    [pend waitUntilCompleted];
                    double gt = pend.GPUEndTime - pend.GPUStartTime;
                    if (gt > 0) usleep((useconds_t)(gt * (1.0 - DUTY) / DUTY * 1e6));
                }
                [cb commit];
            }
            /* 2. while that batch runs, finish the previous one: checks, verification,
                  RUN lines, checkpoint, progress */
            if (pend) {
                [pend waitUntilCompleted];
                if (pend.status != MTLCommandBufferStatusCompleted) { fprintf(stderr, "GPU error: %s\n", pend.error.localizedDescription.UTF8String); return 1; }
                if (*(u32 *)bFlag.contents) { fprintf(stderr, "FATAL: tile hit bucket overflow (raise CAPT)\n"); return 1; }
                u32 cnt = *(u32 *)bCnt[pend_slot].contents;
                if (cnt > CAP) { fprintf(stderr, "candidate overflow %u\n", cnt); return 1; }
                u64 *cand = bCand[pend_slot].contents;
                stat_cand += cnt;
                for (u32 i = 0; i < cnt; i++) {
                    u64 n = cand[i];
                    u32 D = nd_numdiv(n);
                    int ok = 1;
                    for (int j = 1; j < K; j++) if (nd_numdiv(n + j) != D) { ok = 0; break; }
                    if (!ok) continue;
                    int len = K;
                    while (nd_numdiv(n + len) == D) len++;
                    int before = n > 1 && nd_numdiv(n - 1) == D;
                    stat_runs++;
                    printf("RUN start=%llu len=%d D=%u%s\n", (unsigned long long)n, len, D, before ? " (extends left)" : "");
                    fflush(stdout);
                    if (outf) { fprintf(outf, "RUN start=%llu len=%d D=%u%s\n", (unsigned long long)n, len, D, before ? " (extends left)" : ""); fflush(outf); }
                }
                ints_done += pend_ints;
                if (pend_unit >= 0) {
                    units_done++;
                    done[pend_unit] = 1;
                    if (donefile) { FILE *f = fopen(donefile, "a"); if (f) { fprintf(f, "%lld\n", pend_unit); fclose(f); } }
                }
                double t = now();
                if (t - last > 60 || (final && 1)) {
                    last = t;
                    double rate = ints_done / (t - tstart);
                    fprintf(stderr, "[%.0fs] units %llu/%llu rate %.3e/s ETA %.2fh cands=%llu runs=%llu\n", t - tstart,
                            (unsigned long long)units_done, (unsigned long long)todo, rate,
                            (todo - units_done) * (double)UNIT / rate / 3600, (unsigned long long)stat_cand, (unsigned long long)stat_runs);
                }
            }
            /* 3. the new batch becomes the pending one; remember whether it completes unit u */
            pend = cb; pend_slot = slot; slot ^= 1;
            pend_unit = (!final && c0 + NB >= cpu) ? (long long)u : -1;
            pend_ints = 0;
            if (!final) for (u64 c = c0; c < c0 + NB && c < cpu; c++) {
                u64 cs = U + c * CH, a = cs > LO ? cs : LO, b = cs + CH < HI ? cs + CH : HI;
                if (b > a) pend_ints += b - a;
            }
            if (final) break;
        }
    }
    double el = now() - tstart;
    fprintf(stderr, "done: %.2fs, %.3e integers/s, cands=%llu runs=%llu\n", el, (double)(HI - LO) / el,
            (unsigned long long)stat_cand, (unsigned long long)stat_runs);
  }
  return 0;
}
