// a174862_gpu.mm — Apple Metal (GPU) scanner for OEIS A174862. Host side; kernels: sieve_v3.metal.
//
// a(n) = smallest prime p such that S(p) = sum of q^2 over all primes q <= p is divisible by 10^n.
//
// THEORY OF OPERATION
// -------------------
// Same job and same command line as the CPU scanner (../a174862.cpp): walk the primes of
// [pos, stop) in order, keep S mod 10^18, report primes whose S has >= record_min trailing zeros.
// The GPU does it in ONE pass: a parallel prefix scan over each sieved round gives every prime its
// running sum directly, so (unlike the CPU) no separate pass is needed to learn chunk offsets.
//
// Work decomposition (see sieve_v3.metal for the kernels):
//   block (CLI) -> chunks of `chunk` numbers (1e10; the unit of the $CSUMS cache) -> rounds of
//   30*L ~ 1.0e9 numbers, the unit of sieving and scanning. A chunk [clo, chi) starts its rounds
//   at B0 = clo rounded down to a multiple of 30; numbers outside [clo, chi) are masked in the
//   scan kernels, so rounds may overrun the chunk.
// Per round the host enqueues: large_mark (x8 classes) -> block_sieve -> scanA -> scanB ->
//   [scanC -> scanD when hits are wanted] -> med_update.
// Sieve state (next hit of every (prime, class)) persists across rounds and chunks in device
// memory. A chunk either recomputes it (init_offsets) or shifts it from the previous chunk's end
// (rebase). The running S lives in a device buffer (Scur) and is chained across all command
// buffers, so the host never waits inside a block. After each chunk a blit copies Scur into a
// per-chunk result slot; the host reads all slots at the end of the block (chunk sums for $CSUMS,
// final S for the state file). Up to 4 command buffers (chunks) are in flight.
//
// Sieving primes: 7 .. sqrt(stop + one round), from primesieve.
//   small   (< 1024)     threadgroup sieve, split into balanced (phase, stride) tasks
//   medium  (1024 .. PL) threadgroup sieve, one prime per thread at a time
//   large   (> PL)       device-bitmap marks (large_mark)
// PL = 2^21 by default (env GPU_PL); about the fastest split on the M4 Max and M2 Ultra.
//
// USAGE   (identical to a174862.cpp; the threads argument is ignored)
//   a174862_gpu <state_file> <stop> <chunk> <block> <threads> <record_min>
//   record_min = 0: pass-1-only. Append chunk sums to $CSUMS and print "RANGE_END pos D_TOTAL S".
//   record_min = 1..18: print "HIT p=.. v=.." for every prime with v >= record_min (sorted per block).
//   env CSUMS     chunk-sum cache file. Only written (pass-1-only); a full scan ignores it but
//                 prints a "loaded" line because coord.py expects one.
//   env GPU_PL    medium/large prime cutoff (>= 1024).
//   env GPU_BENCH print throughput per block.  env GPU_PROFILE  time each kernel group (slow).
// Requirements: pos > sqrt(stop) (no sieving prime may lie in the scanned range) and pos >= 1e9.
// Output lines on stdout/stderr are parsed by coord.py, so keep their format stable.
#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#include <primesieve.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <map>
#include <string>
#include <vector>
#include <mach-o/dyld.h>

static const uint64_t M18 = 1000000000000000000ULL;
// Must match the #defines in sieve_v3.metal.
static const uint32_t LOGL = 25, L = 1u << LOGL, LW = L / 32, BLK = 1u << 18, NBLK = L / BLK;
static const uint32_t MAXH = 1u << 20;   // hits per block (far above the ~20 seen at record_min 11)
static const uint32_t MAXC = 1u << 18;   // scanC candidates per round (~17K at record_min 11)

// Kernel parameters; must match struct Params in sieve_v3.metal byte for byte.
struct Params {
  uint64_t B0, lo, hi;
  uint32_t ntasks, nsmall, nmed, nlarge, mask, rmin, pad0, pad1;
};

// a^{-1} mod m (extended Euclid); a and m coprime.
static uint32_t inv_mod(uint32_t a, uint32_t m) {
  int64_t t = 0, nt = 1, r = m, nr = a % m;
  while (nr) { int64_t q = r / nr; std::swap(t, nt); nt -= q * t; std::swap(r, nr); nr -= q * r; }
  if (t < 0) t += m;
  return (uint32_t)t;
}

// Directory of this executable (the .metal source is loaded from there at startup).
static std::string exe_dir() {
  char buf[4096]; uint32_t sz = sizeof buf;
  if (_NSGetExecutablePath(buf, &sz) != 0) return ".";
  std::string s(buf);
  size_t k = s.rfind('/');
  return k == std::string::npos ? "." : s.substr(0, k);
}

// Atomically replace the state file with "pos S".
static void save_state(const char* sf, uint64_t pos, uint64_t S) {
  char tmp[1024];
  snprintf(tmp, sizeof tmp, "%s.tmp", sf);
  FILE* f = fopen(tmp, "w");
  if (!f) { perror(tmp); exit(4); }
  fprintf(f, "%llu %llu\n", (unsigned long long)pos, (unsigned long long)S);
  fclose(f);
  if (rename(tmp, sf) != 0) { perror(sf); exit(4); }
}

int main(int argc, char** argv) {
  @autoreleasepool {
    if (argc < 7) { fprintf(stderr, "usage: a174862_gpu <state_file> <stop> <chunk> <block> <threads> <record_min>\n"); return 1; }
    const char* sf = argv[1];
    uint64_t stop = strtoull(argv[2], 0, 10);
    uint64_t chunk = strtoull(argv[3], 0, 10);
    uint64_t block = strtoull(argv[4], 0, 10);
    int rmin = atoi(argv[6]);
    if (chunk == 0 || block == 0 || rmin < 0) { fprintf(stderr, "chunk and block must be > 0, record_min >= 0\n"); return 1; }
    const char* cpath = getenv("CSUMS");
    // Small primes (< 1024) are sieved with the medium-prime offsets, so the cutoff must not be lower.
    uint32_t PL = std::max<uint32_t>(1024, getenv("GPU_PL") ? (uint32_t)atol(getenv("GPU_PL")) : (1u << 21));
    bool bench = getenv("GPU_BENCH") != nullptr;
    bool prof = getenv("GPU_PROFILE") != nullptr;   // time each kernel group in its own command buffer

    // State file: missing = start at 0; present but unreadable = error (never silently restart).
    uint64_t pos = 0, S = 0;
    if (FILE* f = fopen(sf, "r")) {
      if (fscanf(f, "%llu %llu", (unsigned long long*)&pos, (unsigned long long*)&S) != 2) { fprintf(stderr, "cannot parse state file %s\n", sf); return 1; }
      fclose(f);
    }
    fprintf(stderr, "start pos=%llu S=%llu\n", (unsigned long long)pos, (unsigned long long)S);
    if (cpath) fprintf(stderr, "loaded 0 cached chunk sums (gpu single pass)\n");

    // Sieving primes 7 .. sqrt(stop + one round): rounds may overrun the chunk end (those numbers
    // are masked). Every sieving prime must lie below the scanned range, or it would be crossed
    // off as a multiple of itself.
    uint64_t sq = (uint64_t)sqrtl((long double)(stop + 30ull * L)) + 2;
    if (pos <= sq || pos < 1000000000ULL) {
      fprintf(stderr, "start (%llu) must exceed sqrt(stop) (%llu) and 1e9\n", (unsigned long long)pos, (unsigned long long)sq);
      return 1;
    }
    if (sq >= 0xFFFFFFFFull - L) { fprintf(stderr, "stop too large for 32-bit sieving primes\n"); return 1; }
    std::vector<uint32_t> pr;
    primesieve::generate_primes(7, sq, &pr);
    uint32_t n = (uint32_t)pr.size();
    uint32_t nsmall = (uint32_t)(std::lower_bound(pr.begin(), pr.end(), 1024u) - pr.begin());
    uint32_t nmed = (uint32_t)(std::upper_bound(pr.begin(), pr.end(), PL) - pr.begin());
    uint32_t nlarge = n - nmed;
    std::vector<uint32_t> inv(n);
    for (uint32_t i = 0; i < n; i++) inv[i] = inv_mod(30 % pr[i], pr[i]);

    // Metal setup: compile the kernels from source at runtime, build one pipeline per kernel.
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    if (!dev) { fprintf(stderr, "no Metal device\n"); return 1; }
    NSError* err = nil;
    std::string mpath = exe_dir() + "/sieve_v3.metal";
    NSString* srcs = [NSString stringWithContentsOfFile:[NSString stringWithUTF8String:mpath.c_str()] encoding:NSUTF8StringEncoding error:&err];
    if (!srcs) { fprintf(stderr, "cannot read %s\n", mpath.c_str()); return 1; }
    MTLCompileOptions* opt = [MTLCompileOptions new];
    id<MTLLibrary> lib = [dev newLibraryWithSource:srcs options:opt error:&err];
    if (!lib) { fprintf(stderr, "compile: %s\n", [[err description] UTF8String]); return 1; }
    auto pso = [&](const char* name) {
      NSError* e = nil;
      id<MTLComputePipelineState> p = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:[NSString stringWithUTF8String:name]] error:&e];
      if (!p) { fprintf(stderr, "pso %s: %s\n", name, [[e description] UTF8String]); exit(1); }
      return p;
    };
    id<MTLComputePipelineState> pInit = pso("init_offsets"), pRebase = pso("rebase"), pMed = pso("med_update"), pLarge = pso("large_mark"),
        pBlock = pso("block_sieve"), pA = pso("scanA"), pB = pso("scanB"), pC = pso("scanC"), pD = pso("scanD");
    // Threadgroup sizes: powers of two (the reductions need it), at most 1024 (threadgroup arrays).
    // scanA and scanC must share one size: scanD rebuilds threadgroup membership from it.
    auto pow2floor = [](NSUInteger x) { NSUInteger r = 1; while (r * 2 <= x) r *= 2; return r; };
    NSUInteger tgBlock = std::min<NSUInteger>(1024, pow2floor(pBlock.maxTotalThreadsPerThreadgroup));
    NSUInteger tgScan = std::min<NSUInteger>({1024, pow2floor(pA.maxTotalThreadsPerThreadgroup), pow2floor(pC.maxTotalThreadsPerThreadgroup)});
    NSUInteger tgB = std::min<NSUInteger>(1024, pow2floor(pB.maxTotalThreadsPerThreadgroup));
    uint32_t NT = (uint32_t)(LW / tgScan);   // scan threadgroups per round
    uint32_t tgScan32 = (uint32_t)tgScan;

    // Small-prime tasks: prime i gets m (phase, stride = m) tasks so that each of the tgBlock
    // threads of a block does about the same number of crossings.
    double tot = 0;
    for (uint32_t i = 0; i < nsmall; i++) tot += (double)BLK / pr[i];
    double per = tot / (double)tgBlock;
    std::vector<uint32_t> tasks;  // uint4 (idx, phase, stride, 0)
    for (uint32_t i = 0; i < nsmall; i++) {
      uint32_t m = std::max<uint32_t>(1, (uint32_t)llround((double)BLK / pr[i] / per));
      for (uint32_t ph = 0; ph < m; ph++) { tasks.push_back(i); tasks.push_back(ph); tasks.push_back(m); tasks.push_back(0); }
    }
    uint32_t ntasks = (uint32_t)tasks.size() / 4;
    fprintf(stderr, "sieving primes to %llu: small %u medium %u large %u tasks %u\n",
            (unsigned long long)sq, nsmall, nmed - nsmall, nlarge, ntasks);
    fprintf(stderr, "%s: tg block=%lu scan=%lu scanB=%lu\n", [[dev name] UTF8String], (unsigned long)tgBlock, (unsigned long)tgScan, (unsigned long)tgB);

    // Buffers. Shared = CPU-visible (inputs, results, counters); private = GPU-only working state.
    auto shared = MTLResourceStorageModeShared, priv = MTLResourceStorageModePrivate;
    id<MTLBuffer> bPrimes = [dev newBufferWithBytes:pr.data() length:std::max<size_t>(4, n * 4ull) options:shared];
    id<MTLBuffer> bInv = [dev newBufferWithBytes:inv.data() length:std::max<size_t>(4, n * 4ull) options:shared];
    id<MTLBuffer> bTasks = [dev newBufferWithBytes:tasks.data() length:tasks.size() * 4 options:shared];
    id<MTLBuffer> bMedJ0 = [dev newBufferWithLength:std::max<size_t>(4, 8ull * nmed * 4) options:priv];    // [8][nmed]
    id<MTLBuffer> bLarge = [dev newBufferWithLength:std::max<size_t>(4, 8ull * nlarge * 4) options:priv];  // [8][nlarge]
    id<MTLBuffer> bBm = [dev newBufferWithLength:8ull * LW * 4 options:priv];     // large marks (cleared by block_sieve)
    id<MTLBuffer> bFin = [dev newBufferWithLength:8ull * LW * 4 options:priv];    // sieve result, 1 = prime
    id<MTLBuffer> bTgsum = [dev newBufferWithLength:(size_t)NT * 8 options:priv];
    id<MTLBuffer> bTgoff = [dev newBufferWithLength:(size_t)NT * 8 options:priv];
    id<MTLBuffer> bScur = [dev newBufferWithLength:8 options:shared];             // running S (mod 1e18)
    id<MTLBuffer> bHitcnt = [dev newBufferWithLength:4 options:shared];
    id<MTLBuffer> bHits = [dev newBufferWithLength:(size_t)MAXH * 16 options:shared];
    id<MTLBuffer> bCcnt = [dev newBufferWithLength:4 options:shared];             // candidates this round
    id<MTLBuffer> bCand = [dev newBufferWithLength:(size_t)MAXC * 32 options:priv];
    id<MTLBuffer> bCovf = [dev newBufferWithLength:4 options:shared];             // candidate-queue overflow flag
    id<MTLCommandQueue> q = [dev newCommandQueue];
    {
      id<MTLCommandBuffer> cb = [q commandBuffer];
      id<MTLBlitCommandEncoder> be = [cb blitCommandEncoder];
      [be fillBuffer:bBm range:NSMakeRange(0, bBm.length) value:0];
      [be endEncoding];
      [cb commit]; [cb waitUntilCompleted];
    }
    *(uint64_t*)bScur.contents = S;
    uint32_t maxh = MAXH, maxc = MAXC;

    uint64_t Eprev = 0;   // end of the previous chunk's rounds (the sieve state is relative to it)
    std::map<std::string, double> ptime;
    while (pos < stop) {
      auto t0 = std::chrono::steady_clock::now();
      uint64_t bstart = pos;
      uint64_t bend = std::min(stop, pos + block);
      size_t nc = (bend - pos + chunk - 1) / chunk;
      id<MTLBuffer> bRes = [dev newBufferWithLength:nc * 8 options:shared];   // S after each chunk
      *(uint32_t*)bHitcnt.contents = 0;
      *(uint32_t*)bCovf.contents = 0;
      std::deque<id<MTLCommandBuffer>> inflight;
      for (size_t c = 0; c < nc; c++) @autoreleasepool {   // release each chunk's command objects
        uint64_t clo = pos + c * chunk, chi = std::min(bend, clo + chunk);
        uint64_t B0 = clo - clo % 30;
        uint32_t rounds = (uint32_t)((chi - B0 + 30ull * L - 1) / (30ull * L));
        Params P{B0, clo, chi, ntasks, nsmall, nmed, nlarge, (rmin > 0 ? ((1u << std::min(rmin, 18)) - 1) : 0u), (uint32_t)rmin, 0, 0};
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
        // GPU_PROFILE: end the command buffer after each kernel group and charge its GPU time
        // to that group (serializes everything; for measurement only).
        auto split = [&](const char* cat) {
          if (!prof) return;
          [e endEncoding];
          [cb commit];
          [cb waitUntilCompleted];
          ptime[cat] += cb.GPUEndTime - cb.GPUStartTime;
          cb = [q commandBuffer];
          e = [cb computeCommandEncoder];
        };
        // Sieve state for this chunk: fresh (first chunk, or a gap) or shifted from the previous
        // chunk, whose rounds ended at Eprev >= B0.
        if (Eprev == 0 || B0 > Eprev || Eprev - B0 >= 30ull * L) {
          [e setComputePipelineState:pInit];
          [e setBuffer:bPrimes offset:0 atIndex:0];
          [e setBuffer:bInv offset:0 atIndex:1];
          [e setBuffer:bMedJ0 offset:0 atIndex:2];
          [e setBuffer:bLarge offset:0 atIndex:3];
          [e setBytes:&P length:sizeof P atIndex:4];
          [e dispatchThreads:MTLSizeMake(n, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        } else {
          uint32_t delta = (uint32_t)((Eprev - B0) / 30);
          [e setComputePipelineState:pRebase];
          [e setBuffer:bPrimes offset:0 atIndex:0];
          [e setBuffer:bMedJ0 offset:0 atIndex:1];
          [e setBuffer:bLarge offset:0 atIndex:2];
          [e setBytes:&P length:sizeof P atIndex:3];
          [e setBytes:&delta length:4 atIndex:4];
          [e dispatchThreads:MTLSizeMake(8ull * (nmed + nlarge), 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        }
        Eprev = B0 + (uint64_t)rounds * 30ull * L;
        split("init");
        for (uint32_t r = 0; r < rounds; r++) {
          P.B0 = B0 + (uint64_t)r * 30ull * L;
          if (nlarge) {   // large primes: one dispatch per class so each touches a single 4 MB bitmap
            [e setComputePipelineState:pLarge];
            [e setBuffer:bPrimes offset:nmed * 4ull atIndex:0];
            [e setBytes:&P length:sizeof P atIndex:3];
            for (uint32_t k = 0; k < 8; k++) {
              [e setBuffer:bLarge offset:(uint64_t)k * nlarge * 4 atIndex:1];
              [e setBuffer:bBm offset:(uint64_t)k * LW * 4 atIndex:2];
              [e dispatchThreads:MTLSizeMake(nlarge, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            }
            split("large");
          }
          [e setComputePipelineState:pBlock];   // small + medium primes, all 8 classes
          [e setBuffer:bPrimes offset:0 atIndex:0];
          [e setBuffer:bMedJ0 offset:0 atIndex:1];
          [e setBuffer:bTasks offset:0 atIndex:2];
          [e setBuffer:bBm offset:0 atIndex:3];
          [e setBuffer:bFin offset:0 atIndex:4];
          [e setBytes:&P length:sizeof P atIndex:5];
          [e dispatchThreadgroups:MTLSizeMake(8 * NBLK, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgBlock, 1, 1)];
          split("block");

          [e setComputePipelineState:pA];       // threadgroup totals
          [e setBuffer:bFin offset:0 atIndex:0];
          [e setBuffer:bTgsum offset:0 atIndex:2];
          [e setBytes:&P length:sizeof P atIndex:3];
          [e dispatchThreads:MTLSizeMake(LW, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgScan, 1, 1)];
          split("scanA");

          [e setComputePipelineState:pB];       // prefix over threadgroups, advance running S
          [e setBuffer:bTgsum offset:0 atIndex:0];
          [e setBuffer:bTgoff offset:0 atIndex:1];
          [e setBuffer:bScur offset:0 atIndex:2];
          [e setBytes:&NT length:4 atIndex:3];
          [e setBuffer:bCcnt offset:0 atIndex:4];
          [e dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgB, 1, 1)];
          split("scanB");

          if (rmin > 0) {                       // per-prime test (not needed for pass-1-only)
            [e setComputePipelineState:pC];
            [e setBuffer:bFin offset:0 atIndex:0];
            [e setBuffer:bTgoff offset:0 atIndex:2];
            [e setBuffer:bCcnt offset:0 atIndex:3];
            [e setBuffer:bCand offset:0 atIndex:4];
            [e setBytes:&P length:sizeof P atIndex:5];
            [e setBytes:&maxc length:4 atIndex:6];
            [e dispatchThreads:MTLSizeMake(LW, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgScan, 1, 1)];
            split("scanC");
            [e setComputePipelineState:pD];
            [e setBuffer:bFin offset:0 atIndex:0];
            [e setBuffer:bCcnt offset:0 atIndex:1];
            [e setBuffer:bCand offset:0 atIndex:2];
            [e setBuffer:bHitcnt offset:0 atIndex:3];
            [e setBuffer:bHits offset:0 atIndex:4];
            [e setBytes:&P length:sizeof P atIndex:5];
            [e setBytes:&maxh length:4 atIndex:6];
            [e setBuffer:bTgoff offset:0 atIndex:7];
            [e setBytes:&tgScan32 length:4 atIndex:8];
            [e setBuffer:bCovf offset:0 atIndex:9];
            [e setBytes:&maxc length:4 atIndex:10];
            [e dispatchThreads:MTLSizeMake(maxc, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            split("scanD");
          }
          {                                     // medium offsets -> next round (also after the last
            [e setComputePipelineState:pMed];   // round, so the state is relative to Eprev)
            [e setBuffer:bPrimes offset:0 atIndex:0];
            [e setBuffer:bMedJ0 offset:0 atIndex:1];
            [e setBytes:&P length:sizeof P atIndex:2];
            [e dispatchThreads:MTLSizeMake(8ull * nmed, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            split("med");
          }
        }
        [e endEncoding];
        id<MTLBlitCommandEncoder> be = [cb blitCommandEncoder];   // record S after this chunk
        [be copyFromBuffer:bScur sourceOffset:0 toBuffer:bRes destinationOffset:c * 8 size:8];
        [be endEncoding];
        [cb commit];
        inflight.push_back(cb);
        while (inflight.size() > 3) {
          [inflight.front() waitUntilCompleted];
          if (inflight.front().status == MTLCommandBufferStatusError) { fprintf(stderr, "GPU error: %s\n", [[inflight.front().error description] UTF8String]); return 2; }
          inflight.pop_front();
        }
      }
      while (!inflight.empty()) {
        [inflight.front() waitUntilCompleted];
        if (inflight.front().status == MTLCommandBufferStatusError) { fprintf(stderr, "GPU error: %s\n", [[inflight.front().error description] UTF8String]); return 2; }
        inflight.pop_front();
      }
      if (*(uint32_t*)bCovf.contents) {
        fprintf(stderr, "candidate queue overflow (more than %u filter passes in a round): use a larger record_min\n", MAXC);
        return 3;
      }
      const uint64_t* res = (const uint64_t*)bRes.contents;
      if (rmin == 0 && cpath) {   // chunk sums = differences of consecutive running sums
        FILE* f = fopen(cpath, "a");
        if (!f) { perror(cpath); return 4; }
        uint64_t prev = S;
        for (size_t c = 0; c < nc; c++) {
          uint64_t clo = pos + c * chunk, chi = std::min(bend, clo + chunk);
          fprintf(f, "%llu %llu %llu\n", (unsigned long long)clo, (unsigned long long)chi, (unsigned long long)((res[c] + M18 - prev) % M18));
          prev = res[c];
        }
        fclose(f);
      }
      if (rmin > 0) {
        uint32_t nh = *(uint32_t*)bHitcnt.contents;
        if (nh > MAXH) { fprintf(stderr, "hit buffer overflow (%u)\n", nh); return 3; }
        const uint64_t* h = (const uint64_t*)bHits.contents;
        std::vector<std::pair<uint64_t, uint64_t>> hv;
        for (uint32_t i = 0; i < nh; i++) hv.push_back({h[2 * i], h[2 * i + 1]});
        std::sort(hv.begin(), hv.end());
        for (auto& x : hv) printf("HIT p=%llu v=%llu\n", (unsigned long long)x.first, (unsigned long long)x.second);
        fflush(stdout);
      }
      pos = bend;
      S = res[nc - 1];
      if (rmin == 0) { printf("RANGE_END %llu D_TOTAL %llu\n", (unsigned long long)pos, (unsigned long long)S); fflush(stdout); }
      save_state(sf, pos, S);
      double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      fprintf(stderr, "block done pos=%llu S=%llu %.1fs\n", (unsigned long long)pos, (unsigned long long)S, secs);
      if (prof) {
        double tot = 0;
        for (auto& kv : ptime) tot += kv.second;
        for (auto& kv : ptime) fprintf(stderr, "  %-6s %8.3f s  %5.1f%%\n", kv.first.c_str(), kv.second, 100 * kv.second / tot);
        ptime.clear();
      }
      if (bench) fprintf(stderr, "  %.3e numbers/s\n", (double)(bend - bstart) / secs);
    }
  }
  return 0;
}
