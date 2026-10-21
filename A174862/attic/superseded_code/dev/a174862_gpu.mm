// A174862 GPU (Metal) scanner. Same CLI/state/CSUMS conventions as ../a174862.cpp:
//   a174862_gpu <state_file> <stop> <chunk> <block> <threads(ignored)> <record_min>
// record_min = 0: pass-1-only (chunk sums; appended to $CSUMS if set).
// Otherwise single pass: every prefix sum is tested; hits with v >= record_min printed.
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
static const uint32_t LOGL = 25, L = 1u << LOGL, LW = L / 32, BLK = 1u << 18, NBLK = L / BLK;
static const uint32_t MAXH = 1u << 20;

struct Params {
  uint64_t B0, lo, hi;
  uint32_t ntasks, nsmall, nmed, nlarge, mask, rmin, pad0, pad1;
};

static uint32_t inv_mod(uint32_t a, uint32_t m) {
  int64_t t = 0, nt = 1, r = m, nr = a % m;
  while (nr) { int64_t q = r / nr; std::swap(t, nt); nt -= q * t; std::swap(r, nr); nr -= q * r; }
  if (t < 0) t += m;
  return (uint32_t)t;
}

static std::string exe_dir() {
  char buf[4096]; uint32_t sz = sizeof buf;
  if (_NSGetExecutablePath(buf, &sz) != 0) return ".";
  std::string s(buf);
  size_t k = s.rfind('/');
  return k == std::string::npos ? "." : s.substr(0, k);
}

int main(int argc, char** argv) {
  @autoreleasepool {
    if (argc < 7) { fprintf(stderr, "usage: state stop chunk block threads rmin\n"); return 1; }
    const char* sf = argv[1];
    uint64_t stop = strtoull(argv[2], 0, 10);
    uint64_t chunk = strtoull(argv[3], 0, 10);
    uint64_t block = strtoull(argv[4], 0, 10);
    int rmin = atoi(argv[6]);
    const char* cpath = getenv("CSUMS");
    uint32_t PL = getenv("GPU_PL") ? (uint32_t)atoi(getenv("GPU_PL")) : (1u << 21);
    bool bench = getenv("GPU_BENCH") != nullptr;

    uint64_t pos = 0, S = 0;
    if (FILE* f = fopen(sf, "r")) {
      if (fscanf(f, "%llu %llu", (unsigned long long*)&pos, (unsigned long long*)&S) != 2) { pos = 0; S = 0; }
      fclose(f);
    }
    fprintf(stderr, "start pos=%llu S=%llu\n", (unsigned long long)pos, (unsigned long long)S);
    if (cpath) fprintf(stderr, "loaded 0 cached chunk sums (gpu single pass)\n");

    // sieving primes 7 .. sqrt(stop + 30L) (rounds may overrun the chunk end; those numbers are masked)
    uint64_t sq = (uint64_t)sqrtl((long double)(stop + 30ull * L)) + 2;
    if ((long double)pos * pos <= (long double)stop + 30.0L * L || pos < 1000000000ULL) {
      fprintf(stderr, "start must exceed sqrt(stop) and 1e9\n"); return 1;
    }
    std::vector<uint32_t> pr;
    primesieve::generate_primes(7, sq, &pr);
    uint32_t n = (uint32_t)pr.size();
    uint32_t nsmall = (uint32_t)(std::lower_bound(pr.begin(), pr.end(), 1024u) - pr.begin());
    uint32_t nmed = (uint32_t)(std::upper_bound(pr.begin(), pr.end(), PL) - pr.begin());
    uint32_t nlarge = n - nmed;
    std::vector<uint32_t> inv(n);
    for (uint32_t i = 0; i < n; i++) inv[i] = inv_mod(30 % pr[i], pr[i]);
    // small-prime tasks: split each small prime's hits across several threads
    double tot = 0;
    for (uint32_t i = 0; i < nsmall; i++) tot += (double)BLK / pr[i];
    double per = tot / 1024.0;
    std::vector<uint32_t> tasks;  // uint4 (idx, phase, stride, 0)
    for (uint32_t i = 0; i < nsmall; i++) {
      uint32_t m = std::max<uint32_t>(1, (uint32_t)llround((double)BLK / pr[i] / per));
      for (uint32_t ph = 0; ph < m; ph++) { tasks.push_back(i); tasks.push_back(ph); tasks.push_back(m); tasks.push_back(0); }
    }
    uint32_t ntasks = (uint32_t)tasks.size() / 4;
    fprintf(stderr, "sieving primes to %llu: small %u medium %u large %u tasks %u\n",
            (unsigned long long)sq, nsmall, nmed - nsmall, nlarge, ntasks);

    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    NSError* err = nil;
    std::string mpath = exe_dir() + "/sieve.metal";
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
    id<MTLComputePipelineState> pInit = pso("init_offsets"), pMed = pso("med_update"), pLarge = pso("large_mark"),
        pBlock = pso("block_sieve"), pA = pso("scanA"), pB = pso("scanB"), pC = pso("scanC");
    auto pow2floor = [](NSUInteger x) { NSUInteger r = 1; while (r * 2 <= x) r *= 2; return r; };
    NSUInteger tgBlock = std::min<NSUInteger>(1024, pow2floor(pBlock.maxTotalThreadsPerThreadgroup));
    NSUInteger tgScan = std::min<NSUInteger>({1024, pow2floor(pA.maxTotalThreadsPerThreadgroup), pow2floor(pC.maxTotalThreadsPerThreadgroup)});
    NSUInteger tgB = std::min<NSUInteger>(1024, pow2floor(pB.maxTotalThreadsPerThreadgroup));
    uint32_t NT = (uint32_t)(LW / tgScan);
    fprintf(stderr, "%s: tg block=%lu scan=%lu scanB=%lu\n", [[dev name] UTF8String], (unsigned long)tgBlock, (unsigned long)tgScan, (unsigned long)tgB);

    auto shared = MTLResourceStorageModeShared, priv = MTLResourceStorageModePrivate;
    id<MTLBuffer> bPrimes = [dev newBufferWithBytes:pr.data() length:std::max<size_t>(4, n * 4ull) options:shared];
    id<MTLBuffer> bInv = [dev newBufferWithBytes:inv.data() length:std::max<size_t>(4, n * 4ull) options:shared];
    id<MTLBuffer> bTasks = [dev newBufferWithBytes:tasks.data() length:tasks.size() * 4 options:shared];
    id<MTLBuffer> bMedJ0 = [dev newBufferWithLength:std::max<size_t>(4, 8ull * nmed * 4) options:priv];
    id<MTLBuffer> bLarge = [dev newBufferWithLength:std::max<size_t>(4, 8ull * nlarge * 4) options:priv];
    id<MTLBuffer> bBm = [dev newBufferWithLength:8ull * LW * 4 options:priv];
    id<MTLBuffer> bFin = [dev newBufferWithLength:8ull * LW * 4 options:priv];
    id<MTLBuffer> bCt = [dev newBufferWithLength:(size_t)LW * 8 options:priv];
    id<MTLBuffer> bTgsum = [dev newBufferWithLength:(size_t)NT * 8 options:priv];
    id<MTLBuffer> bTgoff = [dev newBufferWithLength:(size_t)NT * 8 options:priv];
    id<MTLBuffer> bScur = [dev newBufferWithLength:8 options:shared];
    id<MTLBuffer> bHitcnt = [dev newBufferWithLength:4 options:shared];
    id<MTLBuffer> bHits = [dev newBufferWithLength:(size_t)MAXH * 16 options:shared];
    id<MTLCommandQueue> q = [dev newCommandQueue];
    {
      id<MTLCommandBuffer> cb = [q commandBuffer];
      id<MTLBlitCommandEncoder> be = [cb blitCommandEncoder];
      [be fillBuffer:bBm range:NSMakeRange(0, bBm.length) value:0];
      [be endEncoding];
      [cb commit]; [cb waitUntilCompleted];
    }
    *(uint64_t*)bScur.contents = S;
    uint32_t maxh = MAXH;

    bool prof = getenv("GPU_PROFILE") != nullptr;   // time each kernel group in its own command buffer
    std::map<std::string, double> ptime;
    while (pos < stop) {
      auto t0 = std::chrono::steady_clock::now();
      uint64_t bstart = pos;
      uint64_t bend = std::min(stop, pos + block);
      size_t nc = (bend - pos + chunk - 1) / chunk;
      id<MTLBuffer> bRes = [dev newBufferWithLength:nc * 8 options:shared];
      *(uint32_t*)bHitcnt.contents = 0;
      std::deque<id<MTLCommandBuffer>> inflight;
      for (size_t c = 0; c < nc; c++) {
        uint64_t clo = pos + c * chunk, chi = std::min(bend, clo + chunk);
        uint64_t B0 = clo - clo % 30;
        uint32_t rounds = (uint32_t)((chi - B0 + 30ull * L - 1) / (30ull * L));
        Params P{B0, clo, chi, ntasks, nsmall, nmed, nlarge, (rmin > 0 ? ((1u << std::min(rmin, 18)) - 1) : 0u), (uint32_t)rmin, 0, 0};
        id<MTLCommandBuffer> cb = [q commandBuffer];
        id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
        auto split = [&](const char* cat) {
          if (!prof) return;
          [e endEncoding];
          [cb commit];
          [cb waitUntilCompleted];
          ptime[cat] += cb.GPUEndTime - cb.GPUStartTime;
          cb = [q commandBuffer];
          e = [cb computeCommandEncoder];
        };
        [e setComputePipelineState:pInit];
        [e setBuffer:bPrimes offset:0 atIndex:0];
        [e setBuffer:bInv offset:0 atIndex:1];
        [e setBuffer:bMedJ0 offset:0 atIndex:2];
        [e setBuffer:bLarge offset:0 atIndex:3];
        [e setBytes:&P length:sizeof P atIndex:4];
        [e dispatchThreads:MTLSizeMake(n, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        split("init");
        for (uint32_t r = 0; r < rounds; r++) {
          P.B0 = B0 + (uint64_t)r * 30ull * L;
          if (nlarge) {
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
          [e setComputePipelineState:pBlock];
          [e setBuffer:bPrimes offset:0 atIndex:0];
          [e setBuffer:bMedJ0 offset:0 atIndex:1];
          [e setBuffer:bTasks offset:0 atIndex:2];
          [e setBuffer:bBm offset:0 atIndex:3];
          [e setBuffer:bFin offset:0 atIndex:4];
          [e setBytes:&P length:sizeof P atIndex:5];
          [e dispatchThreadgroups:MTLSizeMake(8 * NBLK, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgBlock, 1, 1)];
          split("block");

          [e setComputePipelineState:pA];
          [e setBuffer:bFin offset:0 atIndex:0];
          [e setBuffer:bCt offset:0 atIndex:1];
          [e setBuffer:bTgsum offset:0 atIndex:2];
          [e setBytes:&P length:sizeof P atIndex:3];
          [e dispatchThreads:MTLSizeMake(LW, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgScan, 1, 1)];
          split("scanA");

          [e setComputePipelineState:pB];
          [e setBuffer:bTgsum offset:0 atIndex:0];
          [e setBuffer:bTgoff offset:0 atIndex:1];
          [e setBuffer:bScur offset:0 atIndex:2];
          [e setBytes:&NT length:4 atIndex:3];
          [e dispatchThreadgroups:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgB, 1, 1)];
          split("scanB");

          if (rmin > 0) {
            [e setComputePipelineState:pC];
            [e setBuffer:bFin offset:0 atIndex:0];
            [e setBuffer:bCt offset:0 atIndex:1];
            [e setBuffer:bTgoff offset:0 atIndex:2];
            [e setBuffer:bHitcnt offset:0 atIndex:3];
            [e setBuffer:bHits offset:0 atIndex:4];
            [e setBytes:&P length:sizeof P atIndex:5];
            [e setBytes:&maxh length:4 atIndex:6];
            [e dispatchThreads:MTLSizeMake(LW, 1, 1) threadsPerThreadgroup:MTLSizeMake(tgScan, 1, 1)];
            split("scanC");
          }
          if (r + 1 < rounds) {
            [e setComputePipelineState:pMed];
            [e setBuffer:bPrimes offset:0 atIndex:0];
            [e setBuffer:bMedJ0 offset:0 atIndex:1];
            [e setBytes:&P length:sizeof P atIndex:2];
            [e dispatchThreads:MTLSizeMake(8ull * nmed, 1, 1) threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            split("med");
          }
        }
        [e endEncoding];
        id<MTLBlitCommandEncoder> be = [cb blitCommandEncoder];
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
      const uint64_t* res = (const uint64_t*)bRes.contents;
      if (rmin == 0 && cpath) {
        FILE* f = fopen(cpath, "a");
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
      char tmp[1024];
      snprintf(tmp, sizeof tmp, "%s.tmp", sf);
      FILE* f = fopen(tmp, "w");
      fprintf(f, "%llu %llu\n", (unsigned long long)pos, (unsigned long long)S);
      fclose(f);
      rename(tmp, sf);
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
