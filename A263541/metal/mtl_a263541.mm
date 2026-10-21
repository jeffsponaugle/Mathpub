// mtl_a263541.mm - Metal (Apple GPU) chunk worker for OEIS A263541.
// Port of ../gpu/gpu_a263541.cu with the same stdin protocol:
//   C id a b  -> SUM id a b idx0 K0 c m Lhi Llo first last
//   S id hi lo -> HIT id k q ... DONE id ;  Q quits when idle.  Test: -t a b S0hi S0lo
// The kernels (kernels.metal, next to the binary or given with -k) are compiled at start-up.
// The sieve runs on the GPU; the 128-bit sums and the k | S(k) checks run on the CPU
// threads over the shared (unified-memory) list of prime-indexed primes.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <cinttypes>
#include <ctime>
#include <string>
#include <vector>
#include <deque>
#include <map>
#include <mutex>
#include <condition_variable>
#include <thread>
#include <future>
#include <algorithm>
#include <atomic>
#include <unistd.h>
#include <primesieve.h>
#include <primecount.h>

typedef uint64_t u64; typedef uint32_t u32; typedef uint8_t u8; typedef int64_t i64; typedef int32_t i32;
typedef unsigned __int128 u128;

static int SEG_LOG = 15, NSEG_LOG = 7, NSUB = 16, BIN_CAP = 256, SCAP = 4096;
static u32 QSPLIT = 1u << 19, QL2 = 1u << 25, PWARP = 2048;
static u64 SEG_K, NSEG, SEG_WORDS, SUB_K, SUB_WORDS, SUPER_K;
static int g_verbose = 0, g_cputhreads = 6, g_batch = 16, g_skip = 0;   /* g_skip (debug timing): 1 rank, 2 small, 4 medium, 8 large, 16 segment */

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
static u64 isqrt_u64(u64 x) { u64 r = (u64)sqrtl((long double)x); while (r * r > x) r--; while ((r + 1) * (r + 1) <= x) r++; return r; }
static void die(const char *m) { fprintf(stderr, "fatal: %s\n", m); exit(1); }

static const int W8[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static int WIDX[30];
struct Wheel { i32 WC[8][8]; i32 DKM[8][8]; i32 DKC[8][8]; u8 WJ[8][8]; };
static Wheel WH;

static void wheel_init(void)
{
    for (int i = 0; i < 30; i++) WIDX[i] = -1;
    for (int i = 0; i < 8; i++) WIDX[W8[i]] = i;
    for (int wi = 0; wi < 8; wi++) {
        int w = W8[wi];
        for (int u = 0; u < 8; u++) { int wm = w * W8[u]; WH.WC[wi][u] = wm / 30; WH.WJ[wi][u] = (u8)WIDX[wm % 30]; }
        for (int u = 0; u < 8; u++) {
            int v = (u + 1) & 7;
            WH.DKM[wi][u] = W8[v] - W8[u] + (v == 0 ? 30 : 0);
            WH.DKC[wi][u] = WH.WC[wi][v] - WH.WC[wi][u] + (v == 0 ? w : 0);
        }
    }
}

struct StateParams { u64 K0; u32 n, pad; };
struct LargeParams { u64 sub_lo, sub_hi; u32 n, pad; };
struct GenParams { u64 super_lo, super_hi; u32 n, gcap; };
struct SubParams { u64 sub_lo_abs; u32 nsmall, pad; };
struct SegParams { u64 sub_lo, len; u32 mask_first, mask_last, nsmall, nwarp, idxmode, pad; u32 patoff[8], patlen[8]; };
struct RankParams { u64 IK0, K0abs, sub_lo, len; };
struct ScanParams { u32 nseg, pad; u64 cap; };

#define NPAT 7
static const int PATP[NPAT][5] = {{7,11,13,17,19},{23,29,31,0,0},{37,41,43,0,0},{47,53,59,0,0},{61,67,71,0,0},{73,79,83,0,0},{89,97,0,0,0}};
static u64 PATLEN[NPAT];
static u8 *PATH[NPAT];

static id<MTLDevice> dev;
static id<MTLCommandQueue> queue;
static id<MTLComputePipelineState> P_clear, P_init, P_large, P_submod, P_gen, P_apply, P_seg, P_scanp, P_rank, P_scanq, P_copy;

static id<MTLBuffer> newbuf(u64 bytes) {
    id<MTLBuffer> b = [dev newBufferWithLength:(bytes ? bytes : 16) options:MTLResourceStorageModeShared];
    if (!b) die("buffer allocation failed");
    return b;
}

static id<MTLComputePipelineState> pipe(id<MTLLibrary> lib, const char *name)
{
    NSError *err = nil;
    id<MTLFunction> f = [lib newFunctionWithName:[NSString stringWithUTF8String:name]];
    if (!f) { fprintf(stderr, "no function %s\n", name); exit(1); }
    id<MTLComputePipelineState> p = [dev newComputePipelineStateWithFunction:f error:&err];
    if (!p) { fprintf(stderr, "pipeline %s: %s\n", name, [[err description] UTF8String]); exit(1); }
    return p;
}

static void metal_init(const char *kpath)
{
    dev = MTLCreateSystemDefaultDevice();
    if (!dev) die("no Metal device");
    queue = [dev newCommandQueue];
    NSError *err = nil;
    NSString *src = [NSString stringWithContentsOfFile:[NSString stringWithUTF8String:kpath] encoding:NSUTF8StringEncoding error:&err];
    if (!src) { fprintf(stderr, "cannot read %s\n", kpath); exit(1); }
    MTLCompileOptions *opt = [MTLCompileOptions new];
    opt.preprocessorMacros = @{ @"SEG_LOG": @(SEG_LOG), @"NSEG_LOG": @(NSEG_LOG), @"NSUB": @(NSUB), @"BIN_CAP": @(BIN_CAP), @"SCAP": @(SCAP) };
    id<MTLLibrary> lib = [dev newLibraryWithSource:src options:opt error:&err];
    if (!lib) { fprintf(stderr, "compile: %s\n", [[err description] UTF8String]); exit(1); }
    P_clear = pipe(lib, "k_clear"); P_init = pipe(lib, "k_init_state"); P_large = pipe(lib, "k_large");
    P_submod = pipe(lib, "k_submod"); P_gen = pipe(lib, "k_generate"); P_apply = pipe(lib, "k_apply");
    P_seg = pipe(lib, "k_segment"); P_scanp = pipe(lib, "k_scan_primes"); P_rank = pipe(lib, "k_rank");
    P_scanq = pipe(lib, "k_scan_pips"); P_copy = pipe(lib, "k_copy");
    if (g_verbose) fprintf(stderr, "# %s, segment max threads %lu, rank %lu\n", [[dev name] UTF8String],
                           (unsigned long)P_seg.maxTotalThreadsPerThreadgroup, (unsigned long)P_rank.maxTotalThreadsPerThreadgroup);
}

static void presieve_init(void)
{
    for (int g = 0; g < NPAT; g++) {
        u64 per = 1;
        for (int i = 0; i < 5; i++) if (PATP[g][i]) per *= (u64)PATP[g][i];
        PATLEN[g] = per;
        u8 *b = (u8 *)calloc(per, 1);
        for (u64 k = 0; k < per; k++)
            for (int j = 0; j < 8; j++) {
                u64 n = 30 * k + W8[j];
                for (int i = 0; i < 5; i++) if (PATP[g][i] && n % PATP[g][i] == 0) b[k] |= (u8)(1u << j);
            }
        PATH[g] = b;
    }
}

static void dispatch1(id<MTLComputeCommandEncoder> e, id<MTLComputePipelineState> p, u64 n, u64 tg = 256)
{
    if (!n) return;
    [e setComputePipelineState:p];
    if (tg > p.maxTotalThreadsPerThreadgroup) tg = p.maxTotalThreadsPerThreadgroup;
    [e dispatchThreads:MTLSizeMake(n, 1, 1) threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
}
static void dispatchTG(id<MTLComputeCommandEncoder> e, id<MTLComputePipelineState> p, u64 groups, u64 tg)
{
    [e setComputePipelineState:p];
    if (tg > p.maxTotalThreadsPerThreadgroup) tg = p.maxTotalThreadsPerThreadgroup;
    tg &= ~31ull;
    [e dispatchThreadgroups:MTLSizeMake(groups, 1, 1) threadsPerThreadgroup:MTLSizeMake(tg, 1, 1)];
}

struct Engine {
    u32 nsmall = 0, nwarp = 0;
    id<MTLBuffer> sq, srho, segmod, sinv, swi, rsub;
    std::vector<u64> lp; u64 cached_max = 0;
    id<MTLBuffer> lqd, lwi, state; size_t lcap = 0;
    id<MTLBuffer> bitmap, glist, gcount, overflow, segcnt, pipcnt, segbase, segoff, run, scratch, pats, wheel;
    u64 gcap_alloc = 0;
    u32 patoff[8], patlen[8];
    u64 segtg;

    void init() {
        size_t np = 0;
        u64 *pr = (u64 *)primesieve_generate_primes(101, QSPLIT, &np, UINT64_PRIMES);
        nsmall = (u32)np;
        while (nwarp < nsmall && pr[nwarp] < PWARP) nwarp++;
        sq = newbuf(np * 4); srho = newbuf(np * 32); segmod = newbuf(np * 4); sinv = newbuf(np * 4); swi = newbuf(np); rsub = newbuf(np * 4);
        u32 *psq = (u32 *)sq.contents, *prho = (u32 *)srho.contents, *pseg = (u32 *)segmod.contents, *pinv = (u32 *)sinv.contents; u8 *pwi = (u8 *)swi.contents;
        for (size_t i = 0; i < np; i++) {
            u64 q = pr[i]; u32 qd = (u32)(q / 30), wi = (u32)WIDX[q % 30];
            psq[i] = (u32)q; pwi[i] = (u8)wi;
            for (int u = 0; u < 8; u++) prho[8 * i + u] = (u32)(((u64)W8[u] * qd + (u64)WH.WC[wi][u]) % q);
            pseg[i] = (u32)(SEG_K % q);
            pinv[i] = (u32)((1ull << 32) / q);
        }
        primesieve_free(pr);
        bitmap = newbuf(SUB_WORDS * 4); gcount = newbuf(NSUB * 4); overflow = newbuf(4);
        segcnt = newbuf(NSEG * 4); pipcnt = newbuf(NSEG * 4); segbase = newbuf(NSEG * 8); segoff = newbuf(NSEG * 8);
        run = newbuf(16); scratch = newbuf(NSEG * SCAP * 8);
        memset(segcnt.contents, 0, NSEG * 4);
        u64 tot = 0;
        for (int g = 0; g < NPAT; g++) { patoff[g] = (u32)tot; patlen[g] = (u32)PATLEN[g]; tot += PATLEN[g] + 8; }
        patoff[7] = 0; patlen[7] = 1;
        pats = newbuf(tot);
        wheel = newbuf(sizeof(Wheel)); memcpy(wheel.contents, &WH, sizeof(Wheel));
        segtg = std::min<u64>(1024, P_seg.maxTotalThreadsPerThreadgroup);
    }

    void ensure_primes(u64 qmax) {
        if (qmax <= cached_max) return;
        u64 hi = qmax + qmax / 8 + 1000;
        size_t np = 0;
        u64 *pr = (u64 *)primesieve_generate_primes((u64)QSPLIT + 1, hi, &np, UINT64_PRIMES);
        lp.assign(pr, pr + np); primesieve_free(pr);
        cached_max = hi;
        if (np > lcap) { lcap = np; lqd = newbuf(np * 4 + 4); lwi = newbuf(np + 4); state = newbuf(np * 8 + 8); }
        u32 *pq = (u32 *)lqd.contents; u8 *pw = (u8 *)lwi.contents;
        for (size_t i = 0; i < np; i++) { pq[i] = (u32)(lp[i] / 30); pw[i] = (u8)WIDX[lp[i] % 30]; }
    }

    void align_patterns(u64 K0) {
        u8 *dst = (u8 *)pats.contents;
        for (int g = 0; g < NPAT; g++) {
            u64 len = PATLEN[g], off = K0 % len;
            u8 *d = dst + patoff[g];
            for (u64 i = 0; i < len + 8; i++) { u64 s = off + i; while (s >= len) s -= len; d[i] = PATH[g][s]; }
        }
    }

    /* Sieve absolute k in [K0, K0 + len); index mode if idxmap != nil (final bitmap -> idxmap). */
    int sieve(u64 K0, u64 len, u32 mask_first, u32 mask_last, id<MTLBuffer> idxmap,
              id<MTLBuffer> idx, u64 IK0, u64 idx0, id<MTLBuffer> list, u64 cap, u64 *run_out) {
        const bool mainmode = idxmap == nil;
        u64 qmax = isqrt_u64(30 * (K0 + len) + 30);
        if (30 * K0 <= qmax) { fprintf(stderr, "range start below sqrt(end)\n"); return -1; }
        ensure_primes(qmax);
        u64 nml = (u64)(std::upper_bound(lp.begin(), lp.end(), qmax) - lp.begin());
        u64 nmed = (u64)(std::upper_bound(lp.begin(), lp.end(), (u64)QL2) - lp.begin());
        if (nmed > nml) nmed = nml;
        u64 nlarge = nml - nmed;
        double hits_per_k = nlarge ? 8.0 * (log(log((double)qmax)) - log(log((double)QL2))) : 0.0;
        u64 gcap = (u64)(hits_per_k * (double)SUB_K * 1.25) + (1u << 18);
        if (nlarge && gcap > gcap_alloc) { glist = newbuf((u64)NSUB * gcap * 4); gcap_alloc = gcap; }
        if (!glist) glist = newbuf(16);
        align_patterns(K0);
        *(u32 *)overflow.contents = 0;
        u64 *r = (u64 *)run.contents; r[0] = idx0; r[1] = 0;
        SegParams sp{}; sp.len = len; sp.mask_first = mask_first; sp.mask_last = mask_last; sp.nsmall = (g_skip & 2) ? 0 : nsmall; sp.nwarp = (g_skip & 2) ? 0 : nwarp; sp.idxmode = mainmode ? 0 : 1;
        memcpy(sp.patoff, patoff, sizeof patoff); memcpy(sp.patlen, patlen, sizeof patlen);
        RankParams rp{IK0, K0, 0, len};

        u64 nsub = (len + SUB_K - 1) / SUB_K;
        std::vector<id<MTLCommandBuffer>> inflight;
        id<MTLCommandBuffer> cb = [queue commandBuffer];
        id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
        if (nml) {
            StateParams p{K0, (u32)nml, 0};
            [e setBuffer:lqd offset:0 atIndex:0]; [e setBuffer:lwi offset:0 atIndex:1]; [e setBuffer:state offset:0 atIndex:2];
            [e setBytes:&p length:sizeof p atIndex:3]; [e setBuffer:wheel offset:0 atIndex:4];
            dispatch1(e, P_init, nml);
        }
        for (u64 sub = 0; sub < nsub; sub++) {
            u64 sub_lo = sub * SUB_K, sub_hi = std::min(sub_lo + SUB_K, len);
            if (sub % NSUB == 0 && nlarge && !(g_skip & 8)) {
                u64 super_hi = std::min(sub_lo + SUPER_K, len);
                u32 n = (u32)NSUB;
                [e setBuffer:gcount offset:0 atIndex:0]; [e setBytes:&n length:4 atIndex:1]; dispatch1(e, P_clear, NSUB);
                GenParams gp{sub_lo, super_hi, (u32)nlarge, (u32)gcap};
                [e setBuffer:lqd offset:nmed * 4 atIndex:0]; [e setBuffer:lwi offset:nmed atIndex:1]; [e setBuffer:state offset:nmed * 8 atIndex:2];
                [e setBuffer:glist offset:0 atIndex:3]; [e setBuffer:gcount offset:0 atIndex:4]; [e setBuffer:overflow offset:0 atIndex:5];
                [e setBytes:&gp length:sizeof gp atIndex:6]; [e setBuffer:wheel offset:0 atIndex:7];
                dispatchTG(e, P_gen, (nlarge + 255) / 256, 256);
            }
            u32 t = (u32)(sub % NSUB);
            { u32 n = (u32)SUB_WORDS; [e setBuffer:bitmap offset:0 atIndex:0]; [e setBytes:&n length:4 atIndex:1]; dispatch1(e, P_clear, SUB_WORDS); }
            if (nmed && !(g_skip & 4)) {
                LargeParams lpp{sub_lo, sub_hi, (u32)nmed, 0};
                [e setBuffer:lqd offset:0 atIndex:0]; [e setBuffer:lwi offset:0 atIndex:1]; [e setBuffer:state offset:0 atIndex:2];
                [e setBuffer:bitmap offset:0 atIndex:3]; [e setBytes:&lpp length:sizeof lpp atIndex:4]; [e setBuffer:wheel offset:0 atIndex:5];
                dispatch1(e, P_large, nmed);
            }
            if (nlarge && !(g_skip & 8)) {
                u32 gc = (u32)gcap;
                [e setBuffer:glist offset:(u64)t * gcap * 4 atIndex:0]; [e setBuffer:gcount offset:t * 4 atIndex:1];
                [e setBuffer:bitmap offset:0 atIndex:2]; [e setBytes:&gc length:4 atIndex:3];
                dispatch1(e, P_apply, 256 * 512);
            }
            { SubParams p{K0 + sub_lo, nsmall, 0};
              [e setBuffer:sq offset:0 atIndex:0]; [e setBuffer:rsub offset:0 atIndex:1]; [e setBytes:&p length:sizeof p atIndex:2];
              dispatch1(e, P_submod, nsmall); }
            u32 nseg = (u32)((sub_hi - sub_lo + SEG_K - 1) / SEG_K);
            sp.sub_lo = sub_lo;
            [e setBuffer:bitmap offset:0 atIndex:0]; [e setBuffer:pats offset:0 atIndex:1]; [e setBuffer:sq offset:0 atIndex:2];
            [e setBuffer:swi offset:0 atIndex:3]; [e setBuffer:srho offset:0 atIndex:4]; [e setBuffer:rsub offset:0 atIndex:5];
            [e setBuffer:segmod offset:0 atIndex:6]; [e setBuffer:sinv offset:0 atIndex:7];
            [e setBuffer:(mainmode ? bitmap : idxmap) offset:0 atIndex:8]; [e setBuffer:segcnt offset:0 atIndex:9];
            [e setBytes:&sp length:sizeof sp atIndex:10]; [e setBuffer:wheel offset:0 atIndex:11];
            if (!(g_skip & 16)) dispatchTG(e, P_seg, nseg, segtg);
            if (mainmode && !(g_skip & 1)) {
                ScanParams scp{nseg, 0, cap};
                [e setBuffer:segcnt offset:0 atIndex:0]; [e setBuffer:segbase offset:0 atIndex:1]; [e setBuffer:run offset:0 atIndex:2];
                [e setBytes:&scp length:sizeof scp atIndex:3]; dispatch1(e, P_scanp, 1, 1);
                rp.sub_lo = sub_lo;
                [e setBuffer:bitmap offset:0 atIndex:0]; [e setBuffer:segbase offset:0 atIndex:1]; [e setBuffer:idx offset:0 atIndex:2];
                [e setBuffer:scratch offset:0 atIndex:3]; [e setBuffer:pipcnt offset:0 atIndex:4]; [e setBuffer:overflow offset:0 atIndex:5];
                [e setBytes:&rp length:sizeof rp atIndex:6];
                dispatchTG(e, P_rank, nseg, 1024);
                [e setBuffer:pipcnt offset:0 atIndex:0]; [e setBuffer:segoff offset:0 atIndex:1]; [e setBuffer:run offset:0 atIndex:2];
                [e setBuffer:overflow offset:0 atIndex:3]; [e setBytes:&scp length:sizeof scp atIndex:4]; dispatch1(e, P_scanq, 1, 1);
                [e setBuffer:scratch offset:0 atIndex:0]; [e setBuffer:pipcnt offset:0 atIndex:1]; [e setBuffer:segoff offset:0 atIndex:2];
                [e setBuffer:list offset:0 atIndex:3]; [e setBytes:&scp length:sizeof scp atIndex:4];
                dispatchTG(e, P_copy, nseg, 256);
            }
            if ((sub + 1) % g_batch == 0 && sub + 1 < nsub) {
                [e endEncoding]; [cb commit]; inflight.push_back(cb);
                if (inflight.size() > 3) { [inflight.front() waitUntilCompleted]; inflight.erase(inflight.begin()); }
                cb = [queue commandBuffer]; e = [cb computeCommandEncoder];
            }
        }
        [e endEncoding]; [cb commit]; [cb waitUntilCompleted];
        for (auto &c : inflight) [c waitUntilCompleted];
        if (cb.status == MTLCommandBufferStatusError) { fprintf(stderr, "command buffer error: %s\n", [[cb.error description] UTF8String]); return -3; }
        u32 ovf = *(u32 *)overflow.contents;
        if (ovf) { fprintf(stderr, "overflow %u\n", ovf); return -2; }
        if (mainmode) { run_out[0] = r[0]; run_out[1] = r[1]; }
        return 0;
    }
};

static Engine E;
static id<MTLBuffer> idxmap; static u64 idxmap_cap = 0;
static std::map<u64, u64> pi_cache; static std::mutex pi_mu;

static u64 pc_pi(u64 x)
{
    { std::lock_guard<std::mutex> g(pi_mu); auto it = pi_cache.find(x); if (it != pi_cache.end()) return it->second; }
    static std::mutex pc_mu;
    u64 r;
    {
        std::lock_guard<std::mutex> g0(pc_mu);
        { std::lock_guard<std::mutex> g(pi_mu); auto it = pi_cache.find(x); if (it != pi_cache.end()) return it->second; }
        r = x < 2 ? 0 : (u64)primecount_pi((int64_t)x);
    }
    std::lock_guard<std::mutex> g(pi_mu); pi_cache[x] = r; return r;
}

struct Chunk { long cid; u64 a, b, idx0, idx1, K0, K1, c, m, first, last; u128 L; id<MTLBuffer> list; };

/* sum of list[lo, hi) */
static u128 part_sum(const u64 *v, u64 lo, u64 hi) { u128 s = 0; for (u64 i = lo; i < hi; i++) s += v[i]; return s; }

static std::vector<u128> parallel_part_sums(const u64 *v, u64 m, int T)
{
    std::vector<u128> ps(T);
    std::vector<std::thread> th;
    for (int t = 0; t < T; t++) th.emplace_back([&, t] { ps[t] = part_sum(v, m * t / T, m * (t + 1) / T); });
    for (auto &x : th) x.join();
    return ps;
}

static inline u64 mod128(u128 s, u64 k)
{
    double kd = (double)k;
    u64 hi = (u64)(s >> 64), lo = (u64)s;
    double sd = (double)hi * 18446744073709551616.0 + (double)lo;
    u64 q = (u64)(sd / kd);
    i64 r = (i64)(lo - q * k);
    i64 q2 = (i64)((double)r / kd);
    r -= q2 * (i64)k;
    while (r < 0) r += (i64)k;
    while (r >= (i64)k) r -= (i64)k;
    return (u64)r;
}

static std::future<void> prefetch;
static std::mutex lp_mu; static std::vector<id<MTLBuffer>> list_pool;
static id<MTLBuffer> list_get(u64 bytes)
{
    std::lock_guard<std::mutex> g(lp_mu);
    for (size_t i = 0; i < list_pool.size(); i++)
        if (list_pool[i].length >= bytes) { id<MTLBuffer> b = list_pool[i]; list_pool.erase(list_pool.begin() + i); return b; }
    if (!list_pool.empty()) list_pool.pop_back();
    return newbuf(bytes + bytes / 8);
}
static void list_put(id<MTLBuffer> b) { if (b) { std::lock_guard<std::mutex> g(lp_mu); list_pool.push_back(b); } }
static std::mutex pf_mu; static std::condition_variable pf_cv; static std::deque<std::pair<u64, u64>> pf_q;
static void prefetch_loop(void)
{
    for (;;) {
        std::pair<u64, u64> ab;
        { std::unique_lock<std::mutex> g(pf_mu); pf_cv.wait(g, [] { return !pf_q.empty(); }); ab = pf_q.front(); pf_q.pop_front(); }
        pc_pi(pc_pi(ab.first)); pc_pi(pc_pi(ab.second));
    }
}
static void prefetch_add(u64 a, u64 b) { { std::lock_guard<std::mutex> g(pf_mu); pf_q.push_back({a, b}); } pf_cv.notify_one(); }

static int chunk_sum(Chunk &c, std::string &err, const Chunk *next)
{
    double t0 = now();
    if (prefetch.valid()) prefetch.wait();
    c.idx0 = pc_pi(c.a); c.idx1 = pc_pi(c.b); c.K0 = pc_pi(c.idx0); c.K1 = pc_pi(c.idx1);
    (void)next;
    double t1 = now();
    const u64 IK0 = (c.idx0 + 1) / 30, IKlen = c.idx1 / 30 - IK0 + 1;
    u64 need = ((IKlen + SEG_K - 1) / SEG_K + 1) * SEG_K;
    if (need > idxmap_cap) { idxmap_cap = need + need / 4; idxmap = newbuf(idxmap_cap); }
    if (E.sieve(IK0, IKlen, 0, 0, idxmap, nil, 0, 0, nil, 0, NULL)) { err = "index sieve failed"; return -1; }
    double t2 = now();
    const u64 kst = (c.a + 1) / 30, ken = c.b / 30, len = ken - kst + 1;
    u32 mf = 0, ml = 0;
    for (int j = 0; j < 8; j++) { if (30 * kst + W8[j] <= c.a) mf |= 1u << j; if (30 * ken + W8[j] > c.b) ml |= 1u << j; }
    const u64 mexp = c.K1 - c.K0, cap = mexp + 64;
    c.list = list_get(cap * 8);
    u64 run[2];
    if (E.sieve(kst, len, mf, ml, nil, idxmap, IK0, c.idx0, c.list, cap, run)) { err = "main sieve failed"; return -1; }
    double t3 = now();
    if (g_skip) fprintf(stderr, "# index %.2f s main %.2f s\n", t2 - t1, t3 - t2);
    c.c = run[0] - c.idx0; c.m = run[1];
    if (run[0] != c.idx1) { char b[200]; snprintf(b, sizeof b, "prime count %" PRIu64 " != pi(b)-pi(a) = %" PRIu64, c.c, c.idx1 - c.idx0); err = b; return -1; }
    if (c.m != mexp) { char b[200]; snprintf(b, sizeof b, "prime-indexed count %" PRIu64 " != %" PRIu64, c.m, mexp); err = b; return -1; }
    if (g_verbose) fprintf(stderr, "# chunk %ld (%" PRIu64 ", %" PRIu64 "]: pi %.2f s, index %.2f s, main %.2f s; %.3e numbers/s\n",
                           c.cid, c.a, c.b, t1 - t0, t2 - t1, t3 - t2, (double)(c.b - c.a) / (t3 - t0));
    return 0;
}

/* CPU part of phase 1: the 128-bit sum and the ends of the list */
static void chunk_sum_cpu(Chunk &c)
{
    const u64 *v = (const u64 *)c.list.contents;
    c.L = 0;
    for (u128 x : parallel_part_sums(v, c.m, g_cputhreads)) c.L += x;
    c.first = c.m ? v[0] : 0; c.last = c.m ? v[c.m - 1] : 0;
}

static void chunk_check(Chunk &c, u128 S0, std::vector<std::pair<u64, u64>> &hits)
{
    hits.clear();
    const u64 *v = (const u64 *)c.list.contents;
    const int T = g_cputhreads;
    std::vector<u128> ps = parallel_part_sums(v, c.m, T);
    std::vector<std::vector<std::pair<u64, u64>>> hh(T);
    std::vector<std::thread> th;
    u128 s = S0;
    for (int t = 0; t < T; t++) {
        u128 st = s; s += ps[t];
        th.emplace_back([&, t, st] {
            u128 x = st; u64 lo = c.m * t / T, hi = c.m * (t + 1) / T;
            for (u64 i = lo; i < hi; i++) { x += v[i]; u64 k = c.K0 + i + 1; if (mod128(x, k) == 0) hh[t].push_back({k, v[i]}); }
        });
    }
    for (auto &x : th) x.join();
    for (auto &h : hh) hits.insert(hits.end(), h.begin(), h.end());
    list_put(c.list); c.list = nil;
}

static void print_sum(const Chunk &c)
{
    printf("SUM %ld %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 "\n",
           c.cid, c.a, c.b, c.idx0, c.K0, c.c, c.m, (u64)(c.L >> 64), (u64)c.L, c.first, c.last);
    fflush(stdout);
}

static std::mutex mu; static std::condition_variable cv;
static std::deque<std::string> inbox; static bool eof_in = false;

static void reader(void)
{
    char line[512];
    while (fgets(line, sizeof line, stdin)) { std::lock_guard<std::mutex> g(mu); inbox.push_back(line); cv.notify_one(); }
    std::lock_guard<std::mutex> g(mu); eof_in = true; cv.notify_one();
}

int main(int argc, char **argv)
{
    @autoreleasepool {
    int opt, maxbuf = 3, pcthreads = 4;
    bool test = false;
    std::string kpath;
    { std::string self = argv[0]; size_t sl = self.rfind('/'); kpath = (sl == std::string::npos ? std::string(".") : self.substr(0, sl)) + "/kernels.metal"; }
    while ((opt = getopt(argc, argv, "b:p:c:k:s:n:g:q:B:x:tv")) != -1) {
        switch (opt) {
        case 'b': maxbuf = atoi(optarg); break;
        case 'p': pcthreads = atoi(optarg); break;
        case 'c': g_cputhreads = atoi(optarg); break;
        case 'k': kpath = optarg; break;
        case 's': SEG_LOG = atoi(optarg); break;
        case 'n': NSEG_LOG = atoi(optarg); break;
        case 'g': QL2 = 1u << atoi(optarg); break;
        case 'q': QSPLIT = 1u << atoi(optarg); break;
        case 'B': g_batch = atoi(optarg); break;
        case 'x': g_skip = atoi(optarg); break;
        case 't': test = true; break;
        case 'v': g_verbose = 1; break;
        default: fprintf(stderr, "usage: %s [-b maxbuf] [-p pc-threads] [-c cpu-threads] [-k kernels.metal] [-n nseg_log] [-q qsplit_log] [-g ql2_log] [-v] | -t a b S0hi S0lo\n", argv[0]); return 2;
        }
    }
    SEG_K = 1ull << SEG_LOG; NSEG = 1ull << NSEG_LOG; SEG_WORDS = 8 * SEG_K / 32; SUB_K = SEG_K * NSEG; SUB_WORDS = SEG_WORDS * NSEG; SUPER_K = SUB_K * NSUB;
    primecount_set_num_threads(pcthreads);
    wheel_init(); presieve_init();
    metal_init(kpath.c_str());
    E.init();

    if (test) {
        if (optind + 4 != argc) { fprintf(stderr, "-t a b S0hi S0lo\n"); return 2; }
        Chunk c{}; c.cid = 0; c.a = strtoull(argv[optind], 0, 10); c.b = strtoull(argv[optind + 1], 0, 10);
        u128 S0 = ((u128)strtoull(argv[optind + 2], 0, 10) << 64) | strtoull(argv[optind + 3], 0, 10);
        std::string err;
        if (chunk_sum(c, err, NULL)) { printf("ERR 0 %s\n", err.c_str()); return 1; }
        chunk_sum_cpu(c);
        print_sum(c);
        double t0 = now();
        std::vector<std::pair<u64, u64>> hits;
        chunk_check(c, S0, hits);
        if (g_verbose) fprintf(stderr, "# check %.2f s\n", now() - t0);
        for (auto &h : hits) printf("HIT 0 %" PRIu64 " %" PRIu64 "\n", h.first, h.second);
        printf("DONE 0\n");
        return 0;
    }

    std::thread rd(reader); rd.detach();
    std::thread pf(prefetch_loop); pf.detach();
    /* The GPU sieves on this thread; sums and checks run on the task thread, so the GPU
     * keeps going while the CPU works.  inmem bounds the chunks holding a list. */
    struct Task { int kind; Chunk c; u128 S0; };
    std::mutex tmu, hmu, omu; std::condition_variable tcv;
    std::deque<Task> tasks; std::map<long, Chunk> summed;
    std::atomic<int> inmem{0};
    std::thread cpu([&] {
        for (;;) {
            Task t;
            { std::unique_lock<std::mutex> g(tmu); tcv.wait(g, [&] { return !tasks.empty(); }); t = tasks.front(); tasks.pop_front(); }
            @autoreleasepool {
                if (t.kind == 0) {
                    chunk_sum_cpu(t.c);
                    { std::lock_guard<std::mutex> g(omu); print_sum(t.c); }
                    { std::lock_guard<std::mutex> g(hmu); summed[t.c.cid] = t.c; }
                } else {
                    std::vector<std::pair<u64, u64>> hits;
                    chunk_check(t.c, t.S0, hits);
                    { std::lock_guard<std::mutex> g(omu);
                      for (auto &h : hits) printf("HIT %ld %" PRIu64 " %" PRIu64 "\n", t.c.cid, h.first, h.second);
                      printf("DONE %ld\n", t.c.cid); fflush(stdout); }
                    t.c.list = nil;
                    inmem--;
                }
            }
            cv.notify_one();
        }
    });
    cpu.detach();
    std::deque<Chunk> pending; std::map<long, u128> s0;
    bool quit = false;
    for (;;) {
        {
            std::unique_lock<std::mutex> g(mu);
            if (!(pending.size() && inmem < maxbuf) && inbox.empty()) {
                if (eof_in || (quit && inmem == 0 && pending.empty())) break;
                cv.wait_for(g, std::chrono::milliseconds(200));
            }
            while (!inbox.empty()) {
                std::string ln = inbox.front(); inbox.pop_front();
                char cmd = ln[0];
                if (cmd == 'C') { Chunk c{}; if (sscanf(ln.c_str() + 1, "%ld %" SCNu64 " %" SCNu64, &c.cid, &c.a, &c.b) == 3) { pending.push_back(c); prefetch_add(c.a, c.b); } }
                else if (cmd == 'S') { long cid; u64 hi, lo; if (sscanf(ln.c_str() + 1, "%ld %" SCNu64 " %" SCNu64, &cid, &hi, &lo) == 3) s0[cid] = ((u128)hi << 64) | lo; }
                else if (cmd == 'Q') quit = true;
            }
        }
        {   /* summed chunks whose S0 has arrived go to the task thread */
            std::lock_guard<std::mutex> g(hmu);
            for (auto it = summed.begin(); it != summed.end(); ) {
                auto sv = s0.find(it->first);
                if (sv == s0.end()) { ++it; continue; }
                { std::lock_guard<std::mutex> g2(tmu); tasks.push_back(Task{1, it->second, sv->second}); }
                tcv.notify_one();
                s0.erase(sv); it = summed.erase(it);
            }
        }
        if (!pending.empty() && inmem < maxbuf) {
            Chunk c = pending.front(); pending.pop_front();
            std::string err;
            int rc;
            @autoreleasepool { rc = chunk_sum(c, err, pending.empty() ? NULL : &pending.front()); }
            if (rc) { std::lock_guard<std::mutex> g(omu); printf("ERR %ld %s\n", c.cid, err.c_str()); fflush(stdout); c.list = nil; continue; }
            inmem++;
            { std::lock_guard<std::mutex> g(tmu); tasks.push_back(Task{0, c, 0}); }
            tcv.notify_one();
        }
    }
    }
    return 0;
}
