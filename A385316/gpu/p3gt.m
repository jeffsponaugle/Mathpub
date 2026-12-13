// p3g.m -- Metal (GPU) version of p3s3: exhaustive multiplicity count of
// n = p^3 + q^3 + r^3, p <= q <= r prime, over [Nlo, Nhi).
//
// Windows of width W = 2^wbits are processed in order on the GPU.  For every
// (j,k) pair (j = middle, k = largest prime index) the index of its next
// smallest prime i is kept in a per-k ring buffer, so each window resumes the
// runs of the previous one.  Per window:
//   host:   advance each k's active j range, cut it into units of <= 2048 pairs
//   gen:    one threadgroup per unit; run lengths by exponential search, a
//           threadgroup scan splits the unit's elements evenly over the threads,
//           elements are scattered into 2^(wbits-vbits) buckets with atomics
//   detect: one threadgroup per bucket; two-bitmap filter in threadgroup memory,
//           bitonic sort of the candidates, exact multiplicities
//   host:   statistics, rare overflowing buckets recounted on the CPU
// Output files are identical in format to p3s3 (.win/.rec), so agg.py,
// make_submission.py and resuming work unchanged.
//
// usage: p3g Nlo Nhi [-w wbits] [-v vbits] [-r recm] [-o prefix] [-s slots] [-k kernels.metal]
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef unsigned __int128 u128;

static int UNIT_MAX = 256;
#define GEN_TG 256
#define DET_TG 256
#define MAXM 32
#define CPAD 16

typedef struct { u32 k, jb, je, jnew; } Unit;
typedef struct {
    u64 L, lo, hi;
    u32 vbits, cap, K0, nunits;
    u32 spillcap, outcap, nbuckets, widx;
    u32 wbits, pad1, pad2, pad3;
} WinParams;

static u64 *C;
static int np;
static u64 Nlo, Nhi, W;
static int wbits = 42, vbits = 26, recm = 4, nslots = 2, prof = 0;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static inline int lb(u64 x, int a, int b) {   // first index in [a,b) with C[i] >= x
    while (a < b) { int m = (a + b) >> 1; if (C[m] < x) a = m + 1; else b = m; }
    return a;
}

static int cmpu32(const void *a, const void *b) {
    u32 x = *(const u32 *)a, y = *(const u32 *)b;
    return x < y ? -1 : x > y;
}

// rough triple density near s (triples per unit), for sizing the first window
static double density_est(double s) {
    double T = 3.9e10 * (s / 3.166e14) * pow(33.39 / log(s), 3) * 0.96;
    return T / s * (1 - 3 / log(s));
}

typedef struct {
    id<MTLBuffer> units, params, bcnt, bdata, misc, spill, out, ovf;
    id<MTLCommandBuffer> cb, cb0;
    int busy;
    u64 w, L, lo, hi;
    u32 cap, nunits;
    double t_submit;
} Slot;

int main(int argc, char **argv) {
    @autoreleasepool {
        if (argc < 3) {
            fprintf(stderr, "usage: p3g Nlo Nhi [-w wbits] [-v vbits] [-r recm] [-o prefix] [-s slots] [-k kernels.metal]\n");
            return 1;
        }
        Nlo = (u64)strtold(argv[1], 0);
        Nhi = (u64)strtold(argv[2], 0);
        const char *prefix = "p3g", *kpath = 0;
        for (int a = 3; a < argc; a++) {
            if (!strcmp(argv[a], "-w")) wbits = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-v")) vbits = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-r")) recm = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-o")) prefix = argv[++a];
            else if (!strcmp(argv[a], "-s")) nslots = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-k")) kpath = argv[++a];
            else if (!strcmp(argv[a], "-p")) prof = 1;
        }
        if (Nhi > 18000000000000000000ull || Nlo >= Nhi) { fprintf(stderr, "bad range (Nhi <= 1.8e19)\n"); return 1; }
        if (vbits > 32 || vbits >= wbits || wbits - vbits > 20) { fprintf(stderr, "bad wbits/vbits\n"); return 1; }
        if (nslots < 1 || nslots > 4) nslots = 2;
        W = 1ull << wbits;
        const u32 B = 1u << (wbits - vbits);
        // pairs per gen threadgroup: small units for the dense regime, larger once most pairs are idle
        UNIT_MAX = Nlo < 1000000000000000000ull ? 256 : 1024;
        if (getenv("P3G_UNIT")) UNIT_MAX = atoi(getenv("P3G_UNIT"));

        // primes / cubes
        u64 pm = 2;
        while ((u128)(pm + 1) * (pm + 1) * (pm + 1) < Nhi) pm++;
        pm += 1;
        char *comp = calloc(pm + 1, 1);
        C = malloc(sizeof(u64) * (pm + 2 + CPAD));
        for (u64 i = 2; i <= pm; i++) {
            if (comp[i]) continue;
            C[np++] = i * i * i;
            for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
        }
        for (int i = 0; i < CPAD; i++) C[np + i] = ~0ull;   // > any limit
        free(comp);

        // windows and resume: continue after the longest completed prefix
        u64 wfirst = Nlo >> wbits, wlast = (Nhi - 1) >> wbits;
        char fn[1024];
        snprintf(fn, sizeof fn, "%s.win", prefix);
        u64 nw = wlast - wfirst + 1;
        unsigned char *done = calloc(nw, 1);
        FILE *f = fopen(fn, "r");
        if (f) {
            char line[4096];
            while (fgets(line, sizeof line, f)) {
                unsigned long long w, llo, lhi;
                if (sscanf(line, "W %llu %llu %llu", &w, &llo, &lhi) == 3 && w >= wfirst && w <= wlast) {
                    u64 L = (u64)w << wbits, elo = L < Nlo ? Nlo : L, ehi = L + W > Nhi ? Nhi : L + W;
                    if (llo == elo && lhi == ehi) done[w - wfirst] = 1;
                }
            }
            fclose(f);
        }
        u64 wstart = wfirst;
        while (wstart <= wlast && done[wstart - wfirst]) wstart++;
        if (wstart > wlast) { fprintf(stderr, "all windows done\n"); return 0; }
        FILE *fwin = fopen(fn, "a");
        snprintf(fn, sizeof fn, "%s.rec", prefix);
        FILE *frec = fopen(fn, "a");
        if (!fwin || !frec) { fprintf(stderr, "cannot open output\n"); return 1; }
        u64 lo0 = wstart << wbits;
        if (lo0 < Nlo) lo0 = Nlo;

        // k range of the run, ring capacities for the per-k pair state
        int K0 = lb((lo0 + 2) / 3, 0, np);
        int K1 = lb(Nhi > 16 ? Nhi - 16 : 0, 0, np);
        int nk = K1 - K0;
        u32 *capk = calloc(nk + 1, sizeof(u32));
        {
            // Ring capacity per k = max over the run's windows of the active j range.  Widths are
            // evaluated on exact (W-aligned, clipped) windows: 1024 spread over the run, plus for each
            // k the windows around C[k], where its width spikes (all j active, none exhausted yet).
            u64 wlo = wstart, whi = wlast;
            #define WIDTH_AT(wi, kk) do { \
                u64 L_ = (u64)(wi) << wbits, lo_ = L_ < lo0 ? lo0 : L_, hi_ = L_ + W > Nhi ? Nhi : L_ + W; \
                u64 ck_ = C[kk]; \
                if (!((u128)3 * ck_ < lo_ || ck_ + 16 >= hi_)) { \
                    int jl_ = lb(lo_ > ck_ ? (lo_ - ck_ + 1) / 2 : 0, 0, np); \
                    int je_ = lb(hi_ - ck_ - 8, 0, np); \
                    if (je_ > (kk) + 1) je_ = (kk) + 1; \
                    int wd_ = je_ - jl_; \
                    if (wd_ > (int)capk[(kk) - K0]) capk[(kk) - K0] = wd_; \
                } } while (0)
            const int NS = 1024;
            for (int x = 0; x <= NS; x++) {
                u64 wi = wlo + (u64)((long double)(whi - wlo) * x / NS);
                for (int k = K0; k < K1; k++) WIDTH_AT(wi, k);
            }
            for (int k = K0; k < K1; k++) {
                u64 wc = C[k] >> wbits;
                for (int d = -2; d <= 2; d++) {
                    long long wi = (long long)wc + d;
                    if (wi >= (long long)wlo && wi <= (long long)whi) WIDTH_AT((u64)wi, k);
                }
            }
            #undef WIDTH_AT
        }
        u32 *soff = calloc(nk + 1, sizeof(u32)), *cmask = calloc(nk + 1, sizeof(u32));
        u64 stot = 0, maxunits = 0;
        for (int x = 0; x < nk; x++) {
            u32 c = capk[x] + capk[x] / 8 + 128, p2 = 1;
            while (p2 < c) p2 <<= 1;
            capk[x] = p2;
            cmask[x] = p2 - 1;
            soff[x] = (u32)stot;
            stot += p2;
            maxunits += p2 / UNIT_MAX + 2;
        }
        if (stot >= (1ull << 32)) { fprintf(stderr, "state too large\n"); return 1; }
        if (np >= (1 << 24)) { fprintf(stderr, "too many primes for 24-bit state\n"); return 1; }

        // Metal
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
        NSError *err = nil;
        NSString *kfile = kpath ? [NSString stringWithUTF8String:kpath]
                                : [[[NSString stringWithUTF8String:argv[0]] stringByDeletingLastPathComponent]
                                      stringByAppendingPathComponent:@"p3gt.metal"];
        NSString *ksrc = [NSString stringWithContentsOfFile:kfile encoding:NSUTF8StringEncoding error:&err];
        if (!ksrc) { fprintf(stderr, "cannot read %s\n", kfile.UTF8String); return 1; }
        MTLCompileOptions *opt = [MTLCompileOptions new];
        opt.mathMode = MTLMathModeSafe;
        NSMutableDictionary *mac = [NSMutableDictionary dictionaryWithDictionary:@{@"UNIT_MAX": @(UNIT_MAX)}];
        if (getenv("P3G_NOSCATTER")) mac[@"NOSCATTER"] = @1;
        opt.preprocessorMacros = mac;
        id<MTLLibrary> lib = [dev newLibraryWithSource:ksrc options:opt error:&err];
        if (!lib) { fprintf(stderr, "kernel compile error: %s\n", err.localizedDescription.UTF8String); return 1; }
        id<MTLComputePipelineState> pgen = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"gen"] error:&err];
        id<MTLComputePipelineState> pdet = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"detect"] error:&err];
        if (!pgen || !pdet) { fprintf(stderr, "pipeline error: %s\n", err.localizedDescription.UTF8String); return 1; }
        id<MTLCommandQueue> queue = [dev newCommandQueue];

        id<MTLBuffer> bC = [dev newBufferWithBytes:C length:sizeof(u64) * (np + CPAD) options:MTLResourceStorageModeShared];
        id<MTLBuffer> bstate = [dev newBufferWithLength:4 * (stot + 1) options:MTLResourceStorageModeShared];
        id<MTLBuffer> bsoff = [dev newBufferWithBytes:soff length:4 * (nk + 1) options:MTLResourceStorageModeShared];
        id<MTLBuffer> bcmask = [dev newBufferWithBytes:cmask length:4 * (nk + 1) options:MTLResourceStorageModeShared];
        u32 *state = (u32 *)bstate.contents;

        // bucket capacity: sized from the density at the start of the run
        double dens0 = density_est((double)lo0 + W / 2);
        u32 capmax = (u32)(dens0 * (double)(1ull << vbits) * 1.6) + 512;
        const u32 spillcap = 1u << 22, outcap = 1u << 22;
        Slot slots[4];
        for (int s = 0; s < nslots; s++) {
            Slot *S = &slots[s];
            S->units = [dev newBufferWithLength:sizeof(Unit) * maxunits options:MTLResourceStorageModeShared];
            S->params = [dev newBufferWithLength:sizeof(WinParams) options:MTLResourceStorageModeShared];
            S->bcnt = [dev newBufferWithLength:4ull * B options:MTLResourceStorageModeShared];
            S->bdata = [dev newBufferWithLength:4ull * B * capmax options:MTLResourceStorageModeShared];
            S->misc = [dev newBufferWithLength:64 options:MTLResourceStorageModeShared];
            S->spill = [dev newBufferWithLength:8ull * spillcap options:MTLResourceStorageModeShared];
            S->out = [dev newBufferWithLength:12ull * outcap options:MTLResourceStorageModeShared];
            S->ovf = [dev newBufferWithLength:4ull * B options:MTLResourceStorageModeShared];
            S->busy = 0;
            if (!S->bdata || !S->spill) { fprintf(stderr, "out of GPU memory\n"); return 1; }
        }
        fprintf(stderr, "p3gt: %s  [%llu, %llu) np=%d W=2^%d buckets=2^%d (cap %u) windows=%llu (start %llu) unit=%d "
                        "k=[%d,%d) state=%.2f GB bdata=%.2f GB/slot x%d\n",
                dev.name.UTF8String, (unsigned long long)Nlo, (unsigned long long)Nhi, np, wbits, wbits - vbits,
                capmax, (unsigned long long)nw, (unsigned long long)(wstart - wfirst), UNIT_MAX, K0, K1,
                4.0 * stot / 1e9, 4.0 * B * capmax / 1e9, nslots);

        // host-side per-k active ranges; initial state for the first window
        int *jl = calloc(nk + 1, sizeof(int)), *je = calloc(nk + 1, sizeof(int));
        double t0 = now();
        {
            u64 lo = lo0, hi = (wstart << wbits) + W;
            if (hi > Nhi) hi = Nhi;
            for (int k = K0; k < K1; k++) {
                u64 ck = C[k];
                int x = k - K0;
                if (ck + 16 >= hi) { jl[x] = je[x] = 0; continue; }
                if ((u128)3 * ck < lo) { jl[x] = je[x] = 0; continue; }
                int a = lb(lo > ck ? (lo - ck + 1) / 2 : 0, 0, np);
                int e = lb(hi - ck - 8, 0, np);
                if (e > k + 1) e = k + 1;
                if (e < a) e = a;
                jl[x] = a; je[x] = e;
                if ((u32)(e - a) > capk[x]) { fprintf(stderr, "ring too small at k=%d\n", k); return 1; }
                if (e <= a) continue;
                u64 t = C[a] + ck;   // < hi for active pairs
                int ilo = t >= lo ? 0 : lb(lo - t, 0, a + 1);
                for (int j = a; j < e; j++) {
                    t = C[j] + ck;
                    while (ilo > 0 && (u128)C[ilo - 1] + t >= lo) ilo--;
                    // tag: window of the first element >= lo (exhausted / far: re-check in 255 windows)
                    u32 tag = (u32)((wstart + 255) & 255);
                    if (ilo <= j) {
                        u64 wn = (t + C[ilo]) >> wbits;
                        if (wn - wstart < 255) tag = (u32)(wn & 255);
                    }
                    state[soff[x] + (j & cmask[x])] = ((u32)ilo << 8) | tag;
                }
            }
        }
        fprintf(stderr, "  state init %.2fs\n", now() - t0);
        int kact = K0;
        int first = 1;
        __block double est_dens = dens0;   // elements per unit width, from the last finished window
        __block u64 g_trip = 0, g_done = 0, n_ovf_tot = 0, n_spill_tot = 0;
        __block double gpu_busy = 0, t_gen_gpu = 0, t_det_gpu = 0;
        double t_start = now(), t_last = t_start;

        // process results of a completed slot
        void (^finish)(Slot *) = ^(Slot *S) {
            [S->cb waitUntilCompleted];
            if (S->cb.status != MTLCommandBufferStatusCompleted) {
                fprintf(stderr, "command buffer failed: %s\n", S->cb.error.localizedDescription.UTF8String);
                exit(1);
            }
            u32 *bc = (u32 *)S->bcnt.contents, *misc = (u32 *)S->misc.contents;
            u64 total = 0;
            for (u32 b = 0; b < B; b++) total += bc[b];
            u32 nsp = misc[0], nout = misc[1], novf = misc[2];
            if (nsp > spillcap || nout > outcap) {
                fprintf(stderr, "window %llu: spill %u / out %u overflow - rerun with larger -v or cap\n",
                        (unsigned long long)S->w, nsp, nout);
                exit(1);
            }
            u64 cnt[MAXM + 1] = {0}, minv[MAXM + 1] = {0};
            u64 vmask = (vbits == 32) ? 0xFFFFFFFFull : ((1ull << vbits) - 1);
            u64 *recs = 0; u32 *recm_ = 0; size_t nrec = 0, caprec = 0;
            #define ADDVAL(sv, mv) do { u64 _s = (sv); u32 _m = (mv); u32 _mm = _m > MAXM ? MAXM : _m; \
                cnt[_mm]++; if (!minv[_mm] || _s < minv[_mm]) minv[_mm] = _s; \
                if ((int)_m >= recm) { if (nrec == caprec) { caprec = caprec ? 2 * caprec : 256; \
                    recs = realloc(recs, caprec * 8); recm_ = realloc(recm_, caprec * 4); } \
                    recs[nrec] = _s; recm_[nrec] = _m; nrec++; } } while (0)
            u32 *o = (u32 *)S->out.contents;
            for (u32 r = 0; r < nout; r++) {
                u64 s = S->L + ((u64)o[3 * r] << vbits) + (o[3 * r + 1] & vmask);
                ADDVAL(s, o[3 * r + 2]);
            }
            if (novf) {
                // recount flagged buckets on the CPU (main region + spilled elements)
                u32 *ob = (u32 *)S->ovf.contents;
                u64 *sp = (u64 *)S->spill.contents;
                u32 *bd = (u32 *)S->bdata.contents;
                for (u32 r = 0; r < novf; r++) {
                    u32 b = ob[r];
                    u32 n = bc[b] < S->cap ? bc[b] : S->cap;
                    size_t m = 0, capv = n + 1024;
                    u32 *v = malloc(capv * 4);
                    memcpy(v, bd + (u64)b * S->cap, (size_t)n * 4);
                    m = n;
                    for (u32 q = 0; q < nsp; q++)
                        if ((sp[q] >> vbits) == b) {
                            if (m == capv) { capv *= 2; v = realloc(v, capv * 4); }
                            v[m++] = (u32)sp[q];
                        }
                    if (m != bc[b]) { fprintf(stderr, "bucket %u recount mismatch %zu vs %u\n", b, m, bc[b]); exit(1); }
                    qsort(v, m, 4, cmpu32);
                    for (size_t a = 0; a < m;) {
                        size_t e = a + 1;
                        while (e < m && v[e] == v[a]) e++;
                        if (e - a >= 2) ADDVAL(S->L + ((u64)b << vbits) + (v[a] & vmask), (u32)(e - a));
                        a = e;
                    }
                    free(v);
                }
            }
            u64 multi = 0;
            for (int mm = 2; mm <= MAXM; mm++) multi += (u64)mm * cnt[mm];
            cnt[1] = total - multi;
            int maxm = 1;
            for (int mm = 2; mm <= MAXM; mm++) if (cnt[mm]) maxm = mm;
            fprintf(fwin, "W %llu %llu %llu %llu", (unsigned long long)S->w, (unsigned long long)S->lo,
                    (unsigned long long)S->hi, (unsigned long long)total);
            for (int mm = 2; mm <= maxm; mm++) fprintf(fwin, " %llu", (unsigned long long)cnt[mm]);
            fprintf(fwin, " |");
            for (int mm = 2; mm <= maxm; mm++) fprintf(fwin, " %llu", (unsigned long long)minv[mm]);
            fprintf(fwin, "\n");
            for (size_t r = 0; r < nrec; r++) fprintf(frec, "%llu %u\n", (unsigned long long)recs[r], recm_[r]);
            fflush(fwin); fflush(frec);
            free(recs); free(recm_);
            g_trip += total; g_done++;
            n_ovf_tot += novf; n_spill_tot += nsp;
            gpu_busy += S->cb.GPUEndTime - S->cb.GPUStartTime;
            if (S->cb0) { [S->cb0 waitUntilCompleted]; t_gen_gpu += S->cb0.GPUEndTime - S->cb0.GPUStartTime; t_det_gpu += S->cb.GPUEndTime - S->cb.GPUStartTime; }
            if (S->hi > S->lo) est_dens = (double)total / (double)(S->hi - S->lo);
            S->busy = 0;
        };

        for (u64 w = wstart; w <= wlast; w++) {
            Slot *S = &slots[(w - wstart) % nslots];
            if (S->busy) finish(S);
            u64 L = w << wbits, lo = L < Nlo ? Nlo : L, hi = L + W > Nhi ? Nhi : L + W;
            // per-k active pair ranges for this window -> units
            Unit *U = (Unit *)S->units.contents;
            u32 nu = 0;
            while (kact < K1 && (u128)3 * C[kact] < lo) kact++;
            for (int k = kact; k < K1; k++) {
                u64 ck = C[k];
                if (ck + 16 >= hi) break;
                int x = k - K0;
                int a = jl[x], e = je[x], jnew = first ? e : e;
                while (a < k + 1 && (u128)2 * C[a] + ck < lo) a++;
                if (!first) {
                    jnew = e;
                    while (e < k + 1 && (u128)C[e] + ck + 8 < hi) e++;
                }
                if (e < a) e = a;
                jl[x] = a; je[x] = e;
                if ((u32)(e - a) > capk[x]) { fprintf(stderr, "ring too small at k=%d (window %llu)\n", k, (unsigned long long)w); exit(1); }
                for (int jb = a; jb < e; jb += UNIT_MAX) {
                    int jend = jb + UNIT_MAX < e ? jb + UNIT_MAX : e;
                    if (nu >= maxunits) { fprintf(stderr, "too many units\n"); exit(1); }
                    U[nu].k = (u32)k; U[nu].jb = (u32)jb; U[nu].je = (u32)jend;
                    U[nu].jnew = (u32)(jnew > jb ? jnew : jb);
                    nu++;
                }
            }
            first = 0;
            // bucket capacity from the previous window's total
            u32 cap = (u32)(est_dens * (double)(1ull << vbits) * 1.25) + 128;
            if (cap > capmax) cap = capmax;
            WinParams *P = (WinParams *)S->params.contents;
            P->L = L; P->lo = lo; P->hi = hi; P->vbits = vbits; P->cap = cap; P->K0 = (u32)K0;
            P->nunits = nu; P->spillcap = spillcap; P->outcap = outcap; P->nbuckets = B;
            P->widx = (u32)w; P->wbits = (u32)wbits; P->pad1 = P->pad2 = P->pad3 = 0;
            S->w = w; S->L = L; S->lo = lo; S->hi = hi; S->cap = cap; S->nunits = nu;

            id<MTLCommandBuffer> cb = [queue commandBuffer], cb0 = nil;
            id<MTLBlitCommandEncoder> bl = [cb blitCommandEncoder];
            [bl fillBuffer:S->bcnt range:NSMakeRange(0, 4ull * B) value:0];
            [bl fillBuffer:S->misc range:NSMakeRange(0, 64) value:0];
            [bl endEncoding];
            if (nu) {
                id<MTLComputeCommandEncoder> e = [cb computeCommandEncoder];
                [e setComputePipelineState:pgen];
                [e setBuffer:bC offset:0 atIndex:0];
                [e setBuffer:bstate offset:0 atIndex:1];
                [e setBuffer:bsoff offset:0 atIndex:2];
                [e setBuffer:bcmask offset:0 atIndex:3];
                [e setBuffer:S->units offset:0 atIndex:4];
                [e setBuffer:S->bcnt offset:0 atIndex:5];
                [e setBuffer:S->bdata offset:0 atIndex:6];
                [e setBuffer:S->params offset:0 atIndex:7];
                [e setBuffer:S->misc offset:0 atIndex:8];
                [e setBuffer:S->spill offset:0 atIndex:9];
                [e dispatchThreadgroups:MTLSizeMake(nu, 1, 1) threadsPerThreadgroup:MTLSizeMake(GEN_TG, 1, 1)];
                [e endEncoding];
                if (prof) { [cb commit]; cb0 = cb; cb = [queue commandBuffer]; }
                id<MTLComputeCommandEncoder> d = [cb computeCommandEncoder];
                [d setComputePipelineState:pdet];
                [d setBuffer:S->bcnt offset:0 atIndex:5];
                [d setBuffer:S->bdata offset:0 atIndex:6];
                [d setBuffer:S->params offset:0 atIndex:7];
                [d setBuffer:S->misc offset:0 atIndex:8];
                [d setBuffer:S->out offset:0 atIndex:10];
                [d setBuffer:S->ovf offset:0 atIndex:11];
                [d dispatchThreadgroups:MTLSizeMake(B, 1, 1) threadsPerThreadgroup:MTLSizeMake(DET_TG, 1, 1)];
                [d endEncoding];
            }
            [cb commit];
            S->cb = cb;
            S->cb0 = cb0;
            S->busy = 1;
            double tn = now();
            if (tn - t_last > 10) {
                t_last = tn;
                double el = tn - t_start;
                fprintf(stderr, "  %llu/%llu windows  %.4e triples  %.0fs  %.2f Gtrip/s  (gpu busy %.0f%%, ovf %llu, spill %llu)\n",
                        (unsigned long long)(g_done + (wstart - wfirst)), (unsigned long long)nw, (double)g_trip, el,
                        g_trip / el / 1e9, 100 * gpu_busy / el, (unsigned long long)n_ovf_tot, (unsigned long long)n_spill_tot);
            }
        }
        for (int s = 0; s < nslots; s++) {
            Slot *S = &slots[(wlast + 1 - wstart + s) % nslots];
            if (S->busy) finish(S);
        }
        for (int s = 0; s < nslots; s++) if (slots[s].busy) finish(&slots[s]);
        double el = now() - t_start;
        fprintf(stderr, "done: %llu triples in %.2fs (%.2f Gtrip/s); gpu busy %.1fs; overflow buckets %llu, spilled %llu\n",
                (unsigned long long)g_trip, el, g_trip / el / 1e9, gpu_busy, (unsigned long long)n_ovf_tot,
                (unsigned long long)n_spill_tot);
        if (prof) fprintf(stderr, "profile: gen %.2fs (%.2f Gtrip/s)  detect %.2fs (%.2f Gtrip/s)\n", t_gen_gpu, g_trip / t_gen_gpu / 1e9, t_det_gpu, g_trip / t_det_gpu / 1e9);
        fclose(fwin);
        fclose(frec);
    }
    return 0;
}
