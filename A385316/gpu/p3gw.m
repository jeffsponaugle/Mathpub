// p3gw.m -- 128-bit version of p3gt.m (Metal): exhaustive multiplicity count of
// n = p^3 + q^3 + r^3, p <= q <= r prime, over [Nlo, Nhi) with no 1.8e19 limit.
//
// Same algorithm, kernels and output as p3gt (see p3gt.m): windows of width W = 2^wbits in order, per
// (j,k) pair the next i and an 8-bit next-window tag in a per-k ring buffer; per window the host cuts the
// active pairs into units, `gen` emits the window's elements into 2^(wbits-vbits) buckets, `detect` finds
// repeated values.  Differences: cubes, window bounds and all host arithmetic are 128-bit (the kernels in
// p3gw.metal use two 64-bit words), ring offsets are 64-bit (state > 16 GB near 1e20), and the .win/.rec
// files print values above 2^64 in decimal (same format, so resuming, agg.py and make_submission.py work).
//
// usage: p3gw Nlo Nhi [-w wbits] [-v vbits] [-r recm] [-o prefix] [-s slots] [-k kernels.metal]
// build: clang -O2 -fobjc-arc -framework Metal -framework Foundation p3gw.m -o p3gw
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
typedef struct {                       // must match WinParams in p3gw.metal (96 bytes)
    u64 L[2], lo[2], hi[2];            // [0] = low word, [1] = high word
    u64 widx;
    u32 vbits, cap, K0, nunits;
    u32 spillcap, outcap, nbuckets, wbits;
    u32 pad0, pad1;
} WinParams;

static u128 *C;
static int np;
static u128 Nlo, Nhi, W;
static int wbits = 42, vbits = 26, recm = 4, nslots = 2, prof = 0;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
static inline int lb(u128 x, int a, int b) {   // first index in [a,b) with C[i] >= x
    while (a < b) { int m = (a + b) >> 1; if (C[m] < x) a = m + 1; else b = m; }
    return a;
}
static int cmpu32(const void *a, const void *b) {
    u32 x = *(const u32 *)a, y = *(const u32 *)b;
    return x < y ? -1 : x > y;
}
static int cmpu64(const void *a, const void *b) {
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : x > y;
}
static u128 parse128(const char *s) {          // integer, or exact decimal like 1.8e19
    u128 x = 0; int frac = -1, ex = 0;
    for (; *s; s++) {
        if (*s >= '0' && *s <= '9') { x = x * 10 + (u64)(*s - '0'); if (frac >= 0) frac++; }
        else if (*s == '.') frac = 0;
        else if (*s == 'e' || *s == 'E') { ex = atoi(s + 1); break; }
        else break;
    }
    if (frac > 0) ex -= frac;
    for (; ex > 0; ex--) x *= 10;
    for (; ex < 0; ex++) x /= 10;
    return x;
}
static const char *s128(u128 x, char *buf) {  // decimal (buf >= 48 bytes)
    char t[48]; int n = 0;
    do { t[n++] = (char)('0' + (int)(x % 10)); x /= 10; } while (x);
    for (int i = 0; i < n; i++) buf[i] = t[n - 1 - i];
    buf[n] = 0;
    return buf;
}
static void set2(u64 *d, u128 x) { d[0] = (u64)x; d[1] = (u64)(x >> 64); }

// rough triple density near s (triples per unit), for sizing the buckets
static double density_est(double s) {
    double T = 3.9e10 * (s / 3.166e14) * pow(33.39 / log(s), 3) * 0.96;
    return T / s * (1 - 3 / log(s));
}

typedef struct {
    id<MTLBuffer> units, params, bcnt, bdata, misc, spill, out, ovf;
    id<MTLCommandBuffer> cb, cb0;
    int busy;
    u64 w;
    u128 L, lo, hi;
    u32 cap, nunits;
} Slot;

int main(int argc, char **argv) {
    @autoreleasepool {
        if (argc < 3) {
            fprintf(stderr, "usage: p3gw Nlo Nhi [-w wbits] [-v vbits] [-r recm] [-o prefix] [-s slots] [-k kernels.metal]\n");
            return 1;
        }
        Nlo = parse128(argv[1]);
        Nhi = parse128(argv[2]);
        const char *prefix = "p3gw", *kpath = 0;
        for (int a = 3; a < argc; a++) {
            if (!strcmp(argv[a], "-w")) wbits = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-v")) vbits = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-r")) recm = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-o")) prefix = argv[++a];
            else if (!strcmp(argv[a], "-s")) nslots = atoi(argv[++a]);
            else if (!strcmp(argv[a], "-k")) kpath = argv[++a];
            else if (!strcmp(argv[a], "-p")) prof = 1;
        }
        if (Nlo >= Nhi || Nhi > ((u128)1 << 100)) { fprintf(stderr, "bad range\n"); return 1; }
        if (vbits > 32 || vbits >= wbits || wbits - vbits > 20 || wbits > 60) { fprintf(stderr, "bad wbits/vbits\n"); return 1; }
        if (nslots < 1 || nslots > 4) nslots = 2;
        W = (u128)1 << wbits;
        const u32 B = 1u << (wbits - vbits);
        UNIT_MAX = Nlo < (u128)1000000000000000000ull ? 256 : 1024;
        if (getenv("P3G_UNIT")) UNIT_MAX = atoi(getenv("P3G_UNIT"));
        char sb1[48], sb2[48], sb3[48];

        // primes / cubes
        u64 pm = 2;
        while ((u128)(pm + 1) * (pm + 1) * (pm + 1) < Nhi) pm++;
        pm += 1;
        char *comp = calloc(pm + 1, 1);
        C = malloc(sizeof(u128) * (pm + 2 + CPAD));
        for (u64 i = 2; i <= pm; i++) {
            if (comp[i]) continue;
            C[np++] = (u128)i * i * i;
            for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
        }
        for (int i = 0; i < CPAD; i++) C[np + i] = ~(u128)0;   // > any limit
        free(comp);
        if (np >= (1 << 24)) { fprintf(stderr, "too many primes for 24-bit state\n"); return 1; }

        // windows and resume: continue after the longest completed prefix
        const u64 wfirst = (u64)(Nlo >> wbits), wlast = (u64)((Nhi - 1) >> wbits);
        const u64 nw = wlast - wfirst + 1;
        char fn[1024];
        snprintf(fn, sizeof fn, "%s.win", prefix);
        unsigned char *done = calloc(nw, 1);
        FILE *f = fopen(fn, "r");
        if (f) {
            char line[8192];
            while (fgets(line, sizeof line, f)) {
                if (line[0] != 'W' || line[1] != ' ') continue;
                char *p = line + 2;
                u128 w = parse128(p); p = strchr(p, ' '); if (!p) continue;
                u128 llo = parse128(++p); p = strchr(p, ' '); if (!p) continue;
                u128 lhi = parse128(++p);
                if (w < wfirst || w > wlast) continue;
                u128 L = w << wbits, elo = L < Nlo ? Nlo : L, ehi = L + W > Nhi ? Nhi : L + W;
                if (llo == elo && lhi == ehi) done[(u64)w - wfirst] = 1;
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
        u128 lo0 = (u128)wstart << wbits;
        if (lo0 < Nlo) lo0 = Nlo;

        // k range of the run, ring capacities for the per-k pair state
        const int K0 = lb((lo0 + 2) / 3, 0, np);
        const int K1 = lb(Nhi > 16 ? Nhi - 16 : 0, 0, np);
        const int nk = K1 - K0;
        u32 *capk = calloc(nk + 1, sizeof(u32));
        {
            // capacity per k = max over the run's windows of the active j range: 1024 windows spread over
            // the run plus, for each k, the windows around C[k] (where its width spikes)
            const u64 wlo = wstart, whi = wlast;
            void (^width_at)(u64, int) = ^(u64 wi, int kk) {
                u128 L_ = (u128)wi << wbits, lo_ = L_ < lo0 ? lo0 : L_, hi_ = L_ + W > Nhi ? Nhi : L_ + W;
                u128 ck_ = C[kk];
                if (3 * ck_ < lo_ || ck_ + 16 >= hi_) return;
                int jl_ = lb(lo_ > ck_ ? (lo_ - ck_ + 1) / 2 : 0, 0, np);
                int je_ = lb(hi_ - ck_ - 8, 0, np);
                if (je_ > kk + 1) je_ = kk + 1;
                int wd = je_ - jl_;
                if (wd > (int)capk[kk - K0]) capk[kk - K0] = wd;
            };
            const int NS = 1024;
            for (int x = 0; x <= NS; x++) {
                u64 wi = wlo + (u64)((long double)(whi - wlo) * x / NS);
                for (int k = K0; k < K1; k++) width_at(wi, k);
            }
            for (int k = K0; k < K1; k++) {
                long long wc = (long long)(u64)(C[k] >> wbits);
                for (int d = -2; d <= 2; d++) {
                    long long wi = wc + d;
                    if (wi >= (long long)wlo && wi <= (long long)whi) width_at((u64)wi, k);
                }
            }
        }
        u64 *soff = calloc(nk + 1, sizeof(u64));
        u32 *cmask = calloc(nk + 1, sizeof(u32));
        u64 stot = 0, maxunits = 0;
        for (int x = 0; x < nk; x++) {
            u32 c = capk[x] + capk[x] / 8 + 128, p2 = 1;
            while (p2 < c) p2 <<= 1;
            capk[x] = p2;
            cmask[x] = p2 - 1;
            soff[x] = stot;
            stot += p2;
            maxunits += p2 / UNIT_MAX + 2;
        }

        // Metal
        id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
        NSError *err = nil;
        NSString *kfile = kpath ? [NSString stringWithUTF8String:kpath]
                                : [[[NSString stringWithUTF8String:argv[0]] stringByDeletingLastPathComponent]
                                      stringByAppendingPathComponent:@"p3gw.metal"];
        NSString *ksrc = [NSString stringWithContentsOfFile:kfile encoding:NSUTF8StringEncoding error:&err];
        if (!ksrc) { fprintf(stderr, "cannot read %s\n", kfile.UTF8String); return 1; }
        MTLCompileOptions *opt = [MTLCompileOptions new];
        opt.mathMode = MTLMathModeSafe;
        opt.preprocessorMacros = @{@"UNIT_MAX": @(UNIT_MAX)};
        id<MTLLibrary> lib = [dev newLibraryWithSource:ksrc options:opt error:&err];
        if (!lib) { fprintf(stderr, "kernel compile error: %s\n", err.localizedDescription.UTF8String); return 1; }
        id<MTLComputePipelineState> pgen = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"gen"] error:&err];
        id<MTLComputePipelineState> pdet = [dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"detect"] error:&err];
        if (!pgen || !pdet) { fprintf(stderr, "pipeline error: %s\n", err.localizedDescription.UTF8String); return 1; }
        id<MTLCommandQueue> queue = [dev newCommandQueue];

        u64 *C2 = malloc(16 * (np + CPAD));                    // cubes as (low, high) word pairs
        for (int i = 0; i < np + CPAD; i++) set2(C2 + 2 * i, C[i]);
        id<MTLBuffer> bC = [dev newBufferWithBytes:C2 length:16 * (np + CPAD) options:MTLResourceStorageModeShared];
        free(C2);
        id<MTLBuffer> bstate = [dev newBufferWithLength:4 * (stot + 1) options:MTLResourceStorageModeShared];
        id<MTLBuffer> bsoff = [dev newBufferWithBytes:soff length:8 * (nk + 1) options:MTLResourceStorageModeShared];
        id<MTLBuffer> bcmask = [dev newBufferWithBytes:cmask length:4 * (nk + 1) options:MTLResourceStorageModeShared];
        if (!bstate) { fprintf(stderr, "cannot allocate %.2f GB of pair state\n", 4.0 * stot / 1e9); return 1; }
        u32 *state = (u32 *)bstate.contents;

        const double dens0 = density_est((double)lo0 + (double)W / 2);
        const u32 capmax = (u32)(dens0 * (double)(1ull << vbits) * 1.6) + 512;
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
            if (!S->bdata || !S->spill || !S->units) { fprintf(stderr, "out of GPU memory\n"); return 1; }
        }
        fprintf(stderr, "p3gw: %s  [%s, %s) np=%d W=2^%d buckets=2^%d (cap %u) windows=%llu (start %llu) unit=%d "
                        "k=[%d,%d) state=%.2f GB bdata=%.2f GB/slot x%d\n",
                dev.name.UTF8String, s128(Nlo, sb1), s128(Nhi, sb2), np, wbits, wbits - vbits, capmax,
                (unsigned long long)nw, (unsigned long long)(wstart - wfirst), UNIT_MAX, K0, K1,
                4.0 * stot / 1e9, 4.0 * B * capmax / 1e9, nslots);

        // host-side per-k active ranges; initial state for the first window
        int *jl = calloc(nk + 1, sizeof(int)), *je = calloc(nk + 1, sizeof(int));
        double t0 = now();
        {
            u128 lo = lo0, hi = ((u128)wstart << wbits) + W;
            if (hi > Nhi) hi = Nhi;
            for (int k = K0; k < K1; k++) {
                u128 ck = C[k];
                int x = k - K0;
                if (ck + 16 >= hi || 3 * ck < lo) { jl[x] = je[x] = 0; continue; }
                int a = lb(lo > ck ? (lo - ck + 1) / 2 : 0, 0, np);
                int e = lb(hi - ck - 8, 0, np);
                if (e > k + 1) e = k + 1;
                if (e < a) e = a;
                jl[x] = a; je[x] = e;
                if ((u32)(e - a) > capk[x]) { fprintf(stderr, "ring too small at k=%d\n", k); return 1; }
                if (e <= a) continue;
                u128 t = C[a] + ck;                    // < hi for active pairs
                int ilo = t >= lo ? 0 : lb(lo - t, 0, a + 1);
                for (int j = a; j < e; j++) {
                    t = C[j] + ck;
                    while (ilo > 0 && C[ilo - 1] + t >= lo) ilo--;
                    // tag: window of the first element >= lo (exhausted / far: re-check in 255 windows)
                    u32 tag = (u32)((wstart + 255) & 255);
                    if (ilo <= j) {
                        u128 wn = (t + C[ilo]) >> wbits;
                        if (wn >= wstart && wn - wstart < 255) tag = (u32)(wn & 255);
                    }
                    state[soff[x] + (j & cmask[x])] = ((u32)ilo << 8) | tag;
                }
            }
        }
        fprintf(stderr, "  state init %.2fs\n", now() - t0);
        int kact = K0;
        int first = 1;
        __block double est_dens = dens0;
        __block u64 g_trip = 0, g_done = 0, n_ovf_tot = 0, n_spill_tot = 0;
        __block double gpu_busy = 0, t_gen_gpu = 0, t_det_gpu = 0;
        double t_start = now(), t_last = t_start;
        const u64 vmask = (vbits == 32) ? 0xFFFFFFFFull : ((1ull << vbits) - 1);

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
            u64 cnt[MAXM + 1] = {0};
            u128 minv[MAXM + 1] = {0};
            u128 *recs = 0; u32 *recm_ = 0; size_t nrec = 0, caprec = 0;
            #define ADDVAL(sv, mv) do { u128 _s = (sv); u32 _m = (mv); u32 _mm = _m > MAXM ? MAXM : _m; \
                cnt[_mm]++; if (!minv[_mm] || _s < minv[_mm]) minv[_mm] = _s; \
                if ((int)_m >= recm) { if (nrec == caprec) { caprec = caprec ? 2 * caprec : 256; \
                    recs = realloc(recs, caprec * sizeof(u128)); recm_ = realloc(recm_, caprec * 4); } \
                    recs[nrec] = _s; recm_[nrec] = _m; nrec++; } } while (0)
            u32 *o = (u32 *)S->out.contents;
            for (u32 r = 0; r < nout; r++) {
                u128 s = S->L + ((u128)o[3 * r] << vbits) + (o[3 * r + 1] & vmask);
                ADDVAL(s, o[3 * r + 2]);
            }
            if (novf) {
                // recount flagged buckets on the CPU (main region + spilled elements, grouped by bucket)
                u32 *ob = (u32 *)S->ovf.contents;
                u64 *sp = (u64 *)S->spill.contents;
                u32 *bd = (u32 *)S->bdata.contents;
                qsort(sp, nsp, 8, cmpu64);
                for (u32 r = 0; r < novf; r++) {
                    u32 b = ob[r];
                    u32 n = bc[b] < S->cap ? bc[b] : S->cap;
                    size_t a0 = 0, a1 = nsp;
                    while (a0 < a1) { size_t mid = (a0 + a1) / 2; if ((sp[mid] >> vbits) < b) a0 = mid + 1; else a1 = mid; }
                    size_t m = n, capv = n + 1024;
                    u32 *v = malloc(capv * 4);
                    memcpy(v, bd + (u64)b * S->cap, (size_t)n * 4);
                    for (size_t q = a0; q < nsp && (sp[q] >> vbits) == b; q++) {
                        if (m == capv) { capv *= 2; v = realloc(v, capv * 4); }
                        v[m++] = (u32)sp[q];
                    }
                    if (m != bc[b]) { fprintf(stderr, "bucket %u recount mismatch %zu vs %u\n", b, m, bc[b]); exit(1); }
                    qsort(v, m, 4, cmpu32);
                    for (size_t a = 0; a < m;) {
                        size_t e = a + 1;
                        while (e < m && v[e] == v[a]) e++;
                        if (e - a >= 2) ADDVAL(S->L + ((u128)b << vbits) + (v[a] & vmask), (u32)(e - a));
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
            char b1[48], b2[48], b3[48];
            fprintf(fwin, "W %llu %s %s %llu", (unsigned long long)S->w, s128(S->lo, b1), s128(S->hi, b2),
                    (unsigned long long)total);
            for (int mm = 2; mm <= maxm; mm++) fprintf(fwin, " %llu", (unsigned long long)cnt[mm]);
            fprintf(fwin, " |");
            for (int mm = 2; mm <= maxm; mm++) fprintf(fwin, " %s", s128(minv[mm], b3));
            fprintf(fwin, "\n");
            for (size_t r = 0; r < nrec; r++) fprintf(frec, "%s %u\n", s128(recs[r], b1), recm_[r]);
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
            u128 L = (u128)w << wbits, lo = L < Nlo ? Nlo : L, hi = L + W > Nhi ? Nhi : L + W;
            // per-k active pair ranges for this window -> units
            Unit *U = (Unit *)S->units.contents;
            u32 nu = 0;
            while (kact < K1 && 3 * C[kact] < lo) kact++;
            for (int k = kact; k < K1; k++) {
                u128 ck = C[k];
                if (ck + 16 >= hi) break;
                int x = k - K0;
                int a = jl[x], e = je[x], jnew = e;
                while (a < k + 1 && 2 * C[a] + ck < lo) a++;
                if (!first) {
                    jnew = e;
                    while (e < k + 1 && C[e] + ck + 8 < hi) e++;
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
            u32 cap = (u32)(est_dens * (double)(1ull << vbits) * 1.25) + 128;
            if (cap > capmax) cap = capmax;
            WinParams *P = (WinParams *)S->params.contents;
            memset(P, 0, sizeof *P);
            set2(P->L, L); set2(P->lo, lo); set2(P->hi, hi);
            P->widx = w; P->vbits = vbits; P->cap = cap; P->K0 = (u32)K0;
            P->nunits = nu; P->spillcap = spillcap; P->outcap = outcap; P->nbuckets = B; P->wbits = (u32)wbits;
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
        (void)sb3;
        fclose(fwin);
        fclose(frec);
    }
    return 0;
}
