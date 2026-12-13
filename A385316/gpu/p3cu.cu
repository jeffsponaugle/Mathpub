// p3cu.cu -- CUDA version of p3gt (see p3gt.m / p3gt.metal): exhaustive multiplicity count of
// n = p^3 + q^3 + r^3, p <= q <= r prime, over [Nlo, Nhi), in 128-bit arithmetic (no 1.8e19 limit).
//
// Same algorithm and output as p3gt: windows of width W = 2^wbits in order; for every (j,k) pair
// (j = middle, k = largest prime index) the index of its next smallest prime i and the window of its
// next element (8-bit tag) live in a per-k ring buffer on the GPU.  Per window:
//   host:   advance each k's active j range, cut it into units of UNIT pairs
//   gen:    one block per unit; run lengths by 8 probes + exponential search, a block scan splits the
//           unit's elements evenly over the threads, elements scattered into 2^(wbits-vbits) buckets
//   detect: one block per bucket; two-bitmap filter in shared memory, bitonic sort of the candidates
//   host:   statistics; rare overflowing buckets are recounted on the CPU
// Two slots (streams): detect of window w overlaps gen of window w+1; gen kernels are ordered by an
// event chain because they share the pair state.  .win/.rec files are identical in format to
// p3s3/p3gt (values may exceed 2^64), so resuming, agg.py and make_submission.py work unchanged.
//
// usage: p3cu Nlo Nhi [-w wbits] [-v vbits] [-r recm] [-o prefix] [-d device] [-u unit]
// build: nvcc -O3 -arch=native -o p3cu p3cu.cu
#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;

#define GEN_TG 256
#define DET_TG 256
#define BM_WORDS 2048          // detect filter: 2 bitmaps of BM_WORDS*32 = 2^16 bits
#define CMAX 2048              // detect: max candidates per bucket
#define MAXM 32
#define CPAD 16
#define NSLOT 2
#define M_SPILL 0
#define M_OUT 1
#define M_OVF 2

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1); } } while (0)

struct Unit { u32 k, jb, je, jnew; };      // pairs j in [jb, je) with largest index k; j >= jnew are new
struct WinParams {
    u128 L, lo, hi;                         // window base and bounds
    u64 widx;                               // window index L >> wbits
    u32 vbits, cap, K0, nunits, spillcap, outcap, nbuckets, wbits;
};

// ------------------------------------------------------------------------------------------------
// kernels

template <int UNIT>
__global__ void __launch_bounds__(GEN_TG) gen(const u128 *__restrict__ C, u32 *__restrict__ state,
                                              const u64 *__restrict__ soff, const u32 *__restrict__ cmask,
                                              const Unit *__restrict__ units, u32 *bcnt, u32 *bdata,
                                              const WinParams P, u32 *misc, u64 *spill)
{
    __shared__ u32 toff[UNIT], tlen[UNIT], tist[UNIT];
    __shared__ u32 sgsum[GEN_TG / 32];
    __shared__ u32 ttotal;
    const u32 tid = threadIdx.x, lane = tid & 31, sg = tid >> 5;
    const Unit u = units[blockIdx.x];
    const u32 npairs = u.je - u.jb;
    const u128 ck = C[u.k];
    const u64 so = soff[u.k - P.K0];
    const u32 cm = cmask[u.k - P.K0];
    const u128 hi = P.hi;

    // 1. run of each pair: i in [i0, e) with C[i] + t < hi and i <= j
    const u32 per = UNIT / GEN_TG;
    u32 mysum = 0;
    for (u32 r = 0; r < per; r++) {
        const u32 q = tid * per + r;
        u32 len = 0, i0 = 0;
        if (q < npairs) {
            const u32 j = u.jb + q;
            const u128 t = C[j] + ck;
            const u128 lim = hi - t;                       // need C[i] < lim
            const u64 sidx = so + (j & cm);
            // state word: next i << 8 | (window index of the next element) & 255
            const bool isnew = j >= u.jnew;
            const u32 word = isnew ? 0u : state[sidx];
            const bool due = isnew || (word & 255u) == (u32)(P.widx & 255u);
            i0 = word >> 8;
            const u32 jend = j + 1;
            u32 e = i0;
            if (due && i0 < jend) {
                u32 c = 0;                                 // 8 probes (C is increasing and padded)
#pragma unroll
                for (u32 m = 0; m < 8; m++) c += C[i0 + m] < lim ? 1u : 0u;
                c = min(c, jend - i0);
                e = i0 + c;
                if (c == 8 && e < jend) {
                    u32 a = e - 1, d = 1;
                    while (a + d < jend && C[a + d] < lim) { a += d; d <<= 1; }
                    u32 b = min(a + d, jend);
                    while (b - a > 1) {
                        u32 m = (a + b) >> 1;
                        if (C[m] < lim) a = m; else b = m;
                    }
                    e = b;
                }
            }
            len = e - i0;
            if (due) {
                // tag the window of the next element; far or exhausted pairs are re-checked in 255 windows
                u32 tag = (u32)((P.widx + 255u) & 255u);
                if (e < jend) {
                    const u128 wn = (t + C[e]) >> P.wbits;
                    if (wn >= P.widx && wn - P.widx < 255) tag = (u32)(wn & 255u);
                }
                state[sidx] = (e << 8) | tag;
            }
        }
        tlen[q] = len;
        tist[q] = i0;
        mysum += len;
    }
    // 2. block-wide exclusive scan of the per-thread sums, then per-pair offsets
    u32 x = mysum;
#pragma unroll
    for (u32 o = 1; o < 32; o <<= 1) {
        u32 y = __shfl_up_sync(0xffffffffu, x, o);
        if (lane >= o) x += y;
    }
    const u32 ex = x - mysum;
    if (lane == 31) sgsum[sg] = x;
    __syncthreads();
    if (sg == 0) {
        const u32 v = lane < GEN_TG / 32 ? sgsum[lane] : 0;
        u32 y = v;
#pragma unroll
        for (u32 o = 1; o < 32; o <<= 1) {
            u32 z = __shfl_up_sync(0xffffffffu, y, o);
            if (lane >= o) y += z;
        }
        if (lane < GEN_TG / 32) sgsum[lane] = y - v;
        if (lane == GEN_TG / 32 - 1) ttotal = y;
    }
    __syncthreads();
    u32 base = ex + sgsum[sg];
    for (u32 r = 0; r < per; r++) {
        const u32 q = tid * per + r;
        toff[q] = base;
        base += tlen[q];
    }
    __syncthreads();

    // 3. emit: thread tid handles elements [e0, e1) of the unit's total
    const u32 Et = ttotal;
    const u32 e0 = (u32)(((u64)tid * Et) / GEN_TG);
    const u32 e1 = (u32)(((u64)(tid + 1) * Et) / GEN_TG);
    if (e0 >= e1) return;
    u32 lo_q = 0, hi_q = npairs;                           // invariant: toff[lo_q] <= e0
    while (hi_q - lo_q > 1) {
        u32 m = (lo_q + hi_q) >> 1;
        if (toff[m] <= e0) lo_q = m; else hi_q = m;
    }
    u32 q = lo_q;
    while (toff[q] + tlen[q] <= e0) q++;                   // skip empty runs
    u32 i = tist[q] + (e0 - toff[q]);
    u32 qend = toff[q] + tlen[q];
    u128 t = C[u.jb + q] + ck;
    const u128 L = P.L;
    const u32 vb = P.vbits, cap = P.cap;
    for (u32 e = e0; e < e1; e++) {
        if (e == qend) {
            q++;
            while (tlen[q] == 0) q++;
            i = tist[q];
            qend = toff[q] + tlen[q];
            t = C[u.jb + q] + ck;
        }
        const u64 off = (u64)(t + C[i] - L);
        i++;
        const u32 b = (u32)(off >> vb);
        const u32 pos = atomicAdd(&bcnt[b], 1u);
        if (pos < cap) bdata[(u64)b * cap + pos] = (u32)off;
        else {
            const u32 sp = atomicAdd(&misc[M_SPILL], 1u);
            if (sp < P.spillcap) spill[sp] = off;
        }
    }
}

__device__ __forceinline__ u32 fhash(u32 x) { return (x * 0x9E3779B1u) >> 16; }   // 2^16 filter bits

// One block per bucket: repeated values -> out (bucket, value, multiplicity).
__global__ void __launch_bounds__(DET_TG) detect(const u32 *__restrict__ bcnt, const u32 *__restrict__ bdata,
                                                 const WinParams P, u32 *misc, u32 *out, u32 *ovf)
{
    __shared__ u32 bm1[BM_WORDS], bm2[BM_WORDS], cand[CMAX];
    __shared__ u32 ncand;
    const u32 b = blockIdx.x, tid = threadIdx.x, tsz = blockDim.x;
    const u32 n = bcnt[b];
    if (n < 2) return;
    if (n > P.cap) {                                       // overflowed: host recounts this bucket
        if (tid == 0) { u32 o = atomicAdd(&misc[M_OVF], 1u); ovf[o] = b; }
        return;
    }
    for (u32 w = tid; w < BM_WORDS; w += tsz) { bm1[w] = 0; bm2[w] = 0; }
    if (tid == 0) ncand = 0;
    __syncthreads();
    const u32 *x = bdata + (u64)b * P.cap;
    for (u32 e = tid; e < n; e += tsz) {
        const u32 h = fhash(x[e]), bit = 1u << (h & 31);
        const u32 old = atomicOr(&bm1[h >> 5], bit);
        if (old & bit) atomicOr(&bm2[h >> 5], bit);
    }
    __syncthreads();
    for (u32 e = tid; e < n; e += tsz) {
        const u32 v = x[e], h = fhash(v);
        if (bm2[h >> 5] & (1u << (h & 31))) {
            const u32 c = atomicAdd(&ncand, 1u);
            if (c < CMAX) cand[c] = v;
        }
    }
    __syncthreads();
    const u32 nc = ncand;
    if (nc < 2) return;
    if (nc > CMAX) {                                       // too many candidates: host recounts
        if (tid == 0) { u32 o = atomicAdd(&misc[M_OVF], 1u); ovf[o] = b; }
        return;
    }
    u32 p2 = 2;
    while (p2 < nc) p2 <<= 1;
    for (u32 e = nc + tid; e < p2; e += tsz) cand[e] = 0xFFFFFFFFu;
    __syncthreads();
    for (u32 k = 2; k <= p2; k <<= 1) {
        for (u32 j = k >> 1; j > 0; j >>= 1) {
            for (u32 e = tid; e < p2; e += tsz) {
                const u32 ix = e ^ j;
                if (ix > e) {
                    const u32 a = cand[e], c2 = cand[ix];
                    const bool up = (e & k) == 0;
                    if ((a > c2) == up) { cand[e] = c2; cand[ix] = a; }
                }
            }
            __syncthreads();
        }
    }
    for (u32 e = tid; e < nc; e += tsz) {
        const u32 v = cand[e];
        if ((e == 0 || cand[e - 1] != v) && e + 1 < nc && cand[e + 1] == v) {
            u32 m = 2;
            while (e + m < nc && cand[e + m] == v) m++;
            const u32 o = atomicAdd(&misc[M_OUT], 1u);
            if (o < P.outcap) { out[3 * o] = b; out[3 * o + 1] = v; out[3 * o + 2] = m; }
        }
    }
}

// ------------------------------------------------------------------------------------------------
// host

static u128 *C;
static int np;
static u128 Nlo, Nhi, W;
static int wbits = 42, vbits = 26, recm = 4, UNIT = 0;

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
static inline int lb(u128 x, int a, int b) {              // first index in [a,b) with C[i] >= x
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
static u128 parse128(const char *s) {                     // integer, or exact decimal like 1.8e19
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
static const char *s128(u128 x, char *buf) {             // decimal string (buf >= 48 bytes)
    char t[48]; int n = 0;
    do { t[n++] = (char)('0' + (int)(x % 10)); x /= 10; } while (x);
    for (int i = 0; i < n; i++) buf[i] = t[n - 1 - i];
    buf[n] = 0;
    return buf;
}
// rough triple density near s (triples per unit), for sizing the buckets
static double density_est(double s) {
    double T = 3.9e10 * (s / 3.166e14) * pow(33.39 / log(s), 3) * 0.96;
    return T / s * (1 - 3 / log(s));
}

struct Slot {
    cudaStream_t st;
    cudaEvent_t done, gendone;
    Unit *units_d, *units_h;
    u32 *bcnt_d, *bcnt_h, *bdata_d, *misc_d, *misc_h, *out_d, *out_h, *ovf_d, *ovf_h;
    u64 *spill_d, *spill_h;
    int busy;
    u64 w;
    u128 L, lo, hi;
    u32 cap, nunits;
};

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: p3cu Nlo Nhi [-w wbits] [-v vbits] [-r recm] [-o prefix] [-d device] [-u unit]\n");
        return 1;
    }
    Nlo = parse128(argv[1]);
    Nhi = parse128(argv[2]);
    const char *prefix = "p3cu";
    int dev = 0;
    for (int a = 3; a < argc; a++) {
        if (!strcmp(argv[a], "-w")) wbits = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-v")) vbits = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-r")) recm = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-o")) prefix = argv[++a];
        else if (!strcmp(argv[a], "-d")) dev = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-u")) UNIT = atoi(argv[++a]);
    }
    if (Nlo >= Nhi || Nhi > ((u128)1 << 100)) { fprintf(stderr, "bad range\n"); return 1; }
    if (vbits > 32 || vbits >= wbits || wbits - vbits > 20 || wbits > 60) { fprintf(stderr, "bad wbits/vbits\n"); return 1; }
    if (UNIT != 256 && UNIT != 1024 && UNIT != 2048) UNIT = Nlo < (u128)1000000000000000000ull ? 256 : 1024;
    W = (u128)1 << wbits;
    const u32 B = 1u << (wbits - vbits);
    char sb1[48], sb2[48], sb3[48];

    // primes / cubes
    u64 pm = 2;
    while ((u128)(pm + 1) * (pm + 1) * (pm + 1) < Nhi) pm++;
    pm += 1;
    char *comp = (char *)calloc(pm + 1, 1);
    C = (u128 *)malloc(sizeof(u128) * (pm + 2 + CPAD));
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
    unsigned char *done = (unsigned char *)calloc(nw, 1);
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
    u32 *capk = (u32 *)calloc(nk + 1, sizeof(u32));
    {
        // capacity per k = max over the run's windows of the active j range, evaluated on 1024 windows
        // spread over the run plus, for each k, the windows around C[k] where its width spikes
        const u64 wlo = wstart, whi = wlast;
        auto width_at = [&](u64 wi, int kk) {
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
    u64 *soff = (u64 *)calloc(nk + 1, sizeof(u64));
    u32 *cmask = (u32 *)calloc(nk + 1, sizeof(u32));
    u64 stot = 0, maxunits = 0;
    for (int x = 0; x < nk; x++) {
        u32 c = capk[x] + capk[x] / 8 + 128, p2 = 1;
        while (p2 < c) p2 <<= 1;
        capk[x] = p2;
        cmask[x] = p2 - 1;
        soff[x] = stot;
        stot += p2;
        maxunits += p2 / UNIT + 2;
    }

    // device
    CK(cudaSetDevice(dev));
    cudaDeviceProp prop;
    CK(cudaGetDeviceProperties(&prop, dev));
    u128 *C_d; u32 *state_d, *cmask_d; u64 *soff_d;
    CK(cudaMalloc(&C_d, sizeof(u128) * (np + CPAD)));
    CK(cudaMemcpy(C_d, C, sizeof(u128) * (np + CPAD), cudaMemcpyHostToDevice));
    CK(cudaMalloc(&state_d, 4 * (stot + 1)));
    CK(cudaMalloc(&soff_d, 8 * (nk + 1)));
    CK(cudaMalloc(&cmask_d, 4 * (nk + 1)));
    CK(cudaMemcpy(soff_d, soff, 8 * (nk + 1), cudaMemcpyHostToDevice));
    CK(cudaMemcpy(cmask_d, cmask, 4 * (nk + 1), cudaMemcpyHostToDevice));

    const double dens0 = density_est((double)lo0 + (double)W / 2);
    const u32 capmax = (u32)(dens0 * (double)(1ull << vbits) * 1.6) + 512;
    const u32 spillcap = 1u << 22, outcap = 1u << 22;
    Slot slots[NSLOT];
    for (int s = 0; s < NSLOT; s++) {
        Slot *S = &slots[s];
        CK(cudaStreamCreateWithFlags(&S->st, cudaStreamNonBlocking));
        CK(cudaEventCreateWithFlags(&S->done, cudaEventDisableTiming));
        CK(cudaEventCreateWithFlags(&S->gendone, cudaEventDisableTiming));
        CK(cudaMalloc(&S->units_d, sizeof(Unit) * maxunits));
        CK(cudaMallocHost(&S->units_h, sizeof(Unit) * maxunits));
        CK(cudaMalloc(&S->bcnt_d, 4ull * B));
        CK(cudaMallocHost(&S->bcnt_h, 4ull * B));
        CK(cudaMalloc(&S->bdata_d, 4ull * B * capmax));
        CK(cudaMalloc(&S->misc_d, 64));
        CK(cudaMallocHost(&S->misc_h, 64));
        CK(cudaMalloc(&S->spill_d, 8ull * spillcap));
        CK(cudaMallocHost(&S->spill_h, 8ull * spillcap));
        CK(cudaMalloc(&S->out_d, 12ull * outcap));
        CK(cudaMallocHost(&S->out_h, 12ull * outcap));
        CK(cudaMalloc(&S->ovf_d, 4ull * B));
        CK(cudaMallocHost(&S->ovf_h, 4ull * B));
        S->busy = 0;
    }
    fprintf(stderr, "p3cu: %s  [%s, %s) np=%d W=2^%d buckets=2^%d (cap %u) windows=%llu (start %llu) unit=%d "
                    "k=[%d,%d) state=%.2f GB bdata=%.2f GB/slot x%d\n",
            prop.name, s128(Nlo, sb1), s128(Nhi, sb2), np, wbits, wbits - vbits, capmax, (unsigned long long)nw,
            (unsigned long long)(wstart - wfirst), UNIT, K0, K1, 4.0 * stot / 1e9, 4.0 * B * capmax / 1e9, NSLOT);

    // host-side per-k active ranges; initial pair state for the first window (built on the host)
    int *jl = (int *)calloc(nk + 1, sizeof(int)), *je = (int *)calloc(nk + 1, sizeof(int));
    double t0 = now();
    {
        u32 *state = (u32 *)malloc(4 * (stot + 1));
        if (!state) { fprintf(stderr, "out of host memory for the state\n"); return 1; }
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
            u128 t = C[a] + ck;                            // < hi for active pairs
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
        CK(cudaMemcpy(state_d, state, 4 * (stot + 1), cudaMemcpyHostToDevice));
        free(state);
    }
    fprintf(stderr, "  state init %.2fs\n", now() - t0);

    int kact = K0, first = 1;
    double est_dens = dens0;
    u64 g_trip = 0, g_done = 0, n_ovf_tot = 0, n_spill_tot = 0;
    double t_start = now(), t_last = t_start;
    const u64 vmask = (vbits == 32) ? 0xFFFFFFFFull : ((1ull << vbits) - 1);
    cudaEvent_t prev_gen = nullptr;

    auto finish = [&](Slot *S) {
        CK(cudaEventSynchronize(S->done));
        u32 *bc = S->bcnt_h, *misc = S->misc_h;
        u64 total = 0;
        for (u32 b = 0; b < B; b++) total += bc[b];
        const u32 nsp = misc[M_SPILL], nout = misc[M_OUT], novf = misc[M_OVF];
        if (nsp > spillcap || nout > outcap) {
            fprintf(stderr, "window %llu: spill %u / out %u overflow - rerun with larger -v or cap\n",
                    (unsigned long long)S->w, nsp, nout);
            exit(1);
        }
        u64 cnt[MAXM + 1] = {0};
        u128 minv[MAXM + 1] = {0};
        u128 *recs = 0; u32 *recm_ = 0; size_t nrec = 0, caprec = 0;
        auto addval = [&](u128 sv, u32 mv) {
            u32 mm = mv > MAXM ? MAXM : mv;
            cnt[mm]++;
            if (!minv[mm] || sv < minv[mm]) minv[mm] = sv;
            if ((int)mv >= recm) {
                if (nrec == caprec) {
                    caprec = caprec ? 2 * caprec : 256;
                    recs = (u128 *)realloc(recs, caprec * sizeof(u128)); recm_ = (u32 *)realloc(recm_, caprec * 4);
                }
                recs[nrec] = sv; recm_[nrec] = mv; nrec++;
            }
        };
        if (nout) CK(cudaMemcpy(S->out_h, S->out_d, 12ull * nout, cudaMemcpyDeviceToHost));
        u32 *o = S->out_h;
        for (u32 r = 0; r < nout; r++) addval(S->L + ((u128)o[3 * r] << vbits) + (o[3 * r + 1] & vmask), o[3 * r + 2]);
        if (novf) {
            // recount flagged buckets on the CPU (main region + spilled elements)
            CK(cudaMemcpy(S->ovf_h, S->ovf_d, 4ull * novf, cudaMemcpyDeviceToHost));
            if (nsp) CK(cudaMemcpy(S->spill_h, S->spill_d, 8ull * nsp, cudaMemcpyDeviceToHost));
            qsort(S->spill_h, nsp, 8, cmpu64);                 // spilled offsets, grouped by bucket
            for (u32 r = 0; r < novf; r++) {
                const u32 b = S->ovf_h[r];
                const u32 n = bc[b] < S->cap ? bc[b] : S->cap;
                size_t a0 = 0, a1 = nsp;                      // first spilled offset >= b << vbits
                while (a0 < a1) { size_t mid = (a0 + a1) / 2; if ((S->spill_h[mid] >> vbits) < b) a0 = mid + 1; else a1 = mid; }
                size_t m = n, capv = n + 1024;
                u32 *v = (u32 *)malloc(capv * 4);
                if (n) CK(cudaMemcpy(v, S->bdata_d + (u64)b * S->cap, 4ull * n, cudaMemcpyDeviceToHost));
                for (size_t q = a0; q < nsp && (S->spill_h[q] >> vbits) == b; q++) {
                    if (m == capv) { capv *= 2; v = (u32 *)realloc(v, capv * 4); }
                    v[m++] = (u32)S->spill_h[q];
                }
                if (m != bc[b]) { fprintf(stderr, "bucket %u recount mismatch %zu vs %u\n", b, m, bc[b]); exit(1); }
                qsort(v, m, 4, cmpu32);
                for (size_t a = 0; a < m;) {
                    size_t e = a + 1;
                    while (e < m && v[e] == v[a]) e++;
                    if (e - a >= 2) addval(S->L + ((u128)b << vbits) + (v[a] & vmask), (u32)(e - a));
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
        fprintf(fwin, "W %llu %s %s %llu", (unsigned long long)S->w, s128(S->lo, sb1), s128(S->hi, sb2),
                (unsigned long long)total);
        for (int mm = 2; mm <= maxm; mm++) fprintf(fwin, " %llu", (unsigned long long)cnt[mm]);
        fprintf(fwin, " |");
        for (int mm = 2; mm <= maxm; mm++) fprintf(fwin, " %s", s128(minv[mm], sb3));
        fprintf(fwin, "\n");
        for (size_t r = 0; r < nrec; r++) fprintf(frec, "%s %u\n", s128(recs[r], sb1), recm_[r]);
        fflush(fwin); fflush(frec);
        free(recs); free(recm_);
        g_trip += total; g_done++;
        n_ovf_tot += novf; n_spill_tot += nsp;
        if (S->hi > S->lo) est_dens = (double)total / (double)(S->hi - S->lo);
        S->busy = 0;
    };

    for (u64 w = wstart; w <= wlast; w++) {
        Slot *S = &slots[(w - wstart) % NSLOT];
        if (S->busy) finish(S);
        const u128 L = (u128)w << wbits, lo = L < Nlo ? Nlo : L, hi = L + W > Nhi ? Nhi : L + W;
        // per-k active pair ranges for this window -> units
        Unit *U = S->units_h;
        u32 nu = 0;
        while (kact < K1 && 3 * C[kact] < lo) kact++;
        for (int k = kact; k < K1; k++) {
            const u128 ck = C[k];
            if (ck + 16 >= hi) break;
            const int x = k - K0;
            int a = jl[x], e = je[x], jnew = e;
            while (a < k + 1 && 2 * C[a] + ck < lo) a++;
            if (!first) {
                jnew = e;
                while (e < k + 1 && C[e] + ck + 8 < hi) e++;
            }
            if (e < a) e = a;
            jl[x] = a; je[x] = e;
            if ((u32)(e - a) > capk[x]) { fprintf(stderr, "ring too small at k=%d (window %llu)\n", k, (unsigned long long)w); exit(1); }
            for (int jb = a; jb < e; jb += UNIT) {
                const int jend = jb + UNIT < e ? jb + UNIT : e;
                if (nu >= maxunits) { fprintf(stderr, "too many units\n"); exit(1); }
                U[nu].k = (u32)k; U[nu].jb = (u32)jb; U[nu].je = (u32)jend;
                U[nu].jnew = (u32)(jnew > jb ? jnew : jb);
                nu++;
            }
        }
        first = 0;
        u32 cap = (u32)(est_dens * (double)(1ull << vbits) * 1.25) + 128;
        if (cap > capmax) cap = capmax;
        WinParams P;
        memset(&P, 0, sizeof P);
        P.L = L; P.lo = lo; P.hi = hi; P.widx = w; P.vbits = vbits; P.cap = cap; P.K0 = (u32)K0;
        P.nunits = nu; P.spillcap = spillcap; P.outcap = outcap; P.nbuckets = B; P.wbits = wbits;
        S->w = w; S->L = L; S->lo = lo; S->hi = hi; S->cap = cap; S->nunits = nu;

        CK(cudaMemsetAsync(S->bcnt_d, 0, 4ull * B, S->st));
        CK(cudaMemsetAsync(S->misc_d, 0, 64, S->st));
        if (nu) {
            CK(cudaMemcpyAsync(S->units_d, S->units_h, sizeof(Unit) * nu, cudaMemcpyHostToDevice, S->st));
            if (prev_gen) CK(cudaStreamWaitEvent(S->st, prev_gen, 0));   // pair state: gen kernels in order
            if (UNIT == 256) gen<256><<<nu, GEN_TG, 0, S->st>>>(C_d, state_d, soff_d, cmask_d, S->units_d, S->bcnt_d, S->bdata_d, P, S->misc_d, S->spill_d);
            else if (UNIT == 1024) gen<1024><<<nu, GEN_TG, 0, S->st>>>(C_d, state_d, soff_d, cmask_d, S->units_d, S->bcnt_d, S->bdata_d, P, S->misc_d, S->spill_d);
            else gen<2048><<<nu, GEN_TG, 0, S->st>>>(C_d, state_d, soff_d, cmask_d, S->units_d, S->bcnt_d, S->bdata_d, P, S->misc_d, S->spill_d);
            CK(cudaGetLastError());
            CK(cudaEventRecord(S->gendone, S->st));
            prev_gen = S->gendone;
            detect<<<B, DET_TG, 0, S->st>>>(S->bcnt_d, S->bdata_d, P, S->misc_d, S->out_d, S->ovf_d);
            CK(cudaGetLastError());
        }
        CK(cudaMemcpyAsync(S->bcnt_h, S->bcnt_d, 4ull * B, cudaMemcpyDeviceToHost, S->st));
        CK(cudaMemcpyAsync(S->misc_h, S->misc_d, 64, cudaMemcpyDeviceToHost, S->st));
        CK(cudaEventRecord(S->done, S->st));
        S->busy = 1;
        const double tn = now();
        if (tn - t_last > 10) {
            t_last = tn;
            const double el = tn - t_start;
            fprintf(stderr, "  %llu/%llu windows  %.4e triples  %.0fs  %.2f Gtrip/s  (ovf %llu, spill %llu)\n",
                    (unsigned long long)(g_done + (wstart - wfirst)), (unsigned long long)nw, (double)g_trip, el,
                    g_trip / el / 1e9, (unsigned long long)n_ovf_tot, (unsigned long long)n_spill_tot);
        }
    }
    for (int s = 0; s < NSLOT; s++) {
        Slot *S = &slots[(wlast + 1 - wstart + s) % NSLOT];
        if (S->busy) finish(S);
    }
    for (int s = 0; s < NSLOT; s++) if (slots[s].busy) finish(&slots[s]);
    const double el = now() - t_start;
    fprintf(stderr, "done: %llu triples in %.2fs (%.2f Gtrip/s); overflow buckets %llu, spilled %llu\n",
            (unsigned long long)g_trip, el, g_trip / el / 1e9, (unsigned long long)n_ovf_tot,
            (unsigned long long)n_spill_tot);
    fclose(fwin);
    fclose(frec);
    return 0;
}
