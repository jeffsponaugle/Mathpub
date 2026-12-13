// ppcu.cu - CUDA version of pp2.c: sums of S distinct E-th powers of primes, exact multiplicity statistics
// over [Nlo, Nhi).  Same method, same output files (.sum/.list) and the same results as pp2/pp3.
//
// For every m it reports how many n in the range have exactly m representations and the smallest such n,
// and lists every n with at least LISTM (>= 2) representations.  A representation is a set of S distinct
// primes {p_1 < ... < p_S} with n = p_1^E + ... + p_S^E.  (A374270 / A374271 / A374272 / A349764: E = S
// and m = 2 / 3 / 4 / S;  A374229: S = 3, m = E.)
//
// Method (as pp2): every set = its NA smallest primes (A) + the other NB = S - NA (B).  All A-sets are
// sorted by power sum; for a fixed B-set the valid A-sets (max A < min B) taken in that order give
// increasing totals, so every B-set is a run with one cursor into the A list.  The range is swept in
// windows [L, H) of adaptive width (~2^WLOG totals each): every active B-set emits its totals below H.
// Differences from pp2:
//  * As in pp3: A-sets that cannot reach a total below Nhi even with the smallest B-completion (the NB
//    primes right after max A) are dropped, and a B-set's scan stops at its largest valid A sum.
//  * Only the A list and the active B-sets (cursor, B sum, min B index) are on the GPU; the sorted B list
//    stays in host memory and B-sets are uploaded when the sweep reaches them.  With NA = S/2 (5 for
//    S = 11) the A list is small (~1e8 entries at 3e31), so any range fits any GPU; the host holds the B list.
//  * One sweep over the whole range, each window processed by the whole GPU.  k_emit (one thread per active
//    B-set, at most KSHORT steps) and, for the longer runs, k_long_prep + k_emit_seg (each run cut into
//    segments of SEG A-sets, one warp per segment) scatter 64-bit keys (offset mod 2^KB, times an odd
//    constant) into 2^BB buckets by their top bits; k_dedup inserts each bucket into a hash table in shared
//    memory, counts the keys that occur once (totals with exactly one representation) and reports repeated
//    keys.  The totals behind repeated keys (in a wide window also different totals with the same key)
//    are recounted exactly by emitting the window again from the active list at its start, as pp2 does.
//  * Checkpoints (-o prefix): prefix.ckpt every CK seconds; a run with the same arguments resumes from it.
//
// usage: ppcu S E Nlo Nhi [-o prefix] [-l listm] [-a NA] [-w log2 target totals per window] [-d device]
//             [-b log2 buckets] [-c bucket capacity] [-k key bits 16..64, fewer only to test the recount]
//             [-t host threads] [-C checkpoint seconds]
// build: nvcc -O3 -arch=native -std=c++17 -Xcompiler -pthread -o ppcu ppcu.cu
#include <algorithm>
#include <cub/cub.cuh>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sys/time.h>
#include <thread>
#include <unistd.h>
#include <vector>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint16_t u16;

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1); } } while (0)

enum { MAXM = 64 };
static int S, E, NA = -1, NB, LISTM = 3, WLOG = 28, KB = 64, DEV = 0, NT = 0, BB = -1, CAP = 1536;
static double CKS = 900;
static u128 Nlo, Nhi;
static std::vector<u128> P, PS;
static int np;

static double now(void) { struct timeval t; gettimeofday(&t, 0); return t.tv_sec + 1e-6 * t.tv_usec; }
static u128 parse(const char *s) {                    // integer, or exact decimal like 5.6e16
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
static void put(FILE *f, u128 x) {
    char b[48]; int n = 0;
    do { b[n++] = (char)('0' + (int)(x % 10)); x /= 10; } while (x);
    while (n) fputc(b[--n], f);
}
static int bitsof(u128 x) { int b = 0; while (x) { b++; x >>= 1; } return b; }

// ---- set enumeration (host) -----------------------------------------------------------------------
// keys (sum << 16) | index: sorting them sorts by (sum, index) as pp2 does
static std::vector<u128> akeys, bkeys;
// A: NA primes; the smallest total they can be part of is sum + (the NB primes after the largest one)
static void recA(int left, int start, u128 sum, int last) {
    if (!left) { akeys.push_back((sum << 16) | (u128)last); return; }
    for (int i = start; i + left + NB <= np; i++) {
        if (sum + (PS[i + left + NB] - PS[i]) >= Nhi) break;
        recA(left - 1, i + 1, sum + P[i], i);
    }
}
// B: NB primes with min index >= NA; total with the smallest A (the first NA primes) below Nhi
static void recB(int left, int start, u128 sum, int first) {
    if (!left) { bkeys.push_back(((sum - PS[NA]) << 16) | (u128)first); return; }
    for (int i = start; i + left <= np; i++) {
        if (sum + (PS[i + left] - PS[i]) >= Nhi) break;
        recB(left - 1, i + 1, sum + P[i], first < 0 ? i : first);
    }
}
static void psort(std::vector<u128> &v, int nt) {     // parallel: sort nt pieces, then merge in rounds
    size_t n = v.size();
    if (n < ((size_t)1 << 20) || nt <= 1) { std::sort(v.begin(), v.end()); return; }
    std::vector<size_t> b(nt + 1);
    for (int t = 0; t <= nt; t++) b[t] = n / nt * t + (t == nt ? n % nt : 0);
    {
        std::vector<std::thread> th;
        for (int t = 0; t < nt; t++) th.emplace_back([&, t] { std::sort(v.begin() + b[t], v.begin() + b[t + 1]); });
        for (auto &x : th) x.join();
    }
    std::vector<u128> tmp(n);
    u128 *src = v.data(), *dst = tmp.data();
    for (int w = 1; w < nt; w *= 2) {
        std::vector<std::thread> th;
        for (int t = 0; t < nt; t += 2 * w) {
            size_t lo = b[t], mid = b[std::min(t + w, nt)], hi = b[std::min(t + 2 * w, nt)];
            th.emplace_back([=] { std::merge(src + lo, src + mid, src + mid, src + hi, dst + lo); });
        }
        for (auto &x : th) x.join();
        std::swap(src, dst);
    }
    if (src != v.data()) memcpy(v.data(), src, n * sizeof(u128));
}

// ---- device -----------------------------------------------------------------------------------------
struct Dev {
    const u128 *As; const u16 *Ax; u64 nA; const u128 *PS; int NA;
};
struct Win {
    u128 L, H; u64 kmask; int shift; u32 cap;
};
struct Act {                                    // an active-B-set list (structure of arrays)
    u64 *pos; u128 *sb; u16 *xb;
};

// keys are offsets mod 2^KB times an odd constant: equal offsets <-> equal keys, and totals that cluster
// in value (one B-set with many small A sums) are spread evenly over the buckets (top bits)
#define HMUL 0x9E3779B97F4A7C15ull
#define FULL 0xffffffffu
#define KSHORT 64
#define SEG 2048
__device__ __forceinline__ u64 lbA_dev(const u128 *As, u64 nA, u128 v) {
    u64 a = 0, b = nA;
    while (a < b) { u64 m = (a + b) >> 1; if (As[m] < v) a = m + 1; else b = m; }
    return a;
}
// warp-aggregated append to an active list
__device__ __forceinline__ void append(bool keep, u64 p, u128 sb, u16 xb, Act o, u32 *na) {
    unsigned m = __ballot_sync(FULL, keep);
    if (!m) return;
    int lane = threadIdx.x & 31, leader = __ffs(m) - 1;
    u32 base = 0;
    if (lane == leader) base = atomicAdd(na, (u32)__popc(m));
    base = __shfl_sync(FULL, base, leader);
    if (keep) { u32 w = base + __popc(m & ((1u << lane) - 1)); o.pos[w] = p; o.sb[w] = sb; o.xb[w] = xb; }
}
__device__ __forceinline__ u128 shfl_down128(u128 v, int off) {
    u64 lo = __shfl_down_sync(FULL, (u64)v, off), hi = __shfl_down_sync(FULL, (u64)(v >> 64), off);
    return ((u128)hi << 64) | lo;
}
// block minimum of v (block of 256) -> out[blockIdx.x]
__device__ __forceinline__ void blockmin(u128 v, u128 *out) {
    __shared__ u128 sm[8];
    for (int off = 16; off; off >>= 1) { u128 o = shfl_down128(v, off); if (o < v) v = o; }
    if ((threadIdx.x & 31) == 0) sm[threadIdx.x >> 5] = v;
    __syncthreads();
    if (threadIdx.x == 0) {
        for (int w = 1; w < (int)(blockDim.x >> 5); w++) if (sm[w] < v) v = sm[w];
        out[blockIdx.x] = v;
    }
}
__device__ __forceinline__ void addcount(u64 c, unsigned long long *tot) {
    for (int off = 16; off; off >>= 1) c += __shfl_down_sync(FULL, c, off);
    if ((threadIdx.x & 31) == 0 && c) atomicAdd(tot, (unsigned long long)c);
}
struct Run {                                    // per-B-set constants of a window
    u128 lim, base, mv; int xb;
};
__device__ __forceinline__ Run runof(const Dev &d, const Win &w, u128 sb, int xb) {
    Run r;
    r.xb = xb;
    // A sums above mv (the NA primes below min B) are never valid: stop there (pp2 scans on to H - sb).
    // sb >= H only for B-sets activated by a wider attempt at this window (redo): nothing to emit
    r.mv = d.PS[xb] - d.PS[xb - d.NA];
    r.lim = w.H > sb ? w.H - sb : 0;
    if (r.lim > r.mv) r.lim = r.mv + 1;
    r.base = sb - w.L;                              // wraps if sb < L; base + As is the offset
    return r;
}
__device__ __forceinline__ void put_key(const Win &w, u128 off, u32 *bcnt, u64 *bdata, u32 *flags) {
    const u64 key = ((u64)off & w.kmask) * HMUL;    // hashed key
    const u32 bk = (u32)(key >> w.shift);
    const u32 s = atomicAdd(&bcnt[bk], 1u);
    if (s < w.cap) bdata[(u64)bk * w.cap + s] = key;
    else atomicOr(flags, 1u);
}

// activate uploaded B-sets: cursor at the first A-set with total >= L (the host dropped those whose whole
// run lies below L)
__global__ void k_activate(Dev d, const u128 *ssb, const u16 *sxb, u32 n, u128 L, Act o, u32 *na) {
    u32 i = blockIdx.x * blockDim.x + threadIdx.x;
    bool keep = false; u64 p = 0; u128 sb = 0; u16 xb = 0;
    if (i < n) {
        sb = ssb[i]; xb = sxb[i];
        const u128 mv = d.PS[xb] - d.PS[xb - d.NA];
        p = L > sb ? lbA_dev(d.As, d.nA, L - sb) : 0;
        keep = p < d.nA && d.As[p] <= mv;
    }
    append(keep, p, sb, xb, o, na);
}

// emit the totals in [L, H) of every active B-set as keys into the buckets; survivors -> the out list.
// One thread per active B-set for at most KSHORT steps; runs that go on are passed to the long list.
__global__ void k_emit(Dev d, Win w, Act a, u32 na, u32 *bcnt, u64 *bdata, Act o, u32 *na_o, Act lg, u32 *nl,
                       unsigned long long *nemit, u32 *flags) {
    u32 q = blockIdx.x * blockDim.x + threadIdx.x;
    bool keep = false, lng = false; u64 p = 0; u128 sb = 0; u16 xb = 0; u32 c = 0, it = 0;
    if (q < na) {
        p = a.pos[q]; sb = a.sb[q]; xb = a.xb[q];
        const Run r = runof(d, w, sb, xb);
        for (; p < d.nA; p++, it++) {
            if (it == KSHORT) { lng = true; break; }
            const u128 v = d.As[p];
            if (v >= r.lim) break;
            if (d.Ax[p] < xb) { put_key(w, r.base + v, bcnt, bdata, flags); c++; }
        }
        keep = !lng && p < d.nA && d.As[p] <= r.mv;
    }
    append(keep, p, sb, xb, o, na_o);
    append(lng, p, sb, xb, lg, nl);
    addcount(c, nemit);
    addcount(it, nemit + 2);
}
// The long runs, load-balanced: k_long_prep finds each run's end (galloping search; the A list is sorted),
// counts its segments of SEG A-sets and books the survivor; after a scan of the counts, k_emit_seg gives
// every segment one warp.
__global__ void k_long_prep(Dev d, Win w, Act lg, u32 nl, u64 *lend, u32 *lseg, Act o, u32 *na_o) {
    u32 i = blockIdx.x * blockDim.x + threadIdx.x;
    bool keep = false; u64 pe = 0; u128 sb = 0; u16 xb = 0;
    if (i < nl) {
        const u64 p = lg.pos[i];
        sb = lg.sb[i]; xb = lg.xb[i];
        const Run r = runof(d, w, sb, xb);
        u64 lo = p, step = 1, hi;                   // first index >= p with As >= lim
        for (;;) {
            u64 q = lo + step;
            if (q >= d.nA) { hi = d.nA; break; }
            if (d.As[q] >= r.lim) { hi = q; break; }
            lo = q; step <<= 1;
        }
        if (d.As[lo] >= r.lim) hi = lo;             // (only possible at lo == p)
        while (lo < hi) { u64 m = (lo + hi) >> 1; if (d.As[m] < r.lim) lo = m + 1; else hi = m; }
        pe = lo;
        lend[i] = pe;
        lseg[i] = (u32)((pe - p + SEG - 1) / SEG);
        keep = pe < d.nA && d.As[pe] <= r.mv;
    }
    append(keep, pe, sb, xb, o, na_o);
}
__global__ void k_emit_seg(Dev d, Win w, Act lg, const u64 *lend, const u32 *lsegoff, u32 nl, u32 nseg,
                           u32 *bcnt, u64 *bdata, unsigned long long *nemit, u32 *flags) {
    const u32 sg = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const int lane = threadIdx.x & 31;
    if (sg >= nseg) return;                         // whole warps
    u32 a = 0, z = nl;                              // the run: last i with lsegoff[i] <= sg
    while (z - a > 1) { u32 m = (a + z) >> 1; if (lsegoff[m] <= sg) a = m; else z = m; }
    const int xb = lg.xb[a];
    const Run r = runof(d, w, lg.sb[a], xb);
    const u64 p0 = lg.pos[a] + (u64)(sg - lsegoff[a]) * SEG;
    u64 p1 = p0 + SEG;
    if (p1 > lend[a]) p1 = lend[a];
    u64 c = 0;
    for (u64 pi = p0 + lane; pi < p1; pi += 32)
        if (d.Ax[pi] < xb) { put_key(w, r.base + d.As[pi], bcnt, bdata, flags); c++; }
    addcount(c, nemit);
}

// one block per bucket: count the keys that occur once, report the repeated ones
__global__ void k_dedup(const u32 *bcnt, const u64 *bdata, u32 cap, int shift, int tb,
                        unsigned long long *nuniq, u64 *rep, u32 *nrep, u32 repcap, u32 *flags) {
    extern __shared__ unsigned long long tab[];
    const u32 bk = blockIdx.x, ts = 1u << tb;
    u32 n = bcnt[bk];
    if (n > cap) n = cap;
    const unsigned long long VALID = 1ull << 63, MULTI = 1ull << 62;
    const u64 lowmask = (1ull << shift) - 1;            // shift <= 56
    for (u32 i = threadIdx.x; i < ts; i += blockDim.x) tab[i] = 0;
    __syncthreads();
    const u64 *src = bdata + (u64)bk * cap;
    for (u32 i = threadIdx.x; i < n; i += blockDim.x) {
        const unsigned long long v = (src[i] & lowmask) | VALID;
        u32 h = (u32)((v * 0xD6E8FEB86659FD93ull) >> (64 - tb));
        for (;;) {
            unsigned long long old = atomicCAS(&tab[h], 0ull, v);
            if (old == 0) break;
            if ((old & ~MULTI) == v) { if (!(old & MULTI)) atomicOr(&tab[h], MULTI); break; }
            h = (h + 1) & (ts - 1);
        }
    }
    __syncthreads();
    u64 u = 0;
    for (u32 i = threadIdx.x; i < ts; i += blockDim.x) {
        const unsigned long long t = tab[i];
        if (!(t & VALID)) continue;
        if (t & MULTI) {
            u32 x = atomicAdd(nrep, 1u);
            if (x < repcap) rep[x] = ((u64)bk << shift) | (t & lowmask);
            else atomicOr(flags, 2u);
        } else u++;
    }
    addcount(u, nuniq);
}

__device__ __forceinline__ bool inkeys(const u64 *rk, u32 n, u64 k) {
    u32 a = 0, b = n;
    while (a < b) { u32 m = (a + b) >> 1; if (rk[m] < k) a = m + 1; else b = m; }
    return a < n && rk[a] == k;
}
// emit the window again (from the active list at its start), one warp per B-set: totals whose key is
// repeated -> cand; with wantmin also the smallest total whose key is not repeated (per block -> bmin)
__global__ void k_recount(Dev d, Win w, Act a, u32 na, const u64 *rk, u32 nrk, u128 *cand, u32 *ncand,
                          u32 candcap, int wantmin, u128 *bmin, u32 *flags) {
    const u32 wq = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const int lane = threadIdx.x & 31;
    u128 mn = ~(u128)0;
    if (wq < na) {                                  // warp-uniform
        u64 p = a.pos[wq];
        const u128 sb = a.sb[wq]; const int xb = a.xb[wq];
        const Run r = runof(d, w, sb, xb);
        for (;;) {
            const u64 pi = p + lane;
            const u128 v = pi < d.nA ? d.As[pi] : r.lim;
            const bool in = v < r.lim;
            const unsigned m = __ballot_sync(FULL, in);
            if (in && d.Ax[pi] < xb) {
                const u64 key = ((u64)(r.base + v) & w.kmask) * HMUL;
                if (nrk && inkeys(rk, nrk, key)) {
                    u32 x = atomicAdd(ncand, 1u);
                    if (x < candcap) cand[x] = sb + v;
                    else atomicOr(flags, 4u);
                } else if (sb + v < mn) mn = sb + v;
            }
            if (m != FULL) break;
            p += 32;
        }
    }
    if (wantmin) blockmin(mn, bmin);
}
// smallest pending total of the active B-sets (after an empty window)
__global__ void k_minnext(Dev d, Act a, u32 na, u128 *bmin) {
    u32 q = blockIdx.x * blockDim.x + threadIdx.x;
    u128 mn = ~(u128)0;
    if (q < na) mn = a.sb[q] + d.As[a.pos[q]];
    blockmin(mn, bmin);
}

// ---- device buffers that grow with the number of active B-sets ---------------------------------------
struct Bufs {
    u32 cap = 0;
    Act act[2] = {}, lg = {};
    u64 *lend = NULL; u32 *lseg = NULL, *lsegoff = NULL; u128 *bmin = NULL;
    void *scan = NULL; size_t scanb = 0;
};
static void act_alloc(Act &a, u32 n) {
    CK(cudaMalloc(&a.pos, 8ull * n)); CK(cudaMalloc(&a.sb, 16ull * n)); CK(cudaMalloc(&a.xb, 2ull * n));
}
static void act_free(Act &a) { cudaFree(a.pos); cudaFree(a.sb); cudaFree(a.xb); a = Act{}; }
// make room for n active B-sets; the list act[cur] (na entries) is kept
static void ensure(Bufs &B, u32 n, int cur, u32 na) {
    if (n <= B.cap) return;
    u32 nc = B.cap ? B.cap : (1u << 20);
    while (nc < n) nc = nc >= (1u << 31) ? 0xffffffffu : nc * 2;
    Act keep;
    act_alloc(keep, nc);
    if (na) {
        CK(cudaMemcpy(keep.pos, B.act[cur].pos, 8ull * na, cudaMemcpyDeviceToDevice));
        CK(cudaMemcpy(keep.sb, B.act[cur].sb, 16ull * na, cudaMemcpyDeviceToDevice));
        CK(cudaMemcpy(keep.xb, B.act[cur].xb, 2ull * na, cudaMemcpyDeviceToDevice));
    }
    act_free(B.act[0]); act_free(B.act[1]); act_free(B.lg);
    cudaFree(B.lend); cudaFree(B.lseg); cudaFree(B.lsegoff); cudaFree(B.bmin); cudaFree(B.scan);
    B.act[cur] = keep;
    act_alloc(B.act[cur ^ 1], nc); act_alloc(B.lg, nc);
    CK(cudaMalloc(&B.lend, 8ull * nc)); CK(cudaMalloc(&B.lseg, 4ull * nc)); CK(cudaMalloc(&B.lsegoff, 4ull * nc));
    CK(cudaMalloc(&B.bmin, 16ull * (nc / 8 + 2)));
    B.scan = NULL; B.scanb = 0;
    CK(cub::DeviceScan::ExclusiveSum(B.scan, B.scanb, B.lseg, B.lsegoff, (int)std::min<u64>(nc, 1u << 30)));
    CK(cudaMalloc(&B.scan, B.scanb));
    B.cap = nc;
}

// ---- checkpoint -------------------------------------------------------------------------------------
struct State {
    u128 L, Wd; u64 nbn, elems, windows, rescan, ncandk, nfalse, redo; u32 na; int skip, have1;
    u64 cnt[MAXM + 1]; u128 minv[MAXM + 1];
    std::vector<u128> lv; std::vector<unsigned char> lm;
};
static const char CKMAGIC[8] = {'P', 'P', 'C', 'U', 'C', 'K', '0', '2'};
static void wr(FILE *f, const void *p, size_t n) { if (n && fwrite(p, 1, n, f) != n) { fprintf(stderr, "checkpoint write failed\n"); exit(1); } }
static bool rd(FILE *f, void *p, size_t n) { return !n || fread(p, 1, n, f) == n; }
static void save_ckpt(const char *prefix, const State &st, u64 nA, u64 nB, const Act &a) {
    char fn[1024], tn[1100];
    snprintf(fn, sizeof fn, "%s.ckpt", prefix); snprintf(tn, sizeof tn, "%s.tmp", fn);
    FILE *f = fopen(tn, "wb");
    if (!f) { fprintf(stderr, "cannot write %s\n", tn); return; }
    int hdr[8] = {S, E, NA, KB, 0, 0, 0, 0};
    wr(f, CKMAGIC, 8); wr(f, hdr, sizeof hdr); wr(f, &Nlo, 16); wr(f, &Nhi, 16); wr(f, &nA, 8); wr(f, &nB, 8);
    wr(f, &st.L, 16); wr(f, &st.Wd, 16);
    u64 v8[7] = {st.nbn, st.elems, st.windows, st.rescan, st.ncandk, st.nfalse, st.redo};
    wr(f, v8, sizeof v8);
    int v4[3] = {(int)st.na, st.skip, st.have1};
    wr(f, v4, sizeof v4);
    wr(f, st.cnt, sizeof st.cnt); wr(f, st.minv, sizeof st.minv);
    u64 nl = st.lv.size();
    wr(f, &nl, 8); wr(f, st.lv.data(), nl * 16); wr(f, st.lm.data(), nl);
    std::vector<u64> hp(st.na); std::vector<u128> hs(st.na); std::vector<u16> hx(st.na);
    if (st.na) {
        CK(cudaMemcpy(hp.data(), a.pos, 8ull * st.na, cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(hs.data(), a.sb, 16ull * st.na, cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(hx.data(), a.xb, 2ull * st.na, cudaMemcpyDeviceToHost));
    }
    wr(f, hp.data(), 8ull * st.na); wr(f, hs.data(), 16ull * st.na); wr(f, hx.data(), 2ull * st.na);
    if (fclose(f)) { fprintf(stderr, "checkpoint close failed\n"); return; }
    rename(tn, fn);
}
static bool load_ckpt(const char *prefix, State &st, u64 nA, u64 nB, Bufs &B) {
    char fn[1024];
    snprintf(fn, sizeof fn, "%s.ckpt", prefix);
    FILE *f = fopen(fn, "rb");
    if (!f) return false;
    char mg[8]; int hdr[8]; u128 lo, hi; u64 a, b;
    bool ok = rd(f, mg, 8) && !memcmp(mg, CKMAGIC, 8) && rd(f, hdr, sizeof hdr) && rd(f, &lo, 16) && rd(f, &hi, 16)
              && rd(f, &a, 8) && rd(f, &b, 8);
    if (!ok || hdr[0] != S || hdr[1] != E || hdr[2] != NA || hdr[3] != KB || lo != Nlo || hi != Nhi || a != nA || b != nB) {
        fprintf(stderr, "%s does not match this run; remove it to start over\n", fn); exit(1);
    }
    u64 v8[7]; int v4[3]; u64 nl = 0;
    ok = rd(f, &st.L, 16) && rd(f, &st.Wd, 16) && rd(f, v8, sizeof v8) && rd(f, v4, sizeof v4)
         && rd(f, st.cnt, sizeof st.cnt) && rd(f, st.minv, sizeof st.minv) && rd(f, &nl, 8);
    if (ok) {
        st.nbn = v8[0]; st.elems = v8[1]; st.windows = v8[2]; st.rescan = v8[3]; st.ncandk = v8[4]; st.nfalse = v8[5]; st.redo = v8[6];
        st.na = (u32)v4[0]; st.skip = v4[1]; st.have1 = v4[2];
        st.lv.resize(nl); st.lm.resize(nl);
        ok = rd(f, st.lv.data(), nl * 16) && rd(f, st.lm.data(), nl);
    }
    std::vector<u64> hp; std::vector<u128> hs; std::vector<u16> hx;
    if (ok) {
        hp.resize(st.na); hs.resize(st.na); hx.resize(st.na);
        ok = rd(f, hp.data(), 8ull * st.na) && rd(f, hs.data(), 16ull * st.na) && rd(f, hx.data(), 2ull * st.na);
    }
    fclose(f);
    if (!ok) { fprintf(stderr, "%s is truncated; remove it to start over\n", fn); exit(1); }
    ensure(B, st.na, 0, 0);
    if (st.na) {
        CK(cudaMemcpy(B.act[0].pos, hp.data(), 8ull * st.na, cudaMemcpyHostToDevice));
        CK(cudaMemcpy(B.act[0].sb, hs.data(), 16ull * st.na, cudaMemcpyHostToDevice));
        CK(cudaMemcpy(B.act[0].xb, hx.data(), 2ull * st.na, cudaMemcpyHostToDevice));
    }
    return true;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: ppcu S E Nlo Nhi [-o prefix] [-l listm] [-a NA] [-w log2 window totals] [-d device] "
                        "[-b log2 buckets] [-c bucket cap] [-k key bits] [-t host threads] [-C checkpoint secs]\n");
        return 1;
    }
    S = atoi(argv[1]); E = atoi(argv[2]); Nlo = parse(argv[3]); Nhi = parse(argv[4]);
    const char *prefix = NULL;
    for (int a = 5; a < argc; a++) {
        if (a + 1 >= argc) { fprintf(stderr, "missing value for %s\n", argv[a]); return 1; }
        if (!strcmp(argv[a], "-o")) prefix = argv[++a];
        else if (!strcmp(argv[a], "-l")) LISTM = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-a")) NA = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-w")) WLOG = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-d")) DEV = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-b")) BB = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-c")) CAP = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-k")) KB = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-t")) NT = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-C")) CKS = atof(argv[++a]);
        else { fprintf(stderr, "unknown option %s\n", argv[a]); return 1; }
    }
    if (LISTM < 2) LISTM = 2;
    if (WLOG < 10 || WLOG > 34) WLOG = 28;
    if (BB < 0) BB = WLOG - 10 < 8 ? 8 : WLOG - 10;
    if (BB < 8 || BB > 24) BB = 18;
    if (KB < BB + 2 || KB > 64) KB = 64;
    if (CAP < 64) CAP = 64;
    if (NT <= 0) NT = (int)std::thread::hardware_concurrency();
    if (NT < 1) NT = 1;
    if (S < 2 || S > 30 || E < 1 || E > 60 || Nhi <= Nlo || bitsof(Nhi) > 111) { fprintf(stderr, "bad arguments\n"); return 1; }
    if (NA < 1 || NA >= S) NA = S / 2;
    NB = S - NA;
    const double t0 = now();
    // primes with p^E < Nhi
    {
        u64 pm = 2;
        for (;;) {
            u128 v = 1; int big = 0;
            for (int i = 0; i < E; i++) { v *= pm; if (v >= Nhi) { big = 1; break; } }
            if (big) break;
            pm++;
        }
        std::vector<char> comp(pm + 1, 0);
        for (u64 i = 2; i < pm; i++) {
            if (comp[i]) continue;
            u128 v = 1; for (int k = 0; k < E; k++) v *= i;
            P.push_back(v);
            for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
        }
        np = (int)P.size();
        PS.assign(np + 1, 0);
        for (int i = 0; i < np; i++) PS[i + 1] = PS[i] + P[i];
    }
    if (np < S) { fprintf(stderr, "no sets below Nhi\n"); return 1; }
    if (np >= 65535) { fprintf(stderr, "too many primes for 16-bit indices\n"); return 1; }
    // A and B lists, sorted by (sum, index)
    recA(NA, 0, 0, -1);
    psort(akeys, NT);
    const u64 nA = akeys.size();
    std::vector<u16> Ax(nA);
    for (u64 i = 0; i < nA; i++) { Ax[i] = (u16)(akeys[i] & 0xffff); akeys[i] >>= 16; }   // akeys becomes As
    recB(NB, NA, PS[NA], -1);
    psort(bkeys, NT);
    const u64 nB = bkeys.size();
    if (!nA || !nB) { fprintf(stderr, "no sets below Nhi\n"); return 1; }
    std::vector<u16> Bx(nB);
    for (u64 i = 0; i < nB; i++) { Bx[i] = (u16)(bkeys[i] & 0xffff); bkeys[i] >>= 16; }   // bkeys becomes Bs
    const std::vector<u128> &Bs = bkeys;
    const u128 minA = akeys[0];

    // device memory
    CK(cudaSetDevice(DEV));
    cudaDeviceProp prop;
    CK(cudaGetDeviceProperties(&prop, DEV));
    const u32 NBK = 1u << BB;
    int tb = 1; while ((1u << tb) < (u32)(CAP * 5 / 2)) tb++;   // hash table load <= 0.4
    const size_t smem = (size_t)8 << tb;
    if (smem > prop.sharedMemPerBlockOptin) { fprintf(stderr, "bucket capacity too large for shared memory\n"); return 1; }
    if (smem > 48 * 1024) CK(cudaFuncSetAttribute(k_dedup, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
    const u32 REPCAP = 1u << 20, CANDCAP = 1u << 21, SCAP = 1u << 22;
    u128 *As_d, *PS_d, *cand_d, *ssb_d, *ssb_h; u16 *Ax_d, *sxb_d, *sxb_h;
    u64 *bdata_d, *rep_d; u32 *bcnt_d, *ctr_d; unsigned long long *ctr64_d;
    CK(cudaMalloc(&As_d, 16 * nA)); CK(cudaMalloc(&Ax_d, 2 * nA));
    CK(cudaMalloc(&PS_d, 16 * (np + 1)));
    CK(cudaMalloc(&bdata_d, 8ull * NBK * CAP)); CK(cudaMalloc(&bcnt_d, 4ull * NBK));
    CK(cudaMalloc(&rep_d, 8ull * REPCAP)); CK(cudaMalloc(&cand_d, 16ull * CANDCAP));
    CK(cudaMalloc(&ssb_d, 16ull * SCAP)); CK(cudaMalloc(&sxb_d, 2ull * SCAP));
    CK(cudaMallocHost(&ssb_h, 16ull * SCAP)); CK(cudaMallocHost(&sxb_h, 2ull * SCAP));
    CK(cudaMalloc(&ctr_d, 4 * 8)); CK(cudaMalloc(&ctr64_d, 8 * 4));
    CK(cudaMemcpy(As_d, akeys.data(), 16 * nA, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(Ax_d, Ax.data(), 2 * nA, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(PS_d, PS.data(), 16 * (np + 1), cudaMemcpyHostToDevice));
    std::vector<u128>().swap(akeys); std::vector<u16>().swap(Ax);   // the A list lives on the device only
    Dev dv = {As_d, Ax_d, nA, PS_d, NA};
    Bufs bf;
    ensure(bf, 1u << 20, 0, 0);
    fprintf(stderr, "ppcu S=%d E=%d [", S, E); put(stderr, Nlo); fputs(", ", stderr); put(stderr, Nhi);
    fprintf(stderr, ")  primes=%d  A-sets=%llu (%d, pruned; %.1f GB on the GPU)  B-sets=%llu (%d; %.1f GB host)  %s  "
                    "buckets=2^%d x %d  setup %.1fs\n", np, (unsigned long long)nA, NA, 18e-9 * nA, (unsigned long long)nB, NB,
            18e-9 * nB, prop.name, BB, CAP, now() - t0);

    // sweep
    State st;
    memset(st.cnt, 0, sizeof st.cnt); memset(st.minv, 0, sizeof st.minv);
    st.L = Nlo; st.Wd = (Nhi - Nlo) >> 24; if (!st.Wd) st.Wd = 1;
    st.nbn = 0; st.elems = st.windows = st.rescan = st.ncandk = st.nfalse = st.redo = 0;
    st.na = 0; st.skip = 1; st.have1 = 0;
    int cur = 0;
    if (prefix && load_ckpt(prefix, st, nA, nB, bf)) {
        fprintf(stderr, "  resumed from %s.ckpt at %.4f%%, %llu sets\n", prefix,
                (double)(st.L - Nlo) / (double)(Nhi - Nlo) * 100, (unsigned long long)st.elems);
    }
    const u128 kspan = (u128)1 << KB;
    const u64 kmask = KB >= 64 ? ~(u64)0 : ((u64)1 << KB) - 1;
    const double target = (double)((u64)1 << WLOG);
    const u128 WMAX = (u128)1 << 110;
    const bool dbg = getenv("PPCU_DEBUG") != NULL;
    const double ts = now();
    double tlast = ts, tck = ts, temit = 0, tdedup = 0, trec = 0, tact = 0;
    const u64 el0 = st.elems;
    std::vector<u128> hb, hc;
    std::vector<u64> hr;
    while (st.L < Nhi) {
        if (st.skip) {
            // after an empty window: jump to the next possible total
            u128 nx = st.nbn < nB ? Bs[st.nbn] + minA : Nhi;
            if (st.na) {
                u32 g = (st.na + 255) / 256;
                k_minnext<<<g, 256>>>(dv, bf.act[cur], st.na, bf.bmin);
                hb.resize(g);
                CK(cudaMemcpy(hb.data(), bf.bmin, 16ull * g, cudaMemcpyDeviceToHost));
                for (u32 i = 0; i < g; i++) if (hb[i] < nx) nx = hb[i];
            }
            if (nx >= Nhi) break;
            if (nx > st.L) st.L = nx;
        }
        const u128 L = st.L;
        u128 H = L + st.Wd;
        if (H > Nhi || H < L) H = Nhi;
        // activate the B-sets whose first total can fall below H: upload those whose run reaches L
        double ta = now();
        if (st.nbn < nB && H > minA) {
            u64 nb1 = (u64)(std::lower_bound(Bs.begin() + st.nbn, Bs.end(), H - minA) - Bs.begin());
            for (u64 i = st.nbn; i < nb1;) {
                u32 ns = 0;
                for (; i < nb1 && ns < SCAP; i++) {
                    const int xb = Bx[i];
                    if (Bs[i] + (PS[xb] - PS[xb - NA]) < L) continue;     // its whole run lies below L
                    ssb_h[ns] = Bs[i]; sxb_h[ns] = (u16)xb; ns++;
                }
                if (!ns) continue;
                ensure(bf, st.na + ns, cur, st.na);
                CK(cudaMemcpy(ssb_d, ssb_h, 16ull * ns, cudaMemcpyHostToDevice));
                CK(cudaMemcpy(sxb_d, sxb_h, 2ull * ns, cudaMemcpyHostToDevice));
                CK(cudaMemcpy(ctr_d, &st.na, 4, cudaMemcpyHostToDevice));
                k_activate<<<(ns + 255) / 256, 256>>>(dv, ssb_d, sxb_d, ns, L, bf.act[cur], ctr_d);
                CK(cudaMemcpy(&st.na, ctr_d, 4, cudaMemcpyDeviceToHost));
            }
            st.nbn = nb1;
        }
        tact += now() - ta;
        const bool wide = H - L > kspan;
        Win w;
        w.L = L; w.H = H; w.kmask = kmask; w.cap = (u32)CAP;
        w.shift = 64 - BB;                              // bucket = top BB bits of the hashed key
        if (dbg) {
            fprintf(stderr, "  win %llu L=", (unsigned long long)st.windows); put(stderr, L); fprintf(stderr, " H-L="); put(stderr, H - L);
            fprintf(stderr, " wide=%d na=%u nbn=%llu\n", (int)wide, st.na, (unsigned long long)st.nbn);
        }
        // emit
        double t1 = now();
        CK(cudaMemsetAsync(bcnt_d, 0, 4ull * NBK));
        CK(cudaMemsetAsync(ctr_d, 0, 4 * 8));
        CK(cudaMemsetAsync(ctr64_d, 0, 8 * 4));
        u32 g = (st.na + 255) / 256;
        Act &ain = bf.act[cur], &aout = bf.act[cur ^ 1];
        if (g) k_emit<<<g, 256>>>(dv, w, ain, st.na, bcnt_d, bdata_d, aout, ctr_d + 1, bf.lg, ctr_d + 4, ctr64_d, ctr_d);
        u32 c4[8]; unsigned long long c8[4];
        CK(cudaMemcpy(c4, ctr_d, 32, cudaMemcpyDeviceToHost));
        const u32 nlong = c4[4];
        u32 nseg = 0;
        if (nlong) {
            k_long_prep<<<(nlong + 255) / 256, 256>>>(dv, w, bf.lg, nlong, bf.lend, bf.lseg, aout, ctr_d + 1);
            CK(cub::DeviceScan::ExclusiveSum(bf.scan, bf.scanb, bf.lseg, bf.lsegoff, (int)nlong));
            u32 lastoff, lastn;
            CK(cudaMemcpy(&lastoff, bf.lsegoff + nlong - 1, 4, cudaMemcpyDeviceToHost));
            CK(cudaMemcpy(&lastn, bf.lseg + nlong - 1, 4, cudaMemcpyDeviceToHost));
            nseg = lastoff + lastn;
            if (nseg) k_emit_seg<<<(u32)(((u64)nseg * 32 + 255) / 256), 256>>>(dv, w, bf.lg, bf.lend, bf.lsegoff,
                                                  nlong, nseg, bcnt_d, bdata_d, ctr64_d, ctr_d);
            CK(cudaMemcpy(c4, ctr_d, 32, cudaMemcpyDeviceToHost));
        }
        CK(cudaMemcpy(c8, ctr64_d, 32, cudaMemcpyDeviceToHost));
        const u64 n = c8[0];
        const u32 na_out = c4[1];
        double t2 = now(); temit += t2 - t1;
        if (dbg)
            fprintf(stderr, "    n=%llu short-iters=%llu long runs=%u segments=%u na_out=%u emit %.1f ms flags %u\n",
                    (unsigned long long)n, (unsigned long long)c8[2], nlong, nseg, na_out, (t2 - t1) * 1e3, c4[0]);
        if (c4[0] & 1u) {
            // a bucket overflowed: redo the window narrower
            if (H - L <= 1) { fprintf(stderr, "a single total fills a bucket: raise -c\n"); return 1; }
            st.Wd = (H - L) / ((double)n > 2 * target ? 8 : 2) + 1;
            st.skip = 0; st.redo++;
            continue;
        }
        // dedup
        u64 nuniq = 0; u32 nrep = 0;
        if (n) {
            k_dedup<<<NBK, 256, smem>>>(bcnt_d, bdata_d, (u32)CAP, w.shift, tb, ctr64_d + 1, rep_d, ctr_d + 2, REPCAP, ctr_d);
            CK(cudaMemcpy(c4, ctr_d, 32, cudaMemcpyDeviceToHost));
            CK(cudaMemcpy(c8, ctr64_d, 32, cudaMemcpyDeviceToHost));
            nuniq = c8[1]; nrep = c4[2];
            if (c4[0] & 2u) { st.Wd = (H - L) / 8 + 1; st.skip = 0; st.redo++; tdedup += now() - t2; continue; }
        }
        double t3 = now(); tdedup += t3 - t2;
        // exact recount of the totals behind repeated keys (and the smallest total with one representation)
        std::vector<std::pair<u128, u32>> groups;     // (total, multiplicity), increasing
        bool want1 = n && !st.have1;
        u128 min1 = ~(u128)0;
        if (nrep || want1) {
            hr.resize(nrep);
            if (nrep) {
                CK(cudaMemcpy(hr.data(), rep_d, 8ull * nrep, cudaMemcpyDeviceToHost));
                std::sort(hr.begin(), hr.end());
                CK(cudaMemcpy(rep_d, hr.data(), 8ull * nrep, cudaMemcpyHostToDevice));
            }
            CK(cudaMemsetAsync(ctr_d + 3, 0, 4));
            const u32 gr = (u32)(((u64)st.na * 32 + 255) / 256);
            k_recount<<<gr, 256>>>(dv, w, ain, st.na, rep_d, nrep, cand_d, ctr_d + 3, CANDCAP, want1 ? 1 : 0, bf.bmin, ctr_d);
            CK(cudaMemcpy(c4, ctr_d, 32, cudaMemcpyDeviceToHost));
            if (c4[0] & 4u) { st.Wd = (H - L) / 8 + 1; st.skip = 0; st.redo++; trec += now() - t3; continue; }
            u32 nc = c4[3];
            hc.resize(nc);
            if (nc) CK(cudaMemcpy(hc.data(), cand_d, 16ull * nc, cudaMemcpyDeviceToHost));
            std::sort(hc.begin(), hc.end());
            for (u32 a = 0; a < nc;) {
                u32 e = a + 1;
                while (e < nc && hc[e] == hc[a]) e++;
                groups.push_back({hc[a], e - a});
                a = e;
            }
            if (want1) {
                hb.resize(gr);
                CK(cudaMemcpy(hb.data(), bf.bmin, 16ull * gr, cudaMemcpyDeviceToHost));
                for (u32 i = 0; i < gr; i++) if (hb[i] < min1) min1 = hb[i];
            }
            st.rescan++; st.ncandk += nrep;
        }
        trec += now() - t3;
        // the window is done: book it
        st.cnt[1] += nuniq;
        for (auto &gr : groups) {
            u32 m = gr.second, mm = m > MAXM ? MAXM : m;
            st.cnt[mm]++;
            if (m == 1) { st.nfalse++; if (gr.first < min1) min1 = gr.first; }
            else if (!st.minv[mm]) st.minv[mm] = gr.first;
            if ((int)m >= LISTM) { st.lv.push_back(gr.first); st.lm.push_back((unsigned char)(m > 255 ? 255 : m)); }
        }
        if (want1 && min1 != ~(u128)0) { st.minv[1] = min1; st.have1 = 1; }
        st.elems += n; st.windows++;
        cur ^= 1; st.na = na_out;
        st.skip = n == 0;
        double f = n ? target / (double)n : 4.0;
        if (f > 4) f = 4;
        if (f < 0.25) f = 0.25;
        st.Wd = (u128)((long double)st.Wd * f) + 1;
        if (st.Wd > WMAX) st.Wd = WMAX;
        st.L = H;
        double tn = now();
        if (tn - tlast >= 60 || st.L >= Nhi) {
            fprintf(stderr, "  %.4f%%  %.0fs  %llu sets  %.3f Gsets/s  windows %llu  active %u  "
                            "(activate %.0f emit %.0f dedup %.0f recount %.0f s)\n",
                    (double)(st.L - Nlo) / (double)(Nhi - Nlo) * 100, tn - t0, (unsigned long long)st.elems,
                    (st.elems - el0) / (tn - ts) / 1e9, (unsigned long long)st.windows, st.na, tact, temit, tdedup, trec);
            tlast = tn;
        }
        if (prefix && tn - tck >= CKS && st.L < Nhi) {
            save_ckpt(prefix, st, nA, nB, bf.act[cur]);   // the active list for the next window
            tck = now();
        }
    }
    // output (same format as pp2)
    FILE *fo = stdout, *fl = NULL;
    char fn[1024];
    if (prefix) {
        snprintf(fn, sizeof fn, "%s.sum", prefix); fo = fopen(fn, "w");
        snprintf(fn, sizeof fn, "%s.list", prefix); fl = fopen(fn, "w");
        if (!fo || !fl) { fprintf(stderr, "cannot open output\n"); return 1; }
    }
    fprintf(fo, "# pp S=%d E=%d range [", S, E); put(fo, Nlo); fputs(", ", fo); put(fo, Nhi);
    fprintf(fo, ")  sets=%llu  time=%.1fs\n# m  count  smallest n with exactly m representations\n",
            (unsigned long long)st.elems, now() - t0);
    for (int m = 1; m <= MAXM; m++)
        if (st.cnt[m]) { fprintf(fo, "%d %llu ", m, (unsigned long long)st.cnt[m]); put(fo, st.minv[m]); fputc('\n', fo); }
    FILE *out = fl ? fl : stdout;
    if (!fl) fprintf(out, "# values with >= %d representations\n", LISTM);
    for (size_t i = 0; i < st.lv.size(); i++) { put(out, st.lv[i]); fprintf(out, " %d\n", st.lm[i]); }
    if (fl) fclose(fl);
    if (prefix) {
        fclose(fo);
        snprintf(fn, sizeof fn, "%s.ckpt", prefix); unlink(fn);
    }
    fprintf(stderr, "done: %llu sets, %zu values with >= %d reps, %.1fs  (wide-window recounts %llu, repeated keys %llu, "
            "of them different totals %llu; window redos %llu; windows %llu)\n", (unsigned long long)st.elems, st.lv.size(),
            LISTM, now() - t0, (unsigned long long)st.rescan, (unsigned long long)st.ncandk, (unsigned long long)st.nfalse,
            (unsigned long long)st.redo, (unsigned long long)st.windows);
    return 0;
}
