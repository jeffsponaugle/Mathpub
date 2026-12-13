// qn_bench.cu -- prototype + benchmark of the "narrow" q-loop kernel on CUDA.
//
// For each job (P, A, L, rs, primes[i0..i1)) and each prime q in the range:
//   b = rs * q^-1 mod L          (the only R' < L with q*R' == rs mod L)
//   hit iff  b*q <= A  and  P*b == 1 (mod q-1)
// (if also (b+L)*q <= A the job was not narrow for this q: reported with flag=1
//  so that the host can finish it.)
// The inverse q^-1 mod L is obtained with Montgomery batch inversion over
// chunks of QCH primes: ~4 Montgomery multiplications per prime.
//
// build: nvcc -O3 -o qn_bench qn_bench.cu
// usage: qn_bench [njobs] [primes_per_job] [plim]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <chrono>
#include <algorithm>
#include <cuda_runtime.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef unsigned __int128 u128;

struct QJob { u64 Plo, Phi, A, L, rs; u32 i0, i1; };
struct QHit { u32 job, qidx; u64 R; u32 flag, pad; };

#ifndef QCH
#define QCH 64
#endif

__host__ __device__ static inline u32 inv32(u32 n) { u32 x = (3 * n) ^ 2; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; return x; }
__host__ __device__ static inline u32 mont32(u32 a, u32 b, u32 n, u32 ni) {
    u64 t = (u64)a * b;
    u32 m = (u32)t * ni;
    u32 mh = (u32)(((u64)m * n) >> 32);
    u32 th = (u32)(t >> 32);
    return th >= mh ? th - mh : th - mh + n;
}
__host__ __device__ static inline u32 invmod32(u32 a, u32 m) { // a^-1 mod m, 0 if none
    u32 r0 = m, r1 = a; long long t0 = 0, t1 = 1;
    while (r1) { u32 q = r0 / r1; u32 r2 = r0 - q * r1; long long t2 = t0 - (long long)q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    if (r0 != 1) return 0;
    if (t0 < 0) t0 += m;
    return (u32)t0;
}

// one chunk of up to QCH primes of one job
__host__ __device__ static inline void qn_chunk(const u32 *primes, const QJob &jb, u32 job, u32 ib, u32 n, QHit *hits, u32 *nhits, u32 maxhits) {
    const u32 L = (u32)jb.L, rs = (u32)jb.rs; const u64 A = jb.A, P = jb.Plo;
    int e2 = 0; { u32 x = L; while (!(x & 1)) { x >>= 1; e2++; } }
    const u32 Lo = L >> e2, mask2 = (1u << e2) - 1;
    u32 ni = 0, R1 = 0, R2 = 0, rs_adj = 0, inv = 0;
    u32 c[QCH];
    if (Lo > 1) {
        ni = inv32(Lo); R1 = (u32)(0x100000000ull % Lo); R2 = (u32)((u64)R1 * R1 % Lo); rs_adj = mont32(rs % Lo, 1, Lo, ni);
        u32 acc = R1;
        for (u32 i = 0; i < n; i++) { acc = mont32(acc, primes[ib + i], Lo, ni); c[i] = acc; }
        u32 tin = invmod32(acc, Lo);
        inv = mont32(mont32(tin, R2, Lo, ni), R2, Lo, ni);
    }
    const u32 Loinv2 = inv32(Lo);
    for (u32 ii = n; ii-- > 0;) {
        u32 q = primes[ib + ii];
        u32 bo = 0;
        if (Lo > 1) {
            u32 prev = ii ? c[ii - 1] : R1;
            u32 invi = mont32(inv, prev, Lo, ni);
            inv = mont32(inv, q, Lo, ni);
            bo = mont32(invi, rs_adj, Lo, ni);
            if ((u64)bo * q > A) continue;
        }
        u32 b2 = (rs * inv32(q)) & mask2;
        u32 b = bo + Lo * (((b2 - bo) * Loinv2) & mask2);
        if ((u64)b * q > A) continue;
        u32 flag = 0;
        if (((u64)b + L) <= A / q) flag = 1; // more than one candidate: not narrow, host finishes
        else {
            u32 m = q - 1;
            u64 pm = P % m;
            if ((pm * (u64)(b % m)) % m != 1 % m) continue;
        }
#ifdef __CUDA_ARCH__
        u32 idx = atomicAdd(nhits, 1u);
#else
        u32 idx = (*nhits)++;
#endif
        if (idx < maxhits) { hits[idx].job = job; hits[idx].qidx = ib + ii; hits[idx].R = b; hits[idx].flag = flag; }
    }
}

__global__ void qn_kernel(const u32 *primes, const QJob *jobs, const u32 *cstart, u32 nj, u32 nchunks, QHit *hits, u32 *nhits, u32 maxhits) {
    u32 t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= nchunks) return;
    u32 lo = 0, hi = nj; // largest j with cstart[j] <= t
    while (hi - lo > 1) { u32 mid = (lo + hi) >> 1; if (cstart[mid] <= t) lo = mid; else hi = mid; }
    QJob jb = jobs[lo];
    u32 ib = jb.i0 + (t - cstart[lo]) * QCH;
    u32 n = jb.i1 - ib; if (n > QCH) n = QCH;
    qn_chunk(primes, jb, lo, ib, n, hits, nhits, maxhits);
}

static std::vector<u32> sieve(u64 lim) {
    std::vector<uint8_t> s(lim / 2 + 1, 0); std::vector<u32> pr; pr.push_back(2);
    for (u64 i = 1; 2 * i + 1 <= lim; i++) { if (!s[i]) { pr.push_back((u32)(2 * i + 1)); for (u64 j = 2 * i * (i + 1); j < s.size(); j += 2 * i + 1) s[j] = 1; } }
    return pr;
}
static u64 rng = 0x9E3779B97F4A7C15ull;
static u64 rnd() { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static u64 gcd(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

int main(int argc, char **argv) {
    u32 nj = argc > 1 ? atoi(argv[1]) : 20000;
    u32 ppj = argc > 2 ? atoi(argv[2]) : 50000;
    u64 plim = argc > 3 ? atoll(argv[3]) : 400000000ull;
    auto T0 = std::chrono::steady_clock::now();
    std::vector<u32> primes = sieve(plim);
    fprintf(stderr, "primes: %zu up to %llu\n", primes.size(), (unsigned long long)plim);
    // synthetic narrow jobs: L ~ 1e7..1e9 even, A chosen so that N = A/L is far below the q-range
    std::vector<QJob> jobs(nj); std::vector<u32> cstart(nj + 1); u64 units = 0; u32 nch = 0;
    for (u32 j = 0; j < nj; j++) {
        QJob &jb = jobs[j];
        // realistic narrow job: primes up to qmax = sqrt(A); L large enough that N = A/L < qmax/20
        u32 i1 = (u32)(primes.size() / 64 + rnd() % (primes.size() - primes.size() / 64 - 1));
        u64 qmax = primes[i1 - 1];
        u64 A = qmax * qmax + rnd() % qmax;
        u64 Lmin = 20 * qmax, Lmax = 4294967294ull;
        u64 L = Lmin >= Lmax ? Lmax : (Lmin + rnd() % (Lmax - Lmin)) & ~1ull;
        u64 rs; do { rs = 1 + rnd() % (L - 1); } while (gcd(rs, L) != 1);
        u64 N = A / L;
        u32 i0 = (u32)(std::upper_bound(primes.begin(), primes.end(), (u32)std::max<u64>(N, 1000)) - primes.begin());
        if (i0 >= i1) i0 = i1 - 1;
        u32 n = i1 - i0; if (n > 4 * ppj) { n = ppj + rnd() % (3 * ppj); i0 = i1 - n; }
        jb.A = A; jb.L = L; jb.rs = rs; jb.i0 = i0; jb.i1 = i1;
        jb.Plo = (1000000007ull + (rnd() % 1000000000000ull)) | 1; jb.Phi = 0;
        cstart[j] = nch; nch += (n + QCH - 1) / QCH; units += n;
    }
    cstart[nj] = nch;
    fprintf(stderr, "jobs %u, q-units %llu, chunks %u\n", nj, (unsigned long long)units, nch);

    // host reference on a subset
    u32 nref = nj < 200 ? nj : 200; std::vector<QHit> href(1 << 20); u32 nh_ref = 0;
    auto t1 = std::chrono::steady_clock::now();
    u64 ref_units = 0;
    for (u32 j = 0; j < nref; j++) for (u32 ib = jobs[j].i0; ib < jobs[j].i1; ib += QCH) { u32 n = std::min<u32>(QCH, jobs[j].i1 - ib); qn_chunk(primes.data(), jobs[j], j, ib, n, href.data(), &nh_ref, (u32)href.size()); ref_units += n; }
    auto t2 = std::chrono::steady_clock::now();
    double cpu_s = std::chrono::duration<double>(t2 - t1).count();
    fprintf(stderr, "host reference: %u jobs, %llu units, %u hits, %.3fs  (%.1f M units/s on one core)\n", nref, (unsigned long long)ref_units, nh_ref, cpu_s, ref_units / cpu_s / 1e6);

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at line %d\n", cudaGetErrorString(e_), __LINE__); return 1; } } while (0)
    int dev = argc > 4 ? atoi(argv[4]) : 0; CK(cudaSetDevice(dev));
    u32 *d_primes, *d_cstart, *d_nhits; QJob *d_jobs; QHit *d_hits; u32 maxhits = 1 << 24;
    CK(cudaMalloc(&d_primes, primes.size() * 4)); CK(cudaMemcpy(d_primes, primes.data(), primes.size() * 4, cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_jobs, nj * sizeof(QJob))); CK(cudaMemcpy(d_jobs, jobs.data(), nj * sizeof(QJob), cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_cstart, (nj + 1) * 4)); CK(cudaMemcpy(d_cstart, cstart.data(), (nj + 1) * 4, cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_hits, (size_t)maxhits * sizeof(QHit))); CK(cudaMalloc(&d_nhits, 4));
    cudaDeviceProp prop; cudaGetDeviceProperties(&prop, 0);
    fprintf(stderr, "GPU: %s\n", prop.name);
    for (int rep = 0; rep < 3; rep++) {
        CK(cudaMemset(d_nhits, 0, 4));
        CK(cudaDeviceSynchronize());
        auto g1 = std::chrono::steady_clock::now();
        qn_kernel<<<(nch + 255) / 256, 256>>>(d_primes, d_jobs, d_cstart, nj, nch, d_hits, d_nhits, maxhits);
        CK(cudaGetLastError());
        cudaError_t err = cudaDeviceSynchronize();
        auto g2 = std::chrono::steady_clock::now();
        if (err != cudaSuccess) { fprintf(stderr, "CUDA error: %s\n", cudaGetErrorString(err)); return 1; }
        double gs = std::chrono::duration<double>(g2 - g1).count();
        u32 nh; CK(cudaMemcpy(&nh, d_nhits, 4, cudaMemcpyDeviceToHost));
        fprintf(stderr, "GPU run %d: %.4fs  %.2f G units/s  hits %u\n", rep, gs, units / gs / 1e9, nh);
        if (rep == 2) {
            std::vector<QHit> gh(std::min(nh, maxhits)); cudaMemcpy(gh.data(), d_hits, gh.size() * sizeof(QHit), cudaMemcpyDeviceToHost);
            // compare with host reference for jobs < nref
            auto key = [](const QHit &a, const QHit &b) { return a.job != b.job ? a.job < b.job : a.qidx < b.qidx; };
            std::vector<QHit> g2v; for (auto &h : gh) if (h.job < nref) g2v.push_back(h);
            std::vector<QHit> r2v(href.begin(), href.begin() + nh_ref);
            std::sort(g2v.begin(), g2v.end(), key); std::sort(r2v.begin(), r2v.end(), key);
            bool same = g2v.size() == r2v.size();
            for (size_t i = 0; same && i < g2v.size(); i++) same = g2v[i].job == r2v[i].job && g2v[i].qidx == r2v[i].qidx && g2v[i].R == r2v[i].R && g2v[i].flag == r2v[i].flag;
            fprintf(stderr, "GPU vs host on %u jobs: %zu vs %zu hits -> %s\n", nref, g2v.size(), r2v.size(), same ? "IDENTICAL" : "MISMATCH");
        }
    }
    (void)T0;
    return 0;
}
