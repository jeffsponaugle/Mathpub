// gpu_backend.cu -- CUDA backend for the Carmichael engine.
//
// One service thread per GPU.  CPU workers submit kbatch_t requests and block;
// a service thread takes everything that is pending, concatenates the job
// arrays, runs the kernels and hands the hits back to the owners.
//
//   q-loops       : one pass per chunk of KCH primes (narrow, wide P < 2^32, wide P < 2^64)
//   Fermat filter : two passes  (prefilter per candidate -> compacted survivors -> modular power)
// Compaction matters because threads of a warp run in lockstep: a thread that
// exits early saves nothing unless the survivors are packed densely afterwards.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <deque>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <algorithm>
#include <chrono>
#include <unistd.h>
#include <cuda_runtime.h>
#include "kbatch.h"

typedef ku64 u64;
typedef ku32 u32;

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); _exit(3); } } while (0)

// ------------------------------------------------------------------ device kernels
__device__ static inline u32 find_job(const u32 *cstart, u32 nj, u64 t) {
    u32 lo = 0, hi = nj;
    while (hi - lo > 1) { u32 mid = (lo + hi) >> 1; if (cstart[mid] <= t) lo = mid; else hi = mid; }
    return lo;
}
// narrow: chunks [cbase, cend), both stages in one pass (measured faster than compacting the stage-1 survivors)
__global__ void kn_kernel(const u32 *primes, const njob_t *jobs, const u32 *cstart, u32 nj, u32 cbase, u32 cend, qhit_t *hits, u32 *nhits, u32 maxhits) {
    u64 t = (u64)cbase + (u64)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cend) return;
    u32 lo = find_job(cstart, nj, t);
    njob_t jb = jobs[lo];
    u32 ib = jb.i0 + ((u32)t - cstart[lo]) * KCH;
    u32 n = jb.i1 - ib; if (n > KCH) n = KCH;
    kn_chunk(primes, &jb, lo, ib, n, hits, nhits, maxhits);
}
__global__ void kw_kernel(const u32 *primes, const wjob_t *jobs, const u32 *cstart, u32 nj, u32 cbase, u32 cend, qhit_t *hits, u32 *nhits, u32 maxhits) {
    u64 t = (u64)cbase + (u64)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cend) return;
    u32 lo = find_job(cstart, nj, t);
    wjob_t jb = jobs[lo];
    u32 ib = jb.i0 + ((u32)t - cstart[lo]) * KCH;
    u32 n = jb.i1 - ib; if (n > KCH) n = KCH;
    kw_chunk(primes, &jb, lo, ib, n, hits, nhits, maxhits);
}
__global__ void kx_kernel(const u32 *primes, const w64job_t *jobs, const u32 *cstart, u32 nj, u32 cbase, u32 cend, qhit_t *hits, u32 *nhits, u32 maxhits) {
    u64 t = (u64)cbase + (u64)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= cend) return;
    u32 lo = find_job(cstart, nj, t);
    w64job_t jb = jobs[lo];
    u32 ib = jb.i0 + ((u32)t - cstart[lo]) * KCH;
    u32 n = jb.i1 - ib; if (n > KCH) n = KCH;
    kw64_chunk(primes, &jb, lo, ib, n, hits, nhits, maxhits);
}
// Fermat, pass 1: prefilter of candidates [base, end)
__global__ void kf1_kernel(const fjob_t *jobs, const u64 *cum, u32 nj, u64 base, u64 end, aphit_t *surv, u32 *nsurv, u32 maxsurv) {
    u64 t = base + (u64)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= end) return;
    u32 lo = 0, hi = nj;
    while (hi - lo > 1) { u32 mid = (lo + hi) >> 1; if (cum[mid] <= t) lo = mid; else hi = mid; }
    fjob_t jb = jobs[lo];
    u64 R = jb.rs + (t - cum[lo]) * jb.L;
    if (!kf_prefilter(&jb, R)) return;
    u32 idx = atomicAdd(nsurv, 1u);
    if (idx < maxsurv) { surv[idx].job = lo; surv[idx].pad = 0; surv[idx].R = R; }
}
// Fermat, pass 2: one survivor per thread
__global__ void kf2_kernel(const fjob_t *jobs, const aphit_t *surv, u32 ns, aphit_t *hits, u32 *nhits, u32 maxhits) {
    u64 t = (u64)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= ns) return;
    aphit_t s = surv[t];
    fjob_t jb = jobs[s.job];
    if (!kf_fermat(&jb, s.R)) return;
    u32 idx = atomicAdd(nhits, 1u);
    if (idx < maxhits) hits[idx] = s;
}

// ------------------------------------------------------------------ service
struct Req { kbatch_t *b; u64 units; bool done; std::condition_variable cv; };
static std::mutex mu;
static std::condition_variable cv_work;
static std::deque<Req *> pending;
static std::vector<std::thread> threads;
static const u32 *h_primes; static size_t h_nprimes;
static bool quitting = false;
static u64 st_launch, st_reqs, st_units[3], st_fcand, st_nsurv, st_fsurv; static double st_busy, st_tk[4];

template <class T> struct DevBuf {
    T *p = nullptr; size_t cap = 0;
    void need(size_t n) { if (n > cap) { if (p) CK(cudaFree(p)); cap = n + n / 4 + 1024; CK(cudaMalloc(&p, cap * sizeof(T))); } }
};
static void *xrealloc(void *p, size_t n) { void *q = realloc(p, n); if (!q) { fprintf(stderr, "gpu backend: out of host memory\n"); _exit(3); } return q; }

static void device_thread(int dev) {
    CK(cudaSetDevice(dev));
    u32 *d_primes; CK(cudaMalloc(&d_primes, h_nprimes * sizeof(u32)));
    CK(cudaMemcpy(d_primes, h_primes, h_nprimes * sizeof(u32), cudaMemcpyHostToDevice));
    const u32 CAP = 1u << 26; // capacity (entries) of the survivor and hit buffers: 1 GB each
    aphit_t *d_fs, *d_fh; qhit_t *d_qh; u32 *d_cnt;
    CK(cudaMalloc(&d_fs, (size_t)CAP * sizeof(aphit_t)));
    CK(cudaMalloc(&d_fh, (size_t)CAP * sizeof(aphit_t))); CK(cudaMalloc(&d_qh, (size_t)CAP * sizeof(qhit_t)));
    CK(cudaMalloc(&d_cnt, sizeof(u32)));
    DevBuf<njob_t> d_nj; DevBuf<wjob_t> d_wj; DevBuf<w64job_t> d_xj; DevBuf<fjob_t> d_fj; DevBuf<u32> d_cs; DevBuf<u64> d_cum;
    std::vector<njob_t> nj; std::vector<wjob_t> wj; std::vector<w64job_t> xj; std::vector<fjob_t> fj; std::vector<u32> cs; std::vector<u64> cum, fc;
    std::vector<size_t> noff, woff, xoff, foff; std::vector<qhit_t> qh; std::vector<aphit_t> fh;
    const u64 MAXUNITS = (u64)1 << 31; // per launch group: small enough that the workers' requests complete at staggered times
    for (;;) {
        std::vector<Req *> reqs;
        {
            std::unique_lock<std::mutex> lk(mu);
            cv_work.wait(lk, [] { return quitting || !pending.empty(); });
            if (pending.empty()) return;
            u64 acc = 0;
            while (!pending.empty() && (reqs.empty() || acc + pending.front()->units <= MAXUNITS)) { acc += pending.front()->units; reqs.push_back(pending.front()); pending.pop_front(); }
        }
        auto T0 = std::chrono::steady_clock::now();
        nj.clear(); wj.clear(); xj.clear(); fj.clear(); fc.clear(); noff.clear(); woff.clear(); xoff.clear(); foff.clear();
        for (Req *r : reqs) {
            kbatch_t *b = r->b;
            noff.push_back(nj.size()); woff.push_back(wj.size()); xoff.push_back(xj.size()); foff.push_back(fj.size());
            nj.insert(nj.end(), b->nj, b->nj + b->nnj); wj.insert(wj.end(), b->wj, b->wj + b->nwj); xj.insert(xj.end(), b->xj, b->xj + b->nxj);
            fj.insert(fj.end(), b->fj, b->fj + b->nfj); fc.insert(fc.end(), b->fcnt, b->fcnt + b->nfj);
            b->nnh = b->nwh = b->nxh = b->nfh = 0;
        }
        noff.push_back(nj.size()); woff.push_back(wj.size()); xoff.push_back(xj.size()); foff.push_back(fj.size());
        // ---- q-loops: 0 = narrow, 1 = wide (P < 2^32), 2 = wide (P < 2^64)
        for (int kind = 0; kind < 3; kind++) {
            size_t n = kind == 0 ? nj.size() : kind == 1 ? wj.size() : xj.size();
            if (!n) continue;
            auto K0 = std::chrono::steady_clock::now();
            cs.resize(n + 1); u64 nch = 0, units = 0;
            for (size_t j = 0; j < n; j++) {
                u32 len = kind == 0 ? nj[j].i1 - nj[j].i0 : kind == 1 ? wj[j].i1 - wj[j].i0 : xj[j].i1 - xj[j].i0;
                cs[j] = (u32)nch; nch += (len + KCH - 1) / KCH; units += len;
            }
            cs[n] = (u32)nch;
            if (nch >> 32) { fprintf(stderr, "gpu: too many chunks in one launch\n"); _exit(3); }
            d_cs.need(n + 1); CK(cudaMemcpy(d_cs.p, cs.data(), (n + 1) * sizeof(u32), cudaMemcpyHostToDevice));
            if (kind == 0) { d_nj.need(n); CK(cudaMemcpy(d_nj.p, nj.data(), n * sizeof(njob_t), cudaMemcpyHostToDevice)); }
            else if (kind == 1) { d_wj.need(n); CK(cudaMemcpy(d_wj.p, wj.data(), n * sizeof(wjob_t), cudaMemcpyHostToDevice)); }
            else { d_xj.need(n); CK(cudaMemcpy(d_xj.p, xj.data(), n * sizeof(w64job_t), cudaMemcpyHostToDevice)); }
            const std::vector<size_t> &off = kind == 0 ? noff : kind == 1 ? woff : xoff;
            u64 c0 = 0, span = nch, nsv = 0;
            while (c0 < nch) {
                u64 c1 = c0 + span < nch ? c0 + span : nch;
                u32 cnt = 0;
                u32 blocks = (u32)((c1 - c0 + 255) / 256);
                CK(cudaMemset(d_cnt, 0, sizeof(u32)));
                if (kind == 0) kn_kernel<<<blocks, 256>>>(d_primes, d_nj.p, d_cs.p, (u32)n, (u32)c0, (u32)c1, d_qh, d_cnt, CAP);
                else if (kind == 1) kw_kernel<<<blocks, 256>>>(d_primes, d_wj.p, d_cs.p, (u32)n, (u32)c0, (u32)c1, d_qh, d_cnt, CAP);
                else kx_kernel<<<blocks, 256>>>(d_primes, d_xj.p, d_cs.p, (u32)n, (u32)c0, (u32)c1, d_qh, d_cnt, CAP);
                CK(cudaGetLastError());
                CK(cudaMemcpy(&cnt, d_cnt, sizeof(u32), cudaMemcpyDeviceToHost));
                if (cnt > CAP) { // more hits than the buffer holds: redo a shorter range
                    if (span <= 1) { fprintf(stderr, "gpu: hit buffer too small for one chunk?!\n"); _exit(3); }
                    u64 fit = (u64)((double)(c1 - c0) * (double)CAP / ((double)cnt * 1.3)); if (fit < 1) fit = 1;
                    span = fit < span ? fit : (span + 1) / 2;
                    continue;
                }
                qh.resize(cnt);
                if (cnt) CK(cudaMemcpy(qh.data(), d_qh, (size_t)cnt * sizeof(qhit_t), cudaMemcpyDeviceToHost));
                for (u32 h = 0; h < cnt; h++) {
                    u32 job = qh[h].job & ~HIT_FLAG, flag = qh[h].job & HIT_FLAG;
                    size_t r = std::upper_bound(off.begin(), off.end(), (size_t)job) - off.begin() - 1;
                    kbatch_t *b = reqs[r]->b;
                    qhit_t **v = kind == 0 ? &b->nh : kind == 1 ? &b->wh : &b->xh;
                    size_t *vn = kind == 0 ? &b->nnh : kind == 1 ? &b->nwh : &b->nxh, *vc = kind == 0 ? &b->capnh : kind == 1 ? &b->capwh : &b->capxh;
                    if (*vn == *vc) { *vc = *vc ? 2 * *vc : 4096; *v = (qhit_t *)xrealloc(*v, *vc * sizeof(qhit_t)); }
                    (*v)[*vn].job = (u32)(job - off[r]) | flag; (*v)[*vn].qidx = qh[h].qidx; (*v)[*vn].R = qh[h].R; (*vn)++;
                }
                c0 = c1;
            }
            double kt = std::chrono::duration<double>(std::chrono::steady_clock::now() - K0).count();
            { std::unique_lock<std::mutex> lk(mu); st_units[kind] += units; st_tk[kind] += kt; st_nsurv += nsv; }
        }
        // ---- Fermat filter
        if (!fj.empty()) {
            auto K0 = std::chrono::steady_clock::now();
            size_t n = fj.size(); cum.resize(n + 1); u64 total = 0, nsv = 0;
            for (size_t j = 0; j < n; j++) { cum[j] = total; total += fc[j]; }
            cum[n] = total;
            d_fj.need(n); d_cum.need(n + 1);
            CK(cudaMemcpy(d_fj.p, fj.data(), n * sizeof(fjob_t), cudaMemcpyHostToDevice));
            CK(cudaMemcpy(d_cum.p, cum.data(), (n + 1) * sizeof(u64), cudaMemcpyHostToDevice));
            const u64 SLICE = CAP; // candidates per launch: the survivors always fit
            for (u64 base = 0; base < total; base += SLICE) {
                u64 len = total - base < SLICE ? total - base : SLICE;
                u32 ns = 0, cnt = 0;
                CK(cudaMemset(d_cnt, 0, sizeof(u32)));
                kf1_kernel<<<(u32)((len + 255) / 256), 256>>>(d_fj.p, d_cum.p, (u32)n, base, base + len, d_fs, d_cnt, CAP);
                CK(cudaGetLastError());
                CK(cudaMemcpy(&ns, d_cnt, sizeof(u32), cudaMemcpyDeviceToHost));
                nsv += ns;
                CK(cudaMemset(d_cnt, 0, sizeof(u32)));
                if (ns) { kf2_kernel<<<(ns + 255) / 256, 256>>>(d_fj.p, d_fs, ns, d_fh, d_cnt, CAP); CK(cudaGetLastError()); }
                CK(cudaMemcpy(&cnt, d_cnt, sizeof(u32), cudaMemcpyDeviceToHost));
                fh.resize(cnt);
                if (cnt) CK(cudaMemcpy(fh.data(), d_fh, (size_t)cnt * sizeof(aphit_t), cudaMemcpyDeviceToHost));
                for (u32 h = 0; h < cnt; h++) {
                    size_t r = std::upper_bound(foff.begin(), foff.end(), (size_t)fh[h].job) - foff.begin() - 1;
                    kbatch_t *b = reqs[r]->b;
                    if (b->nfh == b->capfh) { b->capfh = b->capfh ? 2 * b->capfh : 1024; b->fh = (aphit_t *)xrealloc(b->fh, b->capfh * sizeof(aphit_t)); }
                    b->fh[b->nfh].job = (u32)(fh[h].job - foff[r]); b->fh[b->nfh].pad = 0; b->fh[b->nfh].R = fh[h].R; b->nfh++;
                }
            }
            double kt = std::chrono::duration<double>(std::chrono::steady_clock::now() - K0).count();
            { std::unique_lock<std::mutex> lk(mu); st_fcand += total; st_tk[3] += kt; st_fsurv += nsv; }
        }
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
        {
            std::unique_lock<std::mutex> lk(mu);
            st_busy += dt; st_launch++; st_reqs += reqs.size();
            for (Req *r : reqs) { r->done = true; r->cv.notify_one(); }
        }
    }
}

extern "C" int gpu_backend_init(const ku32 *primes, size_t nprimes, int maxdev) {
    int n = 0;
    if (cudaGetDeviceCount(&n) != cudaSuccess || n <= 0) return 0;
    if (maxdev > 0 && n > maxdev) n = maxdev;
    h_primes = primes; h_nprimes = nprimes;
    for (int d = 0; d < n; d++) threads.emplace_back(device_thread, d);
    return n;
}
extern "C" int gpu_backend_run(kbatch_t *b, ku64 units) {
    Req r; r.b = b; r.units = units; r.done = false;
    std::unique_lock<std::mutex> lk(mu);
    pending.push_back(&r);
    cv_work.notify_one();
    r.cv.wait(lk, [&r] { return r.done; });
    return 1;
}
extern "C" void gpu_backend_stats(void) {
    std::unique_lock<std::mutex> lk(mu);
    fprintf(stderr, "gpu: launches %llu, requests %llu, busy %.1fs\n", (unsigned long long)st_launch, (unsigned long long)st_reqs, st_busy);
    const char *nm[3] = {"narrow", "wide32", "wide64"};
    for (int k = 0; k < 3; k++) fprintf(stderr, "gpu:   %s  %llu units in %.2fs = %.2f G/s\n", nm[k], (unsigned long long)st_units[k], st_tk[k], st_tk[k] > 0 ? st_units[k] / st_tk[k] / 1e9 : 0.0);
    fprintf(stderr, "gpu:   fermat  %llu candidates in %.2fs = %.2f G/s\n", (unsigned long long)st_fcand, st_tk[3], st_tk[3] > 0 ? st_fcand / st_tk[3] / 1e9 : 0.0);
    fprintf(stderr, "gpu:   fermat prefilter survivors %.3f\n", st_fcand ? (double)st_fsurv / st_fcand : 0.0);
}
extern "C" void gpu_backend_shutdown(void) {
    { std::unique_lock<std::mutex> lk(mu); quitting = true; cv_work.notify_all(); }
    for (auto &t : threads) t.join();
    threads.clear();
}
