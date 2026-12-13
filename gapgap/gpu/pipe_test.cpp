// pipe_test.cpp -- checks everything GpuPipe::compute() returns against plain CPU code:
// primesieve for the primes and gaps, the 8-bit kernels of kernels.h (or scalar code) for row D.
//
//   pipe_test LO SPAN [--D n] [--kb n] [--reps n] [--verify] [--nocheck] [--async]
//   pipe_test random N [--seed s] [--async] [--metal]   N random units: heights 2^40 .. 1e18, any alignment, any D
//
// --async uses the three-step interface the way `run --gpu-async` does: page-locked host arrays,
// and each unit sieved while the rows of the unit before it are being copied to the host (random:
// two consecutive units per configuration).
//
// Build: make -C gpu pipe_test

#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <primesieve.hpp>

#include "../kernels.h"
#include "gilbreath_gpu.h"

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static uint64_t parse_u64(const char* s) {
    bool digits = *s != 0;
    for (const char* c = s; *c; c++)
        if (*c < '0' || *c > '9') digits = false;
    if (digits) return strtoull(s, nullptr, 10);
    return (uint64_t)(strtold(s, nullptr) + 0.5L);
}

// Row D on [x, x+n) from the bytes g[x .. x+n+D-2], the way Worker::dense does it for D >= 4.
static void dense_ref(const uint8_t* g, uint8_t* dst, size_t n, int D, std::vector<uint8_t>& tb) {
    tb.resize(n + (size_t)D + 64);
    abd8_out(tb.data(), g, n + (size_t)D - 2);
    for (int r = 2; r + 2 <= D - 2; r += 2) abd8_inplace2(tb.data(), n + (size_t)(D - r - 2));
    abd8_out2(dst, tb.data(), n);
}

// Returns an empty string if the unit agrees with the reference, else what differs.
static std::string check(const GpuUnit& u, const uint8_t* g1, const uint8_t* rd, int D, int kmax) {
    char b[256];
    if (u.nG != u.M + (uint64_t)kmax - 1 || u.nD != u.nG - (uint64_t)(D - 1)) return "nG / nD inconsistent";
    primesieve::iterator it(u.lo, u.hi + (1ull << 27));
    uint64_t prev = it.next_prime();
    if (prev != u.first) {
        snprintf(b, sizeof b, "first prime %" PRIu64 ", reference %" PRIu64, u.first, prev);
        return b;
    }
    uint64_t M = prev < u.hi ? 1 : 0, psum = prev < u.hi ? prev : 0;
    size_t e = 0;
    for (uint64_t k = 1; k <= u.nG; k++) {
        uint64_t q = it.next_prime();
        uint64_t h = (q - prev) / 2;
        if (g1[k - 1] != (uint8_t)h) {
            snprintf(b, sizeof b, "g1[%" PRIu64 "] = %u, reference %" PRIu64 " (gap after %" PRIu64 ")", k - 1, g1[k - 1], h, prev);
            return b;
        }
        if (h >= 256) {
            if (e >= u.exc.size() || u.exc[e].idx != k - 1 || u.exc[e].h != h) {
                snprintf(b, sizeof b, "exception list: missing or wrong entry for gap %" PRIu64 " (h=%" PRIu64 ")", k - 1, h);
                return b;
            }
            e++;
        }
        if (q < u.hi) {
            M++;
            psum += q;
        }
        prev = q;
    }
    if (e != u.exc.size()) return "exception list has extra entries";
    if (M != u.M) {
        snprintf(b, sizeof b, "M = %" PRIu64 ", reference %" PRIu64, u.M, M);
        return b;
    }
    if (psum != u.psum) {
        snprintf(b, sizeof b, "psum = %" PRIu64 ", reference %" PRIu64, u.psum, psum);
        return b;
    }
    if (prev != u.lastPrime) {
        snprintf(b, sizeof b, "last prime of the stream %" PRIu64 ", reference %" PRIu64, u.lastPrime, prev);
        return b;
    }
    if (prev < u.hi) return "the stream ends below hi";
    uint64_t rdSum = 0;
    for (uint64_t x = 0; x < u.nD; x++) rdSum += rd[x];
    if (rdSum != u.rdSum) {
        snprintf(b, sizeof b, "checksum of row D %" PRIu64 ", sum of the bytes received %" PRIu64, u.rdSum, rdSum);
        return b;
    }
    // row D, tile by tile
    const size_t T = 8192;
    std::vector<uint8_t> ref(T), tb;
    std::vector<uint16_t> w;
    for (uint64_t x = 0; x < u.nD; x += T) {
        size_t n = (size_t)std::min<uint64_t>(T, u.nD - x);
        if (D >= 4) {
            dense_ref(g1 + x, ref.data(), n, D, tb);
        } else {  // D = 2: one step
            for (size_t i = 0; i < n; i++) ref[i] = ad8(g1[x + i], g1[x + i + 1]);
        }
        if (memcmp(ref.data(), rd + x, n) != 0) {
            size_t i = 0;
            while (ref[i] == rd[x + i]) i++;
            snprintf(b, sizeof b, "rd[%" PRIu64 "] = %u, reference %u", x + i, rd[x + i], ref[i]);
            return b;
        }
    }
    return "";
}

int main(int argc, char** argv) {
    if (argc < 3) {
        fprintf(stderr, "usage: pipe_test LO SPAN [--D n] [--kb n] [--reps n] [--verify] [--nocheck] [--async]\n"
                        "       pipe_test random N [--seed s] [--async]\n");
        return 2;
    }
    int D = 128, reps = 1, kmax = 2112;
    uint32_t kb = 4096;
    bool nocheck = false, verify = false, async = false, metal = false;
    uint64_t seed = 1;
    for (int i = 3; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--D" && i + 1 < argc) D = atoi(argv[++i]);
        else if (a == "--kb" && i + 1 < argc) kb = (uint32_t)atoi(argv[++i]);
        else if (a == "--reps" && i + 1 < argc) reps = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = parse_u64(argv[++i]);
        else if (a == "--nocheck") nocheck = true;
        else if (a == "--verify") verify = true;
        else if (a == "--async") async = true;
        else if (a == "--metal") metal = true;  // random: only what the Metal backend offers (no second sieve, big sieve 4096 or 8192)
        else {
            fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }
    if (!strcmp(argv[1], "random")) {
        int n = atoi(argv[2]);
        std::mt19937_64 rng(seed);
        auto rnd = [&](uint64_t a, uint64_t b) { return a + rng() % (b - a + 1); };
        uint64_t nPrimes = 0, nExc = 0;
        for (int t = 0; t < n; t++) {
            static const int Ds[] = {4, 8, 16, 32, 64, 128, 128, 128, 256};
            static const uint32_t kbs[] = {1024, 2048, 4096, 4096, 8192};
            GpuPipe::Config c;
            c.D = Ds[rnd(0, 8)];
            c.kmax = (int)rnd(c.D, 3000);
            c.bigSieveKB = kbs[rnd(0, 4)];
            c.verify = rnd(0, 2) == 0;
            if (metal) {
                c.bigSieveKB = c.bigSieveKB < 4096 ? 4096 : c.bigSieveKB;
                c.verify = false;
            }
            double e = 12.05 + (double)rnd(0, 5950) / 1000.0;  // 10^12.05 > 2^40 ... 10^18
            uint64_t lo = (uint64_t)std::pow(10.0, e);
            if (rnd(0, 2) == 0) lo &= ~63ull;
            if (rnd(0, 9) == 0) {  // sit on a large gap now and then
                static const uint64_t big[] = {1346294310749ull, 1408695493609ull, 2614941710599ull, 7177162611713ull,
                                               218209405436543ull, 1693182318746371ull, 43841547845541059ull,
                                               80873624627234849ull, 804212830686677669ull};
                lo = big[rnd(0, 8)] - rnd(0, 3000000);
            }
            uint64_t span = rnd(1, 300) * (uint64_t)std::pow(10.0, (double)rnd(4, 6));
            c.minLo = lo;
            c.maxHi = lo + span * (async ? 2 : 1);
            c.maxSpan = span;
            c.asyncCopy = async;
            std::string err;
            GpuPipe* g = GpuPipe::create(c, err);
            if (!g) {
                printf("FAIL %d: create: %s\n", t, err.c_str());
                return 1;
            }
            if (!async) {
                GpuUnit u;
                std::vector<uint8_t> g1(g->bufferBytes()), rd(g->bufferBytes());
                if (!g->compute(lo, lo + span, g1.data(), rd.data(), u, err)) {
                    printf("FAIL %d: [%" PRIu64 ", +%" PRIu64 ") D=%d kmax=%d kb=%u: %s\n", t, lo, span, c.D, c.kmax, c.bigSieveKB, err.c_str());
                    return 1;
                }
                std::string why = check(u, g1.data(), rd.data(), c.D, c.kmax);
                if (!why.empty()) {
                    printf("FAIL %d: [%" PRIu64 ", +%" PRIu64 ") D=%d kmax=%d kb=%u: %s\n", t, lo, span, c.D, c.kmax, c.bigSieveKB, why.c_str());
                    return 1;
                }
                nPrimes += u.nG + 1;
                nExc += u.exc.size();
            } else {
                // two units in a row; the second is sieved while the first is on its way to the host
                uint8_t* b[4] = {g->hostAlloc(), g->hostAlloc(), g->hostAlloc(), g->hostAlloc()};
                GpuUnit u0, u1;
                bool ok = b[0] && b[1] && b[2] && b[3];
                if (!ok) err = "no page-locked memory";
                ok = ok && g->sieve(lo, lo + span, u0, err) && g->rows(b[0], b[1], u0, err) &&
                     g->sieve(lo + span, lo + 2 * span, u1, err) && g->landed(u0, err) && g->rows(b[2], b[3], u1, err) &&
                     g->landed(u1, err);
                std::string why = ok ? check(u0, b[0], b[1], c.D, c.kmax) : err;
                if (why.empty()) why = check(u1, b[2], b[3], c.D, c.kmax);
                if (!why.empty()) {
                    printf("FAIL %d (async): [%" PRIu64 ", +2 x %" PRIu64 ") D=%d kmax=%d kb=%u: %s\n", t, lo, span, c.D, c.kmax, c.bigSieveKB, why.c_str());
                    return 1;
                }
                nPrimes += u0.nG + u1.nG + 2;
                nExc += u0.exc.size() + u1.exc.size();
                for (uint8_t* x : b) g->hostFree(x);
            }
            delete g;
            if (t % 20 == 19) {
                printf("%d random units ok so far (%" PRIu64 " primes, %" PRIu64 " gaps >= 512)\n", t + 1, nPrimes, nExc);
                fflush(stdout);
            }
        }
        printf("random: %d units ok (%" PRIu64 " primes, %" PRIu64 " gaps >= 512)\n", n, nPrimes, nExc);
        return 0;
    }

    uint64_t lo = parse_u64(argv[1]), span = parse_u64(argv[2]);
    GpuPipe::Config c;
    c.D = D;
    c.kmax = kmax;
    c.minLo = lo;
    c.maxHi = lo + span * (uint64_t)reps;
    c.maxSpan = span;
    c.bigSieveKB = kb;
    c.verify = verify;
    c.asyncCopy = async;
    std::string err;
    double t0 = now();
    GpuPipe* g = GpuPipe::create(c, err);
    if (!g) {
        printf("create failed: %s\n", err.c_str());
        return 1;
    }
    printf("%s  (set up in %.2f s)\n", g->describe().c_str(), now() - t0);
    bool all = true;
    // Two pairs of host arrays.  Unit r uses pair r mod 2; with --async it is sieved before the
    // unit before it has landed, as in `run --gpu-async`.
    uint8_t* hb[4] = {g->hostAlloc(), g->hostAlloc(), g->hostAlloc(), g->hostAlloc()};
    if (!hb[0] || !hb[1] || !hb[2] || !hb[3]) {
        printf("no memory for the host arrays\n");
        return 1;
    }
    GpuUnit units[2];
    const double tAll = now();
    for (int r = 0; r <= reps; r++) {
        const uint64_t na = lo + span * (uint64_t)r;
        if (r < reps && !g->sieve(na, na + span, units[r & 1], err)) {
            printf("sieve failed: %s\n", err.c_str());
            return 1;
        }
        if (r == 0) {
            if (!g->rows(hb[0], hb[1], units[0], err)) {
                printf("rows failed: %s\n", err.c_str());
                return 1;
            }
            if (!async && !g->landed(units[0], err)) return 1;
            continue;
        }
        // unit r-1: wait for its copy, start the rows of unit r, then check unit r-1
        GpuUnit& u = units[(r - 1) & 1];
        uint8_t* g1 = hb[2 * ((r - 1) & 1)];
        uint8_t* rd = hb[2 * ((r - 1) & 1) + 1];
        const uint64_t a = lo + span * (uint64_t)(r - 1);
        if (!g->landed(u, err)) {
            printf("copy failed: %s\n", err.c_str());
            return 1;
        }
        if (r < reps) {
            if (!g->rows(hb[2 * (r & 1)], hb[2 * (r & 1) + 1], units[r & 1], err)) {
                printf("rows failed: %s\n", err.c_str());
                return 1;
            }
            if (!async && !g->landed(units[r & 1], err)) return 1;
        } else {
            printf("all %d units on the host after %.3f s = %.3f s per unit\n", reps, now() - tAll, (now() - tAll) / reps);
        }
        printf("[%" PRIu64 ", +%" PRIu64 "): %" PRIu64 " primes below hi (first %" PRIu64 "), %" PRIu64 " in the bitmap, %zu gaps >= 512\n"
               "   sieve %.3f  count %.3f  gaps %.3f  second sieve %.3f  dense %.3f  copy %.3f  total %.3f s  = %.3g integers/s\n",
               a, span, u.M, u.first, u.nBitmap, u.exc.size(), u.t_sieve, u.t_count, u.t_extract, u.t_verify, u.t_dense, u.t_copy, u.t_total,
               (double)span / u.t_total);
        fflush(stdout);
        if (!nocheck) {
            double tc = now();
            std::string why = check(u, g1, rd, D, kmax);
            printf("   %s  (reference took %.1f s)\n", why.empty() ? "identical to the CPU reference: first and last prime, M, psum, every gap byte, exceptions, every row-D byte" : ("MISMATCH: " + why).c_str(),
                   now() - tc);
            all = all && why.empty();
        }
    }
    for (uint8_t* x : hb) g->hostFree(x);
    delete g;
    return all ? 0 : 1;
}
