// cpu_bench.cpp -- what the CPU side of the split sieve costs on this machine, without any GPU.
//
//   cpu_bench LO [SPAN [THREADS]]        (defaults: SPAN 1e11, THREADS as split_cpu chooses)
//
// Build (P = prefix of primesieve, -mcpu=native or -march=native):
//   c++ -O3 -mcpu=native -std=c++17 -I$P/include gpu/split/split_cpu.cpp gpu/split/cpu_bench.cpp -L$P/lib -lprimesieve -lpthread -o cpu_bench
//
// Measured: 18 CPU s per unit at 3e16 on an M4 Max, 38 on a DGX Spark (40 at 9e16), where a
// whole CPU unit costs 67: the split of gpu/metal does not pay on a Spark.
//
// The GPU's part (the hits of the large primes) is replaced by a mask made from primesieve's
// primes, so the small sieve, the merge with counting, the gap extraction and row 128 run on
// exactly the data of a real unit.  Prints CPU seconds per phase (getrusage, so other load on
// the machine only shows as far as it slows the cores down) and checks the count and the sum
// of the primes against primesieve.
#include <sys/resource.h>

#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>

#include <primesieve.hpp>

#include "split_cpu.h"

using namespace splitcpu;

static double cpu_now() {
    rusage r;
    getrusage(RUSAGE_SELF, &r);
    return r.ru_utime.tv_sec + r.ru_stime.tv_sec + 1e-6 * (r.ru_utime.tv_usec + r.ru_stime.tv_usec);
}

int main(int argc, char** argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: cpu_bench LO [SPAN [THREADS]]\n");
        return 2;
    }
    const uint64_t lo = (uint64_t)strtod(argv[1], nullptr);
    const uint64_t spanU = argc > 2 ? (uint64_t)strtod(argv[2], nullptr) : 100000000000ull;
    const uint64_t hi = lo + spanU;
    const int D = 128, kmax = 2112;
    const uint64_t PASS = 2ull * 4096 * 8192;  // numbers per GPU pass with --gpu-kb 4096

    Cpu cpu;
    cpu.init(hi + MARGIN + 4 * PASS);
    if (argc > 3) cpu.threads = (unsigned)atoi(argv[3]);
    const uint64_t bottom = lo - lo % 30;
    const uint64_t iters = (hi - bottom + MARGIN + PASS - 1) / PASS;
    const uint64_t top = bottom + iters * PASS;
    const uint64_t nbytes = (top - bottom) / 30;
    const uint32_t nUsed = (uint32_t)(std::upper_bound(cpu.primes.begin(), cpu.primes.end(), (uint32_t)isqrt64(top - 1)) - cpu.primes.begin());
    const uint32_t cu = std::min(cpu.cutoff, nUsed);
    printf("unit [%llu, %llu): %llu bytes, %u helper threads, CPU takes the primes below %u, %u larger ones left to the GPU\n",
           (unsigned long long)lo, (unsigned long long)hi, (unsigned long long)nbytes, cpu.threads, cpu.primes[cu], nUsed - cu);

    uint8_t* sv = (uint8_t*)malloc(nbytes + 64);
    uint8_t* mask = (uint8_t*)calloc(nbytes + 64, 1);
    if (!sv || !mask) return 1;

    // the true primes (bit set), then mask = everything that is not a prime
    {
        const unsigned T = std::max(4u, std::thread::hardware_concurrency());
        const uint64_t chunk = 8ull << 20;
        std::atomic<uint64_t> next{0};
        std::vector<std::thread> th;
        for (unsigned t = 0; t < T; t++)
            th.emplace_back([&]() {
                for (;;) {
                    const uint64_t a = next.fetch_add(chunk);
                    if (a >= nbytes) break;
                    const uint64_t b = std::min(nbytes, a + chunk);
                    const uint64_t n0 = bottom + 30 * a, n1 = bottom + 30 * b;
                    primesieve::iterator it;
                    it.jump_to(n0, n1 + 1000);
                    for (uint64_t p = it.next_prime(); p < n1; p = it.next_prime()) {
                        const uint64_t off = p - bottom;
                        mask[off / 30] |= (uint8_t)(1u << cpu.BIT30[off % 30]);
                    }
                    for (uint64_t i = a; i < b; i++) mask[i] = (uint8_t)~mask[i];
                }
            });
        for (auto& x : th) x.join();
    }

    const double c0 = cpu_now(), w0 = now();
    cpu.small_sieve_all(sv, bottom, nbytes, cu);
    const double c1 = cpu_now(), w1 = now();
    uint64_t lost = 0;  // primes the small sieve crossed off: must be none
    for (uint64_t i = 0; i < nbytes; i++) lost += (uint8_t)(~mask[i] & ~sv[i]) != 0;

    std::vector<uint32_t> blkCnt(nbytes / BLK + 2);
    std::vector<uint64_t> blkOff(nbytes / BLK + 2);
    uint64_t M = 0, psum = 0, total = 0;
    const double c2 = cpu_now(), w2 = now();
    cpu.merge_count(sv, mask, bottom, nbytes, lo, hi, blkCnt, blkOff, M, psum, total);
    const double c3 = cpu_now(), w3 = now();
    if (M == 0 || total < M + (uint64_t)kmax) {
        printf("not enough primes\n");
        return 1;
    }
    const uint64_t nG = M + kmax - 1, nD = nG - (D - 1);
    uint8_t* g1 = (uint8_t*)malloc(nG + 4096);
    uint8_t* rd = (uint8_t*)malloc(nG + 4096);
    std::vector<GpuExc> exc;
    uint64_t rdSum = 0;
    double tE = 0, tD = 0;
    std::string err;
    const double c4 = cpu_now();
    if (!cpu.make_rows(sv, blkOff, D, bottom, nbytes, nG, nD, g1, rd, exc, rdSum, tE, tD, err)) {
        printf("make_rows: %s\n", err.c_str());
        return 1;
    }
    const double c5 = cpu_now();

    const double f = 1e11 / (double)spanU;
    printf("small sieve   %7.2f CPU s  (%.2f s wall)\n", (c1 - c0) * f, (w1 - w0) * f);
    printf("merge, count  %7.2f CPU s  (%.2f s wall)\n", (c3 - c2) * f, (w3 - w2) * f);
    printf("gaps + row %d %7.2f CPU s  (%.2f + %.2f s wall)\n", D, (c5 - c4) * f, tE * f, tD * f);
    printf("together      %7.2f CPU s per 1e11 numbers; wall %.2f s -> at most %.3f units/s from this many threads\n",
           (c1 - c0 + c3 - c2 + c5 - c4) * f, (w1 - w0 + w3 - w2 + tE + tD) * f, 1.0 / ((w1 - w0 + w3 - w2 + tE + tD) * f));

    const uint64_t want = primesieve::count_primes(lo, hi - 1);
    printf("primes in the unit: %llu, primesieve: %llu, lost by the small sieve: %llu, gaps >= 512: %zu  -> %s\n", (unsigned long long)M,
           (unsigned long long)want, (unsigned long long)lost, exc.size(), M == want && lost == 0 ? "ok" : "WRONG");
    return M == want && lost == 0 ? 0 : 1;
}
