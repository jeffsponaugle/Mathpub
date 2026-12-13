// bitmap_test.cu -- checks the bitmap entry points added to CUDASieve (gpu/cudasieve-bitmap.patch)
// against primesieve: the number of clear bits must equal the prime count of the range, and with
// "exact" every clear bit must be a prime and every prime a clear bit.
//
//   bitmap_test                          built-in list of ranges between 2^40 and 2^62
//   bitmap_test BOTTOM ITERS [exact]     one range of ITERS * 2^24 numbers starting at BOTTOM
//   bitmap_test leak N                   N one-shot calls on a small range, watching free memory
//   bitmap_test kb [BOTTOM ...]          speed and correctness of big sieves of 1024..32768 kb
//   bitmap_test buckets [N [SEED]]       the bucket kernel for the large primes (bitmapSetBuckets)
//                                        against CUDASieve's own: N random ranges per configuration
//                                        (default 40) must give the same bits, and the prime count
//   bitmap_test bkspeed [KB] BOTTOM ...  2^33 numbers from each BOTTOM, both kernels: speed, same bits
//
// Build: see gpu/Makefile.

#include <chrono>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include <primesieve.hpp>

#include "CUDASieve/cudasieve.hpp"

static double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

static const uint64_t SPAN = 1ull << 24;  // numbers per big-sieve iteration (default big sieve of 1024 kb)

struct Range {
    uint64_t bottom;
    uint32_t iters;
    bool exact;
    const char* note;
};

static uint64_t popcount_clear(const std::vector<uint32_t>& bm) {
    uint64_t c = 0;
    for (uint32_t w : bm) c += (uint64_t)__builtin_popcount(~w);
    return c;
}

// Every clear bit <-> a prime of [bottom, top).
static bool exact_check(const std::vector<uint32_t>& bm, uint64_t bottom, uint64_t top, std::string& why) {
    std::vector<uint64_t> pr;
    primesieve::generate_primes(bottom, top - 1, &pr);
    size_t k = 0;
    for (size_t w = 0; w < bm.size(); w++) {
        uint32_t m = ~bm[w];
        while (m) {
            int b = __builtin_ctz(m);
            m &= m - 1;
            uint64_t n = bottom + 64 * (uint64_t)w + 2 * (uint64_t)b + 1;
            if (k >= pr.size() || pr[k] != n) {
                char buf[160];
                snprintf(buf, sizeof buf, "bitmap says %" PRIu64 " is prime, primesieve's next prime is %" PRIu64, n,
                         k < pr.size() ? pr[k] : 0);
                why = buf;
                return false;
            }
            k++;
        }
    }
    if (k != pr.size()) {
        char buf[160];
        snprintf(buf, sizeof buf, "bitmap has %zu primes, primesieve %zu (first missing %" PRIu64 ")", k, pr.size(), pr[k]);
        why = buf;
        return false;
    }
    return true;
}

static uint32_t* dev_bitmap(size_t words) {
    uint32_t* d = nullptr;
    if (cudaMalloc(&d, words * sizeof(uint32_t)) != cudaSuccess) {
        fprintf(stderr, "cudaMalloc of %zu words failed\n", words);
        exit(1);
    }
    return d;
}

// One range through the one-shot entry point.  Returns true if everything agrees.
static bool test_range(const Range& r, CudaSieve* persistent, uint32_t chunk, std::vector<uint32_t>* keep = nullptr) {
    const uint64_t top = r.bottom + (uint64_t)r.iters * SPAN;
    const size_t words = (size_t)r.iters * (SPAN / 64);
    uint32_t* d = dev_bitmap(words);
    cudaMemset(d, 0, words * sizeof(uint32_t));
    cudaDeviceSynchronize();
    double t0 = now();
    int rc;
    if (persistent) {
        persistent->bitmapSetChunk(chunk);
        rc = persistent->bitmapSieve(r.bottom, top, d);
    } else {
        rc = CudaSieve::sieveToDeviceBitmap(r.bottom, top, d);
    }
    cudaDeviceSynchronize();
    double t1 = now();
    if (rc != 0) {
        printf("FAIL  [%" PRIu64 ", +%u*2^24): entry point returned %d\n", r.bottom, r.iters, rc);
        cudaFree(d);
        return false;
    }
    std::vector<uint32_t> bm(words);
    cudaMemcpy(bm.data(), d, words * sizeof(uint32_t), cudaMemcpyDeviceToHost);
    cudaFree(d);
    uint64_t got = popcount_clear(bm);
    uint64_t want = primesieve::count_primes(r.bottom, top - 1);
    std::string why;
    bool ok = got == want;
    bool ex = true;
    if (r.exact) ex = exact_check(bm, r.bottom, top, why);
    printf("%s  [%" PRIu64 ", +%u*2^24)  bitmap %" PRIu64 "  primesieve %" PRIu64 "%s  %s chunk %u  %.3f s = %.3g integers/s  %s\n",
           ok && ex ? "ok  " : "FAIL", r.bottom, r.iters, got, want, r.exact ? (ex ? "  bit-exact" : "  NOT bit-exact") : "",
           persistent ? "object" : "one-shot", chunk, t1 - t0, (double)r.iters * (double)SPAN / (t1 - t0), r.note ? r.note : "");
    if (!why.empty()) printf("      %s\n", why.c_str());
    if (keep) keep->swap(bm);
    return ok && ex;
}

int main(int argc, char** argv) {
    if (argc >= 3 && !strcmp(argv[1], "leak")) {
        int n = atoi(argv[2]);
        const uint64_t bottom = 1000000000000000ull;
        const size_t words = SPAN / 64;
        uint32_t* d = dev_bitmap(words);
        size_t fr0 = 0, tot = 0;
        cudaMemGetInfo(&fr0, &tot);
        uint64_t want = primesieve::count_primes(bottom, bottom + SPAN - 1);
        for (int i = 0; i < n; i++) {
            cudaMemset(d, 0, words * sizeof(uint32_t));
            int rc = CudaSieve::sieveToDeviceBitmap(bottom, bottom + SPAN, d);
            if (rc) {
                printf("call %d returned %d\n", i, rc);
                return 1;
            }
            if (i % 100 == 99 || i == n - 1) {
                std::vector<uint32_t> bm(words);
                cudaMemcpy(bm.data(), d, words * sizeof(uint32_t), cudaMemcpyDeviceToHost);
                size_t fr = 0;
                cudaMemGetInfo(&fr, &tot);
                FILE* f = fopen("/proc/self/statm", "r");
                long pages = 0, rss = 0;
                if (f) {
                    if (fscanf(f, "%ld %ld", &pages, &rss) != 2) rss = 0;
                    fclose(f);
                }
                printf("after %5d calls: count %s, free device memory %+.1f MiB vs start, process RSS %.1f MiB\n", i + 1,
                       popcount_clear(bm) == want ? "ok" : "WRONG", ((double)fr - (double)fr0) / 1048576.0,
                       (double)rss * 4096 / 1048576.0);
                fflush(stdout);
            }
        }
        cudaFree(d);
        return 0;
    }
    if (argc >= 2 && !strcmp(argv[1], "kb")) {
        // Speed and correctness for larger big sieves: 2^33 numbers from each BOTTOM given
        // (default: 1e15 and just below 1e16).
        const uint64_t E15 = 1000000000000000ull;
        std::vector<uint64_t> bottoms;
        for (int i = 2; i < argc; i++) bottoms.push_back(strtoull(argv[i], nullptr, 10));
        if (bottoms.empty()) bottoms = {E15, 10 * E15 - (1ull << 33)};
        const int nb = (int)bottoms.size();
        uint64_t top = 0;
        for (uint64_t b : bottoms) top = b + (1ull << 33) > top ? b + (1ull << 33) : top;
        std::vector<uint64_t> want(nb);
        std::vector<std::vector<uint32_t>> ref(nb);
        for (int j = 0; j < nb; j++) want[j] = primesieve::count_primes(bottoms[j], bottoms[j] + (1ull << 33) - 1);
        bool all = true;
        const size_t words = (size_t)(1ull << 33) / 64;
        uint32_t* d = dev_bitmap(words);
        for (uint32_t kb = 1024; kb <= 32768; kb *= 2) {
            CudaSieve* cs = new CudaSieve();
            cs->setBigSieveKB(kb);
            int rc = cs->bitmapInit(top);
            if (rc) {
                printf("FAIL  bitmapInit(kb=%u) returned %d\n", kb, rc);
                return 1;
            }
            cs->bitmapSetChunk(256);
            for (int j = 0; j < nb; j++) {
                double best = 1e9;
                std::vector<uint32_t> bm(words);
                for (int rep = 0; rep < 3; rep++) {
                    cudaMemset(d, 0, words * sizeof(uint32_t));
                    cudaDeviceSynchronize();
                    double t0 = now();
                    rc = cs->bitmapSieve(bottoms[j], bottoms[j] + (1ull << 33), d);
                    cudaDeviceSynchronize();
                    double t1 = now();
                    if (rc) {
                        printf("FAIL  bitmapSieve(kb=%u) returned %d\n", kb, rc);
                        return 1;
                    }
                    best = t1 - t0 < best ? t1 - t0 : best;
                }
                cudaMemcpy(bm.data(), d, words * sizeof(uint32_t), cudaMemcpyDeviceToHost);
                uint64_t got = popcount_clear(bm);
                bool same = true;
                if (kb == 1024) ref[j] = bm;
                else same = bm == ref[j];
                bool ok = got == want[j] && same;
                all = all && ok;
                printf("%s  big sieve %5u kb (span 2^%d)  [%" PRIu64 ", +2^33)  bitmap %" PRIu64 "  primesieve %" PRIu64
                       "  %s  best of 3: %.3f s = %.3g integers/s\n",
                       ok ? "ok  " : "FAIL", kb, 14 + __builtin_ctz(kb), bottoms[j], got, want[j],
                       same ? "same bits as 1024 kb" : "BITS DIFFER", best, (double)(1ull << 33) / best);
                fflush(stdout);
            }
            cs->bitmapRelease();
            delete cs;
        }
        cudaFree(d);
        printf("%s\n", all ? "ALL OK" : "SOME TESTS FAILED");
        return all ? 0 : 1;
    }
    if (argc >= 2 && !strcmp(argv[1], "buckets")) {
        // The bucket kernel against CUDASieve's bigSieveLg: the same ranges through two objects,
        // one of each kind; the bitmaps must be equal bit for bit and hold primesieve's count.
        const int N = argc > 2 ? atoi(argv[2]) : 40;
        uint64_t seed = argc > 3 ? strtoull(argv[3], nullptr, 10) : 20261206ull;
        auto rnd = [&seed]() {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            return seed;
        };
        struct Cfg {
            uint32_t kb;
            uint64_t maxTop;
            const char* note;
            uint32_t small;  // primes for bigSieveSm
        };
        const uint64_t E13 = 10000000000000ull;
        const std::vector<Cfg> cfgs = {
            {1024, 2 * E13, "few primes for the buckets", 65536},  {1024, 100 * E13, "1e15", 8192},
            {2048, 3000 * E13, "3e16", 16384},                     {4096, 1000 * E13, "1e16", 4096},
            {4096, 3000 * E13, "3e16", 8192},                      {4096, 3000 * E13, "3e16", 65536},
            {4096, 10000 * E13 + (1ull << 34), "1e17", 8192},      {4096, 10000 * E13 + (1ull << 34), "1e17", 1024},
            {8192, 10000 * E13 + (1ull << 34), "1e17", 32768},     {16384, 1ull << 62, "2^62", 8192},
            {4096, 40000 * E13, "4e17: 64 buckets", 8192},
        };
        bool all = true;
        uint64_t ranges = 0, numbers = 0;
        {   // where the buckets cannot be used, bitmapInit must say so
            CudaSieve* cs = new CudaSieve();
            cs->setBigSieveKB(1024);
            cs->bitmapSetBuckets(true);
            const int rc = cs->bitmapInit(10000 * E13);
            const bool ok = rc == 0 && !cs->bitmapBucketsOn();
            printf("%s  bitmapInit with buckets asked for, 1024 kb, up to 1e17: returned %d, buckets %s (off expected: more than 64 needed)\n",
                   ok ? "ok  " : "FAIL", rc, cs->bitmapBucketsOn() ? "on" : "off");
            all = all && ok;
            if (rc == 0) {  // and it must still sieve
                cs->bitmapRelease();
                delete cs;
                all = test_range(Range{10000 * E13 - (1ull << 28), 16, true, "up to exactly 1e17, 1024 kb"}, nullptr, 1) && all;
            } else {
                cs->bitmapRelease();
                delete cs;
            }
        }
        for (const Cfg& c : cfgs) {
            // One object after the other, as gilbreath_gpu.cu does for its second sieve: two objects
            // that are both constructed before either is set up do not work in CUDASieve (the second
            // bitmapInit then ends with an illegal memory access, with or without buckets).
            CudaSieve* ref = new CudaSieve();
            ref->setBigSieveKB(c.kb);
            int rc = ref->bitmapInit(c.maxTop);
            CudaSieve* bk = new CudaSieve();
            bk->setBigSieveKB(c.kb);
            bk->bitmapSetBuckets(true);
            bk->bitmapSetSmallPrimes(c.small);
            int rc2 = bk->bitmapInit(c.maxTop);
            if (rc || rc2) {
                printf("FAIL  bitmapInit(kb=%u, top=%" PRIu64 ") returned %d and %d (%s)\n", c.kb, c.maxTop, rc, rc2,
                       cudaGetErrorString(cudaGetLastError()));
                return 1;
            }
            const uint64_t span = ref->bitmapSpan();
            printf("-- %u kb up to %.4g (%s): %zu sieving primes, buckets %s", c.kb, (double)c.maxTop, c.note, bk->bitmapSievingPrimes().size(),
                   bk->bitmapBucketsOn() ? "on" : "off");
            if (bk->bitmapBucketsOn())
                printf(", %u of %u entries, from prime %u on; block sieve with %u primes", bk->bitmapBucketCount(), bk->bitmapBucketCap(),
                       bk->bitmapSievingPrimes()[bk->bitmapBucketFirst()], bk->bitmapSmallPrimes());
            printf("\n");
            const uint32_t maxIt = 700u * 4096u / (c.kb > 4096 ? c.kb : 4096u);  // at most 4.7e10 numbers
            const size_t maxWords = (size_t)maxIt * (span / 64);
            uint32_t* d = dev_bitmap(maxWords);
            std::vector<uint32_t> a, b;
            int bad = 0;
            double tRef = 0, tBk = 0;
            for (int t = 0; t < N && bad < 5; t++) {
                // length: mostly short, some long enough to go round the ring of buckets many times
                uint32_t iters = 1 + (uint32_t)(rnd() % 12);
                if (t % 8 == 3) iters = 70 + (uint32_t)(rnd() % (maxIt - 70));
                if (t == 5) iters = maxIt;
                // height: mostly near the top (all primes in use), some anywhere, some just above 2^40
                uint64_t bottom;
                const uint64_t room = c.maxTop - (uint64_t)iters * span - (1ull << 40);
                const int kind = (int)(rnd() % 8);
                if (t == 0) bottom = c.maxTop - (uint64_t)iters * span;  // up to exactly maxTop
                else if (t == 1) bottom = 1ull << 40;
                else if (kind < 4) bottom = c.maxTop - (uint64_t)iters * span - rnd() % (room / 64 + 1);
                else if (kind < 7) bottom = (1ull << 40) + rnd() % (room + 1);
                else bottom = (1ull << 40) + rnd() % (1ull << 44) % (room + 1);
                bottom &= ~63ull;
                const uint64_t top = bottom + (uint64_t)iters * span;
                const size_t words = (size_t)iters * (span / 64);
                static const uint32_t chunks[] = {1, 8, 64, 256};
                ref->bitmapSetChunk(chunks[rnd() % 4]);
                bk->bitmapSetChunk(chunks[rnd() % 4]);
                a.resize(words);
                b.resize(words);
                cudaMemset(d, 0, words * sizeof(uint32_t));
                cudaDeviceSynchronize();
                double t0 = now();
                rc = ref->bitmapSieve(bottom, top, d);
                cudaDeviceSynchronize();
                tRef += now() - t0;
                cudaMemcpy(a.data(), d, words * sizeof(uint32_t), cudaMemcpyDeviceToHost);
                cudaMemset(d, 0, words * sizeof(uint32_t));
                cudaDeviceSynchronize();
                t0 = now();
                rc2 = bk->bitmapSieve(bottom, top, d);
                cudaDeviceSynchronize();
                tBk += now() - t0;
                cudaMemcpy(b.data(), d, words * sizeof(uint32_t), cudaMemcpyDeviceToHost);
                const uint64_t got = popcount_clear(b);
                const uint64_t want = primesieve::count_primes(bottom, top - 1);
                const bool ok = rc == 0 && rc2 == 0 && a == b && got == want;
                ranges++;
                numbers += top - bottom;
                if (!ok) {
                    bad++;
                    all = false;
                    size_t w = 0;
                    while (w < words && a[w] == b[w]) w++;
                    printf("FAIL  [%" PRIu64 ", +%u iterations): return codes %d %d, primes %" PRIu64 " (primesieve %" PRIu64 "), bitmaps %s",
                           bottom, iters, rc, rc2, got, want, a == b ? "equal" : "DIFFER");
                    if (w < words) printf(" first at word %zu (%08x vs %08x), number %" PRIu64, w, a[w], b[w], bottom + 64 * (uint64_t)w);
                    printf("\n");
                }
            }
            printf("%s  %d ranges, time in CUDASieve's kernel path %.2f s, with buckets %.2f s\n", bad ? "FAIL" : "ok  ", N, tRef, tBk);
            fflush(stdout);
            cudaFree(d);
            ref->bitmapRelease();
            bk->bitmapRelease();
            delete ref;
            delete bk;
        }
        printf("%" PRIu64 " ranges, %.3g numbers\n%s\n", ranges, (double)numbers, all ? "ALL OK" : "SOME TESTS FAILED");
        return all ? 0 : 1;
    }
    if (argc >= 3 && !strcmp(argv[1], "bkspeed")) {
        int first = 2;
        uint32_t kb = 4096;
        if (strlen(argv[2]) <= 5) {
            kb = (uint32_t)atoi(argv[2]);
            first = 3;
        }
        std::vector<uint64_t> bottoms;
        for (int i = first; i < argc; i++) bottoms.push_back(strtoull(argv[i], nullptr, 10) & ~63ull);
        if (bottoms.empty()) return 2;
        uint64_t top = 0;
        const uint64_t LEN = 1ull << 33;
        for (uint64_t b : bottoms) top = b + LEN > top ? b + LEN : top;
        const size_t words = (size_t)LEN / 64;
        uint32_t* d = dev_bitmap(words);
        bool all = true;
        std::vector<std::vector<uint32_t>> ref(bottoms.size());
        static const uint32_t smalls[] = {65536, 32768, 16384, 8192, 4096, 2048};
        for (int mode = 0; mode < 7; mode++) {
            CudaSieve* cs = new CudaSieve();
            cs->setBigSieveKB(kb);
            cs->bitmapSetBuckets(mode >= 1);
            if (mode >= 1) cs->bitmapSetSmallPrimes(smalls[mode - 1]);
            int rc = cs->bitmapInit(top);
            if (rc) {
                printf("FAIL  bitmapInit returned %d\n", rc);
                return 1;
            }
            cs->bitmapSetChunk(256);
            for (size_t j = 0; j < bottoms.size(); j++) {
                double best = 1e9;
                for (int rep = 0; rep < 3; rep++) {
                    cudaMemset(d, 0, words * sizeof(uint32_t));
                    cudaDeviceSynchronize();
                    const double t0 = now();
                    rc = cs->bitmapSieve(bottoms[j], bottoms[j] + LEN, d);
                    cudaDeviceSynchronize();
                    const double t1 = now();
                    if (rc) {
                        printf("FAIL  bitmapSieve returned %d\n", rc);
                        return 1;
                    }
                    best = t1 - t0 < best ? t1 - t0 : best;
                }
                std::vector<uint32_t> bm(words);
                cudaMemcpy(bm.data(), d, words * sizeof(uint32_t), cudaMemcpyDeviceToHost);
                bool same = true;
                if (mode == 0) ref[j] = bm;
                else same = bm == ref[j];
                all = all && same;
                char what[40];
                if (mode) snprintf(what, sizeof what, "buckets, %u small", smalls[mode - 1]);
                else snprintf(what, sizeof what, "scan");
                printf("%s  %-20s %u kb  [%" PRIu64 ", +2^33)  primes %" PRIu64 "  %s  best of 3: %.3f s = %.3f s per 1e11 = %.3g integers/s\n",
                       same ? "ok  " : "FAIL", what, kb, bottoms[j], popcount_clear(bm),
                       mode ? (same ? "same bits" : "BITS DIFFER") : "reference", best, best * 1e11 / (double)LEN, (double)LEN / best);
                fflush(stdout);
            }
            cs->bitmapRelease();
            delete cs;
        }
        cudaFree(d);
        printf("%s\n", all ? "ALL OK" : "SOME TESTS FAILED");
        return all ? 0 : 1;
    }
    if (argc >= 3) {
        Range r{strtoull(argv[1], nullptr, 10), (uint32_t)atoi(argv[2]), argc > 3 && !strcmp(argv[3], "exact"), "command line"};
        return test_range(r, nullptr, 1) ? 0 : 1;
    }

    const uint64_t E15 = 1000000000000000ull;
    const uint64_t p1 = 99999989ull;                 // prime; p1^2 = 9999997800000121 is just below 1e16
    const uint64_t sq = (p1 * p1 - (1ull << 23)) & ~63ull;
    std::vector<Range> tests = {
        {1ull << 40, 16, true, "bottom of the big sieve"},
        {1346294310720ull, 4, true, "gap of 582 after 1346294310749"},
        {E15, 64, true, "1e15"},
        {E15, 256, false, "1e15, 2^32 numbers"},
        {1693182318746368ull - (1ull << 24), 4, true, "gap of 1132 after 1693182318746371"},
        {2500000000000000ull, 256, false, "2.5e15"},
        {5 * E15, 256, false, "5e15"},
        {5 * E15 + 123456789ull * 64, 16, true, "5e15 + offset"},
        {7500000000000000ull, 256, false, "7.5e15"},
        {10 * E15 - (1ull << 32), 256, false, "up to exactly 1e16"},
        {10 * E15 - (1ull << 28), 16, true, "up to exactly 1e16"},
        {sq, 1, true, "contains 99999989^2 (largest sieving prime needed)"},
        {100 * E15 - (1ull << 28), 16, true, "up to exactly 1e17"},
        {(1ull << 62), 8, true, "2^62"},
    };
    bool all = true;
    printf("-- one-shot entry point CudaSieve::sieveToDeviceBitmap\n");
    for (const Range& r : tests) all = test_range(r, nullptr, 1) && all;

    printf("-- one object for many ranges (bitmapInit to 1e16 + 2^32, ranges in arbitrary order), chunk sizes\n");
    CudaSieve* cs = new CudaSieve();
    int rc = cs->bitmapInit(10 * E15 + (1ull << 32));
    if (rc) {
        printf("FAIL  bitmapInit returned %d\n", rc);
        return 1;
    }
    {   // the list of sieving primes itself
        std::vector<uint32_t> ref;
        primesieve::generate_primes(38, (uint64_t)cs->bitmapSievingPrimes().back(), &ref);
        bool same = ref == cs->bitmapSievingPrimes();
        printf("%s  sieving primes: %zu in (37, %u], primesieve has %zu in the same interval\n", same ? "ok  " : "FAIL",
               cs->bitmapSievingPrimes().size(), cs->bitmapSievingPrimes().back(), ref.size());
        all = all && same;
    }
    std::vector<Range> t2 = {
        {9 * E15, 64, true, ""},  {E15, 64, true, ""},        {2 * E15 + 6400, 64, true, ""},
        {10 * E15, 64, true, ""}, {(1ull << 40), 64, true, ""}, {sq, 1, true, "99999989^2"},
    };
    for (const Range& r : t2) {
        std::vector<uint32_t> ref;
        all = test_range(r, cs, 1, &ref) && all;
        static const uint32_t chunks[] = {8, 64, 256};
        for (uint32_t c : chunks) {
            std::vector<uint32_t> bm;
            Range q = r;
            q.exact = false;
            all = test_range(q, cs, c, &bm) && all;
            if (bm != ref) {
                printf("FAIL  chunk %u gives a different bitmap than chunk 1\n", c);
                all = false;
            }
        }
    }
    {   // speed at production size: 512 iterations = 2^33 numbers
        static const uint32_t chunks[] = {1, 16, 64, 256};
        static const uint64_t bottoms[] = {E15, 10 * E15 - (1ull << 33)};
        for (uint64_t b : bottoms)
            for (uint32_t c : chunks) all = test_range(Range{b, 512, false, "speed"}, cs, c) && all;
    }
    cs->bitmapRelease();
    delete cs;
    printf("%s\n", all ? "ALL OK" : "SOME TESTS FAILED");
    return all ? 0 : 1;
}
