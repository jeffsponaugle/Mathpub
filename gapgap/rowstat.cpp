// rowstat LO COUNT: for COUNT consecutive primes from LO, the fraction of entries of the
// half-gap triangle that are still >= 2 in selected rows, and how clustered they are.
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <primesieve.hpp>
int main(int argc, char** argv) {
    if (argc != 3) {
        fprintf(stderr, "usage: rowstat LO COUNT\n");
        return 2;
    }
    uint64_t lo = strtoull(argv[1], nullptr, 10);
    size_t n = (size_t)strtoull(argv[2], nullptr, 10);
    primesieve::iterator it(lo);
    std::vector<int32_t> h(n);
    uint64_t prev = it.next_prime();
    int32_t mx = 0;
    double sum = 0;
    for (size_t i = 0; i < n; i++) {
        uint64_t q = it.next_prime();
        h[i] = (int32_t)((q - prev) / 2);
        if (h[i] > mx) mx = h[i];
        sum += h[i];
        prev = q;
    }
    printf("%zu primes from %" PRIu64 ", mean gap %.2f, largest gap %d\n", n, lo, 2 * sum / n, 2 * mx);
    static const int rows[] = {1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024};
    printf("  row   entries >= 2   16-blocks with one   64-blocks with one   largest entry   entries == 1\n");
    int k = 1;
    size_t len = n;
    for (int target : rows) {
        while (k < target) {
            for (size_t i = 0; i + 1 < len; i++) h[i] = abs(h[i] - h[i + 1]);
            len--;
            k++;
        }
        size_t bad = 0, b16 = 0, b64 = 0, ones = 0;
        int32_t big = 0;
        for (size_t i = 0; i + 64 <= len; i += 64) {
            bool any64 = false;
            for (size_t j = 0; j < 64; j += 16) {
                bool any16 = false;
                for (size_t t = 0; t < 16; t++) {
                    int32_t v = h[i + j + t];
                    if (v >= 2) { bad++; any16 = true; }
                    if (v == 1) ones++;
                    if (v > big) big = v;
                }
                b16 += any16;
                any64 |= any16;
            }
            b64 += any64;
        }
        size_t m = len / 64 * 64;
        printf("%5d   %9.4f%%   %14.3f%%   %14.3f%%   %10d   %9.2f%%\n", target, 100.0 * bad / m, 100.0 * b16 / (m / 16), 100.0 * b64 / (m / 64),
               2 * big, 100.0 * ones / m);
    }
    return 0;
}
