#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
#include <primesieve.h>
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
int main(int argc, char **argv) {
    double N = argc > 1 ? strtod(argv[1], NULL) : 1e12;
    uint64_t CH = 1ull << 30, hi = ((uint64_t)N / CH) * CH, lo = hi - CH;
    primesieve_set_num_threads(1);
    double t = now();
    primesieve_iterator it; primesieve_init(&it); primesieve_jump_to(&it, lo, hi);
    uint64_t c = 0, s = 0, p;
    while ((p = primesieve_next_prime(&it)) < hi) { c++; s += p; }
    primesieve_free_iterator(&it);
    double ti = now() - t;
    printf("primesieve iterator, chunk [%.4g, %.4g): %llu primes in %.2f s (%.1f ns/prime)  [checksum %llu]\n",
           (double)lo, (double)hi, (unsigned long long)c, ti, 1e9 * ti / c, (unsigned long long)s);
    return 0;
}
