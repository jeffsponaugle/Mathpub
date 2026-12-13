/*
 * records_brute.c -- brute-force records of OEIS A402487 for 2 <= n <= N.
 *
 * Computes a(n) for every n <= N and prints "n a(n)" whenever
 * a(n) > a(m) for all 2 <= m < n.
 *
 * Only odd n are stored, using a(2m) = 2 a(m) for m >= 2 (2m is composite
 * and splits into m, m), so a(2^v * o) = 2^v a(o) for odd o >= 3 and
 * a(2^v) = 2^(v-1).  Memory is about 2N bytes.
 *
 * Usage:  records_brute N      (2 <= N <= 2^33)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static uint32_t *A;    /* A[i] = a(2i+1) */
static uint64_t *comp; /* bit i set <=> 2i+1 is composite */

static inline uint64_t aval(uint64_t n) /* n >= 2 */
{
    int v = __builtin_ctzll(n);
    uint64_t o = n >> v;
    if (o == 1)
        return 1ULL << (v - 1);
    return (uint64_t)A[o >> 1] << v;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s N\n", argv[0]);
        return 1;
    }
    uint64_t N = strtoull(argv[1], NULL, 0);
    if (N < 2 || N > (1ULL << 33)) {
        fprintf(stderr, "need 2 <= N <= 2^33\n");
        return 1;
    }
    uint64_t H = (N - 1) / 2 + 1; /* odd 2i+1 <= N  <=>  i < H */

    comp = calloc(H / 64 + 1, sizeof *comp);
    A = malloc(H * sizeof *A);
    if (!comp || !A) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    for (uint64_t i = 1;; i++) { /* sieve odd composites */
        uint64_t p = 2 * i + 1;
        if (p * p > N)
            break;
        if (comp[i >> 6] >> (i & 63) & 1)
            continue;
        for (uint64_t j = (p * p) >> 1; j < H; j += p)
            comp[j >> 6] |= 1ULL << (j & 63);
    }

    for (uint64_t i = 1; i < H; i++) { /* odd n = 2i+1 >= 3, increasing */
        uint64_t n = 2 * i + 1;
        A[i] = (comp[i >> 6] >> (i & 63) & 1)
                   ? (uint32_t)(aval(n >> 1) + aval((n >> 1) + 1))
                   : 1;
    }

    uint64_t best = 0;
    for (uint64_t n = 2; n <= N; n++) {
        uint64_t v = aval(n);
        if (v > best) {
            best = v;
            printf("%llu %llu\n", (unsigned long long)n, (unsigned long long)v);
        }
    }
    free(A);
    free(comp);
    return 0;
}
