/*
 * a402487.c -- b-file generator for OEIS A402487.
 *
 * A402487(n): total number of prime leaves in the binary partition tree of n,
 * where each composite node k is split into floor(k/2) and ceiling(k/2).
 *
 *   a(p) = 1                               for p prime,
 *   a(n) = a(floor(n/2)) + a(ceil(n/2))    for n composite.
 *
 * For composite n >= 4 both halves are >= 2 and < n, so the table can be
 * filled bottom-up after a sieve of Eratosthenes.  a(n) <= n/2 (every leaf
 * is >= 2 and the leaves sum to n), so 32-bit values suffice for n < 2^33.
 *
 * Usage:  a402487 N [start]   prints "n a(n)" for start <= n <= N
 *         (start defaults to 2, the offset of the sequence).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s N [start]\n", argv[0]);
        return 1;
    }
    long N = atol(argv[1]);
    long start = argc > 2 ? atol(argv[2]) : 2;
    if (N < 2 || start < 2 || N > 8000000000L) {
        fprintf(stderr, "need 2 <= start, 2 <= N <= 8e9\n");
        return 1;
    }

    uint8_t *composite = calloc((size_t)N + 1, 1);
    uint32_t *a = malloc(((size_t)N + 1) * sizeof *a);
    if (!composite || !a) {
        fprintf(stderr, "out of memory\n");
        return 1;
    }

    for (long i = 2; i * i <= N; i++)
        if (!composite[i])
            for (long j = i * i; j <= N; j += i)
                composite[j] = 1;

    a[0] = a[1] = 0; /* never used */
    for (long n = 2; n <= N; n++)
        a[n] = composite[n] ? a[n >> 1] + a[(n + 1) >> 1] : 1;

    for (long n = start; n <= N; n++)
        printf("%ld %u\n", n, a[n]);

    free(a);
    free(composite);
    return 0;
}
