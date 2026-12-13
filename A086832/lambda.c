/*
 * lambda.c -- largest eigenvalue lambda_k of the row transfer matrix of width k (A220614),
 * by power iteration in double precision with the same cell-by-cell update as a086832.c.
 * Prints k, lambda_k and the change of the last estimate (convergence check).
 * The growth constant of A086832 is lim lambda_{k+1}/lambda_k = lim a(n)^(1/n^2).
 *
 * Build: clang -O3 -mcpu=native -Xpreprocessor -fopenmp -I/opt/homebrew/opt/libomp/include \
 *          -L/opt/homebrew/opt/libomp/lib -lomp -o lambda lambda.c -lm
 * Usage: lambda k rows
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s k rows\n", argv[0]);
        return 1;
    }
    const int k = atoi(argv[1]), R = atoi(argv[2]);
    const uint64_t NS = 1ULL << k;
    double *v = calloc(NS, sizeof(double));
    v[0] = 1;
    double lam = 0, prev = 0;
    for (int r = 0; r < R; r++) {
        for (int j = 0; j < k; j++) {
            const uint64_t B = 1ULL << j;
            const int last = j == k - 1;
#pragma omp parallel for schedule(static)
            for (uint64_t b = 0; b < NS; b++) {
                if (b & B)
                    continue;
                const double x = v[b], y = v[b | B];
                const int p = __builtin_parityll(b);
                if (!last) {
                    v[b] = p ? y : x + y;
                    v[b | B] = x;
                } else {
                    v[b] = p ? 0 : x + y;
                    v[b | B] = p ? x : 0;
                }
            }
        }
        double s = 0;
#pragma omp parallel for reduction(+ : s)
        for (uint64_t b = 0; b < NS; b++)
            s += v[b];
#pragma omp parallel for
        for (uint64_t b = 0; b < NS; b++)
            v[b] /= s;
        prev = lam;
        lam = s; /* growth of the l1 norm over this row (the previous row ended with norm 1) */
    }
    printf("%d %.15f %.3e\n", k, lam, fabs(lam - prev) / lam);
    free(v);
    return 0;
}
