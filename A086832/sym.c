/*
 * sym.c -- symmetric tilings for A086832 (0/1 matrices with only even runs of 1's in rows and
 * columns), modulo p:
 *   V   : invariant under the left-right mirror.  The right half is the mirror image of the left
 *         half (k = n/2 columns): for odd n the middle column is 0 (fixed right border of the half),
 *         for even n a row run may cross the middle line (free right border).
 *   D   : invariant under transposition.  Row i is decided at step i (M[j][i] = M[i][j]); the state
 *         holds, for every later row j, the parity of the trailing run of its known prefix.
 *   R90 : invariant under the quarter turn.  Corner region of k rows and w = n - k columns (the
 *         centre tile of odd n must be bbbb); the rows whose run crosses the right edge must equal
 *         the columns whose run crosses the bottom edge.
 * The half-turn count is a086832 with A086832_SYM=r180.
 *
 * All three use the cell rule (N, W) -> (S, E) of a086832.c, as a butterfly on two index bits:
 *     [0,0] -> [0,0] + [1,1] ... new[0,0] = old[0,0] + old[1,1], new[1,1] = old[0,0],
 *                                new[0,1] = old[1,0],           new[1,0] = old[0,1].
 *
 * Usage: sym V|D|R90 n p1 [p2 ...]      (moduli < 2^31)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <omp.h>

typedef uint32_t E;
static E P;

static inline E addm(E a, E b)
{
    E s = a + b;
    return s >= P ? s - P : s;
}

static void butterfly(E *v, uint64_t size, int bx, int by)
{
    const uint64_t X = 1ULL << bx, Y = 1ULL << by;
#pragma omp parallel for schedule(static)
    for (uint64_t b = 0; b < size; b++) {
        if (b & (X | Y))
            continue;
        const E o00 = v[b], o01 = v[b | Y], o10 = v[b | X], o11 = v[b | X | Y];
        v[b] = addm(o00, o11);
        v[b | X | Y] = o00;
        v[b | Y] = o10;
        v[b | X] = o01;
    }
}

static E *zalloc(uint64_t count)
{
    E *v = calloc(count, sizeof(E));
    if (!v) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
    return v;
}

static E count_V(int n)
{
    const int k = n / 2;
    if (k == 0)
        return 1 % P;
    const uint64_t S = 1ULL << k, size = S << 1; /* bit k = carry */
    E *v = zalloc(size);
    v[0] = 1 % P;
    for (int r = 0; r < n; r++) {
        for (int j = 0; j < k; j++)
            butterfly(v, size, j, k);
        for (uint64_t s = 0; s < S; s++) { /* end of the half row */
            if (n % 2 == 0)
                v[s] = addm(v[s], v[s | S]); /* even n: the run may continue in the mirror image */
            v[s | S] = 0;                    /* odd n: the middle column is 0 */
        }
    }
    E r = v[0];
    free(v);
    return r;
}

static E count_D(int n)
{
    E *v = zalloc(1ULL << n), *w = zalloc(n > 1 ? 1ULL << (n - 1) : 1);
    v[0] = 1 % P; /* bit t: parity of the trailing run of row i+t's prefix */
    for (int i = 0; i < n; i++) {
        const int m = n - i;
        const uint64_t size = 1ULL << m, half = size >> 1;
        /* diagonal cell: bit 0 changes meaning from p_i to the row carry q */
#pragma omp parallel for schedule(static)
        for (uint64_t r = 0; r < half; r++) {
            const E a0 = v[2 * r], a1 = v[2 * r + 1];
            v[2 * r] = addm(a0, a1);
            v[2 * r + 1] = a0;
        }
        for (int t = 1; t < m; t++) /* cells (i, j), j = i + t */
            butterfly(v, size, 0, t);
        /* the row ends with an even run (q = 0); drop bit 0 */
#pragma omp parallel for schedule(static)
        for (uint64_t r = 0; r < half; r++)
            w[r] = v[2 * r];
        E *x = v;
        v = w;
        w = x;
    }
    E r = v[0];
    free(v);
    free(w);
    return r;
}

static E count_R90(int n)
{
    const int k = n / 2, wd = n - k; /* corner region: k rows, wd columns */
    if (k == 0)
        return 1 % P;
    const uint64_t full = 1ULL << (wd + k);
    E *v = zalloc(full);
    v[0] = 1 % P; /* bits 0..wd-1: column states; bits wd..: right-edge crossings of rows 0..i-1 */
    for (int i = 0; i < k; i++) {
        const int hb = wd + i; /* carry of row i; at the end of the row it is that row's crossing */
        const uint64_t size = 1ULL << (hb + 1);
        for (int j = 0; j < wd; j++)
            butterfly(v, size, j, hb);
    }
    uint64_t tot = 0;
    for (uint64_t s = 0; s < (1ULL << k); s++) /* odd n: the centre-adjacent column crossing is 0 */
        tot += v[s | (s << wd)];
    free(v);
    return (E)(tot % P);
}

int main(int argc, char **argv)
{
    if (argc < 4) {
        fprintf(stderr, "usage: %s V|D|R90 n p1 [p2 ...]\n", argv[0]);
        return 1;
    }
    const char *what = argv[1];
    const int n = atoi(argv[2]);
    for (int ai = 3; ai < argc; ai++) {
        const unsigned long long pp = strtoull(argv[ai], NULL, 10);
        if (pp < 2 || pp >= (1ULL << 31)) {
            fprintf(stderr, "modulus out of range\n");
            return 1;
        }
        P = (E)pp;
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        E r = !strcmp(what, "V") ? count_V(n) : !strcmp(what, "D") ? count_D(n) : count_R90(n);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        printf("%s %d %llu %u %.2f\n", what, n, pp, r, (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec));
        fflush(stdout);
    }
    return 0;
}
