/*
 * walkpts.c -- sample the rule-d prime walk for plotting.
 * Every n moves n units; a prime n first turns 90 degrees clockwise.
 * Writes every K-th run corner (step n, x, y as u64/double/double) to OUT,
 * the final position, and prints the exact state after each probe step m
 * (position after step m, and the heading count = primes <= m mod 4).
 * Build: gcc -O3 -march=native walkpts.c -lprimesieve -o walkpts   (macOS: add -I/-L for homebrew)
 * Usage: ./walkpts N K OUT [probe_m ...]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <primesieve.h>

typedef __int128 i128;
typedef uint64_t u64;
static const int UX[4] = {0, 1, 0, -1}, UY[4] = {1, 0, -1, 0};

static const char *s128(i128 v, char *buf) {
    char tmp[48]; int i = 0, neg = v < 0;
    unsigned __int128 u = neg ? -(unsigned __int128)v : (unsigned __int128)v;
    do { tmp[i++] = '0' + (int)(u % 10); u /= 10; } while (u);
    int j = 0; if (neg) buf[j++] = '-';
    while (i) buf[j++] = tmp[--i];
    buf[j] = 0; return buf;
}
static FILE *out; static u64 nrec;
static void rec(u64 n, i128 x, i128 y) {
    double d[2] = {(double)x, (double)y};
    fwrite(&n, 8, 1, out); fwrite(d, 8, 2, out); nrec++;
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s N K OUT [probe ...]\n", argv[0]); return 1; }
    u64 N = (u64)strtod(argv[1], NULL), K = strtoull(argv[2], NULL, 10);
    int np = argc - 4; u64 *probe = malloc(sizeof(u64) * (np + 1));
    for (int i = 0; i < np; i++) probe[i] = (u64)strtod(argv[4 + i], NULL);
    out = fopen(argv[3], "wb");
    i128 X = 0, Y = 0; int H = 0; u64 n0 = 1, runs = 0;
    rec(0, 0, 0);
    primesieve_iterator it; primesieve_init(&it); primesieve_jump_to(&it, 2, N + 1);
    for (;;) {
        u64 p = primesieve_next_prime(&it);
        u64 b = p - 1 < N ? p - 1 : N;                 /* run of steps n0..b, heading H */
        for (int i = 0; i < np; i++) if (probe[i] >= n0 && probe[i] <= b) {
            u64 m = probe[i];
            i128 d = (i128)(m - n0 + 1) * (i128)(n0 + m) / 2;
            char bx[48], by[48];
            printf("probe %llu: x %s y %s heading_count %d\n", (unsigned long long)m,
                   s128(X + UX[H] * d, bx), s128(Y + UY[H] * d, by), H);
        }
        if (b >= n0) {
            i128 L = (i128)(b - n0 + 1) * (i128)(n0 + b) / 2;
            X += UX[H] * L; Y += UY[H] * L;
        }
        if (++runs % K == 0) rec(b, X, Y);
        if (p > N) break;
        H = (H + 1) & 3; n0 = p;
    }
    rec(N, X, Y);
    char bx[48], by[48];
    printf("end after step %llu: x %s y %s, %llu runs, %llu records\n", (unsigned long long)N,
           s128(X, bx), s128(Y, by), (unsigned long long)runs, (unsigned long long)nrec);
    fclose(out);
    return 0;
}
