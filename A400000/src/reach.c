// For each n, D(n) = n - (index of the farthest building visible from (n, a(n))).
// Histogram of floor(log2(D)) and the max D seen; uses the simple live-lines method.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef int64_t i64;
typedef struct { i64 i, a, dv, dn; } Line;
static inline i64 ceil_div(i64 x, i64 y) { return x / y + (x % y > 0); }
int main(int argc, char **argv) {
    i64 N = atoll(argv[1]), H = 4000; size_t cap = 1 << 16, L = 0;
    Line *ln = malloc(cap * sizeof(Line)); i64 *lvl = malloc(cap * sizeof(i64)); i64 *hist = calloc(H + 2, sizeof(i64));
    i64 dh[64] = {0}, dhs[64] = {0}; // dhs: same but only for a(n) <= 8
    i64 cum_far[64] = {0};
    for (i64 n = 1; n <= N; n++) {
        size_t w = 0;
        for (size_t k = 0; k < L; k++) { Line l = ln[k]; i64 v = l.a + ceil_div(l.dv * (n - l.i), l.dn); if (v < 0) v = 0; if (v > H) continue; ln[w] = l; lvl[w] = v; w++; hist[v]++; }
        L = w; i64 c = 0, h;
        for (h = 0; h <= H; h++) { c += hist[h]; if (c == h) break; }
        i64 mini = n;
        for (size_t k = 0; k < L; k++) { hist[lvl[k]] = 0; if (lvl[k] <= h && ln[k].i < mini) mini = ln[k].i; }
        for (size_t k = 0; k < L; k++) if (lvl[k] <= h) { Line *l = &ln[k]; i64 dn = n - l->i, dv = h - l->a; if (dv * l->dn > l->dv * dn) { l->dv = dv; l->dn = dn; } }
        if (L == cap) { cap *= 2; ln = realloc(ln, cap * sizeof(Line)); lvl = realloc(lvl, cap * sizeof(i64)); }
        ln[L++] = (Line){n, h, -h, 1};
        if (n > 1) { i64 D = n - mini; int b = 63 - __builtin_clzll(D); dh[b]++; if (h <= 8) dhs[b]++; }
    }
    printf("log2(D) bucket: count (all) | count (a<=8) | fraction of steps with D >= 2^b\n");
    i64 tail = 0; for (int b = 63; b >= 0; b--) { tail += dh[b]; cum_far[b] = tail; }
    for (int b = 0; b < 40; b++) if (dh[b]) printf("  2^%-2d: %10lld | %10lld | %.3g\n", b, (long long)dh[b], (long long)dhs[b], (double)cum_far[b] / (N - 1));
    return 0;
}
