// edges.c -- the natural visibility graph of the first N terms of A400000: one edge (i, n) for every earlier
// building i visible from the top of building n (collinear counts as visible).  Plain sight-line method:
// every live line is evaluated at every step; rising lines above CAP can never be seen again and are dropped.
// usage: edges N out.bin   (int32 pairs i, n; checks a(n) against first1M.u16 if given as argv[3])
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef int64_t i64;
#define CAP 4096
typedef struct { i64 i, a, dv, dn; } L;
static i64 cdiv(i64 x, i64 y) { i64 q = x / y; return q + ((x % y) > 0); }
int main(int argc, char **argv) {
    i64 N = atoll(argv[1]); FILE *o = fopen(argv[2], "wb");
    uint16_t *ref = NULL; if (argc > 3) { FILE *r = fopen(argv[3], "rb"); ref = malloc(2 * 1000000); if (fread(ref, 2, 1000000, r) != 1000000) return 2; fclose(r); }
    L *ln = malloc(sizeof(L) * (N + 1)); i64 nl = 0; i64 *lev = malloc(sizeof(i64) * (N + 1)); i64 cnt[CAP + 2], E = 0, sum = 0;
    for (i64 n = 1; n <= N; n++) {
        for (int h = 0; h <= CAP + 1; h++) cnt[h] = 0;
        i64 w = 0;
        for (i64 k = 0; k < nl; k++) {
            i64 v = ln[k].a + cdiv(ln[k].dv * (n - ln[k].i), ln[k].dn); if (v < 0) v = 0;
            if (v > CAP && ln[k].dv >= 0) continue;                 // rising above the cap: never visible again
            ln[w] = ln[k]; lev[w] = v; w++; cnt[v > CAP ? CAP + 1 : v]++;
        }
        nl = w;
        i64 c = 0, h;
        for (h = 0; h <= CAP; h++) { c += cnt[h]; if (c <= h) break; }
        if (h > CAP) { fprintf(stderr, "cap exceeded at n=%lld\n", (long long)n); return 2; }
        if (ref && n <= 1000000 && ref[n - 1] != h) { fprintf(stderr, "mismatch at n=%lld: %lld vs %d\n", (long long)n, (long long)h, ref[n - 1]); return 2; }
        sum += h;
        for (i64 k = 0; k < nl; k++) if (lev[k] <= h) {             // visible: an edge, and the line pivots through (n, h)
            int32_t e[2] = {(int32_t)ln[k].i, (int32_t)n}; fwrite(e, 4, 2, o); E++;
            ln[k].dv = h - ln[k].a; ln[k].dn = n - ln[k].i;
        }
        ln[nl++] = (L){n, h, -h, 1};                                // the new building: seen from the ground next door
    }
    fclose(o);
    fprintf(stderr, "N=%lld edges=%lld sum=%lld (edges == sum: %s)\n", (long long)N, (long long)E, (long long)sum, E == sum ? "yes" : "NO");
    return 0;
}
