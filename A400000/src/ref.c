// Reference implementation of A400000 (Sigrist's "live lines" method), plus stats.
// Every earlier building i keeps its horizon slope s_i = dv/dn (steepest sight line to the right).
// Building i is visible from (n,h) iff h >= a_i + s_i*(n-i).  a(n) = least h with #visible(h) == h.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef struct { int64_t i, a, dv, dn; } Line;

static inline int64_t ceil_div(int64_t x, int64_t y) { return x / y + (x % y > 0); } // y > 0

int main(int argc, char **argv) {
    int64_t N = argc > 1 ? atoll(argv[1]) : 10000;
    int64_t H = argc > 2 ? atoll(argv[2]) : 4000;     // height cap
    int print = argc > 3 ? atoi(argv[3]) : 1;
    size_t cap = 1 << 16, L = 0;
    Line *ln = malloc(cap * sizeof(Line));
    int64_t *lvl = malloc(cap * sizeof(int64_t));
    int64_t *hist = calloc(H + 2, sizeof(int64_t));
    static const int KS[] = {2, 4, 8, 16, 32, 64, 128, 256, 512, 1024};
    double vk_sum[10] = {0}; double L_sum = 0, fall_sum = 0; int64_t maxL = 0;
    int64_t adist[64] = {0}; int64_t maxa = -1; uint64_t hash = 0xcbf29ce484222325ULL; int64_t sum = 0;
    for (int64_t n = 1; n <= N; n++) {
        int64_t falling = 0;
        size_t w = 0;
        for (size_t k = 0; k < L; k++) {           // evaluate & prune
            Line l = ln[k];
            int64_t v = l.a + ceil_div(l.dv * (n - l.i), l.dn);
            if (v < 0) v = 0;
            if (v > H) continue;                   // dead forever (rising) -- falling lines have v <= a_i <= H
            ln[w] = l; lvl[w] = v; w++;
            hist[v]++;
            falling += l.dv < 0;
        }
        L = w;
        int64_t c = 0, h;
        for (h = 0; h <= H; h++) { c += hist[h]; if (c == h) break; }
        if (h > H) { fprintf(stderr, "height cap exceeded at n=%lld\n", (long long)n); return 1; }
        int64_t an = h;
        // stats
        if (n > 1000) {
            int64_t cc = 0; int ki = 0;
            for (int64_t hh = 0; hh <= 1024 && ki < 10; hh++) { cc += hist[hh]; if (hh == KS[ki]) { vk_sum[ki] += cc; ki++; } }
            L_sum += L; fall_sum += falling;
        }
        if ((int64_t)L > maxL) maxL = L;
        adist[an < 63 ? an : 63]++;
        if (an > maxa) { maxa = an; if (print == 2) printf("record %lld at %lld\n", (long long)an, (long long)n); }
        for (size_t k = 0; k < L; k++) hist[lvl[k]] = 0;
        // pivot sight lines of the buildings visible from the new building
        for (size_t k = 0; k < L; k++) {
            if (lvl[k] <= an) {
                Line *l = &ln[k];
                int64_t dn = n - l->i, dv = an - l->a;
                if (dv * l->dn > l->dv * dn) { l->dv = dv; l->dn = dn; }
            }
        }
        if (L == cap) { cap *= 2; ln = realloc(ln, cap * sizeof(Line)); lvl = realloc(lvl, cap * sizeof(int64_t)); }
        ln[L++] = (Line){n, an, -an, 1};
        if (print == 1) printf("%lld %lld\n", (long long)n, (long long)an);
        hash = (hash ^ (uint64_t)an) * 0x100000001b3ULL; sum += an;
        if (print == 3 && (n & ((1 << 24) - 1)) == 0) fprintf(stderr, "n=%lld hash=%016llx\n", (long long)n, (unsigned long long)hash);
    }
    if (print == 3) { fprintf(stderr, "N=%lld sum=%lld hash=%016llx\n", (long long)N, (long long)sum, (unsigned long long)hash); return 0; }
    if (print != 1) {
        int64_t cnt = N - 1000;
        fprintf(stderr, "N=%lld  avg live=%.1f  max live=%lld  avg falling=%.2f\n", (long long)N, L_sum / cnt, (long long)maxL, fall_sum / cnt);
        for (int k = 0; k < 10; k++) fprintf(stderr, "  avg v(%d)=%.1f\n", KS[k], vk_sum[k] / cnt);
        fprintf(stderr, "a(n) distribution:\n");
        int64_t tail = N;
        for (int k = 0; k < 64; k++) { if (adist[k]) fprintf(stderr, "  a=%d%s: %lld  P(a>=%d)=%.3g\n", k, k == 63 ? "+" : "", (long long)adist[k], k, (double)tail / N); tail -= adist[k]; }
    }
    return 0;
}
