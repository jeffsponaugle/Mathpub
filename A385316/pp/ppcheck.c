// ppcheck.c - independent check for pp: enumerate every set of S distinct primes whose E-th power sum
// is <= X (plain recursion, no A/B split), sort the sums and list every value that occurs more than once.
// To bound memory the value range [0, X] is split into K equal slices; each slice reruns the recursion
// and keeps only its own sums (a value lies in exactly one slice).  X < 2^64.
// usage: ppcheck S E X [K]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
static u64 P[100000];
static int np, S, E;
static u64 X, *v, SLO, SHI;                               // current slice [SLO, SHI]
static size_t n, cap, total;

static void rec(int left, int start, u128 s) {
    if (!left) {
        total++;
        if (s < SLO || s > SHI) return;
        if (n == cap) { cap = cap ? 2 * cap : (size_t)1 << 24; v = realloc(v, cap * 8); }
        v[n++] = (u64)s;
        return;
    }
    for (int i = start; i + left <= np; i++) {
        u128 mn = s;
        for (int k = 0; k < left; k++) mn += P[i + k];
        if (mn > SHI) break;
        rec(left - 1, i + 1, s + P[i]);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: ppcheck S E X [K]\n"); return 1; }
    S = atoi(argv[1]); E = atoi(argv[2]); X = strtoull(argv[3], 0, 10);
    int K = argc > 4 ? atoi(argv[4]) : 1;
    for (u64 p = 2;; p++) {
        int pr = 1;
        for (u64 d = 2; d * d <= p; d++) if (p % d == 0) { pr = 0; break; }
        if (!pr) continue;
        u128 w = 1;
        for (int k = 0; k < E; k++) w *= p;
        if (w > X) break;
        P[np++] = (u64)w;
    }
    size_t dup = 0, kept = 0;
    size_t *c = malloc(65537 * sizeof(size_t));
    u64 *t = NULL;
    for (int k = 0; k < K; k++) {
        SLO = k ? (u64)((u128)X * k / K) + 1 : 0;
        SHI = (u64)((u128)X * (k + 1) / K);
        n = 0; total = 0;
        rec(S, 0, 0);
        kept += n;
        t = realloc(t, (n ? n : 1) * 8);
        u64 *a = v, *b = t;                              // LSD radix sort, 16-bit digits
        for (int sh = 0; sh < 64; sh += 16) {
            memset(c, 0, 65537 * sizeof(size_t));
            for (size_t i = 0; i < n; i++) c[((a[i] >> sh) & 0xffff) + 1]++;
            for (int d = 0; d < 65536; d++) c[d + 1] += c[d];
            for (size_t i = 0; i < n; i++) b[c[(a[i] >> sh) & 0xffff]++] = a[i];
            u64 *q = a; a = b; b = q;
        }
        for (size_t i = 0; i < n;) {
            size_t e = i + 1;
            while (e < n && a[e] == a[i]) e++;
            if (e - i > 1) { printf("%llu %zu\n", (unsigned long long)a[i], e - i); dup++; }
            i = e;
        }
        fflush(stdout);
    }
    printf("# %d primes, %zu sets with sum <= %llu (all slices: %zu), %zu repeated values\n", np, total,
           (unsigned long long)X, kept, dup);
    return 0;
}
