// ref.c -- brute-force reference: all sums p^3+q^3+r^3 < N (p<=q<=r primes),
// sort, count multiplicities.  Only for validating p3s on small N.
// usage: ref N [mlist]
//   prints: total triples, histogram of multiplicities, smallest value with
//   exactly m reps, and every value with >= mlist reps (default 4).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint64_t u64;

static int cmpu64(const void *a, const void *b) {
    u64 x = *(const u64 *)a, y = *(const u64 *)b;
    return x < y ? -1 : x > y;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: ref N [mlist]\n"); return 1; }
    u64 N = strtoull(argv[1], 0, 10);
    int mlist = argc > 2 ? atoi(argv[2]) : 4;
    u64 pm = 2;
    while ((pm + 1) * (pm + 1) * (pm + 1) < N) pm++;
    char *comp = calloc(pm + 1, 1);
    u64 *C = malloc(sizeof(u64) * (pm + 1));
    int np = 0;
    for (u64 i = 2; i <= pm; i++) {
        if (comp[i]) continue;
        C[np++] = i * i * i;
        for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
    }
    size_t cap = 1 << 20, n = 0;
    u64 *a = malloc(cap * sizeof(u64));
    for (int i = 0; i < np; i++)
        for (int j = i; j < np && C[i] + 2 * C[j] < N; j++)
            for (int k = j; k < np; k++) {
                u64 s = C[i] + C[j] + C[k];
                if (s >= N) break;
                if (n == cap) { cap *= 2; a = realloc(a, cap * sizeof(u64)); }
                a[n++] = s;
            }
    qsort(a, n, sizeof(u64), cmpu64);
    u64 hist[256] = {0}, minv[256] = {0};
    int maxm = 0;
    printf("N %llu triples %zu\n", (unsigned long long)N, n);
    for (size_t i = 0; i < n;) {
        size_t j = i;
        while (j < n && a[j] == a[i]) j++;
        int m = (int)(j - i);
        if (m > 255) m = 255;
        hist[m]++;
        if (!minv[m]) minv[m] = a[i];
        if (m > maxm) maxm = m;
        if (m >= mlist) printf("R %llu %d\n", (unsigned long long)a[i], m);
        i = j;
    }
    for (int m = 1; m <= maxm; m++)
        printf("H %d %llu min %llu\n", m, (unsigned long long)hist[m],
               (unsigned long long)minv[m]);
    return 0;
}
