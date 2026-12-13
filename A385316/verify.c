// verify.c -- independent check of representation counts.
// For each s (args or stdin, first column) list all p<=q<=r prime with
// p^3+q^3+r^3 = s, by a two-pointer scan over (p, q) and an exact cube match.
// usage: verify s1 s2 ...   |   verify < file
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
typedef unsigned __int128 u128;

int main(int argc, char **argv) {
    u64 *vals = malloc(sizeof(u64) * 1000000); int nv = 0;
    if (argc > 1) for (int a = 1; a < argc; a++) vals[nv++] = strtoull(argv[a], 0, 10);
    else { char line[256]; while (fgets(line, sizeof line, stdin)) { u64 v = strtoull(line, 0, 10); if (v) vals[nv++] = v; } }
    u64 mx = 0; for (int i = 0; i < nv; i++) if (vals[i] > mx) mx = vals[i];
    u64 pm = 2; while ((u128)(pm + 1) * (pm + 1) * (pm + 1) <= mx) pm++;
    char *comp = calloc(pm + 2, 1);
    u64 *P = malloc(sizeof(u64) * (pm + 2)), *C = malloc(sizeof(u64) * (pm + 2)); int np = 0;
    for (u64 i = 2; i <= pm; i++) { if (comp[i]) continue; P[np] = i; C[np++] = i * i * i; for (u64 j = i * i; j <= pm; j += i) comp[j] = 1; }
    for (int v = 0; v < nv; v++) {
        u64 s = vals[v]; int cnt = 0; char buf[8192]; int off = 0;
        for (int a = 0; a < np && 3 * (u128)C[a] <= s; a++) {
            // q from a upward; r index walks down
            int k = np - 1;
            for (int b = a; b < np && (u128)C[a] + 2 * (u128)C[b] <= s; b++) {
                u64 rest = s - C[a] - C[b];
                while (k > b && C[k] > rest) k--;
                if (k >= b && C[k] == rest) {
                    cnt++;
                    if (off < 8000) off += snprintf(buf + off, sizeof buf - off, " {%llu,%llu,%llu}",
                        (unsigned long long)P[a], (unsigned long long)P[b], (unsigned long long)P[k]);
                }
            }
        }
        buf[off] = 0;
        printf("%llu %d%s\n", (unsigned long long)s, cnt, buf);
    }
    return 0;
}
