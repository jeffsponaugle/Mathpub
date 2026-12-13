// xref.c -- sequences cross-referenced from A400000, computed from its first terms.
//
// Plain sight-line method (R. Sigrist): every earlier building keeps one line; its level at step n is the least
// height at position n from which it is visible (collinear counts as visible).  All lines are evaluated at every
// step and none is ever dropped, so the full visibility profile v_n(h) = #{levels <= h} is available.  a(n) is
// recomputed and checked against the stored terms (first1M.u16).
//
// usage: xref TERMS.u16 OUTDIR N
//   n = 1..N:  A397740 (partial sums), A397809 (least visible building), A399194 (least height seeing all),
//              A399977 (number of h with v(h) = h), A400110 (n-1-a(n));
//   tables:    A400134 (indices visible from a(n)), A400111 (v_n(k) for k = 0..A399194(n)), 100000 / 10000 terms;
//   from all stored terms: A397831 (indices of 1s), A400183, A400184, A400133, and A400708 (flagpole).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef int64_t i64;
static i64 cdiv(i64 x, i64 y) { i64 q = x / y; return q + ((x % y) > 0); }
static int cmp64(const void *x, const void *y) { i64 a = *(const i64 *)x, b = *(const i64 *)y; return a < b ? -1 : a > b; }
static FILE *open_b(const char *dir, const char *name, const char *comment) {
    char p[4096]; snprintf(p, sizeof p, "%s/b%s.txt", dir, name);
    FILE *f = fopen(p, "w"); if (!f) { perror(p); exit(2); }
    fprintf(f, "# %s\n", comment); return f;
}
int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: xref TERMS.u16 OUTDIR N\n"); return 2; }
    FILE *t = fopen(argv[1], "rb"); fseek(t, 0, SEEK_END); i64 M = ftell(t) / 2; fseek(t, 0, SEEK_SET);
    uint16_t *A = malloc(2 * M); if ((i64)fread(A, 2, M, t) != M) return 2; fclose(t);
    const char *D = argv[2]; i64 N = atoll(argv[3]); if (N > M) N = M;
    #define a(n) ((i64)A[(n) - 1])
    // ---- sight lines for n = 1..N
    i64 *li = malloc(8 * (N + 1)), *la = malloc(8 * (N + 1)), *dv = malloc(8 * (N + 1)), *dn = malloc(8 * (N + 1)), *lev = malloc(8 * (N + 1));
    i64 *cnt = calloc(N + 2, 8), *tmp = malloc(8 * (N + 1)); i64 nl = 0, S = 0;
    FILE *f740 = open_b(D, "397740", "A397740: partial sums of A400000, n = 1..N (computed from the stored terms, checked)");
    FILE *f809 = open_b(D, "397809", "A397809: least building visible from A400000(n), a(1) = 0");
    FILE *f194 = open_b(D, "399194", "A399194: least h such that a building of height h at position n sees all earlier buildings");
    FILE *f977 = open_b(D, "399977", "A399977: number of heights h with v_n(h) = h (candidates when computing A400000(n))");
    FILE *f110 = open_b(D, "400110", "A400110: n - 1 - A400000(n)");
    FILE *f134 = open_b(D, "400134", "A400134: row n lists the indices of the buildings visible from A400000(n), n >= 2");
    FILE *f111 = open_b(D, "400111", "A400111: T(n,k) = buildings visible from height k at position n, 0 <= k <= A399194(n)");
    i64 k134 = 0, k111 = 0;
    for (i64 n = 1; n <= N; n++) {
        i64 mx = 0;
        for (i64 c = 0; c <= n + 1 && c <= N + 1; c++) cnt[c] = 0;
        for (i64 j = 0; j < nl; j++) {
            i64 v = la[j] + cdiv(dv[j] * (n - li[j]), dn[j]); if (v < 0) v = 0;
            lev[j] = v; if (v > mx) mx = v; cnt[v < n ? v : n]++;
        }
        i64 c = 0, h = -1, fixed = 0;
        for (i64 x = 0; x < n; x++) { c += cnt[x]; if (c == x) fixed++; if (h < 0 && c <= x) h = x; }
        if (h < 0 || h != a(n)) { fprintf(stderr, "mismatch at n=%lld: %lld vs stored %lld\n", (long long)n, (long long)h, (long long)a(n)); return 1; }
        S += h;
        fprintf(f740, "%lld %lld\n", (long long)n, (long long)S);
        fprintf(f194, "%lld %lld\n", (long long)n, (long long)mx);
        fprintf(f977, "%lld %lld\n", (long long)n, (long long)fixed);
        fprintf(f110, "%lld %lld\n", (long long)n, (long long)(n - 1 - h));
        i64 least = 0;
        for (i64 j = 0; j < nl; j++) if (lev[j] <= h) {           // visible: lines are kept in index order
            if (!least) least = li[j];
            if (k134 < 100000) fprintf(f134, "%lld %lld\n", (long long)++k134, (long long)li[j]);
            dv[j] = h - la[j]; dn[j] = n - li[j];                   // pivot through (n, h)
        }
        fprintf(f809, "%lld %lld\n", (long long)n, (long long)least);
        if (k111 < 10000) {                                        // the whole row v_n(0..A399194(n))
            memcpy(tmp, lev, 8 * nl); qsort(tmp, nl, 8, cmp64);
            i64 p = 0;
            for (i64 k = 0; k <= mx && k111 < 10000; k++) { while (p < nl && tmp[p] <= k) p++; fprintf(f111, "%lld %lld\n", (long long)++k111, (long long)p); }
        }
        li[nl] = n; la[nl] = h; dv[nl] = -h; dn[nl] = 1; nl++;     // the new building, seen from the ground next door
        if (n % 10000 == 0) fprintf(stderr, "n=%lld\n", (long long)n);
    }
    fclose(f740); fclose(f809); fclose(f194); fclose(f977); fclose(f110); fclose(f134); fclose(f111);
    // ---- from all stored terms
    FILE *f831 = open_b(D, "397831", "A397831: indices of 1s in A400000");
    FILE *f183 = open_b(D, "400183", "A400183: even terms of A397831, divided by 2");
    FILE *f184 = open_b(D, "400184", "A400184: odd numbers missing from A397831");
    FILE *f133 = open_b(D, "400133", "A400133: (A400184(n)-1)/2");
    i64 k831 = 0, k183 = 0, k184 = 0;
    for (i64 n = 1; n <= M; n++) {
        if (a(n) == 1) { if (k831 < 100000) fprintf(f831, "%lld %lld\n", (long long)++k831, (long long)n);
                         if (n % 2 == 0 && k183 < 100000) fprintf(f183, "%lld %lld\n", (long long)++k183, (long long)(n / 2)); }
        else if (n % 2 == 1 && k184 < 100000) { ++k184; fprintf(f184, "%lld %lld\n", (long long)k184, (long long)n); fprintf(f133, "%lld %lld\n", (long long)k184, (long long)((n - 1) / 2)); }
    }
    fclose(f831); fclose(f183); fclose(f184); fclose(f133);
    // ---- A400708: pole of height p at 0, buildings a(k)+1 at k >= 1; count the initial run of visible buildings
    FILE *f708 = open_b(D, "400708", "A400708: consecutive buildings (A400000 raised by 1) visible from a pole of height n at 0");
    i64 p708 = 0;
    for (i64 p = 0; ; p++) {
        // building k visible iff a(k)+1 < p and (a(k)+1-p)/k >= (a(j)+1-p)/j for all j < k; track the running max slope
        i64 run = 0, bn = 0, bd = 1; int first = 1, out = 0;
        for (i64 k = 1; ; k++) {
            if (k > M) { out = 1; break; }
            i64 y = a(k) + 1 - p;                                   // drop below the pole top (negative = below)
            if (y >= 0) break;                                      // at or above the observer: not visible
            if (!first && y * bd < bn * k) break;                   // steeper downwards than an earlier one: hidden
            if (first || y * bd > bn * k) { bn = y; bd = k; }
            first = 0; run++;
        }
        if (out) break;
        fprintf(f708, "%lld %lld\n", (long long)p, (long long)run); p708 = p;
        if (p >= 100000) break;
    }
    fclose(f708);
    fprintf(stderr, "done: N=%lld, A400134 %lld terms, A400111 %lld, A397831 %lld, A400183 %lld, A400184 %lld, A400708 n<=%lld\n",
            (long long)N, (long long)k134, (long long)k111, (long long)k831, (long long)k183, (long long)k184, (long long)p708);
    return 0;
}
