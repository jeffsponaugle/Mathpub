// subcounts: how the numbers of a finished run are spread inside the top decade.
// Prints C(k * w) for w = 10^(e-1) / sub, k = 1 .. 10*sub, from the result blocks.  The published
// tables only reach 10^(e-1), so this is a plausibility check of the last decade: the counts per
// interval must fall off smoothly, without a dip towards the upper bound.
// usage: subcounts [-e 25] [-sub 1] [-show D] block1.bin block2.bin ...
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;

static void pr128(u128 x) { char b[48]; int i = 47; b[i] = 0; if (!x) b[--i] = '0'; while (x) { b[--i] = '0' + (int)(x % 10); x /= 10; } fputs(b + i, stdout); }

int main(int argc, char **argv) {
    int e = 25, sub = 1, nfiles = 0, show = 0;   // -show D: also list the numbers with at least D prime factors
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-e")) e = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-sub")) sub = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-show")) show = atoi(argv[++i]);
    }
    if (e < 2 || e > 38 || sub < 1 || sub > 1000) { fprintf(stderr, "bad -e or -sub\n"); return 1; }
    u128 w = 1; for (int i = 0; i < e - 1; i++) w *= 10;
    u128 bound = w * 10;
    if (w % (u128)sub) { fprintf(stderr, "-sub must divide 10^(e-1)\n"); return 1; }
    w /= (u128)sub;
    int nb = 10 * sub;
    u64 *cnt = calloc((size_t)nb, sizeof(u64)), total = 0, over = 0;
    u128 maxn = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-e") || !strcmp(argv[i], "-sub") || !strcmp(argv[i], "-show")) { i++; continue; }
        FILE *f = fopen(argv[i], "rb"); if (!f) { fprintf(stderr, "cannot open %s\n", argv[i]); return 1; }
        char mg[8]; u32 hdr[2]; u64 nf;
        if (fread(mg, 8, 1, f) != 1 || memcmp(mg, "CARMRES1", 8) || fread(hdr, 4, 2, f) != 2) { fprintf(stderr, "bad block %s\n", argv[i]); return 1; }
        fseek(f, (long)hdr[1] * 4, SEEK_CUR);
        if (fread(&nf, 8, 1, f) != 1) { fprintf(stderr, "bad block %s\n", argv[i]); return 1; }
        for (u64 j = 0; j < nf; j++) {
            unsigned char r[17]; u64 lo, hi;
            if (fread(r, 17, 1, f) != 1) { fprintf(stderr, "short block %s\n", argv[i]); return 1; }
            memcpy(&lo, r, 8); memcpy(&hi, r + 8, 8);
            u128 n = ((u128)hi << 64) | lo;
            if (show && r[16] >= show) { printf("# %d prime factors: ", r[16]); pr128(n); printf("\n"); }
            if (n >= bound) { over++; continue; }
            cnt[(size_t)(n / w)]++; total++;
            if (n > maxn) maxn = n;
        }
        fclose(f); nfiles++;
    }
    printf("# %d blocks, %llu numbers below 10^%d, %llu at or above it\n", nfiles, (unsigned long long)total, e, (unsigned long long)over);
    printf("# largest number found: "); pr128(maxn); printf("\n");
    printf("# k   C(k * 10^%d / %d)   numbers in ((k-1)w, kw]\n", e - 1, sub);
    u64 c = 0;
    for (int k = 1; k <= nb; k++) { c += cnt[k - 1]; printf("%4d %12llu %12llu\n", k, (unsigned long long)c, (unsigned long long)cnt[k - 1]); }
    return over != 0;
}
