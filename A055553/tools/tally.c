// tally.c -- merge result blocks of the Carmichael search and (optionally) re-prove every number.
//
// This program shares no code with the search engine: each reported n is factored
// from scratch (trial division + Pollard rho) and checked against Korselt's
// criterion (squarefree, >= 3 prime factors, p-1 | n-1 for all p | n), and the
// recorded number of prime factors is compared.
//
// usage: tally [-verify] [-dups] [-t threads] [-list out.txt] block1.bin block2.bin ...
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t u8;

typedef struct { u128 n; u8 d; } rec_t;
static rec_t *recs; static size_t nrecs, caprecs;
static int NT = 1, VERIFY = 0, DUPS = 0;

// ---- 64-bit arithmetic
static inline u64 mulmod64(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod64(u64 b, u64 e, u64 m) { u64 r = 1; b %= m; while (e) { if (e & 1) r = mulmod64(r, b, m); b = mulmod64(b, b, m); e >>= 1; } return r; }
static int isprime64(u64 n) {
    if (n < 2) return 0;
    static const u64 bs[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if (n == bs[i]) return 1; if (n % bs[i] == 0) return 0; }
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod64(bs[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int c = 1;
        for (int j = 1; j < s; j++) { x = mulmod64(x, x, n); if (x == n - 1) { c = 0; break; } }
        if (c) return 0;
    }
    return 1;
}
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 rho64(u64 n) {
    for (u64 c = 1;; c++) {
        u64 x = 2, y = 2, d = 1;
        int cyc = 0;
        while (d == 1 && !cyc) {
            u64 prod = 1;
            for (int i = 0; i < 64; i++) { x = (mulmod64(x, x, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; u64 df = x > y ? x - y : y - x; if (!df) { cyc = 1; break; } prod = mulmod64(prod, df, n); }
            d = gcd64(prod, n);
        }
        if (d != n && d != 1) return d;
        if (d == 1) continue; // the walk closed its cycle without a factor: next polynomial
        // retry slowly with this c to separate factors found simultaneously
        x = 2; y = 2; d = 1;
        while (d == 1) { x = (mulmod64(x, x, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; d = gcd64(x > y ? x - y : y - x, n); }
        if (d != n) return d;
    }
}
// ---- 128-bit arithmetic for moduli < 2^100 (slow path)
static u128 mulmod128(u128 a, u128 b, u128 m) {
    // b is cut into 28-bit digits so that every intermediate stays below 2^128
    a %= m; b %= m;
    u128 r = 0;
    for (int sh = 84; sh >= 0; sh -= 28) {
        r = (r << 28) % m;
        u64 dg = (u64)(b >> sh) & 0xFFFFFFF;
        r = (r + a * dg % m) % m;
    }
    return r;
}
static u128 powmod128(u128 b, u128 e, u128 m) { u128 r = 1; b %= m; while (e) { if (e & 1) r = mulmod128(r, b, m); b = mulmod128(b, b, m); e >>= 1; } return r; }
static int isprime128(u128 n) {
    if (!(n >> 64)) return isprime64((u64)n);
    static const u64 bs[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};
    for (int i = 0; i < 13; i++) if (n % bs[i] == 0) return 0;
    u128 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 13; i++) { // deterministic below 3.3e24 with the first 13 primes; larger n are only used to reject
        u128 x = powmod128(bs[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int c = 1;
        for (int j = 1; j < s; j++) { x = mulmod128(x, x, n); if (x == n - 1) { c = 0; break; } }
        if (c) return 0;
    }
    return 1;
}
static u128 gcd128(u128 a, u128 b) { while (b) { u128 t = a % b; a = b; b = t; } return a; }
static u128 rho128(u128 n) {
    for (u64 c = 1;; c++) {
        u128 x = 2, y = 2, d = 1;
        int cyc = 0;
        while (d == 1 && !cyc) {
            u128 prod = 1;
            for (int i = 0; i < 32; i++) { x = (mulmod128(x, x, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; u128 df = x > y ? x - y : y - x; if (!df) { cyc = 1; break; } prod = mulmod128(prod, df, n); }
            d = gcd128(prod, n);
        }
        if (d != n && d != 1) return d;
        if (d == 1) continue;
        x = 2; y = 2; d = 1;
        while (d == 1) { x = (mulmod128(x, x, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; d = gcd128(x > y ? x - y : y - x, n); }
        if (d != n) return d;
    }
}
static u32 small[7000]; static int nsmall;
// returns the number of prime factors if n is a Carmichael number, else 0
static int carmichael_omega(u128 n) {
    if (!(n & 1) || n < 561) return 0;
    u128 f[128]; int nf = 0; u128 x = n;
    for (int i = 0; i < nsmall && x > 1; i++) {
        u32 p = small[i];
        if ((u128)p * p > x) break;
        if (x % p == 0) { x /= p; if (x % p == 0) return 0; f[nf++] = p; }
    }
    u128 st[64]; int sp = 0; if (x > 1) st[sp++] = x;
    while (sp) {
        u128 m = st[--sp];
        if (m == 1) continue;
        if (m < (u128)65537 * 65537 || isprime128(m)) { f[nf++] = m; continue; }
        u128 d = (m >> 64) ? rho128(m) : (u128)rho64((u64)m);
        st[sp++] = d; st[sp++] = m / d;
    }
    if (nf < 3) return 0;
    for (int i = 0; i < nf; i++) {
        for (int j = 0; j < i; j++) if (f[i] == f[j]) return 0;
        if ((n - 1) % (f[i] - 1) != 0) return 0;
    }
    return nf;
}

static void load(const char *fn) {
    FILE *f = fopen(fn, "rb"); if (!f) { fprintf(stderr, "cannot open %s\n", fn); exit(1); }
    char mg[8]; u32 hdr[2]; u64 nf;
    if (fread(mg, 8, 1, f) != 1 || memcmp(mg, "CARMRES1", 8) || fread(hdr, 4, 2, f) != 2) { fprintf(stderr, "bad block %s\n", fn); exit(1); }
    fseek(f, (long)hdr[1] * 4, SEEK_CUR);
    if (fread(&nf, 8, 1, f) != 1) { fprintf(stderr, "bad block %s\n", fn); exit(1); }
    if (nrecs + nf > caprecs) { caprecs = (nrecs + nf) * 2 + 1024; recs = realloc(recs, caprecs * sizeof(rec_t)); if (!recs) { fprintf(stderr, "oom\n"); exit(1); } }
    for (u64 i = 0; i < nf; i++) {
        u64 lo, hi; u8 d;
        if (fread(&lo, 8, 1, f) != 1 || fread(&hi, 8, 1, f) != 1 || fread(&d, 1, 1, f) != 1) { fprintf(stderr, "short block %s\n", fn); exit(1); }
        recs[nrecs].n = ((u128)hi << 64) | lo; recs[nrecs].d = d; nrecs++;
    }
    fclose(f);
}
static size_t bad[256];
static void *vworker(void *arg) {
    size_t id = (size_t)arg, b = 0;
    for (size_t i = id; i < nrecs; i += NT) if (carmichael_omega(recs[i].n) != recs[i].d) { b++; if (b < 5) fprintf(stderr, "NOT VERIFIED: record %zu\n", i); }
    bad[id] = b; return NULL;
}
static int cmpn(const void *a, const void *b) { u128 x = ((const rec_t *)a)->n, y = ((const rec_t *)b)->n; return x < y ? -1 : x > y; }
static void pr128(FILE *f, u128 x) { char b[48]; int i = 47; b[i] = 0; if (!x) b[--i] = '0'; while (x) { b[--i] = '0' + (int)(x % 10); x /= 10; } fputs(b + i, f); }

int main(int argc, char **argv) {
    const char *list = NULL; int nfiles = 0;
    { static uint8_t sv[70000]; for (int i = 2; i < 70000; i++) if (!sv[i]) { if (i > 2 && nsmall < 7000) small[nsmall++] = i; for (int j = 2 * i; j < 70000; j += i) sv[j] = 1; } }
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-verify")) VERIFY = 1;
        else if (!strcmp(argv[i], "-dups")) DUPS = 1;
        else if (!strcmp(argv[i], "-t")) NT = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-list")) list = argv[++i];
        else { load(argv[i]); nfiles++; }
    }
    fprintf(stderr, "%d blocks, %zu numbers\n", nfiles, nrecs);
    if (DUPS || list) {
        qsort(recs, nrecs, sizeof(rec_t), cmpn);
        size_t dups = 0; for (size_t i = 1; i < nrecs; i++) if (recs[i].n == recs[i - 1].n) dups++;
        fprintf(stderr, "duplicates: %zu\n", dups);
        if (dups) return 2;
    }
    if (VERIFY) {
        if (NT > 256) NT = 256;
        pthread_t th[256];
        for (size_t i = 0; i < (size_t)NT; i++) pthread_create(&th[i], NULL, vworker, (void *)i);
        size_t b = 0; for (int i = 0; i < NT; i++) { pthread_join(th[i], NULL); b += bad[i]; }
        fprintf(stderr, "independent verification: %zu of %zu records FAILED\n", b, nrecs);
        if (b) return 3;
    }
    static u64 cnt[40][40];
    for (size_t i = 0; i < nrecs; i++) { int dg = 0; u128 t = recs[i].n; while (t) { dg++; t /= 10; } cnt[dg][recs[i].d]++; }
    u64 cum[40] = {0}, tot = 0;
    printf("# n  C(10^n)  by number of prime factors 3..16\n");
    int maxdg = 0;
    for (int dg = 1; dg < 40; dg++) for (int d = 0; d < 40; d++) if (cnt[dg][d]) maxdg = dg;
    for (int dg = 1; dg <= maxdg; dg++) {
        for (int d = 0; d < 40; d++) { cum[d] += cnt[dg][d]; tot += cnt[dg][d]; }
        if (!tot) continue;
        printf("%2d %12llu ", dg, (unsigned long long)tot);
        for (int d = 3; d <= 16; d++) printf(" %llu", (unsigned long long)cum[d]);
        printf("\n");
    }
    if (list) { FILE *f = fopen(list, "w"); for (size_t i = 0; i < nrecs; i++) { pr128(f, recs[i].n); fprintf(f, " %d\n", recs[i].d); } fclose(f); }
    return 0;
}
