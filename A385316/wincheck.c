// wincheck.c - independent recount of one window [lo, hi) of the exhaustive search, in 128-bit
// arithmetic and with a different method from p3s3/p3gt (plain binary search per (j, k) pair, one
// global sort).  Prints the same summary line as the production engines,
//   W w lo hi total c2 .. cmaxm | min2 .. minmaxm
// followed by every value with at least RECM representations as "value m" (ascending).
// usage: wincheck lo hi wbits recm threads        (hi - lo < 2^63; values up to ~1e30)
// build: clang -O2 -o wincheck wincheck.c
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;

static u128 *C;
static int np, NT;
static u128 LO, HI;

static u128 parse(const char *s) { u128 x = 0; while (*s >= '0' && *s <= '9') x = x * 10 + (u64)(*s++ - '0'); return x; }
static void put(u128 x) {
    char b[48]; int n = 0;
    do { b[n++] = (char)('0' + (int)(x % 10)); x /= 10; } while (x);
    while (n) putchar(b[--n]);
}
static int lbC(u128 x) { int a = 0, b = np; while (a < b) { int m = (a + b) >> 1; if (C[m] < x) a = m + 1; else b = m; } return a; }

typedef struct { int id; u64 *v; size_t n, cap; } Job;

static void *work(void *arg) {
    Job *J = arg;
    for (int k = J->id; k < np; k += NT) {
        u128 ck = C[k];
        if (ck >= HI) break;
        if (3 * ck < LO) continue;                      // even p = q = r gives less than lo
        int jlo = LO > ck ? lbC((LO - ck + 1) / 2) : 0;   // need 2 C[j] + C[k] >= lo
        int jhi = HI > ck + 8 ? lbC(HI - ck - 8) : 0;      // need C[j] + C[k] + 8 < hi
        if (jhi > k + 1) jhi = k + 1;
        for (int j = jlo; j < jhi; j++) {
            u128 t = C[j] + ck;
            int ilo = LO > t ? lbC(LO - t) : 0;
            int ihi = lbC(HI - t);
            if (ihi > j + 1) ihi = j + 1;
            for (int i = ilo; i < ihi; i++) {
                if (J->n == J->cap) { J->cap = J->cap ? 2 * J->cap : 1 << 20; J->v = realloc(J->v, J->cap * 8); }
                J->v[J->n++] = (u64)(t + C[i] - LO);
            }
        }
    }
    return 0;
}

static void rsort(u64 *a, size_t n, u64 maxv) {         // LSD radix sort, 16-bit digits
    u64 *b = malloc((n ? n : 1) * 8), *src = a, *dst = b;
    size_t *cnt = malloc(65537 * sizeof(size_t));
    for (int sh = 0; sh < 64 && (maxv >> sh); sh += 16) {
        memset(cnt, 0, 65537 * sizeof(size_t));
        for (size_t i = 0; i < n; i++) cnt[((src[i] >> sh) & 0xffff) + 1]++;
        for (int d = 0; d < 65536; d++) cnt[d + 1] += cnt[d];
        for (size_t i = 0; i < n; i++) dst[cnt[(src[i] >> sh) & 0xffff]++] = src[i];
        u64 *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * 8);
    free(b); free(cnt);
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: wincheck lo hi wbits recm threads\n"); return 1; }
    LO = parse(argv[1]); HI = parse(argv[2]);
    int wbits = atoi(argv[3]), recm = atoi(argv[4]); NT = atoi(argv[5]);
    if (HI <= LO || HI - LO >= ((u128)1 << 63)) { fprintf(stderr, "bad window\n"); return 1; }
    // primes p with p^3 < hi
    u64 pm = 2;
    while ((u128)pm * pm * pm < HI) pm++;
    char *comp = calloc(pm + 1, 1);
    C = malloc(sizeof(u128) * (pm + 1));
    for (u64 i = 2; i <= pm; i++) {
        if (comp[i]) continue;
        C[np++] = (u128)i * i * i;
        for (u64 j = i * i; j <= pm; j += i) comp[j] = 1;
    }
    free(comp);
    pthread_t th[256]; Job J[256];
    if (NT < 1 || NT > 256) NT = 1;
    for (int t = 0; t < NT; t++) { memset(&J[t], 0, sizeof J[t]); J[t].id = t; pthread_create(&th[t], 0, work, &J[t]); }
    size_t n = 0;
    for (int t = 0; t < NT; t++) { pthread_join(th[t], 0); n += J[t].n; }
    u64 *v = malloc((n ? n : 1) * 8);
    size_t o = 0;
    for (int t = 0; t < NT; t++) { memcpy(v + o, J[t].v, J[t].n * 8); o += J[t].n; free(J[t].v); }
    rsort(v, n, (u64)(HI - LO - 1));
    enum { MAXM = 32 };
    u64 cnt[MAXM + 1] = {0};
    u128 minv[MAXM + 1] = {0};
    size_t nrec = 0, caprec = 1024;
    u64 *rv = malloc(caprec * 8); int *rm = malloc(caprec * sizeof(int));
    for (size_t a = 0; a < n;) {
        size_t e = a + 1;
        while (e < n && v[e] == v[a]) e++;
        int m = (int)(e - a), mm = m > MAXM ? MAXM : m;
        if (m >= 2) { cnt[mm]++; if (!minv[mm]) minv[mm] = LO + v[a]; }
        if (m >= recm) {
            if (nrec == caprec) { caprec *= 2; rv = realloc(rv, caprec * 8); rm = realloc(rm, caprec * sizeof(int)); }
            rv[nrec] = v[a]; rm[nrec++] = m;
        }
        a = e;
    }
    int maxm = 1;
    for (int m = 2; m <= MAXM; m++) if (cnt[m]) maxm = m;
    printf("W "); put(LO >> wbits); putchar(' '); put(LO); putchar(' '); put(HI); printf(" %llu", (unsigned long long)n);
    for (int m = 2; m <= maxm; m++) printf(" %llu", (unsigned long long)cnt[m]);
    printf(" |");
    for (int m = 2; m <= maxm; m++) { putchar(' '); put(minv[m]); }
    putchar('\n');
    for (size_t r = 0; r < nrec; r++) { put(LO + rv[r]); printf(" %d\n", rm[r]); }
    return 0;
}
