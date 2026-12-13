// Does a prime walk with a periodic heading cycle ever end two steps at the same point?
// Walk: start at the origin; for n = 1..N move n units in heading CYC[pi(n) mod L], i.e. each
// prime advances to the next heading of the cycle before its own step.  P(0) = origin counts.
// Every endpoint P(n), 0 <= n <= N, gets a 64-bit fingerprint.  Pass q keeps the fingerprints
// whose top bits equal q, radix-sorts them and records repeated values.  A last walk recovers
// n and the exact point for each repeated fingerprint, so collisions between different points
// are discarded and only true coincidences are reported.
// Build: clang -O3 -mcpu=native -I/opt/homebrew/include endpoints.c -L/opt/homebrew/lib -lprimesieve -o endpoints
// Usage: ./endpoints N CYCLE [log2passes]        e.g. ./endpoints 1e9 +y+x-z-y-x+z 4
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <primesieve.h>

static int L, AX[64], SG[64];
static const uint64_t KA[3] = {0x632BE59BD9B4E019ULL, 0x9E3779B97F4A7C15ULL, 0x165667B19E3779F9ULL};
static const uint64_t MA[3] = {0xC2B2AE3D27D4EB4FULL, 0xD6E8FEB86659FD93ULL, 0xFF51AFD7ED558CCDULL};

static inline uint64_t term(int a, uint64_t v) { return (v + KA[a]) * MA[a]; }
static inline uint64_t fin(uint64_t h) {
    h ^= h >> 31; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 29; h *= 0x94D049BB133111EBULL; h ^= h >> 32;
    return h;
}

typedef struct { uint64_t *a; size_t n, cap; } vec;
static void push(vec *v, uint64_t x) {
    if (v->n == v->cap) {
        v->cap = v->cap ? 2 * v->cap : (size_t)1 << 20;
        v->a = realloc(v->a, v->cap * sizeof *v->a);
        if (!v->a) { perror("realloc"); exit(1); }
    }
    v->a[v->n++] = x;
}

typedef struct { uint64_t h, n; int64_t c[3]; } rec;
static rec *R; static size_t nR, capR;
static void record(uint64_t h, uint64_t n, const uint64_t c[3]) {
    if (nR == capR) { capR = capR ? 2 * capR : 1024; R = realloc(R, capR * sizeof *R); if (!R) { perror("realloc"); exit(1); } }
    R[nR].h = h; R[nR].n = n;
    for (int i = 0; i < 3; i++) R[nR].c[i] = (int64_t)c[i];
    nR++;
}
static int in_sorted(const uint64_t *D, size_t nD, uint64_t h) {
    size_t lo = 0, hi = nD;
    while (lo < hi) { size_t mid = (lo + hi) / 2; if (D[mid] < h) lo = mid + 1; else hi = mid; }
    return lo < nD && D[lo] == h;
}

// collect != NULL: keep fingerprints whose top `bits` bits equal q.
// collect == NULL: record every step whose fingerprint is in the sorted list D.
static void walk(uint64_t N, int bits, uint64_t q, vec *collect, const uint64_t *D, size_t nD) {
    const uint64_t mask = bits ? ~0ULL << (64 - bits) : 0, want = bits ? q << (64 - bits) : 0;
    primesieve_iterator it; primesieve_init(&it);
    uint64_t p = primesieve_next_prime(&it), c[3] = {0, 0, 0}, j = 0, n = 1;
    uint64_t h0 = fin(term(0, 0) ^ term(1, 0) ^ term(2, 0));
    if (collect) { if ((h0 & mask) == want) push(collect, h0); }
    else if (in_sorted(D, nD, h0)) record(h0, 0, c);
    while (n <= N) {
        const uint64_t end = p - 1 < N ? p - 1 : N;
        const int k = (int)(j % (uint64_t)L), a = AX[k];
        uint64_t base = 0;
        for (int b = 0; b < 3; b++) if (b != a) base ^= term(b, c[b]);
        uint64_t v = c[a];
        if (collect) {
            if (SG[k] > 0) for (; n <= end; n++) { v += n; uint64_t h = fin(base ^ term(a, v)); if ((h & mask) == want) push(collect, h); }
            else           for (; n <= end; n++) { v -= n; uint64_t h = fin(base ^ term(a, v)); if ((h & mask) == want) push(collect, h); }
        } else {
            for (; n <= end; n++) {
                v += SG[k] > 0 ? n : -n;
                c[a] = v;
                uint64_t h = fin(base ^ term(a, v));
                if (in_sorted(D, nD, h)) record(h, n, c);
            }
        }
        c[a] = v;
        if (n > N) break;
        j++;                               // n is prime: next heading, then its own step
        p = primesieve_next_prime(&it);
    }
    primesieve_free_iterator(&it);
}

static void radix_sort(uint64_t *a, uint64_t *tmp, size_t n) {
    static size_t cnt[65536];
    for (int pass = 0; pass < 4; pass++) {     // even number of passes: result ends up in a
        const int sh = 16 * pass;
        memset(cnt, 0, sizeof cnt);
        for (size_t i = 0; i < n; i++) cnt[(a[i] >> sh) & 0xFFFF]++;
        size_t s = 0;
        for (int d = 0; d < 65536; d++) { size_t t = cnt[d]; cnt[d] = s; s += t; }
        for (size_t i = 0; i < n; i++) tmp[cnt[(a[i] >> sh) & 0xFFFF]++] = a[i];
        uint64_t *t = a; a = tmp; tmp = t;
    }
}

static int cmp_rec(const void *x, const void *y) {
    const rec *a = x, *b = y;
    if (a->h != b->h) return a->h < b->h ? -1 : 1;
    return a->n < b->n ? -1 : a->n > b->n;
}
typedef struct { uint64_t first, later; int64_t c[3]; } hit;
static int cmp_hit(const void *x, const void *y) {
    const hit *a = x, *b = y;
    return a->later < b->later ? -1 : a->later > b->later;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s N CYCLE [log2passes]   (CYCLE like +y+x-z-y-x+z)\n", argv[0]); return 1; }
    const uint64_t N = (uint64_t)strtod(argv[1], NULL);
    const char *s = argv[2];
    for (size_t i = 0; s[i]; i += 2) {
        if ((s[i] != '+' && s[i] != '-') || s[i + 1] < 'x' || s[i + 1] > 'z' || L == 64) { fprintf(stderr, "bad cycle %s\n", s); return 1; }
        SG[L] = s[i] == '-' ? -1 : 1; AX[L] = s[i + 1] - 'x'; L++;
    }
    const int bits = argc > 3 ? atoi(argv[3]) : 0;
    const time_t t0 = time(NULL);
    vec keep = {0}, dups = {0};
    uint64_t *tmp = NULL; size_t tmpcap = 0, total = 0;
    for (uint64_t q = 0; q < (1ULL << bits); q++) {
        keep.n = 0;
        walk(N, bits, q, &keep, NULL, 0);
        if (keep.n > tmpcap) { tmpcap = keep.n; tmp = realloc(tmp, tmpcap * sizeof *tmp); if (!tmp) { perror("realloc"); return 1; } }
        radix_sort(keep.a, tmp, keep.n);
        for (size_t i = 1; i < keep.n; i++)
            if (keep.a[i] == keep.a[i - 1] && (dups.n == 0 || dups.a[dups.n - 1] != keep.a[i])) push(&dups, keep.a[i]);
        total += keep.n;
        fprintf(stderr, "pass %llu/%llu done: %zu endpoints kept, %zu repeated fingerprints so far [%lds]\n",
                (unsigned long long)q + 1, 1ULL << bits, keep.n, dups.n, (long)(time(NULL) - t0));
    }
    printf("N=%llu cycle=%s: %zu endpoints checked (n = 0..N), %zu repeated fingerprints\n",
           (unsigned long long)N, s, total, dups.n);
    // pass q holds the fingerprints with top bits q, so dups is sorted overall
    size_t nhit = 0, npts = 0, maxv = 1;
    hit *H = NULL;
    if (dups.n) {
        walk(N, bits, 0, NULL, dups.a, dups.n);
        qsort(R, nR, sizeof *R, cmp_rec);
        H = malloc(nR * sizeof *H);
        for (size_t g = 0; g < nR; ) {
            size_t e = g; while (e < nR && R[e].h == R[g].h) e++;
            for (size_t i = g; i < e; i++) {          // group by exact point; collisions fall apart here
                size_t f = g; while (memcmp(R[f].c, R[i].c, sizeof R[i].c)) f++;
                if (f == i) {
                    size_t v = 1;
                    for (size_t k = i + 1; k < e; k++) if (!memcmp(R[k].c, R[i].c, sizeof R[i].c)) v++;
                    if (v > 1) npts++;
                    if (v > maxv) maxv = v;
                } else {
                    H[nhit].first = R[f].n; H[nhit].later = R[i].n; memcpy(H[nhit].c, R[i].c, sizeof H[nhit].c); nhit++;
                }
            }
            g = e;
        }
        qsort(H, nhit, sizeof *H, cmp_hit);
    }
    printf("repeated endpoints: %zu (at %zu distinct points, most visits at one point: %zu)\n", nhit, npts, maxv);
    for (size_t i = 0; i < nhit && i < 5; i++)
        printf("  P(%llu) = P(%llu) = (%lld, %lld, %lld)\n", (unsigned long long)H[i].first, (unsigned long long)H[i].later,
               (long long)H[i].c[0], (long long)H[i].c[1], (long long)H[i].c[2]);
    if (nhit > 5) printf("  ... last: P(%llu) = P(%llu)\n", (unsigned long long)H[nhit - 1].first, (unsigned long long)H[nhit - 1].later);
    fprintf(stderr, "total time %lds\n", (long)(time(NULL) - t0));
    return 0;
}
