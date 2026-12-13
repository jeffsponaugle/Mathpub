// verify.c -- independent segment verifier for city2 runs of OEIS A400000.
//
// Recomputes the terms between two city2 checkpoints with the plain "live lines" method
// (every line with level <= H is evaluated at every step, as in R. Sigrist's program; here
// each line is advanced incrementally, f = Q + R/dn, so there is no division per step).
// None of city2's tiering, falling-line list or float arithmetic is used.
//
// Checks, for the segment (A, B]:
//   * every term against the stored sequence chunk (if -s is given; "-" = stdin),
//   * the running hash, sum, max, value counts and first appearances recorded in B,
//   * the exact set of sight lines with level <= H at the end, against B.
// Start from the empty city with -a 0.  Exit status 0 iff everything matches.
//
// usage: verify -a <ckptA | 0> -b <ckptB> [-H height_cap] [-s seqchunk|-]

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>

typedef int64_t i64;
typedef uint64_t u64;

#ifndef HMAX
#define HMAX 65535
#endif
typedef __int128 i128;
static const u64 MAGIC = 0x323030636b344143ULL;   // "CA4ck002"
typedef struct { i64 i, a, dv, dn; } CkLine;

typedef struct {
    u64 hash; i64 nextn, sum, maxa, nslow, nl;
    i64 *cnt, *first;
    CkLine *lines;
} Ckpt;

static void die(const char *m) { fprintf(stderr, "verify: %s\n", m); exit(2); }
static i64 ceildiv(i64 x, i64 y) { i64 q = x / y; return q + ((x % y) > 0); }
static i64 floordiv(i64 x, i64 y) { i64 q = x / y; return q - ((x % y) < 0); }
// x*y/d with a 128-bit product when x is large (time differences are < 2^46)
static int big(i64 v) { return v >= (1LL << 17) || v <= -(1LL << 17); }
static i64 clamp128(i128 q) { return q > ((i128)1 << 60) ? (1LL << 60) : q < -((i128)1 << 60) ? -(1LL << 60) : (i64)q; }
static i64 mul_ceildiv(i64 x, i64 y, i64 d) { if (!big(x)) return ceildiv(x * y, d); i128 p = (i128)x * y, q = p / d; if (p % d > 0) q++; return clamp128(q); }
static i64 mul_floordiv(i64 x, i64 y, i64 d) { if (!big(x)) return floordiv(x * y, d); i128 p = (i128)x * y, q = p / d; if (p % d < 0) q--; return clamp128(q); }

static void load(const char *path, Ckpt *c) {
    FILE *f = fopen(path, "rb"); if (!f) die("cannot open checkpoint");
    u64 m; i64 hm;
#define RD(x) do { if (fread(&(x), sizeof(x), 1, f) != 1) die("short checkpoint"); } while (0)
    RD(m); RD(hm); if (m != MAGIC || hm != HMAX) die("bad checkpoint header");
    RD(c->nextn); RD(c->hash); RD(c->sum); RD(c->maxa); RD(c->nslow);
    c->cnt = malloc((HMAX + 1) * sizeof(i64)); c->first = malloc((HMAX + 1) * sizeof(i64));
    if (fread(c->cnt, sizeof(i64), HMAX + 1, f) != HMAX + 1) die("short checkpoint");
    if (fread(c->first, sizeof(i64), HMAX + 1, f) != HMAX + 1) die("short checkpoint");
    RD(c->nl);
    c->lines = malloc((c->nl + 1) * sizeof(CkLine));
    if ((i64)fread(c->lines, sizeof(CkLine), c->nl, f) != c->nl) die("short checkpoint");
    RD(m); if (m != MAGIC) die("bad checkpoint trailer");
    fclose(f);
}
static i64 level_at(const CkLine *l, i64 n) { i64 v = l->a + mul_ceildiv(l->dv, n - l->i, l->dn); return v < 0 ? 0 : v; }
static int cmpline(const void *x, const void *y) {
    const CkLine *p = x, *q = y;
    if (p->i != q->i) return p->i < q->i ? -1 : 1;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    i128 l = (i128)p->dv * q->dn, r = (i128)q->dv * p->dn;
    if (l != r) return l < r ? -1 : 1;                 // compare slopes
    return 0;
}

// live lines, structure of arrays
static i64 *Li, *La, *Ldv, *Ldn, *LQ, *LR, *Lqd, *Lrd; static int32_t *Llev; static i64 L, Lcap;
static void grow(void) {
    Lcap = Lcap ? 2 * Lcap : 4096;
    i64 **arrs[] = {&Li, &La, &Ldv, &Ldn, &LQ, &LR, &Lqd, &Lrd};
    for (int k = 0; k < 8; k++) { *arrs[k] = realloc(*arrs[k], Lcap * sizeof(i64)); if (!*arrs[k]) die("out of memory"); }
    Llev = realloc(Llev, Lcap * sizeof(int32_t)); if (!Llev) die("out of memory");
}
static void setline(i64 k, i64 i, i64 a, i64 dv, i64 dn, i64 m) {   // state for step m
    Li[k] = i; La[k] = a; Ldv[k] = dv; Ldn[k] = dn;
    i64 q = mul_floordiv(dv, m - i, dn), qd = floordiv(dv, dn);
    LQ[k] = a + q; LR[k] = (i64)((i128)dv * (m - i) - (i128)q * dn); Lqd[k] = qd; Lrd[k] = dv - qd * dn;
}

int main(int argc, char **argv) {
    const char *pa = NULL, *pb = NULL, *ps = NULL; i64 H = 4096, tstop = 0; int opt;
    while ((opt = getopt(argc, argv, "a:b:H:s:t:")) != -1) {
        if (opt == 't') { tstop = atoll(optarg); continue; }
        if (opt == 'a') pa = optarg; else if (opt == 'b') pb = optarg;
        else if (opt == 'H') H = atoll(optarg); else if (opt == 's') ps = optarg;
        else die("usage: verify -a ckptA|0 -b ckptB [-H cap] [-s seqchunk|-]");
    }
    if (!pa || (!pb && !tstop) || H < 1 || H > HMAX) die("usage: verify -a ckptA|0 -b ckptB [-H cap] [-s seqchunk|-]");
    Ckpt A = {0}, B = {0};
    if (pb) load(pb, &B); else B.nextn = tstop + 1;
    if (strcmp(pa, "0") == 0) {
        A.nextn = 1; A.hash = 0xcbf29ce484222325ULL; A.maxa = -1;
        A.cnt = calloc(HMAX + 1, sizeof(i64)); A.first = calloc(HMAX + 1, sizeof(i64));
    } else load(pa, &A);
    i64 n0 = A.nextn, n1 = B.nextn;
    if (n1 <= n0) die("checkpoint B is not after A");
    for (i64 k = 0; k < A.nl; k++) {
        CkLine *c = &A.lines[k];
        if (level_at(c, n0) > H && c->dv >= 0) continue;     // rising lines above H can never matter; falling ones may come down
        if (L == Lcap) grow();
        setline(L++, c->i, c->a, c->dv, c->dn, n0);
    }
    FILE *sf = NULL;
    if (ps) { sf = strcmp(ps, "-") == 0 ? stdin : fopen(ps, "rb"); if (!sf) die("cannot open sequence chunk"); }

    int32_t *hist = calloc(H + 2, sizeof(int32_t));
    u64 hash = A.hash; i64 sum = A.sum, maxa = A.maxa;
    i64 *cnt = A.cnt, *first = A.first;
    for (i64 n = n0; n < n1; n++) {
        // lines that rose above H are dead for good; they are parked at level H+1 and
        // compacted away now and then
        if ((n & 1023) == 0) {
            i64 w = 0;
            for (i64 k = 0; k < L; k++) {
                if (LQ[k] > H && Lqd[k] >= 0) continue;
                Li[w] = Li[k]; La[w] = La[k]; Ldv[w] = Ldv[k]; Ldn[w] = Ldn[k];
                LQ[w] = LQ[k]; LR[w] = LR[k]; Lqd[w] = Lqd[k]; Lrd[w] = Lrd[k]; w++;
            }
            L = w;
        }
        for (i64 k = 0; k < L; k++) {              // vectorizable: level at n, advance to n+1
            i64 q = LQ[k], r = LR[k];
            i64 lev = q + (r != 0); lev = lev < 0 ? 0 : lev; lev = lev > H ? H + 1 : lev;
            Llev[k] = (int32_t)lev;
            i64 R = r + Lrd[k], o = R >= Ldn[k];
            LR[k] = o ? R - Ldn[k] : R; LQ[k] = q + Lqd[k] + o;
        }
        for (i64 k = 0; k < L; k++) hist[Llev[k]]++;
        i64 c = 0, h;
        for (h = 0; h <= H; h++) { c += hist[h]; if (c <= h) break; }
        if (h > H) { fprintf(stderr, "verify: height cap %lld exceeded at n=%lld (v(H)=%lld, lines=%lld); rerun with larger -H\n", (long long)H, (long long)n, (long long)c, (long long)L); return 3; }
        if (c != h) die("v(h) != h");
        memset(hist, 0, (H + 2) * sizeof(*hist));
        for (i64 k = 0; k < L; k++) {
            if (Llev[k] > h) continue;
            i64 ndv = h - La[k], ndn = n - Li[k];
            if ((i128)ndv * Ldn[k] > (i128)Ldv[k] * ndn) setline(k, Li[k], La[k], ndv, ndn, n + 1);
        }
        if (L == Lcap) grow();
        setline(L++, n, h, -h, 1, n + 1);

        if (sf) {
            int b = getc(sf); i64 v = b;
            if (b == 255) {
                int lo = getc(sf), hi = getc(sf);
                if (lo < 0 || hi < 0) b = -1; else v = lo | (hi << 8);
                if (b >= 0 && v == 65535) { v = 0; for (int q = 0; q < 4; q++) { int c = getc(sf); if (c < 0) { b = -1; break; } v |= (i64)c << (8 * q); } }
            }
            if (b < 0) { fprintf(stderr, "verify: FAIL sequence chunk ends early at n=%lld\n", (long long)n); return 1; }
            if (v != h) { fprintf(stderr, "verify: FAIL stored term a(%lld)=%lld, recomputed %lld\n", (long long)n, (long long)v, (long long)h); return 1; }
        }
        if (tstop && n > tstop - 12) printf("a(%lld) = %lld\n", (long long)n, (long long)h);
        hash = (hash ^ (u64)h) * 0x100000001b3ULL; sum += h; cnt[h]++;
        if (!first[h]) first[h] = n;
        if (h > maxa) maxa = h;
    }
    if (tstop) { printf("stopped after a(%lld)  hash=%016llx\n", (long long)tstop, (unsigned long long)hash); return 0; }
    int bad = 0;
    if (sf && getc(sf) != EOF) { fprintf(stderr, "verify: FAIL sequence chunk has extra data\n"); bad = 1; }
    if (hash != B.hash) { fprintf(stderr, "verify: FAIL hash %016llx vs %016llx\n", (unsigned long long)hash, (unsigned long long)B.hash); bad = 1; }
    if (sum != B.sum || maxa != B.maxa) { fprintf(stderr, "verify: FAIL sum/max\n"); bad = 1; }
    if (memcmp(cnt, B.cnt, (HMAX + 1) * sizeof(i64)) || memcmp(first, B.first, (HMAX + 1) * sizeof(i64))) { fprintf(stderr, "verify: FAIL counts/first appearances\n"); bad = 1; }
    // the retained sight lines with level <= H must agree exactly
    CkLine *mine = malloc((L + 1) * sizeof(CkLine)), *theirs = malloc((B.nl + 1) * sizeof(CkLine));
    i64 nm = 0, nt = 0;
    for (i64 k = 0; k < L; k++) { CkLine l = {Li[k], La[k], Ldv[k], Ldn[k]}; if (level_at(&l, n1) <= H) mine[nm++] = l; }
    for (i64 k = 0; k < B.nl; k++) if (level_at(&B.lines[k], n1) <= H) theirs[nt++] = B.lines[k];
    qsort(mine, nm, sizeof(CkLine), cmpline); qsort(theirs, nt, sizeof(CkLine), cmpline);
    if (nm != nt) { fprintf(stderr, "verify: FAIL %lld lines vs %lld in B\n", (long long)nm, (long long)nt); bad = 1; }
    else for (i64 k = 0; k < nm; k++) if (cmpline(&mine[k], &theirs[k])) { fprintf(stderr, "verify: FAIL line state differs (i=%lld)\n", (long long)mine[k].i); bad = 1; break; }
    printf("%s segment %lld..%lld  H=%lld  lines=%lld  hash=%016llx  max=%lld%s\n", bad ? "FAIL" : "OK", (long long)n0, (long long)(n1 - 1),
           (long long)H, (long long)nm, (unsigned long long)hash, (long long)maxa, sf ? "  (stored sequence checked)" : "");
    return bad;
}
