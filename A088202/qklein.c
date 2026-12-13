/*
 * qklein.c - n-colourings of the n x n queen graph for even n up to 64,
 *            built from mirror-symmetric orbits of colour classes.
 *
 * Same method as qclass.c (see there for the full description), restricted
 * to the two level types that make even boards easy, but with 64-bit row
 * masks and 128-bit diagonal masks so that boards larger than 31 fit:
 *
 *     k   {S, V S, H S, R2 S}   Klein four-group orbit (V, H = the two mirrors)
 *     v   {S, V S}              mirror pair
 *
 * n = 0 (mod 4):  -L kk...k            (n/4 orbits)
 * n = 2 (mod 4):  -L kk...kvvv         ((n-6)/4 orbits and three mirror pairs,
 *                                       the structure of Vasquez & Vimont 2017)
 *
 * Usage: qklein -n N [-L LEVELS] [-seed S] [-budget NODES] [-t SECONDS]
 *               [-pins i,j,k] [-o FILE] [-v]
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define MAXN 64
#define MAXL 34

typedef uint64_t rm;               /* set of columns */
typedef unsigned __int128 dm;      /* set of diagonals */

static int n, J;
static rm FULL;
static dm LOW, MAINBIT;
static rm freeRow[MAXN];
static int cd[2 * MAXN], ca[2 * MAXN];
static int grid[MAXN][MAXN];
static int nlev;
static char ltype[MAXL + 1];
static int lpin[MAXL], ncls[MAXL + 1];
static rm forbL[MAXL][MAXN];
static int pos[MAXL][MAXN];
static dm EG[MAXL], Q1[MAXL], Q2[MAXL], Q3[MAXL], Q4[MAXL];
static unsigned long long nodes = 0, budget = 0, stat[MAXL + 1];
static int aborted = 0, verbose = 0, maxlevel = 0;
static double tlimit = 0;
static time_t tstart;
static const char *outfile = NULL;
static int userpins[MAXN], nuserpins = 0, resv[MAXN], nresv = 0;

static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs * 0x2545F4914F6CDD1DULL; }

static inline dm dbit(int x) { return (dm)1 << x; }
static inline rm rbit(int x) { return (rm)1 << x; }
static inline dm rev(dm x) {
    uint64_t lo = (uint64_t)x, hi = (uint64_t)(x >> 64);
    dm r = ((dm)__builtin_bitreverse64(lo) << 64) | (dm)__builtin_bitreverse64(hi);
    return r >> (128 - (J + 1));
}
static inline int dpop(dm x) { return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64)); }
static inline int dctz(dm x) { uint64_t lo = (uint64_t)x; return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((uint64_t)(x >> 64)); }
static inline int nimg(char ty) { return ty == 'k' ? 4 : 2; }
static inline void img(char ty, int k, int r, int c, int *r2, int *c2) {
    if (ty == 'v' || k == 1) { *r2 = r; *c2 = n - 1 - c; }
    else if (k == 2) { *r2 = n - 1 - r; *c2 = c; }
    else { *r2 = n - 1 - r; *c2 = n - 1 - c; }
}
static inline void thr4(dm a, dm b, dm c, dm d, dm *g1, dm *g2, dm *g3, dm *g4) {
    dm abo = a | b, aba = a & b, cdo = c | d, cda = c & d;
    *g1 = abo | cdo; *g4 = aba & cda;
    *g2 = aba | cda | (abo & cdo);
    *g3 = (aba & cdo) | (cda & abo);
}

static int level(int t);

static void write_solution(void) {
    FILE *f = outfile ? fopen(outfile, "w") : stdout;
    if (!f) { perror(outfile); f = stdout; }
    fprintf(f, "# %d-colouring of the %d x %d queen graph (qklein -L %s)\n", n, n, n, ltype);
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) fprintf(f, "%s%d", c ? " " : "", grid[r][c]);
        fprintf(f, "\n");
    }
    if (f != stdout) fclose(f);
}

static int apply_and_recurse(int t) {
    int *p = pos[t];
    char ty = ltype[t];
    int ni = nimg(ty), base = ncls[t];
    for (int r = 0; r < n; r++) for (int k = 0; k < ni; k++) {
        int r2 = r, c2 = p[r];
        if (k) img(ty, k, r, p[r], &r2, &c2);
        if (grid[r2][c2] >= 0) { fprintf(stderr, "internal error: square (%d,%d) coloured twice\n", r2, c2); exit(9); }
        grid[r2][c2] = base + k; freeRow[r2] &= ~rbit(c2); cd[c2 - r2 + n - 1]++; ca[r2 + c2]++;
    }
    stat[t]++;
    int res = level(t + 1);
    if (res == 1) return 1;
    for (int r = 0; r < n; r++) for (int k = 0; k < ni; k++) {
        int r2 = r, c2 = p[r];
        if (k) img(ty, k, r, p[r], &r2, &c2);
        grid[r2][c2] = -1; freeRow[r2] |= rbit(c2); cd[c2 - r2 + n - 1]--; ca[r2 + c2]--;
    }
    return res;
}

static int csearch(int t, rm rowsLeft, rm colsUsed, dm dUsed, dm aUsed, dm mandD, dm mandA);

static inline int put(int t, int r, int c, rm rowsLeft, rm colsUsed, dm dUsed, dm aUsed, dm mandD, dm mandA) {
    dm bj = dbit(c - r + n - 1), ba = dbit(r + c);
    pos[t][r] = c;
    if (ltype[t] == 'k') {
        rm *forb = forbL[t];
        int r2 = n - 1 - r;
        rm old = forb[r2];
        forb[r2] |= rbit(n - 1 - c);         /* S and R2 S are disjoint */
        int res = csearch(t, rowsLeft & ~rbit(r), colsUsed | rbit(c), dUsed | bj, aUsed | ba, mandD & ~bj, mandA & ~ba);
        forb[r2] = old;
        return res;
    }
    return csearch(t, rowsLeft & ~rbit(r), colsUsed | rbit(c), dUsed | bj, aUsed | ba, mandD & ~bj, mandA & ~ba);
}

static int csearch(int t, rm rowsLeft, rm colsUsed, dm dUsed, dm aUsed, dm mandD, dm mandA) {
    if (aborted) return -1;
    int quad = ltype[t] == 'k';
    dm H1 = 0, H2 = 0, H3 = 0, H4 = 0, G = 0;
    if (quad) thr4(dUsed & LOW, rev(dUsed) & LOW, aUsed & LOW, rev(aUsed) & LOW, &H1, &H2, &H3, &H4);
    else G = EG[t] & ~(dUsed | rev(aUsed));
    if (rowsLeft == 0) {
        if (mandD | mandA) return 0;
        if (quad) { if ((Q1[t] & ~H1) | (Q2[t] & ~H2) | (Q3[t] & ~H3) | (Q4[t] & ~H4)) return 0; }
        else if (G) return 0;
        return apply_and_recurse(t);
    }
    nodes++;
    if (budget && nodes > budget) { aborted = 1; return -1; }
    if ((nodes & 0xfffff) == 0 && tlimit > 0 && difftime(time(NULL), tstart) > tlimit) { aborted = 2; return -1; }

    rm av[MAXN];
    const rm *forb = forbL[t];
    rm onesC = 0, twosC = 0;
    dm onesD = 0, twosD = 0, onesA = 0, twosA = 0;
    int best = -1, bestc = 999, nrows = 0;
    for (rm m = rowsLeft; m; m &= m - 1) {
        int r = __builtin_ctzll(m);
        rm a = freeRow[r] & ~colsUsed & ~forb[r] & ~(rm)(dUsed >> (n - 1 - r)) & ~(rm)(aUsed >> r) & FULL;
        if (!a) return 0;
        av[r] = a;
        twosC |= onesC & a; onesC |= a;
        dm x = (dm)a << (n - 1 - r);
        twosD |= onesD & x; onesD |= x;
        x = (dm)a << r;
        twosA |= onesA & x; onesA |= x;
        int pc = __builtin_popcountll(a);
        if (pc < bestc) { bestc = pc; best = r; }
        nrows++;
    }
    if (onesC != (FULL & ~colsUsed)) return 0;
    dm mD, mA;
    if (!quad) {
        dm rA = rev(onesA);
        mD = mandD | (G & ~rA);
        mA = mandA | rev(G & ~onesD);
        if ((mD & ~onesD) | (mA & ~onesA)) return 0;
        int pairs = dpop(G & onesD & rA), a1 = dpop(mD), a2 = dpop(mA);
        if (a1 > nrows || a2 > nrows || a1 + a2 + pairs > 2 * nrows) return 0;
    } else {
        dm pD1 = onesD & LOW, pD2 = rev(onesD) & LOW, pA1 = onesA & LOW, pA2 = rev(onesA) & LOW, T1, T2, T3, T4;
        thr4((dUsed & LOW) | pD1, (rev(dUsed) & LOW) | pD2, (aUsed & LOW) | pA1, (rev(aUsed) & LOW) | pA2, &T1, &T2, &T3, &T4);
        if ((Q1[t] & ~T1) | (Q2[t] & ~T2) | (Q3[t] & ~T3) | (Q4[t] & ~T4)) return 0;
        dm tight = (Q1[t] & ~Q2[t] & T1 & ~T2) | (Q2[t] & ~Q3[t] & T2 & ~T3) | (Q3[t] & ~Q4[t] & T3 & ~T4) | (Q4[t] & T4);
        mD = mandD | (pD1 & tight) | rev(pD2 & tight);
        mA = mandA | (pA1 & tight) | rev(pA2 & tight);
        if ((mD & ~onesD) | (mA & ~onesA)) return 0;
        int need = dpop(Q1[t] & ~H1) + dpop(Q2[t] & ~H2) + dpop(Q3[t] & ~H3) + dpop(Q4[t] & ~H4) + dpop(mandD & MAINBIT) + dpop(mandA & MAINBIT);
        if (need > 2 * nrows) return 0;
        if (dpop(mD) > nrows || dpop(mA) > nrows) return 0;
    }
    if (bestc == 1) return put(t, best, __builtin_ctzll(av[best]), rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
    rm sC = onesC & ~twosC;
    if (sC) {
        int c = __builtin_ctzll(sC);
        for (rm m = rowsLeft; m; m &= m - 1) {
            int r = __builtin_ctzll(m);
            if (av[r] >> c & 1) return put(t, r, c, rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        }
    }
    dm sD = mD & ~twosD;
    if (sD) {
        int j = dctz(sD);
        for (rm m = rowsLeft; m; m &= m - 1) {
            int r = __builtin_ctzll(m);
            if ((int)((((dm)av[r] << (n - 1 - r)) >> j) & 1)) return put(t, r, j - (n - 1 - r), rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        }
    }
    dm sA = mA & ~twosA;
    if (sA) {
        int a = dctz(sA);
        for (rm m = rowsLeft; m; m &= m - 1) {
            int r = __builtin_ctzll(m);
            if ((int)((((dm)av[r] << r) >> a) & 1)) return put(t, r, a - r, rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        }
    }
    int cols[MAXN], nc = 0;
    for (rm m = av[best]; m; m &= m - 1) cols[nc++] = __builtin_ctzll(m);
    for (int i = nc - 1; i > 0; i--) { int k = (int)(rnd() % (uint64_t)(i + 1)), tmp = cols[i]; cols[i] = cols[k]; cols[k] = tmp; }
    for (int i = 0; i < nc; i++) {
        int res = put(t, best, cols[i], rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        if (res) return res;
    }
    return 0;
}

static int level(int t) {
    if (t > maxlevel) {
        maxlevel = t;
        if (verbose) fprintf(stderr, "  reached level %d/%d after %llu nodes (%.0fs)\n", t, nlev, nodes, difftime(time(NULL), tstart));
    }
    if (t == nlev) return 1;
    char ty = ltype[t];
    int ni = nimg(ty), iafter = ncls[t + 1];
    dm mandD = 0, mandA = 0;
    int needD[2 * MAXN], needA[2 * MAXN];
    for (int x = 0; x <= J; x++) {
        int off = x > n - 1 ? x - (n - 1) : (n - 1) - x;
        needD[x] = iafter - off - cd[x]; needA[x] = iafter - off - ca[x];
        if (needD[x] > ni || needA[x] > ni) return 0;
    }
    if (ty == 'v') {
        EG[t] = 0;
        for (int x = 0; x <= J; x++) {
            int q = needD[x] > needA[J - x] ? needD[x] : needA[J - x];
            if (q >= 2) { mandD |= dbit(x); mandA |= dbit(J - x); }
            else if (q == 1) EG[t] |= dbit(x);
        }
    } else {
        Q1[t] = Q2[t] = Q3[t] = Q4[t] = 0;
        for (int x = 0; x < n - 1; x++) {
            int q = needD[x];
            if (needD[J - x] > q) q = needD[J - x];
            if (needA[x] > q) q = needA[x];
            if (needA[J - x] > q) q = needA[J - x];
            if (q >= 1) Q1[t] |= dbit(x);
            if (q >= 2) Q2[t] |= dbit(x);
            if (q >= 3) Q3[t] |= dbit(x);
            if (q >= 4) Q4[t] |= dbit(x);
        }
        mandD = MAINBIT; mandA = MAINBIT;
    }
    /* pinned first-row square: k levels take the smallest free unreserved column, v levels their own */
    int p = lpin[t];
    if (p < 0) {
        for (int i = 0; i < n / 2 && p < 0; i++) if ((freeRow[0] >> i & 1) && !resv[i]) p = i;
        if (p < 0) return 0;
    }
    if (!(freeRow[0] >> p & 1)) return 0;
    for (int r = 0; r < n; r++) forbL[t][r] = 0;
    if (ni == 4) for (int i = 0; i < n / 2; i++) if (resv[i]) forbL[t][n - 1] |= rbit(i) | rbit(n - 1 - i);
    return put(t, 0, p, FULL, 0, 0, 0, mandD, mandA);
}

int main(int argc, char **argv) {
    n = 36;
    uint64_t seed = (uint64_t)time(NULL) * 1000003u + (uint64_t)getpid();
    unsigned long long budget0 = 0;
    const char *L = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-n")) n = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-L")) L = argv[++i];
        else if (!strcmp(argv[i], "-seed")) seed = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-budget")) budget0 = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-t")) tlimit = atof(argv[++i]);
        else if (!strcmp(argv[i], "-o")) outfile = argv[++i];
        else if (!strcmp(argv[i], "-v")) verbose = 1;
        else if (!strcmp(argv[i], "-pins")) { char *s = argv[++i]; while (*s) { userpins[nuserpins++] = (int)strtol(s, &s, 10); if (*s == ',') s++; } }
        else { fprintf(stderr, "usage: qklein -n N [-L LEVELS] [-seed S] [-budget NODES] [-t SEC] [-pins i,j,k] [-o FILE] [-v]\n"); return 2; }
    }
    if (n < 4 || n > MAXN || (n & 1)) { fprintf(stderr, "need even n, 4 <= n <= %d\n", MAXN); return 2; }
    char def[MAXL + 1];
    if (!L) {
        int k = 0;
        if (n % 4 == 0) for (int i = 0; i < n / 4; i++) def[k++] = 'k';
        else { for (int i = 0; i < (n - 6) / 4; i++) def[k++] = 'k'; def[k++] = 'v'; def[k++] = 'v'; def[k++] = 'v'; }
        def[k] = 0; L = def;
    }
    nlev = (int)strlen(L);
    if (nlev > MAXL) { fprintf(stderr, "too many levels\n"); return 2; }
    strcpy(ltype, L);
    ncls[0] = 0;
    int npair = 0, nquad = 0;
    for (int t = 0; t < nlev; t++) {
        if (ltype[t] != 'k' && ltype[t] != 'v') { fprintf(stderr, "bad level type %c\n", ltype[t]); return 2; }
        ncls[t + 1] = ncls[t] + nimg(ltype[t]);
        if (ltype[t] == 'k') nquad++; else npair++;
    }
    if (ncls[nlev] != n) { fprintf(stderr, "levels give %d classes, need %d\n", ncls[nlev], n); return 2; }
    nresv = n / 2 - 2 * nquad;
    if (nresv != npair || (nuserpins && nuserpins != nresv)) { fprintf(stderr, "inconsistent level sequence / pins\n"); return 2; }
    J = 2 * (n - 1);
    FULL = n == 64 ? ~(rm)0 : (rbit(n) - 1);
    LOW = dbit(n - 1) - 1;
    MAINBIT = dbit(n - 1);
    rs = seed * 0x9E3779B97F4A7C15ULL + 0x1234567ULL;
    if (!rs) rs = 1;
    for (int i = 0; i < 20; i++) rnd();
    tstart = time(NULL);
    unsigned long long total = 0;
    for (int round = 0;; round++) {
        for (int r = 0; r < n; r++) { freeRow[r] = FULL; for (int c = 0; c < n; c++) grid[r][c] = -1; }
        memset(cd, 0, sizeof cd); memset(ca, 0, sizeof ca);
        int idx[MAXN], k = n / 2;
        for (int i = 0; i < k; i++) idx[i] = i;
        for (int i = k - 1; i > 0; i--) { int j = (int)(rnd() % (uint64_t)(i + 1)), tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp; }
        if (nuserpins) for (int i = 0; i < nresv; i++) idx[i] = userpins[i];
        memset(resv, 0, sizeof resv);
        for (int i = 0; i < nresv; i++) resv[idx[i]] = 1;
        int pi = 0;
        for (int t = 0; t < nlev; t++) lpin[t] = ltype[t] == 'v' ? idx[pi++] : -1;
        nodes = 0; aborted = 0; maxlevel = 0;
        memset(stat, 0, sizeof stat);
        budget = budget0;
        int res = level(0);
        total += nodes;
        if (verbose || res == 1) {
            fprintf(stderr, "round %d: %s, nodes %llu (total %llu), max level %d/%d, %.0fs\n  orbits placed per level:", round,
                    res == 1 ? "SOLVED" : res == 0 ? "exhausted" : "budget/time", nodes, total, maxlevel, nlev, difftime(time(NULL), tstart));
            for (int i = 0; i < nlev; i++) fprintf(stderr, " %llu", stat[i]);
            fprintf(stderr, "\n");
        }
        if (res == 1) { write_solution(); return 0; }
        if (aborted == 2 || (tlimit > 0 && difftime(time(NULL), tstart) > tlimit)) { fprintf(stderr, "time limit (total nodes %llu, rounds %d)\n", total, round + 1); return 3; }
        if (res == 0 && !budget0) { fprintf(stderr, "search exhausted for this choice of pins: no solution\n"); return 1; }
    }
}
