/*
 * qclass.c - search for an n-colouring of the n x n queen graph, built one
 *            orbit of colour classes at a time.
 *
 * An n-colouring is a partition of the board into n non-attacking n-queens
 * placements ("classes").  Following M. Vasquez (C. R. Acad. Sci. Paris 342
 * (2006) 157-160) and Vasquez & Vimont (IWOCA 2017) we look for partitions
 * with imposed structure and build them by depth-first search over
 * placements S generated on the fly.  Each level of the search places one
 * placement S together with its images under a small group of board
 * symmetries:
 *
 *     c   {S, R2 S}                 R2 = rotation by 180 degrees
 *     v   {S, V S}                  V  = mirror in the vertical axis (n even)
 *     q   {S, R S, R2 S, R3 S}      R  = rotation by 90 degrees
 *     k   {S, V S, H S, R2 S}       Klein four-group (n even)
 *     f   {S}                       a single class, no symmetry imposed
 *     o   {C}                       the centre class of a 180-degree symmetric
 *                                   colouring (C = R2 C), chosen first: -L occ...c
 *
 * The level sequence is given with -L, e.g.  -L qqqqccccc  for n = 27:
 * four rotation orbits (16 classes), five 180-degree pairs (10 classes), and
 * the class through the centre square, which is whatever is left over.
 * (When n is odd and no level of type o is given, the centre class is the
 * leftover.)  -count enumerates all colourings with the given structure
 * instead of stopping at the first.
 *
 * Pruning ("clique filter"): the squares of a diagonal are pairwise
 * adjacent, so after i classes have been placed a diagonal may hold at most
 * n-i uncoloured squares, i.e. a diagonal of length l must be hit by all but
 * n-l of the classes.  For the orbit being placed this becomes "S must hit
 * at least q of these 2 (or 4) lines", which is propagated together with
 * row / column / mandatory-line hidden singles.
 *
 * Usage: qclass -n N -L LEVELS [-seed S] [-budget NODES] [-t SECONDS]
 *               [-pins i,j,...] [-count] [-o FILE] [-v]
 *   -pins    the "reserved" main-diagonal indices i < n/2 (odd n) or first-row
 *            columns (even n): those whose classes are NOT in a q/k orbit.
 *            Pair levels (c / v) pass through them in the order given.
 *            Default: chosen at random for every restart.  For an exhaustive
 *            search of a structure, run every subset of the right size.
 *   -budget  node budget per restart (0 = no restarts, plain DFS)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define MAXN 32
#define MAXL 20

static int n, J, mid;
static uint32_t FULL;
static uint64_t LOW, MAINBIT;
static uint32_t freeRow[MAXN];
static int cd[2 * MAXN], ca[2 * MAXN];
static int grid[MAXN][MAXN];
static int nlev;
static char ltype[MAXL + 1];
static int lpin[MAXL];
static int ncls[MAXL + 1];
static uint32_t forbL[MAXL][MAXN];
static int pos[MAXL][MAXN];
static uint64_t eD[MAXL], eA[MAXL];
static uint64_t Q1[MAXL], Q2[MAXL], Q3[MAXL], Q4[MAXL];
static uint64_t EG[MAXL];                 /* mirror-type levels: groups {D_X, A_(J-X)} needing one more hit */
static uint32_t lvfree[MAXL][MAXN];       /* squares usable by the queens searched at this level */
static int counting = 0;
static unsigned long long nsol = 0;
static unsigned long long nodes = 0, budget = 0, stat[MAXL + 1], cnodes[MAXL + 1];
static int aborted = 0, verbose = 0, maxlevel = 0;
static double tlimit = 0;
static time_t tstart;
static const char *outfile = NULL;
static int userpins[MAXN], nuserpins = 0;
static int resv[MAXN], nresv = 0;

static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs * 0x2545F4914F6CDD1DULL; }
static inline uint64_t rev(uint64_t x) { return __builtin_bitreverse64(x) >> (64 - (J + 1)); }

static inline int nimg(char ty) { return (ty == 'q' || ty == 'k') ? 4 : (ty == 'f' || ty == 'o') ? 1 : 2; }
static inline void img(char ty, int k, int r, int c, int *r2, int *c2) {
    switch (ty) {
    case 'c': *r2 = n - 1 - r; *c2 = n - 1 - c; break;
    case 'v': *r2 = r; *c2 = n - 1 - c; break;
    case 'q':
        if (k == 1) { *r2 = c; *c2 = n - 1 - r; }
        else if (k == 2) { *r2 = n - 1 - r; *c2 = n - 1 - c; }
        else { *r2 = n - 1 - c; *c2 = r; }
        break;
    default: /* 'k' */
        if (k == 1) { *r2 = r; *c2 = n - 1 - c; }
        else if (k == 2) { *r2 = n - 1 - r; *c2 = c; }
        else { *r2 = n - 1 - r; *c2 = n - 1 - c; }
        break;
    }
}

static inline void thr4(uint64_t a, uint64_t b, uint64_t c, uint64_t d, uint64_t *g1, uint64_t *g2, uint64_t *g3, uint64_t *g4) {
    uint64_t abo = a | b, aba = a & b, cdo = c | d, cda = c & d;
    *g1 = abo | cdo; *g4 = aba & cda;
    *g2 = aba | cda | (abo & cdo);
    *g3 = (aba & cdo) | (cda & abo);
}

static int level(int t);

static void write_solution(void) {
    FILE *f = outfile ? fopen(outfile, "w") : stdout;
    if (!f) { perror(outfile); f = stdout; }
    fprintf(f, "# %d-colouring of the %d x %d queen graph (qclass -L %s)\n", n, n, n, ltype);
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) fprintf(f, "%s%d", c ? " " : "", grid[r][c]);
        fprintf(f, "\n");
    }
    if (f != stdout) fclose(f);
}

/* place the completed orbit of level t, recurse, undo */
static inline void colour(int r, int c, int k) {
    if (grid[r][c] >= 0 || !(freeRow[r] >> c & 1)) { fprintf(stderr, "internal error: square (%d,%d) not free\n", r, c); exit(9); }
    grid[r][c] = k; freeRow[r] &= ~(1u << c); cd[c - r + n - 1]++; ca[r + c]++;
}
static inline void uncolour(int r, int c) {
    grid[r][c] = -1; freeRow[r] |= (1u << c); cd[c - r + n - 1]--; ca[r + c]--;
}
static int apply_and_recurse(int t) {
    int *p = pos[t];
    char ty = ltype[t];
    int ni = nimg(ty), base = ncls[t];
    for (int r = 0; r < n; r++) {
        int c = p[r];
        for (int k = 0; k < ni; k++) {
            int r2 = r, c2 = c;
            if (k) img(ty, k, r, c, &r2, &c2);
            colour(r2, c2, base + k);
        }
    }
    stat[t]++;
    int res = level(t + 1);
    if (res == 1) return 1;
    for (int r = 0; r < n; r++) {
        int c = p[r];
        for (int k = 0; k < ni; k++) {
            int r2 = r, c2 = c;
            if (k) img(ty, k, r, c, &r2, &c2);
            uncolour(r2, c2);
        }
    }
    return res;
}

static int csearch(int t, uint32_t rowsLeft, uint32_t colsUsed, uint64_t dUsed, uint64_t aUsed, uint64_t mandD, uint64_t mandA);

static inline int put(int t, int r, int c, uint32_t rowsLeft, uint32_t colsUsed, uint64_t dUsed, uint64_t aUsed,
                      uint64_t mandD, uint64_t mandA) {
    int j = c - r + n - 1, a = r + c;
    uint64_t bj = 1ULL << j, ba = 1ULL << a;
    char ty = ltype[t];
    uint32_t *forb = forbL[t];
    int sr[3], ns = 0;
    uint32_t sv[3];
    int ni = nimg(ty);
    pos[t][r] = c;
    for (int k = 1; k < ni; k++) {
        int r2, c2;
        img(ty, k, r, c, &r2, &c2);
        if (r2 != r) { sr[ns] = r2; sv[ns] = forb[r2]; ns++; forb[r2] |= 1u << c2; }
    }
    if (ty == 'o' && !(r == mid && c == mid)) {
        /* centre class of a 180-degree symmetric colouring: queens come in opposite pairs */
        int r2 = n - 1 - r, c2 = n - 1 - c;
        uint64_t bj2 = 1ULL << (J - j), ba2 = 1ULL << (J - a);
        if (r2 == r || j == n - 1 || a == n - 1) return 0;
        if (!(rowsLeft >> r2 & 1) || (colsUsed >> c2 & 1) || !(lvfree[t][r2] >> c2 & 1)) return 0;
        if ((dUsed & bj2) || (aUsed & ba2)) return 0;
        pos[t][r2] = c2;
        return csearch(t, rowsLeft & ~(1u << r) & ~(1u << r2), colsUsed | (1u << c) | (1u << c2), dUsed | bj | bj2, aUsed | ba | ba2,
                       mandD & ~bj & ~bj2, mandA & ~ba & ~ba2);
    }
    int res = csearch(t, rowsLeft & ~(1u << r), colsUsed | (1u << c), dUsed | bj, aUsed | ba, mandD & ~bj, mandA & ~ba);
    while (ns--) forb[sr[ns]] = sv[ns];
    return res;
}

static int csearch(int t, uint32_t rowsLeft, uint32_t colsUsed, uint64_t dUsed, uint64_t aUsed, uint64_t mandD, uint64_t mandA) {
    if (aborted) return -1;
    char ty = ltype[t];
    int quad = (ty == 'q' || ty == 'k');
    int mir = (ty == 'v');
    uint64_t unsD = 0, unsA = 0, H1 = 0, H2 = 0, H3 = 0, H4 = 0, G = 0;
    if (mir) {
        G = EG[t] & ~(dUsed | rev(aUsed));
    } else if (!quad) {
        uint64_t hsD = dUsed | rev(dUsed), hsA = aUsed | rev(aUsed);
        unsD = eD[t] & ~hsD; unsA = eA[t] & ~hsA;
    } else {
        thr4(dUsed & LOW, rev(dUsed) & LOW, aUsed & LOW, rev(aUsed) & LOW, &H1, &H2, &H3, &H4);
    }
    if (rowsLeft == 0) {
        if (mandD | mandA) return 0;
        if (mir) { if (G) return 0; }
        else if (!quad) { if (unsD | unsA) return 0; }
        else if ((Q1[t] & ~H1) | (Q2[t] & ~H2) | (Q3[t] & ~H3) | (Q4[t] & ~H4)) return 0;
        return apply_and_recurse(t);
    }
    nodes++; cnodes[t]++;
    if (budget && nodes > budget) { aborted = 1; return -1; }
    if ((nodes & 0x3fffff) == 0 && tlimit > 0 && difftime(time(NULL), tstart) > tlimit) { aborted = 2; return -1; }

    uint32_t av[MAXN];
    const uint32_t *forb = forbL[t];
    const uint32_t *fre = lvfree[t];
    uint32_t onesC = 0, twosC = 0;
    uint64_t onesD = 0, twosD = 0, onesA = 0, twosA = 0;
    int best = -1, bestc = 99, nrows = 0;
    for (uint32_t m = rowsLeft; m; m &= m - 1) {
        int r = __builtin_ctz(m);
        uint32_t a = fre[r] & ~colsUsed & ~forb[r] & ~(uint32_t)(dUsed >> (n - 1 - r)) & ~(uint32_t)(aUsed >> r) & FULL;
        if (!a) return 0;
        av[r] = a;
        twosC |= onesC & a; onesC |= a;
        uint64_t x = (uint64_t)a << (n - 1 - r);
        twosD |= onesD & x; onesD |= x;
        x = (uint64_t)a << r;
        twosA |= onesA & x; onesA |= x;
        int pc = __builtin_popcount(a);
        if (pc < bestc) { bestc = pc; best = r; }
        nrows++;
    }
    if (onesC != (FULL & ~colsUsed)) return 0;
    uint64_t mD, mA;
    if (mir) {
        uint64_t rA = rev(onesA);
        mD = mandD | (G & ~rA);
        mA = mandA | rev(G & ~onesD);
        if ((mD & ~onesD) | (mA & ~onesA)) return 0;
        int pairs = __builtin_popcountll(G & onesD & rA);
        int a1 = __builtin_popcountll(mD), a2 = __builtin_popcountll(mA);
        if (a1 > nrows || a2 > nrows || a1 + a2 + pairs > 2 * nrows) return 0;
    } else if (!quad) {
        mD = mandD | rev(unsD & ~onesD);
        mA = mandA | rev(unsA & ~onesA);
        if ((mD & ~onesD) | (mA & ~onesA)) return 0;
        uint64_t BD = unsD & onesD, BA = unsA & onesA;
        int pd = __builtin_popcountll(BD & rev(BD)) / 2, pa = __builtin_popcountll(BA & rev(BA)) / 2;
        if (__builtin_popcountll(mD) + pd > nrows) return 0;
        if (__builtin_popcountll(mA) + pa > nrows) return 0;
    } else {
        /* per group X: number of lines already hit or still hittable must reach q_X */
        uint64_t pD1 = onesD & LOW, pD2 = rev(onesD) & LOW, pA1 = onesA & LOW, pA2 = rev(onesA) & LOW;
        uint64_t T1, T2, T3, T4;
        thr4((dUsed & LOW) | pD1, (rev(dUsed) & LOW) | pD2, (aUsed & LOW) | pA1, (rev(aUsed) & LOW) | pA2, &T1, &T2, &T3, &T4);
        if ((Q1[t] & ~T1) | (Q2[t] & ~T2) | (Q3[t] & ~T3) | (Q4[t] & ~T4)) return 0;
        uint64_t tight = (Q1[t] & ~Q2[t] & T1 & ~T2) | (Q2[t] & ~Q3[t] & T2 & ~T3) | (Q3[t] & ~Q4[t] & T3 & ~T4) | (Q4[t] & T4);
        mD = mandD | (pD1 & tight) | rev(pD2 & tight);
        mA = mandA | (pA1 & tight) | rev(pA2 & tight);
        if ((mD & ~onesD) | (mA & ~onesA)) return 0;
        int need = __builtin_popcountll(Q1[t] & ~H1) + __builtin_popcountll(Q2[t] & ~H2) + __builtin_popcountll(Q3[t] & ~H3) +
                   __builtin_popcountll(Q4[t] & ~H4) + __builtin_popcountll(mandD & MAINBIT) + __builtin_popcountll(mandA & MAINBIT);
        if (need > 2 * nrows) return 0;
        if (__builtin_popcountll(mD) > nrows || __builtin_popcountll(mA) > nrows) return 0;
    }
    /* forced placements: a row with one choice, a column / mandatory line with one candidate */
    if (bestc == 1) return put(t, best, __builtin_ctz(av[best]), rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
    uint32_t sC = onesC & ~twosC;
    if (sC) {
        int c = __builtin_ctz(sC);
        for (uint32_t m = rowsLeft; m; m &= m - 1) {
            int r = __builtin_ctz(m);
            if (av[r] >> c & 1) return put(t, r, c, rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        }
    }
    uint64_t sD = mD & ~twosD;
    if (sD) {
        int j = __builtin_ctzll(sD);
        for (uint32_t m = rowsLeft; m; m &= m - 1) {
            int r = __builtin_ctz(m);
            if (((uint64_t)av[r] << (n - 1 - r)) >> j & 1) return put(t, r, j - (n - 1 - r), rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        }
    }
    uint64_t sA = mA & ~twosA;
    if (sA) {
        int a = __builtin_ctzll(sA);
        for (uint32_t m = rowsLeft; m; m &= m - 1) {
            int r = __builtin_ctz(m);
            if (((uint64_t)av[r] << r) >> a & 1) return put(t, r, a - r, rowsLeft, colsUsed, dUsed, aUsed, mandD, mandA);
        }
    }
    /* branch on the most constrained row, random value order */
    int cols[MAXN], nc = 0;
    for (uint32_t m = av[best]; m; m &= m - 1) cols[nc++] = __builtin_ctz(m);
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
    if (t == nlev) {
        if (counting) { nsol++; return 0; }
        if (ncls[nlev] == n - 1) {
            /* the leftover squares form the class through the centre */
            int cnt = 0;
            uint32_t cols = 0; uint64_t dd = 0, aa = 0;
            for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) if (grid[r][c] < 0) {
                cnt++;
                uint64_t bj = 1ULL << (c - r + n - 1), ba = 1ULL << (r + c);
                if ((cols >> c & 1) || (dd & bj) || (aa & ba)) return 0;
                cols |= 1u << c; dd |= bj; aa |= ba;
            }
            if (cnt != n) return 0;
            for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) if (grid[r][c] < 0) grid[r][c] = n - 1;
        }
        return 1;
    }
    char ty = ltype[t];
    int ni = nimg(ty), iafter = ncls[t + 1];
    uint64_t mandD = 0, mandA = 0;
    int needD[2 * MAXN], needA[2 * MAXN];
    for (int x = 0; x <= J; x++) {
        int off = x > n - 1 ? x - (n - 1) : (n - 1) - x;
        needD[x] = iafter - off - cd[x]; needA[x] = iafter - off - ca[x];
        if (needD[x] > ni || needA[x] > ni) return 0;
    }
    for (int r = 0; r < n; r++) lvfree[t][r] = freeRow[r];
    if (ni > 1) {
        /* a square is usable only if all its images are free as well (automatic when the
           coloured set is invariant under the level's group, but not in general) */
        for (int r = 0; r < n; r++) for (uint32_t m = freeRow[r]; m; m &= m - 1) {
            int c = __builtin_ctz(m);
            for (int k = 1; k < ni; k++) {
                int r2, c2;
                img(ty, k, r, c, &r2, &c2);
                if (!(freeRow[r2] >> c2 & 1)) { lvfree[t][r] &= ~(1u << c); break; }
            }
        }
    }
    EG[t] = 0;
    if (ni == 1) {
        eD[t] = eA[t] = 0;
        for (int x = 0; x <= J; x++) {
            if (needD[x] == 1) mandD |= 1ULL << x;
            if (needA[x] == 1) mandA |= 1ULL << x;
        }
    } else if (ty == 'v') {
        /* mirror pair: S hitting D_X or A_(J-X) gives the pair one hit on each of those two lines */
        for (int x = 0; x <= J; x++) {
            int q = needD[x] > needA[J - x] ? needD[x] : needA[J - x];
            if (q >= 2) { mandD |= 1ULL << x; mandA |= 1ULL << (J - x); }
            else if (q == 1) EG[t] |= 1ULL << x;
        }
    } else if (ni == 2) {
        eD[t] = eA[t] = 0;
        for (int x = 0; x <= J; x++) {
            if (needD[x] == 2) mandD |= 1ULL << x; else if (needD[x] == 1) eD[t] |= 1ULL << x;
            if (needA[x] == 2) mandA |= 1ULL << x; else if (needA[x] == 1) eA[t] |= 1ULL << x;
        }
    } else {
        Q1[t] = Q2[t] = Q3[t] = Q4[t] = 0;
        for (int x = 0; x < n - 1; x++) {
            int q = needD[x];
            if (needD[J - x] > q) q = needD[J - x];
            if (needA[x] > q) q = needA[x];
            if (needA[J - x] > q) q = needA[J - x];
            if (q >= 1) Q1[t] |= 1ULL << x;
            if (q >= 2) Q2[t] |= 1ULL << x;
            if (q >= 3) Q3[t] |= 1ULL << x;
            if (q >= 4) Q4[t] |= 1ULL << x;
        }
        mandD = MAINBIT; mandA = MAINBIT;   /* every class meets both main diagonals */
    }
    /* pinned square: breaks the symmetry between orbits.
     * quad levels: smallest free index (< n/2) that is not reserved;
     * pair levels: their own reserved index;  f levels: smallest free index. */
    int p = lpin[t];
    if (ty == 'o') p = mid;
    if (p < 0) {
        int lim = (ty == 'f') ? n : n / 2;
        for (int i = 0; i < lim && p < 0; i++) {
            int fr = (n & 1) ? (int)(freeRow[i] >> i & 1) : (int)(freeRow[0] >> i & 1);
            if (!fr) continue;
            if (ty != 'f' && resv[i]) continue;
            p = i;
        }
        if (p < 0) return 0;
    }
    int r0, c0;
    if (n & 1) { r0 = p; c0 = p; } else { r0 = 0; c0 = p; }
    if (!(freeRow[r0] >> c0 & 1)) return 0;
    for (int r = 0; r < n; r++) forbL[t][r] = 0;
    if ((n & 1) && ty != 'f' && ty != 'o') forbL[t][mid] = 1u << mid;   /* the centre square cannot lie in a symmetric orbit */
    if (ni == 4) {
        /* a quad orbit covers four pin squares: the pin's index pair and a second pair, which is
           determined by S's anti-diagonal square (odd n) or last-row square (even n).  That second
           pair must not be one of the reserved ones. */
        for (int i = 0; i < n / 2; i++) if (resv[i]) {
            if (n & 1) { forbL[t][i] |= 1u << (n - 1 - i); forbL[t][n - 1 - i] |= 1u << i; }
            else       { forbL[t][n - 1] |= (1u << i) | (1u << (n - 1 - i)); }
        }
    }
    return put(t, r0, c0, FULL, 0, 0, 0, mandD, mandA);
}

int main(int argc, char **argv) {
    n = 15;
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
        else if (!strcmp(argv[i], "-count")) counting = 1;
        else if (!strcmp(argv[i], "-pins")) {
            char *s = argv[++i];
            while (*s) { userpins[nuserpins++] = (int)strtol(s, &s, 10); if (*s == ',') s++; }
        }
        else { fprintf(stderr, "usage: qclass -n N -L LEVELS [-seed S] [-budget NODES] [-t SEC] [-pins i,j,..] [-count] [-o FILE] [-v]\n"); return 2; }
    }
    if (n < 4 || n > MAXN - 1) { fprintf(stderr, "n out of range\n"); return 2; }
    char def[MAXL + 1];
    if (!L) { int k = n / 2; for (int i = 0; i < k; i++) def[i] = (n & 1) ? 'c' : 'v'; def[k] = 0; L = def; }
    nlev = (int)strlen(L);
    if (nlev > MAXL) { fprintf(stderr, "too many levels\n"); return 2; }
    strcpy(ltype, L);
    ncls[0] = 0;
    int npairlev = 0;
    for (int t = 0; t < nlev; t++) {
        char ty = ltype[t];
        if (!strchr("cvqkfo", ty)) { fprintf(stderr, "bad level type %c\n", ty); return 2; }
        if (ty == 'o' && (t != 0 || !(n & 1))) { fprintf(stderr, "level type o must come first and needs odd n\n"); return 2; }
        if ((ty == 'v' || ty == 'k') && (n & 1)) { fprintf(stderr, "level type %c needs even n\n", ty); return 2; }
        if ((ty == 'c' || ty == 'q') && !(n & 1)) { fprintf(stderr, "level type %c is only implemented for odd n\n", ty); return 2; }
        ncls[t + 1] = ncls[t] + nimg(ty);
        if (nimg(ty) == 2) npairlev++;
    }
    if (ncls[nlev] != n && ncls[nlev] != n - 1) { fprintf(stderr, "levels give %d classes, need %d or %d (last class = leftover)\n", ncls[nlev], n - 1, n); return 2; }
    int nquad = 0;
    for (int t = 0; t < nlev; t++) if (nimg(ltype[t]) == 4) nquad++;
    nresv = n / 2 - 2 * nquad;
    if (nresv < npairlev) { fprintf(stderr, "inconsistent level sequence\n"); return 2; }
    if (nuserpins && nuserpins != nresv) { fprintf(stderr, "-pins needs %d values\n", nresv); return 2; }
    J = 2 * (n - 1); mid = n / 2;
    FULL = (1u << n) - 1;
    LOW = (1ULL << (n - 1)) - 1;
    MAINBIT = 1ULL << (n - 1);
    rs = seed * 0x9E3779B97F4A7C15ULL + 0x1234567ULL;
    if (!rs) rs = 1;
    for (int i = 0; i < 20; i++) rnd();
    tstart = time(NULL);
    unsigned long long total = 0;
    for (int round = 0;; round++) {
        for (int r = 0; r < n; r++) { freeRow[r] = FULL; for (int c = 0; c < n; c++) grid[r][c] = -1; }
        memset(cd, 0, sizeof cd); memset(ca, 0, sizeof ca);
        /* reserved indices (those not covered by quad orbits): given by -pins or random */
        int idx[MAXN], k = n / 2;
        for (int i = 0; i < k; i++) idx[i] = i;
        for (int i = k - 1; i > 0; i--) { int j = (int)(rnd() % (uint64_t)(i + 1)), tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp; }
        if (nuserpins) for (int i = 0; i < nresv; i++) idx[i] = userpins[i];
        memset(resv, 0, sizeof resv);
        for (int i = 0; i < nresv; i++) resv[idx[i]] = 1;
        int pi = 0;
        for (int t = 0; t < nlev; t++) {
            if (nimg(ltype[t]) == 2) lpin[t] = idx[pi++];
            else lpin[t] = -1;
        }
        nodes = 0; aborted = 0; maxlevel = 0;
        memset(stat, 0, sizeof stat); memset(cnodes, 0, sizeof cnodes);
        budget = budget0;
        int res = level(0);
        total += nodes;
        if (verbose || res == 1) {
            fprintf(stderr, "round %d: %s, nodes %llu (total %llu), max level %d/%d, %.0fs, pins", round,
                    res == 1 ? "SOLVED" : res == 0 ? "exhausted" : "budget/time", nodes, total, maxlevel, nlev, difftime(time(NULL), tstart));
            for (int i = 0; i < n / 2; i++) if (resv[i]) fprintf(stderr, " %d", i);
            fprintf(stderr, "\n  orbits placed per level:");
            for (int i = 0; i < nlev; i++) fprintf(stderr, " %llu", stat[i]);
            fprintf(stderr, "\n  nodes per level:");
            for (int i = 0; i < nlev; i++) fprintf(stderr, " %llu", cnodes[i]);
            fprintf(stderr, "\n");
        }
        if (res == 1) { write_solution(); return 0; }
        if (aborted == 2 || (tlimit > 0 && difftime(time(NULL), tstart) > tlimit)) { fprintf(stderr, "time limit (total nodes %llu, rounds %d)\n", total, round + 1); return 3; }
        if (res == 0 && counting) { fprintf(stderr, "search exhausted: %llu solutions, %llu nodes, %.0fs\n  orbits placed per level:", nsol, total, difftime(time(NULL), tstart));
            for (int i = 0; i < nlev; i++) fprintf(stderr, " %llu", stat[i]);
            fprintf(stderr, "\n"); return 0; }
        if (res == 0 && !budget0) { fprintf(stderr, "search exhausted for this choice of pins: no solution\n"); return 1; }
    }
}
