/*
 * A051759: number of ways (up to the 8 symmetries of the square) to place
 * A051756(n) queens on an n X n board so that every queen attacks exactly 3
 * others.  A queen attacks the nearest queen in each of the 8 directions.
 *
 * Counting identity: each nonempty line (row, column, diagonal, antidiagonal)
 * with k queens contributes 2(k-1) to the degree sum, and every queen lies on
 * 4 lines, so 3N = 8N - 2E where E = number of nonempty lines, i.e. N = 2E/5.
 * With 6n-2 lines in total, N <= 2*floor((6n-2)/5).  Hence a configuration in
 * which every queen has degree exactly 3 attains this bound iff at most
 * slack = (6n-2) - 5*floor((6n-2)/5) lines are empty.  (A051756 conjectures
 * the bound is always attained, and it is for the n we compute; we verify
 * that by finding solutions.)
 *
 * Search: cells in row-major order, place / don't place, with
 *   - degree never exceeding 3,
 *   - degree + still-open forward directions >= 3,
 *   - number of closed empty lines <= slack.
 * Orbits are counted by keeping only solutions that are lexicographically
 * minimal among their 8 images.
 *
 * Usage: q3 n [jobs job]   (splits the search tree for parallel runs)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 24
#define MAXQ 64

static int n, ncell, slack, nlines, K, useSym = 1;
static int cellLine[MAXN * MAXN][4];
static int lineEnd[6 * MAXN];          /* last cell index of each line */
static int last[6 * MAXN];             /* last queen placed on line, or -1 */
static int deg[MAXQ], opn[MAXQ], qcell[MAXQ], qline[MAXQ][4];
static int nq, empty, emptyOpen, D, Nmax;
static uint32_t board[MAXN];
static long long total, orbits;
static int jobs = 1, job = 0, splitDepth = 0;
static long long splitCounter = 0;

static void transform(int t, uint32_t *out) {
    memset(out, 0, sizeof(uint32_t) * n);
    for (int i = 0; i < nq; i++) {
        int r = qcell[i] / n, c = qcell[i] % n, R, C;
        switch (t) {
        case 0: R = r; C = c; break;
        case 1: R = c; C = n - 1 - r; break;
        case 2: R = n - 1 - r; C = n - 1 - c; break;
        case 3: R = n - 1 - c; C = r; break;
        case 4: R = r; C = n - 1 - c; break;
        case 5: R = n - 1 - r; C = c; break;
        case 6: R = c; C = r; break;
        default: R = n - 1 - c; C = n - 1 - r; break;
        }
        out[R] |= (uint32_t)(1u << C);
    }
}

static void solution(void) {
    total++;
    uint32_t b[MAXN];
    int canon = 1;
    for (int t = 1; t < 8 && canon; t++) {
        transform(t, b);
        for (int r = 0; r < n; r++) {
            if (b[r] != board[r]) {
                if (b[r] < board[r]) canon = 0;
                break;
            }
        }
    }
    if (canon) orbits++;
}

/* Lookahead.  A remaining cell is available iff none of its lines currently
 * ends in a saturated (degree-3) queen.  A line is fillable iff it still has
 * an available cell.  Each deficient queen needs enough fillable open lines;
 * empty open lines that are not fillable are doomed to stay empty. */
static int lookahead(int i) {
    int r0 = i / n, c0 = i % n;
    uint64_t full = (1ull << n) - 1, blkC = 0, blkD = 0, blkA = 0;
    int blkR = 0;
    for (int l = 0; l < nlines; l++) {
        if (lineEnd[l] < i) continue;
        int p = last[l];
        if (p < 0 || deg[p] < K) continue;
        if (l < n) blkR = 1;
        else if (l < 2 * n) blkC |= 1ull << (l - n);
        else if (l < 4 * n - 1) blkD |= 1ull << (l - 2 * n);
        else blkA |= 1ull << (l - (4 * n - 1));
    }
    uint64_t fc = 0, fd = 0, fa = 0, frow = 0;
    for (int r = r0; r < n; r++) {
        uint64_t m = full & ~blkC & ~(blkD >> (n - 1 - r)) & ~(blkA >> r);
        if (r == r0) { m &= ~((1ull << c0) - 1); if (blkR) m = 0; }
        if (m) frow |= 1ull << r;
        fc |= m; fd |= m << (n - 1 - r); fa |= m << r;
    }
    int doom = 0;
    for (int l = 0; l < nlines; l++) {
        if (lineEnd[l] < i || last[l] >= 0) continue;
        int f;
        if (l < n) f = (frow >> l) & 1;
        else if (l < 2 * n) f = (fc >> (l - n)) & 1;
        else if (l < 4 * n - 1) f = (fd >> (l - 2 * n)) & 1;
        else f = (fa >> (l - (4 * n - 1))) & 1;
        if (!f) doom++;
    }
    if (empty + doom > slack) return 0;
    int t = ((8 - K) * (Nmax - nq) - D) / 2;
    if (t > emptyOpen - doom) return 0;
    for (int p = 0; p < nq; p++) {
        int need = K - deg[p];
        if (need <= 0) continue;
        int have = 0;
        for (int k = 0; k < 4; k++) {
            int l = qline[p][k];
            if (last[l] != p || lineEnd[l] < i) continue;
            int f;
            if (k == 0) f = (frow >> l) & 1;
            else if (k == 1) f = (fc >> (l - n)) & 1;
            else if (k == 2) f = (fd >> (l - 2 * n)) & 1;
            else f = (fa >> (l - (4 * n - 1))) & 1;
            have += f;
        }
        if (have < need) return 0;
    }
    return 1;
}

/* Symmetry pruning: a solution is counted only if its row list is minimal
 * among its 8 images (rows compared as numbers, bit c = column c).  Row 0 of
 * the images t=1 and t=7 is column 0 / column n-1 read so that the most
 * significant bit comes from row 0; row 0 of t=4 is row 0 reversed.  Once
 * enough rows are known, an image whose row 0 is already smaller than ours
 * proves the configuration is not canonical. */
static int symPrune(int rowsDone) {
    uint32_t b0 = board[0];
    for (int t = 0; t < 3; t++) {
        int col = t == 0 ? 0 : n - 1;
        if (t == 2) {
            uint32_t rv = 0;
            for (int c = 0; c < n; c++) if (b0 >> c & 1) rv |= (uint32_t)(1u << (n - 1 - c));
            if (rv < b0) return 1;
            continue;
        }
        for (int r = 0; r < rowsDone; r++) {
            int ib = board[r] >> col & 1, bb = b0 >> (n - 1 - r) & 1;
            if (ib != bb) { if (ib < bb) return 1; break; }
        }
    }
    return 0;
}

static void search(int i) {
    if (i == splitDepth && jobs > 1) {
        if ((splitCounter++ % jobs) != job) return;
    }
    /* Exact invariant: with R = Nmax - nq queens still to come, D = total
     * degree deficit of placed queens, and f = number of currently empty open
     * lines that will receive a queen, 5R = D + 2f where
     * emptyOpen - (slack - empty) <= f <= emptyOpen. */
    {
        int t = (8 - K) * (Nmax - nq) - D;
        if (t < 0 || (t & 1)) return;
        t >>= 1;
        if (t > emptyOpen || t < emptyOpen - (slack - empty)) return;
    }
    if (i < ncell && !lookahead(i)) return;
    if (useSym && i % n == 0 && i > 0 && symPrune(i / n)) return;
    if (i == ncell) {
        solution();
        return;
    }
    const int *L = cellLine[i];
    int r = i / n, c = i % n;

    /* Option 1: place a queen at cell i. */
    {
        int q = nq, ok = 1;
        int prev[4];
        deg[q] = 0; opn[q] = 0; qcell[q] = i;
        for (int k = 0; k < 4; k++) qline[q][k] = L[k];
        for (int k = 0; k < 4; k++) {
            int l = L[k], p = last[l];
            prev[k] = p;
            if (p >= 0) {
                deg[p]++; opn[p]--; deg[q]++;
                if (deg[p] > K) ok = 0;
            } else emptyOpen--;
            last[l] = q;
            if (lineEnd[l] != i) opn[q]++;
        }
        if (deg[q] > K || deg[q] + opn[q] < K) ok = 0;
        if (ok) {
            int d0 = D;
            D += K - 2 * deg[q];
            nq++;
            board[r] |= (uint32_t)(1u << c);
            search(i + 1);
            board[r] &= (uint32_t)~(1u << c);
            nq--;
            D = d0;
        }
        for (int k = 3; k >= 0; k--) {
            int l = L[k], p = prev[k];
            last[l] = p;
            if (p >= 0) { deg[p]--; opn[p]++; } else emptyOpen++;
        }
    }

    /* Option 2: leave cell i empty. */
    {
        int ok = 1, closed[4], nc = 0, e0 = empty, eo0 = emptyOpen;
        for (int k = 0; k < 4; k++) {
            int l = L[k];
            if (lineEnd[l] != i) continue;
            int p = last[l];
            if (p < 0) {
                emptyOpen--;
                if (++empty > slack) ok = 0;
            } else {
                opn[p]--;
                closed[nc++] = p;
                if (deg[p] + opn[p] < K) ok = 0;
            }
        }
        if (ok) search(i + 1);
        for (int k = 0; k < nc; k++) opn[closed[k]]++;
        empty = e0;
        emptyOpen = eo0;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: q3 n [jobs job]\n"); return 1; }
    n = atoi(argv[1]); K = atoi(argv[2]); Nmax = atoi(argv[3]);
    if (getenv("NOSYM")) useSym = 0;
    if (argc >= 6) { jobs = atoi(argv[4]); job = atoi(argv[5]); }
    ncell = n * n;
    nlines = 6 * n - 2;
    /* (8-K) N = 2E: the number of empty lines is forced. */
    if (((8 - K) * Nmax) & 1) { printf("parity: no solutions\n"); return 0; }
    slack = nlines - (8 - K) * Nmax / 2;
    if (slack < 0) { printf("n=%d K=%d N=%d impossible\n", n, K, Nmax); return 0; }
    emptyOpen = nlines;
    D = 0;
    splitDepth = jobs > 1 ? (ncell < 3 * n ? ncell / 2 : 3 * n) : -1;
    for (int l = 0; l < 6 * MAXN; l++) { lineEnd[l] = -1; last[l] = -1; }
    for (int r = 0; r < n; r++)
        for (int c = 0; c < n; c++) {
            int i = r * n + c;
            int ls[4] = { r, n + c, 2 * n + (c - r + n - 1), 4 * n - 1 + (r + c) };
            for (int k = 0; k < 4; k++) {
                cellLine[i][k] = ls[k];
                lineEnd[ls[k]] = i;   /* row-major: last assignment is the end */
            }
        }
    search(0);
    printf("n=%d K=%d N=%d slack=%d jobs=%d job=%d total=%lld orbits=%lld\n",
           n, K, Nmax, slack, jobs, job, total, orbits);
    return 0;
}
