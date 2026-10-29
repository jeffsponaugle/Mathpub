/*
 * a355801.c -- number of k-sided regions in the "opposite-side chords in a
 *              square" figure: OEIS A355801
 * ==========================================================================
 *
 * Divide each side of a square into n equal parts and join each of the n-1
 * division points of a side by a straight segment to each of the n-1 division
 * points of the opposite side (see a355798.c).  A355801 is the irregular table
 * T(n,k) = number of regions with k sides, k >= 3, read by rows; row n ends at
 * its largest k.  OEIS has rows n = 1..14 in the data and 15..17 in the
 * example (Scott R. Shannon, 2022), and the comment that up to n = 50 no
 * region has more than 8 sides.
 *
 * The region shapes are needed, not just the vertex multiplicities that
 * a355798.c counts, so this program builds the whole figure -- one unit cell
 * at a time.
 *
 * CELLS
 * -----
 * Scale the square to [0,n]^2 and let N = n-1.  The chords are V(a,b) from
 * (a,0) to (b,n) and H(c,d) from (0,c) to (n,d), 1 <= a,b,c,d <= N.  The
 * chords V(a,a) and H(c,c) are the grid lines x = a and y = c, so every region
 * lies in one unit cell [i,i+1] x [j,j+1], 0 <= i,j < n.  Inside a cell the
 * figure is the arrangement of the sloped chords that cross the open cell,
 * clipped to the cell.  The cell walls are chords or sides of the square, so
 * every vertex of a cell's arrangement is a vertex of the whole figure, and a
 * region has the same corners in both.  Each region is convex, and every
 * vertex on its boundary is a corner: at an interior point all chords pass
 * straight through, and the only vertices on the square's boundary are the
 * division points and the corners.  So a k-gon is a region with k edges.
 *
 * The 8 symmetries of the square map the figure to itself (V(a,b) ->
 * V(n-a,n-b), V(b,a), H(a,b), ...) and permute the cells, so only one cell
 * per orbit is done, weighted by the orbit size (-a does all n^2 cells
 * instead, as a check).
 *
 * ONE CELL
 * --------
 * (1) Lines.  In cell coordinates (x-i, y-j) the chord V(a,b), s = b-a != 0,
 *     is  n x - s y = n(a-i) + s j,  and it crosses the open cell iff the
 *     right side lies strictly between the smallest and the largest value of
 *     n x - s y at the cell's corners.  That leaves at most two a per slope s,
 *     so the lines of a cell (up to about 6n) are found in O(n).  H(c,d) with
 *     t = d-c != 0 is  -t x + n y = n(c-j) + t i,  likewise.  The four walls
 *     are lines too (numbers 0..3: left, right, floor, ceiling).
 * (2) Points.  Every pair of lines is intersected exactly (Cramer's rule; all
 *     numerators are below 4n^2, denominators below 2n^2) and kept if the
 *     point is in the closed cell.  The point is recorded on both lines, with
 *     its parameter along each line (y for the V chords and the side walls,
 *     x for the H chords, floor and ceiling) as an exact fraction.
 * (3) Vertices.  Each line's points are sorted (bucket sort) by a double
 *     rounding of the parameter.  Rounding is monotone and equal fractions
 *     round equally, so different keys are already in the exact order, and
 *     neighbours with equal keys are checked to be exactly equal (64-bit cross
 *     multiplication); a run of equal keys is exactly one vertex.  A vertex on
 *     r lines shows up as one run on each of them; every entry knows the run
 *     of the same point on the other line, so from any vertex the walk can go
 *     on along any line through it.
 * (4) Regions.  A convex region has exactly one lowest (then leftmost)
 *     corner, the one where both of its sides point "up" (dy > 0, or dy = 0
 *     and dx > 0).  At each vertex take the upward ray of every line through
 *     it (dropping rays that leave the cell) and sort them by angle; every two
 *     consecutive rays bound one region whose lowest corner this is.  Walk
 *     around it counterclockwise -- along a line to its next vertex, then on
 *     along the ray through that vertex that turns most sharply to the left
 *     while staying in the cell -- and count the steps until the walk is back.
 *     The vertices are taken from the bottom of the cell to the top, so the
 *     walks stay within a thin band of the cell's data (much faster).
 *
 * CHECKS
 * ------
 * Per cell: Euler (V - E + F = 1) and sum of k over the regions = 2E - (number
 * of wall edges); the walk must close and never leave a line.  Per n: the
 * cells add up to the region, vertex and edge counts of the whole figure,
 * which must match A355798, A355799 and A355800 (embedded for n <= 40; for
 * larger n compare with the output of a355798, which shares no code with
 * this program), with sum_k T(n,k) = regions and sum_k k T(n,k) = 2 edges - 4n.
 *
 * USAGE
 * -----
 *   a355801 [-t T] [-a] [-q] N1 [N2]
 *       for n = N1..N2 print "n regions vertices edges T(n,3) T(n,4) ...",
 *       the row up to its largest k.  -a: all cells, no symmetry.  -t threads
 *       (default: all cores).  Timing and the status line go to stderr.
 *   a355801 selftest [-t T]
 *       rows n = 1..17 against A355801 and n = 1..40 against A355798..A355800;
 *       n <= 16 also with -a.
 *
 * Build: make (C11, pthreads; no other libraries).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>

typedef int64_t i64;

#define KMAX 64                 /* largest number of sides tallied */
#define NMAX 20000              /* keeps every product below 2^63 */

static int nthreads;
static int quiet;

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void die(const char *msg, i64 n)
{
    fprintf(stderr, "\nFATAL (n=%lld): %s\n", (long long)n, msg);
    exit(2);
}

static void *xrealloc(void *p, size_t sz)
{
    p = realloc(p, sz ? sz : 1);
    if (!p) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

/* floor(a/b), b > 0 */
static inline i64 fdiv(i64 a, i64 b)
{
    i64 q = a / b;
    return a % b < 0 ? q - 1 : q;
}

typedef struct {
    i64 A, B, C;        /* A x + B y = C in cell coordinates */
    int dx, dy;         /* direction of increasing parameter */
    int steep;          /* the parameter is y (else x) */
} line_t;

typedef struct {
    int l1, l2;         /* the two lines, l1 < l2 */
    int num1, num2;     /* parameter of the point on l1 and on l2 ... */
    int den;            /* ... over den > 0 */
} pair_t;

typedef struct {
    double key;         /* parameter, rounded */
    int code;           /* 2*pair + (0: entry on l1, 1: entry on l2) */
    int other;          /* the other line through the point */
} ent_t;

typedef struct {        /* an entry once the runs are known */
    int other;          /* the other line through the point */
    int twrun;          /* the run of the same point on that line */
} lnk_t;

typedef struct {        /* a run: one vertex on one line */
    int first;          /* its first entry (the next run's first ends it) */
    int vid;            /* the vertex, named by the smallest of its runs */
    int line;
    int flag;           /* the walls through the vertex */
} run_t;

typedef struct {
    int l, r, sg;       /* line, run of the vertex on it, direction (+-1) */
    i64 ex, ey;         /* the ray's direction vector */
} ray_t;

/* the four walls: 0 left, 1 right, 2 floor, 3 ceiling; flag bit 1 << wall */
static inline int in_cell(i64 ex, i64 ey, unsigned f)
{
    return !((f & 1 && ex < 0) || (f & 2 && ex > 0) || (f & 4 && ey < 0) || (f & 8 && ey > 0));
}

/* lines of cell (i,j); count only if ln == NULL */
static int cell_lines(i64 n, i64 i, i64 j, line_t *ln)
{
    i64 N = n - 1;
    int m = 4;
    if (ln) {
        ln[0] = (line_t){ 1, 0, 0, 0, 1, 1 };
        ln[1] = (line_t){ 1, 0, 1, 0, 1, 1 };
        ln[2] = (line_t){ 0, 1, 0, 1, 0, 0 };
        ln[3] = (line_t){ 0, 1, 1, 1, 0, 0 };
    }
    /* V(a,a+s): n x - s y = n(a-i) + s j must lie strictly between lo and hi */
    for (i64 s = 1 - N; s <= N - 1; s++) {
        if (!s) continue;
        i64 lo = s > 0 ? -s : 0, hi = s > 0 ? n : n - s, base = s * j;
        for (i64 a = i + fdiv(lo - base, n) + 1; n * (a - i) + base < hi; a++)
            if (a >= 1 && a <= N && a + s >= 1 && a + s <= N) {
                if (ln) ln[m] = (line_t){ n, -s, n * (a - i) + base, (int)s, (int)n, 1 };
                m++;
            }
    }
    /* H(c,c+t): -t x + n y = n(c-j) + t i, the same with x and y swapped */
    for (i64 t = 1 - N; t <= N - 1; t++) {
        if (!t) continue;
        i64 lo = t > 0 ? -t : 0, hi = t > 0 ? n : n - t, base = t * i;
        for (i64 c = j + fdiv(lo - base, n) + 1; n * (c - j) + base < hi; c++)
            if (c >= 1 && c <= N && c + t >= 1 && c + t <= N) {
                if (ln) ln[m] = (line_t){ -t, n, n * (c - j) + base, (int)n, (int)t, 0 };
                m++;
            }
    }
    return m;
}

/* ======================= one cell ======================= */

typedef struct job job_t;

#define NBY 1024                /* height bands for the order of the walks */

typedef struct {
    job_t *job;
    /* buffers, grown as needed */
    line_t *ln;
    int (*dir)[2];                      /* per line: direction */
    ray_t *ray;
    ent_t *tmp;
    int *start, *fill, *run0, *bc;
    size_t lcap;
    pair_t *pr;
    size_t pcap;
    ent_t *ent;                         /* per entry */
    lnk_t *lnk;
    int *roc;                           /* per entry code: its run */
    run_t *run;                         /* per run (at most one per entry) */
    int *vorder;
    size_t ecap;
    /* results, weighted by the orbit sizes */
    i64 T[KMAX + 1], F, V2, E2;
    int maxlines;
} work_t;

/* sort a line's entries by key: buckets over the key range, then insertion */
static void sort_line(ent_t *a, int k, ent_t *tmp, int *bc)
{
    double lo = k ? a[0].key : 0, hi = lo;
    for (int i = 1; i < k; i++) {
        if (a[i].key < lo) lo = a[i].key;
        if (a[i].key > hi) hi = a[i].key;
    }
    if (k >= 48 && hi > lo) {
        double sc = k / (hi - lo);
        memset(bc, 0, (k + 1) * sizeof(int));
        for (int i = 0; i < k; i++) {
            int b = (int)((a[i].key - lo) * sc);
            bc[(b < k ? b : k - 1) + 1]++;
        }
        for (int b = 0; b < k; b++) bc[b + 1] += bc[b];
        for (int i = 0; i < k; i++) {
            int b = (int)((a[i].key - lo) * sc);
            tmp[bc[b < k ? b : k - 1]++] = a[i];
        }
        memcpy(a, tmp, k * sizeof *a);
    }
    for (int i = 1; i < k; i++) {
        ent_t x = a[i];
        int j = i;
        while (j > 0 && x.key < a[j - 1].key) { a[j] = a[j - 1]; j--; }
        a[j] = x;
    }
}

/* walk counterclockwise around the region to the left of the ray that leaves
   the vertex at run r of line l in direction sg; return its number of sides */
static int walk(const work_t *w, int l, int r, int sg, int target, int limit, i64 n)
{
    const int (*dir)[2] = (const int (*)[2])w->dir;
    const run_t *run = w->run;
    const lnk_t *lnk = w->lnk;
    const int *run0 = w->run0;
    int steps = 0;
    for (;;) {
        r += sg;
        if (r < run0[l] || r >= run0[l + 1]) die("walk ran off a line", n);
        if (++steps > limit) die("walk does not close", n);
        const run_t *q = &run[r];
        if (q->vid == target) return steps;
        i64 dx = sg * dir[l][0], dy = sg * dir[l][1];
        unsigned f = q->flag;
        int bl = -1, bs = 0, br = 0;
        i64 bx = 0, by = 0;
        for (int p = q->first; p < q[1].first; p++) {
            int o = lnk[p].other, s2 = 1;
            i64 ox = dir[o][0], oy = dir[o][1], c = dx * oy - dy * ox;
            if (!c) die("parallel lines meet", n);
            if (c < 0) { s2 = -1; ox = -ox; oy = -oy; }     /* the left-turning ray */
            if (!in_cell(ox, oy, f)) continue;
            if (bl < 0 || bx * oy - by * ox > 0) {           /* sharper than the best */
                bl = o; bs = s2; br = lnk[p].twrun; bx = ox; by = oy;
            }
        }
        if (bl < 0) die("walk reached a dead end", n);
        l = bl; sg = bs; r = br;
    }
}

static void do_cell(work_t *w, i64 n, i64 ci, i64 cj, i64 wt)
{
    /* (1) lines */
    size_t lneed = 8 * (size_t)n + 8;
    if (w->lcap < lneed) {
        w->lcap = lneed;
        w->ln = xrealloc(w->ln, lneed * sizeof *w->ln);
        w->dir = xrealloc(w->dir, lneed * sizeof *w->dir);
        w->ray = xrealloc(w->ray, lneed * sizeof *w->ray);
        w->tmp = xrealloc(w->tmp, lneed * sizeof *w->tmp);
        w->start = xrealloc(w->start, (lneed + 1) * sizeof(int));
        w->fill = xrealloc(w->fill, (lneed + 1) * sizeof(int));
        w->run0 = xrealloc(w->run0, (lneed + 1) * sizeof(int));
        w->bc = xrealloc(w->bc, (lneed + 2) * sizeof(int));
    }
    line_t *ln = w->ln;
    int m = cell_lines(n, ci, cj, ln);
    if (m > w->maxlines) w->maxlines = m;
    for (int l = 0; l < m; l++) { w->dir[l][0] = ln[l].dx; w->dir[l][1] = ln[l].dy; }

    /* (2) points */
    int *cnt = w->fill;
    memset(cnt, 0, m * sizeof(int));
    size_t np = 0;
    for (int a = 0; a < m; a++) {
        const line_t *p = &ln[a];
        for (int b = a + 1; b < m; b++) {
            const line_t *q = &ln[b];
            i64 det = p->A * q->B - q->A * p->B;
            if (!det) continue;
            i64 xn = p->C * q->B - q->C * p->B, yn = p->A * q->C - q->A * p->C;
            if (det < 0) { det = -det; xn = -xn; yn = -yn; }
            if (xn < 0 || xn > det || yn < 0 || yn > det) continue;
            if (np == w->pcap) {
                w->pcap = w->pcap ? 2 * w->pcap : 1 << 16;
                w->pr = xrealloc(w->pr, w->pcap * sizeof *w->pr);
            }
            w->pr[np++] = (pair_t){ a, b, (int)(p->steep ? yn : xn), (int)(q->steep ? yn : xn),
                                    (int)det };
            cnt[a]++; cnt[b]++;
        }
    }
    const pair_t *pr = w->pr;

    /* (3) vertices: sort each line's points, group equal ones into runs */
    size_t E = 2 * np;
    if (E + 1 > w->ecap) {
        w->ecap = E + 1;
        w->ent = xrealloc(w->ent, w->ecap * sizeof *w->ent);
        w->lnk = xrealloc(w->lnk, w->ecap * sizeof *w->lnk);
        w->roc = xrealloc(w->roc, w->ecap * sizeof(int));
        w->run = xrealloc(w->run, (w->ecap + 1) * sizeof *w->run);
        w->vorder = xrealloc(w->vorder, w->ecap * sizeof(int));
    }
    int *start = w->start, *fill = w->fill, *run0 = w->run0, *roc = w->roc;
    ent_t *ent = w->ent;
    lnk_t *lnk = w->lnk;
    run_t *run = w->run;
    int s = 0;
    for (int l = 0; l < m; l++) { start[l] = s; s += cnt[l]; fill[l] = start[l]; }
    start[m] = s;
    for (size_t q = 0; q < np; q++) {
        ent[fill[pr[q].l1]++] = (ent_t){ (double)pr[q].num1 / pr[q].den, (int)(2 * q), pr[q].l2 };
        ent[fill[pr[q].l2]++] = (ent_t){ (double)pr[q].num2 / pr[q].den, (int)(2 * q + 1), pr[q].l1 };
    }
    for (int l = 0; l < m; l++) sort_line(ent + start[l], start[l + 1] - start[l], w->tmp, w->bc);
    int R = 0;
    for (int l = 0; l < m; l++) {
        run0[l] = R;
        for (int p = start[l]; p < start[l + 1]; p++) {
            if (p == start[l] || ent[p].key != ent[p - 1].key) {
                run[R].first = p;
                run[R].line = l;
                R++;
            } else {        /* equal keys: the fractions must be equal too */
                const pair_t *a = &pr[ent[p - 1].code >> 1], *b = &pr[ent[p].code >> 1];
                i64 na = ent[p - 1].code & 1 ? a->num2 : a->num1;
                i64 nb = ent[p].code & 1 ? b->num2 : b->num1;
                if (na * b->den != nb * a->den) die("two points round to the same key", n);
            }
            roc[ent[p].code] = R - 1;
        }
        if (R - run0[l] < 2) die("a line with fewer than two points in the cell", n);
    }
    run0[m] = R;
    run[R].first = (int)E;
    for (size_t p = 0; p < E; p++)
        lnk[p] = (lnk_t){ ent[p].other, roc[ent[p].code ^ 1] };
    for (int r = 0; r < R; r++) {
        int v = r, l = run[r].line;
        unsigned f = l < 4 ? 1u << l : 0;
        for (int p = run[r].first; p < run[r + 1].first; p++) {
            if (lnk[p].twrun < v) v = lnk[p].twrun;
            if (lnk[p].other < 4) f |= 1u << lnk[p].other;
        }
        run[r].vid = v;
        run[r].flag = (int)f;
    }

    /* (4) regions, each from its lowest corner; vertices in bands by height */
    int ycnt[NBY + 1] = { 0 }, *yb = roc, *vorder = w->vorder, nv = 0;
    i64 Vopen = 0, Vedge = 0;
    for (int r = 0; r < R; r++) {
        if (run[r].vid != r) continue;
        const line_t *L = &ln[run[r].line];
        double y = ent[run[r].first].key;
        if (!L->steep) y = (L->C - L->A * y) / (double)L->B;
        int b = (int)(y * NBY);
        b = b < 0 ? 0 : b >= NBY ? NBY - 1 : b;
        yb[r] = b;
        ycnt[b + 1]++;
        int walls = __builtin_popcount(run[r].flag);
        if (walls == 0) Vopen++;
        else if (walls == 1) Vedge++;
        nv++;
    }
    for (int b = 0; b < NBY; b++) ycnt[b + 1] += ycnt[b];
    for (int r = 0; r < R; r++)
        if (run[r].vid == r) vorder[ycnt[yb[r]]++] = r;
    i64 cntk[KMAX + 1] = { 0 }, Fc = 0, sumk = 0;
    ray_t *ray = w->ray;
    for (int t = 0; t < nv; t++) {
        int r = vorder[t], l = run[r].line, nr = 0;
        unsigned f = run[r].flag;
        for (int p = run[r].first - 1; p < run[r + 1].first; p++) {
            int ll = p < run[r].first ? l : lnk[p].other;
            int rr = p < run[r].first ? r : lnk[p].twrun, sg = 1;
            i64 ex = w->dir[ll][0], ey = w->dir[ll][1];
            if (ey < 0 || (ey == 0 && ex < 0)) { sg = -1; ex = -ex; ey = -ey; }
            if (!in_cell(ex, ey, f)) continue;
            int k = nr++;               /* insert, by angle */
            while (k > 0 && ray[k - 1].ex * ey - ray[k - 1].ey * ex < 0) {
                ray[k] = ray[k - 1];
                k--;
            }
            ray[k] = (ray_t){ ll, rr, sg, ex, ey };
        }
        for (int k = 0; k + 1 < nr; k++) {
            int sides = walk(w, ray[k].l, ray[k].r, ray[k].sg, r, m, n);
            if (sides > KMAX) die("region with more than KMAX sides", n);
            cntk[sides]++;
            Fc++;
            sumk += sides;
        }
    }

    i64 Ec = R - m, Ewall = run0[4] - 4;
    if (nv - Ec + Fc != 1) die("Euler's formula fails in a cell", n);
    if (sumk != 2 * Ec - Ewall) die("sides do not add up to the edges in a cell", n);
    for (int k = 0; k <= KMAX; k++) w->T[k] += wt * cntk[k];
    w->F += wt * Fc;
    w->V2 += wt * (2 * Vopen + Vedge);      /* wall points are shared by 2 cells */
    w->E2 += wt * (2 * Ec - Ewall);         /* wall edges likewise */
}

/* ======================= all cells ======================= */

struct job {
    i64 n;
    i64 *cell;          /* (i << 32 | j), costliest first */
    i64 *wt;
    int ncells;
    atomic_int next, done;
};

static void *worker(void *arg)
{
    work_t *w = arg;
    job_t *job = w->job;
    int k;
    while ((k = atomic_fetch_add(&job->next, 1)) < job->ncells) {
        do_cell(w, job->n, job->cell[k] >> 32, job->cell[k] & 0xffffffff, job->wt[k]);
        atomic_fetch_add(&job->done, 1);
    }
    return NULL;
}

typedef struct {
    i64 n, regions, vertices, edges;
    i64 T[KMAX + 1];
    int kmax, maxlines, ncells;
} result_t;

static int cmp_cost(const void *x, const void *y)
{
    i64 a = ((const i64 *)x)[0], b = ((const i64 *)y)[0];
    return a < b ? 1 : a > b ? -1 : 0;
}

static result_t compute(i64 n, int all, work_t *W)
{
    if (n > NMAX) die("n too large", n);
    job_t job;
    job.n = n;
    /* one cell per orbit of the symmetry group (or every cell with -a) */
    i64 (*tmp)[3] = xrealloc(NULL, (size_t)n * n * sizeof *tmp);
    int nc = 0;
    for (i64 i = 0; i < n; i++)
        for (i64 j = 0; j < n; j++) {
            i64 wt = 1;
            if (!all) {
                i64 I = n - 1 - i, J = n - 1 - j;
                i64 img[8][2] = { { i, j }, { I, j }, { i, J }, { I, J },
                                  { j, i }, { J, i }, { j, I }, { J, I } };
                int canon = 1, distinct = 0;
                for (int g = 0; g < 8; g++) {
                    if (img[g][0] < i || (img[g][0] == i && img[g][1] < j)) canon = 0;
                    int seen = 0;
                    for (int h = 0; h < g; h++)
                        if (img[h][0] == img[g][0] && img[h][1] == img[g][1]) seen = 1;
                    distinct += !seen;
                }
                if (!canon) continue;
                wt = distinct;
            }
            i64 m = cell_lines(n, i, j, NULL);
            tmp[nc][0] = m * m;
            tmp[nc][1] = i << 32 | j;
            tmp[nc][2] = wt;
            nc++;
        }
    qsort(tmp, nc, sizeof *tmp, cmp_cost);
    job.cell = xrealloc(NULL, nc * sizeof(i64));
    job.wt = xrealloc(NULL, nc * sizeof(i64));
    i64 wsum = 0;
    for (int k = 0; k < nc; k++) {
        job.cell[k] = tmp[k][1];
        job.wt[k] = tmp[k][2];
        wsum += tmp[k][2];
    }
    free(tmp);
    if (wsum != n * n) die("cell weights do not add up to n^2", n);
    job.ncells = nc;
    atomic_init(&job.next, 0);
    atomic_init(&job.done, 0);

    pthread_t th[256];
    double t0 = now(), last = t0;
    int status = !quiet && isatty(2);
    for (int k = 0; k < nthreads; k++) {
        W[k].job = &job;
        memset(W[k].T, 0, sizeof W[k].T);
        W[k].F = W[k].V2 = W[k].E2 = 0;
        W[k].maxlines = 0;
        pthread_create(&th[k], NULL, worker, &W[k]);
    }
    while (atomic_load(&job.done) < nc) {
        usleep(now() - t0 < 0.2 ? 1000 : 20000);
        double t = now();
        if (status && t - t0 > 2 && t - last > 1) {
            fprintf(stderr, "\r  n=%lld: %d/%d cells, %.0f s", (long long)n,
                    atomic_load(&job.done), nc, t - t0);
            last = t;
        }
    }
    for (int k = 0; k < nthreads; k++)
        pthread_join(th[k], NULL);
    if (status && now() - t0 > 2)
        fprintf(stderr, "\r%60s\r", "");
    free(job.cell);
    free(job.wt);

    result_t res;
    memset(&res, 0, sizeof res);
    i64 F = 0, V2 = 0, E2 = 0;
    for (int k = 0; k < nthreads; k++) {
        for (int s = 0; s <= KMAX; s++) res.T[s] += W[k].T[s];
        F += W[k].F;
        V2 += W[k].V2;
        E2 += W[k].E2;
        if (W[k].maxlines > res.maxlines) res.maxlines = W[k].maxlines;
    }
    if ((V2 | E2) & 1) die("shared wall points or edges counted an odd number of times", n);
    res.n = n;
    res.ncells = nc;
    res.regions = F;
    res.vertices = V2 / 2 + (n + 1) * (n + 1);   /* + the grid points */
    res.edges = E2 / 2 + 2 * n;                  /* + half the 4n boundary edges */
    i64 s0 = 0, s1 = 0;
    for (int s = 0; s <= KMAX; s++) {
        s0 += res.T[s];
        s1 += s * res.T[s];
        if (res.T[s]) res.kmax = s;
    }
    if (res.T[0] || res.T[1] || res.T[2]) die("region with fewer than 3 sides", n);
    if (s0 != res.regions || s1 != 2 * res.edges - 4 * n)
        die("k-gon counts do not add up", n);
    if (res.vertices - res.edges + res.regions != 1) die("Euler's formula fails", n);
    return res;
}

/* ======================= driver ======================= */

/* A355801, rows n = 1..17 (data and example) */
static const int oeis_len[] = { 2, 2, 2, 3, 6, 4, 6, 5, 4, 5, 6, 5, 6, 6, 6, 6, 6 };
static const i64 oeis_T[] = { 0, 1, 0, 4, 12, 12, 56, 32, 16, 156, 124, 24, 8, 0, 4,
    384, 228, 72, 28, 716, 648, 144, 68, 8, 4, 1312, 1144, 240, 112, 8,
    2244, 1912, 528, 256, 3528, 3072, 696, 360, 16, 5012, 5536, 1296, 524, 48, 28,
    7696, 6596, 1960, 572, 16, 10340, 11448, 2968, 1028, 160, 24,
    14520, 14428, 3872, 1156, 104, 8, 19588, 19156, 5296, 2052, 160, 8,
    25392, 26112, 7160, 2152, 208, 24, 31820, 37244, 9936, 3240, 488, 64 };
/* A355798, A355799 (n = 1..40), A355800 (n = 1..39) */
static const i64 oeis_R[] = { 1, 4, 24, 104, 316, 712, 1588, 2816, 4940, 7672,
    12444, 16840, 25968, 34088, 46260, 61048, 82792, 98984, 133032, 156072,
    196236, 239048, 298292, 334032, 417072, 483856, 570200, 649816, 786412,
    850000, 1037628, 1145424, 1311536, 1485880, 1677660, 1828360, 2158192,
    2357376, 2623604, 2852688 };
static const i64 oeis_V[] = { 4, 9, 25, 93, 277, 597, 1405, 2421, 4357, 6661,
    11261, 14593, 23625, 30121, 41453, 54477, 75985, 87677, 122433, 139461,
    177965, 216017, 275733, 298805, 383497, 439909, 522473, 588597, 729501,
    763149, 963573, 1045701, 1204481, 1361789, 1546309, 1657125, 2009113,
    2166617, 2418733, 2602789 };
static const i64 oeis_E[] = { 4, 12, 48, 196, 592, 1308, 2992, 5236, 9296,
    14332, 23704, 31432, 49592, 64208, 87712, 115524, 158776, 186660, 255464,
    295532, 374200, 455064, 574024, 632836, 800568, 923764, 1092672, 1238412,
    1515912, 1613148, 2001200, 2191124, 2516016, 2847668, 3223968, 3485484,
    4167304, 4523992, 5042336 };

static void print_row(FILE *fp, const result_t *r)
{
    fprintf(fp, "%lld %lld %lld %lld", (long long)r->n, (long long)r->regions,
            (long long)r->vertices, (long long)r->edges);
    for (int k = 3; k <= r->kmax; k++) fprintf(fp, " %lld", (long long)r->T[k]);
    fprintf(fp, "\n");
}

static int selftest(work_t *W)
{
    int bad = 0, nrows = sizeof oeis_len / sizeof *oeis_len;
    int nR = sizeof oeis_R / sizeof *oeis_R, nE = sizeof oeis_E / sizeof *oeis_E;
    const i64 *row = oeis_T;
    for (int n = 1; n <= nR; n++) {
        result_t r = compute(n, 0, W);
        int ok = r.regions == oeis_R[n - 1] && r.vertices == oeis_V[n - 1]
                 && (n > nE || r.edges == oeis_E[n - 1]);
        if (n <= nrows) {
            int len = oeis_len[n - 1];
            ok &= r.kmax == len + 2;
            for (int k = 0; k < len; k++) ok &= r.T[k + 3] == row[k];
            row += len;
        }
        if (n <= 16) {
            result_t a = compute(n, 1, W);
            ok &= !memcmp(a.T, r.T, sizeof r.T) && a.regions == r.regions
                  && a.vertices == r.vertices && a.edges == r.edges;
        }
        if (!ok) {
            bad++;
            printf("n=%d MISMATCH: ", n);
            print_row(stdout, &r);
        }
    }
    if (bad) printf("selftest FAILED (%d of %d)\n", bad, nR);
    else printf("selftest passed: rows n = 1..%d agree with A355801, n = 1..%d with "
                "A355798, A355799, A355800 (edges to n = %d); all cells = symmetric "
                "cells for n <= 16\n", nrows, nR, nE);
    return bad != 0;
}

static void usage(void)
{
    fprintf(stderr,
        "usage: a355801 [-t T] [-a] [-q] N1 [N2]\n"
        "       a355801 selftest [-t T]\n");
    exit(1);
}

int main(int argc, char **argv)
{
    int all = 0, test = 0, npos = 0;
    i64 n1 = 0, n2 = 0;
    nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    for (int k = 1; k < argc; k++) {
        if (!strcmp(argv[k], "-t") && k + 1 < argc) nthreads = atoi(argv[++k]);
        else if (!strcmp(argv[k], "-a")) all = 1;
        else if (!strcmp(argv[k], "-q")) quiet = 1;
        else if (!strcmp(argv[k], "selftest")) test = 1;
        else if (argv[k][0] != '-' && npos < 2) {
            if (npos++ == 0) n1 = atoll(argv[k]); else n2 = atoll(argv[k]);
        } else usage();
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 256) nthreads = 256;
    work_t *W = calloc(nthreads, sizeof *W);
    if (!W) die("out of memory", 0);
    if (test) return selftest(W);
    if (npos == 0 || n1 < 1) usage();
    if (npos == 1) n2 = n1;

    for (i64 n = n1; n <= n2; n++) {
        double t0 = now();
        result_t r = compute(n, all, W);
        if (!quiet)
            fprintf(stderr, "n=%lld: %.3f s, %d cells, up to %d lines per cell, max %d sides\n",
                    (long long)n, now() - t0, r.ncells, r.maxlines, r.kmax);
        print_row(stdout, &r);
        fflush(stdout);
    }
    return 0;
}
