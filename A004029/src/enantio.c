/*
 * enantio.c -- space-group counts per geometric crystal class, on top of CARAT
 *
 * PURPOSE
 *   For each geometric crystal class (Q-class) of finite subgroups of GL_n(Z),
 *   count the space-group types it contains
 *     - up to affine conjugacy                     ("affine", OEIS A004029),
 *     - up to orientation-preserving conjugacy    ("proper", OEIS A006227);
 *   the difference is the number of enantiomorphic pairs (OEIS A395859).
 *   This is the first of the project's two counting programs.  It uses
 *   CARAT's library for everything except the orbit counting.  The second
 *   program, zverify.cpp, shares no code with CARAT and produces the numbers
 *   reported in the README; the two agree except where CARAT's on-the-fly
 *   presentation is wrong (KNOWN ISSUES).  enantio is also the tool that
 *   splits Q-classes into Z-classes and writes them to disk for zverify
 *   (option -k).
 *
 * BACKGROUND
 *   A space group R with translation lattice L = Z^n has point group
 *   G = R/L <= GL_n(Z).  For a fixed G (an arithmetic class, or Z-class) the
 *   space groups with point group G correspond to the elements of the finite
 *   abelian group H = H^1(G, Q^n/Z^n), and two of them are affinely
 *   equivalent iff they lie in one orbit of the normalizer N = N_{GL_n(Z)}(G)
 *   acting on H (Zassenhaus).  Orientation-preserving equivalence uses
 *   N+ = N cap SL_n(Z) instead.  Let N act on H x {+1,-1} by
 *   n.(x, s) = (n.x, det(n) s).  The number of orbits equals #(N+-orbits on
 *   H) if N != N+, and 2 #(N-orbits on H) if N = N+ (then the arithmetic
 *   class itself is chiral); either way it is the number of
 *   orientation-preserving types.  So, per Z-class,
 *       affine = #orbits(N on H),   proper = #orbits(N on H x {+-1}),
 *       pairs  = proper - affine,
 *   and summing over the Z-classes of a Q-class gives the Q-class totals.
 *
 * ALGORITHM (per Q-class)
 *   1. q2z() (CARAT) splits the Q-class into Z-classes and returns, for each
 *      representative G, generators of its normalizer N in GL_n(Z).
 *   2. pres() (CARAT) computes a presentation of G; cohomology() (CARAT,
 *      Zassenhaus algorithm) computes H = Z/d_1 x ... x Z/d_m with
 *      d_i | d_{i+1}; normalop() (CARAT) gives each normalizer generator's
 *      action on H as an m x m matrix acting on coordinate columns.
 *   3. Orbits are counted by this file's own code: by breadth-first search
 *      over H x {+-1} when |H| <= 2^16 (explicit_orbits), otherwise by
 *      Burnside's lemma over the image of N in Aut(H) x {+-1} (burnside),
 *      falling back to the explicit method up to 2^EXPLICIT_LOG2 elements.
 *
 * INPUT
 *   CARAT bravais_TYP files: Q-class representatives (the catalog files
 *   group.N / min.N / max.N), or with -j Z-class representatives that
 *   already carry normalizer generators.
 *
 * OUTPUT (stdout), one tab-separated line per input file
 *   file  #Z-classes  affine  proper  pairs  improper  badZ  seconds
 *   improper = 1 if the point group contains an element of determinant -1
 *   (then every orbit is fixed by an orientation-reversing element and
 *   pairs = 0).  badZ = number of Z-classes in which the action on H of
 *   some normalizer generator, as computed by CARAT, is not an automorphism
 *   of H; their counts are unreliable (KNOWN ISSUES).
 *   With -w, one line per Z-class goes to stderr:
 *   "Z  file  k  affine  proper  method=0|1|2  log2H=..  image=..  bad=..",
 *   method 0 = trivial H, 1 = explicit, 2 = Burnside.
 *
 * OPTIONS (letters chosen to avoid those that CARAT's library reads itself)
 *   -x=k  explicit-enumeration limit 2^k for the fallback (default 22)
 *   -y=n  maximum size of the image of N in Aut(H) for Burnside (default
 *         3000000); also capped so that the element store stays below ~768 MB
 *   -z    cross-check: run both counting methods when feasible and compare;
 *         also compares fixcount() with brute force for |H| <= 2^14
 *   -m    skip Q-classes whose point group contains det -1 elements (they
 *         have no enantiomorphs); prints -1 for their counts
 *   -w    per-Z-class lines on stderr
 *   -j    inputs are Z-class representatives with normalizers (no q2z)
 *   -e    dump H and the normalizer action matrices to stderr (debugging)
 *   -k    only split into Z-classes and write them to $ENANTIO_DUMP_DIR
 *   -b    only print CARAT's H^1 per Z-class ("H  file  k  d1xd2x...")
 *
 * ENVIRONMENT
 *   CARAT_DIR         CARAT installation; its tables are not needed by the
 *                     library functions used here
 *   ENANTIO_DUMP_DIR  if set, every Z-class representative (generators,
 *                     forms and normalizer generators) is written to
 *                     $ENANTIO_DUMP_DIR/<family>__<name>__Z<k>, with the
 *                     characters ; , and apostrophe in the family replaced by
 *                     s, c and p
 *
 * EXIT STATUS
 *   0 success; 1 usage error; 2 fatal inconsistency (die()); 3 a Z-class too
 *   large for both counting methods.  CARAT library routines may also exit
 *   (usually with status 3) or crash on input they cannot handle, e.g. 1x1
 *   groups (segmentation fault) or a few 7-dimensional groups ("matrix is
 *   singular. Can't invert").
 *
 * KNOWN ISSUES (found with this program; see README)
 *   For 10 of the 85308 six-dimensional Z-classes the presentation computed
 *   on the fly makes cohomology() return a wrong H, sometimes too large and
 *   sometimes too small; normalop() may then return non-automorphisms, which
 *   check_aut() reports as BADGEN.  One of them (group.5428, Z-class 3)
 *   changes a count (6 instead of 4).  With the catalog's stored
 *   presentations CARAT gets all 10 right, and zverify.cpp, which needs no
 *   presentation, does too.
 *
 * BUILD
 *   make enantio      (links CARAT's libfunctions.a and GMP)
 */

#include <typedef.h>
#include <getput.h>
#include <matrix.h>
#include <gmp.h>
#include <zass.h>
#include <longtools.h>
#include <presentation.h>
#include <base.h>
#include <bravais.h>
#include <ZZ.h>
#include <datei.h>
#include <tools.h>

#include <stdint.h>
#include <sys/time.h>

typedef unsigned __int128 u128;

/*
 * Run-time options, set once in main() from the command line (see OPTIONS
 * above).  EXPLICIT_LOG2 and MAX_IMAGE bound the two counting methods; the
 * other variables are on/off flags for the output modes.
 */
static int EXPLICIT_LOG2 = 22;
static long MAX_IMAGE = 3000000;
static int CROSSCHECK = 0;
static int MINIMAL = 0;
static int ZLINES = 0;
static int DUMP = 0;
static int ZFILES = 0;
static int DUMPONLY = 0;
static int COHOONLY = 0;

/*
 * now -- wall-clock time in seconds (gettimeofday), for the timing column.
 */
static double now(void)
{
    struct timeval tv;
    gettimeofday(&tv, NULL);
    return tv.tv_sec + 1e-6 * tv.tv_usec;
}

/*
 * die -- report an unrecoverable inconsistency and terminate.
 *   msg   what went wrong
 *   file  input file being processed (may be NULL)
 * Prints "enantio: FATAL: <msg> (<file>)" to stderr and exits with status 2;
 * never returns.  Used for conditions under which a count would be wrong
 * (non-unimodular matrices, Burnside sums not divisible, a mismatch between
 * the two counting methods, out of memory, ...).
 */
static void die(const char *msg, const char *file)
{
    fprintf(stderr, "enantio: FATAL: %s (%s)\n", msg, file ? file : "");
    exit(2);
}

/*
 * u128str -- decimal string of an unsigned 128-bit integer.
 *   x    value
 *   buf  caller's buffer of at least 40 bytes (2^128 has 39 digits)
 * Returns buf, NUL-terminated.  Needed because printf has no 128-bit format.
 */
static char *u128str(u128 x, char *buf)
{
    char tmp[64];
    int n = 0;
    if (x == 0) tmp[n++] = '0';
    while (x) { tmp[n++] = '0' + (int)(x % 10); x /= 10; }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    buf[n] = 0;
    return buf;
}

/*
 * det_ll -- exact determinant of a square integer matrix (CARAT matrix_TYP).
 *   A  n x n matrix with n <= 16 (entries in A->array.SZ)
 * Returns det(A); 0 for a singular matrix.
 * Method: fraction-free Gaussian elimination (Bareiss), in which every
 * division is exact; intermediate values are 128-bit.
 * Failure modes: dies if A is not square or n > 16.  The result is
 * truncated to 64 bits, which is irrelevant here: it is only used for
 * matrices in GL_n(Z), whose determinant is +1 or -1.
 */
static long long det_ll(matrix_TYP *A)
{
    int n = A->rows;
    __int128 M[16][16], prev = 1;
    int sign = 1;
    if (n > 16 || A->cols != n) die("det_ll: bad matrix", NULL);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) M[i][j] = A->array.SZ[i][j];
    for (int k = 0; k < n - 1; k++) {
        if (M[k][k] == 0) {
            int p = -1;
            for (int i = k + 1; i < n; i++) if (M[i][k] != 0) { p = i; break; }
            if (p < 0) return 0;
            for (int j = 0; j < n; j++) { __int128 t = M[k][j]; M[k][j] = M[p][j]; M[p][j] = t; }
            sign = -sign;
        }
        for (int i = k + 1; i < n; i++)
            for (int j = k + 1; j < n; j++)
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) / prev;
        prev = M[k][k];
    }
    return sign * (long long)M[n - 1][n - 1];
}

/*
 * det_sign -- determinant of a matrix in GL_n(Z): returns +1 or -1.
 * Dies ("matrix is not unimodular") if |det A| != 1, which would mean that a
 * point-group or normalizer generator does not lie in GL_n(Z).
 */
static int det_sign(matrix_TYP *A)
{
    long long d = det_ll(A);
    if (d != 1 && d != -1) die("matrix is not unimodular", NULL);
    return (int)d;
}

/* ------------------------------------------------------------------------ */
/* the cohomology group H = Z/d[0] x ... x Z/d[m-1], d[i] | d[i+1]           */

/*
 * H = H^1(G, Q^n/Z^n) is kept in Smith normal form,
 *     H = Z/d[0] x ... x Z/d[m-1],   1 < d[0] | d[1] | ... | d[m-1].
 * An element is a coordinate vector x with 0 <= x[i] < d[i].  An
 * endomorphism is an m x m integer matrix A acting on columns,
 *     (A x)[r] = sum_c A[r][c] x[c]  mod d[r],
 * which is well defined iff d[r] divides A[r][c] * d[c] for all r, c.
 * MAXM bounds the rank m (the largest rank in dimension 6 is 30).
 */
#define MAXM 96

typedef struct {
    int m;
    int d[MAXM];
    int L;              /* exponent = d[m-1] */
    double log2h;       /* log2 |H| */
} hgrp;

/*
 * genset -- generators of the image of N in Aut(H) x {+1,-1}: for each
 * generator, its action A on H (m*m entries, row-major, reduced mod d[row])
 * and its sign s = determinant of the normalizer element.  The matrices are
 * heap-allocated and owned by the set (released by gs_free).
 */
typedef struct {
    int n;
    int cap;
    int **A;            /* m*m row-major, entries in [0,d[row]) */
    int *s;             /* determinant sign */
} genset;

/*
 * gs_has -- does the set already contain the pair (A, s)?
 *   mm = m*m, the number of matrix entries.
 * Linear scan.  Used to drop duplicate generators: normalizers often have
 * dozens of generators that act identically on H, and every duplicate would
 * slow down both counting methods.
 */
static int gs_has(const genset *g, const int *A, int s, int mm)
{
    for (int i = 0; i < g->n; i++)
        if (g->s[i] == s && memcmp(g->A[i], A, sizeof(int) * mm) == 0) return 1;
    return 0;
}

/*
 * gs_add -- append the pair (A, s); the set takes ownership of A.
 * The arrays grow by doubling.  realloc failure is not checked (a crash).
 */
static void gs_add(genset *g, int *A, int s)
{
    if (g->n == g->cap) {
        g->cap = g->cap ? 2 * g->cap : 16;
        g->A = realloc(g->A, g->cap * sizeof(int *));
        g->s = realloc(g->s, g->cap * sizeof(int));
    }
    g->A[g->n] = A;
    g->s[g->n] = s;
    g->n++;
}

/* gs_free -- release all matrices and the arrays of a genset. */
static void gs_free(genset *g)
{
    for (int i = 0; i < g->n; i++) free(g->A[i]);
    free(g->A);
    free(g->s);
}

/*
 * fixcount -- number of fixed points of an endomorphism A of H,
 *             |Fix(A)| = |ker(A - 1)|.
 *   H  the group (moduli d[0..m-1], exponent L = d[m-1])
 *   A  m*m action matrix, row-major, assumed well defined on H
 * Returns |ker(A - 1)| as a 128-bit integer.
 *
 * Method: for an endomorphism of a finite group |ker| = |coker|, and
 *     coker(A - 1) = Z^m / ((A - 1) Z^m + diag(d) Z^m),
 * so the answer is the index of the lattice spanned by the columns of
 * [A - 1 | diag(d)], the product of its elementary divisors.  The index is
 * found by column-wise Hermite elimination, one row r at a time: all active
 * columns with a nonzero entry in row r are combined (extended gcd) into a
 * single pivot column, whose row-r entry a contributes the factor
 * g = gcd(a, L).  Since L*e_k lies in the lattice for every k, all arithmetic
 * is done mod L; the lattice vector Q = (-L/g) * pivot, which is 0 in row r
 * but not necessarily below it, is appended as a new column so that no
 * lattice vector is lost when the pivot column is retired.
 * Cost O(m^3).  Called for every element of the image in burnside() and by
 * check_aut().  Failure mode: more than 3m+1 columns would indicate a bug
 * (dies).
 */
static u128 fixcount(const hgrp *H, const int *A)
{
    int m = H->m;
    long long L = H->L;
    /* columns: m of (A-1), m of diag(d), plus up to m extra */
    int maxc = 3 * m + 1;
    long long *C = malloc(sizeof(long long) * maxc * m);
    int *active = malloc(sizeof(int) * maxc);
    int nc = 0;
#define COL(c, r) C[(c) * m + (r)]
    for (int c = 0; c < m; c++, nc++) {
        for (int r = 0; r < m; r++) {
            long long v = A[r * m + c] - (r == c ? 1 : 0);
            v %= L; if (v < 0) v += L;
            COL(nc, r) = v;
        }
        active[nc] = 1;
    }
    for (int c = 0; c < m; c++, nc++) {
        for (int r = 0; r < m; r++) COL(nc, r) = (r == c) ? (H->d[c] % L) : 0;
        active[nc] = 1;
    }
    u128 index = 1;
    for (int r = 0; r < m; r++) {
        int piv = -1;
        for (int c = 0; c < nc; c++) {
            if (!active[c] || COL(c, r) == 0) continue;
            if (piv < 0) { piv = c; continue; }
            /* combine columns piv and c so that c gets 0 in row r */
            long long a = COL(piv, r), b = COL(c, r);
            long long g, u, v;
            {   /* extended gcd */
                long long r0 = a, r1 = b, s0 = 1, s1 = 0, t0 = 0, t1 = 1;
                while (r1) {
                    long long q = r0 / r1, tmp;
                    tmp = r0 - q * r1; r0 = r1; r1 = tmp;
                    tmp = s0 - q * s1; s0 = s1; s1 = tmp;
                    tmp = t0 - q * t1; t0 = t1; t1 = tmp;
                }
                g = r0; u = s0; v = t0;
            }
            long long ag = a / g, bg = b / g;
            for (int k = r; k < m; k++) {
                __int128 p = COL(piv, k), q = COL(c, k);
                __int128 np = (u * p + v * q) % L;
                __int128 nq = (-bg * p + ag * q) % L;
                if (np < 0) np += L;
                if (nq < 0) nq += L;
                COL(piv, k) = (long long)np;
                COL(c, k) = (long long)nq;
            }
        }
        if (piv < 0) {
            /* row r is 0 mod L in every active column: L e_r is in the lattice */
            index *= (u128)L;
            continue;
        }
        long long a = COL(piv, r);
        /* include L e_r: (a, L) -> (g, 0) */
        long long g, u;
        {
            long long r0 = a, r1 = L, s0 = 1, s1 = 0;
            while (r1) {
                long long q = r0 / r1, tmp;
                tmp = r0 - q * r1; r0 = r1; r1 = tmp;
                tmp = s0 - q * s1; s0 = s1; s1 = tmp;
            }
            g = r0; u = s0;
        }
        (void)u;
        index *= (u128)g;
        /* Q = (-L/g) * P + (a/g) * L e_r has zero in row r; lower rows
           are (-L/g) * P_lower.  Add it if nonzero. */
        long long Lg = L / g;
        int nz = 0;
        if (nc >= maxc) die("fixcount: column overflow", NULL);
        for (int k = 0; k < m; k++) COL(nc, k) = 0;
        for (int k = r + 1; k < m; k++) {
            __int128 q = ((__int128)(-Lg) * COL(piv, k)) % L;
            if (q < 0) q += L;
            COL(nc, k) = (long long)q;
            if (q) nz = 1;
        }
        active[piv] = 0;
        if (nz) { active[nc] = 1; nc++; }
    }
#undef COL
    free(C);
    free(active);
    return index;
}

/*
 * fixcount_brute -- |ker(A - 1)| by testing every element of H.
 * Exponential in m.  Used only with -z, for |H| <= 2^14, to validate
 * fixcount().
 */
static u128 fixcount_brute(const hgrp *H, const int *A)
{
    int m = H->m;
    u128 h = 1;
    for (int i = 0; i < m; i++) h *= H->d[i];
    int x[MAXM];
    u128 cnt = 0;
    for (u128 v = 0; v < h; v++) {
        u128 t = v;
        for (int i = 0; i < m; i++) { x[i] = (int)(t % H->d[i]); t /= H->d[i]; }
        int ok = 1;
        for (int r = 0; r < m && ok; r++) {
            long long s = 0;
            for (int c = 0; c < m; c++) s += (long long)A[r * m + c] * x[c];
            s -= x[r];
            if (s % H->d[r] != 0) ok = 0;
        }
        cnt += ok;
    }
    return cnt;
}

/*
 * check_aut -- is x -> A x an automorphism of H?
 *   H    the group;  A  the m*m action matrix
 *   why  buffer of at least 64 bytes; receives the reason when the answer
 *        is no
 * Returns 1 if A is well defined (d[r] | A[r][c] d[c] for all r, c) and
 * bijective (|ker A| = 1, computed as fixcount() of A + 1), otherwise 0.
 * Every normalizer element must act by an automorphism, so 0 exposes an
 * error upstream (CARAT's cohomology()/normalop(); see KNOWN ISSUES).
 * analyze_zclass() reports such generators as BADGEN.
 */
static int check_aut(const hgrp *H, const int *A, char *why)
{
    int m = H->m;
    for (int r = 0; r < m; r++)
        for (int c = 0; c < m; c++)
            if (((long long)A[r * m + c] * H->d[c]) % H->d[r] != 0) {
                sprintf(why, "not well-defined at (%d,%d)", r, c);
                return 0;
            }
    int *B = malloc(sizeof(int) * m * m);
    for (int r = 0; r < m; r++)
        for (int c = 0; c < m; c++) B[r * m + c] = A[r * m + c] + (r == c);
    u128 k = fixcount(H, B);     /* = |ker((B - 1))| = |ker A| */
    free(B);
    if (k != 1) {
        sprintf(why, "kernel of order %llu", (unsigned long long)k);
        return 0;
    }
    return 1;
}

/* ------------------------------------------------------------------------ */
/* Burnside over the image I of N in Aut(H) x {+-1}                          */

/*
 * imgset -- the elements of the image I of N in Aut(H) x {+-1}, stored in
 * flat arrays: element k is the matrix E[k*mm .. k*mm + mm - 1] (entries
 * < 65536) with sign S[k].  tab is an open-addressing hash table of element
 * indices (-1 = empty) whose size tabsize is a power of two >= 2 * cap.
 */
typedef struct {
    int m, mm;
    long n, cap;
    uint16_t *E;        /* n * mm */
    int8_t *S;
    int32_t *tab;       /* open addressing, -1 empty */
    long tabsize;
} imgset;

/* hash_elt -- FNV-1a style hash of an element (matrix entries and sign). */
static uint64_t hash_elt(const uint16_t *e, int mm, int s)
{
    uint64_t h = 1469598103934665603ULL ^ (uint64_t)(s + 2);
    for (int i = 0; i < mm; i++) { h ^= e[i]; h *= 1099511628211ULL; }
    h ^= h >> 29;
    return h;
}

/*
 * img_find_or_add -- look up the element (e, s); insert it if it is new.
 * Returns its index and sets *added (0 = already present, 1 = inserted),
 * or returns -1 without inserting when the store is full (I->n == I->cap);
 * burnside() then gives up and the caller falls back to explicit_orbits().
 */
static long img_find_or_add(imgset *I, const uint16_t *e, int s, int *added)
{
    uint64_t h = hash_elt(e, I->mm, s);
    long pos = (long)(h & (I->tabsize - 1));
    for (;;) {
        int32_t k = I->tab[pos];
        if (k < 0) break;
        if (I->S[k] == s && memcmp(I->E + (size_t)k * I->mm, e, I->mm * sizeof(uint16_t)) == 0) {
            *added = 0;
            return k;
        }
        pos = (pos + 1) & (I->tabsize - 1);
    }
    if (I->n >= I->cap) return -1;
    memcpy(I->E + (size_t)I->n * I->mm, e, I->mm * sizeof(uint16_t));
    I->S[I->n] = (int8_t)s;
    I->tab[pos] = (int32_t)I->n;
    *added = 1;
    return I->n++;
}

/*
 * burnside -- count orbits with Burnside's lemma over the image of N.
 *   H        the group;  G  generators (A_j, s_j) of the image
 *   orbH     out: number of N-orbits on H            (affine types)
 *   orbHS    out: number of N-orbits on H x {+-1}    (orientation-preserving)
 *   imgsize  out: |I|, or -1 if the image was too large
 * Returns 1 on success, 0 if I has more elements than min(MAX_IMAGE, what
 * fits in ~768 MB); the caller then falls back to explicit_orbits().
 *
 * Method: I is enumerated by closing {identity} under left multiplication
 * by the generators (in a finite group the generated monoid is the group).
 * Since I acts on H through the matrix and on {+-1} through the sign,
 *     #orbits(H)         = (1/|I|) sum over (A,s) in I of |Fix(A)|,
 *     #orbits(H x {+-1}) = (1/|I|) sum over (A,+1) in I of 2 |Fix(A)|,
 * because an element with sign -1 fixes no point of H x {+-1}.
 * Failure modes: dies if memory cannot be allocated, or if a sum is not
 * divisible by |I| (impossible unless an action matrix is wrong).  With -z,
 * fixcount() is also checked against brute force for |H| <= 2^14.
 */
static int burnside(const hgrp *H, const genset *G, u128 *orbH, u128 *orbHS, long *imgsize)
{
    int m = H->m, mm = m * m;
    imgset I;
    I.m = m; I.mm = mm; I.n = 0; I.cap = MAX_IMAGE;
    {   /* keep the element store under ~768 MB per process */
        long memcap = (768L << 20) / (long)(mm * sizeof(uint16_t) + 9);
        if (I.cap > memcap) I.cap = memcap;
    }
    I.tabsize = 1;
    while (I.tabsize < 2 * I.cap) I.tabsize <<= 1;
    I.E = malloc((size_t)I.cap * mm * sizeof(uint16_t));
    I.S = malloc((size_t)I.cap);
    I.tab = malloc((size_t)I.tabsize * sizeof(int32_t));
    if (!I.E || !I.S || !I.tab) die("burnside: out of memory", NULL);
    memset(I.tab, 0xff, (size_t)I.tabsize * sizeof(int32_t));

    uint16_t *e = calloc(mm, sizeof(uint16_t));
    for (int i = 0; i < m; i++) e[i * m + i] = (uint16_t)(1 % H->d[i]);
    int added;
    img_find_or_add(&I, e, 1, &added);

    int ok = 1;
    for (long k = 0; k < I.n && ok; k++) {
        for (int j = 0; j < G->n && ok; j++) {
            const int *A = G->A[j];
            const uint16_t *B = I.E + (size_t)k * mm;
            for (int r = 0; r < m; r++) {
                for (int c = 0; c < m; c++) {
                    long long s = 0;
                    for (int t = 0; t < m; t++) s += (long long)A[r * m + t] * B[t * m + c];
                    e[r * m + c] = (uint16_t)(s % H->d[r]);
                }
            }
            if (img_find_or_add(&I, e, G->s[j] * I.S[k], &added) < 0) ok = 0;
        }
    }
    free(e);
    if (!ok) {
        free(I.E); free(I.S); free(I.tab);
        *imgsize = -1;
        return 0;
    }
    *imgsize = I.n;

    u128 sumAll = 0, sumPlus = 0;
    int *A = malloc(sizeof(int) * mm);
    for (long k = 0; k < I.n; k++) {
        for (int i = 0; i < mm; i++) A[i] = I.E[(size_t)k * mm + i];
        u128 f = fixcount(H, A);
        if (CROSSCHECK && H->log2h <= 14.0) {
            u128 fb = fixcount_brute(H, A);
            if (fb != f) die("fixcount mismatch", NULL);
        }
        sumAll += f;
        if (I.S[k] > 0) sumPlus += 2 * f;
    }
    free(A);
    if (sumAll % (u128)I.n || sumPlus % (u128)I.n) die("Burnside sums not divisible", NULL);
    *orbH = sumAll / (u128)I.n;
    *orbHS = sumPlus / (u128)I.n;
    free(I.E); free(I.S); free(I.tab);
    return 1;
}

/* ------------------------------------------------------------------------ */
/* explicit orbits on H x {+-1}                                              */

/*
 * explicit_orbits -- count orbits by breadth-first search.
 *   H      the group;  G  generators (A_j, s_j)
 *   orbH   out: number of N-orbits on H
 *   orbHS  out: number of N-orbits on H x {+-1}
 * A state (x, s) is encoded as 2*index(x) + (s < 0), where index(x) is the
 * mixed-radix value of x; a bitset of 2|H| bits marks visited states.  Every
 * unvisited (x, +1) starts a new orbit on H and on H x {+-1}.  If (x, -1) is
 * still unvisited after that search, it starts a second, mirror-image orbit
 * on H x {+-1}: this type splits into an enantiomorphic pair.  Applying the
 * generators without their inverses suffices because the acting group is
 * finite.
 * Cost O(|H| * #generators * m^2) time; memory 2|H| bits plus the largest
 * orbit.  Failure mode: dies if the bitset cannot be allocated (callers use
 * this only for |H| <= 2^EXPLICIT_LOG2).
 */
static void explicit_orbits(const hgrp *H, const genset *G, u128 *orbH, u128 *orbHS)
{
    int m = H->m;
    uint64_t h = 1;
    for (int i = 0; i < m; i++) h *= (uint64_t)H->d[i];
    uint64_t nbits = 2 * h;
    uint64_t *vis = calloc((nbits + 63) / 64, sizeof(uint64_t));
    if (!vis) die("explicit: out of memory", NULL);
#define VIS(st) ((vis[(st) >> 6] >> ((st) & 63)) & 1)
#define SETVIS(st) (vis[(st) >> 6] |= (1ULL << ((st) & 63)))
    uint64_t radix[MAXM];
    radix[0] = 1;
    for (int i = 1; i < m; i++) radix[i] = radix[i - 1] * H->d[i - 1];

    size_t qcap = 1 << 16;
    uint64_t *Q = malloc(qcap * sizeof(uint64_t));
    int x[MAXM];
    u128 oH = 0, oHS = 0;

    for (uint64_t v0 = 0; v0 < h; v0++) {
        for (int pass = 0; pass < 2; pass++) {
            uint64_t st0 = 2 * v0 + (uint64_t)pass;   /* pass 1: sign -1 */
            if (VIS(st0)) continue;
            if (pass == 0) oH++;
            oHS++;
            size_t qh = 0, qt = 0;
            SETVIS(st0);
            Q[qt++] = st0;
            while (qh < qt) {
                uint64_t st = Q[qh++];
                uint64_t v = st >> 1;
                int neg = (int)(st & 1);
                for (int i = 0; i < m; i++) { x[i] = (int)(v % H->d[i]); v /= H->d[i]; }
                for (int j = 0; j < G->n; j++) {
                    const int *A = G->A[j];
                    uint64_t w = 0;
                    for (int r = 0; r < m; r++) {
                        long long s = 0;
                        const int *row = A + r * m;
                        for (int c = 0; c < m; c++) s += (long long)row[c] * x[c];
                        w += (uint64_t)(s % H->d[r]) * radix[r];
                    }
                    int nneg = neg ^ (G->s[j] < 0);
                    uint64_t nst = 2 * w + (uint64_t)nneg;
                    if (!VIS(nst)) {
                        SETVIS(nst);
                        if (qt == qcap) { qcap *= 2; Q = realloc(Q, qcap * sizeof(uint64_t)); }
                        Q[qt++] = nst;
                    }
                }
            }
        }
    }
#undef VIS
#undef SETVIS
    free(Q);
    free(vis);
    *orbH = oH;
    *orbHS = oHS;
}

/* ------------------------------------------------------------------------ */

/* zresult -- the result of analyze_zclass() for one Z-class. */
typedef struct {
    u128 affine, proper;
    int improper_pg;    /* point group contains det -1 */
    int method;         /* 0 trivial H, 1 explicit, 2 Burnside */
    int badgens;        /* normalizer generators whose computed action on H
                           is not an automorphism (CARAT normalop failure) */
    long imgsize;
    double log2h;
} zresult;

/*
 * analyze_zclass -- count the space-group types of one arithmetic class.
 *   Z      Z-class representative G <= GL_n(Z) with normalizer generators
 *          (Z->normal, Z->cen), as returned by q2z() or read with -j
 *   fname  input file name (for messages);  zno  Z-class number (from 1)
 *   res    out: affine and proper counts, method, log2|H|, image size and
 *          the number of generators whose action is not an automorphism
 *
 * Steps:
 *   1. a presentation of G (CARAT get_base, strong_generators, pres);
 *   2. H = H^1(G, Q^n/Z^n) with CARAT cohomology(): X[0] is a basis of
 *      cocycles, X[1] the Smith form D (diagonal 1,..,1, d_1,..,d_m, 0,..,0),
 *      X[2] the transformation that normalop() needs;
 *   3. the action of every normalizer generator on H (CARAT normalop()),
 *      checked with check_aut(), reduced, and de-duplicated; the generators
 *      of G act trivially, but if one has det -1 the pair (identity, -1) is
 *      added;
 *   4. orbits counted explicitly if |H| <= 2^16, otherwise by Burnside,
 *      otherwise explicitly up to 2^EXPLICIT_LOG2.
 * If H is trivial there is exactly one type, the split extension; it splits
 * into a mirror pair iff no element of N has det -1.
 *
 * Notes and failure modes:
 *  - normalop() keeps static data computed on its first call and releases
 *    it only when called with last argument TRUE, which is why the final
 *    generator is passed i == nN - 1.
 *  - A wrong presentation from pres() gives a wrong H (KNOWN ISSUES); such
 *    cases usually show up as BADGEN lines (res->badgens > 0).
 *  - Dies on unexpected structure (elementary divisor >= 65536, rank > MAXM,
 *    Smith form not ordered by divisibility, non-unimodular matrices, a
 *    mismatch between the methods with -z); exits with status 3 if H is too
 *    large for both methods.
 *  - With -b (COHOONLY) it only prints CARAT's H and returns zero counts.
 */
static void analyze_zclass(bravais_TYP *Z, const char *fname, int zno, zresult *res)
{
    int i;
    memset(res, 0, sizeof(*res));

    int improper = 0;
    for (i = 0; i < Z->gen_no; i++) if (det_sign(Z->gen[i]) < 0) improper = 1;
    res->improper_pg = improper;

    /* presentation of the point group */
    matrix_TYP **base = get_base(Z);
    bahn **strong = strong_generators(base, Z, TRUE);
    matrix_TYP *relmat = pres(strong, Z, NULL);
    for (i = 0; i < Z->dim; i++) {
        free_mat(base[i]);
        free_bahn(strong[i]);
        free(strong[i]);
    }
    free(strong);
    free(base);

    word *relator = calloc(relmat->rows, sizeof(word));
    for (i = 0; i < relmat->rows; i++) matrix_2_word(relmat, relator + i, i);
    matrix_TYP **matinv = calloc(Z->gen_no, sizeof(matrix_TYP *));
    long cdim;
    matrix_TYP **X = cohomology(&cdim, Z->gen, matinv, relator, Z->gen_no, relmat->rows);

    /* the generators of N: the point group itself (acts trivially on H,
       but carries determinants), centralizer and normalizer generators */
    int nN = Z->cen_no + Z->normal_no;
    int anyneg = improper;
    int *nsign = malloc(sizeof(int) * (nN + 1));
    for (i = 0; i < nN; i++) {
        matrix_TYP *M = (i < Z->cen_no) ? Z->cen[i] : Z->normal[i - Z->cen_no];
        nsign[i] = det_sign(M);
        if (nsign[i] < 0) anyneg = 1;
    }

    if (X[0]->cols < 1) {
        if (COHOONLY) { printf("H\t%s\t%d\t1\n", fname, zno); fflush(stdout); }
        res->method = 0;
        res->affine = 1;
        res->proper = anyneg ? 1 : 2;
        res->log2h = 0;
    } else {
        hgrp H;
        matrix_TYP *D = X[1];
        int first, last;
        for (first = 0; first < D->cols && D->array.SZ[first][first] == 1; first++);
        for (last = 0; last < D->cols && D->array.SZ[last][last] != 0; last++);
        H.m = last - first;
        if (H.m > MAXM) die("H^1 rank too large", fname);
        H.log2h = 0;
        for (i = 0; i < H.m; i++) {
            H.d[i] = D->array.SZ[first + i][first + i];
            if (H.d[i] >= 65536) die("elementary divisor too large", fname);
            H.log2h += log2((double)H.d[i]);
        }
        for (i = 0; i + 1 < H.m; i++)
            if (H.d[i + 1] % H.d[i]) die("elementary divisors not in SNF order", fname);
        H.L = H.d[H.m - 1];
        res->log2h = H.log2h;
        if (COHOONLY) {
            printf("H\t%s\t%d\t", fname, zno);
            for (i = 0; i < H.m; i++) printf("%s%d", i ? "x" : "", H.d[i]);
            printf("\n");
            fflush(stdout);
            res->affine = res->proper = 0;
            goto cleanup;
        }

        genset G = {0};
        int m = H.m;
        for (i = 0; i < nN; i++) {
            matrix_TYP *M = (i < Z->cen_no) ? Z->cen[i] : Z->normal[i - Z->cen_no];
            matrix_TYP *Aop = normalop(X[0], X[1], X[2], Z, M, i == nN - 1);
            int *A = malloc(sizeof(int) * m * m);
            int isid = 1;
            for (int r = 0; r < m; r++)
                for (int c = 0; c < m; c++) {
                    int v = Aop->array.SZ[r][c] % H.d[r];
                    if (v < 0) v += H.d[r];
                    A[r * m + c] = v;
                    if (v != ((r == c) ? 1 % H.d[r] : 0)) isid = 0;
                }
            free_mat(Aop);
            {
                char why[128];
                if (!check_aut(&H, A, why)) {
                    res->badgens++;
                    fprintf(stderr, "BADGEN\t%s\tZ%d\tgen %d (det %+d)\t%s\n",
                            fname, zno, i, nsign[i], why);
                }
            }
            if ((isid && nsign[i] > 0) || gs_has(&G, A, nsign[i], m * m)) { free(A); continue; }
            gs_add(&G, A, nsign[i]);
        }
        if (improper) {
            /* some point-group element has det -1 and acts trivially */
            int *A = calloc(m * m, sizeof(int));
            for (int r = 0; r < m; r++) A[r * m + r] = 1 % H.d[r];
            gs_add(&G, A, -1);
        }

        if (DUMP) {
            fprintf(stderr, "Z-class %s #%d: H^1 =", fname, zno);
            for (i = 0; i < m; i++) fprintf(stderr, " Z/%d", H.d[i]);
            fprintf(stderr, "   (%d normalizer gens, %d nontrivial on H)\n", nN, G.n);
            for (int j = 0; j < G.n; j++) {
                fprintf(stderr, "  gen %d det %+d:", j, G.s[j]);
                for (int r = 0; r < m; r++) {
                    fprintf(stderr, " [");
                    for (int c = 0; c < m; c++) fprintf(stderr, "%s%d", c ? " " : "", G.A[j][r * m + c]);
                    fprintf(stderr, "]");
                }
                fprintf(stderr, "\n");
            }
        }

        u128 oH = 0, oHS = 0;
        int done = 0;
        if (H.log2h <= 16.0) {
            explicit_orbits(&H, &G, &oH, &oHS);
            res->method = 1;
            done = 1;
            if (CROSSCHECK) {
                u128 bH, bHS;
                long isz;
                if (burnside(&H, &G, &bH, &bHS, &isz)) {
                    if (bH != oH || bHS != oHS) {
                        char b1[64], b2[64], b3[64], b4[64];
                        fprintf(stderr, "MISMATCH %s Z%d explicit %s/%s burnside %s/%s\n",
                                fname, zno, u128str(oH, b1), u128str(oHS, b2),
                                u128str(bH, b3), u128str(bHS, b4));
                        die("method mismatch", fname);
                    }
                    res->imgsize = isz;
                }
            }
        }
        if (!done) {
            long isz;
            if (burnside(&H, &G, &oH, &oHS, &isz)) {
                res->method = 2;
                res->imgsize = isz;
                done = 1;
                if (CROSSCHECK && H.log2h <= EXPLICIT_LOG2) {
                    u128 eH, eHS;
                    explicit_orbits(&H, &G, &eH, &eHS);
                    if (eH != oH || eHS != oHS) die("method mismatch (burnside vs explicit)", fname);
                }
            }
        }
        if (!done) {
            if (H.log2h <= EXPLICIT_LOG2) {
                explicit_orbits(&H, &G, &oH, &oHS);
                res->method = 1;
                done = 1;
            } else {
                fprintf(stderr, "enantio: %s Z%d: |H| = 2^%.1f and image > %ld; giving up\n",
                        fname, zno, H.log2h, MAX_IMAGE);
                exit(3);
            }
        }
        res->affine = oH;
        res->proper = oHS;
        gs_free(&G);
    }

cleanup:   /* (COHOONLY jumps here before any normalop() call) */
    free(nsign);
    for (i = 0; i < 3; i++) free_mat(X[i]);
    free(X);
    for (i = 0; i < Z->gen_no; i++) if (matinv[i]) free_mat(matinv[i]);
    free(matinv);
    for (i = 0; i < relmat->rows; i++) wordfree(relator + i);
    free(relator);
    free_mat(relmat);
}

/*
 * process_qclass -- handle one input file and print its summary line.
 *   fname  path of a CARAT bravais_TYP file: a Q-class representative, or
 *          with -j a Z-class representative carrying normalizer generators
 * Reads the group and computes its form space and order if the file lacks
 * them (q2z needs both), splits it into Z-classes with CARAT q2z() (unless
 * -j), writes every Z-class to $ENANTIO_DUMP_DIR if that is set, analyses
 * each Z-class (unless -k) and prints
 *     file  #Z  affine  proper  pairs  improper  badZ  seconds.
 * With -m, a Q-class containing det -1 elements is skipped (counts -1).
 * Failure modes: CARAT's get_bravais()/q2z() exit or crash on input they
 * cannot handle (q2z segfaults on 1x1 groups and fails on a few
 * 7-dimensional groups); dies if a Z-class disagrees with its Q-class about
 * containing det -1 elements.  q2z() returns an array of 2*no pointers whose
 * second half holds flags, not groups; only the first half is freed.
 */
static void process_qclass(const char *fname)
{
    double t0 = now();
    bravais_TYP *G = get_bravais((char *)fname);
    int i;

    int improper = 0;
    for (i = 0; i < G->gen_no; i++) if (det_sign(G->gen[i]) < 0) improper = 1;
    if (MINIMAL && improper) {
        printf("%s\t-1\t-1\t-1\t0\t1\t0\t0\n", fname);
        fflush(stdout);
        free_bravais(G);
        return;
    }

    if (G->form == NULL || G->form_no == 0)
        G->form = formspace(G->gen, G->gen_no, 1, &G->form_no);
    if (G->order == 0) {
        matrix_TYP **basis = get_base(G);
        bahn **ST = strong_generators(basis, G, FALSE);
        G->order = 1;
        for (i = 0; i < G->dim; i++) {
            G->order *= ST[i]->length;
            free_mat(basis[i]);
            free_bahn(ST[i]);
            free(ST[i]);
        }
        factorize_new(G->order, G->divisors);
        free(ST);
        free(basis);
    }

    int no;
    bravais_TYP **Classes;
    if (ZFILES) {
        no = 1;
        Classes = malloc(2 * sizeof(bravais_TYP *));
        Classes[0] = G;
        G = NULL;
    } else {
        Classes = q2z(G, &no, FALSE, NULL, TRUE, FALSE);
    }

    /* optionally write every Z-class representative (with its normalizer)
       to $ENANTIO_DUMP_DIR/<family>__<name>__Z<k> for independent checks */
    const char *dumpdir = getenv("ENANTIO_DUMP_DIR");
    char qid[512] = "";
    if (dumpdir) {
        /* .../dir.<family>/ordnung.<o>/<type>/<name> */
        const char *name = strrchr(fname, '/');
        name = name ? name + 1 : fname;
        const char *fam = strstr(fname, "/dir.");
        char famb[256] = "x";
        if (fam) {
            fam += 5;
            int j = 0;
            for (; fam[j] && fam[j] != '/' && j < 255; j++) {
                char ch = fam[j];
                famb[j] = (ch == ';') ? 's' : (ch == ',') ? 'c' : (ch == '\'') ? 'p' : ch;
            }
            famb[j] = 0;
        }
        snprintf(qid, sizeof(qid), "%s__%s", famb, name);
    }

    u128 aff = 0, prop = 0;
    int bad = 0;
    for (i = 0; i < no; i++) {
        zresult r;
        if (dumpdir) {
            char out[1024];
            snprintf(out, sizeof(out), "%s/%s__Z%d", dumpdir, qid, i + 1);
            put_bravais(Classes[i], out, "Z-class representative with normalizer");
        }
        if (DUMPONLY) continue;
        analyze_zclass(Classes[i], fname, i + 1, &r);
        if (r.improper_pg != improper) die("Z-class/Q-class determinant mismatch", fname);
        aff += r.affine;
        prop += r.proper;
        if (r.badgens) bad++;
        if (ZLINES) {
            char b1[64], b2[64];
            fprintf(stderr, "Z\t%s\t%d\t%s\t%s\tmethod=%d\tlog2H=%.2f\timage=%ld\tbad=%d\n",
                    fname, i + 1, u128str(r.affine, b1), u128str(r.proper, b2),
                    r.method, r.log2h, r.imgsize, r.badgens);
        }
    }
    char b1[64], b2[64], b3[64];
    printf("%s\t%d\t%s\t%s\t%s\t%d\t%d\t%.2f\n", fname, no, u128str(aff, b1),
           u128str(prop, b2), u128str(prop - aff, b3), improper, bad, now() - t0);
    fflush(stdout);

    for (i = 0; i < no; i++) free_bravais(Classes[i]);
    free(Classes);
    if (G) free_bravais(G);
}

/*
 * main -- parse the options with CARAT's read_header(), which also sets the
 * globals FILENAMES and FILEANZ that the library uses, then process every
 * file in order.  Exit status 0 on success, 1 on a usage error (see also
 * die() and the exit(3) in analyze_zclass()).
 */
int main(int argc, char **argv)
{
    read_header(argc, argv);
    if (FILEANZ < 1) {
        fprintf(stderr, "usage: %s [-x=k] [-y=n] [-z] [-m] [-w] qclass_file...\n", argv[0]);
        exit(1);
    }
    if (is_option('x')) EXPLICIT_LOG2 = optionnumber('x');
    if (is_option('y')) MAX_IMAGE = optionnumber('y');
    CROSSCHECK = is_option('z');
    MINIMAL = is_option('m');
    ZLINES = is_option('w');
    DUMP = is_option('e');
    ZFILES = is_option('j');
    DUMPONLY = is_option('k');
    COHOONLY = is_option('b');
    for (int f = 0; f < FILEANZ; f++) process_qclass(FILENAMES[f]);
    cleanup_prime();
    return 0;
}
