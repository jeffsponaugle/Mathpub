/*
 * a355798.c -- regions, vertices and edges of the "opposite-side chords in a
 *              square" figure: OEIS A355798, A355799, A355800
 * ==========================================================================
 *
 * Divide each side of a square into n equal parts and join each of the n-1
 * division points of a side by a straight segment to each of the n-1 division
 * points of the opposite side.  That gives C = 2(n-1)^2 chords, and
 *
 *     A355798  number of regions                       1, 4, 24, 104, 316, ...
 *     A355799  number of vertices (incl. the 4n on the boundary)   4, 9, 25, ...
 *     A355800  number of edges                         4, 12, 48, 196, 592, ...
 *
 * OEIS lists n = 1..40 (A355800 only to n = 39; Scott R. Shannon, 2022).
 *
 * COORDINATES
 * -----------
 * Scale the square to [0,n]^2 and let N = n-1.  The chords are
 *
 *     V(a,b) : (a,0) -- (b,n)     the "vertical" family,    1 <= a,b <= N
 *     H(c,d) : (0,c) -- (n,d)     the "horizontal" family,  1 <= c,d <= N
 *
 * Two V chords cross (inside the square) iff (a-a')(b-b') < 0, two H chords
 * likewise, and every V chord crosses every H chord exactly once.  No chord
 * runs along the boundary and no two chords overlap.
 *
 * COUNTING
 * --------
 * Every chord runs from boundary to boundary, so adding the chords one at a
 * time, a chord adds 1 + (number of distinct interior points where it meets
 * earlier chords) regions.  If k_P chords pass through the interior point P,
 *
 *     regions  = 1 + C + sum_P (k_P - 1)
 *     vertices = V_int + 4n          (V_int interior points; 4(n-1) division
 *                                     points and 4 corners on the boundary)
 *     edges    = sum_P k_P + C + 4n  (a chord with r interior points is cut
 *                                     into r+1 edges; 4n boundary edges)
 *
 * so only the multiplicity of every crossing point is needed.  If all
 * crossings were simple the region count would be 1 + C + 2*C(N,2)^2 + N^4;
 * the multiple points (the centre alone has 2N chords for even n) bring it
 * down by about 25%.
 *
 * METHOD B  (default; about N^3 small steps per term)
 * --------
 * Write k_P = i + j with i = number of V chords and j = number of H chords
 * through P, and N(i,j) for the number of points of type (i,j).  A quarter
 * turn maps the figure to itself and swaps the families, so N(i,j) = N(j,i).
 *
 * (1) Points with i >= 2.  V(a,b) passes through (x,y) iff
 *         a(n-y) + b y = n x.
 *     Two V chords through P force y/(n-y) = p/q with coprime p,q >= 1, i.e.
 *     y = np/m with m = p+q, and the V chords through P are then the lattice
 *     points (a,b) of the box [1,N]^2 on the line  q a + p b = L,  L = m x.
 *     Conversely each such line with >= 2 box points is a point with i >= 2,
 *     i = number of box points.  Different directions (p,q) give different
 *     heights y, and different L different points at the same height.  For a
 *     direction let G(k) = (N-(k-1)p)^+ (N-(k-1)q)^+, the number of pairs of
 *     box points k-1 steps apart.  Lines with >= k points number G(k)-G(k+1),
 *     so per direction, in O(1):
 *         number of points with i >= 2       G(2) - G(3)
 *         sum of i over these points         2G(2) - G(3)
 *     (and sum C(i,2) = sum_{k>=2} G(k), which must total C(N,2)^2: a check).
 *
 * (2) Which of these points also lie on H chords?  H(c,d) with slope
 *     t = d-c > 0 meets the height y = np/m iff c < np/m < d, at x = L/m with
 *         L = n (n p - c m) / t,
 *     and that is a point of (1) iff L is an integer and the line q a + p b = L
 *     has >= 2 box points.  L is an integer iff t1 = t/gcd(n,t) divides
 *     np - cm, i.e. iff c lies in one residue class modulo t1/gcd(m,t1) (none
 *     at all unless gcd(m,t1) | n).  Since c ranges over fewer than t values,
 *     only about gcd(n,t) gcd(m,t1) values of c need looking at per direction
 *     and slope, instead of all ~N^4 crossings.  For every hit P = (L/m, np/m)
 *     is known exactly; i is the box count of the line q a + p b = L and j the
 *     box count of the line c'(nm-L) + d'L = n^2 p of H chords through P.
 *     A point is hit once per non-horizontal H chord through it, so the hits
 *     are summed per j and divided by j -- by j-1 at heights np/m that also
 *     carry the horizontal chord H(c,c), c = np/m (that is, when m | n); the
 *     points of such a height that no sloped H chord hits have j = 1.  All the
 *     divisions must be exact (checked).
 *
 * (3) The points with i <= 1 and j >= 2 are the quarter-turn images of the
 *     points with j <= 1 and i >= 2, counted in (1)-(2).  All other points
 *     have i = j = 1, and there are N(1,1) = N^4 - sum i*j*N(i,j) (over the
 *     other types) of them, because the N^4 V-H pairs meet once each.
 *
 * The reflections x -> n-x (which maps slope t to -t) and y -> n-y (which
 * maps direction (p,q) to (q,p)) let us do only t > 0 and p <= q.  Checks:
 * C(N,2)^2 from (1), exact divisions in (2), N(i,j) = N(j,i) for i,j >= 2
 * (sum of C(i,2) = sum of C(j,2) over those points), and N(1,1) >= 0.
 *
 * METHOD A  (-b; brute force, about N^4 log N per term)
 * --------
 * For every V chord (one per orbit of the two reflections, weighted by the
 * orbit size; the H chords follow by the quarter turn) compute the height of
 * every crossing chord along it as an exact fraction, round it to a double,
 * radix-sort, and read off the multiplicity of each point on the chord as the
 * length of a run of equal keys.  The heights are fractions with denominators
 * below 2n^2: equal fractions give equal doubles (IEEE division is correctly
 * rounded) and distinct ones differ by at least 1/(4n^4), far more than the
 * double spacing, for n <= 5000.  Summing over the chords gives k * N_k for
 * every multiplicity k.  This shares nothing with method B except the
 * coordinates; -c runs both and compares.  Checks: k | k*N_k, and
 * sum_k C(k,2) N_k = 2 C(N,2)^2 + N^4.
 *
 * USAGE
 * -----
 *   a355798 [-t T] [-b | -c] [-v] [-q] N1 [N2]
 *       print "n regions vertices edges" for n = N1..N2 (method B; -b method A,
 *       -c both, which must agree).  -v (method A) also prints N_k, the number
 *       of interior points where exactly k chords meet.  -t threads (default:
 *       all cores).  Timing and the status line go to stderr.
 *   a355798 selftest [-t T]
 *       n = 1..40 with both methods against the OEIS data.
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
typedef uint64_t u64;
typedef uint32_t u32;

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

/* binary gcd of nonnegative numbers */
static inline i64 gcd64(i64 a, i64 b)
{
    if (a == 0) return b;
    if (b == 0) return a;
    int sh = __builtin_ctzll((u64)(a | b));
    a >>= __builtin_ctzll((u64)a);
    do {
        b >>= __builtin_ctzll((u64)b);
        if (a > b) { i64 t = a; a = b; b = t; }
        b -= a;
    } while (b);
    return a << sh;
}

/* x in [0,m) with a*x = 1 (mod m), for gcd(a,m) = 1 */
static i64 modinv(i64 a, i64 m)
{
    i64 r0 = m, r1 = a % m, s0 = 0, s1 = 1;
    while (r1) {
        i64 q = r0 / r1, t;
        t = r0 - q * r1; r0 = r1; r1 = t;
        t = s0 - q * s1; s0 = s1; s1 = t;
    }
    s0 %= m;
    return s0 < 0 ? s0 + m : s0;
}

typedef struct {
    i64 n, regions, vertices, edges;
} result_t;

static void finish(result_t *r, i64 n, i64 sumK, i64 Vint)
{
    i64 C = 2 * (n - 1) * (n - 1);
    r->n = n;
    r->regions = 1 + C + sumK - Vint;
    r->vertices = Vint + 4 * n;
    r->edges = sumK + C + 4 * n;
}

/* run fn(arg_i) on nthreads threads; arg array has stride sz; the caller's
   `done` counter (out of `total`) drives the status line */
static void run_threads(void *(*fn)(void *), void *args, size_t sz,
                        atomic_int *done, int total, i64 n, const char *tag)
{
    pthread_t th[256];
    double t0 = now(), last = t0;
    int status = !quiet && isatty(2);
    for (int k = 0; k < nthreads; k++)
        pthread_create(&th[k], NULL, fn, (char *)args + k * sz);
    while (atomic_load(done) < total) {
        usleep(now() - t0 < 0.2 ? 1000 : 20000);
        double t = now();
        if (status && t - t0 > 2 && t - last > 1) {
            int d = atomic_load(done);
            fprintf(stderr, "\r  %s n=%lld: %d/%d units, %.0f s", tag, (long long)n,
                    d, total, t - t0);
            last = t;
        }
    }
    for (int k = 0; k < nthreads; k++)
        pthread_join(th[k], NULL);
    if (status && now() - t0 > 2)
        fprintf(stderr, "\r%60s\r", "");
}

/* ======================= method B ======================= */

typedef struct {
    i64 n, N;
    int *morder, mcount;
    atomic_int next, done;
} jobB_t;

typedef struct {
    jobB_t *job;
    i64 H0, H1, H2, Hh0, Hh1;
    i64 *acc;           /* [6][N+2] by j: hits, sum i, sum C(i,2) -- sloped H
                           chords at ordinary heights, then at heights with a
                           horizontal chord */
    i64 *Mt, *Kt;       /* per slope t: modulus of the valid c, c0 = Kt*p mod Mt */
    u64 cand, hits;
} wB_t;

/* number of (a,b) in [1,N]^2 with q a + p b = L; qinv = q^-1 mod p */
static inline i64 line_len(i64 L, i64 p, i64 q, i64 N, i64 qinv)
{
    i64 hi = L - p;                     /* b >= 1  <=>  q a <= L - p   */
    if (hi < q) return 0;
    hi /= q;
    if (hi > N) hi = N;
    i64 lo = L - p * N;                 /* b <= N  <=>  q a >= L - p N */
    lo = lo <= q ? 1 : (lo + q - 1) / q;
    if (lo > hi) return 0;
    if (p == 1) return hi - lo + 1;
    i64 r = (L % p) * qinv % p;         /* a = r (mod p) */
    i64 first = lo + ((r - lo % p) % p + p) % p;
    return first > hi ? 0 : (hi - first) / p + 1;
}

/* number of H chords through P = (L/m, np/m), given one of them, H(c,d):
   the box points of c'(nm-L) + d'L = n^2 p, i.e. (c,d) + k(X,-Y) */
static inline i64 h_count(i64 L, i64 nm, i64 c, i64 d, i64 N)
{
    i64 g = gcd64(L, nm);
    i64 X = L / g, Y = (nm - L) / g;
    if (X >= N || Y >= N) return 1;
    i64 up = (N - c) / X, u2 = (d - 1) / Y;
    i64 dn = (c - 1) / X, d2 = (N - d) / Y;
    if (u2 < up) up = u2;
    if (d2 < dn) dn = d2;
    return up + dn + 1;
}

static void do_m(wB_t *w, i64 m)
{
    const i64 n = w->job->n, N = w->job->N;
    i64 plo = m - (N - 1), phi = m / 2;     /* 1 <= p <= q = m-p <= N-1 */
    if (plo < 1) plo = 1;
    if (plo > phi) return;
    const int horiz = (n % m == 0);
    const i64 nm = n * m;
    i64 *Mt = w->Mt, *Kt = w->Kt;

    /* valid c for slope t: t | n(np - cm) <=> c = (n/g2) p (m/g2)^-1 mod M */
    for (i64 t = 1; t < N; t++) {
        i64 g1 = gcd64(n, t), t1 = t / g1, g2 = gcd64(m, t1);
        if (n % g2) { Mt[t] = 0; continue; }
        i64 M = t1 / g2;
        Mt[t] = M;
        Kt[t] = M == 1 ? 0 : (n / g2) % M * modinv((m / g2) % M, M) % M;
    }

    i64 *hc = w->acc + (horiz ? 3 : 0) * (N + 2);
    i64 *hi = hc + (N + 2), *h2 = hi + (N + 2);

    for (i64 p = plo; p <= phi; p++) {
        if (gcd64(p, m) != 1) continue;
        const i64 q = m - p;
        const i64 wt = p < q ? 2 : 1;           /* (p,q) and (q,p) */

        /* (1): points with i >= 2 at height np/m */
        const i64 G2 = (N - p) * (N - q);
        const i64 G3 = N > 2 * q ? (N - 2 * p) * (N - 2 * q) : 0;
        w->H0 += wt * (G2 - G3);
        w->H1 += wt * (2 * G2 - G3);
        for (i64 k = 1; N > k * q; k++)
            w->H2 += wt * (N - k * p) * (N - k * q);
        if (horiz) {
            w->Hh0 += wt * (G2 - G3);
            w->Hh1 += wt * (2 * G2 - G3);
        }

        /* (2): sloped H chords through them; c < np/m < c + t */
        const i64 np = n * p, F = np / m, chi0 = F - (np % m == 0);
        const i64 qinv = p > 1 ? modinv(q % p, p) : 0;
        const i64 W = 2 * wt;                   /* and slope -t */
        for (i64 t = 1; t < N; t++) {
            const i64 M = Mt[t];
            if (!M) continue;
            i64 clo = F - t + 1, chi = N - t;
            if (clo < 1) clo = 1;
            if (chi > chi0) chi = chi0;
            if (clo > chi) continue;
            i64 c0 = Kt[t] * p % M;
            i64 c = clo + ((c0 - clo % M) % M + M) % M;
            for (; c <= chi; c += M) {
                w->cand++;
                const i64 L = n * (np - c * m) / t;
                const i64 i = line_len(L, p, q, N, qinv);
                if (i < 2) continue;
                const i64 j = h_count(L, nm, c, c + t, N);
                w->hits++;
                hc[j] += W;
                hi[j] += W * i;
                h2[j] += W * (i * (i - 1) / 2);
            }
        }
    }
}

static void *workerB(void *arg)
{
    wB_t *w = arg;
    jobB_t *job = w->job;
    for (;;) {
        int k = atomic_fetch_add(&job->next, 1);
        if (k >= job->mcount) break;
        do_m(w, job->morder[k]);
        atomic_fetch_add(&job->done, 1);
    }
    return NULL;
}

static int cmp_desc(const void *x, const void *y)
{
    const i64 *a = x, *b = y;
    return (a[0] < b[0]) - (a[0] > b[0]);
}

static result_t methodB(i64 n, u64 *ncand)
{
    const i64 N = n - 1;
    jobB_t job = { .n = n, .N = N };
    atomic_init(&job.next, 0);
    atomic_init(&job.done, 0);

    /* directions m = p+q, heaviest (most p) first */
    i64 mmax = 2 * N - 2;
    i64 (*est)[2] = calloc(mmax > 0 ? mmax + 1 : 1, sizeof *est);
    int cnt = 0;
    for (i64 m = 2; m <= mmax; m++) {
        i64 plo = m - (N - 1), phi = m / 2, e = 0;
        if (plo < 1) plo = 1;
        for (i64 p = plo; p <= phi; p++) e += gcd64(p, m) == 1;
        if (e) { est[cnt][0] = e; est[cnt][1] = m; cnt++; }
    }
    qsort(est, cnt, sizeof *est, cmp_desc);
    job.morder = malloc((cnt + 1) * sizeof(int));
    for (int k = 0; k < cnt; k++) job.morder[k] = (int)est[k][1];
    job.mcount = cnt;
    free(est);

    wB_t *w = calloc(nthreads, sizeof *w);
    for (int k = 0; k < nthreads; k++) {
        w[k].job = &job;
        w[k].acc = calloc(6 * (N + 2), sizeof(i64));
        w[k].Mt = calloc(N + 2, sizeof(i64));
        w[k].Kt = calloc(N + 2, sizeof(i64));
    }
    run_threads(workerB, w, sizeof *w, &job.done, cnt, n, "B");

    i64 H0 = 0, H1 = 0, H2 = 0, Hh0 = 0, Hh1 = 0;
    i64 *acc = calloc(6 * (N + 2), sizeof(i64));
    u64 cand = 0;
    for (int k = 0; k < nthreads; k++) {
        H0 += w[k].H0; H1 += w[k].H1; H2 += w[k].H2;
        Hh0 += w[k].Hh0; Hh1 += w[k].Hh1;
        cand += w[k].cand;
        for (i64 x = 0; x < 6 * (N + 2); x++) acc[x] += w[k].acc[x];
        free(w[k].acc); free(w[k].Mt); free(w[k].Kt);
    }
    free(w);
    free(job.morder);
    if (ncand) *ncand = cand;

    const i64 *nc = acc, *ni = acc + (N + 2), *n2 = acc + 2 * (N + 2);
    const i64 *hc = acc + 3 * (N + 2), *hi = acc + 4 * (N + 2), *h2 = acc + 5 * (N + 2);
    i64 cN2 = N * (N - 1) / 2;
    if (H2 != cN2 * cN2) die("sum C(i,2) over V-V points != C(N,2)^2", n);
    if (hc[1] || hi[1] || h2[1]) die("j = 1 hit at a height with a horizontal chord", n);

    /* A1, A2: points with i >= 2, j = 1 (count, sum i);
       B*: points with i,j >= 2 (count, sum i, sum j, sum ij, sum C(i,2), sum C(j,2)) */
    i64 A1 = 0, A2 = 0, B0 = 0, Bi = 0, Bj = 0, Bij = 0, Bci = 0, Bcj = 0;
    i64 hz0 = 0, hz1 = 0;
    for (i64 j = 1; j <= N; j++) {
        if (nc[j] % j || ni[j] % j || n2[j] % j) die("hits not divisible by j", n);
        i64 pc = nc[j] / j, pi = ni[j] / j, p2 = n2[j] / j;
        if (j == 1) { A1 += pc; A2 += pi; continue; }
        if (hc[j] % (j - 1) || hi[j] % (j - 1) || h2[j] % (j - 1))
            die("hits not divisible by j-1", n);
        i64 qc = hc[j] / (j - 1), qi = hi[j] / (j - 1), q2 = h2[j] / (j - 1);
        hz0 += qc; hz1 += qi;
        B0 += pc + qc;
        Bi += pi + qi;
        Bj += j * (pc + qc);
        Bij += j * (pi + qi);
        Bci += p2 + q2;
        Bcj += j * (j - 1) / 2 * (pc + qc);
    }
    if (Hh0 < hz0 || Hh1 < hz1) die("horizontal-height bookkeeping", n);
    A1 += Hh0 - hz0;
    A2 += Hh1 - hz1;
    if (Bci != Bcj) die("N(i,j) != N(j,i) for i,j >= 2", n);
    free(acc);

    i64 N11 = N * N * N * N - 2 * A2 - Bij;
    if (N11 < 0) die("N(1,1) < 0", n);
    i64 Vint = 2 * H0 - B0 + N11;
    i64 sumK = 2 * H1 + 2 * A1 + Bj - Bi + 2 * N11;
    result_t r;
    finish(&r, n, sumK, Vint);
    return r;
}

/* ======================= method A ======================= */

typedef struct {
    i64 n, N;
    i64 (*reps)[3];     /* a, b, orbit weight */
    int nreps;
    atomic_int next, done;
} jobA_t;

typedef struct {
    jobA_t *job;
    u64 *keys, *tmp;
    i64 *hist;          /* [2N+2]: weighted number of points of multiplicity k */
} wA_t;

/* LSD radix sort of 64-bit keys, 11-bit digits, skipping constant digits */
static void rsort(u64 *a, u64 *t, size_t n)
{
    enum { B = 11, R = 1 << B, D = 6 };
    static _Thread_local u32 cnt[D][R];
    memset(cnt, 0, sizeof cnt);
    for (size_t i = 0; i < n; i++) {
        u64 x = a[i];
        for (int d = 0; d < D; d++) cnt[d][(x >> (B * d)) & (R - 1)]++;
    }
    u64 *src = a, *dst = t;
    for (int d = 0; d < D; d++) {
        u32 *c = cnt[d];
        if (c[(src[0] >> (B * d)) & (R - 1)] == n) continue;
        u32 s = 0;
        for (int r = 0; r < R; r++) { u32 v = c[r]; c[r] = s; s += v; }
        for (size_t i = 0; i < n; i++) {
            u64 x = src[i];
            dst[c[(x >> (B * d)) & (R - 1)]++] = x;
        }
        u64 *sw = src; src = dst; dst = sw;
    }
    if (src != a) memcpy(a, src, n * sizeof *a);
}

static void do_chord(wA_t *w, i64 a, i64 b, i64 wt)
{
    const i64 n = w->job->n, N = w->job->N, s = b - a, nn = n * n;
    double *k = (double *)w->keys;
    size_t K = 0;
    /* V(a',b') with (a-a')(b-b') < 0, at height |a-a'| / (|a-a'| + |b-b'|) */
    for (i64 a2 = 1; a2 <= N; a2++) {
        if (a2 == a) continue;
        i64 p = a2 < a ? a - a2 : a2 - a;
        i64 lo = a2 < a ? b + 1 : 1, hi = a2 < a ? N : b - 1;
        for (i64 b2 = lo; b2 <= hi; b2++) {
            i64 q = b2 > b ? b2 - b : b - b2;
            k[K++] = (double)p / (double)(p + q);
        }
    }
    /* H(c,d), t = d-c, at height (c n + t a) / (n^2 - s t) */
    for (i64 c = 1; c <= N; c++)
        for (i64 d = 1; d <= N; d++) {
            i64 t = d - c;
            k[K++] = (double)(c * n + t * a) / (double)(nn - s * t);
        }
    rsort(w->keys, w->tmp, K);
    for (size_t x = 0; x < K;) {
        size_t y = x + 1;
        while (y < K && w->keys[y] == w->keys[x]) y++;
        w->hist[y - x + 1] += wt;           /* this chord + (y-x) others */
        x = y;
    }
}

static void *workerA(void *arg)
{
    wA_t *w = arg;
    jobA_t *job = w->job;
    for (;;) {
        int k = atomic_fetch_add(&job->next, 1);
        if (k >= job->nreps) break;
        do_chord(w, job->reps[k][0], job->reps[k][1], job->reps[k][2]);
        atomic_fetch_add(&job->done, 1);
    }
    return NULL;
}

static result_t methodA(i64 n, int verbose)
{
    const i64 N = n - 1;
    if (n > 5000) die("method A key exactness only proven for n <= 5000", n);
    jobA_t job = { .n = n, .N = N };
    atomic_init(&job.next, 0);
    atomic_init(&job.done, 0);
    /* V chords up to x -> n-x, y -> n-y: a <= b, a + b <= n */
    job.reps = malloc((N * N + 1) * sizeof *job.reps);
    i64 wsum = 0;
    for (i64 a = 1; a <= N; a++)
        for (i64 b = a; b <= N && a + b <= n; b++) {
            i64 wt = (a == b && 2 * a == n) ? 1 : (a == b || a + b == n) ? 2 : 4;
            job.reps[job.nreps][0] = a;
            job.reps[job.nreps][1] = b;
            job.reps[job.nreps][2] = wt;
            job.nreps++;
            wsum += wt;
        }
    if (wsum != N * N) die("orbit weights", n);

    size_t maxk = (size_t)(2 * N * N + 1);
    wA_t *w = calloc(nthreads, sizeof *w);
    for (int k = 0; k < nthreads; k++) {
        w[k].job = &job;
        w[k].keys = malloc(maxk * sizeof(u64));
        w[k].tmp = malloc(maxk * sizeof(u64));
        w[k].hist = calloc(2 * N + 3, sizeof(i64));
    }
    run_threads(workerA, w, sizeof *w, &job.done, job.nreps, n, "A");

    i64 Vint = 0, sumK = 0, pairs = 0;
    if (verbose) printf("# n=%lld multiplicities: k N_k\n", (long long)n);
    for (i64 k = 2; k <= 2 * N + 1; k++) {
        i64 h = 0;
        for (int x = 0; x < nthreads; x++) h += w[x].hist[k];
        h *= 2;                             /* the H family, by the quarter turn */
        if (h % k) die("k * N_k not divisible by k", n);
        i64 Nk = h / k;
        Vint += Nk;
        sumK += h;
        pairs += k * (k - 1) / 2 * Nk;
        if (verbose && Nk) printf("#   %lld %lld\n", (long long)k, (long long)Nk);
    }
    i64 cN2 = N * (N - 1) / 2;
    if (pairs != 2 * cN2 * cN2 + N * N * N * N) die("crossing pairs", n);
    for (int k = 0; k < nthreads; k++) {
        free(w[k].keys); free(w[k].tmp); free(w[k].hist);
    }
    free(w);
    free(job.reps);
    result_t r;
    finish(&r, n, sumK, Vint);
    return r;
}

/* ======================= driver ======================= */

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

static int same(result_t a, result_t b)
{
    return a.regions == b.regions && a.vertices == b.vertices && a.edges == b.edges;
}

static int selftest(void)
{
    int bad = 0;
    int nR = sizeof oeis_R / sizeof *oeis_R, nE = sizeof oeis_E / sizeof *oeis_E;
    for (int n = 1; n <= nR; n++) {
        result_t b = methodB(n, NULL), a = methodA(n, 0);
        int ok = same(a, b) && b.regions == oeis_R[n - 1] && b.vertices == oeis_V[n - 1]
                 && (n > nE || b.edges == oeis_E[n - 1]);
        if (!ok) {
            bad++;
            printf("n=%d MISMATCH: B %lld %lld %lld  A %lld %lld %lld  OEIS %lld %lld %lld\n",
                   n, (long long)b.regions, (long long)b.vertices, (long long)b.edges,
                   (long long)a.regions, (long long)a.vertices, (long long)a.edges,
                   (long long)oeis_R[n - 1], (long long)oeis_V[n - 1],
                   n <= nE ? (long long)oeis_E[n - 1] : -1LL);
        }
    }
    if (bad) printf("selftest FAILED (%d of %d)\n", bad, nR);
    else printf("selftest passed: n = 1..%d, methods A and B agree with A355798, "
                "A355799 and A355800 (edges to n = %d)\n", nR, nE);
    return bad != 0;
}

static void usage(void)
{
    fprintf(stderr,
        "usage: a355798 [-t T] [-b | -c] [-v] [-q] N1 [N2]\n"
        "       a355798 selftest [-t T]\n");
    exit(1);
}

int main(int argc, char **argv)
{
    int mode = 'B', verbose = 0, test = 0;
    i64 n1 = 0, n2 = 0;
    int npos = 0;
    nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    for (int k = 1; k < argc; k++) {
        if (!strcmp(argv[k], "-t") && k + 1 < argc) nthreads = atoi(argv[++k]);
        else if (!strcmp(argv[k], "-b")) mode = 'A';
        else if (!strcmp(argv[k], "-c")) mode = 'C';
        else if (!strcmp(argv[k], "-v")) verbose = 1;
        else if (!strcmp(argv[k], "-q")) quiet = 1;
        else if (!strcmp(argv[k], "selftest")) test = 1;
        else if (argv[k][0] != '-' && npos < 2) {
            if (npos++ == 0) n1 = atoll(argv[k]); else n2 = atoll(argv[k]);
        } else usage();
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 256) nthreads = 256;
    if (test) return selftest();
    if (npos == 0 || n1 < 1) usage();
    if (npos == 1) n2 = n1;

    for (i64 n = n1; n <= n2; n++) {
        double t0 = now();
        result_t r, a;
        u64 cand = 0;
        if (mode == 'A') r = methodA(n, verbose);
        else r = methodB(n, &cand);
        double tB = now() - t0;
        if (mode == 'C') {
            double t1 = now();
            a = methodA(n, verbose);
            if (!same(a, r)) {
                printf("n=%lld MISMATCH: B %lld %lld %lld  A %lld %lld %lld\n", (long long)n,
                       (long long)r.regions, (long long)r.vertices, (long long)r.edges,
                       (long long)a.regions, (long long)a.vertices, (long long)a.edges);
                return 3;
            }
            fprintf(stderr, "n=%lld: B %.3f s, A %.3f s, agree\n", (long long)n, tB, now() - t1);
        } else if (!quiet) {
            fprintf(stderr, "n=%lld: %.3f s%s", (long long)n, tB, mode == 'B' ? "" : "\n");
            if (mode == 'B') fprintf(stderr, ", %llu candidates\n", (unsigned long long)cand);
        }
        printf("%lld %lld %lld %lld\n", (long long)r.n, (long long)r.regions,
               (long long)r.vertices, (long long)r.edges);
        fflush(stdout);
    }
    return 0;
}
