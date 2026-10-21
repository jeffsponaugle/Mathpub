/*
 * a383505.c -- fast exhaustive search for OEIS A383505
 * =====================================================
 *
 * A383505(n) = least k >= 0 such that binomial(k*n, k+1) == -1 (mod n),
 *              or -1 if no such k exists.
 *
 * MATHEMATICAL BACKGROUND (see README.md for the full explanation)
 * ---------------------------------------------------------------
 * 1. Reduction to k = j*n - 1.  From the absorption identity
 *        (k+1) * C(k*n, k+1) = k*n * C(k*n-1, k)  ==  0  (mod n),
 *    a solution (where C(k*n, k+1) is a unit mod n) forces k == -1 (mod n).
 *    So for n >= 2 we search j >= 1 with k = j*n - 1, r = k+1 = j*n, m = k*n.
 *
 * 2. Kummer's theorem.  -1 is a unit modulo every prime power p^e || n, so p
 *    must not divide C(m, r): adding r and m-r in base p must produce no carry.
 *    r and m-r are both multiples of p^e, so their lowest e base-p digits are
 *    0 and can be dropped.  With q = n / p^e define
 *        A(j) = q * j            ( = r / p^e )
 *        S(j) = q * (n*j - 1)    ( = m / p^e )
 *    "No carry" is equivalent to: every base-p digit of A is <= the digit of
 *    S in the same position.  We call such a j "carry-free" for p.
 *
 * 3. Residue.  If j is carry-free for every p | n, C(m, r) mod p^e is a unit
 *    and is computed exactly (factorial method below); a solution needs it to
 *    equal p^e - 1 for every p^e || n (then C == -1 mod n by CRT).
 *
 * ALGORITHM: top-down interval elimination
 * ----------------------------------------
 * j is searched in dyadic blocks [2^b, 2^(b+1)), b = 0, 1, 2, ...  Inside a
 * block, an interval [lo, hi] of j is examined as follows.  A(j) and S(j)
 * are increasing in j, so if floor(X(lo)/p^I) == floor(X(hi)/p^I) then every
 * j in [lo, hi] has the same base-p digits of X at positions >= I.  If at one
 * of those shared positions the digit of A exceeds the digit of S, *every* j
 * in the interval has a carry, so the whole interval is discarded at once.
 * Otherwise the interval is halved and both halves are examined, left first.
 * All primes p | n are tested on every interval.  A single j that survives
 * gets the exact residue test.  Left-first order means the first solution
 * found in the first block that has one is the least solution overall.
 *
 * Each discarded interval is a proof (by Kummer's theorem) that no j in it
 * works, so "no solution with j < 2^B" results are exhaustive proofs.  All
 * arithmetic is exact (GMP); there is no floating point in any decision
 * (one double is used only to pick a *starting point* for a search loop,
 * see common_shift).
 *
 * MODES (run without arguments for a summary)
 * -------------------------------------------
 *   search N1 N2 B [threads] [nodelimit]
 *       For each n in [N1, N2]: the least solution with j < 2^B.  One thread
 *       per n; results are printed in increasing n.  Output lines:
 *         "n k j=J nodes=X leaves=Y"                       solution found
 *         "n ? none_with_j<2^B nodes=X leaves=Y"           no solution, j < 2^B
 *         "n ? none_with_j<2^b (node limit) nodes=X ..."   budget exhausted
 *                                                          while in block b
 *       nodes  = intervals examined, leaves = carry-free single j reached.
 *       nodelimit = maximum number of intervals per n (0 or absent = no limit).
 *   single N B [threads] [b0]
 *       One n, blocks b0..B-1 processed in parallel (one block per thread at a
 *       time).  Prints the least solution in those blocks or "none ...".  If
 *       the environment variable DEPTHS is set, writes "b maxdepth" per block
 *       to that file (deepest surviving interval; -1 = discarded at the root).
 *   enum N T
 *       Self-test: the set of carry-free j < 2^T found by the tree must equal
 *       the set found by brute force (compared by count, sum and a hash).
 *   list N J
 *       Prints every j in [1, J] that is carry-free for all p | N.
 *   count N B threads p1 [p2 ...]
 *       For each block b < B: the number of j that are carry-free for the
 *       listed primes only (used to test the independence heuristic).
 *
 * BUILD
 *   cc -O2 -o a383505 a383505.c -I/opt/homebrew/include -L/opt/homebrew/lib -lgmp -lpthread
 *
 * LIMITS AND FAILURE MODES
 *   - n must be >= 1 with at most MAXP distinct prime factors (all 64-bit n).
 *   - Every prime power p^e || n must be <= MAXPE (residue tables have p^e
 *     entries); larger n are rejected with an error message.
 *   - Memory: ctx_init stores all powers p^0 .. p^K needed for numbers up to
 *     n^2 * 2^(B+2); this is O(B^2) bits per prime (about 75 MB for n = 30,
 *     B = 33220).  Out-of-memory aborts with a message.
 *   - Running time is not bounded for n that have huge solutions; use the
 *     node limit in search mode.
 *   - Arguments are parsed with strtoul/atoi; non-numeric text reads as 0 and
 *     is then rejected by the range checks in main().
 */
#include <gmp.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXP 16             /* max distinct primes of n (2*3*...*53 > 2^64) */
#define MAXPE (1UL << 26)   /* max prime power p^e || n (table size limit)  */

/* ------------------------------------------------------------------------- */
/* Data structures                                                           */
/* ------------------------------------------------------------------------- */

/*
 * ctx_t: everything that depends only on n (read-only during the search, so
 * it is shared by all threads).
 *   n        the sequence index
 *   np       number of prime factors handled (may be reduced in count mode)
 *   p[i]     i-th prime factor, e[i] its exponent, pe[i] = p^e
 *   q[i]     n / p^e  (A = q*j, S = q*(n*j-1) in base p)
 *   pw[i][k] = p^k as GMP integers, k = 0 .. npw[i]-1
 *   ftab[i][x] = product of the integers in [1, x] not divisible by p, mod p^e,
 *              for x = 0 .. p^e  (ftab[i][p^e] is +-1 mod p^e)
 */
typedef struct {
    unsigned long n;
    int np;
    unsigned long p[MAXP], pe[MAXP], q[MAXP];
    int e[MAXP];
    mpz_t *pw[MAXP];
    int npw[MAXP];
    unsigned long *ftab[MAXP];
} ctx_t;

/*
 * work_t: per-thread scratch space and DFS state.
 *   Alo..d    GMP temporaries used by interval_ok (never shared between threads)
 *   lo, hi    the explicit DFS stack of intervals, cap entries each
 *   dep       depth of each stack entry below the root of the current dfs() call
 *   maxdepth  deepest interval that survived interval_ok in the last dfs() call
 *   nodes     cumulative number of intervals examined (over all dfs() calls)
 *   leaves    cumulative number of carry-free single j reached
 */
typedef struct {
    mpz_t Alo, Ahi, Slo, Shi, t, a, s, d;
    mpz_t *lo, *hi;
    int *dep;
    int cap;
    int maxdepth;
    uint64_t nodes, leaves;
} work_t;

/* ------------------------------------------------------------------------- */
/* Small utilities                                                           */
/* ------------------------------------------------------------------------- */

/*
 * xmalloc / xcalloc: malloc and calloc that never return NULL.
 *   Input:   size in bytes (xcalloc: count and element size)
 *   Output:  pointer to the allocated block (xcalloc: zero-filled)
 *   Failure: on out-of-memory, prints a message and exits with status 2
 *            instead of crashing later on a NULL pointer.
 */
static void *xmalloc(size_t size)
{
    void *ptr = malloc(size ? size : 1);
    if (!ptr) { fprintf(stderr, "a383505: out of memory (%zu bytes)\n", size); exit(2); }
    return ptr;
}

static void *xcalloc(size_t count, size_t size)
{
    void *ptr = calloc(count ? count : 1, size ? size : 1);
    if (!ptr) { fprintf(stderr, "a383505: out of memory (%zu x %zu bytes)\n", count, size); exit(2); }
    return ptr;
}

/* ------------------------------------------------------------------------- */
/* Setup                                                                     */
/* ------------------------------------------------------------------------- */

/*
 * ctx_init: factor n and build the per-n tables.
 *   Inputs:  c       context to fill (any previous contents are overwritten)
 *            n       sequence index, n >= 1
 *            maxbits search bound: the program will examine j < 2^maxbits, so
 *                    all numbers handled are below n^2 * 2^maxbits
 *   Output:  c filled in; for n = 1, c->np = 0 (no conditions at all)
 *   Method:  trial division; then for each p^e || n: q = n/p^e, the powers
 *            p^k up to beyond n^2 * 2^(maxbits+2) (so common_shift never runs
 *            off the end of the table), and the residue table ftab.
 *   Failure: exits with a message if n has more than MAXP distinct primes or
 *            a prime power exceeds MAXPE; exits on out-of-memory (the power
 *            table is O(maxbits^2) bits per prime).
 *   Cost:    O(maxbits / log2(p)) GMP multiplications per prime, plus p^e
 *            steps for ftab.
 */
static void ctx_init(ctx_t *c, unsigned long n, int maxbits)
{
    memset(c, 0, sizeof *c);
    c->n = n;
    unsigned long m = n;
    for (unsigned long p = 2; p * p <= m; p++) {
        if (m % p) continue;
        int e = 0;
        unsigned long pe = 1;
        while (m % p == 0) { m /= p; e++; pe *= p; }
        if (c->np == MAXP) { fprintf(stderr, "a383505: n has too many prime factors\n"); exit(1); }
        c->p[c->np] = p; c->e[c->np] = e; c->pe[c->np] = pe; c->np++;
    }
    if (m > 1) {
        if (c->np == MAXP) { fprintf(stderr, "a383505: n has too many prime factors\n"); exit(1); }
        c->p[c->np] = m; c->e[c->np] = 1; c->pe[c->np] = m; c->np++;
    }
    for (int i = 0; i < c->np; i++) {
        unsigned long p = c->p[i], pe = c->pe[i];
        if (pe > MAXPE) {
            fprintf(stderr, "a383505: prime power %lu dividing n exceeds the table limit %lu\n", pe, MAXPE);
            exit(1);
        }
        c->q[i] = n / pe;
        /* S < n^2 * 2^maxbits; build powers of p a little beyond that bound */
        mpz_t lim;
        mpz_init_set_ui(lim, n);
        mpz_mul_ui(lim, lim, n);
        mpz_mul_2exp(lim, lim, maxbits + 2);
        int cnt = 2;
        mpz_t t;
        mpz_init_set_ui(t, 1);
        while (mpz_cmp(t, lim) <= 0) { mpz_mul_ui(t, t, p); cnt++; }
        c->npw[i] = cnt + 2;
        c->pw[i] = xmalloc(sizeof(mpz_t) * c->npw[i]);
        mpz_init_set_ui(c->pw[i][0], 1);
        for (int k = 1; k < c->npw[i]; k++) {
            mpz_init(c->pw[i][k]);
            mpz_mul_ui(c->pw[i][k], c->pw[i][k - 1], p);
        }
        mpz_clear(t); mpz_clear(lim);
        /* ftab[x] = prod_{1 <= y <= x, p does not divide y} y  (mod p^e) */
        c->ftab[i] = xmalloc(sizeof(unsigned long) * (pe + 1));
        c->ftab[i][0] = 1 % pe;
        for (unsigned long x = 1; x <= pe; x++)
            c->ftab[i][x] = (x % p) ? (unsigned long)((unsigned __int128)c->ftab[i][x - 1] * x % pe)
                                    : c->ftab[i][x - 1];
    }
}

/*
 * work_init: allocate per-thread scratch space.
 *   Inputs:  w    work area to initialise
 *            cap  DFS stack capacity.  A dfs() over an interval of W values
 *                 needs at most ceil(log2 W) + 3 entries; callers pass
 *                 2*B + 16 for intervals of at most 2^B values.
 *   Output:  w ready for dfs(); counters set to zero.
 *   Failure: exits on out-of-memory.  Release with work_clear().
 */
static void work_init(work_t *w, int cap)
{
    mpz_inits(w->Alo, w->Ahi, w->Slo, w->Shi, w->t, w->a, w->s, w->d, NULL);
    w->cap = cap;
    w->lo = xmalloc(sizeof(mpz_t) * cap);
    w->hi = xmalloc(sizeof(mpz_t) * cap);
    for (int i = 0; i < cap; i++) { mpz_init(w->lo[i]); mpz_init(w->hi[i]); }
    w->dep = xcalloc(cap, sizeof(int));
    w->maxdepth = -1;
    w->nodes = w->leaves = 0;
}

/* work_clear: free everything allocated by work_init (w is unusable afterwards). */
static void work_clear(work_t *w)
{
    mpz_clears(w->Alo, w->Ahi, w->Slo, w->Shi, w->t, w->a, w->s, w->d, NULL);
    for (int i = 0; i < w->cap; i++) { mpz_clear(w->lo[i]); mpz_clear(w->hi[i]); }
    free(w->lo); free(w->hi); free(w->dep);
}

/* ------------------------------------------------------------------------- */
/* The elimination test                                                      */
/* ------------------------------------------------------------------------- */

/*
 * common_shift: how many low base-p digits differ within [x, y].
 *   Inputs:  c, i       context and prime index (p = c->p[i])
 *            x, y       0 <= x <= y < p^(c->npw[i] - 1)
 *            tmp, tmp2  scratch GMP integers (clobbered)
 *   Returns: the smallest I >= 0 with floor(x / p^I) == floor(y / p^I).
 *            Every integer z in [x, y] then has the same base-p digits as x
 *            at all positions >= I (floor(z/p^I) is monotone in z).
 *   Method:  p = 2: I = bit length of (x XOR y).  Otherwise start from a lower
 *            bound for the number of base-p digits of y - x (p^I <= y - x
 *            forces different quotients) and increase I until the quotients
 *            agree.  For p <= 62 the start comes from mpz_sizeinbase (exact or
 *            one too big, hence the -1); GMP does not support larger bases, so
 *            for p > 62 a double-precision log2 gives the start, again lowered
 *            by one for safety.  Only the start point uses floating point; the
 *            answer itself is decided by exact comparisons.
 *   Failure: if y >= p^(npw-1) the loop could index past the power table
 *            (undefined behaviour); ctx_init sizes the table so that this
 *            cannot happen for intervals inside [1, 2^maxbits).
 *   Cost:    usually 1-2 iterations, each two GMP divisions.
 */
static int common_shift(const ctx_t *c, int i, mpz_t x, mpz_t y, mpz_t tmp, mpz_t tmp2)
{
    unsigned long p = c->p[i];
    mpz_sub(tmp, y, x);
    if (mpz_sgn(tmp) == 0) return 0;
    if (p == 2) {
        mpz_xor(tmp, x, y);
        return (int)mpz_sizeinbase(tmp, 2);
    }
    int I;
    if (p <= 62) {
        I = (int)mpz_sizeinbase(tmp, p) - 1; /* exact digit count or one more */
    } else { /* mpz_sizeinbase only supports bases <= 62: use a safe lower bound */
        static __thread unsigned long lp = 0;
        static __thread double l2p = 0;
        if (lp != p) { lp = p; l2p = __builtin_log2((double)p); }
        I = (int)((double)(mpz_sizeinbase(tmp, 2) - 1) / l2p) - 1;
    }
    if (I < 0) I = 0;
    for (;;) {
        mpz_tdiv_q(tmp, x, c->pw[i][I]);
        mpz_tdiv_q(tmp2, y, c->pw[i][I]);
        if (mpz_cmp(tmp, tmp2) == 0) return I;
        I++;
    }
}

/*
 * digits_le: digit-wise domination test in base p.
 *   Inputs:  p       the base (a prime here, but any p >= 2 works)
 *            a, s    non-negative integers, aligned at the units digit
 *            t1, t2  scratch GMP integers (clobbered)
 *   Returns: 1 if every base-p digit of a is <= the digit of s at the same
 *            position (digits beyond the length of a count as 0), else 0.
 *            By Kummer's theorem this is "a + (s - a) has no carries", i.e.
 *            p does not divide C(s, a), when a <= s.
 *   Method:  p = 2: a AND (NOT s) == 0.  Otherwise compare digit by digit,
 *            using machine words when both numbers fit.
 *   Failure: negative inputs give meaningless results (never happens: A and
 *            S are >= 0 for j >= 1).
 */
static int digits_le(unsigned long p, mpz_t a, mpz_t s, mpz_t t1, mpz_t t2)
{
    if (p == 2) {
        mpz_com(t1, s);
        mpz_and(t1, t1, a);
        return mpz_sgn(t1) == 0;
    }
    if (mpz_fits_ulong_p(a) && mpz_fits_ulong_p(s)) {
        unsigned long x = mpz_get_ui(a), y = mpz_get_ui(s);
        while (x) {
            if (x % p > y % p) return 0;
            x /= p; y /= p;
        }
        return 1;
    }
    mpz_set(t1, a);
    mpz_set(t2, s);
    while (mpz_sgn(t1)) {
        unsigned long da = mpz_tdiv_q_ui(t1, t1, p);
        unsigned long ds = mpz_tdiv_q_ui(t2, t2, p);
        if (da > ds) return 0;
    }
    return 1;
}

/*
 * interval_ok: the elimination test for one interval of j.
 *   Inputs:  c       context (all primes in c->p[0..np-1] are tested)
 *            w       scratch space (its GMP temporaries are clobbered)
 *            lo, hi  1 <= lo <= hi
 *   Returns: 0  = proof that NO j in [lo, hi] is carry-free for all primes:
 *                 for some p, the base-p digits shared by A(j) and S(j) over
 *                 the whole interval already contain a position where the
 *                 digit of A exceeds the digit of S;
 *            1  = no such proof at this resolution (the interval may or may
 *                 not contain carry-free j).  For lo == hi the test is
 *                 complete: 1 means j = lo is carry-free for every p.
 *   Method:  for each p: compute A and S at both ends, I = the larger of the
 *            two common_shift values, then compare A(lo)/p^I with S(lo)/p^I
 *            digit by digit (digits_le).
 *   Why it is sound: A and S are increasing in j, so their digits at
 *            positions >= I are the same for every j in [lo, hi].
 *   Cost:    a handful of GMP operations per prime.
 */
static int interval_ok(const ctx_t *c, work_t *w, mpz_t lo, mpz_t hi)
{
    for (int i = 0; i < c->np; i++) {
        unsigned long q = c->q[i];
        mpz_mul_ui(w->Alo, lo, q);
        mpz_mul_ui(w->Ahi, hi, q);
        mpz_mul_ui(w->Slo, lo, c->n); mpz_sub_ui(w->Slo, w->Slo, 1); mpz_mul_ui(w->Slo, w->Slo, q);
        mpz_mul_ui(w->Shi, hi, c->n); mpz_sub_ui(w->Shi, w->Shi, 1); mpz_mul_ui(w->Shi, w->Shi, q);
        int IA = common_shift(c, i, w->Alo, w->Ahi, w->t, w->d);
        int IS = common_shift(c, i, w->Slo, w->Shi, w->t, w->d);
        int I = IA > IS ? IA : IS;
        if (c->p[i] == 2) {
            mpz_tdiv_q_2exp(w->a, w->Alo, I);
            mpz_tdiv_q_2exp(w->s, w->Slo, I);
        } else {
            mpz_tdiv_q(w->a, w->Alo, c->pw[i][I]);
            mpz_tdiv_q(w->s, w->Slo, c->pw[i][I]);
        }
        if (!digits_le(c->p[i], w->a, w->s, w->t, w->d)) return 0;
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Exact residue of C(m, r) modulo a prime power (used only at the leaves)   */
/* ------------------------------------------------------------------------- */

/*
 * inv_mod: inverse of a modulo m (extended Euclid).
 *   Inputs:  a, m with m >= 1
 *   Returns: x in [0, m) with a*x == 1 (mod m); 0 if gcd(a, m) != 1 (and 0
 *            for m = 1, which is correct there).
 *   Failure: intermediate products overflow for m >= 2^62; m = p^e is at
 *            most MAXPE here.
 */
static unsigned long inv_mod(unsigned long a, unsigned long m)
{
    long long t = 0, nt = 1, r = (long long)m, nr = (long long)(a % m);
    while (nr) {
        long long qq = r / nr, tmp;
        tmp = t - qq * nt; t = nt; nt = tmp;
        tmp = r - qq * nr; r = nr; nr = tmp;
    }
    if (r != 1) return 0;
    if (t < 0) t += (long long)m;
    return (unsigned long)t;
}

/*
 * fact_unit: the p-free part of N!, modulo p^e.
 *   Inputs:  c, i   context and prime index (p = c->p[i], p^e = c->pe[i])
 *            N0     N >= 0 (not modified)
 *   Returns: N! / p^v_p(N!)  mod p^e, a unit in [0, p^e).
 *   Method:  N! = (product of y <= N with p not dividing y) * p^floor(N/p) *
 *            floor(N/p)!, applied recursively.  The first product is
 *            ftab[p^e]^floor(N/p^e) * ftab[N mod p^e]; ftab[p^e] is +-1 (the
 *            generalised Wilson theorem), so the power only needs the parity
 *            of floor(N/p^e).
 *   Cost:    O(log_p N) GMP divisions by small integers.
 */
static unsigned long fact_unit(const ctx_t *c, int i, mpz_t N0)
{
    unsigned long p = c->p[i], pe = c->pe[i];
    unsigned long full = c->ftab[i][pe]; /* +-1 mod p^e */
    unsigned __int128 res = 1 % pe;
    mpz_t N, qt;
    mpz_init_set(N, N0);
    mpz_init(qt);
    while (mpz_sgn(N)) {
        unsigned long r = mpz_fdiv_q_ui(qt, N, pe); /* qt = N / pe, r = N mod pe */
        if (full != 1 % pe && mpz_odd_p(qt)) res = res * full % pe;
        res = res * c->ftab[i][r] % pe;
        mpz_fdiv_q_ui(N, N, p);
    }
    mpz_clear(N); mpz_clear(qt);
    return (unsigned long)res;
}

/*
 * binom_mod_pe: C(m, r) modulo p^e.
 *   Inputs:  c, i   context and prime index
 *            m, r   0 <= r <= m (not modified)
 *   Returns: C(m, r) mod p^e in [0, p^e).
 *   Method:  v = number of carries when adding r and m-r in base p (Kummer:
 *            v = v_p(C(m, r))).  If v >= e the result is 0.  Otherwise
 *            C(m, r) = p^v * (m!)_p / ((r!)_p ((m-r)!)_p) with the p-free
 *            factorial parts from fact_unit, all invertible mod p^e.
 *   Failure: r > m is not supported (m - r would be negative).
 *   Cost:    O(log_p m) GMP operations; only called for surviving leaves.
 */
static unsigned long binom_mod_pe(const ctx_t *c, int i, mpz_t m, mpz_t r)
{
    unsigned long p = c->p[i], pe = c->pe[i];
    mpz_t mr;
    mpz_init(mr);
    mpz_sub(mr, m, r);
    /* Kummer: number of carries adding r and m-r in base p */
    unsigned long carries = 0;
    {
        mpz_t x, y;
        mpz_init_set(x, r); mpz_init_set(y, mr);
        unsigned long carry = 0;
        while (mpz_sgn(x) || mpz_sgn(y) || carry) {
            unsigned long dx = mpz_fdiv_q_ui(x, x, p), dy = mpz_fdiv_q_ui(y, y, p);
            carry = (dx + dy + carry) >= p;
            carries += carry;
        }
        mpz_clear(x); mpz_clear(y);
    }
    if (carries >= (unsigned long)c->e[i]) { mpz_clear(mr); return 0; }
    unsigned long num = fact_unit(c, i, m);
    unsigned long den = (unsigned long)((unsigned __int128)fact_unit(c, i, r) * fact_unit(c, i, mr) % pe);
    unsigned __int128 res = (unsigned __int128)num * inv_mod(den, pe) % pe;
    for (unsigned long k = 0; k < carries; k++) res = res * p % pe;
    mpz_clear(mr);
    return (unsigned long)res;
}

/*
 * leaf_ok: the full congruence test for one j.
 *   Inputs:  c   context (all primes of n must be present for a real test)
 *            j   j >= 1
 *   Returns: 1 if, with k = j*n - 1, C(k*n, k+1) == p^e - 1 (mod p^e) for
 *            every p^e in c, i.e. C(k*n, k+1) == -1 (mod n); else 0.
 *   Note:    for n = 1 (no primes) it returns 1, matching a(1) = 0 (j = 1).
 */
static int leaf_ok(const ctx_t *c, mpz_t j)
{
    int ok = 1;
    mpz_t k, m, r;
    mpz_inits(k, m, r, NULL);
    mpz_mul_ui(k, j, c->n); mpz_sub_ui(k, k, 1);
    mpz_mul_ui(m, k, c->n);
    mpz_add_ui(r, k, 1);
    for (int i = 0; i < c->np && ok; i++)
        if (binom_mod_pe(c, i, m, r) != c->pe[i] - 1) ok = 0;
    mpz_clears(k, m, r, NULL);
    return ok;
}

/* ------------------------------------------------------------------------- */
/* The search tree                                                           */
/* ------------------------------------------------------------------------- */

/* Callback type for dfs(): called with each carry-free j, in increasing order. */
typedef void (*collect_fn)(mpz_t j, void *arg);

/* Interval budget compared with the cumulative w->nodes of the work area
 * passed to dfs(); 0 = unlimited.  Set from the command line in search mode,
 * where each n gets a fresh work area, so the budget is per n. */
static uint64_t node_limit = 0;

/*
 * dfs: depth-first interval elimination over [lo0, hi0].
 *   Inputs:  c          context
 *            w          work area (stack capacity must cover the depth)
 *            lo0, hi0   1 <= lo0 <= hi0
 *            out        receives the solution (search use)
 *            collect    NULL for search use; otherwise a callback
 *            arg        passed to collect
 *   Returns: search use (collect == NULL):
 *              1  out = least j in [lo0, hi0] with leaf_ok(j)
 *              0  there is no such j
 *             -1  the node limit was reached first (nothing proven for the
 *                 unfinished part)
 *            collect use: calls collect(j) for every j in [lo0, hi0] that is
 *              carry-free for all primes in c, in increasing order; returns 0
 *              (or -1 on node limit).
 *   Side effects: w->nodes, w->leaves (cumulative), w->maxdepth (this call).
 *   Method:  explicit stack; each interval is tested with interval_ok,
 *            discarded, or split at the midpoint with the left half on top
 *            of the stack so that intervals are finished in increasing order
 *            of j.  This order is what makes the first solution the least.
 *   Failure: exits with "stack overflow" if the interval is wider than the
 *            capacity given to work_init allows (cannot happen with the
 *            capacities used in this file).
 */
static int dfs(const ctx_t *c, work_t *w, mpz_t lo0, mpz_t hi0, mpz_t out, collect_fn collect, void *arg)
{
    int sp = 0;
    mpz_set(w->lo[0], lo0);
    mpz_set(w->hi[0], hi0);
    w->dep[0] = 0;
    w->maxdepth = -1;
    sp = 1;
    while (sp) {
        sp--;
        mpz_t *lo = &w->lo[sp], *hi = &w->hi[sp];
        int d = w->dep[sp];
        w->nodes++;
        if (node_limit && w->nodes > node_limit) return -1;
        if (!interval_ok(c, w, *lo, *hi)) continue;
        if (d > w->maxdepth) w->maxdepth = d;
        if (mpz_cmp(*lo, *hi) == 0) {
            w->leaves++;
            if (collect) { collect(*lo, arg); continue; }
            if (leaf_ok(c, *lo)) { mpz_set(out, *lo); return 1; }
            continue;
        }
        if (sp + 2 > w->cap) { fprintf(stderr, "a383505: DFS stack overflow\n"); exit(1); }
        /* children: [lo, mid] (searched first) and [mid+1, hi] */
        mpz_add(w->t, *lo, *hi);
        mpz_fdiv_q_2exp(w->t, w->t, 1);
        /* right child goes to slot sp, left child to slot sp+1 (popped first) */
        mpz_add_ui(w->lo[sp + 1], w->t, 1); /* temp: right lo */
        mpz_set(w->hi[sp + 1], *hi);        /* temp: right hi */
        mpz_swap(w->lo[sp], w->lo[sp + 1]); /* lo[sp] = right lo, lo[sp+1] = old lo */
        mpz_swap(w->hi[sp], w->hi[sp + 1]); /* hi[sp] = right hi, hi[sp+1] = old hi */
        mpz_set(w->hi[sp + 1], w->t);       /* left = [old lo, mid] */
        w->dep[sp] = w->dep[sp + 1] = d + 1;
        sp += 2;
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Mode "search": many n, one thread per n                                   */
/* ------------------------------------------------------------------------- */

/* Shared state for search mode: the range of n, the next n to hand out, the
 * finished result lines (indexed by n - n1) and the next line to print. */
typedef struct {
    unsigned long n1, n2, next, printed;
    int B;
    pthread_mutex_t mu;
    char **lines;
} multi_t;

/*
 * search_one: least solution for one n with j < 2^B.
 *   Inputs:  n >= 1, B >= 1, buf/bufsz output buffer
 *   Output:  one result line in buf (formats listed in the file header);
 *            a(1) = 0 is answered directly.
 *   Method:  dfs() on the blocks [2^b, 2^(b+1)), b = 0 .. B-1, in order;
 *            stops at the first block with a solution.
 *   Failure: the node limit gives "(node limit)" with the block reached;
 *            blocks below it were finished, so "no solution with j < 2^b"
 *            still holds.  A too-small buf truncates the line (the caller
 *            sizes it for the longest possible numbers).
 */
static void search_one(unsigned long n, int B, char *buf, size_t bufsz)
{
    if (n == 1) { snprintf(buf, bufsz, "1 0 j=- nodes=0"); return; }
    ctx_t c;
    ctx_init(&c, n, B);
    work_t w;
    work_init(&w, 2 * B + 16);
    mpz_t lo, hi, out;
    mpz_inits(lo, hi, out, NULL);
    int found = 0, b;
    for (b = 0; b < B && !found; b++) {
        mpz_set_ui(lo, 1); mpz_mul_2exp(lo, lo, b);
        mpz_mul_2exp(hi, lo, 1); mpz_sub_ui(hi, hi, 1);
        found = dfs(&c, &w, lo, hi, out, NULL, NULL);
        if (found < 0) break;
    }
    if (found < 0) {
        snprintf(buf, bufsz, "%lu ? none_with_j<2^%d (node limit) nodes=%llu leaves=%llu", n, b,
                 (unsigned long long)w.nodes, (unsigned long long)w.leaves);
    } else if (found) {
        mpz_t k;
        mpz_init(k);
        mpz_mul_ui(k, out, n); mpz_sub_ui(k, k, 1);
        gmp_snprintf(buf, bufsz, "%lu %Zd j=%Zd nodes=%llu leaves=%llu", n, k, out,
                     (unsigned long long)w.nodes, (unsigned long long)w.leaves);
        mpz_clear(k);
    } else {
        snprintf(buf, bufsz, "%lu ? none_with_j<2^%d nodes=%llu leaves=%llu", n, B,
                 (unsigned long long)w.nodes, (unsigned long long)w.leaves);
    }
    mpz_clears(lo, hi, out, NULL);
    work_clear(&w);
}

/*
 * multi_worker: thread body for search mode.
 *   Input:   arg = multi_t*
 *   Loop:    take the next n, run search_one, store the line, then print all
 *            consecutive finished lines so that output is in increasing n.
 *   Output:  lines on stdout (flushed after each one).
 */
static void *multi_worker(void *arg)
{
    multi_t *M = arg;
    for (;;) {
        pthread_mutex_lock(&M->mu);
        unsigned long n = M->next++;
        pthread_mutex_unlock(&M->mu);
        if (n > M->n2) break;
        size_t sz = 4096 + 4 * (size_t)M->B; /* k and j have < 0.31*B + 10 digits each */
        char *buf = xmalloc(sz);
        search_one(n, M->B, buf, sz);
        pthread_mutex_lock(&M->mu);
        M->lines[n - M->n1] = buf;
        while (M->printed <= M->n2 && M->lines[M->printed - M->n1]) {
            printf("%s\n", M->lines[M->printed - M->n1]);
            fflush(stdout);
            M->printed++;
        }
        pthread_mutex_unlock(&M->mu);
    }
    return NULL;
}

/* ------------------------------------------------------------------------- */
/* Mode "single": one n, blocks in parallel                                  */
/* ------------------------------------------------------------------------- */

/* Shared state for single mode.
 *   B, next   blocks next .. B-1 are still to be handed out (in increasing b)
 *   best      smallest block index known to contain a solution (-1: none yet)
 *   bestj     the least solution in block best
 *   nodes, leaves  totals over all finished blocks
 *   done_upto all blocks below this index are finished (for progress output)
 *   finished  per-block "done" flags; maxdep: per-block w.maxdepth */
typedef struct {
    ctx_t c;
    int B, next, best;
    pthread_mutex_t mu;
    mpz_t bestj;
    uint64_t nodes, leaves;
    int done_upto;
    char *finished;
    int *maxdep;
} single_t;

/*
 * single_worker: thread body for single mode.
 *   Input:   arg = single_t*
 *   Loop:    take the next block (blocks are handed out in increasing order),
 *            search it completely, record the result.  Threads stop taking
 *            blocks above the best solution block found so far.
 *   Why the result is the least solution: a block below `best` was handed
 *            out before `best`, and every handed-out block is finished, so all
 *            lower blocks are fully searched; within a block dfs() returns the
 *            least solution.
 *   Output:  occasional progress lines on stderr.
 */
static void *single_worker(void *arg)
{
    single_t *S = arg;
    work_t w;
    work_init(&w, 2 * S->B + 16);
    mpz_t lo, hi, out;
    mpz_inits(lo, hi, out, NULL);
    for (;;) {
        pthread_mutex_lock(&S->mu);
        int b = S->next++;
        int stop = (b >= S->B) || (S->best >= 0 && b > S->best);
        pthread_mutex_unlock(&S->mu);
        if (stop) break;
        mpz_set_ui(lo, 1); mpz_mul_2exp(lo, lo, b);
        mpz_mul_2exp(hi, lo, 1); mpz_sub_ui(hi, hi, 1);
        uint64_t n0 = w.nodes, l0 = w.leaves;
        int found = dfs(&S->c, &w, lo, hi, out, NULL, NULL);
        pthread_mutex_lock(&S->mu);
        S->nodes += w.nodes - n0;
        S->leaves += w.leaves - l0;
        if (found > 0 && (S->best < 0 || b < S->best)) { S->best = b; mpz_set(S->bestj, out); }
        S->finished[b] = 1;
        S->maxdep[b] = w.maxdepth;
        int before = S->done_upto;
        while (S->done_upto < S->B && S->finished[S->done_upto]) S->done_upto++;
        if (S->done_upto / 1024 != before / 1024)
            fprintf(stderr, "  n=%lu: blocks < %d done, nodes=%llu\n", S->c.n, S->done_upto,
                    (unsigned long long)S->nodes);
        pthread_mutex_unlock(&S->mu);
    }
    mpz_clears(lo, hi, out, NULL);
    work_clear(&w);
    return NULL;
}

/* ------------------------------------------------------------------------- */
/* Modes "enum", "list", "count": callbacks and helpers                      */
/* ------------------------------------------------------------------------- */

/* acc_t / acc_add: order-independent fingerprint (count, sum, xor-hash) of a
 * set of j < 2^64, used by enum mode to compare the tree with brute force. */
typedef struct { uint64_t count, sum, x; } acc_t;
static void acc_add(mpz_t j, void *arg)
{
    acc_t *a = arg;
    uint64_t v = mpz_get_ui(j);
    a->count++; a->sum += v; a->x ^= v * 0x9E3779B97F4A7C15ULL;
}

/* print_j: list mode callback, prints j on its own line. */
static void print_j(mpz_t j, void *arg)
{
    (void)arg;
    gmp_printf("%Zd\n", j);
}

/* count_j: count mode callback, increments the uint64_t counter at arg. */
static void count_j(mpz_t j, void *arg)
{
    (void)j;
    (*(uint64_t *)arg)++;
}

/* Shared state for count mode: blocks are handed out from B-1 down to 0
 * (largest first, since they take longest); cnt[b] receives the result. */
typedef struct {
    ctx_t *c;
    int B, next;
    uint64_t *cnt;
    pthread_mutex_t mu;
} count_t;

/*
 * count_worker: thread body for count mode.
 *   Input:   arg = count_t*
 *   Output:  C->cnt[b] = number of j in [2^b, 2^(b+1)) that are carry-free
 *            for the primes left in C->c.
 *   Note:    the cost grows with the counts themselves, so only use block
 *            ranges where the counts stay moderate.
 */
static void *count_worker(void *arg)
{
    count_t *C = arg;
    work_t w;
    work_init(&w, 2 * C->B + 16);
    mpz_t lo, hi, out;
    mpz_inits(lo, hi, out, NULL);
    for (;;) {
        pthread_mutex_lock(&C->mu);
        int b = C->next--;
        pthread_mutex_unlock(&C->mu);
        if (b < 0) break;
        mpz_set_ui(lo, 1); mpz_mul_2exp(lo, lo, b);
        mpz_mul_2exp(hi, lo, 1); mpz_sub_ui(hi, hi, 1);
        uint64_t k = 0;
        dfs(C->c, &w, lo, hi, out, count_j, &k);
        C->cnt[b] = k;
    }
    mpz_clears(lo, hi, out, NULL);
    work_clear(&w);
    return NULL;
}

/*
 * brute_carry_free: the carry-free test done the slow, obvious way.
 *   Inputs:  c, j  (1 <= j)
 *   Returns: 1 if for every p in c every base-p digit of q*j is <= the digit
 *            of q*(n*j - 1); else 0.  Independent of interval_ok.
 *   Failure: uses 128-bit arithmetic, so q*n*j must stay below 2^128 (enum
 *            mode limits j < 2^48).
 */
static int brute_carry_free(const ctx_t *c, uint64_t j)
{
    for (int i = 0; i < c->np; i++) {
        unsigned __int128 A = (unsigned __int128)c->q[i] * j;
        unsigned __int128 S = (unsigned __int128)c->q[i] * ((unsigned __int128)c->n * j - 1);
        unsigned long p = c->p[i];
        while (A) {
            if (A % p > S % p) return 0;
            A /= p; S /= p;
        }
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Command line                                                              */
/* ------------------------------------------------------------------------- */

/* usage: print the command summary to stderr and exit with status 1. */
static void usage(const char *prog)
{
    fprintf(stderr,
            "usage:\n"
            "  %s search N1 N2 B [threads] [nodelimit]  least solution with j < 2^B, N1 <= n <= N2\n"
            "  %s single N B [threads] [b0]             one n, blocks b0..B-1 in parallel\n"
            "  %s enum N T                              self-test: tree vs brute force, j < 2^T\n"
            "  %s list N J                              print every carry-free j in [1, J]\n"
            "  %s count N B threads p1 [p2 ...]         per block: #j carry-free for the listed primes\n"
            "(single mode: env DEPTHS=file writes the deepest surviving interval of every block)\n",
            prog, prog, prog, prog, prog);
    exit(1);
}

/*
 * main: dispatch on the mode word (argv[1]); see the file header for the
 * modes and their output.  Exit status: 0 on success, 1 on bad arguments,
 * 2 on out-of-memory.
 */
int main(int argc, char **argv)
{
    if (argc < 2) usage(argv[0]);
    if (!strcmp(argv[1], "search")) {
        if (argc < 5) usage(argv[0]);
        multi_t M;
        memset(&M, 0, sizeof M);
        M.n1 = strtoul(argv[2], 0, 10);
        M.n2 = strtoul(argv[3], 0, 10);
        M.B = atoi(argv[4]);
        int th = argc > 5 ? atoi(argv[5]) : 1;
        if (argc > 6) node_limit = strtoull(argv[6], 0, 10);
        if (M.n1 < 1 || M.n2 < M.n1 || M.B < 1 || th < 1) usage(argv[0]);
        M.next = M.printed = M.n1;
        pthread_mutex_init(&M.mu, NULL);
        M.lines = xcalloc(M.n2 - M.n1 + 1, sizeof(char *));
        pthread_t *T = xmalloc(sizeof(pthread_t) * th);
        for (int i = 0; i < th; i++) pthread_create(&T[i], NULL, multi_worker, &M);
        for (int i = 0; i < th; i++) pthread_join(T[i], NULL);
        return 0;
    }
    if (!strcmp(argv[1], "single")) {
        if (argc < 4) usage(argv[0]);
        single_t *S = xcalloc(1, sizeof *S);
        unsigned long n = strtoul(argv[2], 0, 10);
        S->B = atoi(argv[3]);
        int th = argc > 4 ? atoi(argv[4]) : 1;
        int b0 = argc > 5 ? atoi(argv[5]) : 0;
        if (n < 1 || S->B < 1 || th < 1 || b0 < 0 || b0 >= S->B) usage(argv[0]);
        ctx_init(&S->c, n, S->B);
        S->next = b0; S->best = -1; S->done_upto = b0;
        S->finished = xcalloc(S->B + 1, 1);
        S->maxdep = xcalloc(S->B + 1, sizeof(int));
        mpz_init(S->bestj);
        pthread_mutex_init(&S->mu, NULL);
        pthread_t *T = xmalloc(sizeof(pthread_t) * th);
        for (int i = 0; i < th; i++) pthread_create(&T[i], NULL, single_worker, S);
        for (int i = 0; i < th; i++) pthread_join(T[i], NULL);
        if (S->best >= 0) {
            mpz_t k;
            mpz_init(k);
            mpz_mul_ui(k, S->bestj, n); mpz_sub_ui(k, k, 1);
            gmp_printf("%lu %Zd j=%Zd (blocks %d..) nodes=%llu leaves=%llu\n", n, k, S->bestj, b0,
                       (unsigned long long)S->nodes, (unsigned long long)S->leaves);
        } else {
            printf("%lu ? none with 2^%d <= j < 2^%d nodes=%llu leaves=%llu\n", n, b0, S->B,
                   (unsigned long long)S->nodes, (unsigned long long)S->leaves);
        }
        if (getenv("DEPTHS")) { /* dump "b maxdepth" for every block */
            FILE *f = fopen(getenv("DEPTHS"), "w");
            if (!f) { perror(getenv("DEPTHS")); return 1; }
            for (int b = b0; b < S->B; b++) fprintf(f, "%d %d\n", b, S->maxdep[b]);
            fclose(f);
        }
        return 0;
    }
    if (!strcmp(argv[1], "count")) {
        if (argc < 6) usage(argv[0]);
        unsigned long n = strtoul(argv[2], 0, 10);
        int B = atoi(argv[3]), th = atoi(argv[4]);
        if (n < 2 || B < 1 || th < 1) usage(argv[0]);
        ctx_t c;
        ctx_init(&c, n, B);
        /* keep only the listed primes (they must divide n) */
        int keep = 0;
        for (int i = 0; i < c.np; i++) {
            int want = 0;
            for (int a = 5; a < argc; a++) if (strtoul(argv[a], 0, 10) == c.p[i]) want = 1;
            if (!want) continue;
            c.p[keep] = c.p[i]; c.e[keep] = c.e[i]; c.pe[keep] = c.pe[i]; c.q[keep] = c.q[i];
            c.pw[keep] = c.pw[i]; c.npw[keep] = c.npw[i]; c.ftab[keep] = c.ftab[i];
            keep++;
        }
        if (keep == 0) { fprintf(stderr, "a383505: none of the listed primes divides %lu\n", n); return 1; }
        c.np = keep;
        count_t C = {.c = &c, .B = B, .next = B - 1, .cnt = xcalloc(B, sizeof(uint64_t))};
        pthread_mutex_init(&C.mu, NULL);
        pthread_t *T = xmalloc(sizeof(pthread_t) * th);
        for (int i = 0; i < th; i++) pthread_create(&T[i], NULL, count_worker, &C);
        for (int i = 0; i < th; i++) pthread_join(T[i], NULL);
        for (int b = 0; b < B; b++) printf("%d %llu\n", b, (unsigned long long)C.cnt[b]);
        return 0;
    }
    if (!strcmp(argv[1], "list")) {
        if (argc < 4) usage(argv[0]);
        unsigned long n = strtoul(argv[2], 0, 10);
        mpz_t lo, hi, out;
        mpz_inits(lo, hi, out, NULL);
        mpz_set_ui(lo, 1);
        if (n < 1 || mpz_set_str(hi, argv[3], 10) != 0 || mpz_cmp_ui(hi, 1) < 0) usage(argv[0]);
        int B = (int)mpz_sizeinbase(hi, 2) + 1;
        ctx_t c;
        ctx_init(&c, n, B);
        work_t w;
        work_init(&w, 2 * B + 16);
        dfs(&c, &w, lo, hi, out, print_j, NULL);
        return 0;
    }
    if (!strcmp(argv[1], "enum")) {
        if (argc < 4) usage(argv[0]);
        unsigned long n = strtoul(argv[2], 0, 10);
        int T = atoi(argv[3]);
        if (n < 1 || T < 1 || T > 48) usage(argv[0]);
        ctx_t c;
        ctx_init(&c, n, T);
        work_t w;
        work_init(&w, 2 * T + 16);
        mpz_t lo, hi, out;
        mpz_inits(lo, hi, out, NULL);
        mpz_set_ui(lo, 1);
        mpz_set_ui(hi, 1); mpz_mul_2exp(hi, hi, T); mpz_sub_ui(hi, hi, 1);
        acc_t a = {0, 0, 0}, b = {0, 0, 0};
        dfs(&c, &w, lo, hi, out, acc_add, &a);
        uint64_t top = (uint64_t)1 << T;
        for (uint64_t j = 1; j < top; j++)
            if (brute_carry_free(&c, j)) {
                b.count++; b.sum += j; b.x ^= j * 0x9E3779B97F4A7C15ULL;
            }
        printf("n=%lu T=%d tree: count=%llu sum=%llu x=%llx | brute: count=%llu sum=%llu x=%llx %s\n", n, T,
               (unsigned long long)a.count, (unsigned long long)a.sum, (unsigned long long)a.x,
               (unsigned long long)b.count, (unsigned long long)b.sum, (unsigned long long)b.x,
               (a.count == b.count && a.sum == b.sum && a.x == b.x) ? "OK" : "MISMATCH");
        return 0;
    }
    fprintf(stderr, "a383505: unknown mode '%s'\n", argv[1]);
    usage(argv[0]);
    return 1;
}
