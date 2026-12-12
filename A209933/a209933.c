/*
 * a209933.c -- OEIS A209933: numbers k that are divisible by every digit of
 *              every divisor of k.
 *
 *   1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 15, 22, 24, 33, 44, 48, 55, 66, 77,
 *   88, 99, 132, 264, R19, 2*R19, ..., 9*R19, 12*R19, 24*R19, R23, ...
 *
 *   where R_j = (10^j - 1)/9 is the repunit with j ones (A002275).
 *
 * THEOREM.  k is a term if and only if
 *       k = 15,  k = 48,  or  k = c * R_j  with  c in C = {1,...,9, 12, 24}
 *   and  j = 1 or R_j prime (A004022; j in A004023 = 2, 19, 23, 317, 1031, ...).
 *
 * So the 24 known terms are the j = 1 and j = 2 blocks plus 15 and 48, the
 * conjectured a(25) = R19 is correct, a(25..35) = c*R19, a(36..46) = c*R23,
 * a(47..57) = c*R317 (317-319 digits) and a(58) = R1031.
 *
 * PROOF.
 *  (1) The digit set.  For a term k let A = {d in 1..9 : d | k}.  Every digit of
 *      every divisor of k lies in A (0 never divides k).  A depends only on
 *      g = gcd(k, 2520) = 2^a 3^b 5^e 7^f (a<=3, b<=2, e,f<=1); a>=1 and e=1
 *      together are impossible, because then 10 | k and the divisor 10 has a
 *      0.  That leaves 4*3*2*2 - 3*3*2 = 30 possible sets A.  Put L = lcm(A)
 *      (which equals g), so L | k.
 *
 *  (2) The automaton.  Write k = L*m.  For every divisor d of L, d*m = k/(L/d)
 *      is a divisor of k, so ALL the numbers d*m (d | L) have all their digits
 *      in A.  Read m from its least significant digit.  After j digits
 *      (r = m mod 10^j) the low j digits of d*m are fixed, and the rest of d*m
 *      depends only on the carry c_d = floor(d*r/10^j) < d.  Appending digit a
 *      on the left gives the next digit (c_d + d*a) mod 10, which must be in A,
 *      and the new carry floor((c_d + d*a)/10).  When m ends, the remaining
 *      digits of d*m are the digits of c_d.  So the carry vector (c_d)_{d|L} is
 *      the state of a finite automaton: m is "accepted" iff every step stays
 *      in A and the final carries have all digits in A.
 *
 *      Let v_j be the vector "number of digit strings of length j that reach
 *      each state".  v_{j+1} = T v_j for a fixed linear map T, so as soon as
 *      v_{j+p} = v_j the sequence is periodic forever, and the number of
 *      accepted m of every length is known.  The program finds that (for all
 *      30 sets) v_{j+1} = v_j already for some j <= 3, enumerates all accepted
 *      m of the short lengths explicitly, and checks that the accepted m are
 *        L in {1,...,9,12}: exactly the repunits R_j (one per length);
 *        L = 24:            the repunits, plus m = 2 (k = 48);
 *        L = 15:            only m = 1 (k = 15);
 *        the other 18 L:    nothing.
 *      For the lengths beyond the explicit ones the accepted count is 1 (resp.
 *      0) and the all-ones string is accepted (the digit-1 path ends in an
 *      accepting state with a digit-1 self-loop), so R_j is the only one.
 *      Hence every term other than 15 and 48 is c*R_j with c = L in C.
 *
 *  (3) Which c*R_j.  Let k = c*R_j be a term (c in C, j >= 2), A, L = c as in
 *      (1).  For every divisor D of R_j and every d | c, d*D divides k, so D is
 *      accepted by the automaton of A; D is odd, so D is a repunit R_t, and
 *      R_t | R_j forces t | j.  If j is composite, say j = s*t with 1 < t < j,
 *      then R_j/R_t = 100..0100..01 is a divisor of k with a 0 digit --
 *      contradiction.  If j is prime, every divisor of R_j is 1 or R_j, i.e.
 *      R_j is prime.  Conversely if R_j is prime (j >= 2), the divisors of
 *      c*R_j are d and d*R_j (d | c) -- repdigits d...d for d <= 9,
 *      12*R_j = 133...32 and 24*R_j = 266...64 -- whose digits all divide c.
 *      (j = 1 gives the terms c themselves.)                            QED
 *
 *  The only computer-assisted step is (2).  Everything else is elementary.
 *
 * MODES
 *   a209933 theorem          step (2) for all 30 digit sets: fixed point of
 *                            the count vector + explicit short strings.
 *   a209933 dfs D            independent check that needs no fixed point:
 *                            depth-first search over all m with <= D digits
 *                            for all 30 sets, and a full divisor check (GMP
 *                            factorization) of every accepted k = L*m.  This
 *                            lists every term below 10^D.
 *   a209933 brute N [thr]    plain brute force over 1..N (definition only).
 *   a209933 bfile [maxdig]   b-file from the theorem (terms with <= maxdig
 *                            digits, default 1000), every term re-checked
 *                            against the definition.
 *   a209933 selftest         theorem + brute 10^7 + dfs 30 + bfile, compared
 *                            with each other and with the 24 terms in OEIS.
 *
 * Build: see Makefile (needs GMP).  Single file, no other dependencies.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <unistd.h>
#include <gmp.h>

/* ------------------------------------------------------------------------ */
/* Digit sets                                                                */
/* ------------------------------------------------------------------------ */

#define MAXDIV 24 /* tau(504) = 24 is the most divisors any L has */

typedef struct {
    int L;            /* lcm of the digit set = gcd(k, 2520) */
    unsigned mask;    /* bit d set iff digit d is allowed (d | k); bit 0 never */
    int ndiv;         /* number of divisors of L */
    int div[MAXDIV];  /* divisors of L, ascending (div[0] = 1) */
} dset_t;

static dset_t SETS[32];
static int NSETS;

static int gcd_i(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

static void build_sets(void)
{
    static const int p3[3] = {1, 3, 9};
    NSETS = 0;
    for (int e2 = 0; e2 <= 3; e2++)
        for (int e3 = 0; e3 <= 2; e3++)
            for (int e5 = 0; e5 <= 1; e5++)
                for (int e7 = 0; e7 <= 1; e7++) {
                    if (e2 && e5) continue; /* 10 | k: divisor 10 has digit 0 */
                    int g = (1 << e2) * p3[e3] * (e5 ? 5 : 1) * (e7 ? 7 : 1);
                    dset_t *S = &SETS[NSETS++];
                    S->mask = 0;
                    S->L = 1;
                    for (int d = 1; d <= 9; d++)
                        if (g % d == 0) {
                            S->mask |= 1u << d;
                            S->L = S->L / gcd_i(S->L, d) * d;
                        }
                    if (S->L != g) { fprintf(stderr, "internal: L != g\n"); exit(1); }
                    S->ndiv = 0;
                    for (int d = 1; d <= S->L; d++)
                        if (S->L % d == 0) S->div[S->ndiv++] = d;
                }
    /* sort by L (insertion sort, 30 entries) */
    for (int i = 1; i < NSETS; i++) {
        dset_t t = SETS[i];
        int j = i - 1;
        while (j >= 0 && SETS[j].L > t.L) { SETS[j + 1] = SETS[j]; j--; }
        SETS[j + 1] = t;
    }
    if (NSETS != 30) { fprintf(stderr, "internal: %d digit sets\n", NSETS); exit(1); }
}

static void mask_str(unsigned mask, char *buf)
{
    char *p = buf;
    for (int d = 1; d <= 9; d++)
        if (mask >> d & 1) *p++ = (char)('0' + d);
    *p = 0;
}

/* The multipliers c that occur in the theorem (L = c). */
static int in_C(int L)
{
    return (L >= 1 && L <= 9) || L == 12 || L == 24;
}

/* ------------------------------------------------------------------------ */
/* The carry automaton                                                       */
/* ------------------------------------------------------------------------ */

/* One step: append digit a (as the new most significant digit of m) in the
 * state c (carries of d*m for each divisor d of L).  Returns 0 if some d*m
 * gets a digit outside the allowed set. */
static int step(const dset_t *S, const uint16_t *c, int a, uint16_t *out)
{
    for (int i = 0; i < S->ndiv; i++) {
        unsigned t = c[i] + (unsigned)S->div[i] * (unsigned)a;
        if (!(S->mask >> (t % 10) & 1)) return 0;
        out[i] = (uint16_t)(t / 10);
    }
    return 1;
}

/* m may end here iff every leftover carry (the high part of d*m) has all
 * its digits in the allowed set. */
static int accepting(const dset_t *S, const uint16_t *c)
{
    for (int i = 0; i < S->ndiv; i++)
        for (unsigned x = c[i]; x; x /= 10)
            if (!(S->mask >> (x % 10) & 1)) return 0;
    return 1;
}

/* ------------------------------------------------------------------------ */
/* theorem: count vectors to a fixed point / period                          */
/* ------------------------------------------------------------------------ */

#define MAXST 4096  /* states per count vector; far more than ever needed */
#define MAXJ  64    /* lengths to try before giving up on a period */

typedef struct { uint16_t c[MAXDIV]; uint64_t cnt; } sv_t;
typedef struct { int n; sv_t *e; } vec_t;

static int sv_cmp_n; /* number of carries compared (set before qsort) */
static int sv_cmp(const void *a, const void *b)
{
    return memcmp(((const sv_t *)a)->c, ((const sv_t *)b)->c, sizeof(uint16_t) * (size_t)sv_cmp_n);
}

/* v' = T v  (canonical: sorted by state, merged) */
static void vec_step(const dset_t *S, const vec_t *v, vec_t *w)
{
    sv_t *tmp = malloc(sizeof(sv_t) * (size_t)(v->n * 9 + 1));
    int n = 0;
    for (int i = 0; i < v->n; i++)
        for (int a = 1; a <= 9; a++) {
            if (!(S->mask >> a & 1)) continue;
            sv_t s;
            memset(&s, 0, sizeof s);
            if (!step(S, v->e[i].c, a, s.c)) continue;
            s.cnt = v->e[i].cnt;
            tmp[n++] = s;
        }
    sv_cmp_n = S->ndiv;
    qsort(tmp, (size_t)n, sizeof(sv_t), sv_cmp);
    w->e = malloc(sizeof(sv_t) * (size_t)(n + 1));
    w->n = 0;
    for (int i = 0; i < n; i++) {
        if (w->n && !memcmp(w->e[w->n - 1].c, tmp[i].c, sizeof(uint16_t) * (size_t)S->ndiv)) {
            if (w->e[w->n - 1].cnt > (UINT64_MAX >> 2)) {
                fprintf(stderr, "count overflow (exponential growth) for L=%d\n", S->L);
                exit(1);
            }
            w->e[w->n - 1].cnt += tmp[i].cnt;
        } else
            w->e[w->n++] = tmp[i];
    }
    if (w->n > MAXST) { fprintf(stderr, "too many states for L=%d\n", S->L); exit(1); }
    free(tmp);
}

static int vec_eq(const dset_t *S, const vec_t *a, const vec_t *b)
{
    if (a->n != b->n) return 0;
    for (int i = 0; i < a->n; i++)
        if (a->e[i].cnt != b->e[i].cnt ||
            memcmp(a->e[i].c, b->e[i].c, sizeof(uint16_t) * (size_t)S->ndiv))
            return 0;
    return 1;
}

static uint64_t vec_accepted(const dset_t *S, const vec_t *v)
{
    uint64_t s = 0;
    for (int i = 0; i < v->n; i++)
        if (accepting(S, v->e[i].c)) s += v->e[i].cnt;
    return s;
}

/* Explicit enumeration of all accepted m with exactly len digits (len small). */
typedef struct { uint64_t m[64]; int n; } mlist_t;

static void enum_accepted(const dset_t *S, int depth, int len, const uint16_t *c,
                          uint64_t m, uint64_t p10, mlist_t *out, uint64_t *nodes)
{
    for (int a = 1; a <= 9; a++) {
        if (!(S->mask >> a & 1)) continue;
        uint16_t nc[MAXDIV];
        if (!step(S, c, a, nc)) continue;
        uint64_t m2 = m + (uint64_t)a * p10;
        (*nodes)++;
        if (depth + 1 == len) {
            if (accepting(S, nc)) {
                if (out->n >= 64) { fprintf(stderr, "too many accepted strings\n"); exit(1); }
                out->m[out->n++] = m2;
            }
        } else
            enum_accepted(S, depth + 1, len, nc, m2, p10 * 10, out, nodes);
    }
}

static int u64cmp(const void *a, const void *b)
{
    uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return x < y ? -1 : x > y;
}

/* expected accepted m of length len for lcm L (statement of step (2)) */
static void expected(int L, int len, mlist_t *e)
{
    e->n = 0;
    uint64_t rep = 0;
    for (int i = 0; i < len; i++) rep = rep * 10 + 1;
    if (in_C(L)) e->m[e->n++] = rep;
    if (L == 24 && len == 1) e->m[e->n++] = 2;
    if (L == 15 && len == 1) e->m[e->n++] = 1;
    qsort(e->m, (size_t)e->n, sizeof(uint64_t), u64cmp);
}

static int run_theorem(int verbose)
{
    build_sets();
    int allok = 1;
    if (verbose)
        printf("Step (2): accepted cofactors m for each digit set A (k = L*m)\n"
               "  L    A          #div states start period  accepted m (explicit)          accepted/length  verdict\n");
    for (int si = 0; si < NSETS; si++) {
        const dset_t *S = &SETS[si];
        vec_t hist[MAXJ + 1];
        hist[0].n = 1;
        hist[0].e = calloc(1, sizeof(sv_t));
        hist[0].e[0].cnt = 1;
        int start = -1, period = -1, J;
        int maxstates = 1;
        for (J = 1; J <= MAXJ; J++) {
            vec_step(S, &hist[J - 1], &hist[J]);
            if (hist[J].n > maxstates) maxstates = hist[J].n;
            for (int i = 1; i < J; i++)
                if (vec_eq(S, &hist[i], &hist[J])) { start = i; period = J - i; break; }
            if (start >= 0) break;
        }
        if (start < 0) {
            printf("L=%d: no period found within %d digits\n", S->L, MAXJ);
            allok = 0;
            continue;
        }
        /* lengths 1..J explicitly (J = start + period covers one full period) */
        int ok = 1;
        char expl[256] = "", buf[64];
        uint64_t nodes = 0;
        for (int len = 1; len <= J; len++) {
            mlist_t got = {.n = 0}, exp;
            enum_accepted(S, 0, len, (uint16_t[MAXDIV]){0}, 0, 1, &got, &nodes);
            qsort(got.m, (size_t)got.n, sizeof(uint64_t), u64cmp);
            expected(S->L, len, &exp);
            if (got.n != exp.n || memcmp(got.m, exp.m, sizeof(uint64_t) * (size_t)got.n)) ok = 0;
            if ((uint64_t)got.n != vec_accepted(S, &hist[len])) ok = 0; /* DP and DFS agree */
            for (int i = 0; i < got.n; i++) {
                snprintf(buf, sizeof buf, "%s%llu", expl[0] ? "," : "", (unsigned long long)got.m[i]);
                if (strlen(expl) + strlen(buf) < 200) strcat(expl, buf);
            }
        }
        /* beyond J the counts repeat with the period; check the claimed counts
         * there, and that the all-ones path really stays accepted. */
        char per[64] = "";
        for (int len = start; len < start + period; len++) {
            uint64_t acc = vec_accepted(S, &hist[len]);
            uint64_t want = in_C(S->L) ? 1 : 0;
            if (acc != want) ok = 0;
            snprintf(buf, sizeof buf, "%s%llu", per[0] ? "," : "", (unsigned long long)acc);
            strcat(per, buf);
        }
        if (in_C(S->L)) {
            /* follow digit 1: s_0 = 0, s_{i+1} = step(s_i, 1); need every s_i
             * (i >= 1) accepting and an eventual self-loop. */
            uint16_t c[MAXDIV] = {0}, nc[MAXDIV];
            int looped = 0;
            for (int i = 0; i < 64 && ok; i++) {
                if (!step(S, c, 1, nc) || !accepting(S, nc)) { ok = 0; break; }
                if (!memcmp(c, nc, sizeof(uint16_t) * (size_t)S->ndiv)) { looped = 1; break; }
                memcpy(c, nc, sizeof c);
            }
            if (!looped) ok = 0;
        }
        if (verbose) {
            char ms[16];
            mask_str(S->mask, ms);
            printf("%5d  %-10s %3d %5d %5d %5d   %-30s %-16s %s\n", S->L, ms, S->ndiv, maxstates,
                   start, period, expl[0] ? expl : "-", per,
                   ok ? (in_C(S->L) ? "repunits" : "ok") : "MISMATCH");
        }
        if (!ok) allok = 0;
        for (int i = 0; i <= J; i++) free(hist[i].e);
    }
    if (verbose) {
        printf("(start/period: the count vector satisfies v_{j+period} = v_j for j >= start;\n"
               " accepted m are listed explicitly for all lengths up to start+period.)\n");
        printf("%s\n", allok ? "THEOREM step (2) VERIFIED: every term other than 15 and 48 is c*R_j, c in {1..9,12,24}."
                             : "THEOREM step (2) FAILED");
    }
    return allok;
}

/* ------------------------------------------------------------------------ */
/* Definition check with GMP (factorization + all divisors)                  */
/* ------------------------------------------------------------------------ */

#define SMALLP_LIM 1000000
static uint32_t *SMALLP;
static int NSMALLP;

static void init_smallp(void)
{
    if (SMALLP) return;
    char *s = calloc(SMALLP_LIM + 1, 1);
    SMALLP = malloc(sizeof(uint32_t) * 80000);
    NSMALLP = 0;
    for (int i = 2; i <= SMALLP_LIM; i++) {
        if (s[i]) continue;
        SMALLP[NSMALLP++] = (uint32_t)i;
        for (long j = (long)i * i; j <= SMALLP_LIM; j += i) s[j] = 1;
    }
    free(s);
}

typedef struct { mpz_t p; int e; } pf_t;
typedef struct { pf_t f[256]; int n; } fac_t;

static void fac_add(fac_t *F, const mpz_t p, int e)
{
    for (int i = 0; i < F->n; i++)
        if (!mpz_cmp(F->f[i].p, p)) { F->f[i].e += e; return; }
    if (F->n >= 256) { fprintf(stderr, "too many prime factors\n"); exit(1); }
    mpz_init_set(F->f[F->n].p, p);
    F->f[F->n].e = e;
    F->n++;
}

static void fac_clear(fac_t *F)
{
    for (int i = 0; i < F->n; i++) mpz_clear(F->f[i].p);
    F->n = 0;
}

/* Pollard-Brent rho; returns 1 and a nontrivial factor in d, or 0 */
static int rho(mpz_t d, const mpz_t n, unsigned long cseed)
{
    mpz_t x, y, ys, q, t;
    mpz_inits(x, y, ys, q, t, NULL);
    int found = 0;
    for (unsigned long c = cseed; c < cseed + 4 && !found; c++) {
        mpz_set_ui(y, 2);
        mpz_set_ui(q, 1);
        mpz_set_ui(d, 1);
        unsigned long r = 1, m = 128;
        while (mpz_cmp_ui(d, 1) == 0 && r < (1ul << 25)) {
            mpz_set(x, y);
            for (unsigned long i = 0; i < r; i++) { mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n); }
            unsigned long k = 0;
            while (k < r && mpz_cmp_ui(d, 1) == 0) {
                mpz_set(ys, y);
                unsigned long lim = (m < r - k) ? m : r - k;
                for (unsigned long i = 0; i < lim; i++) {
                    mpz_mul(y, y, y); mpz_add_ui(y, y, c); mpz_mod(y, y, n);
                    mpz_sub(t, x, y); mpz_abs(t, t);
                    mpz_mul(q, q, t); mpz_mod(q, q, n);
                }
                mpz_gcd(d, q, n);
                k += m;
            }
            r <<= 1;
        }
        if (mpz_cmp(d, n) == 0) { /* backtrack */
            do {
                mpz_mul(ys, ys, ys); mpz_add_ui(ys, ys, c); mpz_mod(ys, ys, n);
                mpz_sub(t, x, ys); mpz_abs(t, t);
                mpz_gcd(d, t, n);
            } while (mpz_cmp_ui(d, 1) == 0);
        }
        if (mpz_cmp_ui(d, 1) > 0 && mpz_cmp(d, n) < 0) found = 1;
    }
    mpz_clears(x, y, ys, q, t, NULL);
    return found;
}

/* factor c (no prime factors below SMALLP_LIM) into F; returns 0 on failure */
static int factor_big(fac_t *F, const mpz_t c)
{
    if (mpz_cmp_ui(c, 1) == 0) return 1;
    if (mpz_probab_prime_p(c, 30)) { fac_add(F, c, 1); return 1; }
    mpz_t d, e;
    mpz_inits(d, e, NULL);
    int ok = rho(d, c, 1);
    if (ok) {
        mpz_divexact(e, c, d);
        ok = factor_big(F, d) && factor_big(F, e);
    }
    mpz_clears(d, e, NULL);
    return ok;
}

/* F = prime powers below SMALLP_LIM, c = remaining cofactor (1, a prime, or
 * a composite without prime factors below SMALLP_LIM) */
static void trial_divide(fac_t *F, const mpz_t n, mpz_t c)
{
    init_smallp();
    mpz_set(c, n);
    F->n = 0;
    for (int i = 0; i < NSMALLP && mpz_cmp_ui(c, 1) > 0; i++) {
        uint32_t p = SMALLP[i];
        if (mpz_divisible_ui_p(c, p)) {
            int e = 0;
            while (mpz_divisible_ui_p(c, p)) { mpz_divexact_ui(c, c, p); e++; }
            mpz_t pp;
            mpz_init_set_ui(pp, p);
            fac_add(F, pp, e);
            mpz_clear(pp);
        }
        if (mpz_cmp_ui(c, 1) > 0 && mpz_cmp_ui(c, (unsigned long)p * p) < 0) { /* c is prime */
            fac_add(F, c, 1);
            mpz_set_ui(c, 1);
        }
    }
}

/* digits of x all in mask? (mask has bit 0 clear, so a 0 digit fails) */
static int digits_in(const mpz_t x, unsigned mask, char *buf)
{
    mpz_get_str(buf, 10, x);
    for (char *p = buf; *p; p++)
        if (!(mask >> (*p - '0') & 1)) return 0;
    return 1;
}

static int div_ok_rec(const fac_t *F, int i, mpz_t cur, unsigned mask, char *buf)
{
    if (i == F->n) return digits_in(cur, mask, buf);
    mpz_t x;
    mpz_init_set(x, cur);
    int ok = 1;
    for (int e = 0; e <= F->f[i].e && ok; e++) {
        ok = div_ok_rec(F, i + 1, x, mask, buf);
        mpz_mul(x, x, F->f[i].p);
    }
    mpz_clear(x);
    return ok;
}

/* 1 = term, 0 = not a term, -1 = could not decide (cofactor not factored).
 * Straight from the definition: every digit of every divisor of n must be
 * nonzero and divide n. */
static int is_term_mpz(const mpz_t n)
{
    unsigned mask = 0;
    for (int d = 1; d <= 9; d++)
        if (mpz_divisible_ui_p(n, (unsigned long)d)) mask |= 1u << d;
    char *buf = malloc(mpz_sizeinbase(n, 10) + 2);
    int res;
    if (!digits_in(n, mask, buf)) { free(buf); return 0; }
    fac_t F;
    mpz_t c, one;
    mpz_inits(c, one, NULL);
    mpz_set_ui(one, 1);
    trial_divide(&F, n, c);
    if (mpz_cmp_ui(c, 1) == 0) {
        res = div_ok_rec(&F, 0, one, mask, buf);
    } else if (mpz_probab_prime_p(c, 30)) {
        fac_add(&F, c, 1);
        res = div_ok_rec(&F, 0, one, mask, buf);
    } else {
        /* composite cofactor c without small factors: the divisors d and d*c
         * (d built from the small primes) are known without factoring c */
        res = div_ok_rec(&F, 0, one, mask, buf) && div_ok_rec(&F, 0, c, mask, buf);
        if (res) {
            if (factor_big(&F, c)) res = div_ok_rec(&F, 0, one, mask, buf);
            else res = -1;
        }
    }
    mpz_clears(c, one, NULL);
    fac_clear(&F);
    free(buf);
    return res;
}

/* ------------------------------------------------------------------------ */
/* Terms predicted by the theorem                                            */
/* ------------------------------------------------------------------------ */

/* j with R_j prime (A004023).  The first eight are proven primes (R49081 in
 * 2022, R86453 in 2023, R109297 in 2025); the rest are probable primes.  Only
 * j <= 1031 matter for terms below 10^1033. */
static const int PRIME_REPUNIT_J[] = {2, 19, 23, 317, 1031, 49081, 86453, 109297, 270343, 5794777, 8177207};
static const int C_MULT[11] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 24};

typedef struct { mpz_t *v; int n, cap; } mlistz_t;

static void mlz_push(mlistz_t *L, const mpz_t x)
{
    if (L->n == L->cap) { L->cap = L->cap ? 2 * L->cap : 64; L->v = realloc(L->v, sizeof(mpz_t) * (size_t)L->cap); }
    mpz_init_set(L->v[L->n++], x);
}
static int mpz_qcmp(const void *a, const void *b) { return mpz_cmp(*(const mpz_t *)a, *(const mpz_t *)b); }
static void mlz_sort_uniq(mlistz_t *L)
{
    qsort(L->v, (size_t)L->n, sizeof(mpz_t), mpz_qcmp);
    int w = 0;
    for (int i = 0; i < L->n; i++) {
        if (w && !mpz_cmp(L->v[w - 1], L->v[i])) { mpz_clear(L->v[i]); continue; }
        if (w != i) { mpz_init_set(L->v[w], L->v[i]); mpz_clear(L->v[i]); }
        w++;
    }
    L->n = w;
}
static void mlz_free(mlistz_t *L)
{
    for (int i = 0; i < L->n; i++) mpz_clear(L->v[i]);
    free(L->v);
    L->v = NULL;
    L->n = L->cap = 0;
}

/* all terms with at most maxdig digits, from the theorem */
static void predicted(mlistz_t *out, int maxdig)
{
    mpz_t R, k;
    mpz_inits(R, k, NULL);
    mpz_set_ui(k, 15); if ((int)mpz_sizeinbase(k, 10) <= maxdig) mlz_push(out, k);
    mpz_set_ui(k, 48); if ((int)mpz_sizeinbase(k, 10) <= maxdig) mlz_push(out, k);
    for (int t = -1; t < (int)(sizeof PRIME_REPUNIT_J / sizeof(int)); t++) {
        int j = t < 0 ? 1 : PRIME_REPUNIT_J[t];
        if (j > maxdig) break;
        mpz_ui_pow_ui(R, 10, (unsigned long)j);
        mpz_sub_ui(R, R, 1);
        mpz_divexact_ui(R, R, 9);
        for (int i = 0; i < 11; i++) {
            mpz_mul_ui(k, R, (unsigned long)C_MULT[i]);
            /* mpz_sizeinbase may overstate by one; use the exact length */
            char *s = mpz_get_str(NULL, 10, k);
            if ((int)strlen(s) <= maxdig) mlz_push(out, k);
            free(s);
        }
    }
    mlz_sort_uniq(out);
    mpz_clears(R, k, NULL);
}

/* the 24 terms in the OEIS entry (data as of #27, Sep 29 2024) */
static const unsigned OEIS24[24] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 15, 22, 24, 33, 44, 48, 55, 66, 77, 88, 99, 132, 264};

/* ------------------------------------------------------------------------ */
/* dfs: explicit search over m with <= D digits for every digit set          */
/* ------------------------------------------------------------------------ */

typedef struct {
    uint64_t nodes, cands, undecided;
    mlistz_t terms;
} dfsres_t;

static void dfs_rec(const dset_t *S, int depth, int maxd, const uint16_t *c, mpz_t m, mpz_t p10, dfsres_t *R)
{
    for (int a = 1; a <= 9; a++) {
        if (!(S->mask >> a & 1)) continue;
        uint16_t nc[MAXDIV];
        if (!step(S, c, a, nc)) continue;
        R->nodes++;
        mpz_addmul_ui(m, p10, (unsigned long)a);
        if (accepting(S, nc)) {
            mpz_t k;
            mpz_init(k);
            mpz_mul_ui(k, m, (unsigned long)S->L);
            R->cands++;
            int t = is_term_mpz(k);
            if (t < 0) { R->undecided++; gmp_fprintf(stderr, "undecided: %Zd\n", k); }
            if (t > 0) mlz_push(&R->terms, k);
            mpz_clear(k);
        }
        if (depth + 1 < maxd) {
            mpz_mul_ui(p10, p10, 10);
            dfs_rec(S, depth + 1, maxd, nc, m, p10, R);
            mpz_divexact_ui(p10, p10, 10);
        }
        mpz_submul_ui(m, p10, (unsigned long)a);
    }
}

/* every term < 10^D (all k = L*m with m < 10^D; k < 10^D implies m < 10^D) */
static void run_dfs(int D, dfsres_t *R, int verbose)
{
    build_sets();
    memset(R, 0, sizeof *R);
    for (int si = 0; si < NSETS; si++) {
        const dset_t *S = &SETS[si];
        uint64_t n0 = R->nodes, c0 = R->cands;
        mpz_t m, p10;
        mpz_init_set_ui(m, 0);
        mpz_init_set_ui(p10, 1);
        dfs_rec(S, 0, D, (uint16_t[MAXDIV]){0}, m, p10, R);
        mpz_clears(m, p10, NULL);
        if (verbose >= 2) {
            char ms[16];
            mask_str(S->mask, ms);
            fprintf(stderr, "L=%-4d A=%-9s nodes=%-8llu candidates=%llu\n", S->L, ms,
                    (unsigned long long)(R->nodes - n0), (unsigned long long)(R->cands - c0));
        }
    }
    mlz_sort_uniq(&R->terms);
    /* keep only terms < 10^D (larger ones found are fine but not exhaustive) */
    mpz_t lim;
    mpz_init(lim);
    mpz_ui_pow_ui(lim, 10, (unsigned long)D);
    int w = 0;
    for (int i = 0; i < R->terms.n; i++) {
        if (mpz_cmp(R->terms.v[i], lim) < 0) { if (w != i) mpz_swap(R->terms.v[w], R->terms.v[i]); w++; }
    }
    for (int i = w; i < R->terms.n; i++) mpz_clear(R->terms.v[i]);
    R->terms.n = w;
    mpz_clear(lim);
}

/* ------------------------------------------------------------------------ */
/* brute force over 1..N (uint64, threads)                                   */
/* ------------------------------------------------------------------------ */

static uint32_t *BP;   /* primes up to sqrt(N) */
static int NBP;
static uint64_t BN;
static volatile uint64_t BNEXT; /* next block start (atomic) */
#define BBLOCK 1000000ull

typedef struct { uint64_t *v; int n, cap; } u64list_t;
static u64list_t BRES;
static pthread_mutex_t BLOCK_MU = PTHREAD_MUTEX_INITIALIZER;

static int b_digits_ok(uint64_t x, unsigned mask)
{
    do { if (!(mask >> (x % 10) & 1)) return 0; x /= 10; } while (x);
    return 1;
}

static int b_div_rec(const uint64_t *p, const int *e, int nf, int i, uint64_t cur, unsigned mask)
{
    if (i == nf) return b_digits_ok(cur, mask);
    for (int k = 0; k <= e[i]; k++) {
        if (!b_div_rec(p, e, nf, i + 1, cur, mask)) return 0;
        cur *= p[i];
    }
    return 1;
}

static int is_term_u64(uint64_t n)
{
    /* cheap filter: every digit of n nonzero and dividing n */
    unsigned mask = 0;
    for (int d = 1; d <= 9; d++)
        if (n % (uint64_t)d == 0) mask |= 1u << d;
    if (!b_digits_ok(n, mask)) return 0;
    uint64_t p[64];
    int e[64], nf = 0;
    uint64_t c = n;
    for (int i = 0; i < NBP && (uint64_t)BP[i] * BP[i] <= c; i++) {
        if (c % BP[i] == 0) {
            p[nf] = BP[i]; e[nf] = 0;
            while (c % BP[i] == 0) { c /= BP[i]; e[nf]++; }
            nf++;
        }
    }
    if (c > 1) { p[nf] = c; e[nf] = 1; nf++; }
    return b_div_rec(p, e, nf, 0, 1, mask);
}

static void *brute_worker(void *arg)
{
    (void)arg;
    for (;;) {
        uint64_t lo = __atomic_fetch_add(&BNEXT, BBLOCK, __ATOMIC_RELAXED);
        if (lo > BN) break;
        uint64_t hi = lo + BBLOCK - 1;
        if (hi > BN) hi = BN;
        for (uint64_t n = lo ? lo : 1; n <= hi; n++)
            if (is_term_u64(n)) {
                pthread_mutex_lock(&BLOCK_MU);
                if (BRES.n == BRES.cap) { BRES.cap = BRES.cap ? 2 * BRES.cap : 64; BRES.v = realloc(BRES.v, 8 * (size_t)BRES.cap); }
                BRES.v[BRES.n++] = n;
                pthread_mutex_unlock(&BLOCK_MU);
            }
    }
    return NULL;
}

static void run_brute(uint64_t N, int threads)
{
    uint64_t r = 1;
    while ((r + 1) * (r + 1) <= N) r++;
    char *s = calloc(r + 2, 1);
    BP = malloc(sizeof(uint32_t) * (r / 2 + 16));
    NBP = 0;
    for (uint64_t i = 2; i <= r; i++) {
        if (s[i]) continue;
        BP[NBP++] = (uint32_t)i;
        for (uint64_t j = i * i; j <= r; j += i) s[j] = 1;
    }
    free(s);
    BN = N;
    BNEXT = 0;
    BRES.n = 0;
    pthread_t th[256];
    if (threads < 1) threads = 1;
    if (threads > 256) threads = 256;
    for (int t = 0; t < threads; t++) pthread_create(&th[t], NULL, brute_worker, NULL);
    for (int t = 0; t < threads; t++) pthread_join(th[t], NULL);
    qsort(BRES.v, (size_t)BRES.n, sizeof(uint64_t), u64cmp);
    free(BP);
}

/* ------------------------------------------------------------------------ */
/* main                                                                      */
/* ------------------------------------------------------------------------ */

static int ncpu(void)
{
#ifdef _SC_NPROCESSORS_ONLN
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 4;
#else
    return 4;
#endif
}

static int compare_lists(const char *what, mlistz_t *got, mlistz_t *want)
{
    int ok = got->n == want->n;
    for (int i = 0; ok && i < got->n; i++)
        if (mpz_cmp(got->v[i], want->v[i])) ok = 0;
    printf("  %-44s %s (%d terms)\n", what, ok ? "OK" : "MISMATCH", got->n);
    if (!ok) {
        for (int i = 0; i < got->n; i++) gmp_printf("    got  %Zd\n", got->v[i]);
        for (int i = 0; i < want->n; i++) gmp_printf("    want %Zd\n", want->v[i]);
    }
    return ok;
}

static void usage(void)
{
    fprintf(stderr,
            "usage: a209933 theorem\n"
            "       a209933 dfs D            (all terms < 10^D, D <= 200)\n"
            "       a209933 brute N [threads]\n"
            "       a209933 bfile [maxdigits] (default 1000)\n"
            "       a209933 selftest\n");
    exit(2);
}

int main(int argc, char **argv)
{
    if (argc < 2) usage();
    const char *mode = argv[1];

    if (!strcmp(mode, "theorem")) return run_theorem(1) ? 0 : 1;

    if (!strcmp(mode, "dfs")) {
        int D = argc > 2 ? atoi(argv[2]) : 40;
        if (D < 1 || D > 200) usage();
        dfsres_t R;
        run_dfs(D, &R, 2);
        printf("# all terms < 10^%d (dfs over m < 10^%d for all 30 digit sets)\n", D, D);
        printf("# nodes %llu, candidates fully checked %llu, undecided %llu\n",
               (unsigned long long)R.nodes, (unsigned long long)R.cands, (unsigned long long)R.undecided);
        for (int i = 0; i < R.terms.n; i++) gmp_printf("%d %Zd\n", i + 1, R.terms.v[i]);
        mlistz_t P = {0};
        predicted(&P, D);
        /* predicted() keeps terms with <= D digits, i.e. < 10^D */
        int ok = compare_lists("dfs vs theorem:", &R.terms, &P) && R.undecided == 0;
        mlz_free(&P);
        mlz_free(&R.terms);
        return ok ? 0 : 1;
    }

    if (!strcmp(mode, "brute")) {
        if (argc < 3) usage();
        uint64_t N = strtoull(argv[2], NULL, 10);
        int threads = argc > 3 ? atoi(argv[3]) : ncpu();
        run_brute(N, threads);
        printf("# brute force 1..%llu: %d terms\n", (unsigned long long)N, BRES.n);
        for (int i = 0; i < BRES.n; i++) printf("%d %llu\n", i + 1, (unsigned long long)BRES.v[i]);
        return 0;
    }

    if (!strcmp(mode, "bfile")) {
        int maxdig = argc > 2 ? atoi(argv[2]) : 1000;
        mlistz_t P = {0};
        predicted(&P, maxdig);
        int bad = 0;
        for (int i = 0; i < P.n; i++) {
            int t = is_term_mpz(P.v[i]);
            if (t != 1) { bad++; gmp_fprintf(stderr, "term %d fails the definition check (%d)\n", i + 1, t); }
            gmp_printf("%d %Zd\n", i + 1, P.v[i]);
        }
        mlz_free(&P);
        return bad ? 1 : 0;
    }

    if (!strcmp(mode, "selftest")) {
        int ok = 1;
        printf("selftest\n");
        int th = run_theorem(0);
        printf("  %-44s %s\n", "theorem step (2), all 30 digit sets:", th ? "OK" : "FAILED");
        ok &= th;

        run_brute(10000000ull, ncpu());
        mlistz_t B = {0}, O = {0}, P = {0};
        mpz_t x;
        mpz_init(x);
        for (int i = 0; i < BRES.n; i++) { mpz_set_ui(x, BRES.v[i]); mlz_push(&B, x); }
        for (int i = 0; i < 24; i++) { mpz_set_ui(x, OEIS24[i]); mlz_push(&O, x); }
        ok &= compare_lists("brute force to 10^7 vs OEIS data:", &B, &O);
        predicted(&P, 7);
        ok &= compare_lists("theorem (< 10^7) vs OEIS data:", &P, &O);
        mlz_free(&P);

        dfsres_t R;
        run_dfs(30, &R, 0);
        predicted(&P, 30);
        ok &= compare_lists("dfs (< 10^30) vs theorem:", &R.terms, &P);
        ok &= R.undecided == 0;
        mlz_free(&P);
        mlz_free(&R.terms);

        predicted(&P, 1000);
        int bad = 0;
        for (int i = 0; i < P.n; i++) if (is_term_mpz(P.v[i]) != 1) bad++;
        printf("  %-44s %s (%d terms)\n", "b-file terms (<= 1000 digits) pass definition:", bad ? "FAILED" : "OK", P.n);
        ok &= !bad && P.n == 57;
        mlz_free(&P);
        mlz_free(&B);
        mlz_free(&O);
        mpz_clear(x);
        printf("selftest %s\n", ok ? "PASSED" : "FAILED");
        return ok ? 0 : 1;
    }
    usage();
    return 2;
}
