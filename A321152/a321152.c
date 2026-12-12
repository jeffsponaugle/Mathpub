/*
 * a321152.c -- OEIS A321152, and a machine check of a proof that the sequence is finite and full.
 *
 * A321152: numbers n such that n - p is practical for every practical p with n/2 <= p < n
 * (and at least one such p exists).
 *   OEIS data (keyword "more"):  2,3,4,5,6,8,10,12,14,16,18,20,24,36,48,60,72,84,96,120
 *
 * Practical numbers (A005153): m is practical if every k <= sigma(m) is a sum of distinct divisors
 * of m.  Stewart-Sierpinski criterion: m = q1^a1 * ... * qr^ar with q1 < ... < qr (m > 1) is
 * practical iff q1 = 2 and q_{i+1} <= 1 + sigma(q1^a1 * ... * qi^ai) for i = 1..r-1.
 * So 1 is practical and every other practical number is even.
 *
 * ---------------------------------------------------------------------------------------------
 * The proof (README.md has the full write-up).  Two facts, both direct from Stewart-Sierpinski:
 *
 *   (P) If b >= 1, Q is an odd prime <= 2^(b+1) and M = 2^b * Q^c (c >= 0), then M*k is
 *       practical for every 1 <= k <= sigma(M) + 1.  In particular 2^b * k is practical for
 *       every k <= 2^(b+1).
 *   (N) If d = 2^b * w with b >= 1, w odd, w > 1 and no prime factor of w is <= 2^(b+1), then
 *       d is not practical.  An odd d > 1 is never practical.
 *
 * A "witness" for n is a practical p with n/2 <= p < n and n - p not practical; n is a term iff
 * no witness exists.  Witnesses are built explicitly:
 *
 *   odd n >= 7:   p = 2^K, the largest power of 2 below n (n - p is odd and > 1), unless
 *                 n = 2^K + 1, then p = 3*2^(K-2) (n - p = 2^(K-2) + 1 is odd and > 1).
 *
 *   even n = 2^v * u (u odd): let Q0 be the least odd prime not dividing n and b0 the least
 *   b >= 1 with 2^(b+1) >= Q0.
 *
 *     v > b0  ("method 2"):  M = 2^b0 * Q0^c with c minimal such that M^2 >= n; try
 *             p = M*k for odd k in [n/(2M), (n - 3*2^b0)/M].  Then p is practical by (P)
 *             (k <= n/M <= M), and n - p = 2^b0 * w with w = n/2^b0 - Q0^c*k odd and >= 3.
 *             Accept k when no odd prime <= 2^(b0+1) divides w; then n - p fails by (N).
 *             Primes q | n force q !| k; Q0 never divides w; every other prime <= 2^(b0+1)
 *             rules out one residue class of k.
 *
 *     v <= b0 ("method 1"):  B = max(v+1, least B with 2^(2B+1) >= n); try p = 2^B * k for
 *             k in [n/2^(B+1), (n - 3*2^v)/2^B], k <= 2^(B+1).  Then p is practical by (P) and
 *             n - p = 2^v * w with w = u - 2^(B-v)*k odd and >= 3.  Accept k when no odd prime
 *             <= 2^(v+1) divides w.  Each such prime rules out one residue class of k.
 *
 *   Either way the admissible k avoid at most one residue class modulo each prime <= z
 *   (z = 2^(b0+1) resp. 2^(v+1)), so every J(z) consecutive k contain an admissible one, where
 *   J(z) is Jacobsthal's function of the primorial z# (A048670: J(4)=4, J(8)=10, J(16)=22,
 *   J(32)=58, J(64)=132, J(128)=354; Hagedorn, Math. Comp. 78 (2009)).  Counting the k-range
 *   gives: method 2 succeeds once sqrt(n) >= 2*Q0*(J+4); method 1 once sqrt(n/8) >= J+2.5.
 *   Since n is divisible by every odd prime below Q0, these hold automatically except for small
 *   Q0, and the largest n they leave open is 4443664 (Q0 = 17, v >= 5).  For Q0 > 2^7 the bound
 *   follows from Kanold's j(m) <= 2^omega(m) and Rosser-Schoenfeld; see README.md.
 *
 * So: 120 is the last term iff no term lies in (120, 4443664), which this program checks
 * directly from the definition.  It also runs the witness construction for every n <= N and
 * verifies each witness against the sieve, so the arithmetic in the argument is exercised too.
 * ---------------------------------------------------------------------------------------------
 *
 * Usage:   a321152 [N]      (default N = 10^8; N >= 4443664 completes the proof)
 *          a321152 -T       selftest (sieve vs A322257 counts, direct tests, Jacobsthal values,
 *                           terms vs OEIS, witness construction) with N = 10^8
 *
 * Memory: N/16 bytes for the bitmap.  Single-threaded; 10^8 takes a few seconds.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef uint64_t u64;
typedef int64_t i64;
typedef unsigned __int128 u128;

#define PROOF_BOUND 4443664ULL /* largest n the analytic argument leaves to the computer */

static const u64 oeis_terms[] = {2, 3, 4, 5, 6, 8, 10, 12, 14, 16, 18, 20, 24, 36, 48, 60, 72, 84, 96, 120};
#define N_OEIS ((int)(sizeof oeis_terms / sizeof oeis_terms[0]))

/* A322257: number of practical numbers <= 10^k, k = 0..10 */
static const u64 a322257[] = {1, 5, 30, 198, 1456, 11751, 97385, 829157, 7266286, 64782731, 582798892};

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ------------------------------------------------------------------------------------------ */
/* primes                                                                                      */

static u64 *primes;
static size_t nprimes;

static void make_primes(u64 lim)
{
    char *comp = calloc(lim + 1, 1);
    primes = malloc(sizeof(u64) * (lim / 2 + 16));
    nprimes = 0;
    for (u64 i = 2; i <= lim; i++) {
        if (comp[i]) continue;
        primes[nprimes++] = i;
        for (u64 j = i * i; j <= lim; j += i) comp[j] = 1;
    }
    free(comp);
}

/* ------------------------------------------------------------------------------------------ */
/* practical-number bitmap: bit i set  <=>  2*i is practical   (0 <= 2i <= N)                  */

static u64 N;
static u64 *bits;

static inline int bitp(u64 i) { return (int)((bits[i >> 6] >> (i & 63)) & 1); }
static inline int isP(u64 x) { return (x & 1) ? x == 1 : bitp(x >> 1); }

/* largest index j <= i whose bit is set, or -1 */
static inline i64 prevset(i64 i)
{
    if (i < 0) return -1;
    i64 w = i >> 6;
    u64 word = bits[w] & ((((u64)2) << (i & 63)) - 1); /* bits 0..(i&63); i&63 == 63 gives all */
    while (!word) {
        if (--w < 0) return -1;
        word = bits[w];
    }
    return (w << 6) + 63 - __builtin_clzll(word);
}

/*
 * Segmented Stewart-Sierpinski sieve over even m.  For each m we keep the unfactored part rem
 * and sig = sigma(part of m already factored).  Odd primes q are applied in increasing order;
 * when q | m and m is still alive, the criterion needs q <= sig + 1.  After all primes up to
 * sqrt(max m), rem is 1 or the largest prime factor of m, which gets the same test.
 */
static void sieve_practical(void)
{
    const u64 imax = N / 2; /* indices 0..imax */
    const u64 S = (u64)1 << 18;
    bits = calloc(imax / 64 + 2, sizeof(u64));
    u64 *rem = malloc(sizeof(u64) * S), *sig = malloc(sizeof(u64) * S);
    unsigned char *alive = malloc(S);
    if (!bits || !rem || !sig || !alive) { fprintf(stderr, "out of memory\n"); exit(1); }

    for (u64 ilo = 1; ilo <= imax; ilo += S) {
        u64 ihi = ilo + S;
        if (ihi > imax + 1) ihi = imax + 1;
        const u64 cnt = ihi - ilo, mlo = 2 * ilo, mmax = 2 * (ihi - 1);
        for (u64 t = 0; t < cnt; t++) {
            u64 m = 2 * (ilo + t);
            int v = __builtin_ctzll(m);
            rem[t] = m >> v;
            sig[t] = ((u64)1 << (v + 1)) - 1;
            alive[t] = 1;
        }
        for (size_t s = 1; s < nprimes; s++) {
            const u64 q = primes[s];
            if (q * q > mmax) break;
            const u64 step = 2 * q;
            for (u64 m = (mlo + step - 1) / step * step; m <= mmax; m += step) {
                const u64 t = m / 2 - ilo;
                if (!alive[t]) continue;
                if (q > sig[t] + 1) { alive[t] = 0; continue; }
                u64 x = rem[t], s1 = 1, pw = 1;
                do { x /= q; pw *= q; s1 += pw; } while (x % q == 0);
                rem[t] = x;
                sig[t] *= s1;
            }
        }
        for (u64 t = 0; t < cnt; t++) {
            if (alive[t] && rem[t] > 1 && rem[t] > sig[t] + 1) alive[t] = 0;
            if (alive[t]) bits[(ilo + t) >> 6] |= (u64)1 << ((ilo + t) & 63);
        }
    }
    free(rem);
    free(sig);
    free(alive);
}

static u64 count_practical_upto(u64 x) /* x <= N */
{
    if (x == 0) return 0;
    u64 c = 1, imax = x / 2; /* the 1, then even ones 2..2*imax */
    for (u64 w = 0; w <= imax / 64; w++) {
        u64 word = bits[w];
        if (w == imax / 64) word &= ((((u64)2) << (imax & 63)) - 1);
        c += (u64)__builtin_popcountll(word);
    }
    return c; /* bit 0 (m = 0) is never set */
}

/* ------------------------------------------------------------------------------------------ */
/* independent practicality tests for the selftest                                             */

static u64 sigma_pp(u64 q, int e) /* sigma(q^e) */
{
    u64 s = 1, pw = 1;
    for (int i = 0; i < e; i++) { pw *= q; s += pw; }
    return s;
}

static int practical_trial(u64 m) /* Stewart-Sierpinski by trial division */
{
    if (m == 1) return 1;
    if (m & 1) return 0;
    u64 sig = 1;
    for (u64 q = 2; q * q <= m; q++) {
        if (m % q) continue;
        if (q > sig + 1) return 0;
        int e = 0;
        while (m % q == 0) { m /= q; e++; }
        sig *= sigma_pp(q, e);
    }
    if (m > 1 && m > sig + 1) return 0;
    return 1;
}

static int practical_definition(u64 m) /* every k <= sigma(m) is a sum of distinct divisors */
{
    u64 sig = 0;
    for (u64 d = 1; d <= m; d++) if (m % d == 0) sig += d;
    unsigned char *r = calloc(sig + 1, 1);
    r[0] = 1;
    u64 top = 0;
    for (u64 d = 1; d <= m; d++) {
        if (m % d) continue;
        for (u64 s = top + 1; s-- > 0;)
            if (r[s]) r[s + d] = 1;
        top += d;
    }
    int ok = 1;
    for (u64 s = 0; s <= sig; s++) if (!r[s]) { ok = 0; break; }
    free(r);
    return ok;
}

/* Jacobsthal function of m by brute force over one period: max gap between integers coprime to m */
static u64 jacobsthal_brute(u64 m)
{
    u64 last = 1, best = 0; /* 1 is coprime to m */
    for (u64 x = 2; x <= m + 1; x++) {
        int cop = 1;
        u64 y = m;
        for (size_t s = 0; s < nprimes && primes[s] <= y; s++) {
            u64 q = primes[s];
            if (y % q == 0) {
                if (x % q == 0) { cop = 0; break; }
                while (y % q == 0) y /= q;
            }
        }
        if (cop) {
            if (x - last > best) best = x - last;
            last = x;
        }
    }
    return best;
}

/* ------------------------------------------------------------------------------------------ */
/* terms straight from the definition                                                         */

static u64 hard_n, hard_tries; /* non-term needing the most p's (scanning p downward from n-1) */

static int find_terms(u64 *out, int maxout)
{
    int cnt = 0;
    hard_n = hard_tries = 0;
    for (u64 n = 1; n <= N; n++) {
        const u64 lo = (n + 1) / 2; /* ceil(n/2) */
        int any = 0, ok = 1;
        u64 tries = 0;
        if (n == 2) { any = 1; tries = 1; } /* p = 1, the only odd practical number; 2-1 = 1 is practical */
        for (i64 j = prevset((i64)((n - 1) / 2)); j >= 1 && 2 * (u64)j >= lo; j = prevset(j - 1)) {
            any = 1;
            tries++;
            if (!isP(n - 2 * (u64)j)) { ok = 0; break; }
        }
        if (any && ok) {
            if (cnt < maxout) out[cnt] = n;
            cnt++;
        } else if (tries > hard_tries) {
            hard_tries = tries;
            hard_n = n;
        }
    }
    return cnt;
}

/* ------------------------------------------------------------------------------------------ */
/* the explicit witness construction of the proof                                             */

typedef struct {
    u64 p;     /* witness, 0 if none found */
    int method;/* 0 odd n, 1 = 2^B*k, 2 = 2^b0*Q0^c*k */
    u64 steps; /* k values examined */
    u64 z;     /* primes <= z must not divide w */
    u64 Q0;
} witness;

static int coprime_odd(u64 w, u64 z) /* no odd prime <= z divides w */
{
    for (size_t s = 1; s < nprimes && primes[s] <= z; s++)
        if (w % primes[s] == 0) return 0;
    return 1;
}

static int construct(u64 n, witness *W)
{
    memset(W, 0, sizeof *W);
    if (n & 1) {
        if (n < 7) return 0;
        const int K = 63 - __builtin_clzll(n);
        const u64 P = (u64)1 << K;
        W->p = (n - P > 1) ? P : 3 * (P >> 2);
        return 1;
    }
    const int v = __builtin_ctzll(n);
    const u64 u = n >> v;
    u64 Q0 = 0;
    for (size_t s = 1; s < nprimes; s++)
        if (n % primes[s]) { Q0 = primes[s]; break; }
    W->Q0 = Q0;
    int b0 = 1;
    while (((u64)1 << (b0 + 1)) < Q0) b0++;

    if (v > b0) { /* method 2 */
        const u64 z = (u64)1 << (b0 + 1), off = 3 * ((u64)1 << b0);
        u64 M = (u64)1 << b0, Qc = 1;
        while ((u128)M * M < n) { M *= Q0; Qc *= Q0; }
        W->method = 2;
        W->z = z;
        if (n < off) return 0;
        const u64 kmin = (n + 2 * M - 1) / (2 * M), kmax = (n - off) / M, half = n >> b0;
        for (u64 k = kmin; k <= kmax; k++) {
            W->steps++;
            if (!(k & 1)) continue;
            if (coprime_odd(half - Qc * k, z)) { W->p = M * k; return 1; }
        }
        return 0;
    }
    /* method 1 */
    const u64 z = (u64)1 << (v + 1), off = 3 * ((u64)1 << v);
    int B = 0;
    while (((u128)1 << (2 * B + 1)) < n) B++;
    if (B < v + 1) B = v + 1;
    const u64 P2 = (u64)1 << B;
    W->method = 1;
    W->z = z;
    if (n < off) return 0;
    u64 kmin = (n + 2 * P2 - 1) / (2 * P2), kmax = (n - off) / P2;
    if (kmax > 2 * P2) kmax = 2 * P2; /* (P): 2^B*k practical for k <= 2^(B+1) */
    for (u64 k = kmin; k <= kmax; k++) {
        W->steps++;
        if (coprime_odd(u - (k << (B - v)), z)) { W->p = P2 * k; return 1; }
    }
    return 0;
}

static u64 Jtab(u64 z) /* Jacobsthal function of the primorial z#, z a power of 2 (A048670) */
{
    switch (z) {
    case 4: return 4;     /* h(2)  */
    case 8: return 10;    /* h(4)  */
    case 16: return 22;   /* h(6)  */
    case 32: return 58;   /* h(11) */
    case 64: return 132;  /* h(18) */
    case 128: return 354; /* h(31) */
    case 256: return 858; /* h(54) */
    default: return 0;
    }
}

/* largest n the analytic argument cannot handle (Q0 <= 251; Q0 > 251 is done in README.md) */
static u64 needed_bound(int verbose)
{
    u64 need = 0;
    long double prodbelow = 1; /* product of odd primes < Q0 */
    for (size_t s = 1; s < nprimes && primes[s] <= 251; s++) {
        const u64 Q0 = primes[s];
        int b0 = 1;
        while (((u64)1 << (b0 + 1)) < Q0) b0++;
        for (int v = 1; v <= b0; v++) { /* method 1 */
            const long double J = (long double)Jtab((u64)1 << (v + 1));
            const long double T = 8.0L * (J + 2.5L) * (J + 2.5L);
            const long double nmin = (long double)((u64)1 << v) * prodbelow;
            if (nmin < T && T > (long double)need) need = (u64)ceill(T);
        }
        { /* method 2, v >= b0+1 */
            const long double J = (long double)Jtab((u64)1 << (b0 + 1));
            const long double r = 2.0L * (long double)Q0 * (J + 4.0L), T = r * r;
            const long double nmin = (long double)((u64)1 << (b0 + 1)) * prodbelow;
            if (verbose)
                printf("  Q0=%3llu b0=%d  method 2 needs n >= %.0Lf; such n are >= %.3Le%s\n",
                       (unsigned long long)Q0, b0, T, nmin, nmin < T ? "  <- computer" : "");
            if (nmin < T && T > (long double)need) need = (u64)ceill(T);
        }
        prodbelow *= (long double)Q0;
    }
    return need;
}

/* ------------------------------------------------------------------------------------------ */

static int run(u64 bound, int selftest)
{
    int fails = 0;
    N = bound;
    u64 plim = (u64)sqrtl((long double)N) + 2;
    if (plim < 2000) plim = 2000;
    make_primes(plim);

    double t0 = now();
    sieve_practical();
    fprintf(stderr, "sieved practical numbers <= %llu in %.2f s\n", (unsigned long long)N, now() - t0);

    printf("practical numbers <= 10^k (A322257):");
    for (int k = 0; k <= 10; k++) {
        u64 x = 1;
        for (int i = 0; i < k; i++) x *= 10;
        if (x > N) break;
        u64 c = count_practical_upto(x);
        printf(" %llu", (unsigned long long)c);
        if (c != a322257[k]) { printf(" [MISMATCH, expected %llu]", (unsigned long long)a322257[k]); fails++; }
    }
    printf("\n");

    if (selftest) {
        u64 lim = N < 300000 ? N : 300000, bad = 0;
        for (u64 m = 1; m <= lim; m++) if (isP(m) != practical_trial(m)) bad++;
        printf("sieve vs trial-division Stewart-Sierpinski, m <= %llu: %llu mismatches\n", (unsigned long long)lim,
               (unsigned long long)bad);
        fails += bad != 0;
        lim = N < 3000 ? N : 3000;
        bad = 0;
        for (u64 m = 1; m <= lim; m++) if (isP(m) != practical_definition(m)) bad++;
        printf("sieve vs definition (subset sums of divisors), m <= %llu: %llu mismatches\n",
               (unsigned long long)lim, (unsigned long long)bad);
        fails += bad != 0;
        static const u64 pm[] = {6, 210, 30030, 510510, 9699690};
        static const u64 jv[] = {4, 10, 22, 26, 34};
        printf("Jacobsthal j(p#) brute force:");
        for (int i = 0; i < 5; i++) {
            u64 j = jacobsthal_brute(pm[i]);
            printf(" j(%llu)=%llu", (unsigned long long)pm[i], (unsigned long long)j);
            if (j != jv[i]) { printf(" [expected %llu]", (unsigned long long)jv[i]); fails++; }
        }
        printf("\n");
    }

    t0 = now();
    u64 terms[64];
    int nt = find_terms(terms, 64);
    fprintf(stderr, "definition check of n <= %llu in %.2f s\n", (unsigned long long)N, now() - t0);
    printf("terms <= %llu:", (unsigned long long)N);
    for (int i = 0; i < nt && i < 64; i++) printf(" %llu", (unsigned long long)terms[i]);
    printf("   (%d terms)\n", nt);
    printf("hardest non-term (most practical p checked, scanning down from n-1): n = %llu, %llu p's\n",
           (unsigned long long)hard_n, (unsigned long long)hard_tries);
    {
        int expect = 0;
        for (int i = 0; i < N_OEIS; i++) expect += oeis_terms[i] <= N;
        int same = nt == expect;
        for (int i = 0; same && i < nt; i++) same = terms[i] == oeis_terms[i];
        printf("matches OEIS data: %s\n", same ? "yes" : "NO");
        fails += !same;
    }

    t0 = now();
    u64 nfail = 0, lastfail = 0, badw = 0, overJ = 0;
    u64 maxsteps[3][9] = {{0}}; /* [method][log2 z] */
    u64 failed[64];
    int nfa = 0;
    for (u64 n = 3; n <= N; n++) {
        witness W;
        if (construct(n, &W)) {
            const u64 p = W.p;
            if (!(2 * p >= n && p < n && isP(p) && !isP(n - p))) {
                if (badw < 10)
                    printf("BAD WITNESS n=%llu p=%llu method=%d\n", (unsigned long long)n, (unsigned long long)p,
                           W.method);
                badw++;
            }
            if (W.method) {
                int lz = __builtin_ctzll(W.z);
                if (W.steps > maxsteps[W.method][lz]) maxsteps[W.method][lz] = W.steps;
                if (W.steps > Jtab(W.z)) overJ++;
            }
        } else {
            nfail++;
            lastfail = n;
            if (nfa < 64) failed[nfa++] = n;
        }
    }
    fprintf(stderr, "witness construction for n <= %llu in %.2f s\n", (unsigned long long)N, now() - t0);
    printf("witness construction: %llu n without a witness, largest %llu; %llu bad witnesses; "
           "%llu searches longer than J(z)\n",
           (unsigned long long)nfail, (unsigned long long)lastfail, (unsigned long long)badw,
           (unsigned long long)overJ);
    if (nfa) {
        printf("  n where the construction found nothing (* = term; the rest are settled by the definition check):\n   ");
        for (int i = 0; i < nfa; i++) {
            int term = 0;
            for (int k = 0; k < N_OEIS; k++) term |= oeis_terms[k] == failed[i];
            printf(" %llu%s", (unsigned long long)failed[i], term ? "*" : "");
        }
        printf("%s\n", nfail > (u64)nfa ? " ..." : "");
    }
    for (int m = 1; m <= 2; m++)
        for (int lz = 2; lz <= 8; lz++)
            if (maxsteps[m][lz])
                printf("  method %d, z = %3d: longest k-search %llu (Jacobsthal bound %llu)\n", m, 1 << lz,
                       (unsigned long long)maxsteps[m][lz], (unsigned long long)Jtab((u64)1 << lz));
    fails += badw != 0 || overJ != 0;

    u64 need = needed_bound(selftest);
    printf("analytic argument covers every n >= %llu", (unsigned long long)need);
    if (need != PROOF_BOUND) { printf(" [expected %llu]", (unsigned long long)PROOF_BOUND); fails++; }
    printf("\n");
    if (N >= need && nt == N_OEIS && lastfail < need)
        printf("=> no term in (120, %llu] and the construction covers all larger n: A321152 is finite and full.\n",
               (unsigned long long)N);
    else
        printf("=> N too small to close the gap below %llu\n", (unsigned long long)need);

    if (selftest) printf("SELFTEST %s\n", fails ? "FAILED" : "PASSED");
    free(bits);
    free(primes);
    return fails ? 1 : 0;
}

int main(int argc, char **argv)
{
    if (argc > 1 && strcmp(argv[1], "-T") == 0) return run(100000000ULL, 1);
    u64 bound = 100000000ULL;
    if (argc > 1) bound = strtoull(argv[1], NULL, 10);
    if (bound < 200) bound = 200;
    return run(bound, 0);
}
