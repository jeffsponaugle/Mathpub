// a006558.c -- exhaustive search for runs of K consecutive integers with the
// same number of divisors (OEIS A006558), for 8 <= K <= 15.  CPU version.
//
// ============================================================================
// THE PROBLEM
// ============================================================================
// A006558(n) is the start of the first run of n consecutive integers that all
// have the same number of divisors d(.).  Known before this project: a(1..10),
// with a(10) = 2642166652554075, and a(11) <= 17707503256664346 (Wasserman 2008).
// This program searches a range [LO, HI) of window starts and reports every
// window of K consecutive integers with equal d(), for one fixed 8 <= K <= 15.
//
// ============================================================================
// THE KEY FACT (why a sieve works)
// ============================================================================
// Any K >= 8 consecutive integers contain some m == 4 (mod 8).  For that m,
// v2(m) = 2, so d(m) = 3 * d(m/4) and the common divisor count D is divisible
// by 3.  Since d(n) = prod (e_i + 1), 3 | d(n) holds iff some prime exponent
// e_i == 2 (mod 3).  Call such n "3-good"; about 27% of integers are.  So:
//
//     every member of a run of K >= 8 equal-d integers is 3-good.
//
// We therefore
//   1. bit-sieve a SUPERSET of the 3-good numbers (sound: never misses one),
//   2. look for K consecutive set bits (a "candidate window"),
//   3. verify each candidate by computing d() of its members by factorization.
// Candidates are rare: about 3e-11 per integer for K = 11 and 2e-8 for K = 8,
// so step 3 costs almost nothing and step 1 dominates (~0.2 cycles/integer).
//
// ============================================================================
// WHAT EXACTLY IS MARKED ("the mark set")
// ============================================================================
// Bit n is set iff at least one of:
//   p = 2 or 3 :  v_p(n) == 2 (mod 3)              (exact)
//   p = 5 or 7 :  v_p(n) == 2  or  v_p(n) >= 5      (superset of == 2 mod 3)
//   p >= 11    :  v_p(n) >= 2, i.e. p^2 | n          (superset)
// Every 3-good n satisfies one of these, so no true run can be missed.  The
// function expected_mark() states this set directly and is used by the tests.
//
// How each part is produced (all are residue classes "n == r (mod m)"):
//   * P2, P3, P5, P7     periodic word tables for the small primes (patterns)
//   * direct classes     m <= DIRECT_MAX: marked per segment by stepping
//   * large classes      m >  DIRECT_MAX (p^2 for p > 32768, big prime powers):
//                        their hits in a whole unit are generated once and
//                        bucket-sorted by segment (gen_large_hits)
//
// ============================================================================
// WORK DECOMPOSITION
// ============================================================================
//   unit     2^UNITBITS integers (default 2^36).  The unit of scheduling,
//            checkpointing ("done" files) and parallelism: each worker thread
//            takes whole units from an atomic counter.  Unit u covers
//            [base0 + u*UNIT, base0 + (u+1)*UNIT) with base0 = LO & ~(UNIT-1).
//            The same numbering is used by the GPU program, so CPU and GPU
//            processes can share work through each other's done files.
//   segment  2^SEGBITS integers (default 2^21 = 256 KB of bits), cache-sized.
//            Each segment is sieved with EXTW extra lookahead words so that
//            windows crossing the segment end are still detected.
//
// ============================================================================
// USAGE
// ============================================================================
//   a006558 K lo hi [threads] [unitbits] [donefile] [outfile] [extdone,...|-] [ufrom:uto|-]
//       search window starts n in [lo, hi) for runs of K equal-d integers
//       donefile : append finished unit indices; units listed are skipped on restart
//       outfile  : append "RUN start=.. len=.. D=.." lines (also printed to stdout)
//       extdone  : comma-separated done files of OTHER processes; units listed there
//                  are skipped too; the files are re-read every A6_EXT_INTERVAL s
//       ufrom:uto: only take units u with ufrom <= u < uto (ascending)
//   a006558 test base     self-test: numdiv vs naive, and sieve soundness at base
//   a006558 testdetect    run detection vs a naive scan, K = 8..15
//   a006558 numdiv        read n per line on stdin, print d(n)
// Environment: A006558_CHECK=1  compare every sieved bit with expected_mark()
//              (very slow; validation only).  A6_EXT_INTERVAL=seconds.
// Output lines: "RUN start=S len=L D=D" for every window start S in [lo, hi)
// that begins >= K equal-d integers; L is the full length to the right of S,
// and "(extends left)" is appended when S-1 also has D divisors, i.e. S is not
// the start of the maximal run.  Progress goes to stderr.
//
// Build: clang -O3 -mcpu=native -Wall -Wextra -o a006558 a006558.c -lpthread -lm
// Limits: n < 2^62 (Montgomery arithmetic), primes stored as u32 (sqrt(hi) < 2^32).

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <math.h>
#include <unistd.h>
#include <errno.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef unsigned __int128 u128;

/* Tunables (override with -DSEGBITS=.. / -DDMAXBITS=..).  Benchmarks on an M4 Max
   showed throughput within a few percent for SEGBITS 19..22 and DMAXBITS 26..30. */
#ifndef SEGBITS
#define SEGBITS 21
#endif
#define SEG (1ull << SEGBITS)         /* integers per segment */
#define SEGW (SEG / 64)               /* words per segment */
#define EXTW 8                        /* lookahead words sieved past segment end */
#define EXTN (64ull * EXTW)           /* lookahead in integers (512 >= K-1 + detect's 3-word lookahead) */
#ifndef DMAXBITS
#define DMAXBITS 30
#endif
#define DIRECT_MAX (1ull << DMAXBITS)  /* moduli <= this are marked per segment */

/* Run configuration, set once in main() before worker threads start; read-only afterwards
   (except K, which test_detect() changes in its single-threaded loop). */
static int K = 11;                    /* run length searched for, 8..15 */
static u64 LO, HI;                    /* report window starts in [LO, HI) */
static u64 UNITBITS = 36;
static u64 UNIT;                      /* 1 << UNITBITS */
static int NTHREADS = 14;
static const char *DONEFILE = NULL;   /* checkpoint: completed unit indices */
static const char *OUTFILE = NULL;    /* results log */
static const char *EXTDONE = NULL;    /* comma-separated done files of other processes, re-read */
static u64 UFROM = 0, UTO = ~0ull;    /* only process units in [UFROM, UTO) */
static double EXT_INTERVAL = 60.0;    /* seconds between re-reads of the EXTDONE files */

/* ---------------------------------------------------------------- primes */
static u32 *primes;                   /* all primes <= the limit given to gen_primes, ascending */
static size_t nprimes;

/*
 * gen_primes -- sieve of Eratosthenes (odd numbers only) into the global primes[].
 *   in : limit  largest number to test; must be < 2^32 so primes fit in u32.
 *   out: primes[0..nprimes-1] = all primes <= limit, ascending (primes[0] = 2).
 *   cost: limit/2 bytes temporary (67 MB for limit = 1.34e8), O(limit log log limit).
 *   failure modes: calloc/malloc results are not checked; on out-of-memory the
 *   program crashes with a NULL dereference (acceptable for a batch tool).
 *   Calling it twice leaks the previous array.
 */
static void gen_primes(u64 limit) {
    size_t n = limit / 2 + 1;
    uint8_t *comp = calloc(n, 1);
    for (u64 i = 3; i * i <= limit; i += 2)
        if (!comp[i / 2])
            for (u64 j = i * i; j <= limit; j += 2 * i) comp[j / 2] = 1;
    size_t cnt = 1;
    for (u64 i = 3; i <= limit; i += 2) cnt += !comp[i / 2];
    primes = malloc(cnt * sizeof(u32));
    nprimes = 0;
    primes[nprimes++] = 2;
    for (u64 i = 3; i <= limit; i += 2)
        if (!comp[i / 2]) primes[nprimes++] = (u32)i;
    free(comp);
}

/* -------------------------------------------------------------- patterns */
/* Periodic word tables for p = 2, 3, 5, 7.  Bit b of word g of a pattern describes
   the integer 64*g + b, reduced modulo the pattern's period in integers.  Because
   every period here is coprime to 64 or a power of 2 dividing 64*len, the word
   pattern repeats after exactly len words:
     P2  64 words  = 4096 integers : v2(n) in {2, 5, 8, 11}   (n mod 4096 fixes v2 < 12)
     P3 729 words  : v3(n) in {2, 5}                           (n mod 729 fixes v3 < 6)
     P5 125 words  : v5(n) == 2                                (n mod 125)
     P7 343 words  : v7(n) == 2                                (n mod 343)
   Higher exponents of these primes are covered by residue classes (build_classes). */
static u64 P2[64], P3[729], P5[125], P7[343];

/*
 * vp -- p-adic valuation: the largest e with p^e | n.
 *   in : n > 0, p >= 2.   out: e >= 0.
 *   failure modes: n == 0 loops forever (callers never pass 0).
 */
static int vp(u64 n, u64 p) { int e = 0; while (n % p == 0) { n /= p; e++; } return e; }

/*
 * build_patterns -- fill P2, P3, P5, P7 as described above.
 *   in : nothing.  out: the four global tables.  Idempotent; cost negligible.
 *   The residue 0 of each period is never marked here (it means v_p >= period
 *   exponent); those numbers are covered by build_classes() where needed.
 */
static void build_patterns(void) {
    memset(P2, 0, sizeof P2); memset(P3, 0, sizeof P3);
    memset(P5, 0, sizeof P5); memset(P7, 0, sizeof P7);
    for (u64 g = 0; g < 64; g++) for (int b = 0; b < 64; b++) {
        u64 n = 64 * g + b;               /* n mod 4096 determines v2 < 12 */
        if (n == 0) continue;
        int e = vp(n, 2);
        if (e == 2 || e == 5 || e == 8 || e == 11) P2[g] |= 1ull << b;
    }
    for (u64 g = 0; g < 729; g++) for (int b = 0; b < 64; b++) {
        u64 n = (64 * g + b) % 729;       /* determines v3 < 6 */
        if (n == 0) continue;
        int e = vp(n, 3);
        if (e == 2 || e == 5) P3[g] |= 1ull << b;
    }
    for (u64 g = 0; g < 125; g++) for (int b = 0; b < 64; b++) {
        u64 n = (64 * g + b) % 125;
        if (n && vp(n, 5) == 2) P5[g] |= 1ull << b;
    }
    for (u64 g = 0; g < 343; g++) for (int b = 0; b < 64; b++) {
        u64 n = (64 * g + b) % 343;
        if (n && vp(n, 7) == 2) P7[g] |= 1ull << b;
    }
}

/* ---------------------------------------------------------- mark classes */
/* Residue classes n == r (mod m) whose members are marked good. */
typedef struct { u64 r, m; } cls_t;
static cls_t *dcls; static size_t ndcls;      /* m <= DIRECT_MAX */
static cls_t *xcls; static size_t nxcls;      /* m > DIRECT_MAX, non-prime-square */
static size_t lp_begin;                       /* primes[lp_begin..] have p^2 > DIRECT_MAX */

/*
 * add_cls -- append the class n == r (mod m) to the direct list (m <= DIRECT_MAX)
 *            or to the extra large-class list (m > DIRECT_MAX).
 *   in : r < m; limit = one past the largest integer that will ever be sieved;
 *        cap_d / cap_x = current capacities of dcls / xcls (doubled as needed).
 *   out: the class appended, unless it cannot occur below limit (r >= limit, r != 0).
 *   failure modes: realloc failure is not checked (crash on out-of-memory).
 */
static void add_cls(u64 r, u64 m, u64 limit, size_t *cap_d, size_t *cap_x) {
    if (r >= limit && r != 0) return;
    if (m <= DIRECT_MAX) {
        if (ndcls == *cap_d) dcls = realloc(dcls, (*cap_d *= 2) * sizeof(cls_t));
        dcls[ndcls++] = (cls_t){ r, m };
    } else {
        if (nxcls == *cap_x) xcls = realloc(xcls, (*cap_x *= 2) * sizeof(cls_t));
        xcls[nxcls++] = (cls_t){ r, m };
    }
}

/*
 * build_classes -- create every residue class of the mark set not covered by the
 * pattern tables:
 *     v2 = e  for e = 14, 17, 20, ...  : class 2^e mod 2^(e+1)
 *     v3 = e  for e = 8, 11, 14, ...   : classes 3^e and 2*3^e mod 3^(e+1)
 *     v5 >= 5, v7 >= 5                 : multiples of 5^5 and 7^5
 *     p^2 | n for primes 11 <= p, p^2 <= DIRECT_MAX   (direct classes)
 * Prime squares with p^2 > DIRECT_MAX are NOT listed; gen_large_hits() walks
 * primes[lp_begin..] directly.
 *   in : limit (as for add_cls).  Requires gen_primes() to have run with
 *        primes up to at least sqrt(limit), and nprimes > 4.
 *   out: dcls/ndcls, xcls/nxcls, lp_begin.
 *   Soundness note: together with the patterns this marks every n that has some
 *   prime exponent == 2 (mod 3); see expected_mark().
 */
static void build_classes(u64 limit) {
    size_t cap_d = 1024, cap_x = 64;
    dcls = malloc(cap_d * sizeof(cls_t)); xcls = malloc(cap_x * sizeof(cls_t));
    ndcls = nxcls = 0;
    /* 2: v2 = e for e = 14, 17, ... (2,5,8,11 are in P2) */
    for (int e = 14; e < 63 && (1ull << e) <= limit; e += 3)
        add_cls(1ull << e, 1ull << (e + 1), limit, &cap_d, &cap_x);
    /* 3: v3 = e for e = 8, 11, ... (2,5 are in P3) */
    {
        u64 pe = 6561;
        while (pe <= limit) {
            add_cls(pe, pe * 3, limit, &cap_d, &cap_x);
            add_cls(2 * pe, pe * 3, limit, &cap_d, &cap_x);
            if (pe > limit / 27) break;
            pe *= 27;
        }
    }
    /* 5, 7: v >= 5 (superset); v = 2 is in P5/P7 */
    add_cls(0, 3125, limit, &cap_d, &cap_x);
    add_cls(0, 16807, limit, &cap_d, &cap_x);
    /* p >= 11: p^2 | n (superset of v_p == 2 mod 3) */
    size_t i;
    for (i = 4; i < nprimes; i++) {
        u64 p = primes[i];
        if (p * p > DIRECT_MAX) break;
        add_cls(0, p * p, limit, &cap_d, &cap_x);
    }
    lp_begin = i;
}

/* ------------------------------------------------------ factorization */
/* Montgomery arithmetic modulo an odd n < 2^62 with R = 2^64.
   mont_t holds n, ninv = -n^-1 mod 2^64, one = R mod n (Montgomery form of 1)
   and r2 = R^2 mod n (used to convert into Montgomery form). */
typedef struct { u64 n, ninv, one, r2; } mont_t;

/*
 * redc -- Montgomery reduction: returns t * R^-1 mod n, in [0, n).
 *   in : t < n * 2^64 (true for products of two residues < n), M from mont_init.
 *   failure modes: n even or n >= 2^62 gives wrong results (no check).
 */
static inline u64 redc(u128 t, const mont_t *M) {
    u64 m = (u64)t * M->ninv;
    u128 u = (t + (u128)m * M->n) >> 64;
    u64 r = (u64)u;
    return r >= M->n ? r - M->n : r;
}
/* mmul -- Montgomery product a*b*R^-1 mod n of two Montgomery-form residues < n. */
static inline u64 mmul(u64 a, u64 b, const mont_t *M) { return redc((u128)a * b, M); }
/* to_mont -- convert an ordinary integer a (any size) to Montgomery form a*R mod n. */
static inline u64 to_mont(u64 a, const mont_t *M) { return mmul(a % M->n, M->r2, M); }
/*
 * mont_init -- precompute Montgomery constants for modulus n.
 *   in : n odd, 1 < n < 2^62.   out: *M.
 *   ninv is found by Newton iteration (each step doubles the correct bits; 6 steps
 *   give 64+).  one = 2^64 mod n is computed as (2^64 - n) mod n in 64-bit arithmetic.
 */
static void mont_init(mont_t *M, u64 n) {       /* n odd, n < 2^62 */
    M->n = n;
    u64 x = n;                                    /* n^-1 mod 2^64 by Newton */
    for (int i = 0; i < 6; i++) x *= 2 - n * x;
    M->ninv = -x;
    M->one = (u64)(-n) % n;                       /* 2^64 mod n */
    M->r2 = (u64)(((u128)M->one * M->one) % n);
}

/*
 * is_prime_u64 -- deterministic primality test.
 *   in : any n < 2^62.   out: 1 if n is prime, else 0.
 *   method: trial division by the first 12 primes, then strong Miller-Rabin to
 *   those 12 bases, which is deterministic for n < 3.18e23 (covers all inputs).
 *   failure modes: none in range; n >= 2^62 would break the Montgomery code.
 */
static int is_prime_u64(u64 n) {
    if (n < 2) return 0;
    static const u32 sp[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    if (n < 1369) return 1;
    mont_t M; mont_init(&M, n);
    u64 d = n - 1; int s = __builtin_ctzll(d); d >>= s;
    u64 mone = n - M.one;                         /* Montgomery form of -1 */
    /* first 12 primes: deterministic for n < 3.18e23 */
    for (int i = 0; i < 12; i++) {
        u64 a = to_mont(sp[i], &M), x = M.one, e = d;
        while (e) { if (e & 1) x = mmul(x, a, &M); a = mmul(a, a, &M); e >>= 1; }
        if (x == M.one || x == mone) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) { x = mmul(x, x, &M); if (x == mone) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

/*
 * gcd_u64 -- binary (Stein) GCD.   in: a, b (either may be 0).   out: gcd(a, b).
 */
static u64 gcd_u64(u64 a, u64 b) {
    if (!a) return b; if (!b) return a;
    int sh = __builtin_ctzll(a | b);
    a >>= __builtin_ctzll(a);
    do { b >>= __builtin_ctzll(b); if (a > b) { u64 t = a; a = b; b = t; } b -= a; } while (b);
    return a << sh;
}

/*
 * rho -- Pollard-Brent rho with batched gcds (64 steps per gcd), Montgomery form.
 *   in : n odd composite, not a perfect square (the caller handles squares), n < 2^62;
 *        c0 selects the polynomial x^2 + c0.
 *   out: a nontrivial factor of n, or n (or 1) on failure -- the caller then retries
 *        with the next c0.
 *   cost: about sqrt(p) iterations for the smallest prime factor p; for our inputs
 *        (cofactors < 2^54 with all factors > 4100) typically microseconds.
 *   failure modes: the outer loop gives up after r > 2^26 and the backtracking loop
 *        after 2^27 steps, so it cannot hang; a failure just returns n.
 */
static u64 rho(u64 n, u64 c0) {
    mont_t M; mont_init(&M, n);
    u64 c = to_mont(c0, &M);
    u64 y = to_mont(2, &M), x = y, ys = y, q = M.one, g = 1;
    const u64 m = 64;
    u64 r = 1;
#define F(v) ({ u64 _t = mmul((v), (v), &M) + c; _t >= n ? _t - n : _t; })
    do {
        x = y;
        for (u64 i = 0; i < r; i++) y = F(y);
        u64 k = 0;
        do {
            ys = y;
            u64 lim = (m < r - k) ? m : r - k;
            for (u64 i = 0; i < lim; i++) {
                y = F(y);
                q = mmul(q, x > y ? x - y : y - x, &M);
            }
            g = gcd_u64(q, n);
            k += m;
        } while (k < r && g == 1);
        r <<= 1;
        if (r > (1u << 26)) break;
    } while (g == 1);
    if (g == n || g == 0) {
        g = 1;
        u64 guard = 0;
        do { ys = F(ys); g = gcd_u64(x > ys ? x - ys : ys - x, n); } while (g == 1 && ++guard < (1u << 27));
    }
#undef F
    return g;
}

/*
 * isqrt_u64 -- floor(sqrt(n)), using the double estimate and integer correction.
 *   in : n < 2^62 (so (s+1)^2 cannot overflow).   out: s with s^2 <= n < (s+1)^2.
 */
static u64 isqrt_u64(u64 n) {
    u64 s = (u64)sqrt((double)n);
    while (s * s > n) s--;
    while ((s + 1) * (s + 1) <= n) s++;
    return s;
}

/* Trial-division table: every odd prime p < 4100 with its inverse mod 2^64 and
   UINT64_MAX / p.  For odd p, p | n  <=>  n * inv(p) (mod 2^64) <= UINT64_MAX / p,
   and then n * inv(p) is exactly n / p -- one multiply per test, no division. */
#define TDN 564                     /* odd primes < 4100 used for trial division */
static u64 td_inv[TDN], td_lim[TDN];
static u32 td_p[TDN];
static int ntd;

/*
 * td_init -- build the trial-division table from primes[].
 *   in : primes[] from gen_primes().  out: td_p/td_inv/td_lim, ntd.
 *   PRECONDITION (important): primes[] must contain every prime below 4100, i.e.
 *   gen_primes(limit) with limit >= 4099.  numdiv() and factor_full() rely on all
 *   primes < 4100 having been tried ("a cofactor < 4100^2 is prime").  main()
 *   calls gen_primes(isqrt(limit) + 2); that is >= 4099 whenever the sieved range
 *   reaches beyond about 1.68e7, which holds for every run in this project, and the
 *   "numdiv" mode uses gen_primes(5000).
 *   failure mode: a tiny search (range and unit both below ~2^24) would get an
 *   incomplete table and numdiv() could then report a wrong divisor count.
 */
static void td_init(void) {
    ntd = 0;
    for (size_t i = 1; i < nprimes && ntd < TDN; i++) {
        u64 p = primes[i];
        if (p > 4100) break;
        u64 x = p; for (int j = 0; j < 6; j++) x *= 2 - p * x;
        td_p[ntd] = (u32)p; td_inv[ntd] = x; td_lim[ntd] = UINT64_MAX / p; ntd++;
    }
}

/*
 * factor_big -- append the prime factorization (with multiplicity) of n to fac[].
 *   in : n >= 1 whose prime factors all exceed 4100 (after trial division), n < 2^62;
 *        fac = output array with room for at least 64 entries; nf = entries used so far.
 *   out: the new number of entries.  Order is unspecified (callers sort).
 *   method: prime -> append; perfect square -> factor sqrt(n) and duplicate; else
 *        split with rho() (retrying c = 1, 2, ...) and recurse on both parts.
 *   failure modes: if rho failed for every c the loop would not terminate; this has
 *        never been observed (rho almost always succeeds with c = 1).
 *        Since every factor exceeds 4100 and n < 2^62, at most 5 factors occur, so
 *        fac[64] cannot overflow.
 */
static int factor_big(u64 n, u64 *fac, int nf) {
    if (n == 1) return nf;
    if (is_prime_u64(n)) { fac[nf++] = n; return nf; }
    u64 s = isqrt_u64(n);
    if (s * s == n) {
        int k = factor_big(s, fac, nf);
        int cnt = k - nf;
        for (int i = 0; i < cnt; i++) fac[k + i] = fac[nf + i];
        return k + cnt;
    }
    u64 f = n;
    for (u64 c = 1; f == n || f == 1; c++) f = rho(n, c);
    nf = factor_big(f, fac, nf);
    return factor_big(n / f, fac, nf);
}

static atomic_ullong stat_numdiv;      /* number of numdiv() calls (statistics only) */

/*
 * numdiv -- number of divisors d(n).
 *   in : 1 <= n < 2^62.   out: d(n).
 *   method: strip 2s with ctz; trial-divide by the odd primes < 4100 (stopping
 *        when p^2 > remaining n); a remaining cofactor < 4100^2 is 1 or prime;
 *        otherwise fully factor it with factor_big() and count multiplicities.
 *   cost: ~1-10 microseconds for n ~ 1e16.
 *   side effect: increments stat_numdiv (atomic, thread-safe).
 *   failure modes: n == 0 is undefined (ctz(0)); never passed.  Depends on the
 *        td_init() precondition above.  Verified against PARI/GP on 90,576 numbers
 *        (random and structured: p^2, p^3, p^4, p^2 q, p^2 q^2, pq, pqr).
 */
static u32 numdiv(u64 n) {
    atomic_fetch_add_explicit(&stat_numdiv, 1, memory_order_relaxed);
    u32 d;
    int e = __builtin_ctzll(n);
    n >>= e; d = e + 1;
    for (int i = 0; i < ntd; i++) {
        u64 p = td_p[i];
        if (p * p > n) break;
        if (n * td_inv[i] <= td_lim[i]) {
            e = 0;
            do { n *= td_inv[i]; e++; } while (n * td_inv[i] <= td_lim[i]);
            d *= e + 1;
        }
    }
    if (n == 1) return d;
    if (n < 4100ull * 4100ull) return d * 2;
    u64 fac[64];
    int nf = factor_big(n, fac, 0);
    /* sort and count multiplicities */
    for (int i = 1; i < nf; i++) { u64 v = fac[i]; int j = i; while (j > 0 && fac[j - 1] > v) { fac[j] = fac[j - 1]; j--; } fac[j] = v; }
    for (int i = 0; i < nf;) { int j = i; while (j < nf && fac[j] == fac[i]) j++; d *= (j - i) + 1; i = j; }
    return d;
}

/*
 * factor_full -- full factorization of n into (prime, exponent) pairs.
 *   in : 1 <= n < 2^62; ps/es arrays with room for at least 64 entries.
 *   out: number of distinct primes k; ps[0..k-1] (trial-division primes ascending,
 *        then large primes ascending) and their exponents es[0..k-1].
 *   Used only by expected_mark() (tests).  Same preconditions as numdiv().
 */
static int factor_full(u64 n, u64 *ps, int *es) {
    int k = 0;
    int e = __builtin_ctzll(n);
    if (e) { ps[k] = 2; es[k] = e; k++; n >>= e; }
    for (int i = 0; i < ntd; i++) {
        u64 p = td_p[i];
        if (p * p > n) break;
        if (n * td_inv[i] <= td_lim[i]) {
            e = 0;
            do { n *= td_inv[i]; e++; } while (n * td_inv[i] <= td_lim[i]);
            ps[k] = p; es[k] = e; k++;
        }
    }
    if (n == 1) return k;
    if (n < 4100ull * 4100ull) { ps[k] = n; es[k] = 1; return k + 1; }
    u64 fac[64];
    int nf = factor_big(n, fac, 0);
    for (int i = 1; i < nf; i++) { u64 v = fac[i]; int j = i; while (j > 0 && fac[j - 1] > v) { fac[j] = fac[j - 1]; j--; } fac[j] = v; }
    for (int i = 0; i < nf;) { int j = i; while (j < nf && fac[j] == fac[i]) j++; ps[k] = fac[i]; es[k] = j - i; k++; i = j; }
    return k;
}

/*
 * expected_mark -- the specification of the sieve: 1 iff n is in the mark set
 * (see the header), computed independently by factoring n.
 *   in : 1 <= n < 2^62.   out: 0 or 1.   Tests only (slow: one factorization).
 */
static int expected_mark(u64 n) {
    u64 ps[64]; int es[64];
    int k = factor_full(n, ps, es);
    for (int i = 0; i < k; i++) {
        u64 p = ps[i]; int e = es[i];
        if (p <= 3) { if (e % 3 == 2) return 1; }
        else if (p <= 7) { if (e == 2 || e >= 5) return 1; }
        else if (e >= 2) return 1;
    }
    return 0;
}

static int g_check = 0;                       /* set by env A006558_CHECK */
static atomic_ullong check_bits, check_fail;  /* totals for the final CHECK line */

/*
 * check_segment -- compare every bit of a sieved segment (including the EXTN
 * lookahead) with expected_mark().
 *   in : seg = bitmap of SEGW + EXTW words; S = integer represented by bit 0.
 *   out: adds to check_bits / check_fail; prints the first 5 mismatches to stderr.
 *   cost: one factorization per bit (~10 s per segment); validation runs only.
 *   Thread-safe (atomics); called from sieve_segment() when g_check is set.
 */
static void check_segment(const u64 *seg, u64 S) {
    u64 bad = 0;
    for (u64 i = 0; i < SEG + EXTN; i++) {
        u64 n = S + i;
        if (n == 0) continue;
        int bit = (seg[i >> 6] >> (i & 63)) & 1;
        if (bit != expected_mark(n)) {
            if (bad < 5) fprintf(stderr, "CHECK FAIL n=%llu bit=%d\n", (unsigned long long)n, bit);
            bad++;
        }
    }
    atomic_fetch_add(&check_bits, SEG + EXTN);
    atomic_fetch_add(&check_fail, bad);
}

/* ------------------------------------------------------------- sieving */
/* Per-thread working state (never shared between threads). */
typedef struct {
    u64 *seg;             /* segment bitmap: SEGW + EXTW words (+ slack) */
    u64 *dnext;           /* per direct class: next absolute position */
    u64 *hits; size_t nhits, caphits;   /* large-class hits of the current unit, offsets from U */
    u32 *bucket_off;      /* per hit: offset within its segment (counting sorted) */
    u32 *bucket_start;    /* NSEG + 2 */
    u64 *cand; size_t ncand, capcand;   /* candidate window starts awaiting verification */
    u64 nseg;             /* segments per unit (UNIT >> SEGBITS) */
    /* stats */
    u64 cands_total;
} worker_t;

/* setbit -- set bit 'off' of a bitmap.  No bounds check (callers guarantee range). */
static inline void setbit(u64 *seg, u64 off) { seg[off >> 6] |= 1ull << (off & 63); }

/*
 * first_ge -- least n >= U with n == r (mod m).
 *   in : r < m, m >= 1, and U + m < 2^64.   out: that n (U <= n < U + m).
 */
static inline u64 first_ge(u64 U, u64 r, u64 m) {  /* least n >= U with n == r mod m */
    u64 t = U % m;
    u64 d = (r >= t) ? r - t : r + m - t;
    return U + d;
}

/*
 * gen_large_hits -- list every hit of the large classes inside one unit and
 * bucket them by segment.
 *   in : W (with nseg set), U = unit start, Uend = U + UNIT + EXTN (exclusive; the
 *        extra EXTN integers are the lookahead of the unit's last segment).
 *   out: W->hits[0..nhits) = offsets n - U of all n in [U, Uend) with p^2 | n for a
 *        prime p in primes[lp_begin..], or n in an xcls class;
 *        W->bucket_start[b..b+1) indexes W->bucket_off[] = offsets within segment b
 *        for b = 0..nseg, where bucket nseg holds the lookahead past the unit end.
 *   cost: one 64-bit modulo per prime (7.5M primes for hi = 1.77e16: ~50 ms per unit)
 *        plus O(hits); about 2e5 hits per 2^36 unit at 1.7e16.
 *   failure modes: realloc/malloc failures unchecked; bucket counters are u32
 *        (fine: hits per unit << 2^32).
 */
static void gen_large_hits(worker_t *W, u64 U, u64 Uend /* exclusive, includes ext */) {
    W->nhits = 0;
    /* prime squares */
    for (size_t i = lp_begin; i < nprimes; i++) {
        u64 p = primes[i];
        u64 m = p * p;
        if (m >= Uend) break;
        u64 n = first_ge(U, 0, m);
        for (; n < Uend; n += m) {
            if (W->nhits == W->caphits) { W->caphits *= 2; W->hits = realloc(W->hits, W->caphits * sizeof(u64)); }
            W->hits[W->nhits++] = n - U;
        }
    }
    for (size_t i = 0; i < nxcls; i++) {
        u64 m = xcls[i].m, r = xcls[i].r;
        if (r >= Uend) continue;
        u64 n = first_ge(U, r, m);
        for (; n < Uend; n += m) {
            if (W->nhits == W->caphits) { W->caphits *= 2; W->hits = realloc(W->hits, W->caphits * sizeof(u64)); }
            W->hits[W->nhits++] = n - U;
        }
    }
    /* counting sort into segments 0..nseg (nseg = extension bucket) */
    u64 nb = W->nseg + 1;
    memset(W->bucket_start, 0, (nb + 1) * sizeof(u32));
    for (size_t i = 0; i < W->nhits; i++) W->bucket_start[(W->hits[i] >> SEGBITS) + 1]++;
    for (u64 b = 0; b < nb; b++) W->bucket_start[b + 1] += W->bucket_start[b];
    u32 *fill = malloc((nb + 1) * sizeof(u32));
    memcpy(fill, W->bucket_start, (nb + 1) * sizeof(u32));
    if (W->nhits > 0) W->bucket_off = realloc(W->bucket_off, W->nhits * sizeof(u32));
    for (size_t i = 0; i < W->nhits; i++) {
        u64 h = W->hits[i];
        u64 b = h >> SEGBITS;
        W->bucket_off[fill[b]++] = (u32)(h & (SEG - 1));
    }
    free(fill);
}

/* SH(a, b, k): the 64 bits starting k bits into the 128-bit value b:a, i.e. a
   "funnel shift" (compiles to one EXTR on arm64).  Requires 1 <= k <= 63. */
#define SH(a, b, k) (((a) >> (k)) | ((b) << (64 - (k))))

/* push_cand -- append candidate window start n to W->cand (grows as needed). */
static inline void push_cand(worker_t *W, u64 n) {
    if (W->ncand == W->capcand) { W->capcand *= 2; W->cand = realloc(W->cand, W->capcand * sizeof(u64)); }
    W->cand[W->ncand++] = n;
}

/*
 * detect -- find every bit position whose next K bits are all set.
 *   in : s = bitmap with at least nw + 4 readable words (the window starting in the
 *        last word reads up to 3 words ahead); nw = words whose bit positions are
 *        tested; S = integer of bit 0; [lo, hi) = window starts to report; K global.
 *   out: push_cand(W, S + i) for each qualifying position i in [0, 64*nw) whose
 *        integer lies in [lo, hi).
 *   method: run-length doubling kept in registers while streaming over the words:
 *        a = runs of 2, b = runs of 4, c = runs of 8 starting at each bit; a run of
 *        K = 8 + 4x + 2y + z is c AND shifted copies of b, a and s.  About 10 ops
 *        per 64 bits.
 *   failure modes: K outside 8..15 yields no candidates (default case).  Verified
 *        against a naive scan on random dense bitmaps for every K (test_detect).
 */
static void detect(worker_t *W, const u64 *s, u64 nw, u64 S, u64 lo, u64 hi) {
    u64 s0 = s[0], s1 = s[1], s2 = s[2], s3 = s[3];
    u64 a0 = s0 & SH(s0, s1, 1), a1 = s1 & SH(s1, s2, 1), a2 = s2 & SH(s2, s3, 1);
    u64 b0 = a0 & SH(a0, a1, 2), b1 = a1 & SH(a1, a2, 2);
    const int k = K;
    for (u64 w = 0; w < nw; w++) {
        u64 c0 = b0 & SH(b0, b1, 4);
        u64 r;
        switch (k) {
        case 8:  r = c0; break;
        case 9:  r = c0 & SH(s0, s1, 8); break;
        case 10: r = c0 & SH(a0, a1, 8); break;
        case 11: r = c0 & SH(a0, a1, 8) & SH(s0, s1, 10); break;
        case 12: r = c0 & SH(b0, b1, 8); break;
        case 13: r = c0 & SH(b0, b1, 8) & SH(s0, s1, 12); break;
        case 14: r = c0 & SH(b0, b1, 8) & SH(a0, a1, 12); break;
        case 15: r = c0 & SH(b0, b1, 8) & SH(a0, a1, 12) & SH(s0, s1, 14); break;
        default: r = 0;
        }
        if (__builtin_expect(r != 0, 0)) {
            do {
                int b = __builtin_ctzll(r);
                u64 n = S + 64 * w + b;
                if (n >= lo && n < hi) push_cand(W, n);
                r &= r - 1;
            } while (r);
        }
        s0 = s1; s1 = s2; s2 = s3; s3 = s[w + 4];
        a0 = a1; a1 = a2; a2 = s2 & SH(s2, s3, 1);
        b0 = b1; b1 = a1 & SH(a1, a2, 2);
    }
}

/*
 * sieve_segment -- build the complete mark bitmap for segment sidx of unit U and
 * run detection on it.
 *   in : W prepared by process_unit() for unit U: W->dnext[] holds, for each direct
 *        class, its next position >= S (segments MUST be processed in increasing
 *        order within a unit, because dnext is advanced here); bucket arrays from
 *        gen_large_hits() for this unit.
 *   out: W->seg = bits for integers [S, S + SEG + EXTN), where S = U + sidx*SEG;
 *        candidates appended to W->cand; W->dnext advanced to >= S + SEG.
 *   steps: 1. OR the four pattern tables word by word (indices from S/64 mod period);
 *          2. step through every direct class; positions in the lookahead are marked
 *             without advancing dnext, so the next segment marks them again itself;
 *          3. apply this segment's large hits and the next bucket's hits that fall in
 *             the lookahead (< EXTN);
 *          4. optional exact check (A006558_CHECK); 5. detect().
 *   failure modes: none at run time; correctness relies on the ordering precondition.
 */
static void sieve_segment(worker_t *W, u64 U, u64 sidx) {
    u64 S = U + (sidx << SEGBITS);
    u64 *seg = W->seg;
    const u64 NW = SEGW + EXTW;
    u64 g = S >> 6;
    u32 i2 = g & 63, i3 = g % 729, i5 = g % 125, i7 = g % 343;
    for (u64 w = 0; w < NW; w++) {
        seg[w] = P2[i2] | P3[i3] | P5[i5] | P7[i7];
        i2 = (i2 + 1) & 63;
        if (++i3 == 729) i3 = 0;
        if (++i5 == 125) i5 = 0;
        if (++i7 == 343) i7 = 0;
    }
    seg[NW] = 0; seg[NW + 1] = 0; seg[NW + 2] = 0; seg[NW + 3] = 0;
    u64 Send = S + SEG, Sext = Send + EXTN;
    for (size_t j = 0; j < ndcls; j++) {
        u64 m = dcls[j].m, n = W->dnext[j];
        for (; n < Send; n += m) setbit(seg, n - S);
        W->dnext[j] = n;
        for (; n < Sext; n += m) setbit(seg, n - S);
    }
    for (u32 h = W->bucket_start[sidx]; h < W->bucket_start[sidx + 1]; h++)
        setbit(seg, W->bucket_off[h]);
    for (u32 h = W->bucket_start[sidx + 1]; h < W->bucket_start[sidx + 2]; h++)
        if (W->bucket_off[h] < EXTN) setbit(seg, SEG + W->bucket_off[h]);
    if (g_check) check_segment(seg, S);
    detect(W, seg, SEGW, S, LO, HI);
}

/* ----------------------------------------------------------- verification */
static pthread_mutex_t out_lock = PTHREAD_MUTEX_INITIALIZER;  /* guards output, done file, done_map writes, progress */
static FILE *outf;                                            /* OUTFILE, opened for append */
static atomic_ullong stat_cands, stat_runs;

/*
 * verify_cands -- check each candidate window by factorization and report runs.
 *   in : W->cand[0..ncand) = window starts n (each has K consecutive marked bits).
 *   out: for every n with d(n) = d(n+1) = ... = d(n+K-1) = D, one line
 *        "RUN start=n len=L D=D[ (extends left)]" on stdout and in OUTFILE, where L is
 *        the full run length from n and "(extends left)" means d(n-1) = D as well.
 *        W->ncand reset to 0; stat_cands / stat_runs updated.
 *   cost: candidates are rare and most fail at the first or second numdiv().
 *   Thread-safe: output is written under out_lock.  The RUN lines of a unit are
 *   written (and flushed to the OS) before that unit is recorded in the done file.
 *   failure modes: write errors on the output files are not detected.
 */
static void verify_cands(worker_t *W) {
    for (size_t i = 0; i < W->ncand; i++) {
        u64 n = W->cand[i];
        u32 D = numdiv(n);
        int ok = 1;
        for (int j = 1; j < K; j++) if (numdiv(n + j) != D) { ok = 0; break; }
        if (!ok) continue;
        int len = K;
        while (numdiv(n + len) == D) len++;
        int before = (n > 1 && numdiv(n - 1) == D);
        atomic_fetch_add(&stat_runs, 1);
        pthread_mutex_lock(&out_lock);
        printf("RUN start=%llu len=%d D=%u%s\n", (unsigned long long)n, len, D, before ? " (extends left)" : "");
        fflush(stdout);
        if (outf) { fprintf(outf, "RUN start=%llu len=%d D=%u%s\n", (unsigned long long)n, len, D, before ? " (extends left)" : ""); fflush(outf); }
        pthread_mutex_unlock(&out_lock);
    }
    atomic_fetch_add(&stat_cands, W->ncand);
    W->ncand = 0;
}

/* --------------------------------------------------------------- driver */
static u64 base0, nunits;              /* unit u covers [base0 + u*UNIT, base0 + (u+1)*UNIT) */
static atomic_ullong next_unit, units_done;
static uint8_t *done_map;              /* done_map[u] = 1: unit u finished (here or by another process) */
static double t_start, last_report = -1e9, last_ext = -1e9;
static u64 ext_units;                  /* units in [UFROM, UTO) learned from EXTDONE files */
static u64 prefix_done, units_todo;    /* first unit not known done; units to do at start */

/* now -- monotonic wall-clock time in seconds. */
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }

/*
 * process_unit -- sieve and verify one whole unit.
 *   in : W (allocated by worker_main), unit index u.
 *   out: candidates of the unit verified and RUN lines written.
 *   steps: initialise every direct class's next position >= U; generate the large
 *        hits of the unit; sieve the segments in order (segments entirely outside
 *        [LO, HI) are skipped, but the direct-class positions are still advanced so
 *        that later segments stay correct); verify the candidates.
 *   failure modes: none beyond those of the callees.  The caller records the unit
 *        as done only after this returns, so an interrupted unit is redone on restart.
 */
static void process_unit(worker_t *W, u64 u) {
    u64 U = base0 + u * UNIT;
    u64 Uend = U + UNIT;
    u64 nseg = UNIT >> SEGBITS;
    W->nseg = nseg;
    for (size_t j = 0; j < ndcls; j++) W->dnext[j] = first_ge(U, dcls[j].r, dcls[j].m);
    gen_large_hits(W, U, Uend + EXTN);
    for (u64 s = 0; s < nseg; s++) {
        u64 S = U + (s << SEGBITS);
        if (S + SEG <= LO || S >= HI) {
            /* still must advance direct pointers */
            for (size_t j = 0; j < ndcls; j++) { u64 m = dcls[j].m, n = W->dnext[j]; if (n < S + SEG) n += ((S + SEG - n + m - 1) / m) * m; W->dnext[j] = n; }
            continue;
        }
        sieve_segment(W, U, s);
    }
    verify_cands(W);
}

/*
 * read_ext -- merge the other processes' done files into done_map.
 *   in : EXTDONE = comma-separated file list (at most 4095 characters).
 *   out: done_map[x] = 1 for every unit x < nunits listed in any of the files;
 *        ext_units counts newly learned units inside [UFROM, UTO); prefix_done advanced.
 *   Robustness: only complete, newline-terminated lines are accepted, so a file that
 *        is being appended to or copied while we read it can never yield a truncated
 *        number (e.g. "2192" from "219230").  Missing files are silently skipped.
 *   Concurrency: caller must hold out_lock (or call before threads start); strtok is
 *        not reentrant.  Workers read done_map without the lock; a stale read only
 *        means a unit might be processed twice, which is harmless.
 *   failure modes: lines longer than 63 characters are mis-split (never produced).
 */
static void read_ext(void) {          /* caller holds out_lock (or no workers running yet) */
    if (!EXTDONE) return;
    char list[4096]; snprintf(list, sizeof list, "%s", EXTDONE);
    for (char *tok = strtok(list, ","); tok; tok = strtok(NULL, ",")) {
        FILE *f = fopen(tok, "r");
        if (!f) continue;
        char line[64];
        while (fgets(line, sizeof line, f)) {       /* only complete, newline-terminated lines */
            size_t L = strlen(line);
            if (L < 2 || line[L - 1] != '\n') continue;
            unsigned long long x = strtoull(line, NULL, 10);
            if (x < nunits && !done_map[x]) { done_map[x] = 1; if (x >= UFROM && x < UTO) ext_units++; }
        }
        fclose(f);
    }
    while (prefix_done < nunits && done_map[prefix_done]) prefix_done++;
}

/*
 * worker_main -- body of each worker thread.
 *   Loop: claim the next unit index from the shared atomic counter (ascending from
 *   UFROM); stop at nunits or UTO; skip units already in done_map; process the unit;
 *   then, under out_lock: append the index to DONEFILE, set done_map, maybe re-read
 *   the EXTDONE files (every EXT_INTERVAL s), and print progress (every 60 s), with
 *   "complete below X" = start of the first unit not known to be done.
 *   in/out: none (globals).  Returns NULL.
 *   failure modes: allocation failures crash; if DONEFILE cannot be opened the unit
 *   is simply not recorded (it would be redone after a restart).
 */
static void *worker_main(void *arg) {
    (void)arg;
    worker_t W;
    memset(&W, 0, sizeof W);
    W.seg = aligned_alloc(64, ((SEGW + EXTW + 8) * sizeof(u64) + 63) & ~63ull);
    W.dnext = malloc(ndcls * sizeof(u64));
    W.caphits = 1 << 16; W.hits = malloc(W.caphits * sizeof(u64));
    W.bucket_off = malloc(sizeof(u32));
    W.bucket_start = malloc(((UNIT >> SEGBITS) + 3) * sizeof(u32));
    W.capcand = 1024; W.cand = malloc(W.capcand * sizeof(u64));
    for (;;) {
        u64 u = atomic_fetch_add(&next_unit, 1);
        if (u >= nunits || u >= UTO) break;
        if (done_map[u]) continue;
        process_unit(&W, u);
        u64 d = atomic_fetch_add(&units_done, 1) + 1;
        pthread_mutex_lock(&out_lock);
        if (DONEFILE) { FILE *f = fopen(DONEFILE, "a"); if (f) { fprintf(f, "%llu\n", (unsigned long long)u); fclose(f); } }
        done_map[u] = 1;
        while (prefix_done < nunits && done_map[prefix_done]) prefix_done++;
        double el = now() - t_start;
        if (EXTDONE && el - last_ext >= EXT_INTERVAL) { last_ext = el; read_ext(); }
        if (el - last_report >= 60.0 || d + ext_units >= units_todo) {
            last_report = el;
            u64 searched_to = base0 + prefix_done * UNIT;
            if (searched_to > HI) searched_to = HI;
            double rate = (double)d * UNIT / el;
            double left = (double)units_todo - d - ext_units; if (left < 0) left = 0;
            double eta = left * UNIT / rate;
            fprintf(stderr, "[%.0fs] units %llu(+%llu ext)/%llu  rate %.3e/s  ETA %.1fh  complete below %llu  cands=%llu numdiv=%llu runs=%llu\n",
                    el, (unsigned long long)d, (unsigned long long)ext_units, (unsigned long long)units_todo, rate, eta / 3600,
                    (unsigned long long)searched_to,
                    (unsigned long long)atomic_load(&stat_cands), (unsigned long long)atomic_load(&stat_numdiv),
                    (unsigned long long)atomic_load(&stat_runs));
        }
        pthread_mutex_unlock(&out_lock);
    }
    return NULL;
}

/* ------------------------------------------------------------- self tests */
/*
 * numdiv_naive -- reference d(n) by trial division up to sqrt(n).
 *   in : n >= 1 (small; O(sqrt n)).   out: d(n).   Tests only.
 */
static u32 numdiv_naive(u64 n) {
    u32 d = 1;
    for (u64 p = 2; p * p <= n; p++) if (n % p == 0) { int e = 0; while (n % p == 0) { n /= p; e++; } d *= e + 1; }
    if (n > 1) d *= 2;
    return d;
}

/*
 * selftest -- "a006558 test base".
 *   1. numdiv(n) == numdiv_naive(n) for all 1 <= n < 200000;
 *   2. sieve one segment (plus lookahead) at the segment containing base, treating
 *      it as a one-segment unit, and check SOUNDNESS: every n with 3 | d(n) must be
 *      marked.  Also reports the density and the number of spurious (marked but not
 *      3-good) bits, ~0.5% of marks.
 *   in : base (any; rounded down to a multiple of SEG).
 *   out: prints results; exit(1) on the first failure.
 *   cost: ~2 million factorizations (seconds).
 */
static void selftest(u64 base) {
    /* 1. numdiv vs naive on small numbers */
    for (u64 n = 1; n < 200000; n++) if (numdiv(n) != numdiv_naive(n)) { printf("numdiv mismatch at %llu\n", (unsigned long long)n); exit(1); }
    printf("numdiv ok on [1,2e5)\n");
    /* 2. sieve soundness: every n with 3 | d(n) has its bit set */
    worker_t W; memset(&W, 0, sizeof W);
    u64 U = base & ~(SEG - 1);
    UNIT = 1ull << UNITBITS;
    W.seg = aligned_alloc(64, ((SEGW + EXTW + 8) * sizeof(u64) + 63) & ~63ull);
    W.dnext = malloc(ndcls * sizeof(u64));
    W.caphits = 1 << 16; W.hits = malloc(W.caphits * sizeof(u64));
    W.bucket_off = malloc(sizeof(u32));
    W.nseg = 1;
    W.bucket_start = malloc(8 * sizeof(u32));
    W.capcand = 1024; W.cand = malloc(W.capcand * sizeof(u64));
    for (size_t j = 0; j < ndcls; j++) W.dnext[j] = first_ge(U, dcls[j].r, dcls[j].m);
    /* treat one segment as a unit */
    W.nseg = 1;
    {
        u64 save = UNIT; (void)save;
        W.nhits = 0;
        gen_large_hits(&W, U, U + SEG + EXTN);
    }
    u64 saveLO = LO, saveHI = HI; LO = 0; HI = ~0ull;
    sieve_segment(&W, U, 0);
    LO = saveLO; HI = saveHI;
    u64 marked = 0, good = 0, spurious = 0;
    for (u64 i = 0; i < SEG + EXTN; i++) {
        u64 n = U + i;
        int bit = (W.seg[i >> 6] >> (i & 63)) & 1;
        u32 d = numdiv(n);
        int g = (d % 3 == 0);
        marked += bit; good += g;
        if (g && !bit) { printf("SOUNDNESS FAILURE at n=%llu d=%u\n", (unsigned long long)n, d); exit(1); }
        if (bit && !g) spurious++;
    }
    printf("sieve sound on [%llu, +%llu): good=%llu marked=%llu spurious=%llu (density %.4f)\n",
           (unsigned long long)U, (unsigned long long)(SEG + EXTN), (unsigned long long)good,
           (unsigned long long)marked, (unsigned long long)spurious, (double)good / (SEG + EXTN));
}

/*
 * test_detect -- "a006558 testdetect": detect() vs a naive scan.
 *   40 random bitmaps of 4096 words with bit density 0.70..0.97 (dense, so runs of
 *   8..15 are frequent), each scanned for every K = 8..15; the candidate lists must
 *   match exactly.  Prints "detect ok" or exits(1) at the first mismatch.
 *   Side effect: changes the global K (single-threaded test mode only).
 */
static void test_detect(void) {
    worker_t W; memset(&W, 0, sizeof W);
    const u64 NW = 4096;
    u64 *s = calloc(NW + EXTW + 8, sizeof(u64));
    W.capcand = 1024; W.cand = malloc(W.capcand * sizeof(u64));
    u64 x = 88172645463325252ull;
    for (int trial = 0; trial < 40; trial++) {
        for (u64 w = 0; w < NW + EXTW; w++) {
            u64 v = 0;
            for (int b = 0; b < 64; b++) {
                x ^= x << 13; x ^= x >> 7; x ^= x << 17;
                if ((x % 1000) < (u64)(700 + 7 * trial)) v |= 1ull << b;
            }
            s[w] = v;
        }
        for (int k = 8; k <= 15; k++) {
            K = k; W.ncand = 0;
            detect(&W, s, NW, 0, 0, ~0ull);
            size_t c = 0;
            for (u64 i = 0; i < NW * 64; i++) {
                int ok = 1;
                for (int j = 0; j < k; j++) { u64 q = i + j; if (!((s[q >> 6] >> (q & 63)) & 1)) { ok = 0; break; } }
                if (ok) {
                    if (c >= W.ncand || W.cand[c] != i) { printf("DETECT MISMATCH k=%d i=%llu\n", k, (unsigned long long)i); exit(1); }
                    c++;
                }
            }
            if (c != W.ncand) { printf("DETECT EXTRA k=%d\n", k); exit(1); }
        }
    }
    printf("detect ok for K=8..15\n");
    free(s); free(W.cand);
}

/*
 * main -- parse the mode / arguments (see the header), build the tables, start
 * NTHREADS workers and wait for them.
 *   Search mode setup: base0 = LO rounded down to a unit boundary; nunits units cover
 *   [LO, HI); limit = the end of the last unit plus the lookahead; primes up to
 *   sqrt(limit); done_map from DONEFILE (resume) and EXTDONE; next_unit = UFROM.
 *   Exit status: 0 on completion (including "nothing left to do"); 1 on bad usage or
 *   K outside 8..15.  The final "done:" line reports elapsed time, the rate over the
 *   whole [LO, HI) (meaningful only for a full, fresh run), and candidate/run counts.
 *   failure modes: argument values are not validated beyond K (e.g. hi <= lo, huge
 *   unitbits or more than 256 threads are the caller's responsibility).
 */
int main(int argc, char **argv) {
    if (argc >= 2 && !strcmp(argv[1], "testdetect")) { test_detect(); return 0; }
    if (argc >= 2 && !strcmp(argv[1], "numdiv")) {          /* read n per line, print d(n) */
        gen_primes(5000); td_init();
        unsigned long long n;
        while (scanf("%llu", &n) == 1) printf("%u\n", numdiv(n));
        return 0;
    }
    if (argc < 3 || (argc < 4 && strcmp(argv[1], "test"))) {
        fprintf(stderr, "usage: %s K lo hi [threads] [unitbits] [donefile] [outfile] [extdone,files|-] [ufrom:uto|-]\n       %s test base\n", argv[0], argv[0]);
        return 1;
    }
    if (!strcmp(argv[1], "test")) {
        u64 base = strtoull(argv[2], NULL, 10);
        u64 lim = base + (1ull << 23);
        gen_primes(isqrt_u64(lim) + 2);
        td_init(); build_patterns(); build_classes(lim);
        selftest(base);
        return 0;
    }
    K = atoi(argv[1]);
    LO = strtoull(argv[2], NULL, 10);
    HI = strtoull(argv[3], NULL, 10);
    if (argc > 4) NTHREADS = atoi(argv[4]);
    if (argc > 5) UNITBITS = strtoull(argv[5], NULL, 10);
    if (argc > 6) DONEFILE = argv[6];
    if (argc > 7) OUTFILE = argv[7];
    if (argc > 8 && strcmp(argv[8], "-")) EXTDONE = argv[8];
    if (argc > 9 && strcmp(argv[9], "-")) { unsigned long long a, b; if (sscanf(argv[9], "%llu:%llu", &a, &b) == 2) { UFROM = a; UTO = b; } }
    if (getenv("A6_EXT_INTERVAL")) EXT_INTERVAL = atof(getenv("A6_EXT_INTERVAL"));
    if (K < 8 || K > 15) { fprintf(stderr, "K must be in [8,15]\n"); return 1; }
    if (getenv("A006558_CHECK")) g_check = 1;
    UNIT = 1ull << UNITBITS;
    base0 = LO & ~(UNIT - 1);
    nunits = (HI - base0 + UNIT - 1) / UNIT;
    u64 limit = base0 + nunits * UNIT + EXTN + 64;
    double t0 = now();
    gen_primes(isqrt_u64(limit) + 2);
    td_init(); build_patterns(); build_classes(limit);
    fprintf(stderr, "primes up to %llu: %zu (large from index %zu), direct classes %zu, extra %zu, init %.2fs\n",
            (unsigned long long)primes[nprimes - 1], nprimes, lp_begin, ndcls, nxcls, now() - t0);
    fprintf(stderr, "K=%d range [%llu, %llu) units=%llu of 2^%llu\n", K, (unsigned long long)LO, (unsigned long long)HI,
            (unsigned long long)nunits, (unsigned long long)UNITBITS);
    done_map = calloc(nunits, 1);
    if (DONEFILE) {
        FILE *f = fopen(DONEFILE, "r");
        if (f) { unsigned long long u; size_t c = 0; while (fscanf(f, "%llu", &u) == 1) if (u < nunits) { done_map[u] = 1; c++; } fclose(f); fprintf(stderr, "resuming: %zu units already done\n", c); }
    }
    if (OUTFILE) outf = fopen(OUTFILE, "a");
    units_todo = 0;
    for (u64 u = UFROM; u < nunits && u < UTO; u++) units_todo += !done_map[u];
    read_ext(); ext_units = 0;
    { u64 t = 0; for (u64 u = UFROM; u < nunits && u < UTO; u++) t += !done_map[u]; units_todo = t; }
    atomic_store(&next_unit, UFROM);
    while (prefix_done < nunits && done_map[prefix_done]) prefix_done++;
    if (outf) { fprintf(outf, "# K=%d LO=%llu HI=%llu UNITBITS=%llu units=%llu todo=%llu\n", K, (unsigned long long)LO,
                        (unsigned long long)HI, (unsigned long long)UNITBITS, (unsigned long long)nunits, (unsigned long long)units_todo); fflush(outf); }
    t_start = now();
    pthread_t th[256];
    for (int i = 0; i < NTHREADS; i++) pthread_create(&th[i], NULL, worker_main, NULL);
    for (int i = 0; i < NTHREADS; i++) pthread_join(th[i], NULL);
    double el = now() - t_start;
    if (g_check) fprintf(stderr, "CHECK: %llu bits compared, %llu mismatches\n",
                         (unsigned long long)atomic_load(&check_bits), (unsigned long long)atomic_load(&check_fail));
    fprintf(stderr, "done: %.2fs, %.3e integers/s, cands=%llu numdiv=%llu runs=%llu\n", el,
            (double)(HI - LO) / el, (unsigned long long)atomic_load(&stat_cands),
            (unsigned long long)atomic_load(&stat_numdiv), (unsigned long long)atomic_load(&stat_runs));
    return 0;
}
