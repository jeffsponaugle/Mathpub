/*
 * a330308.c -- compute and extend OEIS A330308 and its cross-references
 *              A174106, A174862 and A330309
 * ======================================================================
 *
 * For a prime p write
 *
 *     S1(p) = 2   + 3   + 5   + ... + p          (sum of the primes up to p)
 *     S2(p) = 2^2 + 3^2 + 5^2 + ... + p^2
 *     S3(p) = 2^3 + 3^3 + 5^3 + ... + p^3
 *     SP(p) = 2^2 + 3^3 + 5^5 + ... + p^p
 *
 * and let v(S) be the number of trailing decimal zeros of S, i.e. the largest n
 * with 10^n | S.  The four sequences ask for the first prime where v reaches n:
 *
 *     A174106  a(n) = smallest prime p with 10^n | S1(p)    5, 23, 35677, ...
 *     A174862  a(n) = smallest prime p with 10^n | S2(p)    907, 977, 977, ...
 *     A330308  a(n) = smallest prime p with 10^n | S3(p)    5, 233, 8783, ...
 *     A330309  a(n) = smallest prime p with 10^n | SP(p)    11, 751, 1129, ...
 *
 * Every a(n) is non-decreasing in n, and a prime p with v = d is a(n) candidate
 * for every n <= d.  The program scans all primes in increasing order and
 * reports, for each sequence, the first prime of every valuation.
 *
 * Terms known when this work started (Oct 15 2026): A174106 a(1..12) (Phil
 * Carmody, 2010), A174862 a(1..15) (Buhrow 2010; a(13..15) Jeff Sponaugle,
 * Oct 14 2026), A330308 a(1..12) (Buhrow 2010), A330309 a(1..11) (Greathouse
 * 2010, a(10..11) Giovanni Resta 2019).  Buhrow reported scanning S1, S2, S3 to
 * 10^14 in April 2010 (Mersenneforum thread 13181, post #64).
 *
 * USAGE
 * -----
 *   a330308 scan [START] END [-t T] [-c CHUNK] [-r R] [-S STATE] [-i SECS] [-q]
 *                            [-P 0|1] [-K ifma|scalar] [-L] [-X N]
 *       Exhaustive scan of the primes in [START, END] (START defaults to 0; with
 *       START > 0 and no checkpoint the sums below START are first computed in a
 *       totals-only pass, or with -L (needs -P 0) by lucy(START-1), which makes
 *       a scan of an interval independent of any earlier scan; with -S the
 *       Lucy-seeded run checkpoints as usual and resumes from the file).  Prints every new record (first prime of a valuation)
 *       as it is found, and with -r R also every prime with v >= R; then a table
 *       of a(n) for the four sequences.  -S FILE keeps a checkpoint (every SECS
 *       seconds, default 60, and on Ctrl-C); rerunning the same command resumes.
 *       -P 0 drops SP (A330309), which makes the scan about twice as fast.
 *       -K picks the p^p kernel (default: ifma when the CPU has AVX-512 IFMA).
 *       -X N re-checks the p^p of every N-th prime against the full-exponent
 *       reference (default 4096; -X 1 checks every prime, about 25x slower).
 *   a330308 totals A B [-t T] [-c CHUNK] [-S STATE] [-i SECS] [-q] [-P 0|1] [-K ...] [-X N]
 *       The four sums over the primes of [A, B] only, as residues ("T s R2 R5" lines),
 *       without per-prime tests: a sum up to X can be recomputed in independent pieces
 *       on several machines and added up (combine_totals.py).  Resumable with -S.
 *   a330308 lucy X [-t T]
 *       pi(X) and S1, S2, S3 at X modulo 10^18 by the Lucy-Hedgehog prime-sum
 *       algorithm (O(X^(3/4)) time, O(X^(1/2)) memory) -- an independent check of
 *       the scan's running sums and of any term it reports.
 *   a330308 direct P [-P 0|1]
 *       Plain single-threaded reference computation of all records up to P and
 *       of the four sums at P (different arithmetic from the scan).
 *   a330308 selftest [-t T]
 *   a330308 bench [-t T] [AT]
 *
 * Numbers may be written as decimal, 2^k, 10^k, 1e12, or X+Y / X-Y of those.
 * Results go to stdout, progress and diagnostics to stderr.  Exit status: 0
 * success, 1 fatal error (or failed selftest), 2 usage error.
 *
 * Build:  cc -O2 -std=gnu11 -pthread -I/opt/homebrew/include a330308.c \
 *            -L/opt/homebrew/lib -lprimesieve -lm -o a330308
 *
 * THEORY OF OPERATION
 * -------------------
 *
 * 1. Residues instead of sums.  10^n | S is decided by S mod 2^n and S mod 5^n,
 *    so the scan keeps every sum modulo 2^B and modulo 5^E and never forms S
 *    itself.  For S1, S2, S3: B = 64 (plain wrapping u64 arithmetic) and E = 27
 *    (5^27 < 2^63), so valuations up to 27 are exact.  For SP: B = 26 and
 *    E = 16, valuations up to 16 (a prime found with v = 16 has v >= 16).  The
 *    residue pair (r2, r5) of a sum is a sums_t entry; S mod 10^m for printing
 *    comes from it by the Chinese remainder theorem (crt10).
 *
 * 2. Making a sequential sum parallel (same pipeline as a252768.c).  [START, END]
 *    is cut into chunks; every prime belongs to the chunk that contains it, so a
 *    chunk's total T(i) = sum of f(q) over its primes depends on the chunk alone
 *    and the sum at the start of chunk i is the prefix O(i) = O(0) + T(0) + ... +
 *    T(i-1).  Each worker repeats:
 *      a) SIEVE (sieve_chunk): primesieve enumerates the chunk's primes; their
 *         gaps are stored one byte each, the exact offset power sums D_j are
 *         accumulated, p^p is computed in batches and stored, and the totals T
 *         are formed.
 *      b) HAND-OFF: under the scan mutex the worker waits until pub == i (O(i) is
 *         known as soon as chunk i-1 finished its SIEVE), copies O(i), publishes
 *         O(i+1) = O(i) + T(i) and pub = i + 1.  Chunk indices come from an atomic
 *         counter in increasing order, so the chain always advances.
 *      c) CHECK (check_chunk): with O(i) known the worker walks the stored gaps
 *         once more and tests the exact residues at every prime.  This runs fully
 *         in parallel.  The range is sieved once.
 *
 * 3. Offset power sums.  With q = lo + d (lo = chunk start, d < 2^32) the chunk
 *    keeps the exact integers D0 = #primes, D1 = sum d, D2 = sum d^2, D3 = sum d^3
 *    (D2, D3 in 128 bits).  Then sum q^k = sum_j C(k,j) lo^(k-j) D_j, so the
 *    chunk totals mod 2^64 and mod 5^27 cost a few multiplications per chunk
 *    instead of modular work per prime (dsum_to_res).  The check pass keeps the
 *    same D_j as running values and uses them to get the 5-adic residue at a
 *    prime on demand.
 *
 * 4. The check pass.  Per prime it updates the three 2-adic residues of S1, S2,
 *    S3 (two multiplications, three additions), the D_j, and the two residues
 *    of SP (from the stored p^p value).  A prime can only reach valuation t if
 *    the low t bits of the 2-adic residue are zero, which happens with
 *    probability 2^-t; only then is the 5-adic residue formed (from the D_j for
 *    S1..S3) and the exact valuation computed (check_candidate).  At the end of
 *    the chunk the running values must reproduce the totals of the SIEVE pass
 *    exactly -- a free consistency check of the whole bookkeeping.
 *
 * 5. Thresholds.  A prime matters for a(n) only if its valuation exceeds every
 *    valuation found before it.  vmax_cf[s] is the largest valuation found in
 *    the completed prefix (chunks below the completion frontier cf), so a chunk
 *    at or above cf needs to detect only v >= vmax_cf[s] + 1 (or v >= R with
 *    -r R).  Early in a scan the threshold is 1; after the first chunks it is
 *    around 9..13 and the 2-adic filter rejects almost every prime at once.
 *
 * 6. p^p.  For odd p, p^p mod 2^26 = p^(p mod 2^24) mod 2^26, and for p != 5,
 *    p^p mod 5^16 = p^(p mod 4*5^15) mod 5^16 (orders of the unit groups); for
 *    p = 2 and p = 5 the exponents are below the moduli, so the reduction
 *    changes nothing.  The SIEVE pass collects PPBATCH primes with their
 *    residues x5 = p mod 5^16 and e5 = p mod 4*5^15 (kept incrementally from the
 *    gaps) and calls a kernel:
 *      - ifma: AVX-512 IFMA, 8 lanes x 8 interleaved vectors.  Montgomery
 *        multiplication mod 5^16 with R = 2^52 (madd52lo/hi) in a subtractive
 *        form that needs no carry handling (4 IFMA + 1 subtraction), lazily
 *        reduced (values stay below 2N; 4N < 2^52 makes that safe), left-to-right 2-bit
 *        fixed windows with per-lane table selection by mask blends; the 2-adic
 *        part uses madd52lo, i.e. arithmetic mod 2^52 (vpmuludq on 26-bit values
 *        was tried: it competes for the same port and is slower).  About 11.6 ns
 *        per prime on one Sapphire Rapids core; the full scan with SP runs at
 *        1.0e10 numbers/s on 22 threads at 10^15, without SP at 1.76e10.
 *      - scalar: 64-bit Montgomery, plain binary powering (portable, 10x slower).
 *    The result is packed as (p^p mod 5^16) << 26 | (p^p mod 2^26) and stored per
 *    prime.  Every SPOT-th prime of every chunk (and the first and last) is
 *    recomputed with pp_reference (full exponent, mod 5^27 and 2^64) and must
 *    agree, so a kernel fault cannot go unnoticed.
 *
 * 7. Checkpoints.  A text state file holds the position lo (first integer not yet
 *    scanned), the residues at lo, the prime count below lo, and the first prime
 *    of each valuation found below lo.  It is written atomically every SECS
 *    seconds and after the workers stop; SIGINT/SIGTERM let chunks in flight
 *    finish so the final checkpoint is exact.
 *
 * 8. Independent checks.  `lucy X` computes pi(X) and S1, S2, S3 mod 2^64 and
 *    5^27 by the Lucy-Hedgehog recursion
 *        S_k(v, p) = S_k(v, p-1) - p^k (S_k(v/p, p-1) - S_k(p-1, p-1))
 *    over the O(sqrt X) values v = X/i, with no sieving of the range at all; it
 *    must agree with the scan at checkpoints and at every reported term.
 *    `direct P` is a single-threaded loop with sums mod 10^18 in 128-bit
 *    arithmetic and p^p from pp_reference; the selftest compares it with the scan.
 *
 * 9. Errors.  Anything that would make results untrustworthy -- bad arguments,
 *    allocation failure, a primesieve error, a chunk whose check pass does not
 *    reproduce its totals, a p^p spot check that disagrees, an unreadable state
 *    file -- calls die(), which prints "a330308: <message>" and exits with 1.
 *
 * SOURCE MAP
 * ----------
 *   generic helpers ....... timing, fatal errors, allocation, number parsing/printing
 *   sequences ............. names, residue precision, OEIS terms
 *   modular arithmetic .... mulmod, Montgomery, valuations, CRT, offset sums
 *   p^p ................... reference, scalar and IFMA kernels, kernel selection
 *   chunks ................ chunk_t, sieve_chunk
 *   scan state ............ worker_t, struct scan, check_chunk, worker_main
 *   checkpoints ........... state_t, write_state, read_state, checkpoint
 *   running a scan ........ print_status, scan_run, summary
 *   reference / Lucy ...... direct_run, lucy
 *   commands .............. cmd_scan, cmd_lucy, cmd_direct, cmd_selftest, cmd_bench, main
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <string.h>
#include <stdarg.h>
#include <ctype.h>
#include <math.h>
#include <signal.h>
#include <errno.h>
#include <pthread.h>
#include <stdatomic.h>
#include <unistd.h>
#include <time.h>
#include <inttypes.h>
#include <primesieve.h>
#if defined(__x86_64__)
#include <immintrin.h>
#define HAVE_X86 1
#endif

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t  u8;
typedef unsigned __int128 u128;

#define NSEQ     4        /* S1, S2, S3, SP */
#define VLIM     27       /* array bound for valuations (largest certifiable one) */
#define RING     4096     /* chunk bookkeeping ring; bounds how far threads may run ahead of cf */
#define PPBATCH  64       /* primes per p^p kernel call (8 lanes x 8 interleaved vectors) */
#define SPOT     4096     /* default: every SPOT-th prime's p^p is re-checked against pp_reference (-X) */
#define MAXCHUNK 4000000000ULL   /* chunk limit: offsets d < 2^32 keep D3 inside 128 bits */

#define M5      7450580596923828125ULL   /* 5^27: modulus of the 5-adic part of S1, S2, S3 */
#define PP_N5   152587890625ULL          /* 5^16: modulus of the 5-adic part of SP */
#define PP_E5   122070312500ULL          /* 4*5^15 = order of (Z/5^16)^*: exponents reduce mod this */
#define PP_B2   26                       /* SP is kept mod 2^26 ... */
#define PP_E2   24                       /* ... and p^p mod 2^26 = p^(p mod 2^24) for odd p */
#define PP_M2   ((1ULL << PP_B2) - 1)

/* configuration, set from the command line before any thread starts */
static int  g_report = 99;          /* -r: also record every prime with v >= this */
static bool g_pp     = true;        /* -P: track SP (A330309) */
static bool g_quiet  = false;       /* -q: no status line */
static u64  g_spot   = SPOT;        /* -X: p^p spot-check interval (1 = every prime) */
static bool stderr_tty;             /* stderr is a terminal: use \r-rewritten status lines */
static volatile sig_atomic_t g_stop = 0;   /* set by SIGINT/SIGTERM: workers take no new chunks */
static pthread_mutex_t out_mu = PTHREAD_MUTEX_INITIALIZER;   /* serialises stdout/stderr output */

/* ------------------------------------------------------------------ */
/* Generic helpers                                                     */
/* ------------------------------------------------------------------ */

/*
 * now -- monotonic clock for timings, rates and the ETA.
 * Returns: seconds since an arbitrary fixed point.
 */
static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + ts.tv_nsec * 1e-9;
}

/*
 * die -- report a fatal error ("a330308: <message>" on stderr) and exit(1).
 * Used for every condition after which the results could not be trusted.
 */
__attribute__((noreturn)) static void die(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    fputs(stderr_tty ? "\r\033[Ka330308: " : "a330308: ", stderr);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    exit(1);
}

/*
 * note -- print one diagnostic line on stderr without garbling the status line.
 * Thread-safe (out_mu); may be called from workers.
 */
static void note(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    pthread_mutex_lock(&out_mu);
    if (stderr_tty) fputs("\r\033[K", stderr);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    pthread_mutex_unlock(&out_mu);
    va_end(ap);
}

/* xmalloc / xcalloc / xrealloc -- allocation that cannot fail silently (die on OOM). */
static void *xmalloc(size_t n)
{
    void *p = malloc(n ? n : 1);
    if (!p) die("out of memory");
    return p;
}

static void *xcalloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz);
    if (!p) die("out of memory");
    return p;
}

static void *xrealloc(void *p, size_t n)
{
    p = realloc(p, n ? n : 1);
    if (!p) die("out of memory");
    return p;
}

/*
 * parse_dec -- parse exactly len decimal digits of s into *out.
 * Returns: false for an empty string, a non-digit, or a value beyond 128 bits.
 */
static bool parse_dec(const char *s, size_t len, u128 *out)
{
    u128 r = 0;
    if (len == 0) return false;
    for (size_t i = 0; i < len; i++) {
        if (s[i] < '0' || s[i] > '9') return false;
        unsigned dgt = (unsigned)(s[i] - '0');
        if (r > (((u128)0 - 1) - dgt) / 10) return false;
        r = r * 10 + dgt;
    }
    *out = r;
    return true;
}

/*
 * parse_u128 -- parse the number syntax accepted on the command line: decimal
 * ("123"), a power ("2^64", "10^12"), mantissa and exponent ("1e15", "2.5e10";
 * the result must be an integer), and X+Y or X-Y of those ("10^15+10^9").
 * Returns: true and *out on success, false on any syntax error or overflow.
 */
static bool parse_u128(const char *s, u128 *out)
{
    const char *pm = strpbrk(s, "+-");
    if (pm && pm != s) {
        char head[128];
        size_t hl = (size_t)(pm - s);
        u128 a, b;
        if (hl >= sizeof head) return false;
        memcpy(head, s, hl);
        head[hl] = 0;
        if (!parse_u128(head, &a) || !parse_u128(pm + 1, &b)) return false;
        if (*pm == '+') { if (a > ((u128)0 - 1) - b) return false; *out = a + b; }
        else            { if (b > a) return false; *out = a - b; }
        return true;
    }
    const char *caret = strchr(s, '^');
    const char *ee = strpbrk(s, "eE");
    if (caret) {
        u128 b, e, r = 1;
        if (!parse_dec(s, (size_t)(caret - s), &b)) return false;
        if (!parse_dec(caret + 1, strlen(caret + 1), &e) || e > 400) return false;
        for (unsigned i = 0; i < (unsigned)e; i++) {
            if (b != 0 && r > ((u128)0 - 1) / b) return false;
            r *= b;
        }
        *out = r;
        return true;
    }
    if (ee) {
        u128 m, e, frac = 0;
        const char *dot = memchr(s, '.', (size_t)(ee - s));
        if (dot) {
            size_t nfrac = (size_t)(ee - dot - 1);
            u128 ip = 0, fp = 0;
            if (dot != s && !parse_dec(s, (size_t)(dot - s), &ip)) return false;
            if (nfrac == 0 || nfrac > 30 || !parse_dec(dot + 1, nfrac, &fp)) return false;
            m = ip;
            for (size_t i = 0; i < nfrac; i++) {
                if (m > ((u128)0 - 1) / 10) return false;
                m *= 10;
            }
            if (m > ((u128)0 - 1) - fp) return false;
            m += fp;
            frac = nfrac;
        } else if (!parse_dec(s, (size_t)(ee - s), &m)) {
            return false;
        }
        if (!parse_dec(ee + 1, strlen(ee + 1), &e) || e > 40) return false;
        if (e < frac) return false;
        for (unsigned i = 0; i < (unsigned)(e - frac); i++) {
            if (m > ((u128)0 - 1) / 10) return false;
            m *= 10;
        }
        *out = m;
        return true;
    }
    return parse_dec(s, strlen(s), out);
}

/* arg_u64 -- parse_u128 restricted to 64 bits; fatal with a message naming `what`. */
static u64 arg_u64(const char *s, const char *what)
{
    u128 v;
    if (!parse_u128(s, &v) || v > UINT64_MAX) die("bad %s: '%s'", what, s);
    return (u64)v;
}

/* arg_int -- a plain decimal integer in [lo, hi]; fatal otherwise. */
static int arg_int(const char *s, const char *what, int lo, int hi)
{
    char *end;
    long v = strtol(s, &end, 10);
    if (*s == 0 || *end != 0 || v < lo || v > hi) die("bad %s: '%s' (allowed %d..%d)", what, s, lo, hi);
    return (int)v;
}

/* fmt_eng -- a count for the status line: plain below 10^6, else "4.52e+11".  buf: 32 bytes. */
static const char *fmt_eng(double v, char *buf)
{
    if (v < 1e6) sprintf(buf, "%.0f", v);
    else sprintf(buf, "%.3g", v);
    return buf;
}

/* fmt_hms -- a duration as HH:MM:SS, or "DdHHh" from 100 hours on.  buf: 32 bytes. */
static const char *fmt_hms(double s, char *buf)
{
    long t = s > 0 ? (long)(s + 0.5) : 0;
    if (t >= 360000L) sprintf(buf, "%ldd%02ldh", t / 86400, (t / 3600) % 24);
    else sprintf(buf, "%02ld:%02ld:%02ld", t / 3600, (t / 60) % 60, t % 60);
    return buf;
}

/* ------------------------------------------------------------------ */
/* The four sequences                                                  */
/* ------------------------------------------------------------------ */

enum { S1 = 0, S2 = 1, S3 = 2, SP = 3 };

static const u64 KNOWN_A174106[] = { 5, 23, 35677, 106853, 632501, 31190879, 58369153, 707712517,
    26219976521ULL, 87424229843ULL, 1642257355619ULL, 2962734127453ULL };
static const u64 KNOWN_A174862[] = { 907, 977, 977, 36643, 1067749, 17777197, 71622461, 2389799983ULL,
    31252968359ULL, 49460594569ULL, 1915014433303ULL, 4076200167673ULL, 372023681252023ULL,
    372023681252023ULL, 31808252495639657ULL };
static const u64 KNOWN_A330308[] = { 5, 233, 8783, 24763, 5828099, 9229931, 262707241, 7717488553ULL,
    34529828929ULL, 311995561321ULL, 549120448879ULL, 33777547344991ULL };
static const u64 KNOWN_A330309[] = { 11, 751, 1129, 361649, 361649, 12462809, 12462809, 1273183931,
    1273183931, 671946598957ULL, 1936133384597ULL };

/*
 * seq_t -- one sequence: OEIS number, the summand, the residue precision (bits of
 * the 2-adic part, exponent of the 5-adic part), the largest certifiable valuation
 * vmax = min(bits, exponent), and the a(n) listed in the OEIS (a(1) = known[0]).
 */
typedef struct {
    const char *id, *sum;
    int bits, e5, vmax;
    const u64 *known;
    int nknown;
} seq_t;

#define NK(a) ((int)(sizeof a / sizeof a[0]))
static const seq_t SEQ[NSEQ] = {
    { "A174106", "p",   64, 27, 27, KNOWN_A174106, NK(KNOWN_A174106) },
    { "A174862", "p^2", 64, 27, 27, KNOWN_A174862, NK(KNOWN_A174862) },
    { "A330308", "p^3", 64, 27, 27, KNOWN_A330308, NK(KNOWN_A330308) },
    { "A330309", "p^p", PP_B2, 16, 16, KNOWN_A330309, NK(KNOWN_A330309) },
};

/*
 * sums_t -- residues of the four sums: r2[s] = S mod 2^bits, r5[s] = S mod 5^e5
 * (bits/e5 from SEQ[s]).  For SP, r2 is kept reduced mod 2^26.
 */
typedef struct { u64 r2[NSEQ], r5[NSEQ]; } sums_t;

/* ------------------------------------------------------------------ */
/* Modular arithmetic                                                  */
/* ------------------------------------------------------------------ */

static inline u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static inline u64 addmod(u64 a, u64 b, u64 m) { u64 s = a + b; return s >= m ? s - m : s; }   /* m < 2^63 */
static inline u64 submod(u64 a, u64 b, u64 m) { return a >= b ? a - b : a + (m - b); }

/* pow5 -- 5^e for e <= 27. */
static u64 pow5(int e)
{
    u64 r = 1;
    while (e-- > 0) r *= 5;
    return r;
}

/* inv_odd64 -- a^-1 mod 2^64 for odd a (Newton: each round doubles the correct bits). */
static u64 inv_odd64(u64 a)
{
    u64 x = a;
    for (int i = 0; i < 6; i++) x *= 2 - a * x;
    return x;
}

/*
 * Montgomery arithmetic mod an odd n < 2^63 with R = 2^64: x is represented by
 * xR mod n; mont_mul(aR, bR) = abR.  ninv = -n^-1 mod 2^64, one = R mod n,
 * r2 = R^2 mod n (mont_mul(x, r2) converts x into the representation).
 */
typedef struct { u64 n, ninv, one, r2; } mont_t;

static void mont_init(mont_t *m, u64 n)
{
    m->n = n;
    m->ninv = (u64)0 - inv_odd64(n);
    m->one = (u64)(((u128)1 << 64) % n);
    m->r2 = mulmod(m->one, m->one, n);
}

/* mont_mul -- a*b*2^-64 mod n for a, b < n (t + m*n < 2^128 because n < 2^63). */
static inline u64 mont_mul(u64 a, u64 b, const mont_t *m)
{
    u128 t = (u128)a * b;
    u64 q = (u64)t * m->ninv;
    u64 r = (u64)((t + (u128)q * m->n) >> 64);
    return r >= m->n ? r - m->n : r;
}

static mont_t MT27;                 /* Montgomery constants for 5^27 */
static mont_t MT16;                 /* Montgomery constants for 5^16 (scalar p^p kernel) */

/*
 * val2 / val5 -- valuation of a residue, capped: a zero residue mod 2^bits (5^e)
 * means "at least bits (e)", which is reported as the cap.
 */
static int val2(u64 r, int bits)
{
    if (bits < 64) r &= ((u64)1 << bits) - 1;
    if (!r) return bits;
    int t = __builtin_ctzll(r);
    return t < bits ? t : bits;
}

static int val5(u64 r, int e)
{
    if (!r) return e;
    int v = 0;
    while (v < e && r % 5 == 0) { r /= 5; v++; }
    return v;
}

/* res_val -- the decimal valuation of sequence s's residue pair, capped at SEQ[s].vmax. */
static int res_val(int s, u64 r2, u64 r5)
{
    int a = val2(r2, SEQ[s].bits), b = val5(r5, SEQ[s].e5);
    int v = a < b ? a : b;
    return v < SEQ[s].vmax ? v : SEQ[s].vmax;
}

/*
 * crt10 -- x mod 10^m from a = x mod 2^m and b = x mod 5^m (m <= 19, a and b
 * reduced): x = b + 5^m * ((a - b) * 5^-m mod 2^m).
 */
static u64 crt10(u64 a, u64 b, int m)
{
    u64 p5 = pow5(m), mask = ((u64)1 << m) - 1;
    u64 t = ((a - b) * inv_odd64(p5)) & mask;
    return b + p5 * t;
}

/* res_dec -- S mod 10^m for sequence s (m = 18 for S1..S3, 16 for SP) from its residues. */
static u64 res_dec(int s, u64 r2, u64 r5, int *m)
{
    int mm = s == SP ? 16 : 18;
    *m = mm;
    return crt10(r2 & (((u64)1 << mm) - 1), r5 % pow5(mm), mm);
}

/*
 * dsum_t -- exact offset power sums of the primes q = lo + d of one chunk (or of a
 * prefix of it): n = count, d1 = sum d, d2 = sum d^2, d3 = sum d^3.  With d < 2^32
 * and n < 2^28: d1 < 2^60, d2 < 2^92, d3 < 2^124.
 */
typedef struct { u64 n, d1; u128 d2, d3; } dsum_t;

/*
 * dsum_res2 / dsum_res5 -- sum of q^k (k = 1..3) over those primes, mod 2^64 and
 * mod 5^27, as sum_j C(k,j) lo^(k-j) D_j.  Output index 0..2 = k-1.
 */
static void dsum_res2(u64 lo, const dsum_t *D, u64 r[3])
{
    u64 n = D->n, d1 = D->d1, d2 = (u64)D->d2, d3 = (u64)D->d3;
    u64 l = lo, l2 = l * l, l3 = l2 * l;
    r[0] = l * n + d1;
    r[1] = l2 * n + 2 * l * d1 + d2;
    r[2] = l3 * n + 3 * l2 * d1 + 3 * l * d2 + d3;
}

static void dsum_res5(u64 lo, const dsum_t *D, u64 r[3])
{
    u64 L = lo % M5, L2 = mulmod(L, L, M5), L3 = mulmod(L2, L, M5);
    u64 N = D->n % M5, E1 = D->d1 % M5, E2 = (u64)(D->d2 % M5), E3 = (u64)(D->d3 % M5);
    r[0] = addmod(mulmod(L, N, M5), E1, M5);
    r[1] = addmod(addmod(mulmod(L2, N, M5), mulmod(mulmod(2, L, M5), E1, M5), M5), E2, M5);
    r[2] = addmod(addmod(mulmod(L3, N, M5), mulmod(mulmod(3, L2, M5), E1, M5), M5),
                  addmod(mulmod(mulmod(3, L, M5), E2, M5), E3, M5), M5);
}

/* sums_add -- A += B for all four residue pairs (SP's 2-adic part reduced mod 2^26). */
static void sums_add(sums_t *A, const sums_t *B)
{
    for (int s = 0; s < NSEQ; s++) {
        A->r2[s] += B->r2[s];
        if (s == SP) {
            A->r2[s] &= PP_M2;
            A->r5[s] = addmod(A->r5[s], B->r5[s], PP_N5);
        } else {
            A->r5[s] = addmod(A->r5[s], B->r5[s], M5);
        }
    }
}

/* ------------------------------------------------------------------ */
/* p^p                                                                 */
/* ------------------------------------------------------------------ */

/*
 * pp_reference -- p^p mod 5^27 and mod 2^64 with the full exponent p (no reduction),
 * plain left-to-right binary powering: the yardstick for the fast kernels.
 */
static void pp_reference(u64 p, u64 *r5, u64 *r2)
{
    u64 x = mont_mul(p % M5, MT27.r2, &MT27), acc = MT27.one;
    u64 y = 1;
    for (int b = 63 - __builtin_clzll(p); b >= 0; b--) {
        acc = mont_mul(acc, acc, &MT27);
        y *= y;
        if ((p >> b) & 1) { acc = mont_mul(acc, x, &MT27); y *= p; }
    }
    *r5 = mont_mul(acc, 1, &MT27);
    *r2 = y;
}

/* pp_pack -- the packed per-prime value (p^p mod 5^16) << 26 | (p^p mod 2^26) from pp_reference. */
static u64 pp_pack_ref(u64 p)
{
    u64 r5, r2;
    pp_reference(p, &r5, &r2);
    return ((r5 % PP_N5) << PP_B2) | (r2 & PP_M2);
}

/*
 * A p^p kernel fills out[0..PPBATCH) with the packed values of p[i], given
 * x5[i] = p[i] mod 5^16 and e5[i] = p[i] mod 4*5^15.
 */
typedef void (*ppkern_t)(const u64 *p, const u64 *x5, const u64 *e5, u64 *out);

/*
 * pp_kernel_scalar -- portable kernel: Montgomery mod 5^16 (R = 2^64) with the
 * reduced exponent e5, and p^(p mod 2^24) in wrapping 64-bit arithmetic.
 */
static void pp_kernel_scalar(const u64 *p, const u64 *x5, const u64 *e5, u64 *out)
{
    for (int i = 0; i < PPBATCH; i++) {
        u64 e = e5[i], x = mont_mul(x5[i], MT16.r2, &MT16), acc = MT16.one;
        for (int b = 63 - __builtin_clzll(e | 1); b >= 0; b--) {
            acc = mont_mul(acc, acc, &MT16);
            if ((e >> b) & 1) acc = mont_mul(acc, x, &MT16);
        }
        u64 r5 = mont_mul(acc, 1, &MT16);
        u64 f = p[i] & (((u64)1 << PP_E2) - 1), y = 1, q = p[i];
        for (int b = PP_E2 - 1; b >= 0; b--) {
            y *= y;
            if ((f >> b) & 1) y *= q;
        }
        out[i] = (r5 << PP_B2) | (y & PP_M2);
    }
}

#ifdef HAVE_X86
/* IFMA constants for N = 5^16, R = 2^52: N^-1 mod 2^52, R mod N, R^2 mod N */
static u64 IF_NI, IF_R1, IF_R2;

static void ifma_init(void)
{
    IF_NI = inv_odd64(PP_N5) & (((u64)1 << 52) - 1);
    IF_R1 = (u64)(((u128)1 << 52) % PP_N5);
    IF_R2 = mulmod(IF_R1, IF_R1, PP_N5);
}

/*
 * mm52 -- 8-lane Montgomery product a*b*2^-52 mod N in subtractive form: with
 * lo = ab mod 2^52 and m = lo * N^-1 mod 2^52, mN mod 2^52 equals lo exactly, so
 * ab - mN = (hi(ab) - hi(mN)) * 2^52 with no carry or borrow, and
 *     t = N + hi(ab) - hi(mN)              (the "N +" rides in madd52hi's addend)
 * is a*b*2^-52 mod N, lazily reduced: for a, b < 2N, hi(ab) < 4N^2/2^52 and
 * hi(mN) < N give 0 < t < N + 4N^2/2^52 < 2N.  Four IFMA and one subtraction.
 */
__attribute__((target("avx512f,avx512ifma"), always_inline))
static inline __m512i mm52(__m512i a, __m512i b, __m512i N, __m512i Ni)
{
    const __m512i z = _mm512_setzero_si512();
    __m512i lo = _mm512_madd52lo_epu64(z, a, b);
    __m512i hi = _mm512_madd52hi_epu64(N, a, b);
    __m512i m  = _mm512_madd52lo_epu64(z, lo, Ni);
    return _mm512_sub_epi64(hi, _mm512_madd52hi_epu64(z, m, N));
}

/* sel4 -- per lane, T[digit] where digit = bits (b1 b0) of e at the two given masks. */
__attribute__((target("avx512f,avx512ifma"), always_inline))
static inline __m512i sel4(__m512i e, __m512i m0, __m512i m1, __m512i t0, __m512i t1, __m512i t2, __m512i t3)
{
    __mmask8 k0 = _mm512_test_epi64_mask(e, m0), k1 = _mm512_test_epi64_mask(e, m1);
    return _mm512_mask_blend_epi64(k1, _mm512_mask_blend_epi64(k0, t0, t1), _mm512_mask_blend_epi64(k0, t2, t3));
}

#define IG 8   /* interleaved vectors: IG * 8 = PPBATCH */

/*
 * pp_kernel_ifma -- AVX-512 IFMA kernel (see THEORY 6): 5-adic part by 2-bit fixed
 * windows over the bits of max(e5), 2-adic part by 12 windows over p mod 2^24 with
 * products mod 2^52 (madd52lo).
 */
__attribute__((target("avx512f,avx512ifma")))
static void pp_kernel_ifma(const u64 *p, const u64 *x5, const u64 *e5, u64 *out)
{
    const __m512i N = _mm512_set1_epi64((long long)PP_N5), Ni = _mm512_set1_epi64((long long)IF_NI);
    const __m512i one = _mm512_set1_epi64(1), R1 = _mm512_set1_epi64((long long)IF_R1);
    const __m512i R2 = _mm512_set1_epi64((long long)IF_R2), z = _mm512_setzero_si512();
    const __m512i m52 = _mm512_set1_epi64((long long)(((u64)1 << 52) - 1));
    const __m512i m26 = _mm512_set1_epi64((long long)PP_M2);
    u64 emax = 0;
    for (int i = 0; i < PPBATCH; i++) emax |= e5[i];
    int nw = (64 - __builtin_clzll(emax | 1) + 1) / 2;      /* 2-bit windows covering every e5 */

    __m512i T1[IG], T2[IG], T3[IG], acc[IG], E[IG];
    for (int g = 0; g < IG; g++) {
        E[g] = _mm512_loadu_si512((const void *)(e5 + 8 * g));
        T1[g] = mm52(_mm512_loadu_si512((const void *)(x5 + 8 * g)), R2, N, Ni);   /* xR */
        T2[g] = mm52(T1[g], T1[g], N, Ni);
        T3[g] = mm52(T2[g], T1[g], N, Ni);
    }
    {
        __m512i b0 = _mm512_set1_epi64(1LL << (2 * (nw - 1))), b1 = _mm512_set1_epi64(2LL << (2 * (nw - 1)));
        for (int g = 0; g < IG; g++) acc[g] = sel4(E[g], b0, b1, R1, T1[g], T2[g], T3[g]);
    }
    for (int w = nw - 2; w >= 0; w--) {
        __m512i b0 = _mm512_set1_epi64(1LL << (2 * w)), b1 = _mm512_set1_epi64(2LL << (2 * w));
        for (int g = 0; g < IG; g++) acc[g] = mm52(acc[g], acc[g], N, Ni);
        for (int g = 0; g < IG; g++) acc[g] = mm52(acc[g], acc[g], N, Ni);
        for (int g = 0; g < IG; g++) acc[g] = mm52(acc[g], sel4(E[g], b0, b1, R1, T1[g], T2[g], T3[g]), N, Ni);
    }
    for (int g = 0; g < IG; g++) {                           /* leave Montgomery form, reduce below N */
        __m512i t = mm52(acc[g], one, N, Ni);
        acc[g] = _mm512_min_epu64(t, _mm512_sub_epi64(t, N));
    }

    /* 2-adic part: p^(p mod 2^24) with products mod 2^52 (madd52lo), kept mod 2^26 */
    __m512i U1[IG], U2[IG], U3[IG], a2[IG], F[IG];
    {
        __m512i b0 = _mm512_set1_epi64(1LL << (PP_E2 - 2)), b1 = _mm512_set1_epi64(1LL << (PP_E2 - 1));
        for (int g = 0; g < IG; g++) {
            F[g] = _mm512_loadu_si512((const void *)(p + 8 * g));
            U1[g] = _mm512_and_si512(F[g], m52);
            U2[g] = _mm512_madd52lo_epu64(z, U1[g], U1[g]);
            U3[g] = _mm512_madd52lo_epu64(z, U2[g], U1[g]);
            a2[g] = sel4(F[g], b0, b1, one, U1[g], U2[g], U3[g]);
        }
    }
    for (int w = PP_E2 / 2 - 2; w >= 0; w--) {
        __m512i b0 = _mm512_set1_epi64(1LL << (2 * w)), b1 = _mm512_set1_epi64(2LL << (2 * w));
        for (int g = 0; g < IG; g++) {
            a2[g] = _mm512_madd52lo_epu64(z, a2[g], a2[g]);
            a2[g] = _mm512_madd52lo_epu64(z, a2[g], a2[g]);
            a2[g] = _mm512_madd52lo_epu64(z, a2[g], sel4(F[g], b0, b1, one, U1[g], U2[g], U3[g]));
        }
    }
    for (int g = 0; g < IG; g++)
        _mm512_storeu_si512((void *)(out + 8 * g),
                            _mm512_or_si512(_mm512_slli_epi64(acc[g], PP_B2), _mm512_and_si512(a2[g], m26)));
}
#endif

static ppkern_t g_ppk = pp_kernel_scalar;
static const char *g_ppk_name = "scalar";

/* ifma_available -- the CPU (and this build) can run pp_kernel_ifma. */
static bool ifma_available(void)
{
#ifdef HAVE_X86
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512ifma");
#else
    return false;
#endif
}

/* select_kernel -- "ifma", "scalar" or NULL (= best available).  Fatal if ifma is unavailable. */
static void select_kernel(const char *name)
{
    bool want_ifma = name ? !strcmp(name, "ifma") : ifma_available();
    if (name && strcmp(name, "ifma") && strcmp(name, "scalar")) die("unknown kernel '%s' (ifma or scalar)", name);
    if (want_ifma) {
#ifdef HAVE_X86
        if (!ifma_available()) die("this CPU has no AVX-512 IFMA");
        g_ppk = pp_kernel_ifma;
        g_ppk_name = "ifma";
        return;
#else
        die("the ifma kernel needs an x86-64 build");
#endif
    }
    g_ppk = pp_kernel_scalar;
    g_ppk_name = "scalar";
}

/* ------------------------------------------------------------------ */
/* Chunks                                                              */
/* ------------------------------------------------------------------ */

/*
 * chunk_t -- one chunk [lo, hi) after the SIEVE pass.
 *   gb[j] (j >= 1): gap from prime j-1 to prime j, halved; 255 = escape, the gap is
 *   then the next entry of esc[] (the gap 1 from 2 to 3, and gaps above 508).
 *   pp[j]: packed p^p value of prime j (only when g_pp).
 *   D: exact offset sums of all its primes; T: its totals of the four sums.
 */
typedef struct {
    u64 lo, hi, nprimes, p_first, p_last;
    u8  *gb;  size_t cap;              /* gb and pp both hold cap entries */
    u64 *pp;
    u32 *esc; size_t esc_n, esc_cap;
    dsum_t D;
    sums_t T;
} chunk_t;

/* chunk_grow -- make room for at least need primes. */
static void chunk_grow(chunk_t *c, size_t need)
{
    if (need <= c->cap) return;
    size_t cap = need + need / 4 + 65536;
    c->gb = xrealloc(c->gb, cap);
    if (g_pp) c->pp = xrealloc(c->pp, cap * sizeof(u64));
    c->cap = cap;
}

/*
 * pp_flush -- run the kernel on the batch (padding a short batch with copies of its
 * last prime), store the first n results at c->pp[at..at+n), add them to the totals.
 */
static void pp_flush(chunk_t *c, u64 *bp, u64 *bx, u64 *be, int n, size_t at, u64 *lo_sum, u128 *hi_sum)
{
    u64 out[PPBATCH];
    for (int i = n; i < PPBATCH; i++) { bp[i] = bp[n - 1]; bx[i] = bx[n - 1]; be[i] = be[n - 1]; }
    g_ppk(bp, bx, be, out);
    u64 ls = 0, hs = 0;
    for (int i = 0; i < n; i++) {
        c->pp[at + (size_t)i] = out[i];
        ls += out[i];
        hs += out[i] >> PP_B2;            /* n * 2^38 < 2^45: no overflow */
    }
    *lo_sum += ls;
    *hi_sum += hs;
}

/*
 * sieve_chunk -- step (a): enumerate the primes of [lo, hi), store their gaps and
 * p^p values, and form the chunk's exact offset sums and totals.
 * Inputs:  it = this worker's primesieve iterator; c = its chunk buffer; lo < hi,
 *          hi - lo <= MAXCHUNK.
 * Effect:  c is overwritten: nprimes, p_first, p_last, gb/esc, pp (when g_pp), D, T.
 *          (The p^p spot checks happen in check_chunk, which walks the primes anyway.)
 * Errors:  fatal on a primesieve error.
 */
static void sieve_chunk(primesieve_iterator *it, chunk_t *c, u64 lo, u64 hi)
{
    c->lo = lo; c->hi = hi;
    c->nprimes = 0; c->esc_n = 0; c->p_first = c->p_last = 0;
    memset(&c->D, 0, sizeof c->D);
    memset(&c->T, 0, sizeof c->T);

    double lnx = log((double)lo + (double)(hi - lo) * 0.5 + 3.0);
    chunk_grow(c, (size_t)((double)(hi - lo) / (lnx > 1.0 ? lnx : 1.0) * 1.1) + 1024);

    u64 bp[PPBATCH], bx[PPBATCH], be[PPBATCH];
    int nb = 0;
    u64 pp_lo = 0;
    u128 pp_hi = 0;
    u64 n = 0, prev = 0, x5 = 0, e5 = 0, D1 = 0;
    u128 D2 = 0, D3 = 0;

    primesieve_jump_to(it, lo, hi);
    u64 q = primesieve_next_prime(it);
    while (q < hi) {
        if (n == c->cap) chunk_grow(c, n + 1);
        if (n == 0) {
            c->p_first = q;
            x5 = q % PP_N5;
            e5 = q % PP_E5;
            c->gb[0] = 0;
        } else {
            u64 g = q - prev;
            if (!(g & 1) && g <= 508) {
                c->gb[n] = (u8)(g >> 1);
            } else {
                if (c->esc_n == c->esc_cap) {
                    c->esc_cap = c->esc_cap * 2 + 64;
                    c->esc = xrealloc(c->esc, c->esc_cap * sizeof(u32));
                }
                c->esc[c->esc_n++] = (u32)g;
                c->gb[n] = 255;
            }
            x5 += g; if (x5 >= PP_N5) x5 -= PP_N5;
            e5 += g; if (e5 >= PP_E5) e5 -= PP_E5;
        }
        u64 d = q - lo, d2 = d * d;
        D1 += d;
        D2 += d2;
        D3 += (u128)d2 * d;
        if (g_pp) {
            bp[nb] = q; bx[nb] = x5; be[nb] = e5;
            if (++nb == PPBATCH) {
                pp_flush(c, bp, bx, be, nb, n + 1 - PPBATCH, &pp_lo, &pp_hi);
                nb = 0;
            }
        }
        prev = q;
        n++;
        q = primesieve_next_prime(it);
    }
    if (it->is_error) die("primesieve error in [%" PRIu64 ", %" PRIu64 ")", lo, hi);
    if (g_pp && nb) pp_flush(c, bp, bx, be, nb, n - (u64)nb, &pp_lo, &pp_hi);

    c->nprimes = n;
    c->p_last = prev;
    c->D.n = n; c->D.d1 = D1; c->D.d2 = D2; c->D.d3 = D3;
    u64 r2[3], r5[3];
    dsum_res2(lo, &c->D, r2);
    dsum_res5(lo, &c->D, r5);
    for (int k = 0; k < 3; k++) { c->T.r2[k] = r2[k]; c->T.r5[k] = r5[k]; }
    if (g_pp && n) {
        c->T.r2[SP] = pp_lo & PP_M2;
        c->T.r5[SP] = (u64)(pp_hi % PP_N5);
    }
}

/* ------------------------------------------------------------------ */
/* Scan state shared by the worker threads                             */
/* ------------------------------------------------------------------ */

/* a recorded hit: prime p whose sum s has valuation v (with the residues there) */
typedef struct { u64 p; int s, v; u64 r2, r5; } hit_t;

/* rec_t -- ring record of a chunk: residues and prime count at its start (hand-off), max valuations (completion). */
typedef struct {
    u64    idx;                       /* chunk index the record belongs to (UINT64_MAX = empty) */
    u64    primes;                    /* number of primes below this chunk */
    sums_t O;                         /* residues at the chunk start */
    u8     vmax[NSEQ];                /* largest valuation found in the chunk */
} rec_t;

typedef struct scan scan_t;

/* worker_t -- everything private to one worker thread (result fields: current chunk only). */
typedef struct {
    int id;
    pthread_t th;
    scan_t *sc;
    primesieve_iterator it;
    chunk_t c;
    int thr[NSEQ];                    /* detection threshold of the current chunk */
    u64 best[NSEQ][VLIM + 1];         /* smallest p of exact valuation v in the chunk (0 = none) */
    int vmax[NSEQ];
    hit_t *hits; size_t nhits, hits_cap;
} worker_t;

/* struct scan -- one scan of [start, end]: parameters, pipeline state (under mu), merged results. */
struct scan {
    u64  origin;                      /* where the whole computation began (0 = exhaustive from 0) */
    u64  start, end;
    u64  chunk, nchunks;
    bool check;                       /* false: totals only (used to reach START > 0) */
    bool print_hits;
    bool verbose;
    int  report;                      /* record every prime with v >= report */
    sums_t O0;                        /* residues at start */
    u64  primes0;                     /* primes below start */
    /* runtime */
    atomic_uint_fast64_t next;
    atomic_int finished;
    pthread_mutex_t mu;
    pthread_cond_t cv;
    u64  pub;                         /* chunk whose start residues are in O */
    sums_t O;
    u64  primes_pub;                  /* primes below chunk pub */
    u64  cf;                          /* completion frontier */
    int  vmax_cf[NSEQ];               /* largest valuation found below cf (incl. preloaded records) */
    u8   done[RING];
    rec_t rec[RING];
    /* results */
    u64  best[NSEQ][VLIM + 1];
    u64  primes, chunks_done;
    hit_t *hits; size_t nhits, hits_cap;
    double t0, t1;
};

/*
 * report_hit -- one stdout line for a hit, e.g.
 *   "A330308  p = 33777547344991  v = 12  sum p^3 mod 10^18 = 134000000000000000"
 * with "  [beyond the OEIS terms]" when v exceeds the number of terms in the entry.
 * Hits come in chunk-completion order, not strictly increasing p; the summary
 * table is authoritative.
 */
static void report_hit(const hit_t *h)
{
    int m;
    u64 dec = res_dec(h->s, h->r2, h->r5, &m);
    pthread_mutex_lock(&out_mu);
    if (stderr_tty) fputs("\r\033[K", stderr);
    printf("%s  p = %" PRIu64 "  v %s %d  sum %s mod 10^%d = %0*" PRIu64 "%s\n", SEQ[h->s].id, h->p,
           h->v >= SEQ[h->s].vmax ? ">=" : "=", h->v, SEQ[h->s].sum, m, m, dec,
           h->v > SEQ[h->s].nknown ? "  [beyond the OEIS terms]" : "");
    fflush(stdout);
    pthread_mutex_unlock(&out_mu);
}

/*
 * add_hit -- record a hit of the current chunk in w: best[s][v], vmax, and the hits
 * list.  The list (printed, and merged into the scan) keeps only chunk-local records
 * (v above every earlier valuation of sum s in this chunk) unless v >= the -r
 * threshold: early in a scan the detection threshold is 1 and every tenth prime
 * would otherwise be listed.
 */
static void add_hit(worker_t *w, u64 p, int s, int v, u64 r2, u64 r5)
{
    bool rec = v > w->vmax[s];
    if (!w->best[s][v] || p < w->best[s][v]) w->best[s][v] = p;
    if (rec) w->vmax[s] = v;
    if (!rec && v < w->sc->report) return;
    if (w->nhits == w->hits_cap) {
        w->hits_cap = w->hits_cap * 2 + 64;
        w->hits = xrealloc(w->hits, w->hits_cap * sizeof(hit_t));
    }
    hit_t *h = &w->hits[w->nhits++];
    h->p = p; h->s = s; h->v = v; h->r2 = r2; h->r5 = r5;
}

/*
 * check_candidate -- a prime whose 2-adic residue passed the filter of at least one
 * sequence: form the 5-adic residues needed and record every sequence whose exact
 * valuation reaches its threshold.
 * Inputs:  w (thresholds in w->thr); p; O = residues at the chunk start; lo; D =
 *          offset sums up to and including p; s2 = 2-adic residues of S1, S2, S3 at
 *          p; sp2, sp5 = residues of SP at p.
 */
static void check_candidate(worker_t *w, u64 p, const sums_t *O, u64 lo, const dsum_t *D,
                            const u64 s2[3], u64 sp2, u64 sp5)
{
    bool need5 = false;
    for (int k = 0; k < 3; k++)
        if (val2(s2[k], 64) >= w->thr[k]) need5 = true;
    if (need5) {
        u64 r5[3];
        dsum_res5(lo, D, r5);
        for (int k = 0; k < 3; k++) {
            if (val2(s2[k], 64) < w->thr[k]) continue;
            u64 t5 = addmod(O->r5[k], r5[k], M5);
            int v = res_val(k, s2[k], t5);
            if (v >= w->thr[k]) add_hit(w, p, k, v, s2[k], t5);
        }
    }
    if (g_pp && val2(sp2, PP_B2) >= w->thr[SP]) {
        int v = res_val(SP, sp2, sp5);
        if (v >= w->thr[SP]) add_hit(w, p, SP, v, sp2 & PP_M2, sp5);
    }
}

/*
 * check_chunk -- step (c): replay the chunk's primes with the exact residues and
 * test every prime (THEORY 4).  Also spot-checks the stored p^p of the first, every
 * g_spot-th (-X) and the last prime against pp_reference (THEORY 6).
 * Inputs:  w (chunk c filled by sieve_chunk, thresholds set, results reset);
 *          O = residues at the chunk start.
 * Errors:  fatal when the replay does not reproduce the SIEVE pass's totals, or on a
 *          p^p spot-check mismatch.
 */
static void check_chunk(worker_t *w, const sums_t *O)
{
    const chunk_t *c = &w->c;
    const u64 lo = c->lo;
    const u64 m1 = ((u64)1 << w->thr[S1]) - 1, m2 = ((u64)1 << w->thr[S2]) - 1;
    const u64 m3 = ((u64)1 << w->thr[S3]) - 1, mp = g_pp ? ((u64)1 << w->thr[SP]) - 1 : 1;
    u64 s1 = O->r2[S1], s2 = O->r2[S2], s3 = O->r2[S3];
    u64 sp2 = g_pp ? O->r2[SP] : 1, sp5 = O->r5[SP];      /* without SP: sp2 & mp stays 1, never a candidate */
    u64 cnt = 0, D1 = 0;
    u128 D2 = 0, D3 = 0;
    u64 p = c->p_first;
    size_t ei = 0;
    const u8 *gb = c->gb;
    const u64 *pp = c->pp;
    u64 spot = 0;                     /* countdown to the next p^p spot check */

    for (u64 j = 0; j < c->nprimes; j++) {
        if (j) { u8 b = gb[j]; p += b != 255 ? 2 * (u64)b : c->esc[ei++]; }
        if (g_pp && (spot-- == 0 || j + 1 == c->nprimes)) {
            spot = g_spot - 1;
            if (pp[j] != pp_pack_ref(p))
                die("p^p kernel (%s) disagrees with the reference at p = %" PRIu64, g_ppk_name, p);
        }
        u64 d = p - lo, d2 = d * d;
        cnt++;
        D1 += d;
        D2 += d2;
        D3 += (u128)d2 * d;
        u64 q2 = p * p;
        s1 += p;
        s2 += q2;
        s3 += q2 * p;
        if (g_pp) {
            u64 v = pp[j];
            sp2 += v;
            sp5 += v >> PP_B2;
            if (sp5 >= PP_N5) sp5 -= PP_N5;
        }
        if (__builtin_expect(!(s1 & m1) | !(s2 & m2) | !(s3 & m3) | !(sp2 & mp), 0)) {
            dsum_t D = { cnt, D1, D2, D3 };
            u64 t2[3] = { s1, s2, s3 };
            check_candidate(w, p, O, lo, &D, t2, sp2 & PP_M2, sp5);
        }
    }

    /* the replay must reproduce the SIEVE pass exactly */
    if (cnt != c->D.n || D1 != c->D.d1 || D2 != c->D.d2 || D3 != c->D.d3 ||
        s1 - O->r2[S1] != c->T.r2[S1] || s2 - O->r2[S2] != c->T.r2[S2] || s3 - O->r2[S3] != c->T.r2[S3] ||
        (c->nprimes && p != c->p_last))
        die("check pass of chunk [%" PRIu64 ", %" PRIu64 ") does not reproduce its totals", c->lo, c->hi);
    if (g_pp && (((sp2 - O->r2[SP]) & PP_M2) != c->T.r2[SP] || sp5 != addmod(O->r5[SP], c->T.r5[SP], PP_N5)))
        die("check pass of chunk [%" PRIu64 ", %" PRIu64 ") does not reproduce its p^p totals", c->lo, c->hi);
}

/*
 * spot_check_chunk -- in a totals-only pass (no check_chunk), re-check the stored p^p of the
 * first, every g_spot-th and the last prime of the chunk against pp_reference.
 * Errors:  fatal on a mismatch.
 */
static void spot_check_chunk(const chunk_t *c)
{
    u64 p = c->p_first;
    size_t ei = 0;
    u64 spot = 0;
    for (u64 j = 0; j < c->nprimes; j++) {
        if (j) { u8 b = c->gb[j]; p += b != 255 ? 2 * (u64)b : c->esc[ei++]; }
        if (spot-- == 0 || j + 1 == c->nprimes) {
            spot = g_spot - 1;
            if (c->pp[j] != pp_pack_ref(p))
                die("p^p kernel (%s) disagrees with the reference at p = %" PRIu64, g_ppk_name, p);
        }
    }
    if (c->nprimes && p != c->p_last)
        die("gap replay of chunk [%" PRIu64 ", %" PRIu64 ") does not end at its last prime", c->lo, c->hi);
}

/*
 * worker_main -- body of each worker thread: take chunk indices in order, sieve,
 * hand off (ordered), check, then merge results and advance the frontier.
 */
static void *worker_main(void *arg)
{
    worker_t *w = arg;
    scan_t *sc = w->sc;
    chunk_t *c = &w->c;

    for (;;) {
        if (g_stop) break;
        u64 i = atomic_fetch_add(&sc->next, 1);
        if (i >= sc->nchunks) break;

        pthread_mutex_lock(&sc->mu);
        while (i >= sc->cf + RING) pthread_cond_wait(&sc->cv, &sc->mu);
        pthread_mutex_unlock(&sc->mu);

        u64 lo = sc->start + i * sc->chunk;
        u64 hi = (i + 1 == sc->nchunks) ? sc->end + 1 : lo + sc->chunk;
        sieve_chunk(&w->it, c, lo, hi);

        /* step (b): ordered hand-off */
        sums_t O;
        pthread_mutex_lock(&sc->mu);
        while (sc->pub != i) pthread_cond_wait(&sc->cv, &sc->mu);
        O = sc->O;
        rec_t *r = &sc->rec[i % RING];
        r->idx = i;
        r->primes = sc->primes_pub;
        r->O = O;
        memset(r->vmax, 0, sizeof r->vmax);
        sums_add(&sc->O, &c->T);
        sc->primes_pub += c->nprimes;
        sc->pub = i + 1;
        for (int s = 0; s < NSEQ; s++) {
            int t = sc->vmax_cf[s] + 1;
            if (sc->report < t) t = sc->report;
            if (t < 1) t = 1;
            if (t > SEQ[s].vmax) t = SEQ[s].vmax;
            w->thr[s] = t;
        }
        pthread_cond_broadcast(&sc->cv);
        pthread_mutex_unlock(&sc->mu);

        /* step (c): check */
        w->nhits = 0;
        memset(w->best, 0, sizeof w->best);
        memset(w->vmax, 0, sizeof w->vmax);
        if (sc->check) check_chunk(w, &O);
        else if (g_pp) spot_check_chunk(c);

        /* completion */
        pthread_mutex_lock(&sc->mu);
        for (int s = 0; s < NSEQ; s++) r->vmax[s] = (u8)w->vmax[s];
        sc->done[i % RING] = 1;
        while (sc->cf < sc->nchunks && sc->done[sc->cf % RING]) {
            rec_t *rc = &sc->rec[sc->cf % RING];
            for (int s = 0; s < NSEQ; s++) if (rc->vmax[s] > sc->vmax_cf[s]) sc->vmax_cf[s] = rc->vmax[s];
            sc->done[sc->cf % RING] = 0;
            sc->cf++;
        }
        sc->primes += c->nprimes;
        sc->chunks_done++;
        for (int s = 0; s < NSEQ; s++)
            for (int v = 1; v <= VLIM; v++)
                if (w->best[s][v] && (!sc->best[s][v] || w->best[s][v] < sc->best[s][v])) sc->best[s][v] = w->best[s][v];
        if (w->nhits) {
            if (sc->nhits + w->nhits > sc->hits_cap) {
                sc->hits_cap = (sc->nhits + w->nhits) * 2 + 256;
                sc->hits = xrealloc(sc->hits, sc->hits_cap * sizeof(hit_t));
            }
            memcpy(sc->hits + sc->nhits, w->hits, w->nhits * sizeof(hit_t));
            sc->nhits += w->nhits;
        }
        /* print a hit unless a smaller prime already known has a valuation at least as large
           (always when v >= -r); hits stay in sc->hits either way */
        size_t nshow = 0;
        for (size_t h = 0; h < w->nhits; h++) {
            const hit_t *x = &w->hits[h];
            bool show = x->v >= sc->report;
            if (!show) {
                show = true;
                for (int v = x->v; v <= VLIM; v++)
                    if (sc->best[x->s][v] && sc->best[x->s][v] < x->p) show = false;
            }
            if (show) w->hits[nshow++] = *x;
        }
        pthread_cond_broadcast(&sc->cv);
        pthread_mutex_unlock(&sc->mu);

        if (sc->print_hits)
            for (size_t h = 0; h < nshow; h++) report_hit(&w->hits[h]);
    }
    atomic_fetch_add(&sc->finished, 1);
    return NULL;
}

/* ------------------------------------------------------------------ */
/* Checkpoint files                                                    */
/* ------------------------------------------------------------------ */

/*
 * state_t -- contents of a checkpoint file.  Text format, one item per line:
 *     A330308-state 1           magic and format version
 *     pp 0|1                    whether SP (A330309) is tracked
 *     origin X / end X          where the computation began / END of the writing run
 *     lo X                      first integer not yet scanned
 *     primes N                  number of primes below lo
 *     O s R2 R5                 residues of sum s at lo (s = 0..3)
 *     best s v P                first prime with valuation exactly v of sum s below lo
 */
typedef struct {
    int pp;
    u64 origin, end, lo, primes;
    sums_t O;
    u64 best[NSEQ][VLIM + 1];
} state_t;

/* write_state -- write path.tmp and rename it over path (a crash leaves the old file). */
static void write_state(const char *path, const state_t *st)
{
    char tmp[4096];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) { note("warning: cannot write %s: %s", tmp, strerror(errno)); return; }
    fprintf(f, "A330308-state 1\npp %d\norigin %" PRIu64 "\nend %" PRIu64 "\nlo %" PRIu64 "\nprimes %" PRIu64 "\n",
            st->pp, st->origin, st->end, st->lo, st->primes);
    for (int s = 0; s < NSEQ; s++) fprintf(f, "O %d %" PRIu64 " %" PRIu64 "\n", s, st->O.r2[s], st->O.r5[s]);
    for (int s = 0; s < NSEQ; s++)
        for (int v = 1; v <= VLIM; v++)
            if (st->best[s][v]) fprintf(f, "best %d %d %" PRIu64 "\n", s, v, st->best[s][v]);
    if (fclose(f) != 0 || rename(tmp, path) != 0)
        note("warning: cannot finish writing %s: %s", path, strerror(errno));
}

/*
 * read_state -- read a checkpoint.  Returns false if the file does not exist.
 * Errors: fatal if it exists but is not a valid state file.
 */
static bool read_state(const char *path, state_t *st)
{
    FILE *f = fopen(path, "r");
    if (!f) return false;
    memset(st, 0, sizeof *st);
    st->pp = -1;
    char line[512];
    int ver = 0;
    if (!fgets(line, sizeof line, f) || sscanf(line, "A330308-state %d", &ver) != 1 || ver != 1)
        die("%s is not an a330308 state file", path);
    while (fgets(line, sizeof line, f)) {
        char key[32], v1[64], v2[64], v3[64];
        int n = sscanf(line, "%31s %63s %63s %63s", key, v1, v2, v3);
        u128 v;
        if (n < 2) continue;
        if (!strcmp(key, "pp")) st->pp = atoi(v1);
        else if (!strcmp(key, "origin")) { if (!parse_u128(v1, &v)) die("bad state"); st->origin = (u64)v; }
        else if (!strcmp(key, "end"))    { if (!parse_u128(v1, &v)) die("bad state"); st->end = (u64)v; }
        else if (!strcmp(key, "lo"))     { if (!parse_u128(v1, &v)) die("bad state"); st->lo = (u64)v; }
        else if (!strcmp(key, "primes")) { if (!parse_u128(v1, &v)) die("bad state"); st->primes = (u64)v; }
        else if (!strcmp(key, "O") && n >= 4) {
            int s = atoi(v1);
            u128 a, b;
            if (s < 0 || s >= NSEQ || !parse_u128(v2, &a) || !parse_u128(v3, &b) || a > UINT64_MAX || b > UINT64_MAX)
                die("bad O line in %s", path);
            st->O.r2[s] = (u64)a; st->O.r5[s] = (u64)b;
        } else if (!strcmp(key, "best") && n >= 4) {
            int s = atoi(v1), d = atoi(v2);
            if (s < 0 || s >= NSEQ || d < 1 || d > VLIM || !parse_u128(v3, &v)) die("bad best line in %s", path);
            st->best[s][d] = (u64)v;
        }
    }
    fclose(f);
    if (st->pp != 0 && st->pp != 1) die("bad pp line in %s", path);
    return true;
}

/*
 * checkpoint -- write the state at the completion frontier (see a252768.c for the
 * four cases; a round is skipped if chunk cf started but has not been handed off).
 */
static void checkpoint(scan_t *sc, const char *path)
{
    state_t st;
    memset(&st, 0, sizeof st);
    bool ok = true;
    pthread_mutex_lock(&sc->mu);
    u64 cf = sc->cf;
    if (cf >= sc->nchunks) {
        st.lo = sc->end + 1; st.O = sc->O; st.primes = sc->primes_pub;
    } else if (cf == 0) {
        st.lo = sc->start; st.O = sc->O0; st.primes = sc->primes0;
    } else if (sc->rec[cf % RING].idx == cf) {
        st.lo = sc->start + cf * sc->chunk; st.O = sc->rec[cf % RING].O; st.primes = sc->rec[cf % RING].primes;
    } else if (sc->pub == cf) {
        st.lo = sc->start + cf * sc->chunk; st.O = sc->O; st.primes = sc->primes_pub;
    } else {
        ok = false;
    }
    if (ok) {
        st.pp = g_pp ? 1 : 0;
        st.origin = sc->origin;
        st.end = sc->end;
        for (int s = 0; s < NSEQ; s++)
            for (int v = 1; v <= VLIM; v++)
                if (sc->best[s][v] && sc->best[s][v] < st.lo) st.best[s][v] = sc->best[s][v];
    }
    pthread_mutex_unlock(&sc->mu);
    if (ok) write_state(path, &st);
}

/* ------------------------------------------------------------------ */
/* Running a scan                                                      */
/* ------------------------------------------------------------------ */

/* print_status -- one status line on stderr (rewritten in place on a terminal). */
static void print_status(scan_t *sc, double t, bool final)
{
    pthread_mutex_lock(&sc->mu);
    u64 cf = sc->cf;
    u64 lo = cf >= sc->nchunks ? sc->end + 1 : sc->start + cf * sc->chunk;
    u64 primes = sc->primes;
    int vm[NSEQ];
    for (int s = 0; s < NSEQ; s++) vm[s] = sc->vmax_cf[s];
    pthread_mutex_unlock(&sc->mu);

    double done = (double)(lo - sc->start), total = (double)(sc->end - sc->start) + 1.0;
    double el = t - sc->t0, rate = el > 0 ? done / el : 0, eta = rate > 0 ? (total - done) / rate : 0;
    char b1[32], b2[32], b3[32], b4[32], b5[32];
    pthread_mutex_lock(&out_mu);
    if (stderr_tty) fputs("\r\033[K", stderr);
    fprintf(stderr, "[%s] %5.1f%% at %s  %s/s  ETA %s", fmt_hms(el, b1), 100.0 * done / total,
            fmt_eng((double)lo, b2), fmt_eng(rate, b3), fmt_hms(eta, b4));
    if (sc->check) {
        fprintf(stderr, "  primes %s  vmax %d/%d/%d", fmt_eng((double)primes, b5), vm[0], vm[1], vm[2]);
        if (g_pp) fprintf(stderr, "/%d", vm[3]);
    } else {
        fprintf(stderr, "  (sums only)");
    }
    if (!stderr_tty || final) fputc('\n', stderr);
    fflush(stderr);
    pthread_mutex_unlock(&out_mu);
}

/*
 * scan_run -- execute a scan: start the workers, monitor them (status line,
 * checkpoints), join them.  On return sc->O holds the residues at the end of the
 * scanned prefix and best/hits/primes the results.
 */
static void scan_run(scan_t *sc, int nthreads, const char *statefile, double ckpt_secs)
{
    if (sc->end >= primesieve_get_max_stop()) die("END too large for primesieve");
    if (nthreads < 1) nthreads = 1;
    u64 range = sc->end >= sc->start ? sc->end - sc->start + 1 : 0;
    if (!sc->chunk) {
        u64 c = range / ((u64)nthreads * 32);
        if (c < 1000000) c = 1000000;
        if (c > 500000000) c = 500000000;
        sc->chunk = c;
    }
    if (sc->chunk > MAXCHUNK) die("chunk size above %" PRIu64, (u64)MAXCHUNK);
    sc->nchunks = range ? (range + sc->chunk - 1) / sc->chunk : 0;

    atomic_store(&sc->next, 0);
    atomic_store(&sc->finished, 0);
    pthread_mutex_init(&sc->mu, NULL);
    pthread_cond_init(&sc->cv, NULL);
    sc->pub = 0;
    sc->cf = 0;
    sc->O = sc->O0;
    sc->primes_pub = sc->primes0;
    for (int s = 0; s < NSEQ; s++) {
        sc->vmax_cf[s] = 0;
        for (int v = 1; v <= VLIM; v++) if (sc->best[s][v] && v > sc->vmax_cf[s]) sc->vmax_cf[s] = v;
    }
    memset(sc->done, 0, sizeof sc->done);
    for (int i = 0; i < RING; i++) sc->rec[i].idx = UINT64_MAX;
    sc->primes = sc->chunks_done = 0;
    sc->nhits = 0;
    sc->t0 = now();

    worker_t *ws = xcalloc((size_t)nthreads, sizeof(worker_t));
    for (int i = 0; i < nthreads; i++) {
        ws[i].id = i;
        ws[i].sc = sc;
        primesieve_init(&ws[i].it);
        if (pthread_create(&ws[i].th, NULL, worker_main, &ws[i]) != 0) die("pthread_create failed");
    }

    double last_status = sc->t0, last_ckpt = sc->t0;
    while (atomic_load(&sc->finished) < nthreads) {
        usleep(100000);
        double t = now();
        if (sc->verbose && ((stderr_tty && t - last_status >= 0.5) || (!stderr_tty && t - last_status >= 60))) {
            print_status(sc, t, false);
            last_status = t;
        }
        if (statefile && t - last_ckpt >= ckpt_secs) {
            checkpoint(sc, statefile);
            last_ckpt = t;
        }
    }
    for (int i = 0; i < nthreads; i++) {
        pthread_join(ws[i].th, NULL);
        primesieve_free_iterator(&ws[i].it);
        free(ws[i].c.gb);
        free(ws[i].c.pp);
        free(ws[i].c.esc);
        free(ws[i].hits);
    }
    free(ws);
    sc->t1 = now();
    if (sc->verbose) print_status(sc, sc->t1, true);
    if (statefile) checkpoint(sc, statefile);
}

static scan_t *scan_new(void)
{
    scan_t *sc = xcalloc(1, sizeof *sc);
    sc->report = g_report;
    return sc;
}

static void scan_free(scan_t *sc)
{
    free(sc->hits);
    free(sc);
}

/* a_from_best -- a(n) = min over v >= n of best[v] (0 if none). */
static u64 a_from_best(const u64 best[VLIM + 1], int n)
{
    u64 a = 0;
    for (int v = n; v <= VLIM; v++)
        if (best[v] && (!a || best[v] < a)) a = best[v];
    return a;
}

static int cmp_hit(const void *x, const void *y)
{
    const hit_t *a = x, *b = y;
    if (a->p != b->p) return a->p < b->p ? -1 : 1;
    return a->s - b->s;
}

/*
 * print_table -- a(n) of every sequence from a best[][] table, marked against the
 * OEIS ("= OEIS", "** DIFFERS FROM OEIS **", "NEW"), then the bound for the first
 * missing n.  from_zero: the data cover every prime up to `to`, so a missing a(n)
 * means a(n) > to.
 */
static void print_table(const u64 best[NSEQ][VLIM + 1], u64 to, bool from_zero, bool with_pp)
{
    for (int s = 0; s < NSEQ; s++) {
        if (s == SP && !with_pp) continue;
        printf("# %s (sum of %s):%s\n", SEQ[s].id, SEQ[s].sum,
               from_zero ? "" : " first prime of each valuation in the scanned range (not a(n))");
        for (int n = 1; n <= SEQ[s].vmax; n++) {
            u64 a = a_from_best(best[s], n);
            if (!from_zero) {
                if (!a) break;
                printf("  v >= %d: %" PRIu64 "\n", n, a);
                continue;
            }
            if (!a) {
                printf("  a(%d) > %" PRIu64 "\n", n, to);
                break;
            }
            const char *tag;
            if (n <= SEQ[s].nknown) tag = a == SEQ[s].known[n - 1] ? "   (= OEIS)" : "   ** DIFFERS FROM OEIS **";
            else tag = "   NEW";
            printf("  a(%d) = %" PRIu64 "%s\n", n, a, tag);
            if (n == SEQ[s].vmax) printf("  a(%d) and beyond: valuation above the tracked precision\n", n + 1);
        }
    }
}

/* print_summary -- the final report after a scan. */
static void print_summary(scan_t *sc, bool from_zero)
{
    char b1[32];
    double secs = sc->t1 - sc->t0;
    u64 to = g_stop ? sc->start + sc->cf * sc->chunk - 1 : sc->end;
    printf("# scanned [%" PRIu64 ", %" PRIu64 "]%s in %.1f s (%s numbers/s): %" PRIu64 " primes in range, "
           "%" PRIu64 " primes up to %" PRIu64 "\n",
           sc->start, to, g_stop ? " (interrupted)" : "", secs,
           fmt_eng((double)(to - sc->start + 1) / (secs > 0 ? secs : 1), b1), sc->primes,
           sc->primes0 + sc->primes, to);
    for (int s = 0; s < NSEQ; s++) {
        if (s == SP && !g_pp) continue;
        int m;
        u64 dec = res_dec(s, sc->O.r2[s], sc->O.r5[s], &m);
        printf("# sum of %s up to %" PRIu64 ": mod 10^%d = %0*" PRIu64 "  (mod 2^%d = %" PRIu64 ", mod 5^%d = %" PRIu64 ")\n",
               SEQ[s].sum, to, m, m, dec, SEQ[s].bits, sc->O.r2[s], SEQ[s].e5, sc->O.r5[s]);
    }
    print_table((const u64 (*)[VLIM + 1])sc->best, to, from_zero, g_pp);
    if (!g_pp) {
        bool any = false;
        for (int v = 1; v <= VLIM; v++) if (sc->best[SP][v]) any = true;
        if (any) {
            printf("# A330309 (sum of p^p): not tracked in this run; records carried over from the checkpoint:\n");
            for (int n = 1; n <= SEQ[SP].vmax; n++) {
                u64 a = a_from_best(sc->best[SP], n);
                if (!a) break;
                printf("  a(%d) = %" PRIu64 "\n", n, a);
            }
        }
    }
    if (sc->report <= VLIM && sc->nhits) {
        size_t n = 0;
        for (size_t i = 0; i < sc->nhits; i++) if (sc->hits[i].v >= sc->report) n++;
        if (n <= 5000) {
            qsort(sc->hits, sc->nhits, sizeof(hit_t), cmp_hit);
            printf("# all %zu primes with v >= %d in [%" PRIu64 ", %" PRIu64 "], increasing:\n", n, sc->report, sc->start, to);
            for (size_t i = 0; i < sc->nhits; i++)
                if (sc->hits[i].v >= sc->report)
                    printf("#   %s %" PRIu64 " v=%d\n", SEQ[sc->hits[i].s].id, sc->hits[i].p, sc->hits[i].v);
        }
    }
    fflush(stdout);
}

/* ------------------------------------------------------------------ */
/* Direct reference computation                                        */
/* ------------------------------------------------------------------ */

/*
 * direct_run -- all records up to P by a plain single-threaded loop: S1, S2, S3 mod
 * 10^18 with 128-bit remainders, SP mod 10^16 from pp_reference and crt10.  Nothing
 * is shared with the scan except primesieve, pp_reference and crt10.
 * Outputs: best[s][v] = first prime with exactly v trailing zeros (capped at 18 /
 * 16) among primes beating every earlier valuation; cnt[s][v] (if not NULL) = number
 * of primes with exactly v trailing zeros; dec[s] = the sums at P.
 * Returns: the number of primes <= P.
 */
static u64 direct_run(u64 P, bool with_pp, u64 best[NSEQ][VLIM + 1], u64 dec[NSEQ], u64 cnt[NSEQ][VLIM + 1])
{
    const u64 T18 = 1000000000000000000ULL, T16 = 10000000000000000ULL;
    u64 a1 = 0, a2 = 0, a3 = 0, ap = 0, n = 0;
    memset(best, 0, sizeof(u64) * NSEQ * (VLIM + 1));
    if (cnt) memset(cnt, 0, sizeof(u64) * NSEQ * (VLIM + 1));
    int rec[NSEQ] = { 0, 0, 0, 0 };
    primesieve_iterator it;
    primesieve_init(&it);
    primesieve_jump_to(&it, 0, P);
    u64 p;
    while ((p = primesieve_next_prime(&it)) <= P) {
        n++;
        u64 q = p % T18, q2 = (u64)((u128)q * q % T18), q3 = (u64)((u128)q2 * q % T18);
        a1 = (a1 + q) % T18;
        a2 = (a2 + q2) % T18;
        a3 = (a3 + q3) % T18;
        u64 vals[NSEQ] = { a1, a2, a3, 0 };
        int ns = 3;
        if (with_pp) {
            u64 r5, r2;
            pp_reference(p, &r5, &r2);
            u64 t = crt10(r2 & ((1ULL << 16) - 1), r5 % pow5(16), 16);
            ap = (ap + t) % T16;
            vals[SP] = ap;
            ns = 4;
        }
        for (int s = 0; s < ns; s++) {
            u64 x = vals[s];
            int cap = s == SP ? 16 : 18, v = 0;
            if (!x) v = cap;
            else while (x % 10 == 0) { x /= 10; v++; }
            if (v > rec[s]) { best[s][v] = p; rec[s] = v; }
            if (cnt && v) cnt[s][v]++;
        }
    }
    if (it.is_error) die("primesieve error");
    primesieve_free_iterator(&it);
    dec[S1] = a1; dec[S2] = a2; dec[S3] = a3; dec[SP] = ap;
    return n;
}

/* ------------------------------------------------------------------ */
/* Lucy-Hedgehog prime sums                                            */
/* ------------------------------------------------------------------ */

/* isqrt64 -- floor(sqrt(x)). */
static u64 isqrt64(u64 x)
{
    u64 r = (u64)sqrt((double)x);
    while (r * r > x) r--;
    while ((r + 1) * (r + 1) <= x) r++;
    return r;
}

/*
 * faul -- sum_{n=1}^{v} n^k (k = 0..3) reduced mod m, or mod 2^64 when m == 0.
 * The divisions of Faulhaber's formulas are exact and done before any reduction.
 */
static u64 faul(u64 v, int k, u64 m)
{
    u128 r;
    if (k == 0) {
        r = v;
    } else if (k == 1 || k == 3) {
        u128 t = (u128)v * (v + 1) / 2;
        if (k == 1) r = t;
        else {
            u64 tm = m ? (u64)(t % m) : (u64)t;
            return m ? mulmod(tm, tm, m) : tm * tm;
        }
    } else {
        u64 a = v, b = v + 1;
        u128 c = (u128)2 * v + 1;
        if (a % 2 == 0) a /= 2; else b /= 2;
        if (a % 3 == 0) a /= 3; else if (b % 3 == 0) b /= 3; else c /= 3;
        if (!m) return a * b * (u64)c;
        return mulmod(mulmod(a % m, b % m, m), (u64)(c % m), m);
    }
    return m ? (u64)(r % m) : (u64)r;
}

/*
 * lucy_task_t -- one of the seven independent recursions: the prime count (k = 0,
 * exact), or sum p^k mod 2^64 (mod5 = false) or mod 5^27 (mod5 = true, values in
 * Montgomery form), k = 1..3.
 */
typedef struct {
    u64 X, r;
    int k;
    bool mod5;
    const u64 *primes; size_t nprimes;    /* primes <= r */
    u64 result;
    pthread_t th;
} lucy_task_t;

/*
 * lucy_worker -- run one recursion over the values v = X/i (large[i], i <= r) and
 * v <= r (small[v]):  S(v) -= p^k (S(v/p) - S(p-1)) for every prime p <= r and every
 * v >= p^2, large values in increasing i and small values in decreasing v so that
 * every right-hand side still holds its value from the previous prime.
 */
static void *lucy_worker(void *arg)
{
    lucy_task_t *t = arg;
    const u64 X = t->X, r = t->r;
    const int k = t->k;
    const bool m5 = t->mod5;
    u64 *small = xmalloc((r + 1) * sizeof(u64)), *large = xmalloc((r + 1) * sizeof(u64));
    /* initial values: sum_{n=2}^{v} n^k */
    for (u64 v = 1; v <= r; v++) {
        u64 a = k == 0 ? v - 1 : (m5 ? submod(faul(v, k, M5), 1, M5) : faul(v, k, 0) - 1);
        small[v] = m5 ? mont_mul(a, MT27.r2, &MT27) : a;
    }
    for (u64 i = 1; i <= r; i++) {
        u64 v = X / i;
        u64 a = k == 0 ? v - 1 : (m5 ? submod(faul(v, k, M5), 1, M5) : faul(v, k, 0) - 1);
        large[i] = m5 ? mont_mul(a, MT27.r2, &MT27) : a;
    }
    for (size_t pi = 0; pi < t->nprimes; pi++) {
        const u64 p = t->primes[pi];
        const u64 p2 = p * p;
        if (p2 > X) break;
        const u64 sp = small[p - 1];
        u64 pk;                                      /* p^k in the arithmetic of this task */
        if (k == 0) pk = 1;
        else if (!m5) { pk = p; for (int j = 1; j < k; j++) pk *= p; }
        else { u64 x = mulmod(p, 1, M5), y = x; for (int j = 1; j < k; j++) y = mulmod(y, x, M5); pk = mont_mul(y, MT27.r2, &MT27); }
        const double inv = 1.0 / (double)p;
        u64 imax = X / p2;
        if (imax > r) imax = r;
        for (u64 i = 1; i <= imax; i++) {
            u64 ip = i * p, w;
            if (ip <= r) w = large[ip];
            else {
                u64 vi = X / ip;
                w = small[vi];
            }
            if (k == 0) large[i] -= w - sp;
            else if (!m5) large[i] -= pk * (w - sp);
            else large[i] = submod(large[i], mont_mul(pk, submod(w, sp, M5), &MT27), M5);
        }
        for (u64 v = r; v >= p2; v--) {
            u64 q = (u64)((double)v * inv);
            while (q * p > v) q--;
            while ((q + 1) * p <= v) q++;
            u64 w = small[q];
            if (k == 0) small[v] -= w - sp;
            else if (!m5) small[v] -= pk * (w - sp);
            else small[v] = submod(small[v], mont_mul(pk, submod(w, sp, M5), &MT27), M5);
        }
    }
    t->result = m5 ? mont_mul(large[1], 1, &MT27) : large[1];
    free(small);
    free(large);
    return NULL;
}

/*
 * lucy -- pi(X) and S1, S2, S3 at X (mod 2^64 and mod 5^27), seven recursions in
 * parallel threads.  Memory: 14 arrays of sqrt(X) words.
 */
static void lucy(u64 X, u64 *pi, sums_t *S)
{
    if (X < 4) die("lucy needs X >= 4");
    u64 r = isqrt64(X);
    size_t np = 0;
    u64 *primes = primesieve_generate_primes(2, r, &np, UINT64_PRIMES);
    if (!primes) die("primesieve_generate_primes failed");
    lucy_task_t t[7];
    for (int j = 0; j < 7; j++) {
        t[j].X = X; t[j].r = r; t[j].primes = primes; t[j].nprimes = np;
        t[j].k = j == 0 ? 0 : (j - 1) % 3 + 1;
        t[j].mod5 = j >= 4;
        if (pthread_create(&t[j].th, NULL, lucy_worker, &t[j]) != 0) die("pthread_create failed");
    }
    for (int j = 0; j < 7; j++) pthread_join(t[j].th, NULL);
    primesieve_free(primes);
    memset(S, 0, sizeof *S);
    *pi = t[0].result;
    for (int k = 0; k < 3; k++) { S->r2[k] = t[1 + k].result; S->r5[k] = t[4 + k].result; }
}

/* ------------------------------------------------------------------ */
/* Commands                                                            */
/* ------------------------------------------------------------------ */

static void usage(void)
{
    fprintf(stderr,
        "usage: a330308 scan [START] END [-t T] [-c CHUNK] [-r R] [-S STATE] [-i SECS] [-q] [-P 0|1] [-K ifma|scalar] [-L] [-X N]\n"
        "       a330308 lucy X\n"
        "       a330308 totals A B [-t T] [-c CHUNK] [-S STATE] [-i SECS] [-q] [-P 0|1] [-K ifma|scalar] [-X N]\n"
        "       a330308 direct P [-P 0|1]\n"
        "       a330308 selftest [-t T]\n"
        "       a330308 bench [-t T] [AT]\n"
        "Numbers: 123, 2^64, 10^15, 1e12, X+Y, X-Y.\n");
    exit(2);
}

/* on_signal -- SIGINT/SIGTERM: stop taking chunks (SA_RESETHAND: a second signal kills). */
static void on_signal(int s)
{
    (void)s;
    g_stop = 1;
}

static int default_threads(void)
{
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 4;
}

/*
 * cmd_scan -- the `scan` command: parse, resume from -S if it exists (else reach
 * START by a totals-only pass), run, print the summary.
 */
static int cmd_scan(int argc, char **argv)
{
    u64 pos[2] = { 0, 0 };
    int npos = 0, threads = 0;
    u64 chunk = 0;
    const char *statefile = NULL, *kern = NULL;
    double ckpt = 60;
    bool seed_lucy = false;

    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "-t") && i + 1 < argc) threads = arg_int(argv[++i], "thread count", 1, 1024);
        else if (!strcmp(a, "-c") && i + 1 < argc) chunk = arg_u64(argv[++i], "chunk size");
        else if (!strcmp(a, "-r") && i + 1 < argc) g_report = arg_int(argv[++i], "report valuation", 1, 99);
        else if (!strcmp(a, "-S") && i + 1 < argc) statefile = argv[++i];
        else if (!strcmp(a, "-i") && i + 1 < argc) ckpt = atof(argv[++i]);
        else if (!strcmp(a, "-P") && i + 1 < argc) g_pp = arg_int(argv[++i], "-P", 0, 1) == 1;
        else if (!strcmp(a, "-K") && i + 1 < argc) kern = argv[++i];
        else if (!strcmp(a, "-q")) g_quiet = true;
        else if (!strcmp(a, "-L")) seed_lucy = true;
        else if (!strcmp(a, "-X") && i + 1 < argc) { g_spot = arg_u64(argv[++i], "spot-check interval"); if (!g_spot) g_spot = 1; }
        else if (a[0] == '-' && !isdigit((unsigned char)a[1])) die("unknown option '%s'", a);
        else if (npos < 2) pos[npos++] = arg_u64(a, "bound");
        else usage();
    }
    if (npos == 0) usage();
    if (seed_lucy && (npos != 2 || pos[0] < 5)) die("-L needs START >= 5");
    if (seed_lucy && g_pp) die("-L cannot seed the sum of p^p: add -P 0");
    if (chunk && chunk < 1000) die("chunk size too small");
    if (ckpt < 1) ckpt = 1;
    if (threads <= 0) threads = default_threads();
    select_kernel(kern);

    u64 start = npos == 2 ? pos[0] : 0, end = pos[npos - 1], origin = start;
    scan_t *sc = scan_new();
    state_t st;

    if (statefile && read_state(statefile, &st)) {
        if (seed_lucy) note("note: -L ignored, resuming from %s", statefile);
        if (st.pp == 0 && g_pp) die("%s was written with -P 0: the sum of p^p cannot be resumed", statefile);
        if (st.pp == 1 && !g_pp)
            note("note: %s tracks the sum of p^p; with -P 0 it is dropped from %" PRIu64 " on (its records below stay)",
                 statefile, st.lo);
        if (npos == 2 && pos[0] != st.lo)
            note("note: START %" PRIu64 " ignored, resuming from checkpoint at %" PRIu64, pos[0], st.lo);
        if (end < st.lo) {
            if (end + 1 == st.lo) { note("%s: scan up to %" PRIu64 " already complete", statefile, end); return 0; }
            die("END %" PRIu64 " is below the checkpoint position %" PRIu64, end, st.lo);
        }
        start = st.lo;
        origin = st.origin;
        sc->O0 = st.O;
        memcpy(sc->best, st.best, sizeof sc->best);
        sc->primes0 = st.primes;
        note("resuming from %s at %" PRIu64 " (%" PRIu64 " primes done)", statefile, start, st.primes);
    } else if (seed_lucy) {
        /* independent start: the sums below START from the Lucy-Hedgehog recursion */
        u64 pi;
        sums_t L;
        if (!g_quiet) fprintf(stderr, "lucy %" PRIu64 " for the sums below START ...\n", start - 1);
        lucy(start - 1, &pi, &L);
        sc->O0 = L;
        sc->primes0 = pi;
        printf("# seeded from lucy(%" PRIu64 "): pi = %" PRIu64 "\n", start - 1, pi);
    } else if (start > 0) {
        scan_t *pre = scan_new();
        pre->origin = 0; pre->start = 0; pre->end = start - 1;
        pre->check = false; pre->verbose = !g_quiet; pre->print_hits = false;
        pre->chunk = chunk;
        if (!g_quiet) fprintf(stderr, "computing the sums below %" PRIu64 " ...\n", start);
        scan_run(pre, threads, NULL, 0);
        if (g_stop) die("interrupted");
        sc->O0 = pre->O;
        sc->primes0 = pre->primes_pub;
        scan_free(pre);
    }

    sc->origin = origin;
    sc->start = start;
    sc->end = end;
    sc->chunk = chunk;
    sc->check = true;
    sc->verbose = !g_quiet;
    sc->print_hits = true;

    char b1[32];
    printf("# a330308 scan [%" PRIu64 ", %" PRIu64 "]  threads %d  chunk %s  sums S1 S2 S3%s  kernel %s  report %s\n",
           start, end, threads, chunk ? fmt_eng((double)chunk, b1) : "auto", g_pp ? " SP" : "", g_pp ? g_ppk_name : "-",
           g_report <= 27 ? "all v >= R" : "records");
    if (origin != start) printf("# resumed: computation began at %" PRIu64 "\n", origin);
    fflush(stdout);

    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sa.sa_flags = SA_RESETHAND;
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGTERM, &sa, NULL);

    scan_run(sc, threads, statefile, ckpt);
    print_summary(sc, origin == 0);
    scan_free(sc);
    return 0;
}

/*
 * cmd_totals -- the `totals` command: the four sums over the primes of [A, B] only
 * (totals-only pipeline, no per-prime tests), so that one sum up to some X can be
 * recomputed independently in pieces on several machines and added up.
 * Usage:   totals A B [-t T] [-c CHUNK] [-S STATE] [-i SECS] [-q] [-P 0|1] [-K ifma|scalar] [-X N]
 * Output:  "T s R2 R5" lines (residues of sum s over the range, s = 0..3, moduli as in SEQ)
 *          and "primes N"; with -S the run checkpoints and resumes (the file's origin must be A).
 */
static int cmd_totals(int argc, char **argv)
{
    u64 pos[2] = { 0, 0 };
    int npos = 0, threads = 0;
    u64 chunk = 0;
    const char *statefile = NULL, *kern = NULL;
    double ckpt = 60;
    for (int i = 0; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "-t") && i + 1 < argc) threads = arg_int(argv[++i], "thread count", 1, 1024);
        else if (!strcmp(a, "-c") && i + 1 < argc) chunk = arg_u64(argv[++i], "chunk size");
        else if (!strcmp(a, "-S") && i + 1 < argc) statefile = argv[++i];
        else if (!strcmp(a, "-i") && i + 1 < argc) ckpt = atof(argv[++i]);
        else if (!strcmp(a, "-P") && i + 1 < argc) g_pp = arg_int(argv[++i], "-P", 0, 1) == 1;
        else if (!strcmp(a, "-K") && i + 1 < argc) kern = argv[++i];
        else if (!strcmp(a, "-X") && i + 1 < argc) { g_spot = arg_u64(argv[++i], "spot-check interval"); if (!g_spot) g_spot = 1; }
        else if (!strcmp(a, "-q")) g_quiet = true;
        else if (a[0] == '-' && !isdigit((unsigned char)a[1])) die("unknown option '%s'", a);
        else if (npos < 2) pos[npos++] = arg_u64(a, "bound");
        else usage();
    }
    if (npos != 2 || pos[1] < pos[0]) usage();
    if (chunk && chunk < 1000) die("chunk size too small");
    if (ckpt < 1) ckpt = 1;
    if (threads <= 0) threads = default_threads();
    select_kernel(kern);

    u64 A = pos[0], B = pos[1], start = A;
    scan_t *sc = scan_new();
    state_t st;
    if (statefile && read_state(statefile, &st)) {
        if (st.origin != A) die("%s belongs to a range starting at %" PRIu64, statefile, st.origin);
        if (st.pp != (g_pp ? 1 : 0)) die("%s was written with -P %d", statefile, st.pp);
        if (B + 1 < st.lo) die("END %" PRIu64 " is below the checkpoint position %" PRIu64, B, st.lo);
        start = st.lo;
        sc->O0 = st.O;
        sc->primes0 = st.primes;
        note("resuming from %s at %" PRIu64 " (%" PRIu64 " primes done)", statefile, start, st.primes);
    }
    sc->origin = A; sc->start = start; sc->end = B; sc->chunk = chunk;
    sc->check = false; sc->verbose = !g_quiet; sc->print_hits = false;
    printf("# a330308 totals [%" PRIu64 ", %" PRIu64 "]  threads %d  sums S1 S2 S3%s  kernel %s  spot-check every %" PRIu64 "\n",
           A, B, threads, g_pp ? " SP" : "", g_pp ? g_ppk_name : "-", g_spot);
    fflush(stdout);

    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sa.sa_flags = SA_RESETHAND;
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGTERM, &sa, NULL);

    if (start <= B) scan_run(sc, threads, statefile, ckpt);
    else sc->O = sc->O0, sc->primes_pub = sc->primes0;
    if (g_stop) {
        printf("# interrupted: resume with the same command and -S\n");
        return 1;
    }
    printf("# totals [%" PRIu64 ", %" PRIu64 "] complete in %.1f s\n", A, B, sc->t1 - sc->t0);
    printf("primes %" PRIu64 "\n", sc->primes_pub);
    for (int s = 0; s < NSEQ; s++) {
        if (s == SP && !g_pp) continue;
        printf("T %d %" PRIu64 " %" PRIu64 "\n", s, sc->O.r2[s], sc->O.r5[s]);
    }
    fflush(stdout);
    scan_free(sc);
    return 0;
}

/* print_lucy -- the Lucy results in the same format as the scan summary. */
static void print_lucy(u64 X, u64 pi, const sums_t *S)
{
    printf("# lucy %" PRIu64 ": pi = %" PRIu64 "\n", X, pi);
    for (int s = 0; s < 3; s++) {
        int m;
        u64 dec = res_dec(s, S->r2[s], S->r5[s], &m);
        printf("# sum of %s up to %" PRIu64 ": mod 10^%d = %0*" PRIu64 "  (mod 2^64 = %" PRIu64 ", mod 5^27 = %" PRIu64 ")  v = %d\n",
               SEQ[s].sum, X, m, m, dec, S->r2[s], S->r5[s], res_val(s, S->r2[s], S->r5[s]));
    }
}

static int cmd_lucy(int argc, char **argv)
{
    if (argc < 1) usage();
    u64 X = arg_u64(argv[0], "X");
    double t0 = now();
    u64 pi;
    sums_t S;
    lucy(X, &pi, &S);
    print_lucy(X, pi, &S);
    printf("# %.1f s\n", now() - t0);
    return 0;
}

static int cmd_direct(int argc, char **argv)
{
    if (argc < 1) usage();
    u64 P = arg_u64(argv[0], "P");
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-P") && i + 1 < argc) g_pp = arg_int(argv[++i], "-P", 0, 1) == 1;
        else usage();
    }
    u64 best[NSEQ][VLIM + 1], dec[NSEQ], cnt[NSEQ][VLIM + 1];
    double t0 = now();
    u64 n = direct_run(P, g_pp, best, dec, cnt);
    printf("# direct %" PRIu64 ": %" PRIu64 " primes, %.1f s\n", P, n, now() - t0);
    printf("# primes with exactly v trailing zeros (v = 1, 2, ...), and the ratio count(v)/count(v+1):\n");
    for (int s = 0; s < NSEQ; s++) {
        if (s == SP && !g_pp) continue;
        printf("#   %s:", SEQ[s].id);
        for (int v = 1; v <= 12 && cnt[s][v]; v++) printf(" %" PRIu64, cnt[s][v]);
        printf("   ratios:");
        for (int v = 1; v <= 8 && cnt[s][v + 1]; v++) printf(" %.2f", (double)cnt[s][v] / (double)cnt[s][v + 1]);
        printf("\n");
    }
    for (int s = 0; s < NSEQ; s++) {
        if (s == SP && !g_pp) continue;
        printf("# sum of %s up to %" PRIu64 ": mod 10^%d = %0*" PRIu64 "\n", SEQ[s].sum, P, s == SP ? 16 : 18,
               s == SP ? 16 : 18, dec[s]);
    }
    print_table((const u64 (*)[VLIM + 1])best, P, true, g_pp);
    return 0;
}

/* ------------------------------------------------------------------ */
/* Selftest                                                            */
/* ------------------------------------------------------------------ */

static int g_fail = 0;

static void expect(bool ok, const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    printf("%s ", ok ? "  ok  " : "  FAIL");
    vprintf(fmt, ap);
    printf("\n");
    va_end(ap);
    if (!ok) g_fail++;
}

/* run_scan_quiet -- a scan of [0, end] with the given chunk size, no output; returns it. */
static scan_t *run_scan_quiet(u64 end, u64 chunk, int threads, int report)
{
    scan_t *sc = scan_new();
    sc->report = report;
    sc->origin = 0; sc->start = 0; sc->end = end; sc->chunk = chunk;
    sc->check = true; sc->verbose = false; sc->print_hits = false;
    scan_run(sc, threads, NULL, 0);
    return sc;
}

/*
 * cmd_selftest -- arithmetic, kernels, the reference path against the OEIS, the scan
 * against the reference path (records and sums), chunk-size independence, resume,
 * and Lucy against both.
 */
static int cmd_selftest(int argc, char **argv)
{
    int threads = default_threads();
    for (int i = 0; i < argc; i++) {
        if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = arg_int(argv[++i], "thread count", 1, 1024);
        else usage();
    }
    double t0 = now();

    printf("# arithmetic\n");
    {
        bool ok = true;
        for (u64 x = 0; x < 200000; x += 7) {
            u64 y = x * 1000003 + 12345;
            u64 a = y & ((1ULL << 18) - 1), b = y % pow5(18);
            if (crt10(a, b, 18) != y % 1000000000000000000ULL) ok = false;
        }
        expect(ok, "crt10 reconstructs x mod 10^18");
        ok = true;
        for (u64 x = 1; x < 100000; x += 3) {
            u64 a = x * 2654435761ULL % M5, b = (x * 40503ULL + 7) % M5;
            u64 am = mont_mul(a, MT27.r2, &MT27), bm = mont_mul(b, MT27.r2, &MT27);
            if (mont_mul(mont_mul(am, bm, &MT27), 1, &MT27) != mulmod(a, b, M5)) ok = false;
        }
        expect(ok, "Montgomery multiplication mod 5^27");
        ok = true;
        for (u64 v = 1; v < 3000; v += 1) {
            u128 s[4] = { 0, 0, 0, 0 };
            for (u64 n = 1; n <= v; n++) { s[0] += 1; s[1] += n; s[2] += (u128)n * n; s[3] += (u128)n * n * n; }
            for (int k = 0; k < 4; k++)
                if (faul(v, k, 0) != (u64)s[k] || faul(v, k, M5) != (u64)(s[k] % M5)) ok = false;
            if (v > 200) v += 97;
        }
        /* large v: f(v) - f(v-1) must be v^k (with f exact for small v this proves f by induction) */
        for (u64 v = 999999999999989ULL; v < 4000000000000000000ULL; v = v * 3 + 7)
            for (int k = 1; k <= 3; k++) {
                u64 vk2 = v, vk5 = v % M5;
                for (int j = 1; j < k; j++) { vk2 *= v; vk5 = mulmod(vk5, v % M5, M5); }
                if (faul(v, k, 0) - faul(v - 1, k, 0) != vk2) ok = false;
                if (submod(faul(v, k, M5), faul(v - 1, k, M5), M5) != vk5) ok = false;
            }
        expect(ok, "Faulhaber sums mod 2^64 and mod 5^27");
        ok = res_val(S1, 0, 0) == 27 && res_val(SP, 0, 0) == 16 && res_val(S2, 1000, 1000) == 3 &&
             res_val(S3, 8, 125 * 4) == 3 && res_val(SP, (u64)1 << 30, 5) == 1;
        expect(ok, "valuations of residue pairs");
    }

    printf("# p^p kernels (current: %s)\n", g_ppk_name);
    {
        u64 ps[PPBATCH * 4];
        int n = 0;
        u64 smallp[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53 };
        for (int i = 0; i < 16; i++) ps[n++] = smallp[i];
        const u64 starts[] = { 1000000007ULL, 122070312500ULL - 1000, 1000000000000ULL, (1ULL << 52) - 1000,
                               1000000000000000ULL, 10000000000000000ULL, 1000000000000000000ULL, 18000000000000000000ULL };
        for (int j = 0; j < 8; j++) {
            primesieve_iterator it;
            primesieve_init(&it);
            primesieve_jump_to(&it, starts[j], starts[j] + 100000);
            for (int i = 0; i < (j == 7 ? 8 : 30); i++) ps[n++] = primesieve_next_prime(&it);
            primesieve_free_iterator(&it);
        }
        while (n % PPBATCH) { ps[n] = ps[n - 1]; n++; }
        u64 x5[PPBATCH * 4], e5[PPBATCH * 4], o1[PPBATCH * 4], o2[PPBATCH * 4];
        for (int i = 0; i < n; i++) { x5[i] = ps[i] % PP_N5; e5[i] = ps[i] % PP_E5; }
        bool ok_s = true, ok_i = true;
        for (int b = 0; b < n; b += PPBATCH) pp_kernel_scalar(ps + b, x5 + b, e5 + b, o1 + b);
        for (int i = 0; i < n; i++) if (o1[i] != pp_pack_ref(ps[i])) ok_s = false;
        expect(ok_s, "scalar kernel = reference on %d primes (2 .. 1.8e19)", n);
#ifdef HAVE_X86
        if (ifma_available()) {
            for (int b = 0; b < n; b += PPBATCH) pp_kernel_ifma(ps + b, x5 + b, e5 + b, o2 + b);
            for (int i = 0; i < n; i++) if (o2[i] != o1[i]) ok_i = false;
            expect(ok_i, "IFMA kernel = scalar kernel on the same primes");
        } else printf("  (no AVX-512 IFMA on this CPU: IFMA kernel not tested)\n");
#else
        (void)o2; (void)ok_i;
        printf("  (not an x86-64 build: IFMA kernel not tested)\n");
#endif
        u64 r5, r2;
        pp_reference(5, &r5, &r2);
        expect(r5 == 3125 && r2 == 3125, "reference 5^5 = 3125");
        pp_reference(11, &r5, &r2);
        expect(r2 == 285311670611ULL && r5 == 285311670611ULL % M5, "reference 11^11 = 285311670611");
    }

    const u64 DL = 2500000000ULL;     /* reference range: includes A174862 a(8) = 2389799983 */
    u64 dbest[NSEQ][VLIM + 1], ddec[NSEQ], dcnt[NSEQ][VLIM + 1];
    printf("# reference path to %" PRIu64 " (single thread)\n", DL);
    double td = now();
    u64 dn = direct_run(DL, true, dbest, ddec, dcnt);
    printf("  %" PRIu64 " primes, %.1f s\n", dn, now() - td);
    for (int s = 0; s < NSEQ; s++) {
        int checked = 0;
        bool ok = true;
        for (int n = 1; n <= SEQ[s].nknown; n++) {
            if (SEQ[s].known[n - 1] > DL) break;
            if (a_from_best(dbest[s], n) != SEQ[s].known[n - 1]) ok = false;
            checked++;
        }
        bool nxt = checked < SEQ[s].nknown && a_from_best(dbest[s], checked + 1) == 0;
        expect(ok && nxt, "reference reproduces %s a(1..%d), finds no a(%d) below %" PRIu64,
               SEQ[s].id, checked, checked + 1, DL);
    }

    printf("# scan against the reference path\n");
    for (int pass = 0; pass < 2; pass++) {
        u64 chunk = pass == 0 ? 10000000 : 77777777;
        int rep = pass == 0 ? 99 : 4;
        double ts = now();
        scan_t *sc = run_scan_quiet(DL, chunk, threads, rep);
        bool ok = sc->primes == dn;
        for (int s = 0; s < NSEQ; s++) {
            int m;
            u64 dec = res_dec(s, sc->O.r2[s], sc->O.r5[s], &m);
            if (dec != ddec[s]) ok = false;
        }
        expect(ok, "chunk %" PRIu64 ": prime count and all four sums at %" PRIu64 " agree (%.1f s)", chunk, DL, now() - ts);
        ok = true;
        for (int s = 0; s < NSEQ; s++)
            for (int n = 1; n <= 16; n++)
                if (a_from_best(sc->best[s], n) != a_from_best(dbest[s], n)) ok = false;
        expect(ok, "chunk %" PRIu64 ": records identical to the reference (report %s)", chunk, rep == 99 ? "records" : "v >= 4");
        if (pass == 1) {
            /* with -r 4 every prime with v >= 4 is a hit: the counts per valuation must match */
            u64 cnt[NSEQ][VLIM + 1];
            memset(cnt, 0, sizeof cnt);
            for (size_t h = 0; h < sc->nhits; h++) cnt[sc->hits[h].s][sc->hits[h].v]++;
            ok = true;
            u64 tot = 0;
            for (int s = 0; s < NSEQ; s++)
                for (int v = 4; v <= 16; v++) {
                    if (cnt[s][v] != dcnt[s][v]) {
                        ok = false;
                        printf("    %s v=%d: scan %" PRIu64 ", reference %" PRIu64 "\n", SEQ[s].id, v, cnt[s][v], dcnt[s][v]);
                    }
                    tot += cnt[s][v];
                }
            expect(ok && tot > 100, "all %" PRIu64 " primes with v >= 4 found, counts per valuation = reference", tot);
        }
        scan_free(sc);
    }

    printf("# resume: [0, 1e9] then [1e9+1, %" PRIu64 "] from the checkpoint\n", DL);
    {
        char path[256];
        snprintf(path, sizeof path, "/tmp/a330308_selftest_%d.state", (int)getpid());
        remove(path);
        scan_t *a = scan_new();
        a->origin = 0; a->start = 0; a->end = 1000000000; a->chunk = 33333333;
        a->check = true; a->verbose = false; a->print_hits = false;
        scan_run(a, threads, path, 1e9);
        scan_free(a);
        state_t st;
        bool ok = read_state(path, &st) && st.lo == 1000000001;
        scan_t *b = scan_new();
        b->origin = 0; b->start = st.lo; b->end = DL; b->chunk = 50000000;
        b->O0 = st.O; b->primes0 = st.primes;
        memcpy(b->best, st.best, sizeof b->best);
        b->check = true; b->verbose = false; b->print_hits = false;
        scan_run(b, threads, NULL, 0);
        ok = ok && b->primes0 + b->primes == dn;
        for (int s = 0; s < NSEQ; s++) {
            int m;
            if (res_dec(s, b->O.r2[s], b->O.r5[s], &m) != ddec[s]) ok = false;
            for (int n = 1; n <= 16; n++) if (a_from_best(b->best[s], n) != a_from_best(dbest[s], n)) ok = false;
        }
        expect(ok, "resumed scan ends with the same sums and records");
        scan_free(b);
        remove(path);
    }

    printf("# Lucy-Hedgehog\n");
    {
        u64 pi;
        sums_t S;
        double tl = now();
        lucy(DL, &pi, &S);
        bool ok = pi == dn;
        for (int s = 0; s < 3; s++) {
            int m;
            if (res_dec(s, S.r2[s], S.r5[s], &m) != ddec[s]) ok = false;
        }
        expect(ok, "lucy(%" PRIu64 ") = reference: pi and S1, S2, S3 mod 10^18 (%.1f s)", DL, now() - tl);
        /* at known terms the sums must end in the right number of zeros */
        lucy(KNOWN_A174862[7], &pi, &S);
        expect(res_val(S2, S.r2[S2], S.r5[S2]) >= 8, "lucy: 10^8 divides S2(2389799983)");
        lucy(KNOWN_A174106[9], &pi, &S);
        expect(res_val(S1, S.r2[S1], S.r5[S1]) >= 10, "lucy: 10^10 divides S1(87424229843)");
        lucy(KNOWN_A330308[10], &pi, &S);
        expect(res_val(S3, S.r2[S3], S.r5[S3]) >= 11, "lucy: 10^11 divides S3(549120448879)");
        lucy(1000000000000ULL, &pi, &S);
        expect(pi == 37607912018ULL, "lucy: pi(10^12) = 37607912018");
    }

    printf("# selftest %s (%d failure%s, %.1f s)\n", g_fail ? "FAILED" : "passed", g_fail, g_fail == 1 ? "" : "s", now() - t0);
    return g_fail ? 1 : 0;
}

/*
 * cmd_bench -- kernel speed (ns per prime, one thread) and a short full scan at AT
 * (default 10^15) with T threads.
 */
static int cmd_bench(int argc, char **argv)
{
    int threads = default_threads();
    u64 at = 1000000000000000ULL;
    for (int i = 0; i < argc; i++) {
        if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = arg_int(argv[++i], "thread count", 1, 1024);
        else at = arg_u64(argv[i], "AT");
    }
    size_t n = 1 << 20;
    u64 *p = xmalloc(n * 8), *x5 = xmalloc(n * 8), *e5 = xmalloc(n * 8), *o = xmalloc(n * 8);
    primesieve_iterator it;
    primesieve_init(&it);
    primesieve_jump_to(&it, at, at + 100000000);
    for (size_t i = 0; i < n; i++) { p[i] = primesieve_next_prime(&it); x5[i] = p[i] % PP_N5; e5[i] = p[i] % PP_E5; }
    primesieve_free_iterator(&it);
    double t0 = now();
    for (size_t i = 0; i < n; i += PPBATCH) pp_kernel_scalar(p + i, x5 + i, e5 + i, o + i);
    printf("scalar kernel: %.2f ns/prime\n", (now() - t0) * 1e9 / (double)n);
#ifdef HAVE_X86
    if (ifma_available()) {
        t0 = now();
        for (size_t i = 0; i < n; i += PPBATCH) pp_kernel_ifma(p + i, x5 + i, e5 + i, o + i);
        printf("IFMA kernel:   %.2f ns/prime\n", (now() - t0) * 1e9 / (double)n);
    }
#endif
    free(p); free(x5); free(e5); free(o);
    for (int pp = 0; pp < 2; pp++) {
        g_pp = pp == 1;
        u64 len = (u64)threads * 2000000000ULL;
        scan_t *sc = scan_new();
        sc->origin = 0; sc->start = at; sc->end = at + len - 1; sc->chunk = 500000000;
        sc->check = true; sc->verbose = false; sc->print_hits = false;
        memset(&sc->O0, 0, sizeof sc->O0);
        for (int s = 0; s < NSEQ; s++) sc->best[s][SEQ[s].vmax] = 1;   /* threshold at vmax: pure throughput */
        scan_run(sc, threads, NULL, 0);
        double secs = sc->t1 - sc->t0;
        printf("scan at %.3g, %d threads, %s: %.3g numbers/s, %.3g primes/s  -> 10^15 from 0 in about %.1f h\n",
               (double)at, threads, g_pp ? "S1 S2 S3 SP" : "S1 S2 S3", (double)len / secs, (double)sc->primes / secs,
               1e15 / ((double)len / secs) / 3600.0);
        scan_free(sc);
    }
    return 0;
}

int main(int argc, char **argv)
{
    setvbuf(stdout, NULL, _IOLBF, 0);
    stderr_tty = isatty(2);
    mont_init(&MT27, M5);
    mont_init(&MT16, PP_N5);
#ifdef HAVE_X86
    ifma_init();
#endif
    select_kernel(NULL);
    if (argc < 2) usage();
    const char *cmd = argv[1];
    if (!strcmp(cmd, "scan")) return cmd_scan(argc - 2, argv + 2);
    if (!strcmp(cmd, "lucy")) return cmd_lucy(argc - 2, argv + 2);
    if (!strcmp(cmd, "totals")) return cmd_totals(argc - 2, argv + 2);
    if (!strcmp(cmd, "direct")) return cmd_direct(argc - 2, argv + 2);
    if (!strcmp(cmd, "selftest")) return cmd_selftest(argc - 2, argv + 2);
    if (!strcmp(cmd, "bench")) return cmd_bench(argc - 2, argv + 2);
    usage();
    return 2;
}
