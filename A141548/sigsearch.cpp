// =====================================================================================================
// sigsearch.cpp -- exhaustive search for all n <= U with      a*sigma(n) = b*n + c      (c != 0)
// =====================================================================================================
//
// Written to extend OEIS A141548 (numbers with deficiency 6, i.e. sigma(n) = 2n - 6: a=1, b=2, c=-6),
// which requires checking every n up to ~10^28.  The program itself is general: any integers a, b, c
// with c != 0 and any bound U < 2^95.  (Result for A141548: the solutions n <= 10^28 are
// 7, 15, 52, 315, 592, 1155, 2102272, 815634435, 9903520314283394042913882112 = 2^46*(2^47+5).)
//
// -----------------------------------------------------------------------------------------------------
// ALGORITHM
// -----------------------------------------------------------------------------------------------------
// This is an independent C++ implementation of the tree search of
//     M. A. Alekseyev, "Computing bounded solutions to linear Diophantine equations with the sum of
//     divisors", arXiv:2601.17832 (2026); reference SageMath code: github.com/maxale/multiplicative_functions
//
//  * The tree.  Every n <= U is a node of a tree rooted at 1.  The parent of n is n / p^v, where
//    p = lpf(n) is the LARGEST prime factor of n and p^v exactly divides n.  Equivalently, the children
//    of a node M are M*p^k for primes p larger than every prime of M.  A depth-first walk therefore
//    visits each n <= U at most once, building n from its smallest prime upwards.
//
//  * The node equation.  If n = M*n' with gcd(M, n') = 1, then sigma(n) = sigma(M)*sigma(n'), and
//        a*sigma(n) = b*n + c    <=>    (a*sigma(M))*sigma(n') = (b*M)*n' + c.
//    After cancelling the common factor of (a*sigma(M), b*M, c), node M carries the reduced equation
//        a' sigma(n') = b' n' + c'
//    for its cofactor n', whose primes all exceed the primes of M and with n' <= U/M.
//
//  * Shortcuts (proc()).  Two kinds of cofactor are solved in closed form at the node:
//      - n' = p^k: a'(p^(k+1)-1)/(p-1) = b' p^k + c'.  For k = 1, p = (a'-c')/(b'-a') (one division).
//        For k >= 2 and c' <= 0 the root is found by a monotone sign search; otherwise via the prime
//        factors of a'-c', which p must divide (Alekseyev's method).
//      - n' = p*q (two distinct primes): a'(p+1)(q+1) = b' p q + c', rewritten as
//            (A p - a')(A q - a') = C,    A = b' - a',   C = a'(b'+c') - b'c'
//        ("completing the rectangle").  It is solved either by scanning the provably small range of
//        admissible p, or by factoring C (PARI) and enumerating its divisors, whichever is cheaper.
//
//  * Pruning (succ(), "prime wheel").  After the shortcuts, only cofactors with omega(n') >= 2 and
//    Omega(n') >= 3 remain.  Since sigma(m)/m < prod_{p | m} p/(p-1), a cofactor with w distinct primes,
//    the smallest being P0, has abundancy below the product of p/(p-1) over the w consecutive primes
//    from P0.  Its size is at least the product of those primes.  The wheel is a sliding window of
//    consecutive primes.  It enumerates exactly the primes P0 that can still be the smallest prime of
//    some valid cofactor n' <= U/M.  Only P0^k for those P0 become children.
//
//  * Exact divisibility pruning.  For a child M*q (q = p^k) the reduced equation requires
//    gcd(a' sigma(q), b' q) to divide c'.  For sigma(n) = 2n - 6 this says gcd(n, sigma(n)) | 6, so a
//    prime >= 5 never divides both n and sigma(n).  (The reference code enforces the same condition
//    through its gcd(a', b') = 1 test.)
//
// -----------------------------------------------------------------------------------------------------
// DIFFERENCES FROM THE REFERENCE IMPLEMENTATION (none of them can lose a solution)
// -----------------------------------------------------------------------------------------------------
//  * n' = p^k with c' <= 0: monotone sign search, no factoring of a'-c' (see caseI()).
//  * n' = p*q: range scan or PARI factorization chosen by a cost model (see caseII()).  In the scan,
//    divisibility is tested with an exact floating-point-assisted routine (divides_u128()).
//  * The gcd condition above is tested prime-by-prime from the stored primes of M (see succ()).
//  * Floating-point pruning tests carry a relative safety margin (G.margin), so rounding can only
//    keep extra branches, never discard a valid one.
//  * Lower bounds for Omega(n') are always passed to children; the reference passes them only in
//    special cases.  This is valid because the parent's shortcuts already cover Omega(n') <= 2.
//  * The "odd sigma" case (n' must be an odd square) is used only for exponent parity.  The reference
//    implementation's square-root-mod shortcut and Legendre tests are not implemented (they are
//    optimizations).
//  * Parallel execution by forked worker processes over a task list sorted largest-first, with
//    checkpoint/resume.
//
// -----------------------------------------------------------------------------------------------------
// NUMERIC RANGES AND INVARIANTS
// -----------------------------------------------------------------------------------------------------
//  * U < 2^95 (enforced in main).  M, U/M and prime powers are u128.  The reduced coefficients a', b',
//    c' are i128.
//  * With |a|, |b| < 2^27 (NOT checked), every exact product formed in i128/u128 arithmetic stays
//    below ~20*|a|*U < 2^127.  Such products are a'*sigma(q), b'*q, a'*sigma(p^k), and a'(p+1) for
//    p <= sqrt(U/M).  For A141548, a = 1 and b = 2.
//  * C = a'(b'+c') - b'c' can exceed 2^128; it is only ever formed as a PARI integer (GEN).
//  * Every prime appended to a node comes off the wheel as P0 with P0^3 <= U/M < 2^95, or is a
//    divisor of c (jump case).  So Node::pr stores primes < 2^32.
//  * Doubles are used only for pruning bounds, range estimates and quotient estimates.  All have
//    margins or exact verification (see def_le, caseI, caseII, divides_u128).
//
// -----------------------------------------------------------------------------------------------------
// GLOBAL FAILURE MODES / LIMITS
// -----------------------------------------------------------------------------------------------------
//  * Primality: deterministic Miller-Rabin below 2^64, GMP's BPSW-based mpz_probab_prime_p above.
//    A true prime is never rejected, so no solution is lost.  A pseudoprime could only produce a false
//    candidate, and report() rejects it after recomputing sigma(n) with PARI.
//  * PARI's Z_factor returns BPSW pseudoprimes as factors.  If one were composite, the p*q divisor
//    enumeration could miss divisors.  No BPSW counterexample is known.
//  * Memory: the prime sieve takes min(2*U^(1/3), 2^32)/16 bytes (256 MB at U = 10^28).  In parallel
//    mode the task list takes ~220 bytes per task (18.3M tasks, ~15 GB peak with sort buffers, for the
//    10^28 odd search).
//  * c = 0 is rejected (perfect-number-type equations need other methods).  a < 0 is normalized by
//    negating (a, b, c).
//  * If a node reduces to a' = b' = c', the solutions are M*p for every admissible prime p (an infinite
//    family).  This is printed as a WARNING and that branch is skipped.
//  * Fatal errors: wheel overflow (> 250 primes, exit code 2, never observed); mmap failure (exit 1).
//    PARI errors (e.g. stack overflow) abort the process; in parallel mode the monitor then reports
//    "worker ... failed".  Tasks it had not checkpointed are redone by a later resume.
//
// -----------------------------------------------------------------------------------------------------
// BUILD / USAGE / OUTPUT
// -----------------------------------------------------------------------------------------------------
//  Build:  make            (GMP and PARI/GP headers and libraries; see Makefile, PREFIX=/opt/homebrew)
//  Usage:  ./sigsearch a b c U [all|odd|even] [options]
//    U         bound: decimal, AeB (A*10^B), A^B, or a product X*Y of those (e.g. 1e28, 2^93)
//    all       search all n (default); odd: odd n only; even: even n only (seeds 2^k)
//    -j W      fork W worker processes (default 0: serial, single process)
//    -S X      parallel split: subtrees rooted at M >= X become tasks (default ~U^(1/3))
//    -d DIR    run directory: params.txt, done.<w>.<pid>.txt checkpoints, solutions.txt; resume if present
//    -s L      sieve primes below L (default min(max(2*U^(1/3), 10^7), 2^32))
//    -L        also report verified solutions > U that the shortcuts happen to find ("LARGE")
//    -T FILE   parallel mode only: write the task list ("index kind M") to FILE and exit
//    -v        verbose: also print rejected candidates
//  Output (stdout):
//    SOLUTION n = factorization  [shortcut]      verified solution n <= U
//    LARGE n = factorization  [shortcut]         verified solution n > U (only with -L)
//    WARNING: ...                                infinite family, skipped
//    # progress / # done / # solutions: ...      status lines (parallel mode prints progress every 60 s)
//  Exit status: 0 success; 1 usage error, bad U, c = 0, rundir parameter mismatch, mmap failure;
//               2 wheel overflow.
// =====================================================================================================

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <string>
#include <set>
#include <algorithm>
#include <chrono>
#include <atomic>
#include <unistd.h>
#include <signal.h>
#include <sys/mman.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <dirent.h>
#include <gmp.h>
#include <pari/pari.h>

typedef unsigned __int128 u128;
typedef __int128 i128;
static const u128 U128_MAX = ~(u128)0;  // also used as the "saturated / overflow" marker

// =====================================================================================================
// Utilities: 128-bit formatting, conversion, saturating arithmetic, parsing, gcd, integer roots
// =====================================================================================================

// -----------------------------------------------------------------------------------------------------
// u128_str(x) / i128_str(x)
//   Purpose : decimal string of a 128-bit integer (printf has no %-format for __int128).
//   Inputs  : x, any value.
//   Returns : std::string with the decimal digits ("-" prefix for negative i128).
//   Failure : none (i128_str(INT128_MIN) would overflow on negation; never called with it).
// -----------------------------------------------------------------------------------------------------
static std::string u128_str(u128 x) {
    if (x == 0) return "0";
    char buf[64]; int i = 63; buf[i] = 0;
    while (x) { buf[--i] = (char)('0' + (int)(x % 10)); x /= 10; }
    return std::string(buf + i);
}
static std::string i128_str(i128 x) { return x < 0 ? "-" + u128_str((u128)(-x)) : u128_str((u128)x); }

// -----------------------------------------------------------------------------------------------------
// u2d(x) / i2d(x)
//   Purpose : fast conversion of u128 / i128 to double.  The compiler-rt routines are slow; values
//             below 2^64 take the single-conversion path.
//   Inputs  : x, any value.
//   Returns : a double within relative error <= 2*2^-53 of x (two roundings when x >= 2^64).
//   Failure : none; precision loss is accounted for wherever the result is used.
// -----------------------------------------------------------------------------------------------------
static inline double u2d(u128 x) {
    uint64_t hi = (uint64_t)(x >> 64);
    return hi ? (double)hi * 18446744073709551616.0 + (double)(uint64_t)x : (double)(uint64_t)x;
}
static inline double i2d(i128 x) { return x < 0 ? -u2d((u128)(-x)) : u2d((u128)x); }

// -----------------------------------------------------------------------------------------------------
// divides_u128(num, den, &quot)
//   Purpose : exact test of den | num, returning the quotient.  This is the hot inner test of the
//             n' = p*q range scan, where 128-bit '%' (compiler-rt __udivmodti4) cost 20-120 ns per call.
//   Inputs  : 0 < num < 2^127, 0 < den < 2^127.
//   Returns : true iff den divides num; then *quot = num/den.  *quot is untouched when false.
//   Method  : qd = u2d(num)/u2d(den) has relative error <= 7*2^-53 against num/den.
//               - qd < 2^48: |qd - num/den| < 0.22, so if den | num, rounding qd gives the exact quotient.
//                 One wrapping multiply then checks it (q*den cannot overflow, since q*den ~ num).
//               - 2^48 <= qd < 2^96: take q1 = trunc(qd) and r = num - q1*den, exact in i128 since
//                 |r| <= ~6e13*den < 2^125.  Then r/den is within 0.05 of an integer m when den | num,
//                 so den | num  <=>  r == m*den.
//               - qd >= 2^96: plain exact '%' (rare).
//   Failure : none within the stated input ranges.  Validated against exact '%' on 4.2e7 random cases
//             concentrated at the 2^48 / 2^96 thresholds: 0 mismatches.
// -----------------------------------------------------------------------------------------------------
static inline bool divides_u128(u128 num, u128 den, u128* quot) {
    double qd = u2d(num) / u2d(den);
    if (qd < 281474976710656.0) {  // 2^48
        u128 q = (u128)(uint64_t)(qd + 0.5);
        if (q * den != num) return false;
        *quot = q;
        return true;
    }
    if (qd >= 7.922816251426434e28) {  // 2^96
        if (num % den) return false;
        *quot = num / den;
        return true;
    }
    u128 q1 = (u128)qd;
    i128 r = (i128)(num - q1 * den);
    i128 m = (i128)llround((double)r / u2d(den));
    if (r != m * (i128)den) return false;
    *quot = q1 + (u128)m;
    return true;
}

// -----------------------------------------------------------------------------------------------------
// mul_sat(x, y) / pow_sat(x, k)
//   Purpose : saturating unsigned 128-bit multiply / power, for size bounds that may overflow.
//   Inputs  : x, y any u128; k >= 0 (k <= 0 gives 1).
//   Returns : the exact product/power if it fits, else U128_MAX.
//   Failure : a genuine result equal to U128_MAX is indistinguishable from overflow; callers only
//             compare against bounds < 2^95, where this is harmless.
// -----------------------------------------------------------------------------------------------------
static inline u128 mul_sat(u128 x, u128 y) { u128 r; return __builtin_mul_overflow(x, y, &r) ? U128_MAX : r; }
static inline u128 pow_sat(u128 x, int k) { u128 r = 1; while (k-- > 0) r = mul_sat(r, x); return r; }

// -----------------------------------------------------------------------------------------------------
// parse_u128(s, out)
//   Purpose : parse the bound U (and -S / -s values) from the command line.
//   Inputs  : s in one of the forms: decimal "123", "AeB" or "AEB" (A*10^B), "A^B", or "X*Y"
//             (product of any of these, split at the first '*').
//   Returns : true and out = value on success; false on a syntax error, or on overflow / saturation
//             to U128_MAX.
//   Failure : decimal parsing does not detect wrap-around for > 38-digit input.  Exponent forms
//             saturate correctly.  The caller additionally enforces U < 2^95.
// -----------------------------------------------------------------------------------------------------
static bool parse_u128(const char* s, u128& out) {
    std::string str(s);
    size_t star = str.find('*');
    if (star != std::string::npos) {
        u128 x, y;
        if (!parse_u128(str.substr(0, star).c_str(), x) || !parse_u128(str.substr(star + 1).c_str(), y)) return false;
        out = mul_sat(x, y); return out != U128_MAX;
    }
    size_t e = str.find_first_of("eE^");
    auto dec = [](const std::string& t, u128& v) {
        if (t.empty()) return false; v = 0;
        for (char ch : t) { if (ch < '0' || ch > '9') return false; v = v * 10 + (ch - '0'); }
        return true;
    };
    if (e == std::string::npos) return dec(str, out);
    u128 base, ex;
    if (!dec(str.substr(0, e), base) || !dec(str.substr(e + 1), ex)) return false;
    if (str[e] == '^') { out = pow_sat(base, (int)ex); }
    else { out = base; for (u128 i = 0; i < ex; i++) out = mul_sat(out, 10); }
    return out != U128_MAX;
}

// -----------------------------------------------------------------------------------------------------
// gcd64(a, b)
//   Purpose : binary (Stein) gcd of two 64-bit integers.
//   Inputs  : any a, b (gcd(0, b) = b).
//   Returns : gcd(a, b).
//   Failure : none.
// -----------------------------------------------------------------------------------------------------
static inline uint64_t gcd64(uint64_t a, uint64_t b) {
    if (!a) return b;
    if (!b) return a;
    int sh = __builtin_ctzll(a | b);
    a >>= __builtin_ctzll(a);
    do {
        b >>= __builtin_ctzll(b);
        if (a > b) { uint64_t t = a; a = b; b = t; }
        b -= a;
    } while (b);
    return a << sh;
}
// -----------------------------------------------------------------------------------------------------
// gcd_u128(a, b) / gcd_i128(a, b) / uabs(x)
//   Purpose : gcd of 128-bit integers: Euclid steps (128-bit %) while either operand is >= 2^64, then
//             gcd64.  gcd_i128 works on absolute values; uabs is |x| as u128.
//   Returns : gcd(|a|, |b|) (gcd(0, 0) = 0).
//   Failure : none (uabs(INT128_MIN) = 2^127 is representable as u128).
// -----------------------------------------------------------------------------------------------------
static u128 gcd_u128(u128 a, u128 b) {
    while ((a >> 64) || (b >> 64)) {
        if (a < b) { u128 t = a; a = b; b = t; }
        if (b == 0) return a;
        a %= b;
    }
    return gcd64((uint64_t)a, (uint64_t)b);
}
static inline u128 uabs(i128 x) { return x < 0 ? (u128)(-x) : (u128)x; }
static inline i128 gcd_i128(i128 a, i128 b) { return (i128)gcd_u128(uabs(a), uabs(b)); }

// -----------------------------------------------------------------------------------------------------
// isqrt_u128(n) / iroot_u128(n, k)
//   Purpose : floor(sqrt(n)) and floor(n^(1/k)) for k >= 1.
//   Method  : floating-point estimate, then exact correction loops using saturating products.
//   Returns : the exact integer root.
//   Failure : none for n < 2^127 (the estimate is within a few units, so the loops are short).
// -----------------------------------------------------------------------------------------------------
static u128 isqrt_u128(u128 n) {
    if (n == 0) return 0;
    u128 x = (u128)sqrt((double)n);
    while (x > 0 && mul_sat(x, x) > n) x--;
    while (mul_sat(x + 1, x + 1) <= n) x++;
    return x;
}
static u128 iroot_u128(u128 n, int k) {
    if (k == 1) return n;
    if (k == 2) return isqrt_u128(n);
    u128 x = (u128)pow((double)n, 1.0 / k);
    while (x > 0 && pow_sat(x, k) > n) x--;
    while (pow_sat(x + 1, k) <= n) x++;
    return x;
}

// =====================================================================================================
// Primes: odd-only sieve bitset, Miller-Rabin, BPSW (GMP), next prime
// =====================================================================================================

static uint64_t SIEVE_LIM = 0;      // the bitset knows all primes < SIEVE_LIM (a multiple of 128)
static uint64_t* SIEVE = nullptr;   // bit i set  <=>  2i+1 is prime   (bit 0, i.e. the number 1, is clear)
static uint64_t SIEVE_WORDS = 0;    // number of 64-bit words = SIEVE_LIM / 128

// -----------------------------------------------------------------------------------------------------
// build_sieve(lim)
//   Purpose : build the global odd-only prime bitset for all primes < lim (rounded up to a multiple
//             of 128).
//   Inputs  : lim, e.g. 2^32 for U = 10^28 (2^31 bits = 256 MB).
//   Effects : allocates SIEVE with mmap (MAP_PRIVATE | MAP_ANON, so forked workers share it
//             copy-on-write, read-only in practice); sets SIEVE_LIM and SIEVE_WORDS.
//   Method  : Eratosthenes with base primes <= sqrt(lim), applied in blocks of 2^22 numbers for cache
//             locality.
//   Failure : exits with status 1 if mmap fails.  Takes ~6 s at lim = 2^32.
// -----------------------------------------------------------------------------------------------------
static void build_sieve(uint64_t lim) {
    lim = (lim + 127) & ~(uint64_t)127;
    SIEVE_LIM = lim;
    SIEVE_WORDS = lim / 128;
    size_t bytes = SIEVE_WORDS * 8;
    SIEVE = (uint64_t*)mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
    if (SIEVE == MAP_FAILED) { perror("mmap"); exit(1); }
    memset(SIEVE, 0xff, bytes);
    SIEVE[0] &= ~(uint64_t)1;  // 1 is not prime
    // segmented by blocks for cache efficiency
    uint64_t r = (uint64_t)sqrt((double)lim) + 1;
    std::vector<uint64_t> small;  // odd base primes <= sqrt(lim)
    {
        std::vector<char> c(r + 1, 1);
        for (uint64_t p = 3; p <= r; p += 2) if (c[p]) { small.push_back(p); for (uint64_t m = p * p; m <= r; m += 2 * p) c[m] = 0; }
    }
    const uint64_t BLK = (uint64_t)1 << 22;  // numbers per block (2^21 bits)
    for (uint64_t lo = 0; lo < lim; lo += BLK) {
        uint64_t hi = std::min(lim, lo + BLK);
        for (uint64_t p : small) {
            if (p * p >= hi) break;
            uint64_t m = std::max(p * p, (lo + p - 1) / p * p);  // first multiple of p in [lo, hi), >= p^2
            if (!(m & 1)) m += p;                                 // odd multiples only
            for (; m < hi; m += 2 * p) { uint64_t j = m >> 1; SIEVE[j >> 6] &= ~((uint64_t)1 << (j & 63)); }
        }
    }
}

// -----------------------------------------------------------------------------------------------------
// mulmod64(a, b, m) / powmod64(a, e, m)
//   Purpose : (a*b) mod m and a^e mod m for 64-bit m, via 128-bit intermediate products.
//   Inputs  : m >= 1.  a and b are any values (powmod64 reduces a first).
//   Failure : m = 0 is undefined (never called with 0).
// -----------------------------------------------------------------------------------------------------
static inline uint64_t mulmod64(uint64_t a, uint64_t b, uint64_t m) { return (uint64_t)((u128)a * b % m); }
static uint64_t powmod64(uint64_t a, uint64_t e, uint64_t m) {
    uint64_t r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
// -----------------------------------------------------------------------------------------------------
// mr64(n)
//   Purpose : deterministic primality test for odd 64-bit n.
//   Method  : Miller-Rabin with the 7 bases {2, 325, 9375, 28178, 450775, 9780504, 1795265022}
//             (Jim Sinclair's set), proven correct for all n < 2^64.
//   Inputs  : odd n > 13 with no factor <= 13 (as is_prime_u64 guarantees).
//   Returns : true iff n is prime.
//   Failure : wrong for even n or n < 3 (not called with those).
// -----------------------------------------------------------------------------------------------------
static bool mr64(uint64_t n) {
    static const uint64_t bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    uint64_t d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (uint64_t a : bases) {
        uint64_t x = a % n;
        if (x == 0) continue;
        x = powmod64(x, d, n);
        if (x == 1 || x == n - 1) continue;
        bool comp = true;
        for (int r = 1; r < s; r++) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { comp = false; break; }
        }
        if (comp) return false;
    }
    return true;
}
// sieve_bit(n): bitset lookup for odd n < SIEVE_LIM (no range or parity check).
static inline bool sieve_bit(uint64_t n) { uint64_t i = n >> 1; return (SIEVE[i >> 6] >> (i & 63)) & 1; }
// -----------------------------------------------------------------------------------------------------
// is_prime_u64(n)
//   Purpose : exact primality of a 64-bit integer.
//   Method  : sieve lookup below SIEVE_LIM; otherwise trial division by 2..13, then mr64.
//   Returns : true iff n is prime.
//   Failure : none (deterministic).  Requires build_sieve() to have run.
// -----------------------------------------------------------------------------------------------------
static inline bool is_prime_u64(uint64_t n) {
    if (n < SIEVE_LIM) {
        if (n == 2) return true;
        if (!(n & 1)) return false;
        return sieve_bit(n);
    }
    if (!(n & 1) || n % 3 == 0 || n % 5 == 0 || n % 7 == 0 || n % 11 == 0 || n % 13 == 0) return false;
    return mr64(n);
}
// -----------------------------------------------------------------------------------------------------
// is_prime_u128(n)
//   Purpose : primality of a 128-bit integer.
//   Method  : n < 2^64: is_prime_u64 (deterministic).  Otherwise GMP mpz_probab_prime_p(n, 30),
//             i.e. BPSW plus Miller-Rabin rounds.
//   Returns : true if n is prime or a (never observed) BPSW pseudoprime; false if n is composite.
//   Failure : never rejects a prime, so a solution can never be lost here.
// -----------------------------------------------------------------------------------------------------
static bool is_prime_u128(u128 n) {
    if (n >> 64 == 0) return is_prime_u64((uint64_t)n);
    if (!(n & 1)) return false;
    mpz_t z; mpz_init(z);
    uint64_t w[2] = {(uint64_t)n, (uint64_t)(n >> 64)};
    mpz_import(z, 2, -1, 8, 0, 0, w);  // 2 words, least significant first, native endianness
    int r = mpz_probab_prime_p(z, 30);
    mpz_clear(z);
    return r > 0;
}
// -----------------------------------------------------------------------------------------------------
// next_prime_ge(x)
//   Purpose : the smallest prime >= x.
//   Method  : scan the sieve bitset with count-trailing-zeros below SIEVE_LIM; beyond it, step through
//             odd numbers with is_prime_u64.
//   Returns : the prime (2 for x <= 2).
//   Failure : undefined if the next prime exceeds 2^64 (never needed: primes here are < 2^48).
// -----------------------------------------------------------------------------------------------------
static uint64_t next_prime_ge(uint64_t x) {
    if (x <= 2) return 2;
    if (!(x & 1)) x++;
    if (x < SIEVE_LIM) {
        uint64_t i = x >> 1, w = i >> 6;
        uint64_t bits = SIEVE[w] & (~(uint64_t)0 << (i & 63));  // mask off candidates below x
        while (!bits) {
            if (++w >= SIEVE_WORDS) { x = SIEVE_LIM + 1; goto beyond; }
            bits = SIEVE[w];
        }
        return ((w << 6) + __builtin_ctzll(bits)) * 2 + 1;
    }
beyond:
    while (!is_prime_u64(x)) x += 2;
    return x;
}

// =====================================================================================================
// Global problem data, statistics, and the tree node
// =====================================================================================================

// Globals G: the equation a0*sigma(n) = b0*n + c0, the bound U, and run-wide options.
struct Globals {
    i128 a0, b0, c0;             // original coefficients (as given on the command line)
    u128 U;                      // search bound: all n <= U (U < 2^95)
    double margin = 1e-10;       // relative safety margin of floating-point pruning
    int verbose = 0;             // -v: print rejected candidates in report()
    bool report_large = false;   // -L: also report verified solutions > U found by shortcuts
} G;

// Diagnostic counters of the prime wheel (printed only in serial mode): wheel pops (candidate
// smallest primes), exponents tried, children passing the refined abundancy test, children kept,
// and wheel length increments.
static uint64_t CNT_POP=0, CNT_EXP=0, CNT_REFINE_OK=0, CNT_CHILD=0, CNT_FILL=0;
// Per-process statistics: visited nodes, p*q scans and their candidate counts, factorization
// calls for the p*q and p^k shortcuts, solutions found, and time spent in p*q factorizations.
struct Stats {
    uint64_t nodes = 0, c2_iter_calls = 0, c2_iter_cands = 0, c2_fact_calls = 0, c1_fact_calls = 0, sols = 0;
    double c2_fact_time = 0;
} S;

// -----------------------------------------------------------------------------------------------------
// Node: one vertex M of the search tree with its reduced cofactor equation.
//   M            the product of prime powers chosen so far (a unitary divisor of every n below this node).
//   a, b, c      the reduced equation a*sigma(n') = b*n' + c for the cofactor n' (n = M*n'), obtained
//                from (a0*sigma(M), b0*M, c0) by cancelling common factors (reduce_abc).  Invariants
//                after reduce_abc: a > 0 (seed normalization), gcd(a, b, c) = 1, and gcd(a, b) = 1.
//   lp           lower bound for the primes of n'.  Primes of n' are >= lp and do not divide M.
//   maxp         the largest prime factor of M (0 for M = 1); used for quick coprimality tests.
//   omg_lb       lower bound for omega(n') (distinct primes), passed down by the parent's wheel.
//   Omg_lb       lower bound for Omega(n') (primes with multiplicity), same origin.
//   np, pr[]     the distinct primes of M (np <= 26; each < 2^32, see NUMERIC RANGES above).
//                They drive the exact gcd pruning in succ().
// -----------------------------------------------------------------------------------------------------
struct Node {
    u128 M;
    i128 a, b, c;
    uint64_t lp;    // primes of the cofactor are >= lp (and coprime to M)
    uint64_t maxp;  // largest prime factor of M (0 if M = 1)
    int omg_lb, Omg_lb;
    int np;         // number of distinct primes of M
    uint32_t pr[26];  // primes of M (all < 2^32, as U < 2^95 is enforced)
};
// add_prime(ch, t, p): copy t's prime list into child ch and append the new prime p.
//   Failure : no bounds check on np (26 slots; the largest possible omega(n) for n < 2^95 is 22).
static inline void add_prime(Node& ch, const Node& t, uint64_t p) {
    ch.np = t.np;
    memcpy(ch.pr, t.pr, sizeof(uint32_t) * t.np);
    ch.pr[ch.np++] = (uint32_t)p;
}

// coprime_M(t, p): for a prime p, true iff p does not divide t.M.  Primes above maxp cannot divide M.
static inline bool coprime_M(const Node& t, u128 p) { return p > t.maxp || t.M % p != 0; }

// =====================================================================================================
// PARI helpers (conversion between __int128 and PARI t_INT)
// =====================================================================================================

// -----------------------------------------------------------------------------------------------------
// i128_to_GEN(x)
//   Purpose : convert an i128 to a PARI integer (allocated on the PARI stack).
//   Returns : GEN equal to x.  The caller manages avma (stack) lifetime.
//   Failure : none (|x| <= 2^127 fits two 64-bit words).
// -----------------------------------------------------------------------------------------------------
static GEN i128_to_GEN(i128 x) {
    u128 u = uabs(x);
    GEN r = uutoi((ulong)(uint64_t)(u >> 64), (ulong)(uint64_t)u);
    return x < 0 ? negi(r) : r;
}
// -----------------------------------------------------------------------------------------------------
// GEN_to_u128(g, out)
//   Purpose : convert a non-negative PARI integer to u128.
//   Returns : true and out = g if 0 <= g < 2^128; false if g is negative or needs more than two words.
//   Note    : relies on PARI's integer layout (lgefint, int_LSW, int_nextW; GMP kernel, 64-bit words).
// -----------------------------------------------------------------------------------------------------
static bool GEN_to_u128(GEN g, u128& out) {
    if (signe(g) < 0) return false;
    long l = lgefint(g);
    if (l == 2) { out = 0; return true; }
    if (l == 3) { out = (uint64_t)(*int_LSW(g)); return true; }
    if (l == 4) {
        uint64_t lo = (uint64_t)(*int_LSW(g));
        uint64_t hi = (uint64_t)(*int_nextW(int_LSW(g)));
        out = ((u128)hi << 64) | lo;
        return true;
    }
    return false;
}

// =====================================================================================================
// Solutions: verification and reporting
// =====================================================================================================

static std::set<u128> SOLS, LARGE;  // verified solutions <= U, and > U (with -L), found by this process
static int SOLFD = -1;              // append-only fd of <rundir>/solutions.txt (-1: no run directory)

// -----------------------------------------------------------------------------------------------------
// report(n, how)
//   Purpose : verify a candidate solution exactly and, if it is one, print and record it.
//   Inputs  : n, the candidate; how, a label naming the shortcut that produced it ("p", "p^k",
//             "pq/iter", "pq/fact", ...).
//   Effects : on success, inserts n into SOLS (n <= U) or LARGE (n > U, only with -L).  Prints
//             "SOLUTION ..." or "LARGE ..." with the factorization to stdout and appends the same line
//             to solutions.txt (a single write() on an O_APPEND fd, so lines from different workers do
//             not interleave).  Increments S.sols for n <= U.
//   Method  : recomputes sigma(n) with PARI (sumdiv, via factorization) and checks
//             a0*sigma(n) == b0*n + c0 exactly.  This makes the reported list independent of any
//             probabilistic step in the search.
//   Failure : n > U without -L is ignored; duplicates are ignored.  A saturated n (U128_MAX) simply
//             fails verification.  Rejections are printed only with -v.
// -----------------------------------------------------------------------------------------------------
static void report(u128 n, const char* how) {
    if (n > G.U && !G.report_large) return;
    if (SOLS.count(n) || LARGE.count(n)) return;
    // verify a0*sigma(n) == b0*n + c0 exactly
    pari_sp av = avma;
    GEN N = i128_to_GEN((i128)n);
    GEN lhs = mulii(i128_to_GEN(G.a0), sumdiv(N));
    GEN rhs = addii(mulii(i128_to_GEN(G.b0), N), i128_to_GEN(G.c0));
    if (equalii(lhs, rhs)) {
        bool large = n > G.U;
        (large ? LARGE : SOLS).insert(n);
        if (!large) S.sols++;
        GEN fa = factor(N);
        std::string fs;  // "p^e*q*..." formatting of the factorization
        for (long i = 1; i < lg(gel(fa, 1)); i++) {
            char* ps = GENtostr(gcoeff(fa, i, 1));
            long e = itos(gcoeff(fa, i, 2));
            if (i > 1) fs += "*";
            fs += ps;
            if (e > 1) fs += "^" + std::to_string(e);
            pari_free(ps);
        }
        if (n == 1) fs = "1";
        char line[512];
        snprintf(line, sizeof line, "%s %s = %s  [%s]\n", large ? "LARGE" : "SOLUTION", u128_str(n).c_str(), fs.c_str(), how);
        fputs(line, stdout);
        fflush(stdout);
        if (SOLFD >= 0) { ssize_t w = write(SOLFD, line, strlen(line)); (void)w; }
    } else if (G.verbose) {
        printf("rejected candidate %s [%s]\n", u128_str(n).c_str(), how);
    }
    set_avma(av);
}

// =====================================================================================================
// Node reduction
// =====================================================================================================

// mod_small(x, m): |x| mod m for m >= 1 (128-by-64-bit remainder).
static inline uint64_t mod_small(i128 x, uint64_t m) { return (uint64_t)(uabs(x) % m); }

// -----------------------------------------------------------------------------------------------------
// reduce_abc(t, check_ab)
//   Purpose : normalize a freshly built node and decide whether its subtree can contain solutions.
//   Inputs  : t, with M, a, b, c, lp set (a = a_parent*sigma(q), b = b_parent*q, c = c_parent, for a
//             child M = M_parent*q).
//             check_ab: whether to test gcd(a, b) = 1 explicitly.  succ() passes false because it has
//             already proved the equivalent condition prime by prime.
//   Effects : divides (a, b, c) by h = gcd(a, b, c).
//   Returns : true if the node must be explored, false if it provably has no solutions below it:
//               - g = gcd(a, c)/h > 1 must divide n'.  So reject if gcd(g, M) > 1, or if the smallest
//                 prime of g is < lp (n' cannot contain it).  Otherwise succ() "jumps" to that prime.
//               - a = b = c: the infinite family M*p (WARNING printed, branch skipped);
//               - a >= b: then c = a sigma(n') - b n' >= (a-b) n' + a >= 3a - 2b for n' >= 2, unless
//                 n' = 1 (a = b + c);
//               - M*lp > U: only n' = 1 fits, and it is a solution only if a = b + c.  That case is
//                 reported by the parent's shortcut, so the node is not needed;
//               - gcd(a, b) > 1 (after cancelling gcd(a,b,c)): then gcd(a,b) does not divide c, and
//                 a*sigma(n') - b*n' = c is impossible.
//   Failure : |c| is treated as small: g <= |c| is factored by trial division (O(sqrt|c|)).
//             For c = 0 every gcd is degenerate, which is why main() rejects c = 0.
// -----------------------------------------------------------------------------------------------------
static bool reduce_abc(Node& t, bool check_ab = true) {
    const uint64_t cabs = (uint64_t)uabs(t.c);
    for (;;) {
        // g = gcd(|c|, a mod |c|) = gcd(a, c)   (cabs / gcd64(cabs, 1) is simply cabs)
        uint64_t g = gcd64(cabs / gcd64(cabs, 1) /*=cabs*/, mod_small(t.a, cabs));
        uint64_t h = gcd64(g, mod_small(t.b, g));  // h = gcd(a, b, c)
        if (h > 1) { t.a /= h; t.b /= h; t.c /= (i128)h; g /= h; }
        if (g == 1) break;
        // g must divide n'
        if (t.M % g == 0 || gcd64(g, (uint64_t)(t.M % g)) > 1) return false;
        // smallest prime of g must be >= lp
        uint64_t sp = g;
        for (uint64_t p = 2; p * p <= g; p++) if (g % p == 0) { sp = p; break; }
        if (sp < t.lp) return false;
        break;
    }
    const i128 a = t.a, b = t.b, c = t.c;
    if (a == b && b == c) {
        printf("WARNING: infinite family M*p, M=%s, p>=%llu prime\n", u128_str(t.M).c_str(), (unsigned long long)t.lp);
        return false;
    }
    // n' >= 2 and a >= b:  c = a sigma(n') - b n' >= (a-b) n' + a >= 3a - 2b
    if (a >= b && a != b + c && c < 3 * a - 2 * b) return false;
    if (mul_sat(t.M, t.lp) > G.U && a != b + c) return false;
    if (t.M > G.U) return false;
    if (check_ab && gcd_i128(a, b) != 1) return false;
    return true;
}

// -----------------------------------------------------------------------------------------------------
// def_le(ad, Ad, cd, logPi, X)
//   Purpose : the abundancy pruning test.  It returns true only when it is CERTAIN that
//                 a * Pi <= b + c/X          (Pi = exp(logPi) >= 1, X > 0),
//             evaluated in the cancellation-free "excess" form a*(Pi - 1) <= (b - a) + c/X.
//             Meaning: even with abundancy factor Pi, the cofactor cannot reach the target b/a + c/(a X).
//   Inputs  : ad = a, Ad = b - a, cd = c (as doubles); logPi = sum of log(p/(p-1)) (or of
//             log(sigma(q)/q)); X = a lower bound for n' (c < 0) or an upper bound (c >= 0).
//   Returns : true  = definitely insufficient (the caller grows the wheel or discards the child);
//             false = possibly sufficient (the caller keeps exploring).
//   Failure : by design, borderline cases (within relative G.margin = 1e-10) return false, i.e. keep the
//             branch.  The analysed rounding error of the inputs is < 1e-14, so a valid branch is never cut.
// -----------------------------------------------------------------------------------------------------
static inline bool def_le(double ad, double Ad, double cd, double logPi, double X) {
    double lhs = ad * expm1(logPi);
    double rhs = Ad + cd / X;
    return lhs < rhs - G.margin * (fabs(lhs) + fabs(rhs));
}

// next_coprime_prime(x, t): the smallest prime >= x that does not divide t.M.
static inline uint64_t next_coprime_prime(uint64_t x, const Node& t) {
    uint64_t p = next_prime_ge(x);
    while (p <= t.maxp && t.M % p == 0) p = next_prime_ge(p + 1);
    return p;
}

// =====================================================================================================
// succ(): the children of a node (prime wheel)
// =====================================================================================================

// -----------------------------------------------------------------------------------------------------
// Wheel: ring buffer of up to 250 consecutive primes (not dividing M) with the running sum of
// log(p/(p-1)) = log1p(1/(p-1)).
//   push(q) appends a prime; pop() removes the first.  The sum is recomputed from scratch every 64 pops,
//   to bound accumulated rounding error (relative error stays < ~2e-14).
//   Failure : more than 250 primes -> "wheel overflow", exit(2).  This cannot happen for U < 2^95,
//             because the product of the wheel primes is bounded by U/M.
// -----------------------------------------------------------------------------------------------------
struct Wheel {
    uint64_t p[256];
    double lg[256];
    int head = 0, len = 0, ops = 0;
    double sum = 0;
    inline uint64_t at(int i) const { return p[(head + i) & 255]; }
    inline uint64_t front() const { return p[head & 255]; }
    inline uint64_t back() const { return p[(head + len - 1) & 255]; }
    inline void push(uint64_t q) {
        int i = (head + len) & 255;
        p[i] = q; lg[i] = log1p(1.0 / (double)(q - 1)); sum += lg[i]; len++;
        if (len > 250) { fprintf(stderr, "wheel overflow\n"); exit(2); }
    }
    inline uint64_t pop() {
        int i = head & 255; uint64_t q = p[i]; sum -= lg[i]; head++; len--;
        if (++ops >= 64) { ops = 0; sum = 0; for (int j = 0; j < len; j++) sum += lg[(head + j) & 255]; }
        return q;
    }
};

// -----------------------------------------------------------------------------------------------------
// succ(t, out)
//   Purpose : append to `out` every child M*q (q = p^k) of node t whose subtree can still contain a
//             solution n = M*n' with omega(n') >= 2 and Omega(n') >= 3.  Cofactors with omega = 1 or
//             Omega <= 2 are handled by proc(t), so they need no children.
//   Inputs  : t, a reduced node (see Node).
//   Output  : out, children appended, each already reduced by reduce_abc().
//   Method  :
//     0. If a >= b (only possible when c > 0), apply the reference code's exits for that case.
//     1. Lower bounds: omega(n') >= 2, Omega(n') >= 3 (raised by the parent's bounds).  If n' must be
//        an odd square ("odd sigma": a odd and b + c odd, and n' odd since lp > 2), Omega is rounded up
//        to an even number >= 2*omega.
//     2. "Jump": if g = gcd(a, c) > 1, every solution's n' is divisible by g.  The only children are
//        then M*p^k for the largest prime power p^e of g, k >= e (smaller primes of g are kept for
//        later: lp stays unchanged).
//     3. Prime wheel.  W holds consecutive primes P0 < P1 < ... (coprime to M), starting at lp, with
//        |W| = the current lower bound for omega(n').  For each position:
//          - LM = P0^e0 * (P1...)^o_exp is the smallest possible n' with this wheel.  If LM > U/M, no
//            cofactor with spf >= P0 fits: stop.
//          - If even the largest abundancy prod p/(p-1) over W cannot reach the target (def_le), then
//            omega(n') must be larger: append the next prime to W and raise the bounds.
//          - Otherwise P0 is a feasible smallest prime p.  For every exponent k with
//            p^k * (rest of W) <= U/M (step 2 when n' is an odd square):
//              * refined test: replace p/(p-1) by the exact sigma(p^k)/p^k and extend with further
//                primes while still insufficient; drop the child if its minimal size exceeds U/M;
//              * exact gcd test: gcd(a sigma(q), b q) = gcd(a, q) * gcd(sigma(q), b) must divide c
//                (since gcd(a, b) = 1).  It is checked per prime of 2M and for p itself;
//              * build the child (M*q, a*sigma(q), b*q, c, lp = next wheel prime, bounds - 1 / - k)
//                and reduce it.
//          - Pop P0 (roll the wheel) and continue.
//   Correctness: the wheel never skips a prime p that can be the smallest prime of a valid cofactor
//             (Theorem 3.2 of Alekseyev's paper: while W1 <= spf(n') the wheel neither stops nor grows
//             beyond omega(n')).  All pruning tests are exact or conservative (def_le).
//   Failure : wheel overflow (exit 2).  |c| is assumed small (trial factoring of gcd(a, c)).
// -----------------------------------------------------------------------------------------------------
static void succ(const Node& t, std::vector<Node>& out) {
    const i128 a = t.a, b = t.b, c = t.c;
    const u128 M = t.M;
    const uint64_t min_prime = t.lp;
    const u128 UM = G.U / M;  // bound for the cofactor: n' <= U/M
    const double ad = i2d(a), Ad = i2d(b - a), cd = i2d(c), UMd = u2d(UM);

    // --- step 0: a >= b (only for c > 0): c = a sigma(n) - b n > (a-b) n >= (a-b) min_prime^3
    if (a >= b) {
        // c = a sigma(n) - b n > (a-b) n >= (a-b) min_prime^3
        if (c <= 0) return;
        u128 lhs = mul_sat((u128)(a - b), pow_sat(min_prime, 3));
        if (lhs >= (u128)c) return;
    }

    // --- step 1: lower bounds for omega(n'), Omega(n') of cofactors not covered by proc()
    int omg_lb = std::max(t.omg_lb, 2);
    int Omg_lb = std::max(std::max(t.Omg_lb, 3), omg_lb);

    // a*sigma(n') = b*n' + c with a odd and b + c odd: for odd n', sigma(n') is odd, so n' is a square
    const bool odd_sigma = (a & 1) && ((b + c) & 1);
    if (odd_sigma && min_prime > 2) {
        if (Omg_lb % 2 || Omg_lb < 2 * omg_lb) Omg_lb = std::max(Omg_lb + Omg_lb % 2, 2 * omg_lb);
    }

    // --- step 2: case gcd(a,c) > 1: g divides n'
    i128 g = gcd_i128(a, c);
    if (g > 1 && (!odd_sigma || min_prime > 2 || (b % 2 == 0))) {
        if ((u128)g > UM) return;
        // factor g (small)
        std::vector<std::pair<uint64_t, int>> Gf;
        u128 gg = (u128)g;
        for (uint64_t p = 2; (u128)p * p <= gg; p++) {
            if (gg % p == 0) { int e = 0; while (gg % p == 0) { gg /= p; e++; } Gf.push_back({p, e}); }
        }
        if (gg > 1) Gf.push_back({(uint64_t)gg, 1});
        u128 gv = 1; int E = 0;  // gv: the part of n' forced by g (exponents made even if n' is a square)
        for (auto& pe : Gf) {
            if (odd_sigma && pe.first > 2 && (pe.second & 1)) pe.second++;
            gv = mul_sat(gv, pow_sat(pe.first, pe.second)); E += pe.second;
        }
        if (gv > UM) return;
        if (omg_lb < (int)Gf.size()) omg_lb = (int)Gf.size();
        Omg_lb = std::max(Omg_lb, omg_lb);
        Omg_lb = std::max(Omg_lb, E);
        // prime power of g with the largest value
        size_t bi = 0; u128 bv = 0;
        for (size_t i = 0; i < Gf.size(); i++) { u128 v = pow_sat(Gf[i].first, Gf[i].second); if (v > bv) { bv = v; bi = i; } }
        uint64_t p = Gf[bi].first; int e = Gf[bi].second;
        int p_exp = (odd_sigma && p > 2) ? 2 : 1;
        u128 lim = UM / gv;  // p^(k-e) <= UM/g
        u128 q = pow_sat(p, e);
        for (int k = e;; k += p_exp) {
            if (k > e) {
                u128 step = pow_sat(p, p_exp);
                if (mul_sat(q, step) / bv > lim) break;
                q = mul_sat(q, step);
            }
            u128 s_q = (q * p - 1) / (p - 1);  // sigma(p^k)
            Node ch;
            ch.M = M * q; ch.a = a * (i128)s_q; ch.b = b * (i128)q; ch.c = c;
            ch.lp = min_prime; ch.maxp = std::max(t.maxp, p);
            ch.omg_lb = omg_lb - 1; ch.Omg_lb = Omg_lb - k;
            add_prime(ch, t, p);
            if (reduce_abc(ch)) out.push_back(ch);
        }
        return;
    }

    // --- step 3: prime wheel
    Wheel W;
    W.push(next_coprime_prime(min_prime, t));
    bool rounded3 = false;
    const uint64_t cabs = (uint64_t)uabs(c);
    // For a child M*q (q = p^k, p new):  gcd(a sigma(q), b q) = gcd(a,q) * gcd(sigma(q), b)  (as gcd(a,b)=1)
    // must divide c.  Primes r of b are primes of 2M: r must not divide sigma(q) unless r | c.
    // rvc[i] = v_r(c); rvb[i] = v_r(b) is computed lazily (-1 = unknown); b = 2M/H where H | c0
    // was divided out by reductions, so a prime r of 2M need not divide b.
    uint64_t rr[32]; int rvc[32], rvb[32], nr = 0;
    {
        bool has2 = false;
        for (int i = 0; i <= t.np; i++) {
            uint64_t r = (i < t.np) ? t.pr[i] : 2;  // the primes of M, then 2 (if not among them)
            if (i == t.np && has2) break;
            if (r == 2) has2 = true;
            int vc = 0; uint64_t cc = cabs; while (cc % r == 0) { cc /= r; vc++; }
            rr[nr] = r; rvc[nr] = vc; rvb[nr] = -1; nr++;
        }
    }
    auto vb_of = [&](int i) {  // v_r(b) for r = rr[i], memoized
        if (rvb[i] < 0) { int vb = 0; u128 bb = uabs(b); while (bb % rr[i] == 0) { bb /= rr[i]; vb++; } rvb[i] = vb; }
        return rvb[i];
    };

    for (;;) {
        const uint64_t P0 = W.front();  // candidate smallest prime of n'
        // exponent steps: 2 for primes that must appear to an even power (n' an odd square)
        const int p_exp = (odd_sigma && P0 > 2) ? 2 : 1;
        const int o_exp = (odd_sigma && (P0 > 2 || b % 2 == 0)) ? 2 : 1;
        if (p_exp == 2 && P0 == 3 && !rounded3) {
            rounded3 = true;
            if (Omg_lb % 2 || Omg_lb < 2 * omg_lb) Omg_lb = std::max(Omg_lb + Omg_lb % 2, 2 * omg_lb);
        }
        // LM: the smallest n' with smallest prime P0, |W| distinct primes and Omega(n') >= Omg_lb
        auto computeLM = [&]() -> u128 {
            int e0 = std::max(p_exp, Omg_lb - (W.len - 1) * o_exp);
            u128 r = pow_sat(P0, e0);
            for (int i = 1; i < W.len; i++) r = mul_sat(r, pow_sat(W.at(i), o_exp));
            return r;
        };
        u128 LM = computeLM();
        if (LM > UM) return;  // no cofactor with spf >= P0 fits below U/M: the wheel stops

        if (a >= b) {
            // sigma(n) >= n + n/r + r + 1 with r >= spf(n)  ==>  c >= (a-b) LM + LM/r + r + 1
            u128 r = iroot_u128(UM, Omg_lb);
            if (r * r > LM) r = isqrt_u128(LM);
            if (r == 0) r = 1;
            u128 lhs = mul_sat((u128)(a - b), LM);
            lhs = (lhs > U128_MAX / 2) ? U128_MAX : lhs + LM / r + r + 1;
            if (lhs > (u128)c) return;  // here c > 0
        }

        // filling the wheel: while |W| primes cannot provide enough abundancy, omega(n') > |W|
        while (W.len < omg_lb || def_le(ad, Ad, cd, W.sum, c >= 0 ? UMd : u2d(LM))) {
            if (W.len + 1 > omg_lb) {
                omg_lb = W.len + 1;
                int tt = p_exp + (omg_lb - 1) * o_exp;
                if (tt > Omg_lb) Omg_lb = tt;
            }
            W.push(next_coprime_prime(W.back() + 1, t)); CNT_FILL++;
            LM = computeLM();
            if (LM > UM) return;  // wheel stops
        }

        // P0 is a feasible smallest prime of n': try its powers as children
        const uint64_t p = W.pop(); CNT_POP++;
        // remaining wheel W (length >= 1)
        u128 restP = 1;
        for (int i = 0; i < W.len; i++) restP = mul_sat(restP, W.at(i));
        u128 restPo = (o_exp == 2) ? mul_sat(restP, restP) : restP;  // minimal contribution of the other primes
        if (restPo > UM) continue;
        const u128 lim = UM / restPo;  // p^k <= lim
        const u128 pp = (p_exp == 2) ? (u128)p * p : (u128)p;
        const bool p_div_a = mod_small(a, p) == 0;
        u128 q = 1, s_q = 1;  // q = p^k and s_q = sigma(q), updated incrementally
        for (int q_exp = p_exp;; q_exp += p_exp) {
            if (mul_sat(q, pp) > lim) break;
            CNT_EXP++;
            // sigma(q*pp) = sigma(q) + q*p (+ q*p^2)
            if (p_exp == 1) { q *= p; s_q += q; }
            else { s_q += q * p + q * pp; q *= pp; }
            // refined feasibility with the actual sigma(q)/q
            double lgq = log1p(u2d(s_q - q) / u2d(q)) + W.sum;
            u128 prodQ = mul_sat(q, restPo);
            uint64_t r = W.back();
            bool ok = true;
            while (def_le(ad, Ad, cd, lgq, c >= 0 ? UMd : u2d(prodQ))) {
                r = next_prime_ge(r + 1);
                prodQ = mul_sat(prodQ, (o_exp == 2) ? (u128)r * r : (u128)r);
                if (prodQ > UM) { ok = false; break; }
                lgq += log1p(1.0 / (double)(r - 1));
            }
            if (!ok) continue;
            CNT_REFINE_OK++;
            // gcd(a*sigma(q), b*q) = gcd(a,q) * gcd(sigma(q),b) must divide c (else no solution)
            if (p_div_a) {
                // v_p(gcd(a,q)) = min(v_p(a), q_exp) <= v_p(c)
                int va = 0; i128 aa = a; while (va <= q_exp && aa % (i128)p == 0) { aa /= (i128)p; va++; }
                int vc = 0; uint64_t cc = cabs; while (cc % p == 0) { cc /= p; vc++; }
                if (std::min(va, q_exp) > vc) continue;
            }
            // for every prime r of b:  min(v_r(sigma q), v_r(b)) <= v_r(c)
            bool bad = false;
            if ((s_q >> 64) == 0) {
                const uint64_t s64 = (uint64_t)s_q;
                for (int i = 0; i < nr; i++) {
                    if (s64 % rr[i]) continue;
                    if (rvc[i] == 0) { if (vb_of(i) > 0) { bad = true; break; } continue; }
                    int vs = 0; uint64_t x = s64; while (x % rr[i] == 0) { x /= rr[i]; vs++; }
                    if (std::min(vs, vb_of(i)) > rvc[i]) { bad = true; break; }
                }
            } else {
                for (int i = 0; i < nr; i++) {
                    if (s_q % rr[i]) continue;
                    if (rvc[i] == 0) { if (vb_of(i) > 0) { bad = true; break; } continue; }
                    int vs = 0; u128 x = s_q; while (x % rr[i] == 0) { x /= rr[i]; vs++; }
                    if (std::min(vs, vb_of(i)) > rvc[i]) { bad = true; break; }
                }
            }
            if (bad) continue;
            Node ch;
            ch.M = M * q; ch.a = a * (i128)s_q; ch.b = b * (i128)q; ch.c = c;
            ch.lp = W.front(); ch.maxp = std::max(t.maxp, p);
            ch.omg_lb = omg_lb - 1; ch.Omg_lb = Omg_lb - q_exp;
            add_prime(ch, t, p);
            if (!reduce_abc(ch, false)) continue;  // gcd(a,b) | c already established above
            out.push_back(ch); CNT_CHILD++;
        }
    }
}

// =====================================================================================================
// proc(): shortcuts for cofactors n' = p^k and n' = p*q
// =====================================================================================================

// -----------------------------------------------------------------------------------------------------
// Fpk(a, b, c, p, k)
//   Purpose : exact value of F(p) = a*sigma(p^k) - b*p^k - c, whose sign drives the p^k root search.
//   Inputs  : p >= 2, k >= 1, with p^k <= U/M.
//   Returns : F(p) as i128.
//   Failure : no overflow check.  The caller guarantees p^k <= U/M, so all terms are < ~4U < 2^97.
// -----------------------------------------------------------------------------------------------------
static inline i128 Fpk(i128 a, i128 b, i128 c, u128 p, int k) {
    u128 pk = 1, s = 1;
    for (int i = 0; i < k; i++) { pk *= p; s += pk; }
    return a * (i128)s - b * (i128)pk - c;
}

// -----------------------------------------------------------------------------------------------------
// enum_divisors_range(F, i, d, lo, hi, out)
//   Purpose : append to `out` every divisor x of prod F = prod p^e with lo <= x <= hi.
//   Inputs  : F = (prime, exponent) list; call with i = 0, d = 1.
//   Method  : depth-first over the prime powers, pruning products > hi (saturating multiply).
//   Failure : the output can be large for highly composite numbers (bounded by the divisor count).
// -----------------------------------------------------------------------------------------------------
static void enum_divisors_range(const std::vector<std::pair<u128, int>>& F, size_t i, u128 d, u128 lo, u128 hi,
                                std::vector<u128>& out) {
    if (i == F.size()) { if (d >= lo) out.push_back(d); return; }
    u128 x = d;
    for (int e = 0; e <= F[i].second; e++) {
        enum_divisors_range(F, i + 1, x, lo, hi, out);
        if (e < F[i].second) { u128 y = mul_sat(x, F[i].first); if (y > hi) break; x = y; }
    }
}

// -----------------------------------------------------------------------------------------------------
// pari_factor(x, F, dropBig)
//   Purpose : factor the PARI integer x (> 0) and return its prime powers as u128 pairs.
//   Inputs  : dropBig: if true, prime factors >= 2^128 are silently dropped.  Callers only need
//             divisors < 2^128, which cannot contain such primes.
//   Returns : true; false only if a factor >= 2^128 occurs while dropBig is false.
//   Effects : allocates on the PARI stack (the caller restores avma).
//   Failure : PARI's Z_factor certifies factors with BPSW (see GLOBAL FAILURE MODES).  Factoring time
//             grows quickly with size (~0.4 ms at 100 bits, ~60 ms at 190 bits).
// -----------------------------------------------------------------------------------------------------
static bool pari_factor(GEN x, std::vector<std::pair<u128, int>>& F, bool dropBig) {
    F.clear();
    GEN fa = Z_factor(x);
    GEN P = gel(fa, 1), E = gel(fa, 2);
    long l = lg(P);
    for (long i = 1; i < l; i++) {
        u128 pv;
        if (!GEN_to_u128(gel(P, i), pv)) { if (dropBig) continue; return false; }
        F.push_back({pv, (int)itos(gel(E, i))});
    }
    return true;
}

// -----------------------------------------------------------------------------------------------------
// check_pq(t, UM, p, q, how)
//   Purpose : final checks for a candidate cofactor n' = p*q, then report(M*p*q).
//   Checks  : p != q; p, q >= lp; p*q <= U/M (unless -L); p, q coprime to M; p, q prime.
//   Failure : none; report() re-verifies the equation exactly.
// -----------------------------------------------------------------------------------------------------
static void check_pq(const Node& t, u128 UM, u128 p, u128 q, const char* how) {
    if (p == q || p < t.lp || q < t.lp) return;
    if (mul_sat(p, q) > UM && !G.report_large) return;
    if (!coprime_M(t, p) || !coprime_M(t, q)) return;
    if (!is_prime_u128(p) || !is_prime_u128(q)) return;
    report(mul_sat(t.M, mul_sat(p, q)), how);
}

// -----------------------------------------------------------------------------------------------------
// fact_cost_est(bits)
//   Purpose : estimated time (seconds) for PARI to factor a random integer of the given bit size.
//             Used by caseII() to choose between scanning and factoring.
//   Method  : log-linear interpolation of measured PARI 2.19 timings on Apple silicon.  Beyond
//             220 bits: x10 per 30 bits.
//   Failure : only an estimate.  A bad estimate affects speed, never correctness.
// -----------------------------------------------------------------------------------------------------
static double fact_cost_est(double bits) {
    // empirical PARI timings (seconds), log-linear interpolation
    static const double B[] = {40, 64, 100, 130, 160, 190, 220};
    static const double T[] = {2e-6, 2e-5, 4e-4, 2e-3, 6e-3, 6e-2, 0.6};
    if (bits <= B[0]) return T[0];
    for (int i = 1; i < 7; i++)
        if (bits <= B[i]) { double f = (bits - B[i - 1]) / (B[i] - B[i - 1]); return exp(log(T[i - 1]) * (1 - f) + log(T[i]) * f); }
    return T[6] * pow(10.0, (bits - 220) / 30.0);
}

// -----------------------------------------------------------------------------------------------------
// caseI(t, UM, odd_sq, Omg_lb)
//   Purpose : find all solutions n = M*p^k (k >= max(1, Omg_lb)) at node t and report them.
//   Inputs  : UM = U/M; odd_sq: n' must be an odd square (then only even k); Omg_lb: lower bound for k.
//   Method (fast path, A = b - a > 0 and c <= 0, which covers every node of the deficiency searches):
//     - k = 1: a(p+1) = b p + c  =>  p = (a - c)/A, one exact division.
//     - k >= 2: with E = A/a, F(p) has the sign of g(p) = sum_{i=1..k} p^-i - E - c/(a p^k), which is
//       strictly decreasing in p (c <= 0).  Since sum_{i=1..k} p^-i lies in (1/p, 1/(p-1)), the root
//       satisfies a/A < p < 1 + a/(A - |c|/p^k).  For each k the integer root is located by an
//       exponential + binary search on the sign of F, starting at max(lp, floor(a/A)+1).  First, the
//       bound (pstart - 1)(A - |c|/pstart^2) > a proves that no k >= 2 has a root >= pstart, and the
//       node is skipped.
//   Method (general path, c > 0 or A <= 0; used only for abundance-type equations): Alekseyev's
//       ((a-b) p + b) p^k = (p-1) c + a, so p | a - c.  Factor a - c with PARI and test each prime
//       (for a = c: p^(k-1) | a).
//   Effects : report() for each solution; S.c1_fact_calls counts general-path factorizations.
//   Failure : the general path factors a number of size ~|a| at every node (slow for large searches
//             with c > 0).  The early-exit test uses doubles with a 1e-9 relative margin plus 1,
//             in the safe direction (it only skips when clearly impossible).
// -----------------------------------------------------------------------------------------------------
static void caseI(const Node& t, u128 UM, bool odd_sq, int Omg_lb) {
    const i128 a = t.a, b = t.b, c = t.c, A = b - a;
    if (A > 0 && c <= 0) {
        // k = 1:  (b-a) p = a - c
        if (!odd_sq && Omg_lb <= 1) {
            i128 num = a - c;
            if (num % A == 0) {
                u128 p = (u128)(num / A);
                if (p >= t.lp && (p <= UM || G.report_large) && coprime_M(t, p) && is_prime_u128(p)) report(mul_sat(t.M, p), "p");
            }
        }
        // k >= 2: g(p) = sum_{i=1..k} p^-i - (b-a)/a - c/(a p^k) is decreasing; root p > a/A;
        // also root p < 1 + a/(A - |c|/p^k).
        u128 pstart = std::max((u128)t.lp, (u128)(a / A) + 1);
        {
            double ps = (double)pstart, ad = (double)a, Ad = (double)A, cabs = -(double)c;
            double den = Ad - cabs / (ps * ps);
            if (den > 0 && (ps - 1) * den > ad * (1 + 1e-9) + 1) return;  // root < pstart for every k >= 2
        }
        for (int k = std::max(2, Omg_lb);; k++) {
            if (odd_sq && (k & 1)) continue;
            if (pow_sat(pstart, k) > UM) break;
            u128 pmax = iroot_u128(UM, k);  // p^k <= U/M
            i128 f = Fpk(a, b, c, pstart, k);
            u128 p = pstart;
            if (f > 0) {
                // exponential search for an upper end with F <= 0
                u128 lo = pstart, step = 1, hi;
                for (;;) {
                    hi = lo + step;
                    if (hi > pmax) { hi = pmax; if (Fpk(a, b, c, hi, k) > 0) { hi = 0; } break; }
                    if (Fpk(a, b, c, hi, k) <= 0) break;
                    lo = hi; step *= 2;
                }
                if (hi == 0) continue;  // root beyond pmax
                // invariant F(lo) > 0 >= F(hi)
                while (hi - lo > 1) {
                    u128 mid = lo + (hi - lo) / 2;
                    if (Fpk(a, b, c, mid, k) > 0) lo = mid; else hi = mid;
                }
                p = hi;
                f = Fpk(a, b, c, p, k);
            }
            // F(pstart) < 0 means the root lies below pstart: no solution for this k
            if (f == 0 && coprime_M(t, p) && is_prime_u128(p)) report(t.M * pow_sat(p, k), "p^k");
        }
        return;
    }
    // general case (c > 0 or a >= b): Alekseyev's approach via prime factors of a - c
    pari_sp av = avma;
    S.c1_fact_calls++;
    if (a != c) {
        std::vector<std::pair<u128, int>> F;
        pari_factor(i128_to_GEN(a - c), F, true);
        for (auto& pe : F) {
            u128 p = pe.first;
            if (p < t.lp || !coprime_M(t, p) || p > UM) continue;
            i128 A1 = (a - b) * (i128)p + b;   // ((a-b) p + b) p^k = (p-1) c + a
            i128 C1 = ((i128)p - 1) * c + a;
            if (A1 == 0) {
                if (C1 == 0) printf("WARNING: M*p^k for any k, M=%s p=%s\n", u128_str(t.M).c_str(), u128_str(p).c_str());
            } else if (C1 != 0 && C1 % A1 == 0) {
                i128 v = C1 / A1;
                if (v <= 0) continue;
                u128 w = (u128)v; int k = 0;
                while (w % p == 0) { w /= p; k++; }
                if (w == 1 && k >= Omg_lb && k >= 1 && (!odd_sq || k % 2 == 0)) report(mul_sat(t.M, (u128)v), "p^k(gen)");
            }
        }
    } else {
        std::vector<std::pair<u128, int>> F;
        pari_factor(i128_to_GEN(a), F, true);
        for (auto& pe : F) {
            u128 p = pe.first; int k = pe.second + 1;  // a = c forces k - 1 = v_p(a)
            if (p < t.lp || !coprime_M(t, p) || k < Omg_lb || (odd_sq && k % 2)) continue;
            u128 pk1 = pow_sat(p, k - 1);
            if (((a - b) * (i128)p + b) * (i128)pk1 == a) report(mul_sat(t.M, mul_sat(pk1, p)), "p^k(a=c)");
        }
    }
    set_avma(av);
}

// -----------------------------------------------------------------------------------------------------
// caseII(t, UM)
//   Purpose : find all solutions n = M*p*q (p < q distinct primes, both >= lp, coprime to M,
//             p*q <= U/M) at node t and report them.
//   Algebra : a(p+1)(q+1) = b p q + c   <=>   (A p - a)(A q - a) = C,  A = b - a,  C = a(b+c) - b c.
//   Fast path (A > 0, c < 0; every node of the deficiency searches):
//     - Both factors are positive (if both were negative, (1+1/p)(1+1/q) > (1 + A/a)^2 would exceed
//       the target b/a + c/(a p q) < 1 + A/a), so a/A < p, and p < q means A p - a < sqrt(C).
//     - Admissible p:  max(lp, floor(a/A)+1, plo2) <= p <= min(isqrt(U/M), (sqrt(C)+a)/A).
//       Here plo2 is the smaller root of a p^2 - beta p + a U/M = 0 (beta = A U/M - a + c), which
//       encodes p*q(p) <= U/M.  Double estimates get margins in the widening direction
//       (+1e-9 relative + 2 on the upper end, -1e-6 relative - 2 on the lower end).
//     - Strategy by cost model: scanning N = p_hi - p_lo + 1 integers (primes only, via the sieve
//       bitset below SIEVE_LIM, else 6k+-1) at ~6 ns per prime candidate, vs. fact_cost_est(bits(C)).
//         * scan:   q = (a(p+1) - c)/(A p - a) must be an integer (divides_u128), q > p, both prime;
//         * factor: factor C with PARI, enumerate divisors x of C in [A p_lo - a, A p_hi - a] with
//                   x = -a (mod A), giving p = (x + a)/A and q = (a(p+1) - c)/(A p - a).
//   General path (other signs; abundance-type equations): Alekseyev's original method.  Bound C by
//       lhs_min/lhs_max over admissible p, q, factor |C|, and try every divisor pair (x, C/x) and
//       (-x, -C/x).  For A = 0 (a = b = 1): p + q = c - 1.
//   Effects : report() for each solution; updates S.c2_* statistics.
//   Failure : correctness does not depend on the cost model.  The scan relies on divides_u128
//             (exact); the factor path relies on PARI's factorization (BPSW).  The disc < 0 tolerance
//             (-1e-9 beta^2) is far above the ~1e-15 relative rounding error of disc.
// -----------------------------------------------------------------------------------------------------
static void caseII(const Node& t, u128 UM) {
    const i128 a = t.a, b = t.b, c = t.c;
    i128 A = b - a;
    if (A > 0 && c < 0) {
        // (A p - a)(A q - a) = C = a(b+c) - b c > 0 ; both factors positive; a/A < p < q
        const double ad = i2d(a), Ad = i2d(A), bd = i2d(b), cd = i2d(c), UMd = u2d(UM);
        const double Cd = ad * bd - cd * Ad;  // = C (no cancellation: c < 0)
        u128 p_lo = std::max((u128)t.lp, (u128)(a / A) + 1);
        u128 p_hi = isqrt_u128(UM);
        if (p_lo > p_hi) return;
        double phi = (sqrt(Cd) + ad) / Ad;  // p < q  <=>  A p - a < sqrt(C)
        double phim = phi * (1 + 1e-9) + 2;
        if (phim < (double)p_hi) p_hi = (u128)phim;
        if (p_lo > p_hi) return;
        // p q <= UM  <=>  a p^2 - beta p + a UM <= 0,  beta = A UM - a + c
        double beta = Ad * UMd - ad + cd;
        double disc = beta * beta - 4.0 * ad * ad * UMd;
        if (disc < -1e-9 * beta * beta) return;
        if (disc < 0) disc = 0;
        double plo2 = 2.0 * ad * UMd / (beta + sqrt(disc));  // smaller root, cancellation-free form
        double plo2m = plo2 * (1 - 1e-6) - 2;
        if (plo2m > (double)p_lo) p_lo = (u128)plo2m;
        if (p_lo > p_hi) return;
        const u128 N = p_hi - p_lo + 1;
        const double bitsC = log2(Cd);
        const double dens = (p_hi < SIEVE_LIM) ? 1.0 / log((double)p_hi + 2) : 1.0 / 3.0;  // candidates per integer
        const double cost_iter = (double)N * dens * 6e-9 + 2e-7;
        const double cost_fact = fact_cost_est(bitsC);
        if (cost_iter <= cost_fact) {
            S.c2_iter_calls++;
            // iterate p over [p_lo, p_hi]:  q = (a(p+1) - c) / (A p - a)
            uint64_t ncand = 0;
            auto test = [&](u128 p) {
                ncand++;
                i128 den = A * (i128)p - a;          // > 0 as p > a/A
                i128 num = a * ((i128)p + 1) - c;    // > 0
                u128 q;
                if (!divides_u128((u128)num, (u128)den, &q)) return;
                if (q > p) check_pq(t, UM, p, q, "pq/iter");
            };
            if (p_hi < SIEVE_LIM) {
                // primes from the sieve bitset, word by word
                uint64_t lo = (uint64_t)p_lo, hi = (uint64_t)p_hi;
                if (lo <= 2 && 2 <= hi) test(2);
                if (lo < 3) lo = 3;
                if (!(lo & 1)) lo++;
                uint64_t i = lo >> 1, w = i >> 6;
                uint64_t bits = SIEVE[w] & (~(uint64_t)0 << (i & 63));
                const uint64_t wend = (hi >> 1) >> 6;
                for (;;) {
                    while (bits) {
                        uint64_t pr = (((w << 6) + __builtin_ctzll(bits)) << 1) + 1;
                        if (pr > hi) goto done_iter;
                        bits &= bits - 1;
                        test(pr);
                    }
                    if (++w > wend) break;
                    bits = SIEVE[w];
                }
            done_iter:;
            } else {
                // beyond the sieve: all p = 6k +- 1 (primality is checked only for hits)
                u128 p = p_lo;
                if (p <= 2 && 2 <= p_hi) test(2);
                if (p <= 3 && 3 <= p_hi) test(3);
                if (p < 5) p = 5;
                // p = 6k +- 1
                unsigned r6 = (unsigned)(p % 6);
                if (r6 == 0) { p += 1; r6 = 1; } else if (r6 > 1 && r6 < 5) { p += 5 - r6; r6 = 5; }
                while (p <= p_hi) {
                    test(p);
                    if (r6 == 1) { p += 4; r6 = 5; } else { p += 2; r6 = 1; }
                }
            }
            S.c2_iter_cands += ncand;
        } else {
            // factor C and enumerate its divisors x = A p - a in the admissible range
            S.c2_fact_calls++;
            auto t0 = std::chrono::steady_clock::now();
            pari_sp av = avma;
            GEN ag = i128_to_GEN(a), bg = i128_to_GEN(b), cg = i128_to_GEN(c);
            GEN C = subii(mulii(ag, addii(bg, cg)), mulii(bg, cg));
            std::vector<std::pair<u128, int>> F;
            pari_factor(C, F, true);
            u128 x_lo = (u128)(A * (i128)p_lo - a), x_hi = (u128)(A * (i128)p_hi - a);
            std::vector<u128> divs;
            enum_divisors_range(F, 0, 1, x_lo, x_hi, divs);
            for (u128 x : divs) {
                if ((x + (u128)a) % (u128)A) continue;
                u128 p = (x + (u128)a) / (u128)A;
                if (p < p_lo || p > p_hi) continue;
                i128 den = A * (i128)p - a, num = a * ((i128)p + 1) - c;
                if (num % den) continue;  // cannot happen if x | C
                u128 q = (u128)(num / den);
                if (q > p) check_pq(t, UM, p, q, "pq/fact");
            }
            set_avma(av);
            S.c2_fact_time += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        }
        return;
    }

    // general case: Alekseyev's (A p + B)(A q + B) = C with A = b - a, B = -a
    i128 B = -a;
    if (A == 0) {
        // p + q = c - 1 (here a = b = 1)
        i128 s = c - 1;
        if (s <= 4) return;
        if (s % 2) {
            if (2 >= t.lp && coprime_M(t, 2)) check_pq(t, UM, 2, (u128)(s - 2), "pq(a=b)");
        } else {
            for (uint64_t p = next_prime_ge(t.lp); (i128)p < s - (i128)p; p = next_prime_ge(p + 1))
                check_pq(t, UM, p, (u128)(s - (i128)p), "pq(a=b)");
        }
        return;
    }
    if (A < 0) { A = -A; B = -B; }
    pari_sp av = avma;
    GEN ag = i128_to_GEN(a), bg = i128_to_GEN(b), cg = i128_to_GEN(c);
    GEN C = subii(mulii(ag, addii(bg, cg)), mulii(bg, cg));
    if (signe(C) == 0) { set_avma(av); return; }
    // strict bounds (doubles, conservative)
    {
        double Ad = (double)A, Bd = (double)B, Cd = gtodouble(C), UMd = (double)UM, mp = (double)t.lp;
        double lhs_min = (Bd >= -Ad * mp) ? (Ad * mp + Bd) * (Ad * mp + Bd)
                                          : Ad * Ad * UMd + Ad * Bd * mp + Ad * Bd * UMd / mp + Bd * Bd;
        double r = sqrt(UMd);
        double lhs_max = (Bd >= 0) ? Ad * Ad * UMd + Ad * Bd * mp + Ad * Bd * UMd / mp + Bd * Bd
                                   : ((2 * Bd >= -Ad * (r + mp)) ? (Ad * r + Bd) * (Ad * r + Bd) : (Ad * mp + Bd) * (Ad * mp + Bd));
        double tol = 1e-9 * (fabs(lhs_min) + fabs(lhs_max) + fabs(Cd)) + 4;
        if (Cd < lhs_min - tol || Cd > lhs_max + tol) { set_avma(av); return; }
    }
    S.c2_fact_calls++;
    std::vector<std::pair<u128, int>> F;
    GEN Cabs = absi(C);
    pari_factor(Cabs, F, true);
    std::vector<u128> divs;
    enum_divisors_range(F, 0, 1, 1, U128_MAX, divs);
    GEN Ag = i128_to_GEN(A), Bg = i128_to_GEN(B);
    for (u128 d : divs) {
        GEN dg = i128_to_GEN((i128)d);
        GEN cof = diviiexact(C, dg);  // x*y = C for (x,y) = (d, C/d) or (-d, -C/d)
        for (int sgn = 1; sgn >= -1; sgn -= 2) {
            GEN x = sgn > 0 ? dg : negi(dg);
            GEN y = sgn > 0 ? cof : negi(cof);
            GEN pn = subii(x, Bg), qn = subii(y, Bg);
            if (signe(pn) <= 0 || signe(qn) <= 0) continue;
            if (signe(modii(pn, Ag)) || signe(modii(qn, Ag))) continue;
            u128 p, q;
            if (!GEN_to_u128(diviiexact(pn, Ag), p) || !GEN_to_u128(diviiexact(qn, Ag), q)) continue;
            check_pq(t, UM, std::min(p, q), std::max(p, q), "pq(gen)");
        }
    }
    set_avma(av);
}

// -----------------------------------------------------------------------------------------------------
// proc(t)
//   Purpose : run the shortcuts at node t, i.e. find all solutions M*n' with omega(n') = 1 (caseI) or
//             n' = p*q (caseII), respecting the lower bounds passed down by the parent.
//   Inputs  : t, a reduced node.
//   Logic   : skip if lp > U/M (no prime fits).  odd_sq (a odd, b + c odd, n' odd) forces n' to be an
//             odd square: only even k in caseI, and caseII is impossible (p*q is not a square).
//   Effects : report() for each solution found.
//   Failure : none beyond those of caseI/caseII.
// -----------------------------------------------------------------------------------------------------
static void proc(const Node& t) {
    const u128 UM = G.U / t.M;
    if (t.lp > UM) return;
    const int omg_lb = t.omg_lb;
    const int Omg_lb = std::max(t.Omg_lb, t.omg_lb);
    const bool odd_sq = (t.a & 1) && ((t.b + t.c) & 1) && t.lp > 2;
    if (omg_lb <= 1) caseI(t, UM, odd_sq, Omg_lb);
    if (!odd_sq && Omg_lb <= 2 && omg_lb <= 2) caseII(t, UM);
}

// =====================================================================================================
// Traversal and seeds
// =====================================================================================================

// Reusable child vectors, one per recursion depth (avoids an allocation per node).  The depth equals
// the number of distinct primes added, at most 22 for n < 2^95, so 256 levels are ample.
static std::vector<std::vector<Node>> CHILD_POOL(256);

// -----------------------------------------------------------------------------------------------------
// dfs(t, depth)
//   Purpose : depth-first search of the subtree rooted at t: shortcuts at t, then each child.
//   Inputs  : t, a reduced node; depth, the recursion depth (indexes CHILD_POOL).
//   Effects : S.nodes++ per node; solutions via report().
//   Failure : the recursion depth is bounded as noted above (no stack risk).
// -----------------------------------------------------------------------------------------------------
static void dfs(const Node& t, int depth) {
    S.nodes++;
    proc(t);
    std::vector<Node>& ch = CHILD_POOL[depth];
    ch.clear();
    succ(t, ch);
    // deeper levels only touch CHILD_POOL[depth+1..], so references stay valid
    for (size_t i = 0; i < ch.size(); i++) dfs(ch[i], depth + 1);
}

// -----------------------------------------------------------------------------------------------------
// make_seeds(mode)
//   Purpose : root node(s) of the search.
//   Inputs  : mode "all" (root M = 1, primes >= 2), "odd" (root M = 1, primes >= 3), or "even"
//             (roots M = 2^k for 1 <= k <= log2 U, cofactor primes >= 3).
//   Returns : the reduced seeds.  Seeds that are themselves solutions (n = 1, n = 2^k) are reported
//             here, because no parent shortcut covers them.
//   Effects : (a, b, c) are negated if a < 0, so that a > 0 throughout.
//   Failure : an unknown mode exits with status 1.
// -----------------------------------------------------------------------------------------------------
static std::vector<Node> make_seeds(const std::string& mode) {
    std::vector<Node> seeds;
    Node r;
    r.M = 1; r.a = G.a0; r.b = G.b0; r.c = G.c0; r.maxp = 0; r.omg_lb = 0; r.Omg_lb = 0; r.np = 0;
    if (r.a < 0) { r.a = -r.a; r.b = -r.b; r.c = -r.c; }
    if (mode == "all") {
        r.lp = 2;
        if (r.a == r.b + r.c) report(1, "n=1");
        if (reduce_abc(r)) seeds.push_back(r);
    } else if (mode == "odd") {
        r.lp = 3;
        if (r.a == r.b + r.c) report(1, "n=1");
        if (reduce_abc(r)) seeds.push_back(r);
    } else if (mode == "even") {
        for (int k = 1; ((u128)1 << k) <= G.U; k++) {
            Node s = r;
            s.M = (u128)1 << k; s.a = r.a * (((i128)1 << (k + 1)) - 1); s.b = r.b * ((i128)1 << k); s.lp = 3; s.maxp = 2;
            s.np = 1; s.pr[0] = 2;
            if (s.a == s.b + s.c) report(s.M, "2^k");
            if (reduce_abc(s)) seeds.push_back(s);
        }
    } else {
        fprintf(stderr, "unknown mode %s\n", mode.c_str()); exit(1);
    }
    return seeds;
}

// =====================================================================================================
// Parallel driver
// =====================================================================================================

// Task: a unit of parallel work.  kind 1: the whole subtree below `node` (dfs); kind 0: only
// proc(node).  Kind 0 is used for the upper nodes (M < split), whose children are separate tasks.
struct Task { Node node; int kind; };  // kind 0: proc() only, 1: whole subtree

// Shared: counters in an anonymous MAP_SHARED page, updated atomically by all workers.
//   next  = the next task index to claim; done = tasks finished (including resumed ones);
//   nodes / cands / facts = summed statistics for progress lines; sols = solutions (summed at exit).
struct Shared {
    std::atomic<uint64_t> next, done, nodes, cands, facts, sols;
};

// -----------------------------------------------------------------------------------------------------
// gen_tasks(t, split, tasks)
//   Purpose : cut the tree into tasks.  Nodes with M >= split become whole-subtree tasks.  Nodes with
//             M < split become proc-only tasks, and their children are processed recursively.
//   Effects : appends to `tasks` in DFS order (main() then sorts them).
//   Failure : memory grows with the number of tasks (~220 bytes each).  The split U^(1/3) gives
//             18.3M tasks for the 10^28 odd search.
// -----------------------------------------------------------------------------------------------------
static void gen_tasks(const Node& t, u128 split, std::vector<Task>& tasks) {
    if (t.M >= split) { tasks.push_back({t, 1}); return; }
    tasks.push_back({t, 0});
    std::vector<Node> ch;
    succ(t, ch);
    for (const Node& x : ch) gen_tasks(x, split, tasks);
}

// now_s(): monotonic wall-clock time in seconds.
static double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// -----------------------------------------------------------------------------------------------------
// main
//   Purpose : parse the command line, then run the search serially (-j 0) or in parallel (-j W).
//   Serial  : dfs() over the seeds; prints statistics and the sorted solution list.
//   Parallel:
//     1. Generate tasks (gen_tasks), then stable-sort by (M, lp).  Small M first means the largest
//        subtrees start first, which gives good load balance.  The order is deterministic, so task
//        indices are reproducible for checkpointing.  (-T dumps the list and exits.)
//     2. Resume: <rundir>/params.txt must match "a b c U mode split ntasks" (else exit 1).  Every task
//        id found in <rundir>/done.*.txt is marked done and skipped.
//     3. Fork W workers.  They share the sieve, task list and done flags copy-on-write, and claim task
//        indices from Shared::next.  Each worker appends "id nodes seconds" to its own
//        done.<w>.<pid>.txt, flushed every 4096 tasks, after any task > 1 s, or every 30 s.  A crash
//        loses at most the unflushed entries, and those tasks are simply redone on resume.
//     4. The parent monitors with waitpid, prints a progress line every 60 s, and reports failed
//        workers.  At the end it prints totals and the sorted solution list from solutions.txt.
//   Failure : exit 1 on usage errors, bad U, U >= 2^95, c = 0, or a params mismatch.  The run is
//             complete only if the final "tasks=" count equals the task total; a failed worker's
//             unfinished tasks need a resume.
// -----------------------------------------------------------------------------------------------------
int main(int argc, char** argv) {
    if (argc < 5) {
        fprintf(stderr,
                "usage: %s a b c U [all|odd|even] [-j workers] [-S split] [-d rundir] [-s sievelim] [-L] [-v]\n"
                "  solves a*sigma(n) = b*n + c for n <= U\n"
                "  -j W    run W forked workers (default 0 = serial)\n"
                "  -S X    subtrees rooted at M >= X become tasks (default ~U^(1/3))\n"
                "  -d DIR  run directory for checkpoints/solutions (resume if present)\n"
                "  -L      also report (verified) solutions > U found by shortcuts\n",
                argv[0]);
        return 1;
    }
    G.a0 = (i128)atoll(argv[1]); G.b0 = (i128)atoll(argv[2]); G.c0 = (i128)atoll(argv[3]);
    if (G.c0 == 0) { fprintf(stderr, "c = 0 is not supported\n"); return 1; }
    if (!parse_u128(argv[4], G.U)) { fprintf(stderr, "bad U\n"); return 1; }
    if (G.U >> 95) { fprintf(stderr, "U must be < 2^95\n"); return 1; }
    std::string mode = "all", rundir;
    const char* dumpfile = nullptr;  // -T FILE: write the task list (index kind M) and exit
    uint64_t sieve_lim = 0;
    int workers = 0;
    u128 split = 0;
    for (int i = 5; i < argc; i++) {
        std::string s = argv[i];
        if (s == "all" || s == "odd" || s == "even") mode = s;
        else if (s == "-s" && i + 1 < argc) { u128 v; parse_u128(argv[++i], v); sieve_lim = (uint64_t)v; }
        else if (s == "-j" && i + 1 < argc) workers = atoi(argv[++i]);
        else if (s == "-S" && i + 1 < argc) parse_u128(argv[++i], split);
        else if (s == "-d" && i + 1 < argc) rundir = argv[++i];
        else if (s == "-L") G.report_large = true;
        else if (s == "-T" && i + 1 < argc) dumpfile = argv[++i];
        else if (s == "-v") G.verbose = 1;
        else { fprintf(stderr, "unknown option %s\n", s.c_str()); return 1; }
    }
    if (!sieve_lim) {
        // primes up to ~2*U^(1/3) cover all wheel primes; at least 10^7, at most 2^32 (256 MB)
        double l = std::max(pow((double)G.U, 1.0 / 3) * 2, 1e7);
        sieve_lim = (uint64_t)std::min(l, 4294967296.0);
    }
    if (!split) split = (u128)std::max(10.0, pow((double)G.U, 1.0 / 3));
    pari_init(1 << 27, 1 << 20);  // 128 MB PARI stack, primes to 2^20 precomputed by PARI
    double t0 = now_s();
    build_sieve(sieve_lim);
    double tsieve = now_s() - t0;
    printf("# solving %s*sigma(n) = %s*n + %s, n <= %s, mode=%s, sieve<%llu (%.1fs)\n", i128_str(G.a0).c_str(),
           i128_str(G.b0).c_str(), i128_str(G.c0).c_str(), u128_str(G.U).c_str(), mode.c_str(),
           (unsigned long long)SIEVE_LIM, tsieve);
    fflush(stdout);
    if (!rundir.empty()) {
        mkdir(rundir.c_str(), 0755);
        SOLFD = open((rundir + "/solutions.txt").c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
    }
    double t1 = now_s();
    std::vector<Node> seeds = make_seeds(mode);

    if (workers <= 0) {
        // ---- serial search
        for (const Node& s : seeds) dfs(s, 0);
        double el = now_s() - t1;
        printf("# done in %.2fs: nodes=%llu c2iter=%llu cands=%llu c2fact=%llu (%.2fs) c1fact=%llu sols=%llu\n", el,
               (unsigned long long)S.nodes, (unsigned long long)S.c2_iter_calls, (unsigned long long)S.c2_iter_cands,
               (unsigned long long)S.c2_fact_calls, S.c2_fact_time, (unsigned long long)S.c1_fact_calls,
               (unsigned long long)S.sols);
        printf("# pops=%llu exps=%llu refine_ok=%llu children=%llu fills=%llu\n", (unsigned long long)CNT_POP,(unsigned long long)CNT_EXP,(unsigned long long)CNT_REFINE_OK,(unsigned long long)CNT_CHILD,(unsigned long long)CNT_FILL);
        printf("# solutions:");
        for (u128 s : SOLS) printf(" %s", u128_str(s).c_str());
        printf("\n");
        return 0;
    }

    // ---- parallel: generate tasks
    std::vector<Task> tasks;
    for (const Node& s : seeds) gen_tasks(s, split, tasks);
    std::stable_sort(tasks.begin(), tasks.end(), [](const Task& x, const Task& y) {
        if (x.node.M != y.node.M) return x.node.M < y.node.M;
        return x.node.lp < y.node.lp;
    });
    const uint64_t ntasks = tasks.size();
    if (dumpfile) {
        FILE* f = fopen(dumpfile, "w");
        for (uint64_t i = 0; i < ntasks; i++) fprintf(f, "%llu %d %s\n", (unsigned long long)i, tasks[i].kind, u128_str(tasks[i].node.M).c_str());
        fclose(f);
        printf("# task list written to %s\n", dumpfile);
        return 0;
    }
    uint64_t nsub = 0;
    for (auto& t : tasks) nsub += t.kind;
    printf("# %llu tasks (%llu subtrees, split M >= %s), generated in %.1fs, %d workers\n", (unsigned long long)ntasks,
           (unsigned long long)nsub, u128_str(split).c_str(), now_s() - t1, workers);
    fflush(stdout);

    // resume: read completed task ids
    std::vector<char> isdone(ntasks, 0);
    uint64_t predone = 0;
    if (!rundir.empty()) {
        std::string hdr = rundir + "/params.txt";
        char want[512];
        snprintf(want, sizeof want, "%s %s %s %s %s %s %llu\n", i128_str(G.a0).c_str(), i128_str(G.b0).c_str(),
                 i128_str(G.c0).c_str(), u128_str(G.U).c_str(), mode.c_str(), u128_str(split).c_str(),
                 (unsigned long long)ntasks);
        FILE* f = fopen(hdr.c_str(), "r");
        if (f) {
            char have[512] = {0};
            if (!fgets(have, sizeof have, f)) have[0] = 0;
            fclose(f);
            if (strcmp(have, want)) { fprintf(stderr, "rundir params mismatch:\n have %s want %s", have, want); return 1; }
        } else {
            f = fopen(hdr.c_str(), "w"); fputs(want, f); fclose(f);
        }
        DIR* d = opendir(rundir.c_str());
        struct dirent* e;
        while (d && (e = readdir(d))) {
            if (strncmp(e->d_name, "done.", 5)) continue;
            FILE* g = fopen((rundir + "/" + e->d_name).c_str(), "r");
            unsigned long long id, nn; double tt;
            char line[256];
            while (g && fgets(line, sizeof line, g))
                if (sscanf(line, "%llu %llu %lf", &id, &nn, &tt) == 3 && id < ntasks && !isdone[id]) { isdone[id] = 1; predone++; }
            if (g) fclose(g);
        }
        if (d) closedir(d);
        if (predone) printf("# resuming: %llu tasks already done\n", (unsigned long long)predone);
    }

    Shared* sh = (Shared*)mmap(nullptr, sizeof(Shared), PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANON, -1, 0);
    new (sh) Shared();
    sh->next = 0; sh->done = predone; sh->nodes = 0; sh->cands = 0; sh->facts = 0; sh->sols = 0;
    fflush(stdout);  // nothing buffered may be duplicated into the children

    std::vector<pid_t> pids;
    for (int w = 0; w < workers; w++) {
        pid_t pid = fork();
        if (pid == 0) {
            // ---- worker process
            FILE* dl = nullptr;
            if (!rundir.empty()) {
                char fn[64]; snprintf(fn, sizeof fn, "/done.%d.%d.txt", w, (int)getpid());
                dl = fopen((rundir + fn).c_str(), "a");
            }
            double lastflush = now_s();
            uint64_t unflushed = 0;
            for (;;) {
                uint64_t i = sh->next.fetch_add(1);
                if (i >= ntasks) break;
                if (isdone[i]) continue;
                uint64_t n0 = S.nodes, c0 = S.c2_iter_cands, f0 = S.c2_fact_calls;
                double ts = now_s();
                if (tasks[i].kind == 1) dfs(tasks[i].node, 0);
                else { S.nodes++; proc(tasks[i].node); }
                double te = now_s() - ts;
                sh->nodes += S.nodes - n0; sh->cands += S.c2_iter_cands - c0; sh->facts += S.c2_fact_calls - f0;
                sh->done++;
                if (dl) {
                    fprintf(dl, "%llu %llu %.3f\n", (unsigned long long)i, (unsigned long long)(S.nodes - n0), te);
                    // checkpoint in batches: a crash only loses (and later redoes) the unflushed tasks
                    if (++unflushed >= 4096 || te > 1.0 || now_s() - lastflush > 30) { fflush(dl); unflushed = 0; lastflush = now_s(); }
                }
            }
            sh->sols += S.sols;
            if (dl) fclose(dl);
            _exit(0);
        }
        pids.push_back(pid);
    }
    // ---- monitor
    int alive = workers;
    double last = now_s();
    uint64_t lastnodes = 0;
    while (alive > 0) {
        int st;
        pid_t r = waitpid(-1, &st, WNOHANG);
        if (r > 0) { alive--; if (!WIFEXITED(st) || WEXITSTATUS(st)) fprintf(stderr, "worker %d failed (status %d)\n", (int)r, st); continue; }
        usleep(200000);
        if (now_s() - last >= 60) {
            last = now_s();
            double el = last - t1;
            uint64_t dn = sh->done;
            uint64_t nn = sh->nodes.load();
            printf("# progress %.1fs: tasks %llu/%llu (%.2f%%) nodes=%llu (%.2fM/s) cands=%llu facts=%llu\n", el,
                   (unsigned long long)dn, (unsigned long long)ntasks, 100.0 * dn / ntasks, (unsigned long long)nn,
                   (nn - lastnodes) / 60.0 / 1e6, (unsigned long long)sh->cands.load(), (unsigned long long)sh->facts.load());
            lastnodes = nn;
            fflush(stdout);
        }
    }
    double el = now_s() - t1;
    printf("# done in %.2fs: tasks=%llu nodes=%llu cands=%llu c2fact=%llu\n", el, (unsigned long long)sh->done.load(),
           (unsigned long long)sh->nodes.load(), (unsigned long long)sh->cands.load(), (unsigned long long)sh->facts.load());
    // collect solutions from the run directory (workers append there); else they were printed above
    if (!rundir.empty()) {
        std::set<std::string> sols;
        FILE* f = fopen((rundir + "/solutions.txt").c_str(), "r");
        char line[512];
        while (f && fgets(line, sizeof line, f)) {
            char kind[16], num[128];
            if (sscanf(line, "%15s %127s", kind, num) == 2 && !strcmp(kind, "SOLUTION")) sols.insert(num);
            if (sscanf(line, "%15s %127s", kind, num) == 2 && !strcmp(kind, "LARGE")) printf("# large solution (> U): %s", line + 6);
        }
        if (f) fclose(f);
        std::vector<u128> v;
        for (auto& s : sols) { u128 x; parse_u128(s.c_str(), x); v.push_back(x); }
        std::sort(v.begin(), v.end());
        printf("# solutions:");
        for (u128 x : v) printf(" %s", u128_str(x).c_str());
        printf("\n");
    }
    return 0;
}
