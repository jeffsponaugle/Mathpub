/*
 * strobsq.c - exhaustive search for strobogrammatic squares with exactly D digits
 *             (OEIS A018848).  First version: simple, exact (GMP), about 10x slower
 *             than strobsq2.c.  Used for every D = 1..52 in this project.
 *
 * THE PROBLEM
 *   A number is strobogrammatic if it reads the same after a 180-degree rotation.
 *   Rotated, the digits 0, 1 and 8 stay the same, 6 and 9 swap, and 2, 3, 4, 5, 7
 *   are not digits any more.  Write a D-digit number as d[D-1] ... d[1] d[0], with
 *   d[0] the units digit.  It is strobogrammatic iff every digit is one of 0,1,6,8,9
 *   and rot(d[p]) == d[D-1-p] for every position p (pairs of digits mirror each
 *   other about the middle; a middle digit must be 0, 1 or 8).  A018848 lists the
 *   squares with this property: 0, 1, 6889 = 83^2, 69169 = 263^2, 109181601 = 10449^2.
 *
 * THE METHOD (meet in the middle on the digits of n^2)
 *   1. The low j digits of n^2 depend only on r = n mod 10^j, since
 *      n^2 == r^2 (mod 10^j).
 *   2. If n^2 is strobogrammatic, its top j digits are the rotations of its low j
 *      digits in reverse order:  T = rot(d[0]) rot(d[1]) ... rot(d[j-1]).
 *   3. So n^2 lies in [T*10^(D-j), (T+1)*10^(D-j)), and n lies in an interval
 *      [a, b] of width about 10^(D/2-j)/2; that width shrinks 10x per extra digit.
 *   A depth-first search extends r one digit at a time (10 choices).  About half
 *   of the choices make the new digit of n^2 rotatable, so about 5^j residues r
 *   survive at depth j, while the number of n == r (mod 10^j) inside [a, b] falls
 *   100x per level.  When only a few (<= 20) are left, each one is squared and
 *   tested exactly.  That happens near j = D/4, so the work grows like 5^(D/4):
 *   about 5x per four extra digits, instead of 10^(D/2) for testing every n.
 *
 * USAGE
 *   strobsq D       search all squares with exactly D decimal digits
 *   stdout:         one line "D n n^2" per strobogrammatic square found
 *   stderr:         "D=<D> done nodes=<search-tree nodes> checks=<squares tested>"
 *
 * LIMITS AND FAILURE MODES
 *   - No argument checking: running it without D reads a missing argv[1].
 *   - For D = 1 it reports 1 but misses 0: the units digit of n^2 is required to be
 *     non-zero, which is right for D >= 2 because it rotates onto the leading digit.
 *   - r and T are 64-bit, so refinement stops at j = 19 (r < 10^19); after that every
 *     n in the interval is tested.  That stays correct for any D but gets very slow
 *     above about D = 76.  buf[] limits n^2 to 399 digits.
 *   - The GMP scratch values are globals, so the search is single-threaded and
 *     cannot be split across processes (strobsq2.c can).
 *
 * BUILD
 *   cc -O2 -o strobsq strobsq.c -I/opt/homebrew/include -L/opt/homebrew/lib -lgmp
 */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;

/* rot[d] = digit d turned upside down, or -1 when d has no upside-down form. */
static const int rot[10] = {0, 1, -1, -1, -1, -1, 9, -1, 8, 6};
static int D;                            /* number of digits of the squares searched */
static u128 p10[39];                     /* p10[i] = 10^i exactly, 0 <= i <= 38 */
static mpz_t lo, hi, a, b, n, sq, tmp;   /* GMP scratch values used by rec() */
static char buf[400];                    /* decimal digits of a candidate n^2 */
static long long nodes, checks;          /* statistics: tree nodes, squares tested */

/*
 * strobo - test whether a decimal string is strobogrammatic.
 *
 * Inputs:   s  NUL-terminated string of decimal digits (no sign, no spaces).
 * Output:   1 if rot(s[i]) == s[L-1-i] for every i, i.e. s reads the same when
 *           rotated by 180 degrees; otherwise 0.  A digit 2,3,4,5 or 7 always fails
 *           (rot gives -1).  The empty string returns 1.
 * Failure:  a character other than '0'..'9' indexes rot[] out of range (undefined
 *           behaviour).  The only caller passes mpz_get_str() output of a
 *           non-negative number, which is always plain digits.
 */
static int strobo(const char *s) {
    size_t L = strlen(s);
    for (size_t i = 0; i < L; i++) if (rot[s[i] - '0'] != s[L - 1 - i] - '0') return 0;
    return 1;
}

/*
 * rec - one node of the depth-first search over the low digits of n.
 *
 * Inputs:   j  number of low digits of n fixed so far (0 <= j <= 19).
 *           r  n mod 10^j.  Invariant: the low j digits of r^2, which are also the
 *              low j digits of n^2, are all rotatable, and the lowest is non-zero.
 *           T  the top j digits of n^2 forced by the rotation symmetry:
 *              T = rot(d[0])*10^(j-1) + rot(d[1])*10^(j-2) + ... + rot(d[j-1]),
 *              where d[i] is digit i of r^2.
 *           Globals read: D, p10[].  Globals overwritten: the GMP scratch values.
 * Output:   nothing returned.  Prints "D n n^2" for every strobogrammatic square n^2
 *           with exactly D digits and n == r (mod 10^j); updates nodes and checks.
 *
 * Steps:    For j >= 3 (or j >= D) compute the exact interval of n whose square
 *           starts with T:
 *               a = ceil(sqrt(T*10^(D-j))),   b = floor(sqrt((T+1)*10^(D-j) - 1)).
 *           If it is empty, stop.  If it holds at most about 20 values n == r
 *           (mod 10^j), or j has reached D or 19, square each such n, test it with
 *           strobo(), and stop.  Otherwise try each next digit c of n:
 *           r' = r + c*10^j, keep c if digit j of r'^2 is rotatable (and, when
 *           j = 0, rotates to a non-zero leading digit), and recurse with
 *           T' = 10*T + rot(digit).  Below j = 3 the interval holds nearly every n,
 *           so the GMP work is skipped.
 *
 * Failure:  none for valid inputs.  r' = r + c*10^j < 10^19 fits in 64 bits and
 *           r'^2 < 10^38 fits in 128 bits, because refinement stops at j = 19.  The
 *           GMP globals are overwritten by every call, so rec() is not reentrant; it
 *           is finished with them before it recurses, so the recursion itself is safe.
 *           Recursion depth is at most 20.
 */
static void rec(int j, unsigned long long r, unsigned long long T) {
    nodes++;
    // r = n mod 10^j, T = top j digits of n^2 (as an integer)
    if (j >= 3 || j >= D) {
        // lo = T*10^(D-j), hi = (T+1)*10^(D-j) - 1, so n^2 must lie in [lo, hi]
        mpz_set_ui(lo, T); mpz_ui_pow_ui(tmp, 10, D - j); mpz_mul(lo, lo, tmp);
        mpz_set_ui(hi, T + 1); mpz_mul(hi, hi, tmp); mpz_sub_ui(hi, hi, 1);
        // b = floor(sqrt(hi)), a = ceil(sqrt(lo)): n must lie in [a, b]
        mpz_sqrt(b, hi);
        mpz_sqrtrem(a, tmp, lo); if (mpz_sgn(tmp)) mpz_add_ui(a, a, 1);
        if (mpz_cmp(a, b) > 0) return;
        // first n >= a with n == r mod 10^j
        mpz_ui_pow_ui(tmp, 10, j);
        mpz_sub(n, b, a); mpz_tdiv_q(sq, n, tmp);   // sq = (b - a) / 10^j ~ candidate count
        if (j >= D || j >= 19 || mpz_cmp_ui(sq, 20) <= 0) {
            // n = ceil((a - r) / 10^j) * 10^j + r, then step by 10^j up to b
            mpz_sub_ui(n, a, r); mpz_cdiv_q(n, n, tmp); mpz_mul(n, n, tmp); mpz_add_ui(n, n, r);
            for (; mpz_cmp(n, b) <= 0; mpz_add(n, n, tmp)) {
                checks++;
                mpz_mul(sq, n, n); mpz_get_str(buf, 10, sq);
                if ((int)strlen(buf) == D && strobo(buf)) { gmp_printf("%d %Zd %s\n", D, n, buf); fflush(stdout); }
            }
            if (j >= D || j >= 19) return;   // (redundant: both branches return)
            return;
        }
    }
    for (int c = 0; c < 10; c++) {
        // child residue r2 = r + c*10^j; digit j of r2^2 must be rotatable
        unsigned long long r2 = r + (unsigned long long)c * (unsigned long long)p10[j];
        u128 s = (u128)r2 * r2;
        int d = (int)((s / p10[j]) % 10);
        int t = rot[d];
        // at j = 0 the units digit rotates onto the leading digit, which cannot be 0
        if (t < 0 || (j == 0 && t == 0)) continue;
        rec(j + 1, r2, T * 10 + t);
    }
}

/*
 * main - read D, build the power-of-ten table and GMP values, search from the root.
 *
 * Inputs:   argv[1] = D, the number of digits of the squares to search.
 * Output:   solutions on stdout, one statistics line on stderr; exit status 0.
 * Failure:  argc and D are not checked (see the file header).
 */
int main(int argc, char **argv) {
    D = atoi(argv[1]);
    p10[0] = 1; for (int i = 1; i < 39; i++) p10[i] = p10[i - 1] * 10;
    mpz_inits(lo, hi, a, b, n, sq, tmp, NULL);
    rec(0, 0, 0);
    fprintf(stderr, "D=%d done nodes=%lld checks=%lld\n", D, nodes, checks);
    return 0;
}
