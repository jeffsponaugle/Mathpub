/*
 * strobsq2.c - fast exhaustive search for strobogrammatic squares n^2 with exactly
 *              D digits (OEIS A018848).  CPU only, no GMP.  Used for D = 53..60.
 *
 * Digits 0,1,8 map to themselves and 6<->9 under 180-degree rotation; 2,3,4,5,7 have
 * no rotated form.  See strobsq.c for the problem statement.
 *
 * METHOD
 *   Depth-first over r = n mod 10^j: the low j digits of r^2 (= low j digits of n^2)
 *   must be rotatable, and their rotation fixes the top j digits T of n^2, so
 *   n lies in [sqrt(T*10^(D-j)), sqrt((T+1)*10^(D-j))).  Once that interval holds
 *   only a few n == r (mod 10^j) we enumerate them as n = q*10^j + r:
 *     - digit j of n^2 depends only on q mod 10 (table lookup);
 *     - digit D-1-j of n^2 comes from delta = n^2 - T*10^(D-j) evaluated in double
 *       as e0 + A*k + C*k^2, where e0 is computed exactly in 256-bit binary;
 *     - the rare survivors are verified exactly in base-10^9 limbs.
 *
 *   Every step is cheap:
 *   - Tree nodes (rec) carry H = floor(r^2 / 10^j) instead of squaring r.  For the
 *     child r' = r + c*10^j,
 *         floor(r'^2 / 10^j) = H + 2*r*c + c^2*10^j            (exactly),
 *     so the child's new digit j of n^2 is that value mod 10 and its H is that
 *     value / 10: one 64-bit multiply-add per child.
 *   - Leaves (leaf) test about 1 candidate in 20 exactly; the rest are rejected by
 *     the q mod 10 table (half) or by the double-precision top-digit test (9/10 of
 *     the rest).
 *
 * FLOATING POINT (why no solution can be lost)
 *   - The interval ends come from double sqrt.  The q-range is widened by a margin
 *     of 1e-15 relative.  The worst-case relative error of (a - r)/10^j, including
 *     the rounding in dp10[] above 10^22, is 5.6e-16, so the margin covers it 1.8x.
 *   - In leaf(), delta/10^(D-1-j) carries an absolute error near 1e-14.  Values
 *     within 1e-6 of a digit boundary count as ambiguous and go to fullcheck().
 *   - fullcheck() is exact.  So rounding can only cost time, never a solution.
 *
 * SPLITTING
 *   "strobsq2 D parts index" visits only the subtrees rooted at depth splitdepth (7)
 *   whose visiting order number is == index (mod parts).  The traversal order is
 *   deterministic, so running index = 0 .. parts-1 (e.g. in parallel) covers the
 *   search exactly once.
 *
 * USAGE
 *   strobsq2 D [parts index [leafK]]        (3 <= D <= 72; D = 1, 2 are special-cased)
 *   stdout:  "D n n^2" for each strobogrammatic square found
 *   stderr:  "D=.. part=i/p done nodes=.. leaves=.. checks=.." (statistics)
 *   leafK:   leaf when the interval holds <= leafK candidates per residue (default 64)
 *
 *   Work grows like 5^(D/4) (x5 per four digits).  D = 50 took about 15 s on one
 *   core of an Apple M4 Max (measured while other jobs were running, so rough).
 *
 * FAILURE MODES
 *   - D > 72 is refused (n < 10^36 must fit in 128 bits and n^2 in 8 limbs of 10^9).
 *   - A q-range above 1.8e19 exits with "overflow" (a guard; not reached for D <= 72).
 *   - parts, index and leafK are not validated: index >= parts searches nothing, and
 *     for very small D the leaves occur above the split depth, so every part repeats
 *     the whole search (duplicates, never omissions).
 *   - A search that finds nothing prints nothing on stdout.  Only the "done" line on
 *     stderr shows that a run (or part) finished; a killed run leaves no such line.
 *
 * BUILD
 *   cc -O3 -mcpu=native -o strobsq2 strobsq2.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
typedef unsigned __int128 u128;
typedef uint64_t u64;
#define B 1000000000ULL                  /* limb base for exact decimal arithmetic */
/* rot[d] = digit d turned upside down, or -1 when d has no upside-down form. */
static const int rot[10] = {0, 1, -1, -1, -1, -1, 9, -1, 8, 6};
/* D: digits of the squares searched; parts/part: this process searches part
   number `part` of `parts` (see SPLITTING); splitdepth: depth where the split happens */
static int D, parts = 1, part = 0, splitdepth = 7;
static double leafK = 64;                /* leaf when <= leafK candidates per residue */
static u128 p10[39];                     /* p10[i] = 10^i exactly, i <= 38 */
static double dp10[80];                  /* 10^i in double (exact up to 10^22) */
static long long nodes, leaves, checks, splitctr;  /* statistics; split counter */

// ---- exact base-10^9 arithmetic (final verification only) ----
//
// Numbers are arrays of 8 "limbs" in base 10^9, least significant first, so limb k
// holds decimal digits 9k .. 9k+8.  8 limbs hold any number below 10^72.

/*
 * digit - decimal digit p of a base-10^9 limb number.
 *
 * Inputs:   s  limbs, least significant first;  p  digit position (0 = units).
 * Output:   the digit, 0..9.
 * Failure:  no bounds check; p must be < 72 for the 8-limb arrays used here.
 */
static inline int digit(const u64 *s, int p) {
    static const u64 pw[9] = {1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000};
    return (int)((s[p / 9] / pw[p % 9]) % 10);
}

/*
 * tolimbs - convert a 128-bit integer to 8 base-10^9 limbs.
 *
 * Inputs:   x  any 128-bit value (< 3.5e38, so at most 5 limbs are non-zero).
 * Outputs:  l[0..7]  the limbs, least significant first.
 * Failure:  none; l must have room for 8 values.
 */
static void tolimbs(u128 x, u64 *l) {
    for (int k = 0; k < 8; k++) { l[k] = (u64)(x % B); x /= B; }
}

/*
 * square - exact square of a limb number below 10^36.
 *
 * Inputs:   n  limbs; only n[0..3] are read, so n must be < 10^36 (true for D <= 72).
 * Outputs:  t[0..7] = n^2 (< 10^72, fits exactly).
 * Failure:  if n >= 10^36 its limbs n[4..] are silently ignored and t is wrong.
 *           Overflow cannot occur: each step adds at most (10^9-1)^2 + 2*10^9 < 2^64.
 */
static void square(const u64 *n, u64 *t) { // n < 10^36 (4 limbs), t gets 8 limbs
    for (int k = 0; k < 8; k++) t[k] = 0;
    for (int a = 0; a < 4; a++) {
        if (!n[a]) continue;
        u64 carry = 0;
        for (int b = 0; b < 4; b++) {
            u64 v = n[a] * n[b] + t[a + b] + carry;
            t[a + b] = v % B; carry = v / B;
        }
        for (int k = a + 4; carry; k++) { u64 v = t[k] + carry; t[k] = v % B; carry = v / B; }
    }
}

/*
 * printlimbs - print an 8-limb number in decimal, without leading zeros.
 *
 * Inputs:   l  limbs, least significant first.   Output: the digits on stdout.
 * Failure:  none (zero prints as "0").
 */
static void printlimbs(const u64 *l) {
    int i = 7; while (i > 0 && !l[i]) i--;
    printf("%llu", (unsigned long long)l[i]);
    for (i--; i >= 0; i--) printf("%09llu", (unsigned long long)l[i]);
}

/*
 * fullcheck - exact test of one candidate; prints it if n^2 is a D-digit
 *             strobogrammatic number.
 *
 * Inputs:   nv  the candidate n (< 10^36).
 *           j   the low j digit pairs are already known to match, so they are
 *               compared last (pairs from p = j outward usually fail first).
 * Output:   prints "D n n^2" on success; always increments checks.
 * Failure:  none.  n^2 must have exactly D digits (top digit non-zero, nothing above).
 */
static void fullcheck(u128 nv, int j) { // low j digit pairs already match
    checks++;
    u64 n[8], s[8];
    tolimbs(nv, n);
    square(n, s);
    int top = D - 1, topl = top / 9;      // position and limb of the leading digit
    for (int k = topl + 1; k < 8; k++) if (s[k]) return;      // more than D digits
    if (s[topl] >= (u64)dp10[(top % 9) + 1]) return;          // more than D digits
    if (digit(s, top) == 0) return;                           // fewer than D digits
    for (int p = j; p <= top - p; p++) if (rot[digit(s, p)] != digit(s, top - p)) return;
    for (int p = 0; p < j && p <= top - p; p++) if (rot[digit(s, p)] != digit(s, top - p)) return;
    printf("%d ", D); printlimbs(n); printf(" "); printlimbs(s); printf("\n");
    fflush(stdout);
}

// ---- 256-bit binary helpers for the per-leaf setup (no divisions) ----

/* Unsigned 256-bit integer, four 64-bit words, least significant first. */
typedef struct { u64 w[4]; } u256;
/* P10b[e] = 10^e as a u256.  Exact for e <= 77; 10^78 and 10^79 wrap around
   (2^256 ~ 1.16e77) and are never used (indices stay <= D <= 72). */
static u256 P10b[80]; // 10^e in binary

/*
 * mul256_u64 - multiply a 256-bit number by a 64-bit number.
 *
 * Inputs:   a  256-bit value;  m  64-bit multiplier.
 * Outputs:  *r = a*m mod 2^256.  r may be the same object as a.
 * Failure:  bits beyond 256 are silently dropped; callers keep products below 10^77
 *           (powers of ten, and T*10^(D-j) < 10^72).
 */
static void mul256_u64(const u256 *a, u64 m, u256 *r) {
    u128 c = 0;
    for (int k = 0; k < 4; k++) { c += (u128)a->w[k] * m; r->w[k] = (u64)c; c >>= 64; }
}

/*
 * sq128 - exact 256-bit square of a 128-bit number.
 *
 * Inputs:   x  any 128-bit value.     Outputs: *r = x^2 exactly.
 * Failure:  none.  The partial sums stay below 3*2^64 (t) and 2^65 + 2^64 (t2),
 *           which fit in 128 bits.
 */
static void sq128(u128 x, u256 *r) {
    u64 lo = (u64)x, hi = (u64)(x >> 64);
    u128 ll = (u128)lo * lo, lh = (u128)lo * hi, hh = (u128)hi * hi;
    u128 t = (ll >> 64) + (u64)lh + (u64)lh;
    r->w[0] = (u64)ll;
    r->w[1] = (u64)t;
    u128 t2 = (t >> 64) + (lh >> 64) + (lh >> 64) + (u64)hh;
    r->w[2] = (u64)t2;
    r->w[3] = (u64)((t2 >> 64) + (hh >> 64));
}

/*
 * diff256 - signed difference of two 256-bit numbers, as a double.
 *
 * Inputs:   a, b  256-bit values.
 * Output:   a - b rounded to double.  The difference is formed exactly, then
 *           converted with at most 4 roundings (relative error < 5e-16); the result
 *           is exact whenever |a - b| < 2^53.
 * Failure:  none.
 */
static double diff256(const u256 *a, const u256 *b) { // (a - b) as a double
    int cmp = 0;
    for (int k = 3; k >= 0 && !cmp; k--) if (a->w[k] != b->w[k]) cmp = a->w[k] > b->w[k] ? 1 : -1;
    if (!cmp) return 0;
    const u256 *x = cmp > 0 ? a : b, *y = cmp > 0 ? b : a;   // x >= y
    u64 d[4], br = 0;
    for (int k = 0; k < 4; k++) {
        u64 xv = x->w[k], yv = y->w[k];
        d[k] = xv - yv - br;
        br = (xv < yv) || (xv - yv < br);
    }
    double r = 0;
    for (int k = 3; k >= 0; k--) r = r * 18446744073709551616.0 + (double)d[k];
    return cmp * r;
}

// ---- search ----

/*
 * leaf - enumerate and filter the candidates n = q*10^j + r, q0 <= q <= q1.
 *
 * Inputs:   j       number of low digits fixed (the depth of this leaf), j <= 17.
 *           r       n mod 10^j; the low j digits of n^2 are rotatable.
 *           H       floor(r^2 / 10^j), so digit j of n^2 = (H + 2*r*(q mod 10)) mod 10.
 *           T       the top j digits that n^2 must have (rotation of its low digits).
 *           q0, q1  range of q that covers the interval for n (with safety margin).
 * Output:   none returned; passes survivors to fullcheck(), which prints solutions;
 *           increments leaves.
 *
 * Method:   For each q, the required top digit is need[q mod 10] = rot(digit j of
 *           n^2); -1 means digit j is not rotatable and the candidate is skipped.
 *           Otherwise compute x = delta / 10^(D-1-j), where for n = n0 + k*10^j
 *               delta(k) = n^2 - T*10^(D-j) = e0 + A*k + C*k^2,
 *               e0 = n0^2 - T*10^(D-j) (exact), A = 2*n0*10^j, C = 10^(2j).
 *           The top j digits of n^2 equal T iff 0 <= x < 10, and then floor(x) is
 *           digit D-1-j, which must equal need[].  Within 1e-6 of a boundary the
 *           test is treated as passed.
 * Failure:  none for D <= 72: n0 + k*10^j < 10^36 fits in 128 bits, and the
 *           double error (~1e-14 in x) is far inside the 1e-6 tolerance.
 */
static void leaf(int j, u64 r, u64 H, u64 T, u64 q0, u64 q1) {
    leaves++;
    int need[10]; // required digit D-1-j of n^2 for each q mod 10, or -1
    for (int c = 0; c < 10; c++) need[c] = rot[(H + 2 * (r % 10) * c) % 10];
    u128 n0 = (u128)q0 * p10[j] + r;                 // first candidate
    u256 sq, L;
    sq128(n0, &sq);
    mul256_u64(&P10b[D - j], T, &L);                 // L = T*10^(D-j)
    double e0 = diff256(&sq, &L);                    // e0 = n0^2 - T*10^(D-j)
    double M = dp10[j];
    double A = 2 * ((double)q0 * M + (double)r) * M, C = M * M, inv = 1.0 / dp10[D - 1 - j];
    int c = (int)(q0 % 10);                          // q mod 10, advanced with k
    u64 K = q1 - q0;
    for (u64 k = 0; k <= K; k++, c = (c == 9 ? 0 : c + 1)) {
        if (need[c] < 0) continue;
        double kd = (double)k;
        double x = (e0 + kd * (A + C * kd)) * inv; // = delta / 10^(D-1-j)
        if (x < -1e-6 || x >= 10 + 1e-6) continue;  // top j digits are not T
        double f = floor(x);
        if (x - f > 1e-6 && f + 1 - x > 1e-6 && (int)f != need[c]) continue;
        fullcheck(n0 + (u128)k * p10[j], j);
    }
}

/*
 * rec - one node of the depth-first search over the low digits of n.
 *
 * Inputs:   j  number of low digits of n fixed so far (0 <= j <= 17).
 *           r  n mod 10^j; the low j digits of r^2 are rotatable, the lowest non-zero.
 *           H  floor(r^2 / 10^j)  (< 10^j).
 *           T  the top j digits of n^2 forced by rotation (as in strobsq.c).
 *           Globals: D, leafK, parts/part/splitdepth, the power tables.
 * Output:   none returned; searches the subtree and reports solutions via leaf().
 *
 * Steps:    1. If this node is at the split depth and belongs to another part, skip it.
 *           2. From j >= 2 and close enough to j ~ D/4 (4j + 8 >= D; shallower
 *              intervals are always much wider than leafK), compute the interval
 *              [a, b] for n in double.  If it holds <= leafK values of q, or j >= 17,
 *              or 2j >= D, convert it to a q-range with a safety margin and call leaf().
 *           3. Otherwise extend r by each digit c whose new digit of n^2 is
 *              rotatable (non-zero at j = 0) and recurse.
 * Failure:  exits with "overflow" if the q-range exceeds 64 bits (not reached for
 *           D <= 72).  X = H + 2rc + c^2*10^j < 100*10^j stays below 2^64 for j <= 17,
 *           which is why leaves are forced at j = 17.  Recursion depth <= 18.
 */
// r = n mod 10^j, H = floor(r^2 / 10^j), T = top j digits of n^2.
static void rec(int j, u64 r, u64 H, u64 T) {
    nodes++;
    if (j == splitdepth && parts > 1 && (splitctr++ % parts) != part) return;
    if (j >= 2 && 4 * j + 8 >= D) { // the interval is still wide before j ~ D/4
        double lo = (double)T * dp10[D - j], hi = (double)(T + 1) * dp10[D - j];
        double a = sqrt(lo), b = sqrt(hi), M = dp10[j];
        if ((b - a) / M <= leafK || j >= 17 || 2 * j >= D) {
            double margin = b * 1e-15 / M + 1e-9; // double sqrt error; leaf re-checks the window
            double qa = floor((a - (double)r) / M - margin), qb = ceil((b - (double)r) / M + margin);
            if (qa < 0) qa = 0;
            if (qb > 1.8e19) { fprintf(stderr, "overflow\n"); exit(1); }
            if (qb >= qa) leaf(j, r, H, T, (u64)qa, (u64)qb);
            return;
        }
    }
    u64 Mj = (u64)p10[j];
    for (int c = 0; c < 10; c++) {
        // floor((r + c*10^j)^2 / 10^j) = H + 2rc + c^2*10^j   (< 10^19 for j <= 17)
        u64 X = H + 2 * r * c + (u64)(c * c) * Mj;
        int t = rot[X % 10];
        // at j = 0 the units digit rotates onto the leading digit, which cannot be 0
        if (t < 0 || (j == 0 && t == 0)) continue;
        rec(j + 1, r + c * Mj, X / 10, T * 10 + t);
    }
}

/*
 * main - parse arguments, build the power-of-ten tables, run the search.
 *
 * Inputs:   argv: D [parts index [leafK]]  (see USAGE).
 * Output:   solutions on stdout, one statistics line on stderr.  Exit status 0, or 1
 *           for a missing D or D > 72.
 * Failure:  parts/index/leafK are not validated (see FAILURE MODES).  D = 1 and 2
 *           are answered directly (0 and 1 for D = 1, nothing for D = 2), because
 *           the general search assumes a non-zero units digit.
 */
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s D [parts index [leafK]]\n", argv[0]); return 1; }
    D = atoi(argv[1]);
    if (argc > 3) { parts = atoi(argv[2]); part = atoi(argv[3]); }
    if (argc > 4) leafK = atof(argv[4]);
    p10[0] = 1; for (int i = 1; i < 39; i++) p10[i] = p10[i - 1] * 10;
    dp10[0] = 1; for (int i = 1; i < 80; i++) dp10[i] = dp10[i - 1] * 10;
    P10b[0].w[0] = 1; for (int i = 1; i < 80; i++) mul256_u64(&P10b[i - 1], 10, &P10b[i]);
    if (D > 72) { fprintf(stderr, "D too large\n"); return 1; }
    if (D <= 2) { // 0 and 1; no 2-digit terms
        if (D == 1 && part == 0) printf("1 0 0\n1 1 1\n");
        return 0;
    }
    rec(0, 0, 0, 0);
    fprintf(stderr, "D=%d part=%d/%d done nodes=%lld leaves=%lld checks=%lld\n",
            D, part, parts, nodes, leaves, checks);
    return 0;
}
