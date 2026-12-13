// carm_ref.c -- REFERENCE implementation (clarity over speed).
//
// Counts Carmichael numbers n < B = 10^e, split by number of digits and by
// number of prime factors.  Everything here is exact; the only "filter" is a
// base-2 Fermat test, which every Carmichael number passes, and every number
// that is reported is proven Carmichael by complete factorisation + Korselt.
//
// Search tree: node P = product of the k smallest primes of n (a "preproduct"),
// L = lambda(P), rs = P^-1 mod L, p = largest prime of P, A = floor((B-1)/P).
// Any Carmichael n = P*R has R == rs (mod L), R <= A.
//
//   visit(node):
//     N = #{R == rs mod L, R <= A};  N == 0  -> prune.
//     Kq = #primes in (p, sqrt A].   Kq == 0 -> only R = prime is possible.
//     P >= X0 and N <= c*Kq -> "AP scan": test every R in the progression.
//     else expand:
//        single-prime completions  R = r        (r-1 | P-1)
//        P >= X0: children q in (p, sqrt A]     (unified q-loop)
//        P <  X0: children q in (p, cbrt A]  +  D-Delta method for R = q*r, q > cbrt A
//
// usage: carm_ref e [X0] [c] [dump]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

typedef unsigned __int128 u128;
typedef __int128 i128;
typedef uint64_t u64;
typedef uint32_t u32;

static u128 BMAX;
static double X0d = 1e7, CTHR = 0.1;
static int dump = 0;

// ---------- primes ----------
static u32 *primes; static size_t nprimes; static u64 plim;
static void make_primes(u64 lim) {
    plim = lim;
    u64 n = lim / 2 + 1;
    uint8_t *s = calloc(n, 1);
    for (u64 i = 1; (2 * i + 1) * (2 * i + 1) <= lim; i++)
        if (!s[i]) for (u64 j = 2 * i * (i + 1); j < n; j += 2 * i + 1) s[j] = 1;
    size_t cnt = 1;
    for (u64 i = 1; i < n; i++) if (!s[i] && 2 * i + 1 <= lim) cnt++;
    primes = malloc((cnt + 1) * sizeof(u32));
    primes[0] = 2; nprimes = 1;
    for (u64 i = 1; i < n; i++) if (!s[i] && 2 * i + 1 <= lim) primes[nprimes++] = (u32)(2 * i + 1);
    free(s);
}
// index of first prime > x
static size_t pidx_gt(u64 x) {
    if (x >= plim) { if (x > plim) { fprintf(stderr, "prime table too small (%llu > %llu)\n", (unsigned long long)x, (unsigned long long)plim); exit(1); } return nprimes; }
    size_t lo = 0, hi = nprimes;
    while (lo < hi) { size_t m = (lo + hi) / 2; if (primes[m] <= x) lo = m + 1; else hi = m; }
    return lo;
}

// ---------- arithmetic ----------
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u128 mulmod(u128 a, u128 b, u128 m) {
    a %= m; b %= m;
    if (m <= ((u128)1 << 64)) return a * b % m;
    u128 r = 0;
    while (b) { if (b & 1) { r += a; if (r >= m) r -= m; } a += a; if (a >= m) a -= m; b >>= 1; }
    return r;
}
// inverse of a mod m (m > 1), returns 0 if not invertible
static u128 invmod(u128 a, u128 m) {
    i128 t0 = 0, t1 = 1; u128 r0 = m, r1 = a % m;
    while (r1) { u128 q = r0 / r1; u128 r2 = r0 - q * r1; i128 t2 = t0 - (i128)q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    if (r0 != 1) return 0;
    if (t0 < 0) t0 += (i128)m;
    return (u128)t0;
}
static u64 isqrt128(u128 x) {
    u64 r = (u64)sqrtl((long double)x);
    while ((u128)r * r > x) r--;
    while ((u128)(r + 1) * (r + 1) <= x) r++;
    return r;
}
static u64 icbrt128(u128 x) {
    u64 r = (u64)cbrtl((long double)x);
    while ((u128)r * r * r > x) r--;
    while ((u128)(r + 1) * (r + 1) * (r + 1) <= x) r++;
    return r;
}
static u64 powmod64(u64 b, u128 e, u64 m) {
    u64 r = 1 % m; b %= m;
    while (e) { if (e & 1) r = (u64)((u128)r * b % m); b = (u64)((u128)b * b % m); e >>= 1; }
    return r;
}
static int is_prime64(u64 n) {
    if (n < 2) return 0;
    static const u64 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if (n == sp[i]) return 1; if (n % sp[i] == 0) return 0; }
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) { // bases 2..37 are deterministic for all n < 2^64
        u64 x = powmod64(sp[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int comp = 1;
        for (int j = 1; j < s; j++) { x = (u64)((u128)x * x % n); if (x == n - 1) { comp = 0; break; } }
        if (comp) return 0;
    }
    return 1;
}

// ---------- output ----------
#define MAXDIG 40
#define MAXK 32
static u64 counts[MAXDIG][MAXK];
static u64 total;
static u128 *found; static size_t nfound, capfound;
static u64 st_nodes, st_exp, st_apnodes, st_apcand, st_fermat_pass, st_qunits, st_alpha, st_dd;

static void print_u128(FILE *f, u128 x) {
    char buf[48]; int i = 47; buf[i] = 0;
    if (x == 0) buf[--i] = '0';
    while (x) { buf[--i] = '0' + (int)(x % 10); x /= 10; }
    fputs(buf + i, f);
}
static void emit(u128 n, int d) {
    int dig = 0; u128 t = n; while (t) { dig++; t /= 10; }
    counts[dig][d]++; total++;
    if (nfound == capfound) { capfound = capfound ? 2 * capfound : 1 << 16; found = realloc(found, capfound * sizeof(u128)); }
    found[nfound++] = n;
    if (dump) { print_u128(stdout, n); printf(" %d\n", d); }
}

// ---------- completions ----------
// single prime completion: n = P*r, r == rs mod L, r > p, r <= A, r-1 | P-1
static void alpha(u128 P, u128 L, u128 rs, u32 p, int k, u128 A) {
    u128 lim = A < P ? A : P;
    for (u128 r = rs; r <= lim; r += L) {
        st_alpha++;
        if (r <= p) continue;
        if ((P - 1) % (r - 1) != 0) continue;
        if (r >> 64) continue; // a prime factor of n is < sqrt(n) < 2^64
        if (!is_prime64((u64)r)) continue;
        emit(P * r, k + 1);
    }
}

// full verification of n = P*R: R squarefree, all primes > p, Korselt for primes of R
static void verify_emit(u128 P, u64 R, u32 p, int k) {
    u128 n = P * R; u64 x = R; int w = 0;
    for (size_t i = 0; i < nprimes && (u64)primes[i] * primes[i] <= x; i++) {
        u32 q = primes[i];
        if (x % q == 0) {
            x /= q;
            if (x % q == 0) return;            // not squarefree
            if (q <= p) return;                // belongs to another branch (or shares a prime with P)
            if ((n - 1) % (q - 1) != 0) return;
            w++;
        }
    }
    if (x > 1) { // remaining cofactor: prime if below plim^2
        if ((u128)plim * plim < x && !is_prime64(x)) { fprintf(stderr, "verify: cofactor beyond table\n"); exit(1); }
        if (x <= p) return;
        if ((n - 1) % (x - 1) != 0) return;
        w++;
    }
    emit(n, k + w);
}

static void apscan(u128 P, u128 L, u128 rs, u32 p, int k, u128 A) {
    st_apnodes++;
    if (A >> 63) { fprintf(stderr, "apscan with A >= 2^63\n"); exit(1); }
    for (u128 R128 = rs; R128 <= A; R128 += L) {
        u64 R = (u64)R128;
        if (R <= p) continue;
        st_apcand++;
        u128 n = P * R;
        if (powmod64(2, n - 1, R) != 1) continue;
        st_fermat_pass++;
        verify_emit(P, R, p, k);
    }
}

// D-Delta method: all (q, r) primes, q in (qlo, qhi], r > q, P*q*r <= BMAX, Carmichael.
static u32 *spf; static u64 spf_lim;
static int factor_small(u64 x, u64 *pr, int *ex) { // via spf table
    int nf = 0;
    while (x > 1) { u64 f = spf[x]; int e = 0; while (x % f == 0) { x /= f; e++; } pr[nf] = f; ex[nf++] = e; }
    return nf;
}
static void ddelta(u128 P128, u128 L, u32 p, int k, u128 A, u64 qlo, u64 qhi) {
    u64 P = (u64)P128;
    u64 pr1[16]; int ex1[16]; int nf1 = factor_small(P - 1, pr1, ex1);
    for (u64 D = 2; D < P; D++) {
        if (gcd64(D, P) != 1) continue;
        st_dd++;
        // merged factorisation of (P-1)(P+D)
        u64 pr[32]; int ex[32]; int nf = nf1;
        memcpy(pr, pr1, sizeof(u64) * nf1); memcpy(ex, ex1, sizeof(int) * nf1);
        u64 pr2[16]; int ex2[16]; int nf2 = factor_small(P + D, pr2, ex2);
        for (int i = 0; i < nf2; i++) {
            int j; for (j = 0; j < nf1; j++) if (pr[j] == pr2[i]) { ex[j] += ex2[i]; break; }
            if (j == nf1) { pr[nf] = pr2[i]; ex[nf++] = ex2[i]; }
        }
        // enumerate divisors dv = q-1 with dv+1 in (qlo, qhi]
        int e[32]; memset(e, 0, sizeof e);
        u128 dv = 1;
        for (;;) {
            if (dv >= qlo && dv < qhi) {
                u64 q = (u64)dv + 1;
                u128 Pq1 = (u128)P * q - 1;
                if (Pq1 % D == 0) {
                    u128 r = Pq1 / D + 1;
                    if (r > q && r <= A / q && !(r >> 64) && is_prime64(q) && is_prime64((u64)r)) {
                        u128 n = (u128)P * q * r;
                        if ((n - 1) % L == 0 && (n - 1) % (q - 1) == 0 && (n - 1) % (r - 1) == 0) emit(n, k + 2);
                    }
                }
            }
            // odometer
            int i = 0;
            for (; i < nf; i++) {
                if (e[i] < ex[i] && dv * pr[i] < qhi) { e[i]++; dv *= pr[i]; break; }
                while (e[i] > 0) { dv /= pr[i]; e[i]--; }
            }
            if (i == nf) break;
        }
    }
}

static void visit(u128 P, u128 L, u128 rs, u32 p, int k);

static void child(u128 P, u128 L, u32 q, int k) {
    u64 m = q - 1;
    if (gcd64((u64)(P % m), m) != 1) return; // q not admissible
    u64 g = gcd64((u64)(L % m), m);
    u128 L2 = L / g * m;
    u128 rs2 = invmod(mulmod(P, q, L2), L2);
    if (rs2 == 0) { fprintf(stderr, "unexpected non-invertible\n"); exit(1); }
    visit(P * q, L2, rs2, q, k + 1);
}

static void visit(u128 P, u128 L, u128 rs, u32 p, int k) {
    u128 A = BMAX / P;
    st_nodes++;
    if (rs > A) return;                       // no R at all in the progression
    u128 N = (A - rs) / L + 1;
    u64 sqA = isqrt128(A);
    if (sqA <= p) { if (k >= 2) alpha(P, L, rs, p, k, A); return; }   // R must be a single prime
    size_t i0 = pidx_gt(p);
    if ((double)P >= X0d) {
        size_t i1 = pidx_gt(sqA), Kq = i1 - i0;
        if (Kq == 0) { if (k >= 2) alpha(P, L, rs, p, k, A); return; }
        if ((double)N <= CTHR * (double)Kq) { apscan(P, L, rs, p, k, A); return; }
        st_exp++;
        if (k >= 2) alpha(P, L, rs, p, k, A);
        st_qunits += Kq;
        for (size_t i = i0; i < i1; i++) child(P, L, primes[i], k);
    } else {
        st_exp++;
        if (k >= 2) alpha(P, L, rs, p, k, A);
        u64 cbA = icbrt128(A);
        size_t ic = cbA > p ? pidx_gt(cbA) : i0;
        for (size_t i = i0; i < ic; i++) child(P, L, primes[i], k);
        u64 qlo = cbA > p ? cbA : p;
        if (sqA > qlo) ddelta(P, L, p, k, A, qlo, sqA);
    }
}

static int cmp128(const void *a, const void *b) { u128 x = *(const u128 *)a, y = *(const u128 *)b; return x < y ? -1 : x > y; }

int main(int argc, char **argv) {
    int e = argc > 1 ? atoi(argv[1]) : 12;
    if (argc > 2) X0d = atof(argv[2]);
    if (argc > 3) CTHR = atof(argv[3]);
    if (argc > 4) dump = atoi(argv[4]);
    u128 B = 1; for (int i = 0; i < e; i++) B *= 10;
    BMAX = B - 1;
    // prime table: q-loop needs primes up to sqrt(BMAX/P) for the smallest P >= X0 (>= 3)
    double x0 = X0d < 3 ? 3 : X0d;
    u64 need = (u64)sqrtl((long double)BMAX / x0) + 10;
    u64 cb = icbrt128(BMAX) + 10; if (need < cb) need = cb;
    if (need < 100000) need = 100000;
    make_primes(need);
    // spf table for D-Delta (numbers up to 2*X0)
    spf_lim = X0d < 2 ? 4 : (u64)(2 * X0d) + 4;
    { u128 lim2 = BMAX; if ((u128)spf_lim > lim2) spf_lim = (u64)lim2 + 4; }
    spf = calloc(spf_lim + 1, sizeof(u32));
    for (u64 i = 2; i <= spf_lim; i++) if (!spf[i]) for (u64 j = i; j <= spf_lim; j += i) if (!spf[j]) spf[j] = (u32)i;

    u64 c3 = icbrt128(BMAX);
    for (size_t i = 1; i < nprimes && primes[i] <= c3; i++) {
        u32 q = primes[i];
        visit((u128)q, (u128)(q - 1), 1, q, 1);
    }
    // duplicates?
    qsort(found, nfound, sizeof(u128), cmp128);
    size_t dups = 0; for (size_t i = 1; i < nfound; i++) if (found[i] == found[i - 1]) dups++;
    fprintf(stderr, "B=1e%d X0=%g c=%g: total=%llu dups=%zu\n", e, X0d, CTHR, (unsigned long long)total, dups);
    fprintf(stderr, "nodes=%llu expanded=%llu apnodes=%llu apcand=%llu fermat_pass=%llu qunits=%llu alpha=%llu dd=%llu\n",
            (unsigned long long)st_nodes, (unsigned long long)st_exp, (unsigned long long)st_apnodes, (unsigned long long)st_apcand,
            (unsigned long long)st_fermat_pass, (unsigned long long)st_qunits, (unsigned long long)st_alpha, (unsigned long long)st_dd);
    // cumulative table
    u64 cum[MAXK]; memset(cum, 0, sizeof cum); u64 ctot = 0;
    printf("# n  C(10^n)  by number of prime factors 3..\n");
    for (int dig = 1; dig <= e; dig++) {
        for (int d = 0; d < MAXK; d++) { cum[d] += counts[dig][d]; ctot += counts[dig][d]; }
        printf("%2d %12llu ", dig, (unsigned long long)ctot);
        for (int d = 3; d < 16; d++) printf(" %llu", (unsigned long long)cum[d]);
        printf("\n");
    }
    return dups != 0;
}
