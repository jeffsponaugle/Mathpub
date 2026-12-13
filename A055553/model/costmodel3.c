// Cost model for Carmichael tabulation below B.
// Walks the prefix tree (P = product of the smallest primes of n) and
// accumulates the work a real search would do under a given policy,
// WITHOUT testing any candidates.  Used to pick a strategy and to
// extrapolate the cost of B = 10^25.
//
// Node (P, L=lambda(P), p=largest prime).  A = (B-1)/P is the room for R.
// N = A/L = number of candidates R = r* + kL <= A (lambda-sieve length).
//
// Policy:
//   if N <= max(T, c * Kq)  -> "AP leaf": scan the N candidates directly.
//   else expand:
//      children q in (p, cbrt(A)]           (recursive nodes)
//      pairs    q in (max(p,cbrt A), sqrt A] (single-prime completion each)
//
// usage: costmodel log10B T c [sample_mod sample_res]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;

static u32 *primes; static size_t nprimes;
static u128 B;
static double T, CQ;

static void sieve(u64 lim) {
    u64 n = lim / 2 + 1;
    uint8_t *s = calloc(n, 1);
    for (u64 i = 1; (2 * i + 1) * (2 * i + 1) <= lim; i++)
        if (!s[i]) for (u64 j = 2 * i * (i + 1); j < n; j += 2 * i + 1) s[j] = 1;
    size_t cnt = 1;
    for (u64 i = 1; i < n; i++) if (!s[i]) cnt++;
    primes = malloc(cnt * sizeof(u32));
    primes[0] = 2; nprimes = 1;
    for (u64 i = 1; i < n; i++) if (!s[i] && 2 * i + 1 <= lim) primes[nprimes++] = (u32)(2 * i + 1);
    free(s);
}

static double pi_approx(double x) {
    if (x < 2) return 0;
    if (x < 1e4) { // exact from table
        size_t lo = 0, hi = nprimes;
        while (lo < hi) { size_t m = (lo + hi) / 2; if (primes[m] <= x) lo = m + 1; else hi = m; }
        return (double)lo;
    }
    double l = log(x);
    return x / l * (1 + 1 / l + 2 / (l * l) + 6 / (l * l * l) + 24 / (l * l * l * l));
}

static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

// statistics, indexed by depth (number of primes in P)
#define MAXD 24
static double st_expanded[MAXD], st_apleaf[MAXD], st_apcand[MAXD], st_pairs[MAXD], st_pairs_smallP[MAXD];
static double st_apcand_big, st_ap64, st_ap128;
static double hist_apN[64]; // histogram of AP candidates by log2(N)
static double hist_apP[100]; // AP candidates by log10(P)
static double hist_pairP[100]; // pairs by log10(P)
static double Xsmall, st_alpha;
static double st_hit1, st_hit2, st_q32, st_q64, st_qwide, st_qsmallP;
static double hist_job[48], hist_jobn[48];
static double X0 = 542101.0;

static u32 plist[MAXD];

// index of first prime > p
static size_t pidx_after(u32 p) {
    size_t lo = 0, hi = nprimes;
    while (lo < hi) { size_t m = (lo + hi) / 2; if (primes[m] <= p) lo = m + 1; else hi = m; }
    return lo;
}

static void visit(u128 P, u128 L, u32 p, int k, size_t pi, double w) {
    // A = floor((B-1)/P)
    u128 A = (B - 1) / P;
    double dA = (double)A, dL = (double)L, dP = (double)P;
    double N = dA / dL;
    double sq = sqrt(dA), cb = cbrt(dA);
    double Kq = sq > p ? pi_approx(sq) - pi_approx((double)p) : 0;
    if (Kq < 0) Kq = 0;
    double thr = CQ * Kq; if (thr < T) thr = T;
    if (k >= 1 && Kq == 0) { st_alpha += w * (N < dP / dL ? N : dP / dL); return; }
    if (k >= 1 && N <= thr) {
        st_apleaf[k] += w;
        double c = N;
        st_apcand[k] += w * c;
        if (dA >= 18446744073709551616.0) st_ap128 += w * c; else st_ap64 += w * c;
        int b = 0; while ((double)(1ULL << b) < c && b < 62) b++;
        hist_apN[b] += w * c;
        int lp = (int)floor(log10(dP) * 2); if (lp > 99) lp = 99;
        hist_apP[lp] += w * c;
        return;
    }
    st_expanded[k] += w;
    if (k >= 1) {
        { int b = 0; while ((double)(1ULL << b) < Kq && b < 47) b++; hist_job[b] += w * Kq; hist_jobn[b] += w; }
        if (dP < X0) st_qsmallP += w * Kq;
        else if (dL < 4294967296.0) st_q32 += w * Kq; else st_q64 += w * Kq;
        // stage-1 hits: sum over primes q in (p, sqrt A] of min(1, N/q)  ~ integral dq/ln q
        { double a = p, bq = sq; if (bq > a) {
            double h = 0;
            if (N <= a) h = N * (log(log(bq)) - log(log(a)));
            else if (N >= bq) h = pi_approx(bq) - pi_approx(a);
            else h = (pi_approx(N) - pi_approx(a)) + N * (log(log(bq)) - log(log(N)));
            st_hit1 += w * h;
            if (N >= a) st_qwide += w * ((N >= bq ? pi_approx(bq) : pi_approx(N)) - pi_approx(a));
        } }
        st_pairs[k] += w * Kq;
        if (dP < Xsmall) st_pairs_smallP[k] += w * Kq;
        int lp = (int)floor(log10(dP) * 2); if (lp > 99) lp = 99;
        hist_pairP[lp] += w * Kq;
    }
    // children q in (p, cbrt(A)] ; at the root (k=0) q up to cbrt(B)
    u64 qmax = (u64)cb;
    while ((u128)(qmax + 1) * (qmax + 1) * (qmax + 1) <= A) qmax++;
    while ((u128)qmax * qmax * qmax > A) qmax--;
    for (size_t i = pi; i < nprimes && primes[i] <= qmax; i++) {
        u32 q = primes[i];
        int ok = 1;
        for (int j = 0; j < k; j++) if ((q - 1) % plist[j] == 0) { ok = 0; break; }
        if (!ok) continue;
        u64 g = (u64)(L % (q - 1)); g = gcd64(q - 1, g);
        u128 L2 = L / g * (q - 1);
        plist[k] = q;
        { double n2 = (double)(A / q) / (double)L2; st_hit2 += w * (n2 < 1 ? n2 : 1); }
        visit(P * q, L2, q, k + 1, i + 1, w);
    }
}

int main(int argc, char **argv) {
    int e = argc > 1 ? atoi(argv[1]) : 15;
    T = argc > 2 ? atof(argv[2]) : 1000;
    CQ = argc > 3 ? atof(argv[3]) : 1.0;
    long smod = argc > 4 ? atol(argv[4]) : 1, sres = argc > 5 ? atol(argv[5]) : 0;
    B = 1; for (int i = 0; i < e; i++) B *= 10;
    double dB = pow(10, e);
    Xsmall = cbrt(dB);
    sieve((u64)(cbrt(dB) * 1.001) + 100);
    // root: children p1 over odd primes up to cbrt(B) (d >= 3)
    u64 qmax = (u64)cbrt(dB); while ((u128)(qmax + 1) * (qmax + 1) * (qmax + 1) < B) qmax++;
    long cnt = 0;
    for (size_t i = 1; i < nprimes && primes[i] <= qmax; i++) {
        u32 q = primes[i];
        // exact for small p1; sampled for large p1 (index mod smod)
        double w = 1;
        if (smod > 1 && q > 1000) { if ((long)(i % smod) != sres) continue; w = smod; }
        plist[0] = q;
        visit((u128)q, (u128)(q - 1), q, 1, i + 1, w);
        cnt++;
    }
    double tot_exp = 0, tot_leaf = 0, tot_cand = 0, tot_pairs = 0, tot_ps = 0;
    printf("B=1e%d T=%g c=%g sample=%ld\n", e, T, CQ, smod);
    printf("%3s %14s %14s %14s %14s %14s\n", "k", "expanded", "APleaves", "APcand", "pairs", "pairs(P<X)");
    for (int k = 0; k < MAXD; k++) {
        if (st_expanded[k] + st_apleaf[k] == 0) continue;
        printf("%3d %14.4g %14.4g %14.4g %14.4g %14.4g\n", k, st_expanded[k], st_apleaf[k], st_apcand[k], st_pairs[k], st_pairs_smallP[k]);
        tot_exp += st_expanded[k]; tot_leaf += st_apleaf[k]; tot_cand += st_apcand[k]; tot_pairs += st_pairs[k]; tot_ps += st_pairs_smallP[k];
    }
    printf("TOT %14.4g %14.4g %14.4g %14.4g %14.4g\n", tot_exp, tot_leaf, tot_cand, tot_pairs, tot_ps);
    printf("alpha steps: %.4g\n", st_alpha);
    { double wq = 3, wap = 40; printf("WEIGHTED (mulmods): q-loop %.4g + AP %.4g = %.4g\n", wq * tot_pairs, wap * tot_cand, wq * tot_pairs + wap * tot_cand); }
    printf("stage1 hits (b_q test passes): %.4g   children with candidates after CRT: %.4g\n", st_hit1, st_hit2);
    printf("q-units: P<X0 %.4g | L<2^32 %.4g | L>=2^32 %.4g | wide(q<N) %.4g\n", st_qsmallP, st_q32, st_q64, st_qwide);
    printf("q-units by job size (log2 Kq): units | jobs\n");
    for (int b = 0; b < 48; b++) if (hist_job[b] > 0) printf("  2^%d: %.3g | %.3g\n", b, hist_job[b], hist_jobn[b]);
    printf("AP cand with R<2^64: %.4g   R>=2^64: %.4g\n", st_ap64, st_ap128);
    printf("AP candidates by leaf size (log2 N bucket):\n");
    for (int b = 0; b < 64; b++) if (hist_apN[b] > 0) printf("  2^%d: %.3g\n", b, hist_apN[b]);
    printf("by log10(P) (half-decades):  APcand | pairs\n");
    for (int b = 0; b < 100; b++) if (hist_apP[b] + hist_pairP[b] > 0) printf("  1e%.1f: %.3g | %.3g\n", b / 2.0, hist_apP[b], hist_pairP[b]);
    return 0;
}
