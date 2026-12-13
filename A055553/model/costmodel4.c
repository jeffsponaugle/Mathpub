// costmodel4.c -- Monte-Carlo cost model of the carm.c search tree for large B.
// Mirrors the engine's policy exactly (validated against the engine's counters
// at 1e15), but samples children with weights so that B = 1e25 is tractable.
//
// usage: costmodel4 log10B c Croot Cchild seed
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;

static u32 *primes; static size_t nprimes;
static u128 BMAX; static double CTHR, X0, CROOT, CCHILD;
static u64 rng = 88172645463325252ull;
static inline double rnd(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return (rng >> 11) * (1.0 / 9007199254740992.0); }

static void sieve(u64 lim) {
    u64 n = lim / 2 + 1; uint8_t *s = calloc(n, 1);
    for (u64 i = 1; (2 * i + 1) * (2 * i + 1) <= lim; i++) if (!s[i]) for (u64 j = 2 * i * (i + 1); j < n; j += 2 * i + 1) s[j] = 1;
    size_t cnt = 1; for (u64 i = 1; i < n; i++) if (!s[i]) cnt++;
    primes = malloc(cnt * sizeof(u32)); primes[0] = 2; nprimes = 1;
    for (u64 i = 1; i < n; i++) if (!s[i] && 2 * i + 1 <= lim) primes[nprimes++] = (u32)(2 * i + 1);
    free(s);
}
static size_t pidx_gt_tab(u64 x) { size_t lo = 0, hi = nprimes; while (lo < hi) { size_t m = (lo + hi) / 2; if (primes[m] <= x) lo = m + 1; else hi = m; } return lo; }
static double pi_approx(double x) {
    if (x < 2) return 0;
    if (x <= primes[nprimes - 1]) return (double)pidx_gt_tab((u64)x);
    double l = log(x);
    return x / l * (1 + 1 / l + 2 / (l * l) + 6 / (l * l * l) + 24 / (l * l * l * l) + 120 / (l * l * l * l * l));
}
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

#define MAXD 24
static double st_exp[MAXD], st_q[MAXD], st_apn[MAXD], st_apc[MAXD];
static double tot_w64, tot_w128, tot_w64L, tot_n128;
static double tot_exp, tot_q, tot_q_narrow, tot_q_wide, tot_q_slow, tot_q_L64, tot_stage1, tot_apn, tot_apc, tot_tiny, tot_tinyq, tot_dd, tot_visit;
static double hist_job[48], hist_jobn[48], hist_ap[48], hist_apn[48], hist_qP[64], hist_apP[64];
static u32 plist[MAXD];

static void visit(u128 P, u128 L, u32 p, int k, size_t pi, double w) {
    tot_visit += 1;
    u128 A = BMAX / P;
    double dA = (double)A, dL = (double)L, dP = (double)P;
    double N = dA / dL;                 // expected number of candidates R
    if (N < 1e-9) return;
    double sq = sqrt(dA), cb = cbrt(dA);
    if (sq <= p) return;                // alpha-only node (cost accounted as a hit of the parent)
    double Kq = pi_approx(sq) - (double)pi;   // primes in (p, sqrt A]
    if (Kq < 1) return;
    double wn = w * (N < 1 ? N : 1);    // probability that this node exists at all (has a candidate)
    int lp = (int)floor(log10(dP) * 2); if (lp > 63) lp = 63;
    if (dP >= X0) {
        double thr = CTHR * Kq; if (thr < 1) thr = 1;
        if (N <= thr) {
            st_apn[k] += wn; st_apc[k] += w * N; tot_apn += wn; tot_apc += w * N;
            int b = 0; while ((double)(1ULL << b) < N && b < 47) b++;
            hist_ap[b] += w * N; hist_apn[b] += wn; hist_apP[lp] += w * N;
            return;
        }
        st_exp[k] += w; st_q[k] += w * Kq; tot_exp += w; tot_q += w * Kq;
        { int b = 0; while ((double)(1ULL << b) < Kq && b < 47) b++; hist_job[b] += w * Kq; hist_jobn[b] += w; }
        hist_qP[lp] += w * Kq;
        if (dL >= 4294967296.0) tot_q_L64 += w * Kq;
        // narrow units: q > N ; wide: q <= N
        double piN = N <= p ? (double)pi : (N >= sq ? pi_approx(sq) : pi_approx(N));
        double wide = piN - (double)pi; if (wide < 0) wide = 0;
        tot_q_wide += w * wide; tot_q_narrow += w * (Kq - wide);
        if (dP >= 4294967296.0) { tot_w64 += w * wide; if (dP >= 18446744073709551616.0) tot_w128 += w * wide; if (dL >= 4294967296.0) tot_w64L += w * wide; }
        if (dP >= 18446744073709551616.0) tot_n128 += w * (Kq - wide);
        // stage-1 passes: wide units all pass; narrow pass with prob N/q
        double s1 = wide;
        { double a = N > p ? N : p; if (sq > a) s1 += N * (log(log(sq)) - log(log(a))); }
        tot_stage1 += w * s1;
        // slow zone: sqrt(A/L) < q < min(sqrt(A)/4, N/4)
        { double lo = sqrt(dA / dL); if (lo < p) lo = p; double hi = sq / 4; if (N / 4 < hi) hi = N / 4; if (hi > lo) tot_q_slow += w * (pi_approx(hi) - pi_approx(lo)); }
    } else {
        // tiny P: children q <= cbrt A by generic CRT, D-Delta loop of length P for the rest
        double Kc = pi_approx(cb) - (double)pi; if (Kc < 0) Kc = 0;
        tot_tiny += w; tot_tinyq += w * Kc; tot_dd += w * dP;
    }
    // recurse into children q in (p, cbrt A]
    u64 qmax = (u64)cb; while ((u128)(qmax + 1) * (qmax + 1) * (qmax + 1) <= A) qmax++; while ((u128)qmax * qmax * qmax > A) qmax--;
    if (qmax <= p) return;
    size_t i1 = pidx_gt_tab(qmax);
    if (i1 <= pi) return;
    double C = (double)(i1 - pi);
    double cap = k == 0 ? CROOT : CCHILD;
    // importance sampling: child q is kept with probability rho(q) = min(1, K q^-0.7)
    double K = 1e300;
    if (C > cap) {
        double S = 0, x = p < 3 ? 3 : p;
        while (x < qmax) { double y = x * 1.3; if (y > qmax) y = qmax; S += (pi_approx(y) - pi_approx(x)) * pow(sqrt(x * y), -0.7); x = y; }
        K = cap / S;
    }
    size_t i = pi;
    while (i < i1) {
        u32 q = primes[i];
        double rho = K * pow((double)q, -0.7), wt = 1;
        if (rho < 1) {
            double u = rnd(); if (u < 1e-300) u = 1e-300;
            double gap = floor(log(u) / log1p(-rho));
            if (gap >= (double)(i1 - i)) break;
            i += (size_t)gap;
            q = primes[i];
            double rho2 = K * pow((double)q, -0.7);
            if (rnd() >= rho2 / rho) { i++; continue; }
            wt = 1 / rho2;
        }
        int ok = 1;
        for (int j = 0; j < k; j++) if ((q - 1) % plist[j] == 0) { ok = 0; break; }
        if (ok) {
            u64 g = gcd64(q - 1, (u64)(L % (q - 1)));
            u128 L2 = L / g * (q - 1);
            plist[k] = q;
            visit(P * q, L2, q, k + 1, i + 1, w * wt);
        }
        i++;
    }
}

int main(int argc, char **argv) {
    int e = argc > 1 ? atoi(argv[1]) : 15;
    CTHR = argc > 2 ? atof(argv[2]) : 0.1;
    CROOT = argc > 3 ? atof(argv[3]) : 1e18;
    CCHILD = argc > 4 ? atof(argv[4]) : 1e18;
    if (argc > 5) rng ^= (u64)atoll(argv[5]) * 0x9E3779B97F4A7C15ull;
    for (int i = 0; i < 10; i++) rnd();
    u128 B = 1; for (int i = 0; i < e; i++) B *= 10;
    BMAX = B - 1;
    double dB = pow(10, e);
    X0 = dB / 18446744073709551615.0 + 2;
    { double x0p = dB / (4294967295.0 * 4294967295.0) + 2; if (X0 < x0p) X0 = x0p; }
    sieve((u64)(cbrt(dB) * 1.0001) + 1000);
    visit(1, 1, 2, 0, 1, 1.0);
    printf("B=1e%d c=%g Croot=%g Cchild=%g  visited=%.3g  X0=%.0f\n", e, CTHR, CROOT, CCHILD, tot_visit, X0);
    printf("%3s %12s %12s %12s %12s\n", "k", "expanded", "q-units", "APnodes", "APcand");
    for (int k = 0; k < MAXD; k++) if (st_exp[k] + st_apn[k] > 0) printf("%3d %12.4g %12.4g %12.4g %12.4g\n", k, st_exp[k], st_q[k], st_apn[k], st_apc[k]);
    printf("TOT %12.4g %12.4g %12.4g %12.4g\n", tot_exp, tot_q, tot_apn, tot_apc);
    printf("q-units: narrow %.4g  wide %.4g  (slow-zone %.4g)  L>=2^32 %.4g  stage1-pass %.4g\n", tot_q_narrow, tot_q_wide, tot_q_slow, tot_q_L64, tot_stage1);
    printf("wide units with P>=2^32: %.4g (of which L>=2^32: %.4g, P>=2^64: %.4g); narrow units with P>=2^64: %.4g\n", tot_w64, tot_w64L, tot_w128, tot_n128);
    printf("tiny nodes %.4g  tiny child-units %.4g  D-Delta steps %.4g\n", tot_tiny, tot_tinyq, tot_dd);
    printf("q-units by job size (2^b): units | jobs\n");
    for (int b = 0; b < 48; b++) if (hist_job[b] > 0) printf("  %2d: %.3g | %.3g\n", b, hist_job[b], hist_jobn[b]);
    printf("AP candidates by leaf size (2^b): cand | leaves\n");
    for (int b = 0; b < 48; b++) if (hist_ap[b] > 0) printf("  %2d: %.3g | %.3g\n", b, hist_ap[b], hist_apn[b]);
    printf("by log10 P (half decades): q-units | APcand\n");
    for (int b = 0; b < 64; b++) if (hist_qP[b] + hist_apP[b] > 0) printf("  %4.1f: %.3g | %.3g\n", b / 2.0, hist_qP[b], hist_apP[b]);
    return 0;
}
