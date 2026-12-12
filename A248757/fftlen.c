/*
 * fftlen.c - which FFT length gwprp's gwnum setup will use for P(n), without
 * running a test.  Used to plan and project the search: the test time is about
 * c * n * fftlen/1024 microseconds, with c measured per machine (README).
 *
 * gwprp calls gwsetup_general_mod_64(P(n)) with 1 thread and maxmulbyconst 3.
 * In gwnum 30.19 that multiplies N by the prime 400000009 ("safe_N") and, for an
 * odd N coprime to 2^k - 1, picks the Montgomery (MMGW) path: the smallest FFT
 * length whose maximum exponent (safety margin reduced by 0.15) holds
 * k = bits(safe_N) + 128 rounded up to a multiple of the FFT length, with a
 * cyclic and a negacyclic implementation that share the pass-2 size.  This
 * program repeats that search loop with gwinfo() only (no setup, no inverse), so
 * one query takes microseconds.  Sieved candidates have no factor below the sieve
 * bound, so they never take the Barrett fallback (N sharing a factor with 2^k-1);
 * for random N this program would be wrong about a third of the time.
 *
 * bits(P(n)) comes from P(n) = alpha^n / f'(alpha) + o(1), f = x^5-x^4-x^3-x^2-x-1,
 * in long double (exact against GMP for every n tested; good far beyond 10^8).
 *
 * The answer depends on the CPU (AVX-512 and FMA3 have different FFT sets), so
 * run it on the machine in question.  Checked against 17,462 logged tests on
 * model1 (FMA3) and model2/model3 (AVX-512): all match except 6 early benchmark
 * tests near n = 7*10^5.
 *
 * usage: fftlen n                 one line: n bits safe_bits k fftlen pass2
 *        fftlen n1 n2 step        segments of constant FFT length in [n1, n2]
 *        fftlen -                 n values on stdin, one line each
 * build: make fftlen   (needs gwnum.a/polymult.a, like gwprp; x86-64 only)
 */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <gmp.h>
#include "gwnum.h"

/* not in gwnum.h, but exported by gwnum.a */
extern unsigned long adjusted_max_exponent(const gwhandle *, const struct gwasm_jmptab *);

static const long double L2A = 0.97522533606405114757348678933025090L;  /* log2(alpha) */
static const long double L2C = -4.7954214043139015068097268045733795L;  /* -log2 f'(alpha) */
static const long double L2Q = 28.575424791559536837782055354227205L;   /* log2(400000009) */

static unsigned long bits_of(uint64_t n)
{
    return (unsigned long)(n * L2A + L2C) + 1;
}

static unsigned long safe_bits_of(uint64_t n)
{
    return (unsigned long)(n * L2A + L2C + L2Q) + 1;
}

/* The FFT search loop of gwsetup_general_mod_giant (gwnum 30.19, MMGW path). */
static unsigned long mmgw_fftlen(unsigned long safe_bits, unsigned long *k_out,
                                 unsigned long *pass2_out)
{
    gwhandle gw;
    gwinit(&gw);
    gwset_num_threads(&gw, 1);
    gwset_larger_fftlen_count(&gw, 0);
    gwset_maxmulbyconst(&gw, 3);
    gw.use_benchmarks = 0;
    unsigned long fftlen = 0, k = 0;
    for (;; gw.minimum_fftlen = fftlen + 1) {
        k = safe_bits + 128;
        gw.safety_margin -= 0.15f;
        gw.required_pass2_size = 0;
        int err = gwinfo(&gw, 1.0, 2, k, 1);
        gw.safety_margin += 0.15f;
        if (err)
            return 0;
        fftlen = gw.jmptab->fftlen;
        unsigned long max_exp = adjusted_max_exponent(&gw, gw.jmptab);
        if (k < 12 * fftlen)
            k = 12 * fftlen;
        k = (k + fftlen - 1) / fftlen * fftlen;
        if (k > max_exp)
            continue;
        gw.minimum_fftlen = fftlen;
        gw.required_pass2_size = gw.PASS2_SIZE + gw.ARCH;
        if (gwinfo(&gw, 1.0, 2, k, 1))
            return 0;
        if (gw.jmptab->fftlen != fftlen)
            continue;
        err = gwinfo(&gw, 1.0, 2, k, -1);
        if (err == GWERROR_TOO_LARGE)
            continue;
        if (err)
            return 0;
        if (gw.jmptab->fftlen != fftlen)
            continue;
        break;
    }
    *k_out = k;
    *pass2_out = gw.PASS2_SIZE;
    return fftlen;      /* nothing was set up, so there is nothing to gwdone() */
}

static unsigned long query(uint64_t n, int print)
{
    unsigned long k, p2, sb = safe_bits_of(n);
    unsigned long f = mmgw_fftlen(sb, &k, &p2);
    if (print)
        printf("%" PRIu64 " %lu %lu %lu %lu %lu\n", n, bits_of(n), sb, k, f, p2);
    return f;
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "-")) {
        uint64_t n;
        while (scanf("%" SCNu64, &n) == 1)
            query(n, 1);
        return 0;
    }
    if (argc == 2) {
        query(strtoull(argv[1], 0, 10), 1);
        return 0;
    }
    if (argc == 4) {
        uint64_t n1 = strtoull(argv[1], 0, 10), n2 = strtoull(argv[2], 0, 10),
                 step = strtoull(argv[3], 0, 10);
        if (!step || n2 < n1) {
            fprintf(stderr, "fftlen: need n1 <= n2 and step > 0\n");
            return 1;
        }
        /* FFT length is nondecreasing in n; bisect each change to the exact n */
        uint64_t seg = n1;
        unsigned long cur = query(n1, 0);
        for (uint64_t n = n1; n < n2;) {
            uint64_t b = n + step > n2 ? n2 : n + step;
            unsigned long f = query(b, 0);
            if (f != cur) {
                uint64_t a = n;
                while (b - a > 1) {
                    uint64_t m = a + (b - a) / 2;
                    if (query(m, 0) == cur) a = m; else b = m;
                }
                printf("n %" PRIu64 " .. %" PRIu64 ": FFT %luK (%.2f bits/word at the top)\n",
                       seg, a, cur / 1024, (double)bits_of(a) / cur);
                seg = b;
                cur = f;
            }
            n = b;
        }
        printf("n %" PRIu64 " .. %" PRIu64 ": FFT %luK\n", seg, n2, cur / 1024);
        return 0;
    }
    fprintf(stderr, "usage: fftlen n | fftlen n1 n2 step | fftlen - (n values on stdin)\n");
    return 1;
}
