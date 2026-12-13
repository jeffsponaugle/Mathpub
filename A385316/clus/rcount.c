// rcount.c -- exact r(n) = #{p<=q<=r prime : p^3+q^3+r^3 = n} for one n up to ~1e26 (128-bit).
//
// Method (independent of the cluster search and of verify.c): with t = q+r we have
// t | n - p^3, i.e. p^3 = n (mod t) with p < t.  So for every t in [(2n/3)^(1/3), (4n)^(1/3)]
// the candidates p are the cube roots of n modulo t (computed prime by prime: closed forms or
// Adleman-Manders-Miller mod l, Hensel/trial lifting to l^b, CRT).  For each candidate p we have
// q^2-qr+r^2 = (n-p^3)/t, so qr = (t^2 - (n-p^3)/t)/3 and q,r are the roots of x^2 - t x + qr.
// Cost ~ n^(1/3) modular cube-root computations (a few seconds at 1e21).
// usage: rcount n1 n2 ...   (prints "n r {p,q,r} ...", same format as verify)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32; typedef unsigned __int128 u128;

static u64 *PBM; static u64 PLIM;          // odd-only prime bitmap up to PLIM
static inline int isprime(u64 x) { if (x < 2) return 0; if (x == 2) return 1; if (!(x & 1)) return 0; return (PBM[x >> 7] >> ((x >> 1) & 63)) & 1; }
static void sieve(u64 lim) {
    u64 nb = (lim >> 7) + 2; PBM = malloc(nb * 8); memset(PBM, 0xff, nb * 8); PBM[0] &= ~1ull; PLIM = lim;
    u64 r = (u64)sqrt((double)lim) + 2;
    for (u64 p = 3; p <= r; p += 2) if ((PBM[p >> 7] >> ((p >> 1) & 63)) & 1) for (u64 m = p * p; m <= lim; m += 2 * p) PBM[m >> 7] &= ~(1ull << ((m >> 1) & 63));
}
static inline u64 mulm(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powm(u64 a, u64 e, u64 m) { u64 r = 1 % m; a %= m; while (e) { if (e & 1) r = mulm(r, a, m); a = mulm(a, a, m); e >>= 1; } return r; }
static u64 invm(u64 a, u64 m) { int64_t t = 0, nt = 1; int64_t r = (int64_t)m, nr = (int64_t)(a % m); while (nr) { int64_t q = r / nr, x; x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; } if (t < 0) t += (int64_t)m; return (u64)t; }

// cube roots of a (unit) modulo prime l >= 5; returns count (0,1,3)
static int cbrt_p(u64 a, u64 l, u64 *out) {
    a %= l;
    if (l % 3 == 2) { out[0] = powm(a, (2 * l - 1) / 3, l); return 1; }
    if (powm(a, (l - 1) / 3, l) != 1) return 0;
    u64 s = 0, t = l - 1; while (t % 3 == 0) { t /= 3; s++; }
    u64 z = 2; while (powm(z, (l - 1) / 3, l) == 1) z++;           // cubic non-residue
    u64 c = powm(z, t, l);                                         // generator of the 3-Sylow subgroup (order 3^s)
    u64 alpha = t > 1 ? invm(3 % t, t) : 0;                        // 3*alpha = 1 mod t
    u64 x0 = powm(a, alpha, l);
    u64 b = mulm(mulm(x0, mulm(x0, x0, l), l), invm(a, l), l);     // x0^3/a in the 3-Sylow subgroup
    // discrete log of b base c (order 3^s) by Pohlig-Hellman
    u64 p3 = 1; for (u64 i = 0; i + 1 < s; i++) p3 *= 3;           // 3^(s-1)
    u64 om = powm(c, p3, l);                                       // primitive cube root of unity
    u64 m = 0, pw = 1, cinv = invm(c, l);
    for (u64 i = 0; i < s; i++) {
        u64 cur = mulm(b, powm(cinv, m, l), l);                    // b / c^m
        u64 e = 1; for (u64 j = i + 1; j < s; j++) e *= 3;         // 3^(s-1-i)
        u64 v = powm(cur, e, l); u64 d = 0;
        if (v == 1) d = 0; else if (v == om) d = 1; else d = 2;
        m += d * pw; pw *= 3;
    }
    // b = c^m with 3 | m; x = x0 * c^(-m/3)
    u64 x = mulm(x0, powm(cinv, m / 3, l), l);
    if (mulm(x, mulm(x, x, l), l) != a) { fprintf(stderr, "cbrt failure l=%llu\n", (unsigned long long)l); exit(1); }
    out[0] = x; out[1] = mulm(x, om, l); out[2] = mulm(out[1], om, l);
    return 3;
}
// cube roots of unit a modulo l^b (l prime); out holds up to 3 (or more for l=3 never >3, l=2 unique)
static int cbrt_pp(u64 a, u64 l, int b, u64 lb, u64 *out) {
    int n;
    if (l == 2 || l == 3) {                                        // trial lifting digit by digit
        u64 cur[64], nxt[64]; int nc = 0; u64 mod = l;
        for (u64 x = 1; x < l; x++) if (mulm(x, mulm(x, x, l), l) == a % l) cur[nc++] = x;
        for (int j = 1; j < b; j++) {
            u64 nm = mod * l; int nn = 0;
            for (int i = 0; i < nc; i++) for (u64 k = 0; k < l; k++) { u64 x = cur[i] + k * mod; if (mulm(x, mulm(x, x, nm), nm) == a % nm) nxt[nn++] = x; }
            memcpy(cur, nxt, nn * 8); nc = nn; mod = nm;
        }
        memcpy(out, cur, nc * 8); return nc;
    }
    n = cbrt_p(a, l, out);
    if (b == 1) return n;
    for (int i = 0; i < n; i++) {                                  // Newton/Hensel: x <- x - (x^3-a)/(3x^2) mod l^b
        u64 x = out[i];
        for (int it = 0; it < 7; it++) {
            u64 f = (mulm(x, mulm(x, x, lb), lb) + lb - a % lb) % lb;
            if (!f) break;
            u64 d = mulm(3, mulm(x, x, lb), lb);
            x = (x + lb - mulm(f, invm(d, lb), lb)) % lb;
        }
        out[i] = x;
    }
    return n;
}

static int nrep; static char buf[1 << 16]; static int off;
static void found(u64 p, u64 q, u64 r) {
    nrep++;
    if (off < (int)sizeof buf - 100) off += snprintf(buf + off, sizeof buf - off, " {%llu,%llu,%llu}", (unsigned long long)p, (unsigned long long)q, (unsigned long long)r);
}
static u64 icbrt(u128 x) { u64 r = (u64)cbrt((double)x); while ((u128)r * r * r > x) r--; while ((u128)(r + 1) * (r + 1) * (r + 1) <= x) r++; return r; }
static u64 isqrt(u128 x) { u64 r = (u64)sqrt((double)x); while ((u128)r * r > x) r--; while ((u128)(r + 1) * (r + 1) <= x) r++; return r; }
static void p128(char *b, u128 x) { char t[48]; int n = 0; do { t[n++] = '0' + (int)(x % 10); x /= 10; } while (x); for (int i = 0; i < n; i++) b[i] = t[n - 1 - i]; b[n] = 0; }

// given p and t = q+r, finish the representation if it exists
static void tryp(u128 n, u64 p, u64 t) {
    if (p < 2 || 2 * p > t || !isprime(p)) return;
    u128 p3 = (u128)p * p * p; if (p3 >= n) return;
    u128 m = n - p3; if (m % t) return;
    u128 k = m / t, t2 = (u128)t * t;                              // k = q^2 - qr + r^2
    if (k > t2 || (t2 - k) % 3) return;
    u128 qr = (t2 - k) / 3, D = t2 - 4 * qr;                       // D = (r-q)^2 = (4k - t^2)/3
    if (4 * qr > t2) return;
    u64 d = isqrt(D); if ((u128)d * d != D || (t - d) & 1) return;
    u64 q = (t - d) / 2, r = (t + d) / 2;
    if (q < p || !isprime(q) || !isprime(r)) return;
    found(p, q, r);
}

int main(int argc, char **argv) {
    for (int a = 1; a < argc; a++) {
        u128 n = 0; for (const char *c = argv[a]; *c >= '0' && *c <= '9'; c++) n = n * 10 + (*c - '0');
        u64 tlo = icbrt(2 * n / 3), thi = icbrt(4 * n) + 2; if (tlo > 4) tlo -= 2;
        if (!PBM || PLIM < thi) sieve(thi + 64);
        nrep = 0; off = 0;
        // q = 2 forces p = 2 (t = q+r odd)
        if (n > 16) { u64 r = icbrt(n - 16); if ((u128)r * r * r == n - 16 && r >= 2 && isprime(r)) found(2, 2, r); }
        // segmented factorization of even t in [tlo, thi]
        u64 sq = (u64)sqrt((double)thi) + 2;
        u32 *sp = malloc(sizeof(u32) * (sq + 1)); int nsp = 0;
        for (u64 x = 2; x <= sq; x++) if (isprime(x)) sp[nsp++] = (u32)x;
        const u64 BL = 1 << 16; u64 *rem = malloc(BL * 8); u32 (*fl)[12] = malloc(BL * sizeof *fl); unsigned char *nf = malloc(BL);
        u64 t0 = tlo & ~1ull; if (t0 < 6) t0 = 6;
        for (u64 base = t0; base <= thi; base += 2 * BL) {         // block covers even t = base + 2i, i < BL
            for (u64 i = 0; i < BL; i++) { rem[i] = base + 2 * i; nf[i] = 0; }
            for (int j = 0; j < nsp; j++) {
                u64 l = sp[j];
                // even t = base + 2i divisible by l: for l = 2 all; else i = (-base/2) * inv... simpler: first multiple
                u64 first;
                if (l == 2) first = 0;
                else { u64 r0 = base % l; u64 need = r0 ? l - r0 : 0; if (need & 1) need += l; first = need / 2; }
                u64 step = l == 2 ? 1 : l;
                for (u64 i = first; i < BL; i += step) { if (nf[i] < 12) fl[i][nf[i]++] = (u32)l; }
            }
            for (u64 i = 0; i < BL; i++) {
                u64 t = base + 2 * i; if (t > thi) break; if (t < tlo) continue;
                u64 nm = (u64)(n % t);
                // prime power factorization of t
                u64 ps[16], pb[16]; int pe[16], np = 0; u64 x = t;
                for (int k = 0; k < nf[i]; k++) { u64 l = fl[i][k]; int e = 0; u64 lb = 1; while (x % l == 0) { x /= l; e++; lb *= l; } ps[np] = l; pe[np] = e; pb[np] = lb; np++; }
                if (x > 1) { ps[np] = x; pe[np] = 1; pb[np] = x; np++; }
                // gcd(n,t) > 1 forces p = the common prime
                u64 g = nm, h = t; while (g) { u64 r = h % g; h = g; g = r; }
                if (h > 1) {
                    u64 l = 0; for (int k = 0; k < np; k++) if (h % ps[k] == 0) { if (l) { l = 1; break; } l = ps[k]; }
                    if (l > 1 && powm(l, 3, t) == nm) tryp(n, l, t);
                    continue;
                }
                // cube roots mod each prime power, combined by CRT
                u64 R[729], NR[729]; int nr = 1; R[0] = 0; u64 M = 1;
                for (int k = 0; k < np && nr; k++) {
                    u64 rr[64]; int c = cbrt_pp(nm % pb[k], ps[k], pe[k], pb[k], rr);
                    if (!c) { nr = 0; break; }
                    u64 Mi = invm(M % pb[k], pb[k]), MM = M * pb[k]; int nn = 0;
                    for (int a1 = 0; a1 < nr; a1++) for (int b1 = 0; b1 < c; b1++) {
                        // x = R + M * ((rr - R) * M^-1 mod pb)
                        u64 dlt = (rr[b1] + pb[k] - R[a1] % pb[k]) % pb[k];
                        u64 xx = R[a1] + M * mulm(dlt, Mi, pb[k]);
                        if (nn < 729) NR[nn++] = xx % MM;
                    }
                    memcpy(R, NR, nn * 8); nr = nn; M = MM;
                }
                for (int k = 0; k < nr; k++) tryp(n, R[k], t);
            }
        }
        free(sp); free(rem); free(fl); free(nf);
        char nb[48]; p128(nb, n); buf[off] = 0;
        printf("%s %d%s\n", nb, nrep, buf); fflush(stdout);
    }
    return 0;
}
