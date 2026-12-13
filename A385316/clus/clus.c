// clus.c -- targeted search for same-sum clusters of n = p^3+q^3+r^3 (p<=q<=r odd primes).
//
// p^3+q^3+r^3 = s^3 - 24*u*v*w  with s = p+q+r, u = (q+r)/2, v = (p+r)/2, w = (p+q)/2,
// u+v+w = s and p = v+w-u, q = u+w-v, r = u+v-w.  For a fixed Q, every triangle factorization
// Q = u*v*w (u<=v<=w<u+v) with s = u+v+w odd and s-2u, s-2v, s-2w all prime is a representation
// of n = s^3-24Q, and the representations of one n that share s are exactly the factorizations
// of one Q with that sum.  Values with many representations are almost always such clusters
// with a very smooth Q (NOTES.md), so we enumerate smooth Q, list the prime-valid triangle
// factorizations with s <= CMAX*Q^(1/3), group them by s, and report groups of size >= KMIN.
//
// Modes:
//   clus [opts] -f FILE            factorizations, one per line: "2^7*3^5*5^2*7" or "2 7 3 5 5 2 7 1"
//   clus [opts] -g Q1 Q2 B DMIN    all B-smooth Q in [Q1,Q2) with d(Q) >= DMIN (DFS, threaded)
// Options: -k KMIN (5)  -c CMAX (3.3)  -t THREADS (1)  -a (joint bucket table, slower)
//          -A AMIN / -X AMAX (only Q with AMIN <= predicted alpha < AMAX)
//          -h (per-Q histogram lines)  -n (count Q only)  -L P2 (also one extra prime in (B,P2])
// Output: "C k n=.. s=.. Q=.. m=.. {p,q,r}..." per cluster; "# ..." summary at the end.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
typedef uint64_t u64; typedef uint32_t u32; typedef unsigned __int128 u128;

static double CMAX = 3.3; static int KMIN = 5, HIST = 0, NTH = 1, ALL = 0, COUNT = 0, BRIEF = 0;
static u64 SLIM;                          // prime table limit (odd numbers < SLIM)
static u64 *PBM;                          // odd-only prime bitmap: bit (x>>1) set iff x prime
static inline int isp(u64 x) { return (PBM[x >> 7] >> ((x >> 1) & 63)) & 1; }
static void sieve(u64 lim) {
    u64 nb = (lim >> 7) + 2; PBM = malloc(nb * 8); memset(PBM, 0xff, nb * 8);
    PBM[0] &= ~1ull;                      // 1
    u64 r = (u64)sqrt((double)lim) + 2;
    for (u64 p = 3; p <= r; p += 2) if (isp(p)) for (u64 m = p * p; m <= lim; m += 2 * p) PBM[m >> 7] &= ~(1ull << ((m >> 1) & 63));
}
static void p128(char *b, u128 x) { char t[48]; int n = 0; do { t[n++] = '0' + (int)(x % 10); x /= 10; } while (x); for (int i = 0; i < n; i++) b[i] = t[n - 1 - i]; b[n] = 0; }
static u64 isqrt128(u128 x) { u64 r = (u64)sqrt((double)x); while ((u128)r * r > x) r--; while ((u128)(r + 1) * (r + 1) <= x) r++; return r; }
static u64 icbrt128(u128 x) { u64 r = (u64)cbrt((double)x); while ((u128)r * r * r > x) r--; while ((u128)(r + 1) * (r + 1) * (r + 1) <= x) r++; return r; }

typedef struct { int np; u64 p[40]; int e[40]; } fac_t;
typedef struct { u64 s; u32 u, v, w, ok; } rec_t;
typedef struct {
    u64 *D, *A, *B; int cap, acap, bcap;
    rec_t *R; int nr, rcap;
    u64 nq, tri, valid, cand, hist[32], J[32][32];
    double pn[96], pT[96], py[96][8];        // planning mode: by quarter-octave bins of predicted alpha
    double top[64]; char topf[64][160]; int ntop;
} work_t;

static pthread_mutex_t outmx = PTHREAD_MUTEX_INITIALIZER;
static int cmprec(const void *a, const void *b) { const rec_t *x = a, *y = b; return x->s < y->s ? -1 : x->s > y->s; }
static int cmpu64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }
static void facstr(char *b, const fac_t *f) {
    int o = 0; b[0] = 0;
    for (int i = 0; i < f->np; i++) o += f->e[i] > 1 ? sprintf(b + o, "%s%llu^%d", i ? "*" : "", (unsigned long long)f->p[i], f->e[i]) : sprintf(b + o, "%s%llu", i ? "*" : "", (unsigned long long)f->p[i]);
}
static void grow(u64 **a, int *cap, int need) { if (need > *cap) { while (*cap < need) *cap *= 2; *a = realloc(*a, (size_t)*cap * 8); } }

// all divisors of the sub-product given by prime indices idx[0..k) that are <= H; returns count
static int divlist(u64 **out, int *cap, const fac_t *f, const int *idx, int k, u64 H) {
    int n = 1; grow(out, cap, 1); (*out)[0] = 1;
    for (int t = 0; t < k; t++) {
        u64 p = f->p[idx[t]]; int n0 = n; u64 pk = 1;
        for (int e = 1; e <= f->e[idx[t]]; e++) {
            if (pk > H / p) break; pk *= p;
            for (int j = 0; j < n0; j++) { u64 d = (*out)[j]; if (d <= H / pk) { grow(out, cap, n + 1); (*out)[n++] = d * pk; } }
        }
    }
    return n;
}
// divisors of Q in [L,H], sorted, by meet in the middle over a balanced split of the primes
static int divrange(work_t *W, const fac_t *f, u64 L, u64 H) {
    int ia[40], ib[40], ka = 0, kb = 0; double da = 1, db = 1;
    int ord[40]; for (int i = 0; i < f->np; i++) ord[i] = i;
    for (int i = 0; i < f->np; i++) for (int j = i + 1; j < f->np; j++) if (f->e[ord[j]] > f->e[ord[i]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
    for (int t = 0; t < f->np; t++) { int i = ord[t]; if (da <= db) { ia[ka++] = i; da *= f->e[i] + 1; } else { ib[kb++] = i; db *= f->e[i] + 1; } }
    int na = divlist(&W->A, &W->acap, f, ia, ka, H), nb = divlist(&W->B, &W->bcap, f, ib, kb, H);
    qsort(W->A, na, 8, cmpu64); qsort(W->B, nb, 8, cmpu64);
    int n = 0, hi = nb;                     // for a ascending, b in [ceil(L/a), H/a]
    for (int i = 0; i < na; i++) {
        u64 a = W->A[i], bmax = H / a, bmin = (L + a - 1) / a;
        while (hi > 0 && W->B[hi - 1] > bmax) hi--;
        int lo = 0, h2 = hi; while (lo < h2) { int m = (lo + h2) >> 1; if (W->B[m] < bmin) lo = m + 1; else h2 = m; }
        grow(&W->D, &W->cap, n + (hi - lo));
        for (int j = lo; j < hi; j++) W->D[n++] = a * W->B[j];
    }
    qsort(W->D, n, 8, cmpu64);
    return n;
}

// Heuristic prediction from the factorization alone (see NOTES.md):
//  T  ~ number of triangle factorizations with s <= CMAX*Q^(1/3): ordered splits of each exponent are uniform
//       compositions, (log u, log v) ~ Gaussian with variance sig2 = sum ln^2(p) e(e+3)/18, region area ~1.09
//  pv ~ probability that a factorization is prime-valid: 2- and 3-adic split conditions, primes l|Q, 1/ln^3
//  alpha ~ KAPPA * T*pv / (0.15*Q^(1/3)) = ratio c_{k+1}/c_k of buckets with k+1 vs k valid reps
//  yield of k-clusters ~ T*pv*alpha^(k-1); cost ~ T.  score = pv*alpha^(SK-1) (yield per unit cost).
static double KAPPA = 1.0;   // calibrated 2026-11-14 on Q in [1e17,2e17]: observed c2/c1 = predicted alpha within ~10%
static void predict(const fac_t *f, double *pT, double *ppv, double *palpha) {
    double d3 = 1, sig2 = 0, f2 = 1, f3 = 0.25, F = 1, lq = 0;
    for (int i = 0; i < f->np; i++) {
        double p = (double)f->p[i], lp = log(p); int e = f->e[i];
        double C = (e + 1) * (e + 2) / 2.0;
        lq += e * lp; d3 *= C; sig2 += lp * lp * e * (e + 3) / 18.0;
        if (f->p[i] == 2) f2 = 3.0 * (e - 1) / C;
        else if (f->p[i] == 3) f3 = 3.0 * (e - 1) / C;
        else {
            double all3 = e >= 3 ? (e - 1) * (e - 2) / 2.0 / C : 0, one = 3.0 / C, two = 1 - all3 - one;
            F *= (two + one * (1 - 1 / (p - 2))) / (1 - 3 / p);
        }
    }
    double c3 = exp(lq / 3), T = d3 * 0.0334 / (sig2 > 0 ? sig2 : 1), L = log(c3);
    double pv = 27 * f2 * f3 * F * 0.65 / (L * L * L);
    *pT = T; *ppv = pv; *palpha = KAPPA * T * pv / (0.15 * c3);
}

// Process one Q.  Returns number of clusters >= KMIN.
static int doQ(work_t *W, const fac_t *f) {
    u128 Q = 1; for (int i = 0; i < f->np; i++) for (int k = 0; k < f->e[i]; k++) Q *= f->p[i];
    u64 c3 = icbrt128(Q);
    double cq = cbrt((double)Q);
    u64 Smaxc = (u64)(CMAX * cq) + 1;      // s <= CMAX*Q^(1/3)
    if (Smaxc >= SLIM) { fprintf(stderr, "Q too large for prime table\n"); exit(1); }
    // u >= umin: u + 2*sqrt(Q/u) <= s <= Smaxc  (in units of cq: x + 2/sqrt(x) <= CMAX)
    double lo = 0.01, hi = 1.0; for (int it = 0; it < 60; it++) { double m = (lo + hi) / 2; if (m + 2 / sqrt(m) > CMAX) lo = m; else hi = m; }
    u64 L = (u64)(lo * 0.999 * cq), H = (u64)(CMAX / 2 * cq * 1.001) + 1;
    int nd = divrange(W, f, L > 0 ? L : 1, H);
    u64 *D = W->D; W->nr = 0; u64 tri = 0, cand = 0;
    for (int iu = 0; iu < nd && D[iu] <= c3; iu++) {
        u64 u = D[iu]; u128 R128 = Q / u;
        if (R128 >> 64) continue;                         // only for tiny u, outside the window anyway
        u64 R = (u64)R128, rs = isqrt128(R);
        u64 vlo = (isqrt128((u128)u * u + 4 * (u128)R) - u) / 2;   // triangle: v^2+uv > R
        if (Smaxc <= u) continue;
        u64 t = Smaxc - u;                                 // v + R/v <= t  =>  v >= (t - sqrt(t^2-4R))/2
        if ((u128)t * t < 4 * (u128)R) continue;
        u64 vs = (t - isqrt128((u128)t * t - 4 * (u128)R)) / 2;
        if (vs > vlo) vlo = vs;
        if (vlo < u) vlo = u;
        int a = iu, b = nd; while (a < b) { int m = (a + b) >> 1; if (D[m] < vlo) a = m + 1; else b = m; }
        for (int iv = a; iv < nd && D[iv] <= rs; iv++) {
            u64 v = D[iv]; cand++;
            if (R % v) continue;
            u64 w = R / v;
            if (w >= u + v || w < v) continue;
            u64 s = u + v + w; if (s > Smaxc) continue;
            tri++;
            if (!(s & 1)) continue;
            u32 ok = isp(s - 2 * u) && isp(s - 2 * v) && isp(s - 2 * w);
            if (!ok && !ALL) continue;
            if (W->nr == W->rcap) { W->rcap *= 2; W->R = realloc(W->R, W->rcap * sizeof(rec_t)); }
            W->R[W->nr++] = (rec_t){s, (u32)u, (u32)v, (u32)w, ok};
        }
    }
    W->tri += tri; W->cand += cand;
    qsort(W->R, W->nr, sizeof(rec_t), cmprec);
    u64 h[32] = {0}; int nc = 0, nvalid = 0;
    for (int i = 0; i < W->nr;) {
        int j = i; while (j < W->nr && W->R[j].s == W->R[i].s) j++;
        int mt = j - i, m = 0;
        for (int k = i; k < j; k++) m += W->R[k].ok;
        if (ALL) {                         // joint table over live buckets only (gcd(s,Q)=1; otherwise some p is divisible by a prime of Q)
            u64 s = W->R[i].s, g = (u64)(Q % s), a = s; while (g) { u64 t = a % g; a = g; g = t; }
            if (a == 1) W->J[mt < 31 ? mt : 31][m < 31 ? m : 31]++; else W->J[0][mt < 31 ? mt : 31]++;
        }
        nvalid += m; if (m) h[m < 31 ? m : 31]++;
        if (m >= KMIN) {
            nc++; u64 s = W->R[i].s; u128 n = (u128)s * s * s - 24 * Q;
            char nb[48], fb[512], line[8192]; p128(nb, n); facstr(fb, f);
            int o = sprintf(line, "C %d n=%s s=%llu Q=%s", m, nb, (unsigned long long)s, fb);
            if (ALL) o += sprintf(line + o, " m=%d", mt);
            for (int k = i; k < j && o < 8000; k++) if (W->R[k].ok) o += sprintf(line + o, " {%llu,%llu,%llu}", (unsigned long long)(s - 2 * W->R[k].w), (unsigned long long)(s - 2 * W->R[k].v), (unsigned long long)(s - 2 * W->R[k].u));
            pthread_mutex_lock(&outmx); puts(line); fflush(stdout); pthread_mutex_unlock(&outmx);
        }
        i = j;
    }
    for (int m = 0; m < 32; m++) W->hist[m] += h[m];
    W->valid += nvalid; W->nq++;
    if (BRIEF) {   // compact per-Q record: d(Q) tri valid lam1 log10Q c1 c2 ... (c_j = buckets with j valid)
        long dq = 1; double lam = 1; for (int i = 0; i < f->np; i++) { dq *= f->e[i] + 1; if (f->p[i] > 2) lam *= ((double)f->p[i] / (f->p[i] - 1)) * ((double)f->p[i] / (f->p[i] - 1)); }
        double pT, ppv, pal; predict(f, &pT, &ppv, &pal); char fb[512]; facstr(fb, f);
        char line[1024]; int o = sprintf(line, "B %ld %llu %d %.3f %.4f %.0f %.3g %.3g %s", dq, (unsigned long long)tri, nvalid, lam, log10((double)Q), pT, ppv, pal, fb);
        int top = 31; while (top > 1 && !h[top]) top--;
        for (int m = 1; m <= top; m++) o += sprintf(line + o, " %llu", (unsigned long long)h[m]);
        pthread_mutex_lock(&outmx); puts(line); pthread_mutex_unlock(&outmx);
    }
    if (HIST) {
        char fb[512]; facstr(fb, f);
        pthread_mutex_lock(&outmx);
        printf("H Q=%s nd=%d cand=%llu tri=%llu valid=%d h", fb, nd, (unsigned long long)cand, (unsigned long long)tri, nvalid);
        int top = 31; while (top > 1 && !h[top]) top--;
        for (int m = 1; m <= top; m++) printf(" %llu", (unsigned long long)h[m]);
        printf("\n"); fflush(stdout); pthread_mutex_unlock(&outmx);
    }
    return nc;
}
static void winit(work_t *W) {
    memset(W, 0, sizeof *W);
    W->cap = 1 << 14; W->D = malloc(W->cap * 8); W->acap = 1 << 12; W->A = malloc(W->acap * 8); W->bcap = 1 << 12; W->B = malloc(W->bcap * 8);
    W->rcap = 1 << 12; W->R = malloc(W->rcap * sizeof(rec_t));
}
static void wadd(work_t *T, const work_t *W) {
    T->nq += W->nq; T->tri += W->tri; T->valid += W->valid; T->cand += W->cand;
    for (int b = 0; b < 96; b++) { T->pn[b] += W->pn[b]; T->pT[b] += W->pT[b]; for (int k = 0; k < 8; k++) T->py[b][k] += W->py[b][k]; }
    for (int i = 0; i < W->ntop; i++) {
        double al = W->top[i];
        if (T->ntop < 64 || al > T->top[T->ntop - 1]) {
            int j = T->ntop < 64 ? T->ntop++ : 63;
            while (j > 0 && T->top[j - 1] < al) { T->top[j] = T->top[j - 1]; memcpy(T->topf[j], T->topf[j - 1], 160); j--; }
            T->top[j] = al; memcpy(T->topf[j], W->topf[i], 160);
        }
    }
    for (int m = 0; m < 32; m++) T->hist[m] += W->hist[m];
    for (int x = 0; x < 32; x++) for (int y = 0; y < 32; y++) T->J[x][y] += W->J[x][y];
}

static int parsefac(const char *s, fac_t *f) {        // "2^7*3^5*5^2*7" or "2 7 3 5 5 2 7 1"
    f->np = 0; const char *c = s;
    if (strchr(s, '^') || strchr(s, '*')) {
        while (*c) {
            while (*c == ' ' || *c == '*') c++;
            if (*c < '0' || *c > '9') break;
            u64 p = strtoull(c, (char **)&c, 10); int e = 1;
            if (*c == '^') { c++; e = (int)strtol(c, (char **)&c, 10); }
            f->p[f->np] = p; f->e[f->np++] = e;
        }
    } else {
        while (1) { char *x; u64 p = strtoull(c, &x, 10); if (x == c) break; c = x; int e = (int)strtol(c, &x, 10); if (x == c) break; c = x; f->p[f->np] = p; f->e[f->np++] = e; }
    }
    return f->np;
}

// ---- file mode (threaded over lines) ----
static char **LINES; static int NLINES; static atomic_int NEXTL;
static void *fthread(void *arg) {
    work_t *W = arg; fac_t f;
    while (1) { int i = atomic_fetch_add(&NEXTL, 1); if (i >= NLINES) break; if (parsefac(LINES[i], &f)) doQ(W, &f); }
    return 0;
}

// ---- generator: B-smooth Q in [Q1,Q2) with d(Q) >= DMIN, optionally times one prime in (B, P2] ----
static u128 GQ1, GQ2; static u64 GB, GL; static int GDMIN;
static u64 PR[4096]; static int NPR, NPRB; static double LOGP[4096];
static double AMIN = 0, AMAX = 1e9;    // -A: only Q with predicted alpha >= AMIN (pruned DFS); -X: and < AMAX (bands)
static double GSUF[4097];              // GSUF[i] = prod_{j>=i} max_e g(PR[j],e): max factor primes >= PR[i] can add to alpha
static double gfac(u64 p, int e) {     // factor by which p^e multiplies d3*f2*f3*F/c3 (alpha up to sigma^2, log terms)
    double C = (e + 1) * (e + 2) / 2.0, m;
    if (e == 0) return 1;
    if (p == 2) m = 3.0 * (e - 1);
    else if (p == 3) m = 12.0 * (e - 1);
    else { double all3 = e >= 3 ? (e - 1) * (e - 2) / 2.0 / C : 0, one = 3.0 / C, two = 1 - all3 - one; m = C * (two + one * (1 - 1 / ((double)p - 2))) / (1 - 3 / (double)p); }
    return m / pow((double)p, e / 3.0);
}
// upper bound on the final predicted alpha of any completion of the partial factorization f by primes >= PR[i]
static double abound(const fac_t *f, int i) {
    double d3 = 1, sig2 = 0, f2 = 1, f3 = 0.25, F = 1, lq = 0;
    for (int k = 0; k < f->np; k++) {
        double p = (double)f->p[k], lp = log(p); int e = f->e[k]; double C = (e + 1) * (e + 2) / 2.0;
        lq += e * lp; d3 *= C; sig2 += lp * lp * e * (e + 3) / 18.0;
        if (f->p[k] == 2) f2 = 3.0 * (e - 1) / C; else if (f->p[k] == 3) f3 = 3.0 * (e - 1) / C;
        else { double all3 = e >= 3 ? (e - 1) * (e - 2) / 2.0 / C : 0, one = 3.0 / C, two = 1 - all3 - one; F *= (two + one * (1 - 1 / (p - 2))) / (1 - 3 / p); }
    }
    if (sig2 <= 0) return 1e9;
    double L = log((double)GQ1) / 3;  // final ln Q^(1/3) >= this
    return KAPPA * d3 * 0.0334 / sig2 * 27 * f2 * f3 * F * 0.65 / (L * L * L) / (0.15 * exp(lq / 3)) * GSUF[i];
}
typedef struct { int e[4]; } task_t;                     // exponents of 2,3,5,7
static task_t *TASK; static int NTASK; static atomic_int NEXT;
static void leaf(work_t *W, fac_t *f, u128 Q, long d) {
    if (Q >= GQ1 && d >= GDMIN) {
        if (AMIN > 0 || AMAX < 1e9) { double T, pv, al; predict(f, &T, &pv, &al); if (al < AMIN || al >= AMAX) return; }
        if (COUNT) {
            W->nq++; W->tri += d;
            double T, pv, al; predict(f, &T, &pv, &al);
            if (al <= 0) return;
            int b = (int)floor(4 * log2(al)) + 80; if (b < 0) b = 0; if (b > 95) b = 95;
            W->pn[b] += 1; W->pT[b] += T; double V = T * pv, y = V;
            for (int k = 1; k < 8; k++) { y *= al; W->py[b][k] += y; }   // py[k] ~ expected buckets with k+1 valid
            if (W->ntop < 64 || al > W->top[W->ntop - 1]) {             // keep top 64 by alpha
                int i = W->ntop < 64 ? W->ntop++ : 63;
                while (i > 0 && W->top[i - 1] < al) { W->top[i] = W->top[i - 1]; memcpy(W->topf[i], W->topf[i - 1], 160); i--; }
                W->top[i] = al; char fb[512]; facstr(fb, f); snprintf(W->topf[i], 160, "%s", fb);
            }
        } else doQ(W, f);
    }
}
static void dfs(work_t *W, fac_t *f, int i, u128 Q, long dcur) {
    if (i == NPRB) {
        leaf(W, f, Q, dcur);
        if (GL > GB && 2 * dcur >= GDMIN)                 // one extra prime P in (B, GL]
            for (int j = NPRB; j < NPR && Q * PR[j] < GQ2; j++) {
                f->p[f->np] = PR[j]; f->e[f->np] = 1; f->np++;
                leaf(W, f, Q * PR[j], 2 * dcur);
                f->np--;
            }
        return;
    }
    {   // (e+1) <= 2^e: the cofactor from primes >= PR[i] (< GQ2/Q) multiplies d by at most 2^Omega
        int om = (int)(logl((long double)GQ2 / (long double)Q) / LOGP[i]);
        if (om < 62 && dcur * (1l << om) < GDMIN) return;
    }
    if (AMIN > 0 && abound(f, i) < AMIN) return;     // no completion (incl. an extra prime > 27, factor < 1) reaches AMIN
    u128 q = Q; int e = 0, ne = f->np;
    while (1) {
        if (e > 0) { f->p[ne] = PR[i]; f->e[ne] = e; f->np = ne + 1; } else f->np = ne;
        dfs(W, f, i + 1, q, dcur * (e + 1));
        if (q * PR[i] >= GQ2) break;
        q *= PR[i]; e++;
    }
    f->np = ne;
}
static void *gthread(void *arg) {
    work_t *W = arg;
    while (1) {
        int t = atomic_fetch_add(&NEXT, 1); if (t >= NTASK) break;
        fac_t f; f.np = 0; u128 Q = 1; long d = 1; int ok = 1;
        for (int k = 0; k < 4 && k < NPRB; k++) {
            int e = TASK[t].e[k];
            for (int j = 0; j < e; j++) { Q *= PR[k]; if (Q >= GQ2) { ok = 0; break; } }
            if (!ok) break;
            if (e) { f.p[f.np] = PR[k]; f.e[f.np++] = e; }
            d *= e + 1;
        }
        if (ok) dfs(W, &f, 4 < NPRB ? 4 : NPRB, Q, d);
    }
    return 0;
}
static u128 parse128(const char *s) {                    // decimal integer or float like 1e19
    if (strchr(s, 'e') || strchr(s, 'E') || strchr(s, '.')) return (u128)strtold(s, 0);
    u128 x = 0; while (*s >= '0' && *s <= '9') x = x * 10 + (*s++ - '0'); return x;
}

int main(int argc, char **argv) {
    const char *file = 0; int gen = 0;
    for (int a = 1; a < argc; a++) {
        if (!strcmp(argv[a], "-k")) KMIN = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-c")) CMAX = atof(argv[++a]);
        else if (!strcmp(argv[a], "-t")) NTH = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-h")) HIST = 1;
        else if (!strcmp(argv[a], "-b")) BRIEF = 1;
        else if (!strcmp(argv[a], "-a")) ALL = 1;
        else if (!strcmp(argv[a], "-n")) COUNT = 1;
        else if (!strcmp(argv[a], "-L")) GL = (u64)strtold(argv[++a], 0);
        else if (!strcmp(argv[a], "-A")) AMIN = atof(argv[++a]);
        else if (!strcmp(argv[a], "-X")) AMAX = atof(argv[++a]);
        else if (!strcmp(argv[a], "-f")) file = argv[++a];
        else if (!strcmp(argv[a], "-g")) { gen = 1; GQ1 = parse128(argv[a + 1]); GQ2 = parse128(argv[a + 2]); GB = strtoull(argv[a + 3], 0, 10); GDMIN = atoi(argv[a + 4]); a += 4; }
        else { fprintf(stderr, "bad arg %s\n", argv[a]); return 1; }
    }
    struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
    u128 qmax = 0;
    if (file) {
        FILE *fp = strcmp(file, "-") ? fopen(file, "r") : stdin; char line[4096]; int cap = 1024;
        if (!fp) { perror(file); return 1; }
        LINES = malloc(cap * sizeof(char *));
        while (fgets(line, sizeof line, fp)) {
            fac_t f; if (!parsefac(line, &f)) continue;
            u128 Q = 1; for (int i = 0; i < f.np; i++) for (int k = 0; k < f.e[i]; k++) Q *= f.p[i];
            if (Q > qmax) qmax = Q;
            if (NLINES == cap) { cap *= 2; LINES = realloc(LINES, cap * sizeof(char *)); }
            LINES[NLINES++] = strdup(line);
        }
    } else if (gen) qmax = GQ2;
    else { fprintf(stderr, "need -f FILE or -g Q1 Q2 B DMIN\n"); return 1; }
    SLIM = (u64)(CMAX * cbrt((double)qmax)) + 1024;
    if (!COUNT) sieve(SLIM);
    work_t T; winit(&T);
    work_t *Ws = calloc(NTH, sizeof(work_t)); pthread_t th[512];
    if (file) {
        for (int t = 0; t < NTH; t++) { winit(&Ws[t]); pthread_create(&th[t], 0, fthread, &Ws[t]); }
    } else {
        for (u64 p = 2; p <= (GL > GB ? GL : GB); p++) {
            int ok = 1; for (u64 d = 2; d * d <= p; d++) if (p % d == 0) { ok = 0; break; }
            if (ok) { LOGP[NPR] = log((double)p); PR[NPR++] = p; if (p <= GB) NPRB = NPR; }
        }
        GSUF[NPRB] = 1;
        for (int j = NPRB - 1; j >= 0; j--) { double m = 1; for (int e = 1; e < 64; e++) { double g = gfac(PR[j], e); if (g > m) m = g; if (g < 1e-3) break; } GSUF[j] = GSUF[j + 1] * m; }
        int cap = 1 << 16; TASK = malloc(cap * sizeof(task_t));
        int em[4] = {0, 0, 0, 0};
        for (int k = 0; k < 4 && k < NPRB; k++) { u128 q = PR[k]; while (q < GQ2) { em[k]++; q *= PR[k]; } }
        for (int e0 = 0; e0 <= em[0]; e0++) for (int e1 = 0; e1 <= em[1]; e1++) for (int e2 = 0; e2 <= em[2]; e2++) for (int e3 = 0; e3 <= em[3]; e3++) {
            if (NTASK == cap) { cap *= 2; TASK = realloc(TASK, cap * sizeof(task_t)); }
            TASK[NTASK++] = (task_t){{e0, e1, e2, e3}};
        }
        for (int t = 0; t < NTH; t++) { winit(&Ws[t]); pthread_create(&th[t], 0, gthread, &Ws[t]); }
    }
    for (int t = 0; t < NTH; t++) { pthread_join(th[t], 0); wadd(&T, &Ws[t]); }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double el = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
    char sum[1024]; int o = sprintf(sum, "# Q=%llu %s=%llu cand=%llu valid=%llu time=%.2fs clusters(j valid):", (unsigned long long)T.nq,
        COUNT ? "sum_d" : "tri", (unsigned long long)T.tri, (unsigned long long)T.cand, (unsigned long long)T.valid, el);
    int top = 31; while (top > 1 && !T.hist[top]) top--;
    for (int m = 1; m <= top; m++) o += sprintf(sum + o, " %llu", (unsigned long long)T.hist[m]);
    puts(sum); fprintf(stderr, "%s\n", sum);
    if (COUNT) {   // planning table: cumulative from the highest predicted alpha down
        printf("# plan: alpha_lo  nQ  predT(cost)  pred c2 c3 c4 c5 c6 c7 (buckets with k valid)   cumulative from top\n");
        double cn = 0, cT = 0, cy[8] = {0};
        for (int b = 95; b >= 0; b--) {
            if (!T.pn[b]) continue;
            cn += T.pn[b]; cT += T.pT[b]; for (int k = 0; k < 8; k++) cy[k] += T.py[b][k];
            printf("P %.4f %.0f %.3e", pow(2, (b - 80) / 4.0), cn, cT);
            for (int k = 1; k <= 6; k++) printf(" %.3g", cy[k]);
            printf("\n");
        }
        for (int i = 0; i < T.ntop && i < 20; i++) printf("TOP %.4f %s\n", T.top[i], T.topf[i]);
    }
    if (ALL) {
        printf("# joint table: J m_total count : number of buckets with 0,1,..,m_total valid\n");
        printf("# dead buckets (gcd(s,Q)>1) by m_total:"); for (int mt = 1; mt < 32; mt++) printf(" %llu", (unsigned long long)T.J[0][mt]); printf("\n");
        for (int mt = 1; mt < 32; mt++) {
            u64 tot = 0; for (int m = 0; m < 32; m++) tot += T.J[mt][m];
            if (!tot) continue;
            printf("J %d %llu :", mt, (unsigned long long)tot);
            for (int m = 0; m <= mt && m < 32; m++) printf(" %llu", (unsigned long long)T.J[mt][m]);
            printf("\n");
        }
    }
    return 0;
}
