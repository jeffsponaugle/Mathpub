// sle.c -- C version of Max Alekseyev's res_solve_sigma_abc() (sigma_linear_eq.sage ver. 20260707, with
// Sean Sullivan's "C > 0" fix), for the slices of the A076495 runs.
//
// It solves a*sigma(m) = b*m + c (c > 0) for m <= U coprime to S with the same search tree as the Sage
// code: the same nodes (a, b, c, M, min_prime, omega bound), the same pruning, the same children.  Only
// the completion of a node by m = p^k (Case I) or m = p*q (Case II) is done differently.  The Sage code
// factors a - c and a*(b+c) - b*c, which is nearly all of its run time; here the bounds pin down a few
// candidates (see case1_fast and case2_fast), and factoring (PARI) is the fallback when there are many.
// Max's "odd sigma" branch (a and b + c odd, so the cofactor is a square or twice a square) is ported as
// well: the Legendre-symbol pruning, the even exponents and bigomega bounds, the test that -c*b is a square
// mod a, and the final step t^2 = -c/b (mod a).  That last step is also done from bounds where it can be:
// t^2 = r + j*a with t^2 <= U/M leaves few j; otherwise a is factored and all square roots mod a are found.
//
//   sle [-t threads] [-T fast_limit] [-V] [-F] JOBFILE     lines "k c U Q S", as for split.sage
//     -V  verify: also factor at every node and stop if the two completions differ
//     -F  factor only (the Sage code's way), for comparisons
//     -Q  square branch: try t^2 = r + j*a for up to this many j before taking square roots mod a
//     -X  exact: Max's search tree node for node (no wheel jump, full factoring in the Legendre and
//         squareness tests); slower.  Without it the squareness test is exact only before long wheels
//         (a >= (b - a)*2^20; counted as "forced" in STAT)
// Output per slice, as split.sage: "SOL k x" for each solution c < x <= U with x = Q*y, gcd(y, S) = 1,
// then "JOB k c U Q S seconds", then a "STAT" line (nodes, completions done each way, ...).
// U may be written as 10^E or 1eE.
#include <stdio.h>
#include <gmp.h>
#include <pari/pari.h>
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <unistd.h>

typedef unsigned long long u64;
typedef __uint128_t u128;

static void die(const char *msg) { fprintf(stderr, "sle: %s\n", msg); exit(2); }

// ---------------------------------------------------------------- 64-bit primes
#define SIEVE_LIM (1ull << 26)
static uint8_t *sieve;                         // bit i set: 2i+1 is composite (odd numbers < SIEVE_LIM)
static void sieve_init(void) {
  size_t nb = SIEVE_LIM / 16 + 1;
  sieve = calloc(nb, 1);
  sieve[0] |= 1;                               // 1 is not prime
  for (u64 i = 3; i * i < SIEVE_LIM; i += 2)
    if (!(sieve[i >> 4] >> ((i >> 1) & 7) & 1))
      for (u64 j = i * i; j < SIEVE_LIM; j += 2 * i) sieve[j >> 4] |= 1 << ((j >> 1) & 7);
}
static u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod(u64 a, u64 e, u64 m) {
  u64 r = 1; a %= m;
  while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
  return r;
}
static int mr64(u64 n) {                       // deterministic Miller-Rabin for odd n < 2^64
  static const u64 B[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
  u64 d = n - 1; int s = 0;
  while (!(d & 1)) { d >>= 1; s++; }
  for (int i = 0; i < 7; i++) {
    u64 a = B[i] % n;
    if (!a) continue;
    u64 x = powmod(a, d, n);
    if (x == 1 || x == n - 1) continue;
    int ok = 0;
    for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
    if (!ok) return 0;
  }
  return 1;
}
static int isprime64(u64 n) {
  if (n < 2) return 0;
  if (n < SIEVE_LIM) return n == 2 || ((n & 1) && !(sieve[n >> 4] >> ((n >> 1) & 7) & 1));
  if (!(n & 1)) return 0;
  static const u64 sp[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
  for (int i = 0; i < 14; i++) if (n % sp[i] == 0) return 0;
  return mr64(n);
}
static u64 nextprime64(u64 n) {                // smallest prime > n (Sage's next_prime)
  if (n < 2) return 2;
  u64 p = n + 1 + (n & 1 ? 1 : 0);             // first odd > n
  if (n == 2) p = 3;
  while (!isprime64(p)) { p += 2; if (p < 3) die("prime overflow"); }
  return p;
}
static int is_pp(const mpz_t n) {              // Sage's is_pseudoprime
  if (mpz_cmp_ui(n, 2) < 0) return 0;
  if (mpz_fits_ulong_p(n)) return isprime64(mpz_get_ui(n));
  return mpz_probab_prime_p(n, 25) > 0;         // BPSW + 1 Miller-Rabin round (GMP >= 6.2)
}

// ---------------------------------------------------------------- PARI factoring
// PARI is built with thread-local state (the "-tls" builds); every worker thread starts its own PARI
// stack (pari_thread_start) and factors in place.
typedef struct { int nf; mpz_t p[200]; int e[200]; } fac_t;
typedef struct { int ho, olo, hO, Olo; } aux_t;
typedef struct { mpz_t *v; long n, cap; } zvec;

static void factor_mpz(const mpz_t n, fac_t *F) {         // full factorization of |n| by PARI
  pari_sp av = avma;
  mpz_t m; mpz_init(m); mpz_abs(m, n);
  char *s = mpz_get_str(NULL, 10, m);
  mpz_clear(m);
  GEN G = Z_factor(strtoi(s));
  free(s);
  long l = lg(gel(G, 1)) - 1;
  if (l > 200) die("too many prime factors");
  F->nf = (int)l;
  for (long i = 1; i <= l; i++) {
    char *ps = GENtostr(gcoeff(G, i, 1));
    mpz_set_str(F->p[i - 1], ps, 10);
    pari_free(ps);
    F->e[i - 1] = (int)itos(gcoeff(G, i, 2));
  }
  set_avma(av);
}

// ---------------------------------------------------------------- search state
#define MAXF 64
typedef struct node {
  mpz_t a, b, c, M;
  u64 mp;                                      // min_prime
  int ho, olo, hO, Olo;                        // aux: has 'omega', its lower bound; has 'bigomega', its lower
                                               // bound (the upper bounds are always oo here)
  int nf; u64 fp[MAXF]; uint8_t fe[MAXF];      // prime powers of M beyond coprime_to (for checking solutions)
  struct node *next;                           // free list
} node;

static mpz_t U;                                // bound for M*m (after the coprime_to scaling, as in the Sage code)
static mpz_t COP;                              // coprime_to left after cancelling the small primes 2, 3, 5, ...
static long FAST_T = 100000;
static int VERIFY = 0, FACTOR_ONLY = 0, NTHREADS = 1, EXACT = 0;   // EXACT: Max's search tree node for node

struct mset;
typedef struct {
  long nodes, I_fast, I_fact, II_fast, II_fact, cand_I, cand_II, tried;
  long odd, sq, sq_roots, leg, leg_fact, pari, jumps, undecided, forced;
  double t_pari, t_node_max;                  // seconds in PARI; longest single node (proc + succ)
} stats_t;

typedef struct {
  node **st; long lo, hi, cap;                 // local deque: work at hi, donate from lo
  node *freelist;
  stats_t S;
  mpz_t t[40];                                 // scratch
  fac_t F, F2, F3, F4, Fa, Ft;                 // F3: PARI part of factor_any; F4: Legendre test; Fa: a; Ft: t
  zvec zc, zr, z1, z2, z3;                     // square branch: candidates, roots; root lists for the CRT
  struct pari_thread pth;                      // this thread's PARI stack
  struct mset *S1, *S2, *S3;                   // completion sets for proc()
} tls_t;

// solutions: y with sigma(y) (from the node's prime powers and the completion)
typedef struct { mpz_t y, sy; } sol_t;
static sol_t *sols; static long nsols, capsols;
static pthread_mutex_t sol_mu = PTHREAD_MUTEX_INITIALIZER;

// global work stack
static node **gst; static long gsz, gcap;
static int gidle, gdone;
static pthread_mutex_t g_mu = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t g_cv = PTHREAD_COND_INITIALIZER;

static node *node_new(tls_t *T) {
  node *z = T->freelist;
  if (z) { T->freelist = z->next; return z; }
  z = malloc(sizeof(node));
  mpz_inits(z->a, z->b, z->c, z->M, NULL);
  return z;
}
static void node_free(tls_t *T, node *z) { z->next = T->freelist; T->freelist = z; }

static void sigma_pp(mpz_t r, u64 p, int e) {  // sigma(p^e) = (p^(e+1) - 1)/(p - 1)
  mpz_set_ui(r, p); mpz_pow_ui(r, r, e + 1); mpz_sub_ui(r, r, 1); mpz_divexact_ui(r, r, p - 1);
}

// Record solution y = M/COP * m with sigma(y) = prod sigma(path) * sm.
static void add_sol(tls_t *T, const node *t, const mpz_t m, const mpz_t sm) {
  mpz_t y, sy, s;
  mpz_inits(y, sy, s, NULL);
  mpz_divexact(y, t->M, COP); mpz_mul(y, y, m);
  mpz_set(sy, sm);
  for (int i = 0; i < t->nf; i++) { sigma_pp(s, t->fp[i], t->fe[i]); mpz_mul(sy, sy, s); }
  pthread_mutex_lock(&sol_mu);
  if (nsols == capsols) { capsols = capsols ? 2 * capsols : 64; sols = realloc(sols, capsols * sizeof(sol_t)); }
  mpz_init_set(sols[nsols].y, y); mpz_init_set(sols[nsols].sy, sy); nsols++;
  pthread_mutex_unlock(&sol_mu);
  mpz_clears(y, sy, s, NULL);
  (void)T;
}

// smallest prime factor of g (g divides c, so it is small); 0 if g has a factor beyond trial division
static u64 small_spf(const mpz_t g) {
  if (!mpz_fits_ulong_p(g)) return 0;
  u64 n = mpz_get_ui(g);
  if (n % 2 == 0) return 2;
  for (u64 d = 3; d * d <= n; d += 2) if (n % d == 0) return d;
  return n;
}
static int small_factor(const mpz_t g, u64 *P, int *E) {  // full factorization of a small g; count, or -1
  if (!mpz_fits_ulong_p(g)) return -1;
  u64 n = mpz_get_ui(g);
  int k = 0;
  for (u64 d = 2; d * d <= n; d += (d == 2 ? 1 : 2))
    if (n % d == 0) { int e = 0; while (n % d == 0) { n /= d; e++; } P[k] = d; E[k++] = e; }
  if (n > 1) { P[k] = n; E[k++] = 1; }
  return k;
}

// ---------------------------------------------------------------- factoring (square-root branch)
static long SQ_ENUM = 100000;                  // up to this many j in t^2 = r + j*a: no square roots mod a
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 rho_f(u64 y, u64 c, u64 n) { return (u64)(((u128)y * y + c) % n); }
static u64 rho64(u64 n) {                      // a proper factor of a composite n < 2^64 (Pollard-Brent)
  if (!(n & 1)) return 2;
  for (u64 c = 1;; c++) {
    u64 y = 2, x = 2, ys = 2, g = 1, q = 1, r = 1, m = 128;
    do {
      x = y;
      for (u64 i = 0; i < r; i++) y = rho_f(y, c, n);
      u64 k = 0;
      do {
        ys = y;
        for (u64 i = 0; i < m && i < r - k; i++) { y = rho_f(y, c, n); q = mulmod(q, x > y ? x - y : y - x, n); }
        g = gcd64(q, n);
        k += m;
      } while (k < r && g == 1);
      r <<= 1;
    } while (g == 1);
    if (g == n) {
      do { ys = rho_f(ys, c, n); g = gcd64(x > ys ? x - ys : ys - x, n); } while (g == 1);
    }
    if (g != n) return g;
  }
}
static void fac_add(fac_t *F, const mpz_t p, int e) {
  for (int i = 0; i < F->nf; i++) if (mpz_cmp(F->p[i], p) == 0) { F->e[i] += e; return; }
  if (F->nf == 200) die("too many prime factors");
  mpz_set(F->p[F->nf], p); F->e[F->nf++] = e;
}
static void fac_add_ui(fac_t *F, u64 p, int e) {
  for (int i = 0; i < F->nf; i++) if (mpz_cmp_ui(F->p[i], p) == 0) { F->e[i] += e; return; }
  if (F->nf == 200) die("too many prime factors");
  mpz_set_ui(F->p[F->nf], p); F->e[F->nf++] = e;
}
static void factor_u64(u64 n, fac_t *F) {
  if (n == 1) return;
  if (isprime64(n)) { fac_add_ui(F, n, 1); return; }
  u64 d = rho64(n);
  factor_u64(d, F); factor_u64(n / d, F);
}
static u64 *SMALLP; static int NSMALLP;          // primes < 2^16
static void fac_sort(fac_t *F) {
  for (int i = 1; i < F->nf; i++)
    for (int j = i; j > 0 && mpz_cmp(F->p[j - 1], F->p[j]) > 0; j--) { mpz_swap(F->p[j - 1], F->p[j]); int e = F->e[j - 1]; F->e[j - 1] = F->e[j]; F->e[j] = e; }
}
// Full factorization of |n| (n != 0), primes sorted: trial division, Pollard rho below 2^64, PARI above.
static void factor_any(tls_t *T, const mpz_t n, fac_t *F) {
  mpz_ptr m = T->t[39];
  F->nf = 0;
  mpz_abs(m, n);
  if (mpz_sgn(m) == 0) die("factor_any(0)");
  for (int i = 0; i < NSMALLP && mpz_cmp_ui(m, 1) > 0; i++) {
    u64 p = SMALLP[i];
    if (mpz_fits_ulong_p(m)) {
      u64 v = mpz_get_ui(m);
      if (p * p > v) { fac_add_ui(F, v, 1); mpz_set_ui(m, 1); break; }
      if (i >= 25) { factor_u64(v, F); mpz_set_ui(m, 1); break; }   // after the primes below 100
    }
    if (mpz_divisible_ui_p(m, p)) { int e = 0; while (mpz_divisible_ui_p(m, p)) { mpz_divexact_ui(m, m, p); e++; } fac_add_ui(F, p, e); }
  }
  if (mpz_cmp_ui(m, 1) > 0) {
    if (mpz_fits_ulong_p(m)) factor_u64(mpz_get_ui(m), F);
    else if (is_pp(m)) fac_add(F, m, 1);
    else {
      T->S.pari++;
      struct timespec a0, a1; clock_gettime(CLOCK_MONOTONIC, &a0);
      factor_mpz(m, &T->F3);
      clock_gettime(CLOCK_MONOTONIC, &a1); T->S.t_pari += (a1.tv_sec - a0.tv_sec) + 1e-9 * (a1.tv_nsec - a0.tv_nsec);
      for (int i = 0; i < T->F3.nf; i++) fac_add(F, T->F3.p[i], T->F3.e[i]);
    }
  }
  fac_sort(F);
}

// Trial division of |n| by the primes below 2^16, stopping early; the cofactor is left in m (> 1 or 1).
// Calls f(ctx, p, e) for each prime power found; returns 1 if f asked to stop.
typedef int (*pfun)(void *ctx, const mpz_t p, int e);
static int trial_divide(mpz_t m, const mpz_t n, pfun f, void *ctx, int nprimes) {
  mpz_t pz; mpz_init(pz);
  mpz_abs(m, n);
  int stop = 0;
  for (int i = 0; i < nprimes && i < NSMALLP && mpz_cmp_ui(m, 1) > 0 && !stop; i++) {
    u64 p = SMALLP[i];
    if (mpz_fits_ulong_p(m) && p * p > mpz_get_ui(m)) break;
    if (mpz_divisible_ui_p(m, p)) {
      int e = 0;
      while (mpz_divisible_ui_p(m, p)) { mpz_divexact_ui(m, m, p); e++; }
      mpz_set_ui(pz, p);
      stop = f(ctx, pz, e);
    }
  }
  mpz_clear(pz);
  return stop;
}

// The Sage code's Legendre test: 1 if some prime r dividing s has legendre_symbol(x, r) == -1.
// Exact (-X) mode factors s completely, as the Sage code does.  Otherwise only cheap steps: the Jacobi
// symbol, primes below 1000, and a cofactor that is prime; a composite cofactor the Jacobi symbol cannot
// settle is not factored and the test answers 0 (keep the child).  That prunes less than the Sage code,
// never more; the child's own square-root step rejects such cases quickly.
typedef struct { mpz_srcptr x; int neg; } legctx;
static int leg_f(void *ctx, const mpz_t p, int e) {
  legctx *L = ctx; (void)e;
  if (mpz_cmp_ui(p, 2) == 0) return 0;
  if (mpz_legendre(L->x, p) == -1) { L->neg = 1; return 1; }
  return 0;
}
static int leg_prune(tls_t *T, const mpz_t x, const mpz_t s) {
  T->S.leg++;
  if (mpz_even_p(s)) die("even sigma(q) in the Legendre test");
  if (mpz_cmp_ui(s, 1) == 0) return 0;
  if (mpz_jacobi(x, s) == -1) return 1;        // then some prime to an odd power gives -1
  T->S.leg_fact++;
  if (EXACT) {
    factor_any(T, s, &T->F4);
    for (int i = 0; i < T->F4.nf; i++) if (mpz_legendre(x, T->F4.p[i]) == -1) return 1;
    return 0;
  }
  mpz_ptr m = T->t[38];
  legctx L = {x, 0};
  if (trial_divide(m, s, leg_f, &L, 168)) return 1;          // primes below 1000
  if (mpz_cmp_ui(m, 1) == 0) return 0;
  if (mpz_cmp_ui(m, 1000000) < 0 || is_pp(m)) {             // then m is a prime (below 10^6 after the trial division)
    if (mpz_cmp_ui(m, 2) != 0 && mpz_legendre(x, m) == -1) return 1;
    return 0;
  }
  if (mpz_jacobi(x, m) == -1) return 1;
  T->S.undecided++;                                          // not settled without factoring m: keep the child
  return 0;
}

// ---------------------------------------------------------------- square roots mod a
static void zv_push(zvec *Z, const mpz_t x) {
  if (Z->n == Z->cap) {
    long nc = Z->cap ? 2 * Z->cap : 16;
    Z->v = realloc(Z->v, nc * sizeof(mpz_t));
    for (long i = Z->cap; i < nc; i++) mpz_init(Z->v[i]);
    Z->cap = nc;
  }
  mpz_set(Z->v[Z->n++], x);
}
// s^2 = r (mod p) for an odd prime p and a nonzero square r mod p (Tonelli-Shanks)
static void sqrt_modp(mpz_t s, const mpz_t r0, const mpz_t p) {
  mpz_t r, q, z, c, t, b, x;
  mpz_inits(r, q, z, c, t, b, x, NULL);
  mpz_mod(r, r0, p);
  mpz_sub_ui(q, p, 1);
  int S = 0;
  while (mpz_even_p(q)) { mpz_fdiv_q_2exp(q, q, 1); S++; }
  if (S == 1) { mpz_add_ui(x, p, 1); mpz_fdiv_q_2exp(x, x, 2); mpz_powm(s, r, x, p); }
  else {
    mpz_set_ui(z, 2);
    while (mpz_legendre(z, p) != -1) mpz_add_ui(z, z, 1);
    int m = S;
    mpz_powm(c, z, q, p); mpz_powm(t, r, q, p);
    mpz_add_ui(x, q, 1); mpz_fdiv_q_2exp(x, x, 1); mpz_powm(s, r, x, p);
    while (mpz_cmp_ui(t, 1) != 0) {
      int i = 0;
      mpz_set(x, t);
      while (mpz_cmp_ui(x, 1) != 0) { mpz_mul(x, x, x); mpz_mod(x, x, p); if (++i == m) die("sqrt_modp: not a square"); }
      mpz_set(b, c);
      for (int j = 0; j < m - i - 1; j++) { mpz_mul(b, b, b); mpz_mod(b, b, p); }
      m = i;
      mpz_mul(c, b, b); mpz_mod(c, c, p);
      mpz_mul(t, t, c); mpz_mod(t, t, p);
      mpz_mul(s, s, b); mpz_mod(s, s, p);
    }
  }
  mpz_mul(x, s, s); mpz_sub(x, x, r);
  if (!mpz_divisible_p(x, p)) die("sqrt_modp failed");
  mpz_clears(r, q, z, c, t, b, x, NULL);
}
// All t in [0, p^e) with t^2 = r (mod p^e), appended to out.
static void roots_pp(zvec *out, const mpz_t r0, const mpz_t p, int e) {
  mpz_t pe, rr, r1, pf, s0, x, y, ph, t, inv;
  mpz_inits(pe, rr, r1, pf, s0, x, y, ph, t, inv, NULL);
  mpz_pow_ui(pe, p, e);
  mpz_mod(rr, r0, pe);
  if (mpz_sgn(rr) == 0) {                        // t = 0 mod p^ceil(e/2)
    int h = (e + 1) / 2;
    mpz_pow_ui(ph, p, h); mpz_pow_ui(x, p, e - h);
    if (mpz_cmp_ui(x, 1000000) > 0) die("too many square roots of 0");
    for (u64 k = 0; mpz_cmp_ui(x, k) > 0; k++) { mpz_mul_ui(t, ph, k); zv_push(out, t); }
    goto done;
  }
  int v = 0;
  mpz_set(r1, rr);
  while (mpz_divisible_p(r1, p)) { mpz_divexact(r1, r1, p); v++; }
  if (v & 1) goto done;
  int f = e - v, hv = v / 2;
  mpz_pow_ui(pf, p, f);
  zvec S = {0};
  if (mpz_cmp_ui(p, 2) != 0) {
    if (mpz_legendre(r1, p) != 1) goto done;
    sqrt_modp(s0, r1, p);
    mpz_set(x, p);                               // Newton steps: s0 is a root mod x
    while (mpz_cmp(x, pf) < 0) {
      mpz_mul(x, x, x); if (mpz_cmp(x, pf) > 0) mpz_set(x, pf);
      mpz_mul(y, s0, s0); mpz_sub(y, y, r1);     // s0 -= (s0^2 - r1)/(2 s0)  mod x
      mpz_mul_2exp(t, s0, 1);
      if (!mpz_invert(inv, t, x)) die("roots_pp: no inverse");
      mpz_mul(y, y, inv); mpz_sub(s0, s0, y); mpz_mod(s0, s0, x);
    }
    zv_push(&S, s0); mpz_sub(y, pf, s0); zv_push(&S, y);
  } else {
    unsigned long r1m8 = mpz_fdiv_ui(r1, 8);
    if (f == 1) { mpz_set_ui(y, 1); zv_push(&S, y); }
    else if (f == 2) { if (r1m8 % 4 != 1) goto done; mpz_set_ui(y, 1); zv_push(&S, y); mpz_set_ui(y, 3); zv_push(&S, y); }
    else {
      if (r1m8 != 1) goto done;
      mpz_set_ui(s0, 1);
      for (int j = 3; j < f; j++) {              // s0 is a root mod 2^j; make it one mod 2^(j+1)
        mpz_mul(y, s0, s0); mpz_sub(y, y, r1);
        if (!mpz_divisible_2exp_p(y, j + 1)) { mpz_set_ui(x, 1); mpz_mul_2exp(x, x, j - 1); mpz_add(s0, s0, x); }
      }
      mpz_set_ui(x, 1); mpz_mul_2exp(x, x, f - 1);   // 2^(f-1)
      zv_push(&S, s0);
      mpz_sub(y, pf, s0); zv_push(&S, y);
      mpz_add(y, s0, x); mpz_mod(y, y, pf); zv_push(&S, y);
      mpz_sub(y, pf, s0); mpz_add(y, y, x); mpz_mod(y, y, pf); zv_push(&S, y);
    }
  }
  mpz_pow_ui(ph, p, hv);                         // t = p^hv * (s + k p^f), k < p^hv
  if (mpz_cmp_ui(ph, 1000000) > 0) die("too many square roots");
  for (long i = 0; i < S.n; i++)
    for (u64 k = 0; mpz_cmp_ui(ph, k) > 0; k++) {
      mpz_mul_ui(t, pf, k); mpz_add(t, t, S.v[i]); mpz_mul(t, t, ph); mpz_mod(t, t, pe);
      zv_push(out, t);
    }
  for (long i = 0; i < S.cap; i++) mpz_clear(S.v[i]);
  free(S.v);
done:
  mpz_clears(pe, rr, r1, pf, s0, x, y, ph, t, inv, NULL);
}
// All t in [0, a) with t^2 = r (mod a), from the factorization Fa of a; in T->zr.
static void all_sqrt_mod(tls_t *T, const mpz_t r, const fac_t *Fa) {
  zvec *cur = &T->z1, *nxt = &T->z2, *loc = &T->z3;
  mpz_ptr mod = T->t[32], pe = T->t[33], inv = T->t[34], x = T->t[35];
  cur->n = 0; mpz_set_ui(x, 0); zv_push(cur, x); mpz_set_ui(mod, 1);
  for (int i = 0; i < Fa->nf && cur->n; i++) {
    loc->n = 0;
    roots_pp(loc, r, Fa->p[i], Fa->e[i]);
    mpz_pow_ui(pe, Fa->p[i], Fa->e[i]);
    if (!mpz_invert(inv, mod, pe) && mpz_cmp_ui(pe, 1) > 0) { if (mpz_cmp_ui(mod, 1) != 0) die("CRT: moduli not coprime"); mpz_set_ui(inv, 0); }
    nxt->n = 0;
    for (long j = 0; j < cur->n; j++)
      for (long k = 0; k < loc->n; k++) {        // t = x + mod*((y - x)*inv mod pe)
        mpz_sub(x, loc->v[k], cur->v[j]); mpz_mul(x, x, inv); mpz_mod(x, x, pe);
        mpz_mul(x, x, mod); mpz_add(x, x, cur->v[j]);
        zv_push(nxt, x);
      }
    if (nxt->n > 20000000) die("too many square roots mod a");
    zvec *tmp = cur; cur = nxt; nxt = tmp;
    mpz_mul(mod, mod, pe);
  }
  T->zr.n = 0;
  for (long j = 0; j < cur->n; j++) zv_push(&T->zr, cur->v[j]);
}
// Is x a square mod p^e?
static int square_mod_pp(const mpz_t x, const mpz_t p, int e, mpz_t pe, mpz_t xr) {
  mpz_pow_ui(pe, p, e); mpz_mod(xr, x, pe);
  if (mpz_sgn(xr) == 0) return 1;
  int v = 0;
  while (mpz_divisible_p(xr, p)) { mpz_divexact(xr, xr, p); v++; }
  if (v & 1) return 0;
  int f = e - v;
  if (mpz_cmp_ui(p, 2) != 0) return mpz_legendre(xr, p) == 1;
  if (f == 2) return mpz_fdiv_ui(xr, 4) == 1;
  if (f >= 3) return mpz_fdiv_ui(xr, 8) == 1;
  return 1;
}
typedef struct { mpz_srcptr x; mpz_t pe, xr; } sqctx;
static int sq_f(void *ctx, const mpz_t p, int e) {
  sqctx *Q = ctx;
  return !square_mod_pp(Q->x, p, e, Q->pe, Q->xr);
}
// Is x a square mod a (the Sage code's is_mod_square, via GAP's RootMod)?  Outside exact mode only the same
// cheap steps as leg_prune; a composite cofactor the Jacobi symbol cannot settle counts as "yes", unless
// force is set (the caller's node would walk a long prime wheel): then a cofactor of at most 128 bits is
// factored and the test is exact, as in -X mode.
static int is_square_mod(tls_t *T, const mpz_t x, const mpz_t a, int force) {
  if (mpz_cmp_ui(a, 1) == 0) return 1;
  if (mpz_odd_p(a) && mpz_jacobi(x, a) == -1) return 0;
  mpz_ptr pe = T->t[32], xr = T->t[33], m = T->t[38];
  if (EXACT) {
    factor_any(T, a, &T->Fa);
    for (int i = 0; i < T->Fa.nf; i++) if (!square_mod_pp(x, T->Fa.p[i], T->Fa.e[i], pe, xr)) return 0;
    return 1;
  }
  sqctx Q; Q.x = x; mpz_inits(Q.pe, Q.xr, NULL);
  int stop = trial_divide(m, a, sq_f, &Q, 168);
  if (!stop && mpz_cmp_ui(m, 1) > 0 && (mpz_cmp_ui(m, 1000000) < 0 || is_pp(m)))
    stop = !square_mod_pp(x, m, 1, Q.pe, Q.xr);              // m is a prime
  else if (!stop && mpz_cmp_ui(m, 1) > 0) m = NULL;          // composite cofactor, not factored
  mpz_clears(Q.pe, Q.xr, NULL);
  if (stop) return 0;
  if (m) return 1;
  m = T->t[38];
  if (mpz_odd_p(m) && mpz_jacobi(x, m) == -1) return 0;
  if (force && mpz_sizeinbase(m, 2) <= 128) {
    T->S.forced++;
    factor_any(T, m, &T->Fa);                                 // primes of m are > 1000, after the trial division
    for (int i = 0; i < T->Fa.nf; i++) if (!square_mod_pp(x, T->Fa.p[i], T->Fa.e[i], pe, xr)) return 0;
    return 1;
  }
  T->S.undecided++;
  return 1;
}

static double robin_bound(const mpz_t UM_num, const mpz_t M) {   // robin_bound(U/M)
  double n = mpz_get_d(UM_num) / mpz_get_d(M);
  if (n < 1) return 0;
  if (n <= 5600) return 3.8381;
  return 1.781072418 * log(log(n));
}

// reduce_abc() of the Sage code (non-squarefree, no refs).  Fills z on success.
static int reduce_abc(tls_t *T, node *z, const mpz_t a0, const mpz_t b0, const mpz_t c0, const mpz_t M,
                      u64 mp, const aux_t *ax, int initial) {
  mpz_ptr g = T->t[0], h = T->t[1], x = T->t[2], y = T->t[3];
  mpz_set(z->a, a0); mpz_set(z->b, b0); mpz_set(z->c, c0);
  int omg_lb = ax->ho ? ax->olo : 0;
  int Omg_lb = ax->hO ? ax->Olo : 0;
  if (Omg_lb < omg_lb) Omg_lb = omg_lb;
  for (;;) {
    mpz_gcd(g, z->a, z->c);
    mpz_gcd(h, z->b, g);
    if (mpz_cmp_ui(h, 1) != 0) {
      mpz_divexact(z->a, z->a, h); mpz_divexact(z->b, z->b, h); mpz_divexact(z->c, z->c, h); mpz_divexact(g, g, h);
    }
    if (mpz_cmp_ui(g, 1) == 0) break;
    mpz_gcd(x, M, g);
    if (mpz_cmp_ui(x, 1) > 0) return 0;
    u64 sp = small_spf(g);
    if (!sp) die("gcd(a, c) too large to factor by trial division");
    if (sp < mp) return 0;
    break;
  }
  if (mpz_cmp(z->a, z->b) == 0 && mpz_cmp(z->b, z->c) == 0) {
    if (Omg_lb <= 1) {
      char *s = mpz_get_str(NULL, 10, M);
      printf("WARNING: node with a = b = c (M = %s) is skipped; solutions are M*p for any prime p\n", s);
      free(s);
    }
    return 0;
  }
  mpz_add(x, z->b, z->c);                       // x = b + c
  int abc = mpz_cmp(z->a, x) == 0;              // a == b + c
  if (mpz_cmp(z->a, z->b) >= 0 && !abc) {       // c < 3a - 2b
    mpz_mul_ui(y, z->a, 3); mpz_submul_ui(y, z->b, 2);
    if (mpz_cmp(z->c, y) < 0) return 0;
  }
  mpz_mul_ui(y, M, mp);
  if (mpz_cmp(y, U) > 0 && !abc) return 0;
  if (initial && mpz_sgn(z->c) >= 0) {
    double lhs = mpz_get_d(z->b) / mpz_get_d(z->a) + mpz_get_d(z->c) / mpz_get_d(z->a) / mpz_get_d(U);
    if (lhs > robin_bound(U, M)) return 0;
  }
  if (mpz_cmp(M, U) > 0) return 0;
  mpz_gcd(g, z->a, z->b);
  if (mpz_cmp_ui(g, 1) != 0) return 0;
  mpz_set(z->M, M); z->mp = mp; z->ho = ax->ho; z->olo = ax->olo; z->hO = ax->hO; z->Olo = ax->Olo;
  return 1;
}

static void push_local(tls_t *T, node *z) {
  if (T->hi == T->cap) {
    if (T->lo > 0) { memmove(T->st, T->st + T->lo, (T->hi - T->lo) * sizeof(node *)); T->hi -= T->lo; T->lo = 0; }
    else { T->cap = T->cap ? 2 * T->cap : 1024; T->st = realloc(T->st, T->cap * sizeof(node *)); }
  }
  T->st[T->hi++] = z;
}

static void child_path(node *z, const node *t, u64 p, int e) {
  z->nf = t->nf;
  memcpy(z->fp, t->fp, t->nf * sizeof(u64)); memcpy(z->fe, t->fe, t->nf);
  if (z->nf >= MAXF) die("too many prime factors in M");
  z->fp[z->nf] = p; z->fe[z->nf] = (uint8_t)e; z->nf++;
}

// succ() of the Sage code: children of t, pushed on T's local stack.
static int exact_log(const mpz_t x, u64 p, mpz_t w) {   // largest j with p^j <= x (x >= 1)
  int j = 0;
  mpz_set_ui(w, p);
  while (mpz_cmp(w, x) <= 0) { j++; mpz_mul_ui(w, w, p); }
  return j;
}
static void bump_Omg(int *Omg_lb, int omg_lb, aux_t *ax) {   // n is a square: bigomega even, >= 2*omega
  if ((*Omg_lb & 1) || *Omg_lb < 2 * omg_lb) {
    int nv = *Omg_lb + (*Omg_lb & 1);
    if (nv < 2 * omg_lb) nv = 2 * omg_lb;
    *Omg_lb = nv;
    ax->hO = 1;                                  // its value is set for each child
  }
}
static void succ(tls_t *T, const node *t) {
  mpz_ptr x = T->t[4], UM = T->t[5], g = T->t[6], q = T->t[7], sq = T->t[8], prodP = T->t[9], N = T->t[10],
          D = T->t[11], LN = T->t[12], aU = T->t[13], BU = T->t[14], NQ = T->t[15], DQ = T->t[16],
          prodQ = T->t[17], an = T->t[18], bn = T->t[19], Mn = T->t[20], r = T->t[21], w = T->t[22], v = T->t[23],
          LD = T->t[24], xl = T->t[25], po = T->t[26], lx = T->t[27];
  // (a - b)*min_prime^3 >= max(0, c): no solution with bigomega >= 3
  mpz_sub(x, t->a, t->b); mpz_mul_ui(x, x, t->mp); mpz_mul_ui(x, x, t->mp); mpz_mul_ui(x, x, t->mp);
  if (mpz_sgn(t->c) > 0 ? mpz_cmp(x, t->c) >= 0 : mpz_sgn(x) >= 0) return;
  int omg_lb = t->ho ? (t->olo > 2 ? t->olo : 2) : 2;
  int Omg_lb = t->hO ? (t->Olo > 3 ? t->Olo : 3) : 3;
  if (Omg_lb < omg_lb) Omg_lb = omg_lb;
  mpz_fdiv_q(UM, U, t->M);
  aux_t ax = {t->ho, t->olo, t->hO, t->Olo};
  if (t->ho) ax.olo = omg_lb - 1;
  mpz_add(x, t->b, t->c);
  int odd_sigma = mpz_odd_p(t->a) && mpz_odd_p(x);   // if n is odd, then sigma(n) is odd and n is a square
  int b_even = mpz_even_p(t->b);
  mpz_mul(xl, t->b, t->c); mpz_neg(xl, xl);          // -b*c, for the Legendre tests
  if (odd_sigma) {
    T->S.odd++;
    if (t->mp > 2) {                                  // n is an odd square
      mpz_mul(w, t->a, t->a);
      if (mpz_cmp(w, UM) > 0) return;                 // left to proc()
      // With a >= (b - a)*2^20 the wheel below starts past ~10^6 (jump (1)) and can walk 10^8 primes, as for
      // the nodes x = 2^k*m of sigma(x) = 2x + c: then settle an undecided square test by factoring.
      int force = 0;
      if (!EXACT && mpz_cmp(t->b, t->a) > 0) { mpz_sub(w, t->b, t->a); mpz_mul_2exp(w, w, 20); force = mpz_cmp(t->a, w) >= 0; }
      if (!is_square_mod(T, xl, t->a, force)) return;
      bump_Omg(&Omg_lb, omg_lb, &ax);
    }
  }
  mpz_gcd(g, t->a, t->c);
  if (mpz_cmp_ui(g, 1) > 0 && (!odd_sigma || t->mp > 2 || b_even)) {   // g divides the solution
    if (mpz_cmp(g, UM) > 0) return;
    u64 GP[64]; int GE[64];
    int nG = small_factor(g, GP, GE);
    if (nG < 0) die("gcd(a, c) too large to factor by trial division");
    if (odd_sigma) {                             // round odd exponents of odd primes up to even
      mpz_set_ui(g, 1);
      for (int i = 0; i < nG; i++) {
        if ((GE[i] & 1) && GP[i] > 2) GE[i]++;
        mpz_ui_pow_ui(w, GP[i], GE[i]); mpz_mul(g, g, w);
      }
      if (mpz_cmp(g, UM) > 0) return;
    }
    if (omg_lb < nG) { omg_lb = nG; ax.ho = 1; ax.olo = omg_lb - 1; if (Omg_lb < omg_lb) Omg_lb = omg_lb; }
    int E = 0;
    for (int i = 0; i < nG; i++) E += GE[i];
    if (Omg_lb < E) Omg_lb = E;
    int bi = 0;                                  // the prime power p^e of g with the largest value
    for (int i = 1; i < nG; i++) {
      mpz_ui_pow_ui(x, GP[i], GE[i]); mpz_ui_pow_ui(w, GP[bi], GE[bi]);
      if (mpz_cmp(x, w) > 0) bi = i;
    }
    u64 p = GP[bi]; int e = GE[bi];
    int pexp = odd_sigma && p > 2 ? 2 : 1;
    mpz_fdiv_q(x, UM, g);
    int kmax = exact_log(x, p, w) + e;
    for (int k = e; k <= kmax; k += pexp) {
      mpz_ui_pow_ui(q, p, k); sigma_pp(sq, p, k);
      if (odd_sigma) {
        mpz_set(lx, xl); if (k & 1) mpz_mul_ui(lx, lx, p);
        if (leg_prune(T, lx, sq)) continue;
      }
      if (ax.hO) ax.Olo = Omg_lb - k;
      mpz_mul(an, t->a, sq); mpz_mul(bn, t->b, q); mpz_mul(Mn, t->M, q);
      node *z = node_new(T);
      T->S.tried++;
      if (reduce_abc(T, z, an, bn, t->c, Mn, t->mp, &ax, 0)) { child_path(z, t, p, k); push_local(T, z); }
      else node_free(T, z);
    }
    return;
  }
  // prime wheel
  u64 Pbuf[256]; int P0 = 0, P1 = 0;            // P = Pbuf[P0..P1)
  u64 gen = t->mp - 1;                          // generator state: primes >= mp not dividing M
#define GEN_NEXT(dst) do { do gen = nextprime64(gen); while (mpz_divisible_ui_p(t->M, gen)); (dst) = gen; } while (0)
  u64 p0; GEN_NEXT(p0);
  Pbuf[P1++] = p0;
  mpz_set_ui(prodP, p0); mpz_set_ui(N, p0); mpz_set_ui(D, p0 - 1);
  mpz_mul(aU, t->a, UM);
  mpz_mul(BU, t->b, UM); mpz_add(BU, BU, t->c);   // a*N/D <= b + c/UM  <=>  a*UM*N <= (b*UM + c)*D
  mpz_ptr dab = T->t[28];
  mpz_sub(dab, t->b, t->a);
  int jump_ok = !EXACT && mpz_sgn(dab) > 0 && mpz_sgn(t->c) > 0 && mpz_cmp(t->a, t->c) > 0;
  for (;;) {
    int len = P1 - P0;
    u64 pf = Pbuf[P0];
    int pexp = odd_sigma && pf > 2 ? 2 : 1;                  // exponent step for P[0]
    int oexp = odd_sigma && (pf > 2 || b_even) ? 2 : 1;      // exponents for P[1:]
    if (pexp == 2 && pf == 3) bump_Omg(&Omg_lb, omg_lb, &ax);
    // Jumps (not in Max's code).  A child for the smallest prime P[0] = p and exponent k >= pexp has a
    // cofactor m = p^k * m' with m' > 1; let r > p be the smallest prime of m' (its exponent is >= oexp).
    // Then sigma(m)/m >= (1 + 1/p)(1 + 1/r) and c/(a*m) <= c/(a*p^k*r) <= c/(a*p^pexp*r), so
    //   r * D >= a*(1 + 1/p) - c/p^pexp,   D = (b - a) - a/p.
    // With b > a and a > c:
    //  (1) if D <= 0 there is no such m: skip every p <= a/(b - a);
    //  (2) otherwise r >= r_lb(p) = (a(p+1)p^(pexp-1) - c) / (p^(pexp-1)((b-a)p - a)), and
    //      m >= p^pexp * max(p+1, r_lb(p))^oexp.  If p^pexp (p+1)^oexp > U/M, this p and every larger one
    //      fail: stop.  r_lb decreases as p grows (a > c), so if p^pexp * r_lb(q)^oexp > U/M then every
    //      p' in [p, q] fails too: skip to q.
    // The skipped steps would only have produced children with no solution below them.  The wheel's own
    // state after a skip (omega and bigomega bounds, the LM > UM exit) is what the step-by-step wheel
    // reaches, since all of it only grows with p.
    if (jump_ok) {
      mpz_ptr num = T->t[29], den = T->t[30], y = T->t[31];
      mpz_mul_ui(x, dab, pf); mpz_sub(x, x, t->a);                     // (b-a)p - a
      u64 pend = 0;
      if (mpz_sgn(x) <= 0) {                                          // (1)
        mpz_fdiv_q(w, t->a, dab);                                     // largest p with (b-a)p <= a
        if (!mpz_fits_ulong_p(w) || mpz_cmp_ui(w, 1ull << 62) >= 0) return;
        pend = mpz_get_ui(w);
      } else {                                                        // (2)
        mpz_ui_pow_ui(y, pf, pexp); mpz_ui_pow_ui(w, pf + 1, oexp); mpz_mul(y, y, w);
        if (mpz_cmp(y, UM) > 0) return;                               // p^pexp (p+1)^oexp > U/M
        // B(q) = p^pexp * r_lb(q)^oexp > U/M  <=>  p^pexp * num(q)^oexp > U/M * den(q)^oexp
        #define RLB_BIG(q) ({ u64 q_ = (q); \
          mpz_ui_pow_ui(num, q_, pexp - 1); mpz_mul_ui(num, num, q_ + 1); mpz_mul(num, num, t->a); mpz_sub(num, num, t->c); \
          mpz_mul_ui(den, dab, q_); mpz_sub(den, den, t->a); mpz_ui_pow_ui(w, q_, pexp - 1); mpz_mul(den, den, w); \
          int big_ = 0; \
          if (mpz_sgn(den) > 0 && mpz_sgn(num) > 0) { \
            mpz_set_ui(w, pf + 1); mpz_mul(w, w, den); \
            if (mpz_cmp(num, w) > 0) {                 /* r_lb(q) > p + 1 */ \
              mpz_pow_ui(v, num, oexp); mpz_ui_pow_ui(w, pf, pexp); mpz_mul(v, v, w); \
              mpz_pow_ui(w, den, oexp); mpz_mul(w, w, UM); \
              big_ = mpz_cmp(v, w) > 0; } } \
          big_; })
        if (RLB_BIG(pf)) {
          u64 lo = pf, step = 1;                                      // largest q with RLB_BIG(q)
          while (step < (1ull << 61) && lo + step < (1ull << 62) && RLB_BIG(lo + step)) { lo += step; step <<= 1; }
          while (step > 1) { step >>= 1; if (lo + step < (1ull << 62) && RLB_BIG(lo + step)) lo += step; }
          pend = lo;
        }
        #undef RLB_BIG
      }
      if (pend >= pf) {
        if (pend >= (1ull << 62)) return;
        if (odd_sigma && pf < 3 && pend >= 3) bump_Omg(&Omg_lb, omg_lb, &ax);   // the step-by-step wheel passes P[0] = 3
        gen = pend;
        u64 pn; GEN_NEXT(pn);
        P0 = 0; P1 = 0; Pbuf[P1++] = pn;
        mpz_set_ui(prodP, pn); mpz_set_ui(N, pn); mpz_set_ui(D, pn - 1);
        T->S.jumps++;
        continue;
      }
    }
    if (Omg_lb < pexp + (len - 1) * oexp) die("wheel invariant");
    // LM = prod_P^oexp * P[0]^(Omg_lb - len*oexp), a lower bound for n; kept as LN/LD below
    int ee = Omg_lb - len * oexp;
    mpz_pow_ui(LN, prodP, oexp);
    if (ee >= 0) { mpz_ui_pow_ui(w, pf, ee); mpz_mul(LN, LN, w); }
    else { mpz_ui_pow_ui(w, pf, -ee); if (!mpz_divisible_p(LN, w)) die("LM is not an integer"); mpz_divexact(LN, LN, w); }
    mpz_set_ui(LD, 1);
    if (mpz_cmp(t->a, t->b) >= 0) {
      mpz_root(r, UM, Omg_lb);
      mpz_mul(x, r, r);
      if (mpz_cmp(x, LN) > 0) mpz_sqrt(r, LN);
      mpz_sub(x, t->a, t->b); mpz_mul(x, x, LN);
      mpz_fdiv_q(w, LN, r); mpz_add(x, x, w); mpz_add(x, x, r); mpz_add_ui(x, x, 1);
      if (mpz_cmp(x, t->c) > 0) return;
    }
    for (;;) {
      if (len >= omg_lb) { mpz_mul(x, aU, N); mpz_mul(w, BU, D); if (mpz_cmp(x, w) > 0) break; }
      if (len + 1 > omg_lb) {
        omg_lb = len + 1;
        int tt = pexp + (omg_lb - 1) * oexp;
        if (tt > Omg_lb) { mpz_ui_pow_ui(w, pf, tt - Omg_lb); mpz_mul(LN, LN, w); Omg_lb = tt; }
        ax.ho = 1; ax.olo = omg_lb - 1;
      }
      u64 pn; GEN_NEXT(pn);
      if (P1 == 256) { memmove(Pbuf, Pbuf + P0, (P1 - P0) * sizeof(u64)); P1 -= P0; P0 = 0; if (P1 == 256) die("wheel too long"); }
      Pbuf[P1++] = pn; len++;
      mpz_mul_ui(prodP, prodP, pn);
      mpz_mul_ui(LN, LN, pn); mpz_mul_ui(LD, LD, pf);
      if (oexp == 2) { mpz_mul_ui(LN, LN, pn); mpz_mul_ui(LD, LD, pf); }
      mpz_mul(x, UM, LD);
      if (mpz_cmp(LN, x) > 0) return;
      mpz_mul_ui(N, N, pn); mpz_mul_ui(D, D, pn - 1);
    }
    u64 p = Pbuf[P0++];
    mpz_divexact_ui(N, N, p); mpz_divexact_ui(D, D, p - 1); mpz_divexact_ui(prodP, prodP, p);
    mpz_pow_ui(w, prodP, oexp); mpz_fdiv_q(x, UM, w);
    int kmax = exact_log(x, p, w);               // exponents pexp, 2*pexp, ... <= exact_log(UM // prod_P^oexp, p)
    mpz_set_ui(q, 1);
    mpz_ui_pow_ui(po, p, pexp);
    int leg = odd_sigma && (p > 2 || b_even);
    for (int k = pexp; k <= kmax; k += pexp) {
      mpz_mul(q, q, po);
      sigma_pp(sq, p, k);
      if (leg) {
        mpz_set(lx, xl); if (k & 1) mpz_mul_ui(lx, lx, p);
        if (leg_prune(T, lx, sq)) continue;
      }
      if (ax.hO) ax.Olo = Omg_lb - k;
      mpz_mul(an, t->a, sq); mpz_mul(bn, t->b, q); mpz_mul(Mn, t->M, q);
      node *z = node_new(T);
      T->S.tried++;
      if (!reduce_abc(T, z, an, bn, t->c, Mn, P1 > P0 ? Pbuf[P0] : p + 1, &ax, 0)) { node_free(T, z); continue; }
      // replace p/(p-1) by sigma(q)/q and check that the wheel can still reach b/a
      mpz_mul(NQ, N, sq); mpz_mul(DQ, D, q);
      mpz_pow_ui(prodQ, prodP, oexp); mpz_mul(prodQ, prodQ, q);
      u64 rr = P1 > P0 ? Pbuf[P1 - 1] : p;
      int ok = 1;
      for (;;) {
        mpz_mul(v, aU, NQ); mpz_mul(w, BU, DQ);
        if (mpz_cmp(v, w) > 0) break;
        rr = nextprime64(rr);
        mpz_mul_ui(prodQ, prodQ, rr); if (oexp == 2) mpz_mul_ui(prodQ, prodQ, rr);
        if (mpz_cmp(prodQ, UM) > 0) { ok = 0; break; }
        mpz_mul_ui(NQ, NQ, rr); mpz_mul_ui(DQ, DQ, rr - 1);
      }
      if (ok) { child_path(z, t, p, k); push_local(T, z); }
      else node_free(T, z);
    }
  }
#undef GEN_NEXT
}

// ---------------------------------------------------------------- completions
// Each completion routine fills a set of m values (with sigma(m)); 'sets' are small arrays.
typedef struct mset { int n; mpz_t m[64]; mpz_t sm[64]; } mset;
static void mset_add(mset *S, const mpz_t m, const mpz_t sm) {
  for (int i = 0; i < S->n; i++) if (mpz_cmp(S->m[i], m) == 0) return;
  if (S->n == 64) die("too many completions at one node");
  mpz_set(S->m[S->n], m); mpz_set(S->sm[S->n], sm); S->n++;
}
static int mset_eq(const mset *A, const mset *B) {
  if (A->n != B->n) return 0;
  for (int i = 0; i < A->n; i++) {
    int f = 0;
    for (int j = 0; j < B->n; j++) if (mpz_cmp(A->m[i], B->m[j]) == 0) { f = 1; break; }
    if (!f) return 0;
  }
  return 1;
}
static mset *mset_new(void) { mset *S = malloc(sizeof(mset)); S->n = 0; for (int i = 0; i < 64; i++) mpz_inits(S->m[i], S->sm[i], NULL); return S; }

// Case I, m = p^k (k >= 1), from 1 + 1/p <= b/a + c/(a*p^k) < p/(p-1): (a - c)/A <= p <= (a - 1)/A + 1
// with A = b - a > 0.  Returns 0 (caller factors) if A <= 0 or there are more than FAST_T candidates.
static int case1_fast(tls_t *T, const node *t, const mpz_t UM, int Omg_lb, mset *out) {
  mpz_ptr A = T->t[0], lo = T->t[1], hi = T->t[2], p = T->t[3], Ap = T->t[4], Cp = T->t[5], R = T->t[6], x = T->t[7];
  mpz_sub(A, t->b, t->a);
  if (mpz_sgn(A) <= 0 || mpz_sgn(t->c) <= 0) return 0;
  mpz_sub(x, t->a, t->c); mpz_cdiv_q(lo, x, A);
  if (mpz_cmp_ui(lo, t->mp) < 0) mpz_set_ui(lo, t->mp);
  mpz_sub_ui(x, t->a, 1); mpz_fdiv_q(hi, x, A); mpz_add_ui(hi, hi, 1);
  if (mpz_cmp(hi, UM) > 0) mpz_set(hi, UM);     // p^k <= UM
  mpz_sub(x, hi, lo);
  if (mpz_cmp_si(x, FAST_T) > 0) return 0;
  for (mpz_set(p, lo); mpz_cmp(p, hi) <= 0; mpz_add_ui(p, p, 1)) {
    T->S.cand_I++;
    // ((a-b)*p + b) * p^k = (p-1)*c + a
    mpz_sub(Ap, t->a, t->b); mpz_mul(Ap, Ap, p); mpz_add(Ap, Ap, t->b);
    if (mpz_sgn(Ap) <= 0) continue;
    mpz_sub_ui(Cp, p, 1); mpz_mul(Cp, Cp, t->c); mpz_add(Cp, Cp, t->a);
    if (!mpz_divisible_p(Cp, Ap)) continue;
    mpz_divexact(R, Cp, Ap);
    if (mpz_cmp(R, p) < 0) continue;
    int k = 0;
    mpz_set(x, R);
    while (mpz_divisible_p(x, p)) { mpz_divexact(x, x, p); k++; }
    if (mpz_cmp_ui(x, 1) != 0 || k < 1 || k < Omg_lb) continue;
    if (!is_pp(p) || mpz_divisible_p(t->M, p)) continue;
    // sigma(p^k) = (p*R - 1)/(p - 1)
    mpz_mul(x, p, R); mpz_sub_ui(x, x, 1); mpz_sub_ui(Ap, p, 1); mpz_divexact(x, x, Ap);
    mset_add(out, R, x);
  }
  return 1;
}

// Case I by factoring a - c, as in the Sage code (also handles A <= 0).
static void case1_factor(tls_t *T, const node *t, int Omg_lb, mset *out) {
  mpz_ptr x = T->t[0], A = T->t[1], C = T->t[2], R = T->t[3], s = T->t[4];
  mpz_sub(x, t->a, t->c);
  factor_mpz(x, &T->F);
  for (int i = 0; i < T->F.nf; i++) {
    mpz_ptr p = T->F.p[i];
    if (mpz_cmp_ui(p, t->mp) < 0 || mpz_divisible_p(t->M, p)) continue;
    mpz_sub(A, t->a, t->b); mpz_mul(A, A, p); mpz_add(A, A, t->b);
    mpz_sub_ui(C, p, 1); mpz_mul(C, C, t->c); mpz_add(C, C, t->a);
    if (mpz_sgn(A) == 0) {
      if (mpz_sgn(C) == 0) printf("WARNING: node has solution M*p^k for any k >= 1\n");
      continue;
    }
    if (mpz_sgn(C) == 0 || !mpz_divisible_p(C, A)) continue;
    mpz_divexact(R, C, A);
    if (mpz_sgn(R) <= 0) continue;
    int k = 0;
    mpz_set(x, R);
    while (mpz_divisible_p(x, p)) { mpz_divexact(x, x, p); k++; }
    if (mpz_cmp_ui(x, 1) != 0 || k < Omg_lb) continue;
    mpz_mul(s, p, R); mpz_sub_ui(s, s, 1); mpz_sub_ui(x, p, 1); mpz_divexact(s, s, x);   // sigma(p^k); k = 0 gives 1
    mset_add(out, R, s);
  }
}

// Case II, m = p*q, mp <= p < q, p*q <= UM.  With s = p + q and t = p*q: A*t - a*s = a - c (A = b - a),
// so a*s = c - a (mod |A|); each s gives t, then p, q from s^2 - 4t.  Returns 0 if too many candidates.
static int case2_fast(tls_t *T, const node *t, const mpz_t UM, mset *out) {
  mpz_ptr A = T->t[0], mA = T->t[1], slo = T->t[2], shi = T->t[3], x = T->t[4], s0 = T->t[5], s = T->t[6],
          num = T->t[7], tt = T->t[8], disc = T->t[9], r = T->t[10], p = T->t[11], q = T->t[12], y = T->t[13];
  if (mpz_sgn(t->c) <= 0) return 0;
  mpz_sub(A, t->b, t->a);
  mpz_abs(mA, A);
  mpz_set_ui(slo, 2 * t->mp + 1);
  mpz_fdiv_q_ui(shi, UM, t->mp); mpz_add_ui(shi, shi, t->mp);
  if (mpz_sgn(A) > 0) {
    mpz_mul(x, A, UM); mpz_sub(x, x, t->a); mpz_add(x, x, t->c); mpz_fdiv_q(x, x, t->a);
    if (mpz_cmp(x, shi) < 0) mpz_set(shi, x);
    if (mpz_cmp(t->a, t->c) >= 0) {
      mpz_sub(x, t->a, t->c); mpz_mul(x, x, A); mpz_addmul(x, t->a, t->a);   // D = a^2 + A*(a - c)
      mpz_sqrt(x, x); mpz_add(x, x, t->a); mpz_mul_2exp(x, x, 1); mpz_fdiv_q(x, x, A);
      if (mpz_cmp(x, slo) > 0) mpz_set(slo, x);
    }
  } else {
    mpz_sub(x, t->c, t->a); mpz_sub_ui(x, x, 1); mpz_fdiv_q(x, x, t->a);
    if (mpz_cmp(x, shi) < 0) mpz_set(shi, x);
  }
  if (mpz_cmp(shi, slo) < 0) return 1;
  if (mpz_cmp_ui(mA, 1) > 0) {
    if (!mpz_invert(s0, t->a, mA)) die("gcd(a, b) != 1 in case II");
    mpz_sub(x, t->c, t->a); mpz_mul(s0, s0, x); mpz_fdiv_r(s0, s0, mA);
  } else mpz_set_ui(s0, 0);
  mpz_sub(x, s0, slo); mpz_fdiv_r(x, x, mA); mpz_add(s, slo, x);      // first s >= slo with s = s0 mod |A|
  if (mpz_cmp(s, shi) > 0) return 1;
  mpz_sub(x, shi, s); mpz_fdiv_q(x, x, mA);
  if (mpz_cmp_si(x, FAST_T) >= 0) return 0;
  for (; mpz_cmp(s, shi) <= 0; mpz_add(s, s, mA)) {
    T->S.cand_II++;
    mpz_mul(num, t->a, s); mpz_add(num, num, t->a); mpz_sub(num, num, t->c);
    if (!mpz_divisible_p(num, A)) continue;
    mpz_divexact(tt, num, A);
    if (mpz_sgn(tt) <= 0 || mpz_cmp(tt, UM) > 0) continue;
    mpz_mul(disc, s, s); mpz_submul_ui(disc, tt, 4);
    if (mpz_sgn(disc) <= 0 || !mpz_perfect_square_p(disc)) continue;
    mpz_sqrt(r, disc);
    mpz_sub(p, s, r); mpz_fdiv_q_2exp(p, p, 1);
    mpz_add(q, s, r); mpz_fdiv_q_2exp(q, q, 1);
    if (mpz_cmp_ui(p, t->mp) < 0) continue;
    if (mpz_divisible_p(t->M, p) || mpz_divisible_p(t->M, q) || !is_pp(p) || !is_pp(q)) continue;
    mpz_add_ui(x, p, 1); mpz_add_ui(y, q, 1); mpz_mul(x, x, y);
    mset_add(out, tt, x);
  }
  return 1;
}

static void enum_divisors(const fac_t *F, int i, mpz_t d, mpz_t *out, long *n, long cap) {
  if (i == F->nf) { if (*n >= cap) die("too many divisors"); mpz_set(out[(*n)++], d); return; }
  mpz_t dd; mpz_init_set(dd, d);
  for (int e = 0; e <= F->e[i]; e++) {
    enum_divisors(F, i + 1, dd, out, n, cap);
    if (e < F->e[i]) mpz_mul(dd, dd, F->p[i]);
  }
  mpz_clear(dd);
}

// Case II by factoring C = a*(b+c) - b*c and running through its divisors, as in the Sage code.
// Returns the completions with p*q <= UM only (the Sage code drops the others at the end).
static void case2_factor(tls_t *T, const node *t, const mpz_t UM, const mpz_t A, const mpz_t B, const mpz_t C, mset *out) {
  mpz_ptr d = T->t[14], x = T->t[15], p = T->t[16], q = T->t[17], y = T->t[18], m = T->t[19], Cd = T->t[20];
  factor_mpz(C, &T->F2);
  long nd = 1;
  for (int i = 0; i < T->F2.nf; i++) nd *= T->F2.e[i] + 1;
  if (nd > 50000000) die("too many divisors");
  mpz_t *ds = malloc(nd * sizeof(mpz_t));
  for (long i = 0; i < nd; i++) mpz_init(ds[i]);
  long n = 0;
  mpz_set_ui(d, 1);
  enum_divisors(&T->F2, 0, d, ds, &n, nd);
  int negok;                                     // A*min_prime + B < 0
  mpz_mul_ui(x, A, t->mp); mpz_add(x, x, B); negok = mpz_sgn(x) < 0;
  for (long i = 0; i < n; i++) {
    mpz_ptr dv = ds[i];
    if (mpz_sgn(C) > 0) { mpz_mul(x, dv, dv); if (mpz_cmp(x, C) >= 0) continue; }   // the Sage loop breaks here (sorted divisors)
    mpz_divexact(Cd, C, dv);
    for (int sgn = 1; sgn >= -1; sgn -= 2) {
      if (sgn < 0 && !negok) break;
      // p = (sgn*d - B)/A, q = (sgn*C/d - B)/A
      if (sgn > 0) mpz_sub(x, dv, B); else { mpz_neg(x, dv); mpz_sub(x, x, B); }
      if (!mpz_divisible_p(x, A)) continue;
      mpz_divexact(p, x, A);
      if (sgn > 0) mpz_sub(x, Cd, B); else { mpz_neg(x, Cd); mpz_sub(x, x, B); }
      mpz_fdiv_q(q, x, A);
      if (!is_pp(p) || mpz_divisible_p(t->M, p) || !is_pp(q) || mpz_divisible_p(t->M, q)) continue;
      if (mpz_cmp_ui(p, t->mp) < 0 || mpz_cmp_ui(q, t->mp) < 0) continue;
      mpz_mul(m, p, q);
      if (mpz_cmp(m, UM) > 0) continue;
      mpz_add_ui(x, p, 1); mpz_add_ui(y, q, 1); mpz_mul(x, x, y);
      mset_add(out, m, x);
    }
  }
  for (long i = 0; i < nd; i++) mpz_clear(ds[i]);
  free(ds);
}

static void print_node(const node *t) {
  gmp_fprintf(stderr, "node a=%Zd b=%Zd c=%Zd M=%Zd mp=%llu omega=%d:%d bigomega=%d:%d\n", t->a, t->b, t->c, t->M,
              t->mp, t->ho, t->olo, t->hO, t->Olo);
}

// proc()'s square-root branch: a, b + c odd, min_prime > 2, a^2 > U/M.  The cofactor is t^2 with
// a*sigma(t^2) = b*t^2 + c, so t^2 = r (mod a) with r = -c/b mod a, and t^2 <= U/M < a^2.  The Sage code
// takes all square roots of r mod a.  Here, when (U/M)/a is small, t^2 = r + j*a is tried for each j.
static void square_branch(tls_t *T, const node *t, const mpz_t UM, int omg_lb, int Omg_lb) {
  mpz_ptr rr = T->t[0], x = T->t[1], tt = T->t[2], jmax = T->t[3], val = T->t[4], s = T->t[5], y = T->t[6];
  T->S.sq++;
  zvec *C = &T->zc;
  C->n = 0;
  if (mpz_cmp_ui(t->a, 1) == 0) mpz_set_ui(rr, 0);
  else {
    if (!mpz_invert(rr, t->b, t->a)) die("square branch: b not invertible mod a");
    mpz_mul(rr, rr, t->c); mpz_neg(rr, rr); mpz_mod(rr, rr, t->a);
  }
  mpz_sub(jmax, UM, rr);
  if (mpz_sgn(jmax) >= 0) mpz_fdiv_q(jmax, jmax, t->a); else mpz_set_si(jmax, -1);
  int enumerate = mpz_cmp_si(jmax, SQ_ENUM) <= 0;
  if (enumerate) {
    mpz_set(val, rr);
    for (long j = 0; mpz_cmp_si(jmax, j) >= 0; j++, mpz_add(val, val, t->a)) {
      if (mpz_sgn(val) == 0 || !mpz_perfect_square_p(val)) continue;
      mpz_sqrt(tt, val);
      zv_push(C, tt);
    }
  }
  if (!enumerate || VERIFY) {
    T->S.sq_roots++;
    factor_any(T, t->a, &T->Fa);
    all_sqrt_mod(T, rr, &T->Fa);
    mpz_sqrt(s, UM);                             // keep the roots t with t^2 <= UM (t = 0 stands for a)
    long n0 = C->n, found = 0;
    for (long i = 0; i < T->zr.n; i++) {
      mpz_ptr r0 = T->zr.v[i];
      if (mpz_sgn(r0) == 0 || mpz_cmp(r0, s) > 0) continue;
      if (enumerate) {                           // verify: the same t as the enumeration
        int f = 0;
        for (long k = 0; k < n0; k++) if (mpz_cmp(C->v[k], r0) == 0) { f = 1; break; }
        if (!f) { print_node(t); die("square branch mismatch (root not enumerated)"); }
        found++;
      } else zv_push(C, r0);
    }
    if (enumerate && found != n0) { print_node(t); die("square branch mismatch (count)"); }
  }
  for (long i = 0; i < C->n; i++) {
    mpz_ptr tv = C->v[i];
    if (mpz_cmp_ui(tv, 1) == 0) continue;
    mpz_gcd(x, t->M, tv);
    if (mpz_cmp_ui(x, 1) > 0) continue;
    factor_any(T, tv, &T->Ft);
    if (mpz_cmp_ui(T->Ft.p[0], t->mp) < 0) continue;
    int om = T->Ft.nf, Om = 0;
    mpz_set_ui(s, 1);                            // sigma(t^2)
    for (int k = 0; k < T->Ft.nf; k++) {
      Om += 2 * T->Ft.e[k];
      mpz_pow_ui(x, T->Ft.p[k], 2 * T->Ft.e[k] + 1); mpz_sub_ui(x, x, 1);
      mpz_sub_ui(y, T->Ft.p[k], 1); mpz_divexact(x, x, y); mpz_mul(s, s, x);
    }
    if (om < omg_lb || Om < Omg_lb) continue;
    mpz_mul(x, t->a, s);
    mpz_mul(y, tv, tv); mpz_mul(y, y, t->b); mpz_add(y, y, t->c);
    if (mpz_cmp(x, y) != 0) continue;
    mpz_mul(y, tv, tv);
    add_sol(T, t, y, s);
  }
}

// proc() of the Sage code.
static void proc(tls_t *T, const node *t) {
  mpz_ptr UM = T->t[21], x = T->t[22], y = T->t[23];
  mpz_fdiv_q(UM, U, t->M);
  if (mpz_cmp_ui(UM, t->mp) < 0) return;
  int omg_lb = t->ho ? t->olo : 0;
  int Omg_lb = t->hO ? t->Olo : 0;
  if (Omg_lb < omg_lb) Omg_lb = omg_lb;
  mpz_add(x, t->b, t->c);
  if (mpz_odd_p(t->a) && mpz_odd_p(x) && t->mp > 2) {
    mpz_mul(y, t->a, t->a);
    if (mpz_cmp(y, UM) > 0) { square_branch(T, t, UM, omg_lb, Omg_lb); return; }
  }
  mset *S1 = T->S1, *S2 = T->S2;
  S1->n = S2->n = 0;
  // Case I: m = p^k
  if (omg_lb <= 1) {
    if (mpz_cmp(t->a, t->c) == 0) {
      // p^(k-1) * ((a-b)*p + b) = a with k - 1 = valuation(a, p)
      u64 GP[64]; int GE[64];
      int nG = small_factor(t->a, GP, GE);
      if (nG < 0) die("a == c too large for trial division");
      for (int i = 0; i < nG; i++) {
        int k = GE[i] + 1;
        if (k < Omg_lb || GP[i] < t->mp || mpz_divisible_ui_p(t->M, GP[i])) continue;
        mpz_sub(x, t->a, t->b); mpz_mul_ui(x, x, GP[i]); mpz_add(x, x, t->b);
        mpz_ui_pow_ui(y, GP[i], GE[i]); mpz_mul(x, x, y);
        if (mpz_cmp(x, t->a) != 0) continue;
        mpz_ui_pow_ui(x, GP[i], k); sigma_pp(y, GP[i], k);
        mset_add(S1, x, y);
      }
    } else {
      int fast = !FACTOR_ONLY && case1_fast(T, t, UM, Omg_lb, S1);
      if (fast) T->S.I_fast++; else T->S.I_fact++;
      if (!fast || VERIFY) {
        mset *dst = fast ? S2 : S1;
        case1_factor(T, t, Omg_lb, dst);
        if (fast) {
          // the factoring way may also give m = 1 (k = 0) when a = b + c, and m > UM; the fast way gives neither
          mset *S3 = T->S3; S3->n = 0;
          for (int i = 0; i < S2->n; i++)        // the Sage code drops m > UM only at the end
            if (mpz_cmp_ui(S2->m[i], 1) > 0 && mpz_cmp(S2->m[i], UM) <= 0) mset_add(S3, S2->m[i], S2->sm[i]);
          if (!mset_eq(S1, S3)) { print_node(t); die("case I mismatch"); }
          S2->n = 0;
        }
      }
    }
  }
  // Case II: m = p*q
  if (Omg_lb <= 2) {
    if (mpz_cmp(t->a, t->b) == 0) {
      if (mpz_cmp_ui(t->a, 1) != 0) die("a == b != 1");
      mpz_sub_ui(x, t->c, 1);                    // p + q = c - 1
      if (mpz_odd_p(x)) {
        mpz_sub_ui(y, t->c, 3);
        if (2 >= t->mp && !mpz_divisible_ui_p(t->M, 2) && is_pp(y) && !mpz_divisible_p(t->M, y)) {
          mpz_mul_ui(x, y, 2); mpz_add_ui(y, y, 1); mpz_mul_ui(y, y, 3);
          mset_add(S1, x, y);
        }
      } else {
        if (!mpz_fits_slong_p(x)) die("c too large");
        long s = mpz_get_si(x), B = (s - 1) / 2;
        mpz_set_si(y, s); mpz_mul(y, y, y); mpz_submul_ui(y, UM, 4);
        if (mpz_sgn(y) >= 0) { mpz_sqrt(y, y); long Bs = (s - (long)mpz_get_ui(y)) / 2; if (Bs < B) B = Bs; }
        for (u64 p = t->mp; (long)p <= B; p++) {
          if (!isprime64(p)) continue;
          long qv = s - (long)p;
          if (mpz_divisible_ui_p(t->M, p) || mpz_divisible_ui_p(t->M, (u64)qv) || !isprime64((u64)qv)) continue;
          mpz_set_ui(x, p); mpz_mul_ui(x, x, (u64)qv);
          mpz_set_ui(y, p + 1); mpz_mul_ui(y, y, (u64)qv + 1);
          mset_add(S1, x, y);
        }
      }
    } else {
      mpz_ptr A = T->t[24], B = T->t[25], C = T->t[26], lmin = T->t[27], lmax = T->t[28], r = T->t[29], w = T->t[30];
      mpz_sub(A, t->b, t->a); mpz_neg(B, t->a);
      mpz_add(C, t->b, t->c); mpz_mul(C, C, t->a); mpz_submul(C, t->b, t->c);
      if (mpz_sgn(A) < 0) { mpz_neg(A, A); mpz_neg(B, B); }
      // lhs_min, lhs_max (strict) as in the Sage code
      mpz_mul_ui(w, A, t->mp); mpz_add(w, w, B);  // A*mp + B
      mpz_neg(x, A); mpz_mul_ui(x, x, t->mp);     // -A*mp
      if (mpz_cmp(B, x) >= 0) mpz_mul(lmin, w, w);
      else {
        mpz_mul(lmin, A, A); mpz_mul(lmin, lmin, UM);
        mpz_mul(x, A, B); mpz_mul_ui(y, x, t->mp); mpz_add(lmin, lmin, y);
        mpz_mul(y, x, UM); mpz_fdiv_q_ui(y, y, t->mp); mpz_add(lmin, lmin, y);
        mpz_mul(y, B, B); mpz_add(lmin, lmin, y);
      }
      if (mpz_sgn(B) >= 0) {
        mpz_mul(lmax, A, A); mpz_mul(lmax, lmax, UM);
        mpz_mul(x, A, B); mpz_mul_ui(y, x, t->mp); mpz_add(lmax, lmax, y);
        mpz_mul(y, x, UM); mpz_add_ui(y, y, t->mp - 1); mpz_fdiv_q_ui(y, y, t->mp); mpz_add(lmax, lmax, y);
        mpz_mul(y, B, B); mpz_add(lmax, lmax, y);
      } else {
        mpz_sqrt(r, UM);
        mpz_add_ui(x, r, t->mp); mpz_mul(x, x, A); mpz_neg(x, x);   // -A*(r + mp)
        mpz_mul_2exp(y, B, 1);                                       // 2B
        if (mpz_cmp(y, x) >= 0) {
          mpz_mul(lmax, A, A); mpz_mul(lmax, lmax, UM);
          mpz_mul(x, A, B); mpz_mul(x, x, r); mpz_mul_2exp(x, x, 1); mpz_add(lmax, lmax, x);
          mpz_mul(y, B, B); mpz_add(lmax, lmax, y);
        } else mpz_mul(lmax, w, w);
      }
      int inrange = mpz_cmp(lmin, C) <= 0 && mpz_cmp(C, lmax) <= 0;
      if (mpz_sgn(C) == 0) {
        if (inrange && mpz_divisible_p(B, A)) {
          mpz_divexact(x, B, A); mpz_neg(x, x);
          if (is_pp(x) && !mpz_divisible_p(t->M, x) && mpz_cmp_ui(x, t->mp) >= 0)
            printf("WARNING: node has solution M*p*q for a fixed p and any prime q\n");
        }
      } else {
        int fast = !FACTOR_ONLY && case2_fast(T, t, UM, S2);
        if (fast) T->S.II_fast++; else T->S.II_fact++;
        if (!fast || VERIFY) {
          mset *S3 = T->S3; S3->n = 0;
          if (inrange) case2_factor(T, t, UM, A, B, C, S3);
          if (fast && !mset_eq(S2, S3)) { print_node(t); die("case II mismatch"); }
          if (!fast) for (int i = 0; i < S3->n; i++) mset_add(S2, S3->m[i], S3->sm[i]);
        }
        for (int i = 0; i < S2->n; i++) mset_add(S1, S2->m[i], S2->sm[i]);
      }
    }
  }
  for (int i = 0; i < S1->n; i++) add_sol(T, t, S1->m[i], S1->sm[i]);
}

// ---------------------------------------------------------------- parallel traversal

static void *worker(void *arg) {
  tls_t *T = arg;
  pari_thread_start(&T->pth);
  for (;;) {
    node *t;
    if (T->hi > T->lo) t = T->st[--T->hi];
    else {
      T->lo = T->hi = 0;
      pthread_mutex_lock(&g_mu);
      __atomic_add_fetch(&gidle, 1, __ATOMIC_RELAXED);
      while (gsz == 0 && !gdone) {
        if (__atomic_load_n(&gidle, __ATOMIC_RELAXED) == NTHREADS) { gdone = 1; pthread_cond_broadcast(&g_cv); break; }
        pthread_cond_wait(&g_cv, &g_mu);
      }
      if (gsz == 0) { pthread_mutex_unlock(&g_mu); break; }
      t = gst[--gsz];
      __atomic_sub_fetch(&gidle, 1, __ATOMIC_RELAXED);
      pthread_mutex_unlock(&g_mu);
    }
    T->S.nodes++;
    struct timespec n0, n1; clock_gettime(CLOCK_MONOTONIC, &n0);
    proc(T, t);
    succ(T, t);
    clock_gettime(CLOCK_MONOTONIC, &n1);
    double dn = (n1.tv_sec - n0.tv_sec) + 1e-9 * (n1.tv_nsec - n0.tv_nsec);
    if (dn > T->S.t_node_max) T->S.t_node_max = dn;
    if (dn > 1.0) gmp_fprintf(stderr, "slow node %.2f s: a=%Zd b=%Zd M=%Zd mp=%llu\n", dn, t->a, t->b, t->M, t->mp);
    node_free(T, t);
    if (__atomic_load_n(&gidle, __ATOMIC_RELAXED) > 0 && T->hi - T->lo >= 2) {
      pthread_mutex_lock(&g_mu);
      int give = __atomic_load_n(&gidle, __ATOMIC_RELAXED);
      while (give-- > 0 && T->hi - T->lo >= 2) {
        if (gsz == gcap) { gcap = gcap ? 2 * gcap : 1024; gst = realloc(gst, gcap * sizeof(node *)); }
        gst[gsz++] = T->st[T->lo++];
      }
      pthread_cond_broadcast(&g_cv);
      pthread_mutex_unlock(&g_mu);
    }
  }
  pari_thread_close();
  return NULL;
}

static int cmp_sol(const void *x, const void *y) { return mpz_cmp(((const sol_t *)x)->y, ((const sol_t *)y)->y); }

static void parse_big(mpz_t r, const char *s) {   // decimal, 10^E or 1eE
  if (!strncmp(s, "10^", 3)) { mpz_ui_pow_ui(r, 10, strtoul(s + 3, NULL, 10)); return; }
  if (s[0] == '1' && (s[1] == 'e' || s[1] == 'E')) { mpz_ui_pow_ui(r, 10, strtoul(s + 2, NULL, 10)); return; }
  if (mpz_set_str(r, s, 10)) die("bad number");
}

static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

// One slice: sigma(x) = k*x + c, x = Q*y <= Uin, gcd(y, S) = 1.
static void run_slice(tls_t *TT, long k, const mpz_t c0, const mpz_t Uin, const mpz_t Q, const mpz_t Sin) {
  double t0 = now();
  mpz_t a, b, c, V, S, M0, sQ, x, y;
  mpz_inits(a, b, c, V, S, M0, sQ, x, y, NULL);
  // sigma(Q): Q is S-smooth, so trial division by small primes
  { mpz_set(x, Q); mpz_set_ui(sQ, 1);
    for (u64 p = 2; mpz_cmp_ui(x, 1) > 0; p++) {
      if (p > 1000000) die("Q is not smooth");
      int e = 0; while (mpz_divisible_ui_p(x, p)) { mpz_divexact_ui(x, x, p); e++; }
      if (e) { sigma_pp(y, p, e); mpz_mul(sQ, sQ, y); }
    } }
  mpz_set(c, c0);
  if (mpz_sgn(c) <= 0) die("c must be positive");
  mpz_fdiv_q(V, Uin, Q);
  nsols = 0;
  stats_t tot; memset(&tot, 0, sizeof tot);
  if (mpz_cmp_ui(V, 10000) <= 0) {               // brute force, as slice.sage
    u64 Vv = mpz_get_ui(V);
    for (u64 yv = 1; yv <= Vv; yv++) {
      if (mpz_gcd_ui(NULL, Sin, yv) != 1) continue;
      mpz_mul_ui(x, Q, yv);
      // sigma(Q*y) = sigma(Q)*sigma(y)
      u64 n = yv, sy = 1;
      for (u64 d = 2; d * d <= n; d++) if (n % d == 0) { u64 pe = 1, s = 1; while (n % d == 0) { n /= d; pe *= d; s += pe; } sy *= s; }
      if (n > 1) sy *= n + 1;
      mpz_mul_ui(y, sQ, sy);
      mpz_t kx; mpz_init(kx); mpz_mul_si(kx, x, k); mpz_add(kx, kx, c);
      if (mpz_cmp(y, kx) == 0) {
        if (nsols == capsols) { capsols = capsols ? 2 * capsols : 64; sols = realloc(sols, capsols * sizeof(sol_t)); }
        mpz_init_set_ui(sols[nsols].y, yv); mpz_init_set_ui(sols[nsols].sy, sy); nsols++;
      }
      mpz_clear(kx);
    }
  } else {
    // res_solve_sigma_abc(sigma(Q), k*Q, c, V, coprime_to=S)
    mpz_set(a, sQ); mpz_mul_si(b, Q, k);
    u64 min_prime = 2;
    { // radical of S, then cancel the leading primes 2, 3, 5, ... in favour of min_prime
      mpz_set(x, Sin); mpz_set_ui(S, 1);
      for (u64 p = 2; mpz_cmp_ui(x, 1) > 0; p++) {
        if (p > 1000000) die("S is not smooth");
        if (mpz_divisible_ui_p(x, p)) { mpz_mul_ui(S, S, p); while (mpz_divisible_ui_p(x, p)) mpz_divexact_ui(x, x, p); }
      }
      for (u64 p = 2;; p = nextprime64(p)) {
        if (!mpz_divisible_ui_p(S, p)) break;
        mpz_divexact_ui(S, S, p); min_prime = p + 1;
      }
    }
    mpz_set(COP, S);
    mpz_mul(U, V, S);
    mpz_set(M0, S);
    node *seed = node_new(TT);
    seed->nf = 0;
    aux_t ax0 = {0, 0, 0, 0};
    if (reduce_abc(TT, seed, a, b, c, M0, min_prime, &ax0, 1)) {
      mpz_add(x, seed->b, seed->c);
      if (mpz_cmp(seed->a, x) == 0) { mpz_set_ui(x, 1); mpz_set_ui(y, 1); add_sol(TT, seed, x, y); }
      gsz = 0; gidle = 0; gdone = 0;
      if (gsz == gcap) { gcap = 1024; gst = realloc(gst, gcap * sizeof(node *)); }
      gst[gsz++] = seed;
      tls_t *W = TT;
      pthread_t th[1024];
      for (int i = 0; i < NTHREADS; i++) {
        memset(&W[i].S, 0, sizeof(stats_t)); W[i].lo = W[i].hi = 0;
        pari_thread_alloc(&W[i].pth, 64000000, NULL);
        pthread_create(&th[i], NULL, worker, &W[i]);
      }
      for (int i = 0; i < NTHREADS; i++) { pthread_join(th[i], NULL); pari_thread_free(&W[i].pth); }
      for (int i = 0; i < NTHREADS; i++) {
        tot.nodes += W[i].S.nodes; tot.I_fast += W[i].S.I_fast; tot.I_fact += W[i].S.I_fact;
        tot.II_fast += W[i].S.II_fast; tot.II_fact += W[i].S.II_fact; tot.cand_I += W[i].S.cand_I;
        tot.cand_II += W[i].S.cand_II; tot.tried += W[i].S.tried; tot.odd += W[i].S.odd; tot.sq += W[i].S.sq;
        tot.sq_roots += W[i].S.sq_roots; tot.leg += W[i].S.leg; tot.leg_fact += W[i].S.leg_fact; tot.pari += W[i].S.pari;
        tot.t_pari += W[i].S.t_pari; tot.jumps += W[i].S.jumps; tot.undecided += W[i].S.undecided; tot.forced += W[i].S.forced; if (W[i].S.t_node_max > tot.t_node_max) tot.t_node_max = W[i].S.t_node_max;
      }
    } else node_free(TT, seed);
  }
  // output: x = Q*y with y <= V, gcd(y, S) = 1, x > c; check sigma(x) = k*x + c
  qsort(sols, nsols, sizeof(sol_t), cmp_sol);
  long nout = 0;
  for (long i = 0; i < nsols; i++) {
    if (i > 0 && mpz_cmp(sols[i].y, sols[i - 1].y) == 0) continue;
    if (mpz_cmp(sols[i].y, V) > 0) continue;
    mpz_gcd(x, sols[i].y, Sin);
    if (mpz_cmp_ui(x, 1) != 0) continue;
    mpz_mul(x, Q, sols[i].y);
    if (mpz_cmp(x, c) <= 0) continue;
    mpz_mul(y, sQ, sols[i].sy);                  // sigma(x)
    mpz_t kx; mpz_init(kx); mpz_mul_si(kx, x, k); mpz_add(kx, kx, c);
    if (mpz_cmp(y, kx) != 0) { gmp_printf("BADSOL %ld %Zd\n", k, x); fflush(stdout); die("solution check failed"); }
    mpz_clear(kx);
    gmp_printf("SOL %ld %Zd\n", k, x);
    nout++;
  }
  for (long i = 0; i < nsols; i++) mpz_clears(sols[i].y, sols[i].sy, NULL);
  nsols = 0;
  gmp_printf("JOB %ld %Zd %Zd %Zd %Zd %.1f\n", k, c, Uin, Q, Sin, now() - t0);
  printf("STAT nodes %ld tried %ld I_fast %ld I_fact %ld II_fast %ld II_fact %ld cand_I %ld cand_II %ld sols %ld"
         " odd %ld sq %ld sq_roots %ld leg %ld leg_fact %ld pari %ld t_pari %.1f t_node_max %.2f jumps %ld undecided %ld forced %ld\n",
         tot.nodes, tot.tried, tot.I_fast, tot.I_fact, tot.II_fast, tot.II_fact, tot.cand_I, tot.cand_II, nout,
         tot.odd, tot.sq, tot.sq_roots, tot.leg, tot.leg_fact, tot.pari, tot.t_pari, tot.t_node_max, tot.jumps, tot.undecided,
         tot.forced);
  fflush(stdout);
  mpz_clears(a, b, c, V, S, M0, sQ, x, y, NULL);
}

int main(int argc, char **argv) {
  int opt;
  while ((opt = getopt(argc, argv, "t:T:Q:VFX")) != -1) {
    if (opt == 't') NTHREADS = atoi(optarg);
    else if (opt == 'X') EXACT = 1;
    else if (opt == 'Q') SQ_ENUM = atol(optarg);
    else if (opt == 'T') FAST_T = atol(optarg);
    else if (opt == 'V') VERIFY = 1;
    else if (opt == 'F') FACTOR_ONLY = 1;
    else die("usage: sle [-t threads] [-T fast_limit] [-V] [-F] JOBFILE");
  }
  if (optind != argc - 1 || NTHREADS < 1 || NTHREADS > 1024) die("usage: sle [-t threads] [-T fast_limit] [-V] [-F] JOBFILE");
  FILE *jf = strcmp(argv[optind], "-") ? fopen(argv[optind], "r") : stdin;
  if (!jf) die("cannot open job file");
  sieve_init();
  SMALLP = malloc(7000 * sizeof(u64));
  for (u64 p = 2; p < 65536; p++) if (isprime64(p)) SMALLP[NSMALLP++] = p;
  pari_init(64000000, 0);
  mpz_inits(U, COP, NULL);
  tls_t *TT = calloc(NTHREADS, sizeof(tls_t));
  for (int i = 0; i < NTHREADS; i++) {
    for (int j = 0; j < 40; j++) mpz_init(TT[i].t[j]);
    TT[i].S1 = mset_new(); TT[i].S2 = mset_new(); TT[i].S3 = mset_new();
    for (int j = 0; j < 200; j++) { mpz_init(TT[i].F.p[j]); mpz_init(TT[i].F2.p[j]); mpz_init(TT[i].F3.p[j]);
                                    mpz_init(TT[i].F4.p[j]); mpz_init(TT[i].Fa.p[j]); mpz_init(TT[i].Ft.p[j]); }
  }
  char line[4096];
  mpz_t c, Uin, Q, S;
  mpz_inits(c, Uin, Q, S, NULL);
  while (fgets(line, sizeof line, jf)) {
    char ks[64], cs[1024], us[1024], qs[1024], ss[1024];
    if (line[0] == '#' || sscanf(line, "%63s %1023s %1023s %1023s %1023s", ks, cs, us, qs, ss) != 5) continue;
    parse_big(c, cs); parse_big(Uin, us); parse_big(Q, qs); parse_big(S, ss);
    run_slice(TT, atol(ks), c, Uin, Q, S);
  }
  return 0;
}
