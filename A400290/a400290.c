// Fast search for A400289 / A400290.
//
// A400289: bases b such that rev_b(prime(b*x+y)) = prime(b*y+x) for some 0 < x < y < b,
//          where rev_b reverses the base-b digits.
// A400290: the least such index b*x+y for b = A400289(n).
//
// Method.  Since prime(n) < n(ln n + ln ln n) < b^3 for n < b^2, both primes have 2 or 3
// base-b digits, and a reversal pair has equal length (neither prime is divisible by b).
// Let N = pi(b^2).
//  * 2-digit solutions have b*x+y < b*y+x <= N.  They are found by a direct (cache-tiled)
//    scan over (x,y) using a table of the primes below b^2.
//  * 3-digit solutions have b*x+y > N, so they all come after every 2-digit solution.
//    Write p = prime(b*x+y) = (t2,m,t0)_b and q = prime(b*y+x) = (t0,m,t2)_b, with
//    1 <= t2 < t0 <= T = floor(prime(b^2-2)/b^2) (about 2 ln b) and 0 <= m < b.
//    For each m, read the primality of the T numbers j*b^2+m*b+t (1 <= t <= T) for each
//    block j from a mod-30 wheel bitset.  For each pair with p and q both prime, check
//    pi(p) = b*(pi(q) mod b) + floor(pi(q)/b): first with the bounds on pi(p), pi(q) given by
//    a coarse table of pi (one entry per 4096 bytes of bitset), then exactly with a rank
//    structure on the bitset.
//
// Usage: a400290 [Bmin] Bmax  ->  lines "b index x y digits" for each base with a solution.
// Build: see build.sh (needs primesieve and OpenMP).
#include <math.h>
#include <omp.h>
#include <primesieve.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;

static const uint8_t W[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static uint8_t BIT[30];      // residue mod 30 -> bit index (0xFF if not coprime to 30)
static uint8_t LOWMASK[30];  // bits i with W[i] <= r
static uint32_t DENSE[256];  // byte -> 30-bit mask of its primes by offset within 30

static uint8_t *bs;  // bs[k] bit i <=> 30k+W[i] is prime
static u64 nbytes, nblocks, ncells;
static u64 *cumc;      // cumc[g] = number of set bits in bs[0 .. 4096g)        (4096-byte cells)
static uint16_t *c16;  // c16[j] = number of set bits in bs[4096(j/64) .. 64j)  (64-byte blocks)
static uint32_t *P32;  // low 32 bits of prime(i+1), for the NP primes < Bmax^2
static u64 NP;
static uint8_t HB[4096];  // high 32 bits of prime(i+1) are HB[i>>24] + (i >= HT[i>>24])
static u64 HT[4096];

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

static inline u64 Pat(u64 i) {  // prime(i+1)
  u64 c = i >> 24;
  return P32[i] | (u64)(HB[c] + (i >= HT[c])) << 32;
}

static inline u64 rank_bytes(u64 k) {  // number of set bits in bs[0 .. k)
  u64 blk = k >> 6, c = cumc[blk >> 6] + c16[blk];
  const u64 *w = (const u64 *)(bs + (blk << 6));
  unsigned nb = (unsigned)(k & 63), nw = nb >> 3, rem = nb & 7;
  for (unsigned i = 0; i < nw; i++) c += __builtin_popcountll(w[i]);
  if (rem) c += __builtin_popcountll(w[nw] & ((1ULL << (8 * rem)) - 1));
  return c;
}

static inline u64 pi_(u64 x) {  // number of primes <= x, for x >= 5
  u64 k = x / 30;
  return rank_bytes(k) + __builtin_popcount(bs[k] & LOWMASK[x - 30 * k]) + 3;
}

static u64 nth(u64 n) {  // n-th prime, n >= 4
  u64 target = n - 3, lo = 0, hi = ncells;  // cell lo with cumc[lo] < target <= cumc[lo+1]
  while (hi - lo > 1) {
    u64 mid = (lo + hi) / 2;
    if (cumc[mid] < target) lo = mid; else hi = mid;
  }
  u64 j = 64 * lo;
  while (j + 1 < 64 * lo + 64 && cumc[lo] + c16[j + 1] < target) j++;
  u64 c = cumc[lo] + c16[j];
  for (u64 k = 64 * j;; k++) {
    unsigned v = bs[k];
    if (c + __builtin_popcount(v) >= target)
      for (int i = 0; i < 8; i++)
        if ((v >> i & 1) && ++c == target) return 30 * k + W[i];
    c += __builtin_popcount(v);
  }
}

static void sieve(u64 lim) {  // all primes < 30*nbytes, nbytes >= lim/30
  nbytes = (lim / 30 / 4096 + 2) * 4096;
  nblocks = nbytes / 64, ncells = nbytes / 4096;
  if (posix_memalign((void **)&bs, 4096, nbytes + 4096)) exit(1);
  memset(bs, 0, nbytes + 4096);
  const u64 CS = 1 << 20;  // bytes per chunk (multiple of 4096)
  u64 nch = (nbytes + CS - 1) / CS;
#pragma omp parallel for schedule(dynamic, 1)
  for (u64 c = 0; c < nch; c++) {
    u64 kb = c * CS, ke = kb + CS < nbytes ? kb + CS : nbytes;
    primesieve_iterator it;
    primesieve_init(&it);
    primesieve_jump_to(&it, 30 * kb, 30 * ke);
    for (u64 p; (p = primesieve_next_prime(&it)) < 30 * ke;) {
      if (p < 7) continue;
      u64 k = p / 30;
      bs[k] |= (uint8_t)(1u << BIT[p - 30 * k]);
    }
    primesieve_free_iterator(&it);
  }
  cumc = malloc((ncells + 1) * sizeof *cumc);
  c16 = malloc(nblocks * sizeof *c16);
  cumc[0] = 0;
#pragma omp parallel for schedule(static)
  for (u64 g = 0; g < ncells; g++) {
    u64 s = 0;
    for (u64 j = 64 * g; j < 64 * g + 64; j++) {
      c16[j] = (uint16_t)s;
      const u64 *w = (const u64 *)(bs + 64 * j);
      for (int i = 0; i < 8; i++) s += __builtin_popcountll(w[i]);
    }
    cumc[g + 1] = s;
  }
  for (u64 g = 0; g < ncells; g++) cumc[g + 1] += cumc[g];
}

static void build_table(u64 L) {  // P32/HB/HT for the primes < L
  NP = pi_(L - 1);
  if ((NP >> 24) >= 4095) { fprintf(stderr, "table too large\n"); exit(1); }
  P32 = malloc(NP * sizeof *P32);
  P32[0] = 2, P32[1] = 3, P32[2] = 5;
  u64 kend = (L - 1) / 30 + 1, bend = (kend + 63) / 64;
#pragma omp parallel for schedule(static)
  for (u64 j = 0; j < bend; j++) {
    u64 idx = rank_bytes(64 * j) + 3;
    for (u64 k = 64 * j; k < 64 * j + 64 && k < kend; k++)
      for (int i = 0; i < 8; i++)
        if (bs[k] >> i & 1) {
          u64 v = 30 * k + W[i];
          if (v < L) P32[idx++] = (uint32_t)v;
        }
  }
  // index i holds a prime >= h*2^32 iff i >= pi(h*2^32 - 1); at most one such threshold per 2^24
  for (u64 c = 0; c < 4096; c++) HB[c] = 0, HT[c] = UINT64_MAX;
  for (u64 h = 1; h << 32 < L; h++) {
    u64 t = pi_((h << 32) - 1), c = t >> 24;
    if (t & ((1 << 24) - 1)) HT[c] = t;
    for (u64 d = c + ((t & ((1 << 24) - 1)) != 0); d < 4096; d++) HB[d]++;
  }
}

static u64 gcd(u64 a, u64 b) {
  while (b) { u64 t = a % b; a = b; b = t; }
  return a;
}

// floor(n/b) for n < 2^40, 2 <= b < 2^24, with mg = UINT64_MAX/b + 1:
// n*mg/2^64 = n/b + e with 0 <= e < n/2^64 < 2^-24 < 1/b, and frac(n/b) <= 1 - 1/b.
static inline u64 divb(u64 n, u64 mg) { return (u64)(((unsigned __int128)n * mg) >> 64); }

static inline u64 hi_of(u64 i) { return HB[i >> 24] + (i >= HT[i >> 24]); }

// out[j] = prime(i0+j+1) for j < n; if rev, the base-b reversal of that 2-digit number instead
static inline void fill_row(u64 *out, u64 i0, u64 n, int rev, u64 b, u64 mg) {
  u64 h = hi_of(i0);
  if (h != hi_of(i0 + n - 1)) {  // a 2^32 boundary inside the row (rare)
    for (u64 j = 0; j < n; j++) {
      u64 p = Pat(i0 + j), d = divb(p, mg);
      out[j] = rev ? (p - d * b) * b + d : p;
    }
    return;
  }
  const uint32_t *s = P32 + i0;
  h <<= 32;
  if (rev)
    for (u64 j = 0; j < n; j++) {
      u64 p = s[j] | h, d = divb(p, mg);
      out[j] = (p - d * b) * b + d;
    }
  else
    for (u64 j = 0; j < n; j++) out[j] = s[j] | h;
}

enum { S2 = 128 };  // tile size of the 2-digit scan

static inline void prefetch_run(u64 i0, u64 n) {
  for (u64 j = 0; j < n; j += 32) __builtin_prefetch(P32 + i0 + j);
}

// least index of a 2-digit solution (by+x <= N), or 0.  Tiles of S2 x S2 pairs (x,y):
// R[x][y] = rev(prime(b*x+y)) is filled from rows of the table, Q[x][y] = prime(b*y+x)
// from columns, and then compared.
static u64 search2(u64 b, u64 N) {
  if (N < 2 * b + 1) return 0;
  u64 Y = (N - 1) / b;
  if (Y > b - 1) Y = b - 1;
  const u64 mg = UINT64_MAX / b + 1;
  static _Thread_local u64 *R, *Q, *tmp;
  if (!R) R = malloc(S2 * S2 * sizeof *R), Q = malloc(S2 * S2 * sizeof *Q), tmp = malloc(S2 * sizeof *tmp);
  for (u64 x0 = 1; x0 < Y; x0 += S2) {
    u64 x1 = x0 + S2 < Y ? x0 + S2 : Y, best = 0;  // x in [x0, x1)
    for (u64 y0 = x0 + 1; y0 <= Y; y0 += S2) {
      u64 y1 = y0 + S2 < Y + 1 ? y0 + S2 : Y + 1;  // y in [y0, y1)
      u64 ny = y1 - y0, nx = x1 - x0;
      if (y1 <= Y) {  // prefetch the next tile of this strip
        u64 z1 = y1 + S2 < Y + 1 ? y1 + S2 : Y + 1;
        for (u64 x = x0; x < x1; x++) prefetch_run(b * x + y1 - 1, z1 - y1);
        for (u64 y = y1; y < z1; y++)
          if (b * y + x0 <= N) prefetch_run(b * y + x0 - 1, nx);
      }
      for (u64 x = x0; x < x1; x++) fill_row(R + (x - x0) * S2, b * x + y0 - 1, ny, 1, b, mg);
      for (u64 y = y0; y < y1; y++) {
        if (b * y + x0 > N) break;
        u64 xe = N - b * y + 1 < x1 ? N - b * y + 1 : x1;  // b*y + x <= N
        fill_row(tmp, b * y + x0 - 1, xe - x0, 0, b, mg);
        for (u64 x = x0; x < xe; x++) Q[(x - x0) * S2 + (y - y0)] = tmp[x - x0];
      }
      for (u64 x = x0; x < x1; x++) {
        u64 ys = y0 > x + 1 ? y0 : x + 1, ye = (N - x) / b + 1;  // need b*y + x <= N
        if (ye > y1) ye = y1;
        const u64 *r = R + (x - x0) * S2, *q = Q + (x - x0) * S2;
        int hit = 0;
        for (u64 y = ys; y < ye; y++) hit |= r[y - y0] == q[y - y0];
        if (hit)
          for (u64 y = ys; y < ye; y++)
            if (r[y - y0] == q[y - y0] && (!best || b * x + y < best)) best = b * x + y;
      }
    }
    if (best) return best;
  }
  return 0;
}

// is there n in [lo, hi] with (n mod b) in [rlo, rhi]?
static inline int has_res(u64 lo, u64 hi, u64 rlo, u64 rhi, u64 b, u64 mg) {
  if (rlo > rhi) return 0;
  if (hi - lo + 1 >= b) return 1;
  u64 a = lo - divb(lo, mg) * b, c = hi - divb(hi, mg) * b;
  if (a <= c) return rlo <= c && rhi >= a;
  return rhi >= a || rlo <= c;
}

// least index of a 3-digit solution, or 0
static u64 search3(u64 b, u64 *npairs, u64 *nexact) {
  u64 b2 = b * b, T = nth(b2 - 2) / b2;
  if (T > 30 || (T + 1) * b2 + 64 > 30 * nbytes) { fprintf(stderr, "T out of range\n"); exit(1); }
  uint32_t allowed = 0;
  int J[32], nJ = 0;
  for (u64 t = 1; t <= T; t++)
    if (gcd(t, b) == 1) allowed |= 1u << (t - 1), J[nJ++] = (int)t;
  u64 M[32] = {0}, best = 0, cnt = 0, nex = 0, mg = UINT64_MAX / b + 1;
  for (u64 m = 0; m < b; m++) {
    for (int i = 0; i < nJ; i++) {
      u64 s = (u64)J[i] * b2 + m * b + 1, k = s / 30, o = s - 30 * k;
      u64 d = DENSE[bs[k]] | (u64)DENSE[bs[k + 1]] << 30;
      M[J[i]] = (d >> o) & allowed;  // bit t-1 <=> J[i]*b^2 + m*b + t is prime
    }
    for (int i = 0; i < nJ; i++) {
      u64 t2 = (u64)J[i];
      for (u64 c = M[t2] >> t2; c; c &= c - 1) {
        u64 t0 = t2 + 1 + (u64)__builtin_ctzll(c);
        if (!(M[t0] >> (t2 - 1) & 1)) continue;
        cnt++;
        u64 p = t2 * b2 + m * b + t0, q = t0 * b2 + m * b + t2;
        u64 gp = (p / 30) >> 12, gq = (q / 30) >> 12;
        u64 Alo = cumc[gp] + 3, Ahi = cumc[gp + 1] + 3, Blo = cumc[gq] + 3, Bhi = cumc[gq + 1] + 3;
        u64 yhi = divb(Bhi, mg) < b - 1 ? divb(Bhi, mg) : b - 1;
        if (!has_res(Alo, Ahi, divb(Blo, mg), yhi, b, mg) || !has_res(Blo, Bhi, divb(Alo, mg), divb(Ahi, mg), b, mg))
          continue;
        nex++;
        u64 Bq = pi_(q), y = divb(Bq, mg), x = Bq - y * b;
        if (y >= b || x == 0 || x >= y) continue;
        u64 A = b * x + y;
        if (A >= Alo && A <= Ahi && pi_(p) == A && (!best || A < best)) best = A;
      }
    }
  }
  *npairs += cnt, *nexact += nex;
  return best;
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s [Bmin] Bmax\n", argv[0]); return 1; }
  u64 Bmin = argc > 2 ? strtoull(argv[1], 0, 10) : 3, Bmax = strtoull(argv[argc > 2 ? 2 : 1], 0, 10);
  if (Bmin < 3) Bmin = 3;
  for (int r = 0; r < 30; r++) BIT[r] = 0xFF;
  for (int i = 0; i < 8; i++) BIT[W[i]] = (uint8_t)i;
  for (int r = 0; r < 30; r++)
    for (int i = 0; i < 8; i++)
      if (W[i] <= r) LOWMASK[r] |= (uint8_t)(1u << i);
  for (int v = 0; v < 256; v++)
    for (int i = 0; i < 8; i++)
      if (v >> i & 1) DENSE[v] |= 1u << W[i];

  double t0 = now();
  u64 n = Bmax * Bmax;
  if (n < 39017) n = 39017;
  double ln = log((double)n);
  // T(b) = floor(prime(b^2-2)/b^2) <= floor(ln n + ln ln n - 0.9484) for n = Bmax^2 >= 39017
  // (Dusart 1999); the bitset must cover (T+1)*Bmax^2.
  u64 Tb = (u64)(ln + log(ln) - 0.9484);
  sieve((Tb + 1) * n + 4096);
  fprintf(stderr, "sieved to %.4g (%.2f GB bitset) in %.1fs\n", 30.0 * nbytes, nbytes / 1e9, now() - t0);
  build_table(Bmax * Bmax);
  fprintf(stderr, "table of %llu primes < %llu built, %.1fs\n", (unsigned long long)NP,
          (unsigned long long)(Bmax * Bmax), now() - t0);

  u64 *res = calloc(Bmax + 1, sizeof *res);
  uint8_t *dig = calloc(Bmax + 1, 1);
  u64 npairs = 0, nexact = 0, done = 0, total = Bmax - Bmin + 1;
  double t2s = 0, t3s = 0;
#pragma omp parallel for schedule(monotonic : dynamic, 1) reduction(+ : npairs, nexact, t2s, t3s)
  for (u64 b = Bmax; b >= Bmin; b--) {
    double a = now();
    u64 r = search2(b, pi_(b * b));
    double c = now();
    t2s += c - a;
    if (r) dig[b] = 2;
    else {
      if ((r = search3(b, &npairs, &nexact))) dig[b] = 3;
      t3s += now() - c;
    }
    res[b] = r;
    u64 d;
#pragma omp atomic capture
    d = ++done;
    if (d % 5000 == 0 || d == total) fprintf(stderr, "  %llu/%llu bases done (b >= %llu), %.1fs\n", (unsigned long long)d,
                                             (unsigned long long)total, (unsigned long long)b, now() - t0);
  }
  u64 found = 0;
  for (u64 b = Bmin; b <= Bmax; b++)
    if (res[b]) {
      found++;
      printf("%llu %llu %llu %llu %d\n", (unsigned long long)b, (unsigned long long)res[b],
             (unsigned long long)(res[b] / b), (unsigned long long)(res[b] % b), dig[b]);
    }
  fprintf(stderr, "%llu bases with a solution in [%llu, %llu]; 3-digit: %llu both-prime pairs, %llu exact checks\n",
          (unsigned long long)found, (unsigned long long)Bmin, (unsigned long long)Bmax, (unsigned long long)npairs,
          (unsigned long long)nexact);
  fprintf(stderr, "thread time: 2-digit %.0fs, 3-digit %.0fs; wall %.1fs\n", t2s, t3s, now() - t0);
  return 0;
}
