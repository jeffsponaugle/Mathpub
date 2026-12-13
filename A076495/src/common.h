// common.h -- shared helpers for the A076495 search tools.
//
// A076495: a(n) = smallest x with sigma(x) mod x = n (0 if none).
// All tools are plain C11 + pthreads, no external libraries, so they build the
// same way on macOS (clang) and on the DGX Sparks (gcc, aarch64).

#ifndef A076495_COMMON_H
#define A076495_COMMON_H

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <ctype.h>
#include <pthread.h>
#include <stdatomic.h>
#include <unistd.h>

typedef uint64_t u64;
typedef int64_t i64;
typedef uint32_t u32;
typedef unsigned __int128 u128;

#define U64MAX (~(u64)0)

static inline double now_sec(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static void die(const char *msg) {
  fprintf(stderr, "FATAL: %s\n", msg);
  fflush(stderr);
  exit(2);
}

static inline u64 umulh(u64 a, u64 b) { return (u64)(((u128)a * b) >> 64); }

// ---------------------------------------------------------------------------
// Number parsing: "140729946996736", "1e14", "1.41e14", "2^47", "10^20".
// The result must be an exact integer.
static u128 parse_u128(const char *s) {
  while (isspace((unsigned char)*s)) s++;
  const char *caret = strchr(s, '^');
  if (caret) {
    u128 b = 0, e = 0;
    for (const char *t = s; t < caret; t++) {
      if (!isdigit((unsigned char)*t)) die("bad number (base)");
      b = b * 10 + (u128)(*t - '0');
    }
    for (const char *t = caret + 1; *t; t++) {
      if (!isdigit((unsigned char)*t)) die("bad number (exponent)");
      e = e * 10 + (u128)(*t - '0');
    }
    u128 r = 1;
    for (u128 i = 0; i < e; i++) {
      if (r > (~(u128)0) / (b ? b : 1)) die("number too large");
      r *= b;
    }
    return r;
  }
  u128 mant = 0;
  int frac = 0, seen_dot = 0;
  const char *t = s;
  for (; *t && *t != 'e' && *t != 'E'; t++) {
    if (*t == '.') { if (seen_dot) die("bad number"); seen_dot = 1; continue; }
    if (*t == '_' || *t == ',') continue;
    if (!isdigit((unsigned char)*t)) die("bad number");
    mant = mant * 10 + (u128)(*t - '0');
    if (seen_dot) frac++;
  }
  int ex = 0;
  if (*t == 'e' || *t == 'E') ex = atoi(t + 1);
  ex -= frac;
  if (ex < 0) {
    for (int i = 0; i < -ex; i++) {
      if (mant % 10) die("number is not an integer");
      mant /= 10;
    }
  } else {
    for (int i = 0; i < ex; i++) mant *= 10;
  }
  return mant;
}

static u64 parse_u64(const char *s) {
  u128 v = parse_u128(s);
  if (v > (u128)U64MAX) die("number does not fit in 64 bits");
  return (u64)v;
}

static char *u128_str(u128 v, char *buf) {  // buf >= 40 bytes
  char tmp[48];
  int k = 0;
  if (v == 0) tmp[k++] = '0';
  while (v) { tmp[k++] = (char)('0' + (int)(v % 10)); v /= 10; }
  for (int i = 0; i < k; i++) buf[i] = tmp[k - 1 - i];
  buf[k] = 0;
  return buf;
}

// ---------------------------------------------------------------------------
// Integer roots.
static u64 isqrt_u64(u64 n) {
  u64 r = (u64)sqrt((double)n);
  while (r > 0 && (u128)r * r > n) r--;
  while ((u128)(r + 1) * (r + 1) <= n) r++;
  return r;
}

static u128 isqrt_u128(u128 n) {
  if (n == 0) return 0;
  u128 r = (u128)sqrtl((long double)n);
  // Newton polish
  for (int it = 0; it < 4 && r > 0; it++) r = (r + n / r) / 2;
  while (r > 0 && r * r > n) r--;
  while ((r + 1) * (r + 1) <= n) r++;
  return r;
}

// ---------------------------------------------------------------------------
// Primes up to L (inclusive), L < 2^32.  Odd-only byte sieve, done in blocks.
static u32 *sieve_primes(u64 L, size_t *np_out) {
  if (L >= ((u64)1 << 32)) die("sieve_primes: limit too large");
  if (L < 2) { *np_out = 0; return (u32 *)malloc(sizeof(u32)); }
  double est = (double)L / (log((double)L) - 1.1) * 1.05 + 64;
  size_t cap = (size_t)est, n = 0;
  u32 *pr = (u32 *)malloc(cap * sizeof(u32));
  if (!pr) die("out of memory");
  pr[n++] = 2;
  u64 half = (L - 1) / 2;  // odd numbers 3..L  <->  index 1..half  (value 2i+1)
  u64 r = isqrt_u64(L);
  // small primes up to sqrt(L) by plain sieve
  u64 rh = r / 2 + 1;
  unsigned char *small = (unsigned char *)calloc(rh + 1, 1);
  for (u64 i = 1; i <= rh; i++) {
    if (small[i]) continue;
    u64 p = 2 * i + 1;
    for (u64 j = (p * p) / 2; j <= rh; j += p) small[j] = 1;
  }
  const u64 BS = 1 << 20;
  unsigned char *blk = (unsigned char *)malloc(BS);
  for (u64 b0 = 1; b0 <= half; b0 += BS) {
    u64 b1 = b0 + BS;
    if (b1 > half + 1) b1 = half + 1;
    memset(blk, 0, BS);
    for (u64 i = 1; i <= rh; i++) {
      if (small[i]) continue;
      u64 p = 2 * i + 1;
      if (p * p > 2 * (b1 - 1) + 1) break;
      u64 j = (p * p) / 2;
      if (j < b0) {
        u64 k = (b0 - j + p - 1) / p;
        j += k * p;
      }
      for (; j < b1; j += p) blk[j - b0] = 1;
    }
    for (u64 j = b0; j < b1; j++) {
      if (!blk[j - b0]) {
        if (n >= cap) {
          cap = cap * 3 / 2 + 1024;
          pr = (u32 *)realloc(pr, cap * sizeof(u32));
          if (!pr) die("out of memory");
        }
        pr[n++] = (u32)(2 * j + 1);
      }
    }
  }
  free(blk);
  free(small);
  *np_out = n;
  return pr;
}

// ---------------------------------------------------------------------------
// Deterministic Miller-Rabin for 64-bit n, and a slow version for 128-bit n.
static inline u64 mulmod64(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }

static u64 powmod64(u64 b, u64 e, u64 m) {
  u64 r = 1 % m;
  b %= m;
  while (e) {
    if (e & 1) r = mulmod64(r, b, m);
    b = mulmod64(b, b, m);
    e >>= 1;
  }
  return r;
}

static int mr_witness64(u64 n, u64 a, u64 d, int s) {
  a %= n;
  if (a == 0) return 1;  // treat as passing (base divisible by n)
  u64 x = powmod64(a, d, n);
  if (x == 1 || x == n - 1) return 1;
  for (int i = 1; i < s; i++) {
    x = mulmod64(x, x, n);
    if (x == n - 1) return 1;
  }
  return 0;
}

static int is_prime_u64(u64 n) {
  if (n < 2) return 0;
  static const u32 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
  for (int i = 0; i < 12; i++) {
    if (n == sp[i]) return 1;
    if (n % sp[i] == 0) return 0;
  }
  if (n < 1681) return 1;  // 41^2
  u64 d = n - 1;
  int s = 0;
  while (!(d & 1)) { d >>= 1; s++; }
  // Sinclair's 7 bases: deterministic for all n < 2^64.
  static const u64 bases[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
  for (int i = 0; i < 7; i++)
    if (!mr_witness64(n, bases[i], d, s)) return 0;
  return 1;
}

static u128 mulmod128(u128 a, u128 b, u128 m) {  // slow; only for rare 128-bit tests
  a %= m; b %= m;
  u128 r = 0;
  while (b) {
    if (b & 1) { r = (r >= m - a) ? r - (m - a) : r + a; }
    a = (a >= m - a) ? a - (m - a) : a + a;
    b >>= 1;
  }
  return r;
}

static int is_prime_u128(u128 n) {
  if (n <= (u128)U64MAX) return is_prime_u64((u64)n);
  static const u32 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47};
  for (int i = 0; i < 15; i++)
    if (n % sp[i] == 0) return 0;
  u128 d = n - 1;
  int s = 0;
  while (!(d & 1)) { d >>= 1; s++; }
  // 20 fixed bases: a strong probable-prime test (not a proof) for n >= 2^64.
  static const u32 bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71};
  for (int i = 0; i < 20; i++) {
    u128 x = 1, b = bases[i], e = d;
    while (e) {
      if (e & 1) x = mulmod128(x, b, n);
      b = mulmod128(b, b, n);
      e >>= 1;
    }
    if (x == 1 || x == n - 1) continue;
    int ok = 0;
    for (int j = 1; j < s; j++) {
      x = mulmod128(x, x, n);
      if (x == n - 1) { ok = 1; break; }
    }
    if (!ok) return 0;
  }
  return 1;
}

// ---------------------------------------------------------------------------
// sigma(n) by trial division (for self-tests only).
static u128 sigma_trial(u64 n) {
  u128 s = 1;
  for (u64 p = 2; p * p <= n; p += (p == 2 ? 1 : 2)) {
    if (n % p) continue;
    u128 pe = 1, sg = 1;
    while (n % p == 0) { n /= p; pe *= p; sg += pe; }
    s *= sg;
  }
  if (n > 1) s *= (u128)n + 1;
  return s;
}

// Inverse of odd a modulo 2^64.
static inline u64 inv_mod_2_64(u64 a) {
  u64 x = (3 * a) ^ 2;  // correct to 5 bits
  for (int i = 0; i < 4; i++) x *= 2 - a * x;
  return x;
}

// Finalizer of splitmix64; used for order-independent per-n solution hashes.
static inline u64 mix64(u64 z) {
  z += 0x9e3779b97f4a7c15ULL;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static int default_threads(void) {
  long n = sysconf(_SC_NPROCESSORS_ONLN);
  return n > 0 ? (int)n : 1;
}

#endif
