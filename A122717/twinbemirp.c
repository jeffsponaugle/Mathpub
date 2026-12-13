// Search for a(n) of OEIS A122717: least n-digit bemirp P such that all four
// members of its bemirp group (P, 6<->9 swap, reversal, upside-down) are the
// lesser of twin primes. Digits must be in {0,1,6,8,9}; first and last digit 1.
// Candidates are enumerated in increasing numeric order (base-5 index), split
// into blocks processed in parallel; the least hit in the earliest block wins.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
#include <stdatomic.h>
#include <gmp.h>

typedef unsigned __int128 u128;
static const int DIG[5] = {0, 1, 6, 8, 9};
static const int SWP[5] = {0, 1, 9, 8, 6};
#define NP 24
static const int PR[NP] = {3,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101};
#define L 6
#define NLOW 15625 /* 5^L */

static int n, H;
static uint64_t nblocks;
static u128 pw10[40];
static int pmod10[NP][40];
static uint8_t bad[NP][256];
// low combos bucketed by digit sum mod 3, kept in increasing order
static int nb[3];
static int bidx[3][NLOW];
static uint8_t lowres[NLOW][4][NP];
static u128 lowval[NLOW][4];

static _Atomic uint64_t nextblock = 0;
static _Atomic uint64_t bestblock = UINT64_MAX;
static u128 besthit = 0;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static _Atomic uint64_t survivors = 0;

static void tostr(u128 v, char *buf) {
  char t[64]; int k = 0;
  if (v == 0) t[k++] = '0';
  while (v) { t[k++] = '0' + (int)(v % 10); v /= 10; }
  for (int i = 0; i < k; i++) buf[i] = t[k - 1 - i];
  buf[k] = 0;
}

static int isprime128(u128 v, mpz_t z) {
  uint64_t hi = (uint64_t)(v >> 64), lo = (uint64_t)v;
  mpz_set_ui(z, hi); mpz_mul_2exp(z, z, 64); mpz_add_ui(z, z, lo);
  return mpz_probab_prime_p(z, 30) > 0;
}

// add contribution of digit index di at position pos into res/val
static void contrib(int di, int pos, int res[4][NP], u128 val[4]) {
  int d = DIG[di], s = SWP[di], rp = n - 1 - pos;
  val[0] += (u128)d * pw10[pos];
  val[1] += (u128)s * pw10[pos];
  val[2] += (u128)d * pw10[rp];
  val[3] += (u128)s * pw10[rp];
  for (int j = 0; j < NP; j++) {
    int p = PR[j];
    res[0][j] = (res[0][j] + d * pmod10[j][pos]) % p;
    res[1][j] = (res[1][j] + s * pmod10[j][pos]) % p;
    res[2][j] = (res[2][j] + d * pmod10[j][rp]) % p;
    res[3][j] = (res[3][j] + s * pmod10[j][rp]) % p;
  }
}

static void *worker(void *arg) {
  (void)arg;
  mpz_t z; mpz_init(z);
  for (;;) {
    uint64_t b = atomic_fetch_add(&nextblock, 1);
    if (b >= nblocks || b > atomic_load(&bestblock)) break;
    int hr[4][NP]; u128 hv[4] = {0, 0, 0, 0};
    memset(hr, 0, sizeof hr);
    // fixed digit 1 at positions 0 and n-1 (digit index 1)
    contrib(1, 0, hr, hv);
    contrib(1, n - 1, hr, hv);
    int dsum = 2;
    uint64_t t = b;
    for (int k = 0; k < H; k++) { // position L+1+k gets base-5 digit k of b
      int di = (int)(t % 5); t /= 5;
      contrib(di, L + 1 + k, hr, hv);
      dsum += DIG[di];
    }
    // need total digit sum = 2 mod 3 (so P = 2 mod 3, P+2 = 1 mod 3)
    int need = ((2 - dsum) % 3 + 3) % 3;
    uint8_t h8[4][NP];
    for (int k = 0; k < 4; k++) for (int j = 0; j < NP; j++) h8[k][j] = (uint8_t)hr[k][j];
    int cnt = nb[need];
    for (int ci = 0; ci < cnt; ci++) {
      int c = bidx[need][ci];
      int ok = 1;
      for (int j = 1; j < NP && ok; j++)
        for (int k = 0; k < 4; k++)
          if (bad[j][h8[k][j] + lowres[c][k][j]]) { ok = 0; break; }
      if (!ok) continue;
      atomic_fetch_add_explicit(&survivors, 1, memory_order_relaxed);
      u128 v[4];
      for (int k = 0; k < 4; k++) v[k] = hv[k] + lowval[c][k];
      if (v[0] == v[1] || v[0] == v[2] || v[0] == v[3] || v[1] == v[2] || v[1] == v[3] || v[2] == v[3]) continue;
      int good = 1;
      for (int k = 0; k < 4 && good; k++)
        if (!isprime128(v[k], z) || !isprime128(v[k] + 2, z)) good = 0;
      if (!good) continue;
      pthread_mutex_lock(&mtx);
      if (b < atomic_load(&bestblock) || (b == atomic_load(&bestblock) && v[0] < besthit)) {
        atomic_store(&bestblock, b); besthit = v[0];
      }
      pthread_mutex_unlock(&mtx);
      break; // least in this block
    }
  }
  mpz_clear(z);
  return NULL;
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s n [threads]\n", argv[0]); return 1; }
  n = atoi(argv[1]);
  int nth = argc > 2 ? atoi(argv[2]) : 14;
  if (n < L + 3 || n > 38) { fprintf(stderr, "n out of range\n"); return 1; }
  H = n - 2 - L;
  nblocks = 1; for (int i = 0; i < H; i++) nblocks *= 5;
  pw10[0] = 1; for (int i = 1; i < 40; i++) pw10[i] = pw10[i - 1] * 10;
  for (int j = 0; j < NP; j++) {
    int p = PR[j], r = 1;
    for (int i = 0; i < 40; i++) { pmod10[j][i] = r; r = r * 10 % p; }
    for (int r2 = 0; r2 < 2 * p; r2++) { int m = r2 % p; bad[j][r2] = (m == 0 || m == p - 2); }
  }
  for (int c = 0; c < NLOW; c++) {
    int res[4][NP]; u128 val[4] = {0, 0, 0, 0};
    memset(res, 0, sizeof res);
    int t = c, ds = 0;
    for (int k = 0; k < L; k++) { int di = t % 5; t /= 5; contrib(di, 1 + k, res, val); ds += DIG[di]; }
    for (int k = 0; k < 4; k++) { lowval[c][k] = val[k]; for (int j = 0; j < NP; j++) lowres[c][k][j] = (uint8_t)res[k][j]; }
    int m = ds % 3; bidx[m][nb[m]++] = c;
  }
  pthread_t th[64];
  for (int i = 0; i < nth; i++) pthread_create(&th[i], NULL, worker, NULL);
  for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
  char buf[64];
  if (atomic_load(&bestblock) == UINT64_MAX) printf("a(%d) = 0  (exhaustive, survivors %llu)\n", n, (unsigned long long)survivors);
  else { tostr(besthit, buf); printf("a(%d) = %s  (block %llu of %llu)\n", n, buf, (unsigned long long)bestblock, (unsigned long long)nblocks); }
  return 0;
}
