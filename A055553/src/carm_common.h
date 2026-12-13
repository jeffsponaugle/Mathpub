// carm_common.h -- shared types and arithmetic for the Carmichael tabulation engine.
#ifndef CARM_COMMON_H
#define CARM_COMMON_H
#include <stdint.h>
#include <stddef.h>

typedef unsigned __int128 u128;
typedef __int128 i128;
typedef uint64_t u64;
typedef int64_t i64;
typedef uint32_t u32;
typedef uint8_t u8;

// A search node: P = product of the k smallest primes of n ("preproduct").
// Every Carmichael n = P*R below the bound has R == rs (mod L), R <= A.
typedef struct {
    u128 P;     // preproduct
    u128 A;     // floor(BMAX / P): the largest allowed R
    u64 L;      // lambda(P); if bigL is set, lambda(P) >= 2^64 and rs is the only candidate
    u64 rs;     // smallest R >= 1 with P*R == 1 (mod lambda(P))
    u32 p;      // largest prime of P
    u32 pidx;   // index of p in the prime table
    u8 k;       // number of primes in P
    u8 bigL;
    u32 pr[15]; // the primes of P (kept only while P < 2^64)
    float w;    // statistical weight (sampling mode only; 1 otherwise)
    u8 mode;    // 0 normal; 1 tiny node: own completions only; 2 tiny node: children with prime index in [ua, ub)
    u32 ua, ub;
} node_t;

// A q-loop job: for every prime q = primes[i], i0 <= i < i1, decide whether some
// R' <= A/q satisfies  q*R' == rs (mod L)  and  P*R' == 1 (mod q-1).
// A hit reports the smallest such R' (it is the child's rs).
typedef struct {
    u64 Plo, Phi; // P
    u64 A;        // requires A < 2^64
    u64 L, rs;
    u32 i0, i1;
} qjob_t;

#include "kernels.h"

// ---------- small arithmetic helpers ----------
static inline u64 inv64(u64 n) { // n^-1 mod 2^64, n odd
    u64 x = (3 * n) ^ 2;
    x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x;
    return x;
}
// Montgomery product a*b*2^-64 mod n (n odd, a,b < n); ni = n^-1 mod 2^64
static inline u64 mont_mul(u64 a, u64 b, u64 n, u64 ni) {
    u128 t = (u128)a * b;
    u64 m = (u64)t * ni;
    u64 mh = (u64)(((u128)m * n) >> 64);
    u64 th = (u64)(t >> 64);
    return th >= mh ? th - mh : th - mh + n;
}
static inline u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

// inverse of a mod m (0 < a < m), 0 if gcd != 1.
static inline u64 invmod64(u64 a, u64 m) {
    u64 r0 = m, r1 = a; i128 t0 = 0, t1 = 1;
    while (r1) { u64 q = r0 / r1; u64 r2 = r0 - q * r1; i128 t2 = t0 - (i128)q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    if (r0 != 1) return 0;
    if (t0 < 0) t0 += (i128)m;
    return (u64)t0;
}
// 2^E mod R == 1 ?   (R odd, R > 1)
static inline int fermat2(u64 R, u128 E) {
    u64 ni = inv64(R);
    u64 one = (0 - R) % R; // 2^64 mod R
    u64 x = one + one; if (x < one || x >= R) x -= R;
    int top = 127;
    while (top > 0 && !((E >> top) & 1)) top--;
    for (int i = top - 1; i >= 0; i--) {
        x = mont_mul(x, x, R, ni);
        if ((E >> i) & 1) { u64 y = x + x; if (y < x || y >= R) y -= R; x = y; }
    }
    return x == one;
}
#endif
