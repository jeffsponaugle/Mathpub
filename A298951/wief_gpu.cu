/*
 * wief_gpu.cu -- GPU (CUDA) worker for the Wieferich search of wief.c (DGX Spark / GB10).
 *
 * Same problem, units, queue protocol, log lines and checksums as wief.c (see its
 * header): for every prime p, q_p(l) = (l^(p-1) - 1)/p mod p for the 9 prime bases
 * l <= 23, the Fermat quotients of the 18 OEIS bases as sums of those, H lines for
 * Wieferich primes, N lines for |A| <= NEAR, and per unit
 *     U k lo hi nprimes psum chk secs
 * with chk = sum over p > 23 of qhash(p, q) mod 2^64, the same function as wief.c, so a
 * unit computed here and by wief.c must give an identical U line (apart from secs).
 *
 * Arithmetic (kernel 1, the default): one GPU thread per prime.  A residue mod p^2 is
 * two base-p digits x = x0 + x1 p, 0 <= x0, x1 < p, each two 32-bit limbs, and
 *     x^2 = x0^2 + 2 x0 x1 p:   x0^2 = c1 p + c0,   x0' = c0,   x1' = (2 x0 x1 + c1) mod p.
 * Each squaring is 7 + 8 wide (32x32->64) products: x0^2 (3) and x0 x1 (4), and two
 * divisions by p (divp: 3 for a Barrett quotient that is low by at most 2, 1 for q*p mod
 * 2^64, then <= 2 corrections).  On the GB10 wide products run at half the IMAD rate
 * and dominate; the old kernel 0 (2-limb Montgomery mod p^2, R = 2^128, residues below
 * 46N) needs 36 per step.  Exponent (p-1)/2 in 2-bit windows: two squarings, then a
 * multiplication by l^d < 2^14 whose quotients by p come from an FP32 estimate
 * (provably low by at most 1, then one correction).  At the end x0 must be 1 or p-1
 * (Euler), l^((p-1)/2) = eps + t p with t = x1 + [x0 = p-1], and q = 2 eps t mod p.
 * Both kernels are valid for 2^40 <= p < 2^56.  Bounds: see divp() and dcmul().
 *
 * Host: G generator threads each take a unit, sieve its primes (primesieve) into
 * pinned batches, and run them on their own CUDA stream.  Every SAMPLEth prime's 9
 * quotients come back and are recomputed on the CPU (fq_mont); any mismatch, or any
 * failed eps check on the GPU, stops the run.  Primes below 2^40 are done on the CPU.
 *
 * Usage: wief_gpu [-g gens] [-u unit] [-n near] [-c sample] [-b batch] -q QUEUE -o LOG
 *        wief_gpu [options] LO HI          wief_gpu -T (self-test)    wief_gpu -B [p]
 * Build: nvcc -O3 -std=c++17 -arch=sm_121 -o wief_gpu wief_gpu.cu -lprimesieve
 */
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdarg>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <mutex>
#include <string>
#include <thread>
#include <vector>
#include <unistd.h>
#include <cuda_runtime.h>
#include <primesieve.h>

typedef uint64_t u64;
typedef int64_t i64;
typedef uint32_t u32;
typedef unsigned __int128 u128;

#define NB 9
#define NT 18
#define GPU_MINP (1ULL << 40)
#define INT_MAXP (1ULL << 56)
#define NEAR_MINP (1ULL << 32)
#define MAXEV 4096

static const int BASES_H[NB] = {2, 3, 5, 7, 11, 13, 17, 19, 23};
__constant__ u32 BASES_D[NB] = {2, 3, 5, 7, 11, 13, 17, 19, 23};
/* OEIS targets: b, parent target (-1: none), index j of the prime base added */
static const int TB[NT] = {2, 3, 5, 6, 7, 10, 12, 13, 14, 15, 17, 18, 19, 20, 22, 23, 26, 30};
static const int TPAR_H[NT] = {-1, -1, -1, 0, -1, 0, 3, -1, 0, 1, -1, 3, -1, 5, 0, -1, 0, 9};
static const int TJ_H[NT] = {0, 1, 2, 1, 3, 2, 0, 5, 3, 2, 6, 1, 7, 0, 4, 8, 5, 0};
__constant__ int TB_D[NT], TPAR_D[NT], TJ_D[NT];
static const u64 QW[NB] = {0xd6e8feb86659fd93ULL, 0xa0761d6478bd642fULL, 0xe7037ed1a0b428dbULL,
                           0x8ebc6af09c88c6e3ULL, 0x589965cc75374cc3ULL, 0x1d8e4e27c47d124fULL,
                           0xb10ba3a3f7c8a6b5ULL, 0xc6a4a7935bd1e995ULL, 0x9fb21c651e98df25ULL};
__constant__ u64 QW_D[NB];

#define CUDA(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(3); } } while (0)

__host__ __device__ static inline u64 mix64(u64 z) {
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* ---------------------------------------------------------------------------
 * device arithmetic (identical to wief.c's msqr)
 * ------------------------------------------------------------------------- */
__device__ __forceinline__ void msqr(u64 &x0, u64 &x1, u64 n0, u64 n1, u64 ninv) {
    u128 a00 = (u128)x0 * x0, a01 = (u128)x0 * x1, a11 = (u128)x1 * x1;
    u64 t0 = (u64)a00;
    u128 mid = (a00 >> 64) + (a01 << 1);
    u64 t1 = (u64)mid;
    u128 hi = (mid >> 64) + a11;
    u64 m = t0 * ninv;
    u128 A = (((u128)m * n0 + t0) >> 64) + t1 + (u128)m * n1;
    u64 a0 = (u64)A;
    u128 B = (A >> 64) + hi;
    u64 m2 = a0 * ninv;
    u128 R = (((u128)m2 * n0 + a0) >> 64) + B + (u128)m2 * n1;
    x0 = (u64)R;
    x1 = (u64)(R >> 64);
}

#ifdef __CUDA_ARCH__
#define CLZ64(x) __clzll((long long)(x))
#define FSR(lo, hi, s) __funnelshift_r((lo), (hi), (s))
#else
#define CLZ64(x) __builtin_clzll(x)
#define FSR(lo, hi, s) ((u32)(((((u64)(hi)) << 32) | (lo)) >> (s)))
#endif
#define HD __host__ __device__ __forceinline__

/* ---------------------------------------------------------------------------
 * kernel 1 arithmetic: lazy base-p digits (host and device; the self-test runs both)
 *
 * x = x0 + x1 p with 0 <= x0, x1 < 3p (not reduced further: every quotient below is
 * an underestimate by at most 2, and the exact identities do not care).  p < 2^56, so
 * digits are < 2^58 and the 32x32->64 multiply-adds below never overflow 64 bits;
 * no carry is ever tested.
 * ------------------------------------------------------------------------- */
struct PC {
    u64 p;
    u32 p0, p1;                       /* limbs of p, p1 < 2^24 */
    u32 m0, m1;                       /* mu = floor(2^(b+63) / p) in (2^63, 2^64), b = bitlen(p) */
    u32 s;                            /* b - 34 in [7, 22]: V = (U >> 32) >> s = U >> (b-2) */
    u32 sw;                           /* b - 21: x >> sw < 3 2^21 for x < 3p */
    float pf;                         /* 2^(b-21) / p */
};
HD void pc_init(PC &c, u64 p) {
    int b = 64 - CLZ64(p);
    u64 mu = (u64)(((u128)1 << (b + 63)) / p);
    c.p = p;
    c.p0 = (u32)p;
    c.p1 = (u32)(p >> 32);
    c.m0 = (u32)mu;
    c.m1 = (u32)(mu >> 32);
    c.s = b - 34;
    c.sw = b - 21;
    c.pf = (float)(ldexp(1.0, b - 21) / (double)p);
}
HD float u23f(u32 w) {                /* exact float of w < 2^23, no I2F */
    union { u32 i; float f; } u;
    u.i = 0x4B000000u | w;
    return u.f - 8388608.0f;
}
HD int roundf_i(float z) {            /* nearest integer of |z| < 2^22, no F2I */
    union { float f; u32 i; } u;
    u.f = z + 12582912.0f;
    return (int)(u.i - 0x4B400000u);
}
/* U = uh 2^64 + u1 2^32 + u0 < 18.1 p^2 < 2^(2b+5).  Returns r = U - qq p in [0, 3p)
 * with floor(U/p) - 2 <= qq <= floor(U/p).  V = floor(U / 2^(b-2)) < 2^(b+7) (v1 < 2^31);
 * P' = V mu less the v0 m0 product and less the carry out of the low halves of v0 m1 and
 * v1 m0, so V mu - 2^65 < P' <= V mu; qq = floor(P'/2^65).  The truncations of U, mu,
 * P' and the floor cost at most 1/2, 18.1 2^(b-63) <= 0.15, 1 and 1: qq > U/p - 2.65. */
HD u64 divp(u64 uh, u32 u1, u32 u0, const PC &c, u64 *q) {
    u32 v0 = FSR(u1, (u32)uh, c.s), v1 = FSR((u32)uh, (u32)(uh >> 32), c.s);
#ifdef __CUDA_ARCH__
    u32 h0 = __umulhi(v0, c.m1), h1 = __umulhi(v1, c.m0);
#else
    u32 h0 = (u32)(((u64)v0 * c.m1) >> 32), h1 = (u32)(((u64)v1 * c.m0) >> 32);
#endif
    u64 H = (u64)v1 * c.m1 + ((u64)h0 + h1);                /* floor(P'/2^64), or one less */
    u64 qq = H >> 1;
    u32 q0 = (u32)qq, q1 = (u32)(qq >> 32);
    u32 cross = q0 * c.p1 + q1 * c.p0;
    u64 qp = (u64)q0 * c.p0 + ((u64)cross << 32);          /* qq p mod 2^64 */
    *q = qq;
    return (((u64)u1 << 32) | u0) - qp;                     /* exact: the true value is < 3p */
}
/* (x0, x1) <- x^2 mod p^2:  x0^2 = c1 p + c0,  x0' = c0,  x1' = (2 x0 x1 + c1) mod p (lazily) */
HD void dsqr(u64 &x0, u64 &x1, const PC &c) {
    u32 a0 = (u32)x0, a1 = (u32)(x0 >> 32);                 /* a1 < 2^26 */
    u64 L = (u64)a0 * a0;
    u64 W = (u64)a0 * (a1 << 1) + (L >> 32);                /* < 2^59 + 2^32 */
    u64 Th = (u64)a1 * a1 + (W >> 32);                      /* x0^2 = Th:W_lo:L_lo */
    u64 c1;
    u64 c0 = divp(Th, (u32)W, (u32)L, c, &c1);
    u64 B = x1 << 1;                                        /* 2 x1 < 6p < 2^59 */
    u32 b0 = (u32)B, b1 = (u32)(B >> 32);
    u64 X = (u64)a0 * b0 + (u32)c1;                         /* < 2^64 */
    u64 Y = (u64)a0 * b1 + ((X >> 32) + (c1 >> 32));        /* < 2^59 + 2^33 */
    Y = (u64)a1 * b0 + Y;                                   /* < 2^61 */
    u64 Z = (u64)a1 * b1 + (Y >> 32);                       /* 2 x0 x1 + c1 = Z:Y_lo:X_lo */
    u64 dummy;
    x1 = divp(Z, (u32)Y, (u32)X, c, &dummy);
    x0 = c0;
}
/* (x0, x1) <- x cc for cc < 2^14 (cf = cc as float); digits < 3p in, < 2p out.
 * t = (x >> (b-21)) cc pf is within 0.025 below and 0.009 above x cc / p (truncation
 * < 2^-6, three float roundings on a value < 3 2^14), so k = round(t - 0.5 - 2^-5),
 * clamped at 0, is floor(x cc / p) or one less, and x cc - k p is in [0, 2p).  The k0
 * carried into the high digit moves its quotient by < 2^-24.  Only y mod 2^64 is formed. */
HD void dcmul(u64 &x0, u64 &x1, u32 cc, float cf, const PC &c) {
    const float bias = 0.5f + 0.03125f;
    float cfp = cf * c.pf;
    int k0 = roundf_i(u23f((u32)(x0 >> c.sw)) * cfp - bias);
    int k1 = roundf_i(u23f((u32)(x1 >> c.sw)) * cfp - bias);
    u32 K0 = k0 < 0 ? 0 : k0, K1 = k1 < 0 ? 0 : k1;
    u32 a0 = (u32)x0, a1 = (u32)(x0 >> 32), b0 = (u32)x1, b1 = (u32)(x1 >> 32);
    x0 = (u64)a0 * cc - (u64)K0 * c.p0 + ((u64)(a1 * cc - K0 * c.p1) << 32);
    x1 = (u64)b0 * cc + K0 - (u64)K1 * c.p0 + ((u64)(b1 * cc - K1 * c.p1) << 32);
}
/* q[0..G-1] for the bases l[0..G-1]; returns the number of low digits that are not +-1 */
template <int G> HD u32 fq_digit(u64 p, const PC &c, const u32 *l, u64 *q) {
    u32 l2[G], l3[G];
    float f1[G], f2[G], f3[G];
    u64 x0[G], x1[G];
    u64 e = (p - 1) >> 1;
    int W = (64 - CLZ64(e) + 1) >> 1;                       /* 2-bit windows */
    u32 d = (u32)(e >> (2 * (W - 1))) & 3;
#pragma unroll
    for (int g = 0; g < G; g++) {
        l2[g] = l[g] * l[g];
        l3[g] = l2[g] * l[g];
        f1[g] = (float)l[g];
        f2[g] = (float)l2[g];
        f3[g] = (float)l3[g];
        x0[g] = d == 1 ? l[g] : d == 2 ? l2[g] : l3[g];
        x1[g] = 0;
    }
    for (int w = W - 2; w >= 0; w--) {
        d = (u32)(e >> (2 * w)) & 3;
#pragma unroll
        for (int g = 0; g < G; g++) dsqr(x0[g], x1[g], c);
#pragma unroll
        for (int g = 0; g < G; g++) dsqr(x0[g], x1[g], c);
#pragma unroll
        for (int g = 0; g < G; g++) {
            u32 cA = (d & 1) ? l[g] : 1u, cB = (d & 1) ? l3[g] : l2[g];      /* l^d, no branches */
            float fA = (d & 1) ? f1[g] : 1.0f, fB = (d & 1) ? f3[g] : f2[g];
            u32 cc = (d & 2) ? cB : cA;
            float cf = (d & 2) ? fB : fA;
            dcmul(x0[g], x1[g], cc, cf, c);
        }
    }
    u32 bad = 0;
#pragma unroll
    for (int g = 0; g < G; g++) {
        u64 a = x0[g], t = x1[g];
        if (a >= p) a -= p, t++;                            /* canonical low digit */
        if (a >= p) a -= p, t++;
        u32 neg = a == p - 1;                               /* l^e = -1 + (t + 1) p */
        bad += !neg && a != 1;
        t += neg;
        while (t >= p) t -= p;
        u64 qq = t >= p - t ? 2 * t - p : 2 * t;
        q[g] = neg && qq ? p - qq : qq;
    }
    return bad;
}

/* ---------------------------------------------------------------------------
 * kernel 0: 2-limb Montgomery mod p^2 (the first version; kept for cross-checks)
 * ------------------------------------------------------------------------- */
__device__ __forceinline__ u32 fq_mont_dev(u64 p, u64 q[NB]) {
    u128 N = (u128)p * p;
    u64 n0 = (u64)N, n1 = (u64)(N >> 64);
    u64 inv = n0;
    for (int k = 0; k < 6; k++) inv *= 2 - n0 * inv;
    u64 ninv = 0 - inv;
    /* R mod N = 2^128 - qe N with qe = floor(2^128 / N) +- 1 from doubles */
    double Nd = (double)p * (double)p;
    u64 qe = (u64)(3.402823669209384634633746e38 / Nd);
    u128 r = (u128)0 - (u128)qe * N;
    while ((r >> 127) == 0 && r >= N) r -= N;
    while ((r >> 127) != 0) r += N;
    u64 e = (p - 1) >> 1;
    int bits = 64 - __clzll(e);
    u64 X0[NB], X1[NB];
#pragma unroll
    for (int j = 0; j < NB; j++) {                   /* l * R (lazy, < 23N) */
        u128 x = r * BASES_D[j];
        X0[j] = (u64)x;
        X1[j] = (u64)(x >> 64);
    }
    for (int b = bits - 2; b >= 0; b--) {
        u64 bit = (e >> b) & 1;
#pragma unroll
        for (int j = 0; j < NB; j++) {
            msqr(X0[j], X1[j], n0, n1, ninv);
            u64 c = 1 + bit * (BASES_D[j] - 1);
            u128 lo = (u128)X0[j] * c;
            X0[j] = (u64)lo;
            X1[j] = X1[j] * c + (u64)(lo >> 64);
        }
    }
    u64 pinv = p;                                     /* p^-1 mod 2^64 */
    for (int k = 0; k < 6; k++) pinv *= 2 - p * pinv;
    u32 bad = 0;
#pragma unroll
    for (int j = 0; j < NB; j++) {
        u64 x0 = X0[j], x1 = X1[j];                   /* REDC: v = x / R mod N */
        u64 m = x0 * ninv;
        u128 A = (((u128)m * n0 + x0) >> 64) + x1 + (u128)m * n1;
        u64 a0 = (u64)A;
        u64 m2 = a0 * ninv;
        u128 v = (((u128)m2 * n0 + a0) >> 64) + (A >> 64) + (u128)m2 * n1;
        while (v >= N) v -= N;
        u64 t = (u64)(v - 1) * pinv;                  /* v = 1 + t p ? */
        u64 qq;
        if ((u128)t * p + 1 == v) qq = t >= p - t ? 2 * t - p : 2 * t;
        else {
            t = (u64)(v + 1) * pinv;                  /* v = -1 + t p ? */
            if ((u128)t * p == v + 1) { qq = t >= p - t ? 2 * t - p : 2 * t; qq = qq ? p - qq : 0; }
            else { bad++; qq = 0; }
        }
        q[j] = qq;
    }
    return bad;
}

struct Out {
    unsigned long long chk;           /* sum of qhash over the batch */
    u32 nev, bad;                     /* events; primes failing the eps check */
    u64 ev[MAXEV][3];                 /* (b << 1 | near, p, A as u64) */
};

/* KIND 0: Montgomery; KIND 1, 3, 9: base-p digits with that many bases interleaved */
template <int KIND>
__global__ void __launch_bounds__(256) fq_kernel(const u64 *__restrict__ primes, u32 n, Out *out,
                                                 u64 *__restrict__ samp, u32 sample, int nearlim) {
    u32 i = blockIdx.x * blockDim.x + threadIdx.x;
    u64 h = 0;
    if (i < n) {
        u64 p = primes[i];
        u64 q[NB];
        u32 bad = 0;
        if (KIND == 0) bad = fq_mont_dev(p, q);
        else {
            PC c;
            pc_init(c, p);
            for (int j0 = 0; j0 < NB; j0 += (KIND ? KIND : 1)) {
                u32 l[KIND ? KIND : 1];
#pragma unroll
                for (int g = 0; g < (KIND ? KIND : 1); g++) l[g] = BASES_D[j0 + g];
                bad += fq_digit<KIND ? KIND : 1>(p, c, l, q + j0);
            }
        }
        u64 z = p * 0x9E3779B97F4A7C15ULL;
#pragma unroll
        for (int j = 0; j < NB; j++) z += q[j] * QW_D[j];
        h = mix64(z);
        if (bad) atomicAdd(&out->bad, bad);
        if (sample && i % sample == 0)
            for (int j = 0; j < NB; j++) samp[(i / sample) * NB + j] = q[j];
        u64 Q[NT];
#pragma unroll
        for (int t = 0; t < NT; t++) {
            u64 v = q[TJ_D[t]];
            if (TPAR_D[t] >= 0) { v += Q[TPAR_D[t]]; if (v >= p) v -= p; }
            Q[t] = v;
            u64 d = v + (u64)nearlim;
            if (d >= p) d -= p;
            if (d <= 2 * (u64)nearlim && (v == 0 || p >= NEAR_MINP)) {
                u32 s = atomicAdd(&out->nev, 1);
                if (s < MAXEV) {
                    i64 Av = v <= p / 2 ? (i64)v : (i64)v - (i64)p;
                    out->ev[s][0] = ((u64)TB_D[t] << 1) | (v != 0);
                    out->ev[s][1] = p;
                    out->ev[s][2] = (u64)Av;
                }
            }
        }
    }
    /* block reduction of the checksum */
    for (int o = 16; o > 0; o >>= 1) h += __shfl_down_sync(0xffffffffu, h, o);
    __shared__ u64 ws[8];
    if ((threadIdx.x & 31) == 0) ws[threadIdx.x >> 5] = h;
    __syncthreads();
    if (threadIdx.x == 0) {
        u64 s = 0;
        for (int w = 0; w < (int)(blockDim.x >> 5); w++) s += ws[w];
        atomicAdd(&out->chk, (unsigned long long)s);
    }
}

/* ---------------------------------------------------------------------------
 * CPU reference (wief.c's fq_mont, without the Legendre check) and small primes
 * ------------------------------------------------------------------------- */
static inline void msqr_h(u64 *X0, u64 *X1, u64 n0, u64 n1, u64 ninv) {
    u64 x0 = *X0, x1 = *X1;
    u128 a00 = (u128)x0 * x0, a01 = (u128)x0 * x1, a11 = (u128)x1 * x1;
    u64 t0 = (u64)a00;
    u128 mid = (a00 >> 64) + (a01 << 1);
    u64 t1 = (u64)mid;
    u128 hi = (mid >> 64) + a11;
    u64 m = t0 * ninv;
    u128 A = (((u128)m * n0 + t0) >> 64) + t1 + (u128)m * n1;
    u64 a0 = (u64)A;
    u128 B = (A >> 64) + hi;
    u64 m2 = a0 * ninv;
    u128 R = (((u128)m2 * n0 + a0) >> 64) + B + (u128)m2 * n1;
    *X0 = (u64)R;
    *X1 = (u64)(R >> 64);
}
static int fq_mont(u64 P, u64 q[NB]) {               /* returns #lanes not +-1 */
    u128 N = (u128)P * P;
    u64 n0 = (u64)N, n1 = (u64)(N >> 64);
    u64 inv = n0;
    for (int i = 0; i < 6; i++) inv *= 2 - n0 * inv;
    u64 ninv = 0 - inv;
    u128 one = (0 - N) % N;
    u64 e = (P - 1) >> 1;
    int bits = 64 - __builtin_clzll(e);
    u64 X0[NB], X1[NB];
    for (int j = 0; j < NB; j++) X0[j] = (u64)one, X1[j] = (u64)(one >> 64);
    for (int b = bits - 1; b >= 0; b--) {
        for (int j = 0; j < NB; j++) msqr_h(&X0[j], &X1[j], n0, n1, ninv);
        if ((e >> b) & 1)
            for (int j = 0; j < NB; j++) {
                u128 lo = (u128)X0[j] * (u64)BASES_H[j];
                X0[j] = (u64)lo;
                X1[j] = X1[j] * (u64)BASES_H[j] + (u64)(lo >> 64);
            }
    }
    int bad = 0;
    for (int j = 0; j < NB; j++) {
        u64 x0 = X0[j], x1 = X1[j];
        u64 m = x0 * ninv;
        u128 A = (((u128)m * n0 + x0) >> 64) + x1 + (u128)m * n1;
        u64 a0 = (u64)A;
        u64 m2 = a0 * ninv;
        u128 v = (((u128)m2 * n0 + a0) >> 64) + (A >> 64) + (u128)m2 * n1;
        while (v >= N) v -= N;
        u64 r = (u64)(v % P);
        int eps = r == 1 ? 1 : r == P - 1 ? -1 : 0;
        if (!eps) bad++;
        u64 t = (u64)((eps > 0 ? v - 1 : v + 1) / P);
        u64 qq = (u64)(((u128)2 * t) % P);
        q[j] = (eps < 0 && qq) ? P - qq : qq;
    }
    return bad;
}
static u64 qhash(u64 p, const u64 q[NB]) {
    u64 z = p * 0x9E3779B97F4A7C15ULL;
    for (int j = 0; j < NB; j++) z += q[j] * QW[j];
    return mix64(z);
}
static u64 powmod_small(u64 b, u64 e, u64 m) {
    u64 r = 1 % m;
    b %= m;
    for (; e; e >>= 1, b = b * b % m)
        if (e & 1) r = r * b % m;
    return r;
}

/* ---------------------------------------------------------------------------
 * log, work list (as in wief.c)
 * ------------------------------------------------------------------------- */
static FILE *LOG = stdout;
static std::mutex loglock, worklock;
static std::atomic<int> failed{0};
static u64 UNIT = 10000000000ULL;
static int NEAR = 100;
static u32 SAMPLE = 4096;
static u32 BATCH = 1u << 22;
static int GENS = 8;
static int KERNEL = 3;                                /* 0 Montgomery; 1, 3, 9 digits (bases interleaved) */
static const char *QUEUE;
static long qpos;
static bool end_seen;

static void logf_(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static void logf_(const char *fmt, ...) {
    std::lock_guard<std::mutex> g(loglock);
    va_list ap;
    va_start(ap, fmt);
    vfprintf(LOG, fmt, ap);
    va_end(ap);
    fflush(LOG);
    if (LOG != stdout && (fmt[0] == 'H' || fmt[0] == 'E')) {
        va_start(ap, fmt);
        vfprintf(stderr, fmt, ap);
        va_end(ap);
    }
}

static u64 parse_num(const char *s) {
    const char *c = strchr(s, '^');
    if (c) {
        u64 b = strtoull(s, NULL, 10), e = strtoull(c + 1, NULL, 10), r = 1;
        while (e--) r *= b;
        return r;
    }
    if (strpbrk(s, "eE.")) return (u64)strtold(s, NULL);
    return strtoull(s, NULL, 10);
}

struct Item { u64 k, lo, hi; };
static std::vector<Item> items;
static size_t next_item;
struct HSet {                                         /* open addressing, 0 = empty */
    std::vector<u64> t;
    size_t n = 0;
    bool has(u64 key) const {
        if (t.empty()) return false;
        for (size_t i = key & (t.size() - 1);; i = (i + 1) & (t.size() - 1)) {
            if (t[i] == key) return true;
            if (!t[i]) return false;
        }
    }
    void add(u64 key) {
        if (2 * (n + 1) > t.size()) {
            std::vector<u64> old;
            old.swap(t);
            t.assign(old.empty() ? 1024 : 2 * old.size(), 0);
            n = 0;
            for (u64 v : old)
                if (v) add(v);
        }
        size_t i = key & (t.size() - 1);
        while (t[i] && t[i] != key) i = (i + 1) & (t.size() - 1);
        if (!t[i]) t[i] = key, n++;
    }
};
static HSet done_set, queued_set;
static u64 ukey(u64 lo, u64 hi) { return mix64(lo * 0x9E3779B97F4A7C15ULL ^ mix64(hi)) | 1; }

static void add_range(u64 lo, u64 hi) {
    if (hi <= lo || hi > INT_MAXP) { fprintf(stderr, "bad range %" PRIu64 " %" PRIu64 "\n", lo, hi); return; }
    for (u64 k = lo / UNIT; k <= (hi - 1) / UNIT; k++) {
        u64 ulo = k * UNIT, uhi = ulo + UNIT;
        if (ulo < lo) ulo = lo;
        if (uhi > hi) uhi = hi;
        u64 key = ukey(ulo, uhi);
        if (queued_set.has(key)) continue;
        queued_set.add(key);
        items.push_back({k, ulo, uhi});
    }
}
static void read_queue() {
    FILE *f = fopen(QUEUE, "r");
    if (!f) return;
    char line[256], a[64], b[64];
    if (fseek(f, qpos, SEEK_SET) == 0)
        while (fgets(line, sizeof line, f)) {
            size_t L = strlen(line);
            if (!L || line[L - 1] != '\n') break;
            qpos += (long)L;
            if (!strncmp(line, "end", 3)) end_seen = true;
            else if (sscanf(line, "%63s %63s", a, b) == 2) add_range(parse_num(a), parse_num(b));
        }
    fclose(f);
}
static bool next_work(Item *it) {
    std::unique_lock<std::mutex> g(worklock);
    for (;;) {
        if (failed) return false;
        while (next_item < items.size()) {
            Item x = items[next_item++];
            if (!done_set.has(ukey(x.lo, x.hi))) { *it = x; return true; }
        }
        if (QUEUE) read_queue();
        if (next_item < items.size()) continue;
        if (end_seen) return false;
        g.unlock();
        sleep(5);
        g.lock();
    }
}
static void read_log(const char *fn) {
    FILE *f = fopen(fn, "r");
    if (!f) return;
    char line[512];
    while (fgets(line, sizeof line, f)) {
        size_t L = strlen(line);
        if (!L || line[L - 1] != '\n') break;
        u64 k, lo, hi;
        if (line[0] == 'U' && sscanf(line + 1, "%" SCNu64 " %" SCNu64 " %" SCNu64, &k, &lo, &hi) == 3)
            done_set.add(ukey(lo, hi));
    }
    fclose(f);
}
static double now() {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* ---------------------------------------------------------------------------
 * one generator thread: units -> batches -> its own stream
 * ------------------------------------------------------------------------- */
struct Gen {
    cudaStream_t st;
    u64 *hp, *dp;                     /* primes, pinned host / device */
    Out *hout, *dout;
    u64 *hs, *ds;                     /* samples */
};
static void gen_init(Gen &g) {
    CUDA(cudaStreamCreateWithFlags(&g.st, cudaStreamNonBlocking));
    CUDA(cudaMallocHost(&g.hp, (size_t)BATCH * 8));
    CUDA(cudaMalloc(&g.dp, (size_t)BATCH * 8));
    CUDA(cudaMallocHost(&g.hout, sizeof(Out)));
    CUDA(cudaMalloc(&g.dout, sizeof(Out)));
    size_t ns = ((size_t)BATCH / SAMPLE + 1) * NB * 8;
    CUDA(cudaMallocHost(&g.hs, ns));
    CUDA(cudaMalloc(&g.ds, ns));
}

struct UStat { u64 n = 0, psum = 0, chk = 0; };

static void launch(int kind, Gen &g, u32 n) {
    dim3 grid((n + 255) / 256), block(256);
    switch (kind) {
    case 0: fq_kernel<0><<<grid, block, 0, g.st>>>(g.dp, n, g.dout, g.ds, SAMPLE, NEAR); break;
    case 1: fq_kernel<1><<<grid, block, 0, g.st>>>(g.dp, n, g.dout, g.ds, SAMPLE, NEAR); break;
    case 3: fq_kernel<3><<<grid, block, 0, g.st>>>(g.dp, n, g.dout, g.ds, SAMPLE, NEAR); break;
    case 9: fq_kernel<9><<<grid, block, 0, g.st>>>(g.dp, n, g.dout, g.ds, SAMPLE, NEAR); break;
    default: fprintf(stderr, "no kernel %d\n", kind); exit(2);
    }
}

/* run the batch g.hp[0..n) on the GPU, fold into st; false on error */
static bool run_batch(Gen &g, u32 n, UStat &st) {
    if (!n) return true;
    CUDA(cudaMemsetAsync(g.dout, 0, offsetof(Out, ev), g.st));
    CUDA(cudaMemcpyAsync(g.dp, g.hp, (size_t)n * 8, cudaMemcpyHostToDevice, g.st));
    launch(KERNEL, g, n);
    CUDA(cudaGetLastError());
    CUDA(cudaMemcpyAsync(g.hout, g.dout, sizeof(Out), cudaMemcpyDeviceToHost, g.st));
    u32 ns = SAMPLE ? (n - 1) / SAMPLE + 1 : 0;
    if (ns) CUDA(cudaMemcpyAsync(g.hs, g.ds, (size_t)ns * NB * 8, cudaMemcpyDeviceToHost, g.st));
    for (u32 i = 0; i < n; i++) st.psum += g.hp[i];   /* overlaps the kernel */
    st.n += n;
    CUDA(cudaStreamSynchronize(g.st));
    Out *o = g.hout;
    if (o->bad) { logf_("E GPU eps check failed for %u primes in batch from %" PRIu64 "\n", o->bad, g.hp[0]); return false; }
    if (o->nev > MAXEV) { logf_("E event buffer overflow (%u) in batch from %" PRIu64 "\n", o->nev, g.hp[0]); return false; }
    for (u32 s = 0; s < ns; s++) {                    /* CPU recomputes the samples */
        u64 p = g.hp[(u64)s * SAMPLE], r[NB];
        if (fq_mont(p, r) || memcmp(r, g.hs + (u64)s * NB, sizeof r)) {
            logf_("E GPU/CPU mismatch at p=%" PRIu64 "\n", p);
            return false;
        }
    }
    st.chk += o->chk;
    for (u32 s = 0; s < o->nev; s++) {
        int b = (int)(o->ev[s][0] >> 1);
        if (o->ev[s][0] & 1) logf_("N %d %" PRIu64 " %" PRId64 "\n", b, o->ev[s][1], (i64)o->ev[s][2]);
        else logf_("H %d %" PRIu64 "\n", b, o->ev[s][1]);
    }
    return true;
}

/* the primes in [lo, hi): >= 2^40 on the GPU, the rest on the CPU */
static bool do_range(Gen &g, u64 lo, u64 hi, UStat &st) {
    primesieve_iterator it;
    primesieve_init(&it);
    primesieve_jump_to(&it, lo, hi);
    u32 n = 0;
    bool ok = true;
    for (;;) {
        u64 p = primesieve_next_prime(&it);
        if (p >= hi) break;
        if (p < GPU_MINP) {                           /* CPU path (tests, small ranges) */
            st.n++;
            st.psum += p;
            if (p <= 23) {
                for (int t = 0; t < NT; t++)
                    if (TB[t] % p && powmod_small(TB[t], p - 1, p * p) == 1) logf_("H %d %" PRIu64 "\n", TB[t], p);
                continue;
            }
            u64 q[NB], Q[NT];
            if (fq_mont(p, q)) { logf_("E CPU eps check failed at %" PRIu64 "\n", p); ok = false; break; }
            st.chk += qhash(p, q);
            for (int t = 0; t < NT; t++) {
                u64 v = q[TJ_H[t]];
                if (TPAR_H[t] >= 0) { v += Q[TPAR_H[t]]; if (v >= p) v -= p; }
                Q[t] = v;
                i64 A = v <= p / 2 ? (i64)v : (i64)v - (i64)p;
                if (A == 0) logf_("H %d %" PRIu64 "\n", TB[t], p);
                else if (A >= -NEAR && A <= NEAR && p >= NEAR_MINP) logf_("N %d %" PRIu64 " %" PRId64 "\n", TB[t], p, A);
            }
            continue;
        }
        g.hp[n++] = p;
        if (n == BATCH) {
            if (!(ok = run_batch(g, n, st))) break;
            n = 0;
        }
    }
    if (ok) ok = run_batch(g, n, st);
    primesieve_free_iterator(&it);
    return ok;
}

static std::atomic<u64> tot_primes{0}, tot_units{0};
static void gen_main(int id) {
    Gen g;
    gen_init(g);
    (void)id;
    Item x;
    while (next_work(&x)) {
        UStat st;
        double t0 = now();
        if (!do_range(g, x.lo, x.hi, st)) { failed = 1; break; }
        logf_("U %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu64 " %016" PRIx64 " %.1f\n",
              x.k, x.lo, x.hi, st.n, st.psum, st.chk, now() - t0);
        tot_primes += st.n;
        tot_units += 1;
    }
}

/* ---------------------------------------------------------------------------
 * self-test and benchmark
 * ------------------------------------------------------------------------- */
static int test_block(Gen &g, u64 start, u32 n) {
    u64 *pr = (u64 *)primesieve_generate_n_primes(n, start, UINT64_PRIMES);
    memcpy(g.hp, pr, (size_t)n * 8);
    UStat st;                                         /* SAMPLE = 1 here: every prime comes back */
    bool ok = run_batch(g, n, st);
    u64 chk = 0;
    for (u32 i = 0; i < n; i++) {
        u64 q[NB];
        fq_mont(pr[i], q);
        chk += qhash(pr[i], q);
    }
    primesieve_free(pr);
    return !ok || chk != st.chk;
}

static int selftest(Gen &g) {
    int fails = 0;
    /* the kernel-1 arithmetic on the CPU (same code), against fq_mont */
    {
        u64 *pr = (u64 *)primesieve_generate_n_primes(20000, (1ULL << 55) - 2000000000000ULL, UINT64_PRIMES);
        int f = 0;
        for (int i = 0; i < 20000; i++) {
            u64 p = pr[i], q[NB], r[NB];
            PC c;
            pc_init(c, p);
            u32 l[NB];
            for (int j = 0; j < NB; j++) l[j] = BASES_H[j];
            f += fq_digit<NB>(p, c, l, q) != 0;
            fq_mont(p, r);
            f += memcmp(q, r, sizeof q) != 0;
        }
        primesieve_free(pr);
        printf("  host digit arithmetic, 20000 primes below 2^55: %s\n", f ? "FAIL" : "ok");
        fails += f;
    }
    u64 starts[] = {GPU_MINP, 1ULL << 44, 1ULL << 48, 200000000000000ULL, (1ULL << 50) - 30000000000ULL,
                    1ULL << 52, 1ULL << 54, INT_MAXP - 100000000000ULL};
    int kinds[] = {0, 1, 3, 9}, save = KERNEL;
    for (int kind : kinds) {
        KERNEL = kind;
        for (u64 s : starts) {
            int f = test_block(g, s, 200000);
            printf("  kernel %d: 200000 primes from %-17" PRIu64 " %s\n", kind, s, f ? "FAIL" : "ok");
            fails += f;
        }
    }
    KERNEL = save;
    /* known terms above 2^40, through the GPU path */
    const struct { int b; u64 p; } known[] = {{22, 9809862296159ULL}, {23, 2549536629329ULL}, {30, 303632117562967ULL}};
    FILE *saved = LOG;
    char *buf = NULL;
    size_t len = 0;
    LOG = open_memstream(&buf, &len);
    for (auto &k : known) {
        UStat st;
        do_range(g, k.p, k.p + 1, st);
    }
    fclose(LOG);
    LOG = saved;
    for (auto &k : known) {
        char want[64];
        snprintf(want, sizeof want, "H %d %" PRIu64 "\n", k.b, k.p);
        bool f = strstr(buf, want) != NULL;
        printf("  known term b=%d p=%" PRIu64 " %s\n", k.b, k.p, f ? "found" : "MISSING");
        fails += !f;
    }
    free(buf);
    printf("selftest %s\n", fails ? "FAILED" : "passed");
    return fails != 0;
}

static void bench(Gen &g, u64 start) {
    u32 n = BATCH;
    u64 *pr = (u64 *)primesieve_generate_n_primes(n, start, UINT64_PRIMES);
    memcpy(g.hp, pr, (size_t)n * 8);
    primesieve_free(pr);
    CUDA(cudaMemcpy(g.dp, g.hp, (size_t)n * 8, cudaMemcpyHostToDevice));
    int kinds[] = {0, 1, 3, 9};
    for (int kind : kinds) {
        unsigned long long chk = 0;
        for (int rep = 0; rep < 2; rep++) {
            CUDA(cudaMemset(g.dout, 0, sizeof(Out)));
            double t = now();
            launch(kind, g, n);
            CUDA(cudaStreamSynchronize(g.st));
            t = now() - t;
            CUDA(cudaMemcpy(g.hout, g.dout, sizeof(Out), cudaMemcpyDeviceToHost));
            chk = g.hout->chk;
            if (rep) printf("kernel %d  p ~ %.3e: %u primes in %.3f s = %6.1fM primes/s  chk %016llx bad %u\n", kind,
                            (double)start, n, t, n / t / 1e6, chk, g.hout->bad);
        }
    }
}

int main(int argc, char **argv) {
    const char *logfn = NULL;
    int opt, mode = 0;
    while ((opt = getopt(argc, argv, "g:u:o:q:n:c:b:k:TB")) != -1) {
        switch (opt) {
        case 'g': GENS = atoi(optarg); break;
        case 'u': UNIT = parse_num(optarg); break;
        case 'o': logfn = optarg; break;
        case 'q': QUEUE = optarg; break;
        case 'n': NEAR = atoi(optarg); break;
        case 'c': SAMPLE = (u32)parse_num(optarg); break;
        case 'b': BATCH = (u32)parse_num(optarg); break;
        case 'k': KERNEL = atoi(optarg); break;
        case 'T': mode = 'T'; break;
        case 'B': mode = 'B'; break;
        default:
            fprintf(stderr, "usage: wief_gpu [-g gens=8] [-u unit=1e10] [-n near=100] [-c sample=4096] [-b batch=2^22] "
                            "[-k kernel=3] (-q QUEUE | LO HI) [-o log]\n       wief_gpu -T | -B [p]\n");
            return 2;
        }
    }
    /* Waiting threads sleep instead of spinning: on the GB10 the Grace cores and the GPU
     * share one power budget, and 8 spinning cores cost GPU clock.  WIEF_SPIN=1 disables. */
    if (!getenv("WIEF_SPIN")) CUDA(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    CUDA(cudaMemcpyToSymbol(TB_D, TB, sizeof TB));
    CUDA(cudaMemcpyToSymbol(TPAR_D, TPAR_H, sizeof TPAR_H));
    CUDA(cudaMemcpyToSymbol(TJ_D, TJ_H, sizeof TJ_H));
    CUDA(cudaMemcpyToSymbol(QW_D, QW, sizeof QW));
    if (mode) {
        Gen g;
        if (mode == 'T') BATCH = 1u << 18, SAMPLE = 1;   /* test: every prime is checked on the CPU */
        gen_init(g);
        cudaDeviceProp pr;
        CUDA(cudaGetDeviceProperties(&pr, 0));
        printf("%s: %d SMs, cc %d.%d\n", pr.name, pr.multiProcessorCount, pr.major, pr.minor);
        if (mode == 'T') return selftest(g);
        bench(g, optind < argc ? parse_num(argv[optind]) : 500000000000000ULL);
        return 0;
    }
    if ((!QUEUE && argc - optind != 2) || (QUEUE && argc - optind != 0)) {
        fprintf(stderr, "need LO HI, or -q QUEUEFILE\n");
        return 2;
    }
    if (logfn) {
        read_log(logfn);
        LOG = fopen(logfn, "a+");
        if (!LOG) { perror(logfn); return 1; }
        if (fseek(LOG, -1, SEEK_END) == 0 && fgetc(LOG) != '\n') fputc('\n', LOG);
        fseek(LOG, 0, SEEK_END);
    }
    if (QUEUE) read_queue();
    else {
        u64 LO = parse_num(argv[optind]), HI = parse_num(argv[optind + 1]);
        if (HI <= LO || HI > INT_MAXP) { fprintf(stderr, "bad range\n"); return 2; }
        add_range(LO, HI);
        end_seen = true;
    }
    char host[256] = "?", ts[64];
    gethostname(host, sizeof host);
    time_t tt = time(NULL);
    strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", localtime(&tt));
    logf_("# wief_gpu %s%s UNIT=%" PRIu64 " units=%zu (done %zu) gens=%d batch=%u kernel=%d near=%d sample=%u host=%s start=%s\n",
          QUEUE ? "queue=" : "range", QUEUE ? QUEUE : "", UNIT, items.size(), done_set.n, GENS, BATCH, KERNEL, NEAR, SAMPLE, host, ts);
    double t0 = now();
    std::vector<std::thread> th;
    for (int i = 0; i < GENS; i++) th.emplace_back(gen_main, i);
    for (auto &t : th) t.join();
    double el = now() - t0;
    tt = time(NULL);
    strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", localtime(&tt));
    if (failed) { logf_("# FAILED end=%s\n", ts); return 1; }
    logf_("# finished units=%" PRIu64 " primes=%" PRIu64 " secs=%.1f rate=%.3gM/s end=%s\n", (u64)tot_units,
          (u64)tot_primes, el, tot_primes / el / 1e6, ts);
    return 0;
}
