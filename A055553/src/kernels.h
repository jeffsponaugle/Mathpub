// kernels.h -- inner kernels shared by the CPU engine and the CUDA backend.
//
// All functions are written so that the very same source runs on the host and
// on the device ("twins"); the engine can cross-check them against the generic
// reference kernel in carm.c.
//
//   kn_chunk : "narrow" q-loop, lambda < 2^32, at most one candidate per prime
//   kw_chunk : "wide"   q-loop, P < 2^32 (hence lambda < 2^32)
//   kf_test  : base-2 Fermat filter for one candidate of an AP-scan job
#ifndef KERNELS_H
#define KERNELS_H
#include <stdint.h>

#ifdef __CUDACC__
#define KFN __host__ __device__ static inline
#else
#define KFN static inline
#endif

typedef uint64_t ku64;
typedef uint32_t ku32;
typedef int64_t ki64;

#define KCH 16          // primes per chunk (one GPU thread handles one chunk)
#define WIMAX 48        // direct steps in the wide kernel before solving the congruence
#define HIT_FLAG 0x80000000u

// narrow job (host prepares the Montgomery constants for Lo = odd part of L)
typedef struct {
    ku64 Plo, Phi, A;
    ku32 L, rs;
    ku32 Lo, e2;        // L = Lo << e2
    ku32 ni, R1, R2, rs_adj; // Lo^-1 mod 2^32, 2^32 mod Lo, 2^64 mod Lo, rs*2^-32 mod Lo
    ku32 i0, i1;        // prime index range
    ku32 node, pad;
} njob_t;

// wide job (P < 2^32, odd)
typedef struct {
    ku64 A, Pinv64, muL; // P^-1 mod 2^64, floor((2^64-1)/L)
    ku32 P, ni, R1, R2, Rinv; // Montgomery constants for P; Rinv = 2^-32 mod P
    ku32 L, rs;
    ku32 i0, i1;
    ku32 node, k;
    ku32 pr[9];         // the primes of P
} wjob_t;

// wide job with 2^32 <= P < 2^64 (L < 2^32)
typedef struct {
    ku64 A, P, ni, R1, R2, Rinv, muL; // Montgomery constants for P (ni = P^-1 mod 2^64, R = 2^64)
    ku32 L, rs;
    ku32 i0, i1;
    ku32 node, k;
    ku32 pr[15];
    ku32 pad;
} w64job_t;

// AP-scan job: candidates R = rs + j*L, j = 0..cnt-1
typedef struct {
    ku64 Plo, Phi, A, L, rs;
    ku32 p, node;
} fjob_t;

typedef struct { ku32 job, qidx; ku64 R; } qhit_t; // job may carry HIT_FLAG (host must finish)
typedef struct { ku32 job, pad; ku64 R; } aphit_t;

// ------------------------------------------------------------------ helpers
KFN ku64 k_mulhi64(ku64 a, ku64 b) {
#ifdef __CUDA_ARCH__
    return __umul64hi(a, b);
#else
    return (ku64)(((unsigned __int128)a * b) >> 64);
#endif
}
KFN ku32 k_inv32(ku32 n) { ku32 x = (3 * n) ^ 2; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; return x; }
KFN ku64 k_inv64(ku64 n) { ku64 x = (3 * n) ^ 2; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; x *= 2 - n * x; return x; }
// a*b*2^-32 mod n  (n odd; a < n; b < 2^32); ni = n^-1 mod 2^32
KFN ku32 k_mont32(ku32 a, ku32 b, ku32 n, ku32 ni) {
    ku64 t = (ku64)a * b;
    ku32 m = (ku32)t * ni;
    ku32 mh = (ku32)(((ku64)m * n) >> 32);
    ku32 th = (ku32)(t >> 32);
    return th >= mh ? th - mh : th - mh + n;
}
KFN ku64 k_mont64(ku64 a, ku64 b, ku64 n, ku64 ni) {
    ku64 tl = a * b, th = k_mulhi64(a, b);
    ku64 m = tl * ni;
    ku64 mh = k_mulhi64(m, n);
    return th >= mh ? th - mh : th - mh + n;
}
// a^-1 mod m for 0 < a < m; 0 if not invertible
KFN ku32 k_invmod32(ku32 a, ku32 m) {
    ku32 r0 = m, r1 = a; ki64 t0 = 0, t1 = 1;
    while (r1) { ku32 q = r0 / r1; ku32 r2 = r0 - q * r1; ki64 t2 = t0 - (ki64)q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    if (r0 != 1) return 0;
    if (t0 < 0) t0 += m;
    return (ku32)t0;
}
KFN int k_ctz32(ku32 x) { int c = 0; while (!(x & 1)) { x >>= 1; c++; } return c; }
// is a*q <= A ?  (a < 2^64, q < 2^32)
KFN int k_le_prod(ku64 a, ku32 q, ku64 A) { return k_mulhi64(a, q) == 0 && a * q <= A; }

// Does m divide P*b - 1 ?   (P = Phi:Plo < 2^84, b < 2^32, m >= 2)
KFN int k_div_check(ku64 Plo, ku64 Phi, ku32 b, ku32 m) {
    ku64 xl = Plo * b, xh = k_mulhi64(Plo, b) + Phi * b;
    if (xl == 0) xh--;
    xl--;
    int t = k_ctz32(m); ku32 mo = m >> t;
    if (xl & (((ku64)1 << t) - 1)) return 0;
    if (mo == 1) return 1;
    ku32 nn = 0u - k_inv32(mo);
    for (int s = 0; s < 4; s++) { // Montgomery reduction, 32 bits at a time: afterwards (xh:xl) == X*2^-128 mod mo, <= mo
        ku32 u = (ku32)xl * nn;
        ku64 um = (ku64)u * mo;
        ku64 lo2 = xl + um; xh += (lo2 < xl);
        xl = (lo2 >> 32) | (xh << 32); xh >>= 32;
    }
    return xl == 0 || xl == mo;
}

// output of a hit (host: plain append, device: atomic append)
KFN void k_emit(qhit_t *hits, ku32 *nhits, ku32 maxhits, ku32 job, ku32 qidx, ku64 R) {
#ifdef __CUDA_ARCH__
    ku32 idx = atomicAdd(nhits, 1u);
#else
    ku32 idx = (*nhits)++;
#endif
    if (idx < maxhits) { hits[idx].job = job; hits[idx].qidx = qidx; hits[idx].R = R; }
}

// ------------------------------------------------------------------ narrow kernel
// For each prime q = primes[ib+i], i < n <= KCH:  b = rs/q mod L is the only candidate.
// Hit iff b*q <= A and P*b == 1 (mod q-1).  If also (b+L)*q <= A the range was not
// narrow for this q: reported with HIT_FLAG and resolved on the host.
//
// Per chunk: bo = rs/q mod Lo by Montgomery batch inversion; primes with bo*q > A are discarded at once,
// the others go through the exact test kn_stage2.  (Everything is kept in registers / a 16-word array:
// a larger per-thread array, or compacting the survivors for a second pass, measured slower on the GPUs.)
KFN void kn_stage2(const njob_t *jb, ku32 job, ku32 qidx, ku32 q, ku32 bo, qhit_t *hits, ku32 *nhits, ku32 maxhits) {
    const ku32 L = jb->L, rs = jb->rs, Lo = jb->Lo;
    const ku32 mask2 = (ku32)(((ku64)1 << jb->e2) - 1);
    const ku64 A = jb->A;
    ku32 b2 = (rs * k_inv32(q)) & mask2;
    ku32 b = bo + Lo * (((b2 - bo) * jb->ni) & mask2);
    if ((ku64)b * q > A) return;
    if (k_le_prod((ku64)b + L, q, A)) { k_emit(hits, nhits, maxhits, job | HIT_FLAG, qidx, b); return; }
    if (!k_div_check(jb->Plo, jb->Phi, b, q - 1)) return;
    k_emit(hits, nhits, maxhits, job, qidx, b);
}
KFN void kn_chunk(const ku32 *primes, const njob_t *jb, ku32 job, ku32 ib, ku32 n, qhit_t *hits, ku32 *nhits, ku32 maxhits) {
    const ku32 Lo = jb->Lo, ni = jb->ni, R1 = jb->R1;
    const ku64 A = jb->A;
    ku32 c[KCH]; ku32 inv = 0;
    if (Lo > 1) {
        ku32 acc = R1;
        for (ku32 i = 0; i < n; i++) { acc = k_mont32(acc, primes[ib + i], Lo, ni); c[i] = acc; }
        ku32 tin = k_invmod32(acc, Lo);
        inv = k_mont32(k_mont32(tin, jb->R2, Lo, ni), jb->R2, Lo, ni);
    }
    for (ku32 ii = n; ii-- > 0;) {
        ku32 q = primes[ib + ii];
        ku32 bo = 0;
        if (Lo > 1) {
            ku32 prev = ii ? c[ii - 1] : R1;
            ku32 invi = k_mont32(inv, prev, Lo, ni);
            inv = k_mont32(inv, q, Lo, ni);
            bo = k_mont32(invi, jb->rs_adj, Lo, ni);
            if ((ku64)bo * q > A) continue;
        }
        kn_stage2(jb, job, ib + ii, q, bo, hits, nhits, maxhits);
    }
}

// ------------------------------------------------------------------ wide kernel
// For each prime q:  a = P^-1 mod (q-1)  (batch inversion of q-1 modulo P),
// candidates R' = a + i*(q-1) with R'*q <= A; hit = smallest R' with q*R' == rs (mod L).
KFN ku32 k_barrett32(ku64 x, ku32 L, ku64 muL) {
    ku64 qh = k_mulhi64(x, muL);
    ku64 r = x - qh * L;
    while (r >= L) r -= L;
    return (ku32)r;
}
// smallest i >= 0 with s*i == v (mod L); returns 0 if none
KFN int k_solve32(ku32 s, ku32 v, ku32 L, ku32 *i0) {
    if (v == 0) { *i0 = 0; return 1; }
    if (s == 0) return 0;
    ku32 r0 = L, r1 = s; ki64 t0 = 0, t1 = 1;
    while (r1) { ku32 q = r0 / r1; ku32 r2 = r0 - q * r1; ki64 t2 = t0 - (ki64)q * t1; r0 = r1; r1 = r2; t0 = t1; t1 = t2; }
    ku32 g = r0;
    if (v % g) return 0;
    ku32 Lg = L / g; ki64 x = t0 % (ki64)Lg; if (x < 0) x += Lg;
    *i0 = (ku32)(((ku64)(v / g) * (ku64)x) % Lg);
    return 1;
}
KFN void kw_chunk(const ku32 *primes, const wjob_t *jb, ku32 job, ku32 ib, ku32 n, qhit_t *hits, ku32 *nhits, ku32 maxhits) {
    const ku32 P = jb->P, ni = jb->ni, R1 = jb->R1, L = jb->L, rs = jb->rs, k = jb->k;
    const ku64 A = jb->A;
    ku32 pn[9];
    for (ku32 j = 0; j < k; j++) pn[j] = 0u - k_inv32(jb->pr[j]);
    ku32 c[KCH]; ku32 adm = 0;
    ku32 acc = R1;
    for (ku32 i = 0; i < n; i++) {
        ku32 m = primes[ib + i] - 1;
        int ok = 1;
        for (ku32 j = 0; j < k; j++) { // is pr[j] | m ?  (Montgomery reduction of m)
            ku32 u = m * pn[j];
            ku32 t = (ku32)(((ku64)m + (ku64)u * jb->pr[j]) >> 32);
            if (t == jb->pr[j] || t == 0) ok = 0;
        }
        if (ok) { adm |= 1u << i; acc = k_mont32(acc, m, P, ni); }
        c[i] = acc;
    }
    if (!adm) return;
    // inverse of the running product: acc is the Montgomery form of y = acc/R; y^(L-1) = y^-1 because L = lambda(P)
    ku32 inv = R1;
    { ku32 e = L - 1, bs = acc; while (e) { if (e & 1) inv = k_mont32(inv, bs, P, ni); bs = k_mont32(bs, bs, P, ni); e >>= 1; } }
    for (ku32 ii = n; ii-- > 0;) {
        if (!((adm >> ii) & 1)) continue;
        ku32 q = primes[ib + ii], m = q - 1;
        ku32 prev = ii ? c[ii - 1] : R1;
        ku32 invi = k_mont32(inv, prev, P, ni);
        inv = k_mont32(inv, m, P, ni);
        ku32 minv = k_mont32(invi, jb->Rinv, P, ni); // (q-1)^-1 mod P
        ku32 z = P - minv;
        ku64 a = (1 + (ku64)m * z) * jb->Pinv64;     // = P^-1 mod (q-1), exact division
        if (!k_le_prod(a, q, A)) continue;
        ku32 w0 = k_barrett32((ku64)q * a, L, jb->muL);
        ku32 s = k_barrett32((ku64)q * m, L, jb->muL);
        ku64 R = a; ku32 w = w0; int state = 0; // 0: undecided after WIMAX steps (solve the congruence), 1: found, 2: exhausted
        for (int it = 0; it <= WIMAX; it++) {
            if (w == rs) { state = 1; break; }
            R += m;
            if (!k_le_prod(R, q, A)) { state = 2; break; }
            w += s; if (w >= L) w -= L;
        }
        if (state == 0) {
            ku32 v = rs >= w0 ? rs - w0 : rs + (L - w0);
            ku32 i0;
            if (!k_solve32(s, v, L, &i0)) continue;
            ku64 im = (ku64)i0 * m; R = a + im;
            if (R < im || !k_le_prod(R, q, A)) continue;
            state = 1;
        }
        if (state == 1) k_emit(hits, nhits, maxhits, job, ib + ii, R);
    }
}


// same as kw_chunk for 2^32 <= P < 2^64
KFN void kw64_chunk(const ku32 *primes, const w64job_t *jb, ku32 job, ku32 ib, ku32 n, qhit_t *hits, ku32 *nhits, ku32 maxhits) {
    const ku64 P = jb->P, ni = jb->ni, R1 = jb->R1, A = jb->A;
    const ku32 L = jb->L, rs = jb->rs, k = jb->k;
    ku32 pn[15];
    for (ku32 j = 0; j < k; j++) pn[j] = 0u - k_inv32(jb->pr[j]);
    ku64 c[KCH]; ku32 adm = 0;
    ku64 acc = R1;
    for (ku32 i = 0; i < n; i++) {
        ku32 m = primes[ib + i] - 1;
        int ok = 1;
        for (ku32 j = 0; j < k; j++) {
            ku32 u = m * pn[j];
            ku32 t = (ku32)(((ku64)m + (ku64)u * jb->pr[j]) >> 32);
            if (t == jb->pr[j] || t == 0) ok = 0;
        }
        if (ok) { adm |= 1u << i; acc = k_mont64(acc, m, P, ni); }
        c[i] = acc;
    }
    if (!adm) return;
    ku64 inv = R1;
    { ku32 e = L - 1; ku64 bs = acc; while (e) { if (e & 1) inv = k_mont64(inv, bs, P, ni); bs = k_mont64(bs, bs, P, ni); e >>= 1; } }
    for (ku32 ii = n; ii-- > 0;) {
        if (!((adm >> ii) & 1)) continue;
        ku32 q = primes[ib + ii], m = q - 1;
        ku64 prev = ii ? c[ii - 1] : R1;
        ku64 invi = k_mont64(inv, prev, P, ni);
        inv = k_mont64(inv, m, P, ni);
        ku64 minv = k_mont64(invi, jb->Rinv, P, ni); // (q-1)^-1 mod P
        ku64 z = P - minv;
        ku64 a = (1 + (ku64)m * z) * ni;             // low word of the exact quotient (1 + m z)/P = P^-1 mod (q-1) < 2^32
        if (!k_le_prod(a, q, A)) continue;
        ku32 w0 = k_barrett32((ku64)q * a, L, jb->muL);
        ku32 s = k_barrett32((ku64)q * m, L, jb->muL);
        ku64 R = a; ku32 w = w0; int state = 0;
        for (int it = 0; it <= WIMAX; it++) {
            if (w == rs) { state = 1; break; }
            R += m;
            if (!k_le_prod(R, q, A)) { state = 2; break; }
            w += s; if (w >= L) w -= L;
        }
        if (state == 0) {
            ku32 v = rs >= w0 ? rs - w0 : rs + (L - w0);
            ku32 i0;
            if (!k_solve32(s, v, L, &i0)) continue;
            ku64 im = (ku64)i0 * m; R = a + im;
            if (R < im || !k_le_prod(R, q, A)) continue;
            state = 1;
        }
        if (state == 1) k_emit(hits, nhits, maxhits, job, ib + ii, R);
    }
}

// ------------------------------------------------------------------ Fermat filter
// 2^E == 1 (mod R) ?   R odd > 1, E = Ehi:Elo > 0
KFN int k_fermat2(ku64 R, ku64 Elo, ku64 Ehi) {
    ku64 ni = k_inv64(R);
    ku64 one = (0 - R) % R;
    ku64 x = one + one; if (x < one || x >= R) x -= R;
    int top = 127;
    while (top > 0 && !((top >= 64 ? Ehi >> (top - 64) : Elo >> top) & 1)) top--;
    for (int i = top - 1; i >= 0; i--) {
        x = k_mont64(x, x, R, ni);
        ku64 bit = i >= 64 ? (Ehi >> (i - 64)) & 1 : (Elo >> i) & 1;
        if (bit) { ku64 y = x + x; if (y < x || y >= R) y -= R; x = y; }
    }
    return x == one;
}
// cheap part: R > p and no prime factor <= min(p, 47)   (every prime factor of R must exceed p)
KFN int kf_prefilter(const fjob_t *jb, ku64 R) {
    ku32 p = jb->p;
    if (R <= p) return 0;
    ku32 r = (ku32)(R % 3234846615u); // 3*5*7*11*13*17*19*23*29
    if (p >= 3 && r % 3 == 0) return 0;
    if (p >= 5 && r % 5 == 0) return 0;
    if (p >= 7 && r % 7 == 0) return 0;
    if (p >= 11 && r % 11 == 0) return 0;
    if (p >= 13 && r % 13 == 0) return 0;
    if (p >= 17 && r % 17 == 0) return 0;
    if (p >= 19 && r % 19 == 0) return 0;
    if (p >= 23 && r % 23 == 0) return 0;
    if (p >= 29 && r % 29 == 0) return 0;
    r = (ku32)(R % 95041567u); // 31*37*41*43*47
    if (p >= 31 && r % 31 == 0) return 0;
    if (p >= 37 && r % 37 == 0) return 0;
    if (p >= 41 && r % 41 == 0) return 0;
    if (p >= 43 && r % 43 == 0) return 0;
    if (p >= 47 && r % 47 == 0) return 0;
    return 1;
}
// expensive part: 2^(P*R-1) == 1 (mod R)
KFN int kf_fermat(const fjob_t *jb, ku64 R) {
    ku64 lo = jb->Plo * R, hi = k_mulhi64(jb->Plo, R) + jb->Phi * R;
    if (lo == 0) hi--;
    lo--;
    return k_fermat2(R, lo, hi);
}
// candidate j of an AP job; returns 1 if it survives (then *Rout = R)
KFN int kf_test(const fjob_t *jb, ku64 j, ku64 *Rout) {
    ku64 R = jb->rs + j * jb->L;
    if (!kf_prefilter(jb, R) || !kf_fermat(jb, R)) return 0;
    *Rout = R;
    return 1;
}
#endif
