// kernels.h -- the inner loops of gilbreath.cpp, for NEON (arm64), AVX2 (x86-64) and plain C++.
//
// Every kernel computes exact absolute differences |a - b| of unsigned values.  The *_inplace
// variants overwrite p[i] from p[i+1] (and p[i+2]); they read ahead of where they write, and
// their last, possibly overlapping vector is computed first from untouched input and stored
// last (where it overlaps the main loop both produce the same values).
//
// Define GILBREATH_SCALAR to force the plain C++ versions.

#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#if !defined(GILBREATH_SCALAR) && (defined(__aarch64__) || defined(__ARM_NEON))
#include <arm_neon.h>
#define GB_NEON 1
#define GB_AVX2 0
#elif !defined(GILBREATH_SCALAR) && defined(__AVX2__)
#include <immintrin.h>
#define GB_NEON 0
#define GB_AVX2 1
#else
#define GB_NEON 0
#define GB_AVX2 0
#endif

static inline const char* kernel_backend() {
#if GB_NEON
    return "NEON";
#elif GB_AVX2
    return "AVX2";
#else
    return "scalar";
#endif
}

static inline uint8_t ad8(uint8_t a, uint8_t b) { return a > b ? (uint8_t)(a - b) : (uint8_t)(b - a); }
static inline uint16_t ad16(uint16_t a, uint16_t b) { return a > b ? (uint16_t)(a - b) : (uint16_t)(b - a); }

#if GB_AVX2
static inline __m256i gb_ld(const void* p) { return _mm256_loadu_si256((const __m256i*)p); }
static inline void gb_st(void* p, __m256i v) { _mm256_storeu_si256((__m256i*)p, v); }
static inline __m256i gb_abd8(__m256i a, __m256i b) { return _mm256_or_si256(_mm256_subs_epu8(a, b), _mm256_subs_epu8(b, a)); }
static inline __m256i gb_abd16(__m256i a, __m256i b) { return _mm256_or_si256(_mm256_subs_epu16(a, b), _mm256_subs_epu16(b, a)); }
static inline uint16_t gb_hmax16(__m256i v) {
    __m128i m = _mm_max_epu16(_mm256_castsi256_si128(v), _mm256_extracti128_si256(v, 1));
    m = _mm_xor_si128(m, _mm_set1_epi16(-1));  // max = ~min(~x)
    return (uint16_t)~(uint16_t)_mm_extract_epi16(_mm_minpos_epu16(m), 0);
}
#endif

// dst[i] = |src[i] - src[i+1]| for 0 <= i < n.  Reads src[0..n].  dst and src do not overlap.
static inline void abd8_out(uint8_t* dst, const uint8_t* src, size_t n) {
    size_t i = 0;
#if GB_NEON
    for (; i + 64 <= n; i += 64) {
        uint8x16_t a0 = vld1q_u8(src + i), b0 = vld1q_u8(src + i + 1);
        uint8x16_t a1 = vld1q_u8(src + i + 16), b1 = vld1q_u8(src + i + 17);
        uint8x16_t a2 = vld1q_u8(src + i + 32), b2 = vld1q_u8(src + i + 33);
        uint8x16_t a3 = vld1q_u8(src + i + 48), b3 = vld1q_u8(src + i + 49);
        vst1q_u8(dst + i, vabdq_u8(a0, b0));
        vst1q_u8(dst + i + 16, vabdq_u8(a1, b1));
        vst1q_u8(dst + i + 32, vabdq_u8(a2, b2));
        vst1q_u8(dst + i + 48, vabdq_u8(a3, b3));
    }
    for (; i + 16 <= n; i += 16) vst1q_u8(dst + i, vabdq_u8(vld1q_u8(src + i), vld1q_u8(src + i + 1)));
#elif GB_AVX2
    for (; i + 64 <= n; i += 64) {
        __m256i a0 = gb_ld(src + i), b0 = gb_ld(src + i + 1);
        __m256i a1 = gb_ld(src + i + 32), b1 = gb_ld(src + i + 33);
        gb_st(dst + i, gb_abd8(a0, b0));
        gb_st(dst + i + 32, gb_abd8(a1, b1));
    }
    for (; i + 32 <= n; i += 32) gb_st(dst + i, gb_abd8(gb_ld(src + i), gb_ld(src + i + 1)));
#endif
    for (; i < n; i++) dst[i] = ad8(src[i], src[i + 1]);
}

// Two steps at once: dst[i] = | |s[i]-s[i+1]| - |s[i+1]-s[i+2]| | for 0 <= i < n.  Reads s[0..n+1].
static inline void abd8_out2(uint8_t* dst, const uint8_t* s, size_t n) {
    size_t i = 0;
#if GB_NEON
    for (; i + 16 <= n; i += 16) {
        uint8x16_t a = vld1q_u8(s + i), b = vld1q_u8(s + i + 1), c = vld1q_u8(s + i + 2);
        vst1q_u8(dst + i, vabdq_u8(vabdq_u8(a, b), vabdq_u8(b, c)));
    }
#elif GB_AVX2
    for (; i + 32 <= n; i += 32) {
        __m256i a = gb_ld(s + i), b = gb_ld(s + i + 1), c = gb_ld(s + i + 2);
        gb_st(dst + i, gb_abd8(gb_abd8(a, b), gb_abd8(b, c)));
    }
#endif
    for (; i < n; i++) dst[i] = ad8(ad8(s[i], s[i + 1]), ad8(s[i + 1], s[i + 2]));
}

// Two steps at once, in place: p[i] = | |p[i]-p[i+1]| - |p[i+1]-p[i+2]| | for 0 <= i < n.
// Reads p[0..n+1].
static inline void abd8_inplace2(uint8_t* p, size_t n) {
#if GB_NEON
    if (n >= 16) {
        uint8x16_t ta = vld1q_u8(p + n - 16), tb = vld1q_u8(p + n - 15), tc = vld1q_u8(p + n - 14);
        uint8x16_t tail = vabdq_u8(vabdq_u8(ta, tb), vabdq_u8(tb, tc));
        size_t i = 0;
        for (; i + 32 <= n; i += 32) {
            uint8x16_t a0 = vld1q_u8(p + i), b0 = vld1q_u8(p + i + 1), c0 = vld1q_u8(p + i + 2);
            uint8x16_t a1 = vld1q_u8(p + i + 16), b1 = vld1q_u8(p + i + 17), c1 = vld1q_u8(p + i + 18);
            vst1q_u8(p + i, vabdq_u8(vabdq_u8(a0, b0), vabdq_u8(b0, c0)));
            vst1q_u8(p + i + 16, vabdq_u8(vabdq_u8(a1, b1), vabdq_u8(b1, c1)));
        }
        for (; i + 16 <= n; i += 16) {
            uint8x16_t a = vld1q_u8(p + i), b = vld1q_u8(p + i + 1), c = vld1q_u8(p + i + 2);
            vst1q_u8(p + i, vabdq_u8(vabdq_u8(a, b), vabdq_u8(b, c)));
        }
        vst1q_u8(p + n - 16, tail);
        return;
    }
#elif GB_AVX2
    if (n >= 32) {
        __m256i ta = gb_ld(p + n - 32), tb = gb_ld(p + n - 31), tc = gb_ld(p + n - 30);
        __m256i tail = gb_abd8(gb_abd8(ta, tb), gb_abd8(tb, tc));
        size_t i = 0;
        for (; i + 64 <= n; i += 64) {
            __m256i a0 = gb_ld(p + i), b0 = gb_ld(p + i + 1), c0 = gb_ld(p + i + 2);
            __m256i a1 = gb_ld(p + i + 32), b1 = gb_ld(p + i + 33), c1 = gb_ld(p + i + 34);
            gb_st(p + i, gb_abd8(gb_abd8(a0, b0), gb_abd8(b0, c0)));
            gb_st(p + i + 32, gb_abd8(gb_abd8(a1, b1), gb_abd8(b1, c1)));
        }
        for (; i + 32 <= n; i += 32) {
            __m256i a = gb_ld(p + i), b = gb_ld(p + i + 1), c = gb_ld(p + i + 2);
            gb_st(p + i, gb_abd8(gb_abd8(a, b), gb_abd8(b, c)));
        }
        gb_st(p + n - 32, tail);
        return;
    }
#endif
    for (size_t i = 0; i < n; i++) p[i] = ad8(ad8(p[i], p[i + 1]), ad8(p[i + 1], p[i + 2]));
}

// p[i] = |p[i] - p[i+1]| for 0 <= i < n (reads p[0..n]); returns the maximum of the new values.
static inline uint16_t abd16_inplace_max(uint16_t* p, size_t n) {
#if GB_NEON
    if (n >= 8) {
        uint16x8_t tail = vabdq_u16(vld1q_u16(p + n - 8), vld1q_u16(p + n - 7));
        uint16x8_t m0 = tail, m1 = vdupq_n_u16(0);
        size_t i = 0;
        for (; i + 16 <= n; i += 16) {
            uint16x8_t a0 = vld1q_u16(p + i), b0 = vld1q_u16(p + i + 1);
            uint16x8_t a1 = vld1q_u16(p + i + 8), b1 = vld1q_u16(p + i + 9);
            uint16x8_t r0 = vabdq_u16(a0, b0), r1 = vabdq_u16(a1, b1);
            vst1q_u16(p + i, r0);
            vst1q_u16(p + i + 8, r1);
            m0 = vmaxq_u16(m0, r0);
            m1 = vmaxq_u16(m1, r1);
        }
        for (; i + 8 <= n; i += 8) {
            uint16x8_t r = vabdq_u16(vld1q_u16(p + i), vld1q_u16(p + i + 1));
            vst1q_u16(p + i, r);
            m0 = vmaxq_u16(m0, r);
        }
        vst1q_u16(p + n - 8, tail);
        return vmaxvq_u16(vmaxq_u16(m0, m1));
    }
#elif GB_AVX2
    if (n >= 16) {
        __m256i tail = gb_abd16(gb_ld(p + n - 16), gb_ld(p + n - 15));
        __m256i m0 = tail, m1 = _mm256_setzero_si256();
        size_t i = 0;
        for (; i + 32 <= n; i += 32) {
            __m256i a0 = gb_ld(p + i), b0 = gb_ld(p + i + 1);
            __m256i a1 = gb_ld(p + i + 16), b1 = gb_ld(p + i + 17);
            __m256i r0 = gb_abd16(a0, b0), r1 = gb_abd16(a1, b1);
            gb_st(p + i, r0);
            gb_st(p + i + 16, r1);
            m0 = _mm256_max_epu16(m0, r0);
            m1 = _mm256_max_epu16(m1, r1);
        }
        for (; i + 16 <= n; i += 16) {
            __m256i r = gb_abd16(gb_ld(p + i), gb_ld(p + i + 1));
            gb_st(p + i, r);
            m0 = _mm256_max_epu16(m0, r);
        }
        gb_st(p + n - 16, tail);
        return gb_hmax16(_mm256_max_epu16(m0, m1));
    }
#endif
    uint16_t m = 0;
    for (size_t i = 0; i < n; i++) {
        uint16_t v = ad16(p[i], p[i + 1]);
        p[i] = v;
        if (v > m) m = v;
    }
    return m;
}

// Append base+i for every i < n with p[i] >= 2.
static inline void scan_bad8(const uint8_t* p, size_t n, uint64_t base, std::vector<uint64_t>& out) {
    size_t i = 0;
#if GB_NEON
    const uint8x16_t one = vdupq_n_u8(1);
    for (; i + 16 <= n; i += 16) {
        uint8x16_t m = vcgtq_u8(vld1q_u8(p + i), one);
        uint64_t bits = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(m), 4)), 0);
        while (bits) {
            int b = __builtin_ctzll(bits) >> 2;
            out.push_back(base + i + (uint64_t)b);
            bits &= ~(0xFULL << (b * 4));
        }
    }
#elif GB_AVX2
    const __m256i fe = _mm256_set1_epi8((char)0xFE), z = _mm256_setzero_si256();
    for (; i + 32 <= n; i += 32) {
        uint32_t clean = (uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_and_si256(gb_ld(p + i), fe), z));
        uint32_t bits = ~clean;
        while (bits) {
            out.push_back(base + i + (uint64_t)__builtin_ctz(bits));
            bits &= bits - 1;
        }
    }
#endif
    for (; i < n; i++)
        if (p[i] >= 2) out.push_back(base + i);
}

// Sum of n bytes.
static inline uint64_t sum8(const uint8_t* p, size_t n) {
    uint64_t s = 0;
    size_t i = 0;
#if GB_NEON
    for (; i + 16 <= n; i += 16) s += vaddlvq_u8(vld1q_u8(p + i));
#elif GB_AVX2
    __m256i acc = _mm256_setzero_si256();
    const __m256i z = _mm256_setzero_si256();
    for (; i + 32 <= n; i += 32) acc = _mm256_add_epi64(acc, _mm256_sad_epu8(gb_ld(p + i), z));
    uint64_t t[4];
    gb_st(t, acc);
    s = t[0] + t[1] + t[2] + t[3];
#endif
    for (; i < n; i++) s += p[i];
    return s;
}

// Randomised comparison of every kernel with its scalar definition.  Returns the name of the
// first kernel that disagrees, or nullptr if all agree.
static inline const char* kernel_selftest(uint64_t seed, int rounds) {
    uint64_t x = seed * 0x9E3779B97F4A7C15ULL + 1;
    auto rng = [&]() {  // xorshift64*
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        return x * 0x2545F4914F6CDD1DULL;
    };
    const size_t N = 700;
    std::vector<uint8_t> a(N), b(N), c(N);
    std::vector<uint16_t> u(N), v(N);
    for (int t = 0; t < rounds; t++) {
        size_t n = (size_t)(rng() % 400);
        for (auto& e : a) e = (uint8_t)(rng() >> 32);
        b = a;
        c = a;
        abd8_inplace2(b.data(), n);
        for (size_t i = 0; i < n; i++) c[i] = ad8(ad8(a[i], a[i + 1]), ad8(a[i + 1], a[i + 2]));
        if (b != c) return "abd8_inplace2";
        std::fill(b.begin(), b.end(), 7);
        c = b;
        abd8_out(b.data(), a.data(), n);
        for (size_t i = 0; i < n; i++) c[i] = ad8(a[i], a[i + 1]);
        if (b != c) return "abd8_out";
        std::fill(b.begin(), b.end(), 7);
        c = b;
        abd8_out2(b.data(), a.data(), n);
        for (size_t i = 0; i < n; i++) c[i] = ad8(ad8(a[i], a[i + 1]), ad8(a[i + 1], a[i + 2]));
        if (b != c) return "abd8_out2";
        for (auto& e : u) e = (uint16_t)((rng() >> 32) % (t % 2 ? 65536 : 4));
        v = u;
        uint16_t m = abd16_inplace_max(v.data(), n), m2 = 0;
        for (size_t i = 0; i < n; i++) {
            uint16_t d = ad16(u[i], u[i + 1]);
            u[i] = d;
            if (d > m2) m2 = d;
        }
        if (u != v || m != m2) return "abd16_inplace_max";
        std::vector<uint64_t> o1, o2;
        for (auto& e : a) e = (uint8_t)((rng() >> 40) % 3 == 0 ? (rng() >> 32) : (rng() >> 32) % 2);
        scan_bad8(a.data(), n, 1000, o1);
        uint64_t s2 = 0;
        for (size_t i = 0; i < n; i++) {
            if (a[i] >= 2) o2.push_back(1000 + i);
            s2 += a[i];
        }
        if (o1 != o2) return "scan_bad8";
        if (sum8(a.data(), n) != s2) return "sum8";
    }
    return nullptr;
}
