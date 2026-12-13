// split_cpu.cpp -- see split_cpu.h.  The code is that of gpu/metal/gilbreath_metal.mm (validated
// there byte for byte against primesieve and the CPU kernels), without its Metal part.
#include "split_cpu.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <thread>

#include <primesieve.hpp>

#include "../../kernels.h"

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

namespace splitcpu {

namespace {

const uint8_t W30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
const uint8_t LOOKUP30[30] = {0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 0, 3, 0, 0, 0, 4, 0, 5, 0, 0, 0, 6, 0, 0, 0, 0, 0, 7};

// Index of the lowest set bit, 64 for 0 (the entry is then never used).
inline uint32_t ctz64(uint64_t x) { return x ? (uint32_t)__builtin_ctzll(x) : 64u; }

// Runs f(t, begin, end) on `threads` threads over [0, n), handed out in pieces of `chunk` on
// demand: cores differ in speed, equal shares would wait for the slowest.
template <class F>
void parallel(unsigned threads, uint64_t n, uint64_t chunk, F f) {
    if (threads < 1) threads = 1;
    std::atomic<uint64_t> next{0};
    std::vector<std::thread> th;
    for (unsigned t = 0; t < threads; t++)
        th.emplace_back([&, t]() {
            for (;;) {
                const uint64_t a = next.fetch_add(chunk);
                if (a >= n) break;
                f(t, a, std::min(n, a + chunk));
            }
        });
    for (auto& x : th) x.join();
}

}  // namespace

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

uint64_t isqrt64(uint64_t x) {
    uint64_t r = (uint64_t)std::sqrt((double)x);
    while (r > 0 && (r > 4294967295ull || r * r > x)) r--;
    while (r < 4294967295ull && (r + 1) * (r + 1) <= x) r++;
    return r;
}

void Cpu::init(uint64_t maxTop) {
    for (int r = 0; r < 30; r++) BIT30[r] = 8;
    for (int j = 0; j < 8; j++) BIT30[W30[j]] = (uint8_t)j;
    for (int v = 0; v < 256; v++) {
        unsigned s = 0;
        for (int j = 0; j < 8; j++)
            if (v >> j & 1) s += W30[j];
        wsum[v] = (uint8_t)s;  // at most 120
    }
    primes.clear();
    primesieve::generate_primes(38, isqrt64(maxTop - 1), &primes);
    if (const char* s = getenv("GILBREATH_SPLIT_CUTOFF")) cutoff = (uint32_t)atol(s);
    if (cutoff > primes.size()) cutoff = (uint32_t)primes.size();
    const unsigned hw = std::thread::hardware_concurrency();
    threads = hw > 6 ? hw - 4 : 2;
    if (const char* s = getenv("GILBREATH_SPLIT_THREADS")) threads = (unsigned)std::max(1L, atol(s));
    pre.resize(7 * 11 * 13 * 17 * 19);
    for (uint32_t a = 0; a < pre.size(); a++) {
        uint8_t m = 0;
        for (int j = 0; j < 8; j++) {
            const uint64_t v = 30ull * a + W30[j];
            if (v % 7 && v % 11 && v % 13 && v % 17 && v % 19) m |= (uint8_t)(1u << j);
        }
        pre[a] = m;
    }
}

void Cpu::init_state(uint32_t* next, uint16_t* away, uint64_t bottom, uint32_t cu, uint32_t nUsed, uint64_t span, uint32_t log2Span) const {
    parallel(4, nUsed - cu, 65536, [&](unsigned, uint64_t a, uint64_t b) {
        for (uint64_t x = a; x < b; x++) {
            const uint32_t i = cu + (uint32_t)x;
            uint64_t nn = 0;
            const uint64_t pr = primes[i];
            uint64_t q = bottom / pr;
            nn |= (q / 30) << 3;
            nn |= LOOKUP30[q % 30];
            while (pr * ((30 * (nn >> 3)) + W30[nn & 7]) < bottom) nn++;
            q = pr * ((30 * (nn >> 3)) + W30[nn & 7]) - bottom;
            away[i] = (uint16_t)(q >> log2Span);
            next[i] = (uint32_t)(((q & (span - 1)) << 3) + (nn & 7));
        }
    });
}

// The CPU's part for the bytes [b0, b1): the pattern of 7..19, then 23..37 and primes[0..cu),
// residue class by residue class (a multiple p*k with k = W30[i] mod 30 recurs every p bytes
// and always hits the same bit).
void Cpu::small_sieve(uint8_t* sv, uint64_t bottom, uint64_t b0, uint64_t b1, uint32_t cu) const {
    static const uint32_t four[4] = {23, 29, 31, 37};
    const size_t np = (size_t)cu + 4;
    std::vector<uint32_t> off(8 * np);
    std::vector<uint8_t> msk(8 * np);
    const uint64_t N0 = bottom + 30 * b0;
    for (size_t j = 0; j < np; j++) {
        const uint64_t p = j < 4 ? four[j] : primes[j - 4];
        const uint64_t k0 = (N0 + p - 1) / p;
        for (int i = 0; i < 8; i++) {
            const uint64_t k = k0 + ((W30[i] + 30 - k0 % 30) % 30);
            const uint64_t n = p * k;
            off[8 * j + i] = (uint32_t)((n - N0) / 30);
            msk[8 * j + i] = (uint8_t)~(1u << BIT30[n % 30]);
        }
    }
    const uint32_t S = 128 * 1024;  // segment: measured best on an M4 Max (64 and 512 KiB are slower)
    const uint32_t preLen = (uint32_t)pre.size();
    uint32_t a = (uint32_t)((bottom / 30 + b0) % preLen);
    for (uint64_t s = b0; s < b1; s += S) {
        const uint32_t len = (uint32_t)std::min<uint64_t>(S, b1 - s);
        uint8_t* seg = sv + s;
        for (uint32_t done = 0; done < len;) {
            const uint32_t c = std::min(len - done, preLen - a);
            memcpy(seg + done, pre.data() + a, c);
            done += c;
            a = (a + c) % preLen;
        }
        for (size_t j = 0; j < np; j++) {
            const uint32_t p = j < 4 ? four[j] : primes[j - 4];
            for (int i = 0; i < 8; i++) {
                uint32_t o = off[8 * j + i];
                const uint8_t m = msk[8 * j + i];
                if (len > 3 * p) {  // four hits per round: their addresses do not wait for each other
                    const uint32_t p2 = 2 * p, p3 = 3 * p, p4 = 4 * p, lim = len - p3;
                    for (; o < lim; o += p4) {
                        seg[o] &= m;
                        seg[o + p] &= m;
                        seg[o + p2] &= m;
                        seg[o + p3] &= m;
                    }
                }
                for (; o < len; o += p) seg[o] &= m;
                off[8 * j + i] = o - len;
            }
        }
    }
}


void Cpu::small_sieve_all(uint8_t* sv, uint64_t bottom, uint64_t nbytes, uint32_t cu) const {
    parallel(threads, nbytes, 4 * 1024 * 1024, [&](unsigned, uint64_t b0, uint64_t b1) { small_sieve(sv, bottom, b0, b1, cu); });
}

uint64_t Cpu::prime_at(const uint8_t* sv, const std::vector<uint64_t>& blkOff, uint64_t bottom, uint64_t nbytes, uint64_t k) const {
    const uint64_t nBlk = (nbytes + BLK - 1) / BLK;
    uint64_t b = (uint64_t)(std::upper_bound(blkOff.begin(), blkOff.begin() + nBlk, k) - blkOff.begin()) - 1;
    uint64_t left = k - blkOff[b];
    for (uint64_t i = b * BLK; i < nbytes; i++) {
        unsigned s = sv[i];
        const unsigned c = (unsigned)__builtin_popcount(s);
        if (left >= c) {
            left -= c;
            continue;
        }
        while (left--) s &= s - 1;
        return bottom + 30 * i + W30[__builtin_ctz(s)];
    }
    return 0;
}

void Cpu::merge_count(uint8_t* sv, const uint8_t* mask, uint64_t bottom, uint64_t nbytes, uint64_t lo, uint64_t hi,
                      std::vector<uint32_t>& blkCnt, std::vector<uint64_t>& blkOff, uint64_t& M, uint64_t& psum, uint64_t& total) const {
    const uint64_t nBlk = (nbytes + BLK - 1) / BLK;
    const uint64_t loRem = lo - bottom, hiByte = (hi - bottom) / 30, hiRem = (hi - bottom) % 30;
    std::vector<uint64_t> Mt(threads, 0), St(threads, 0);
#if defined(__aarch64__)
    static const uint8_t idx16[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    static const uint8_t wLo[16] = {0, 1, 7, 8, 11, 12, 18, 19, 13, 14, 20, 21, 24, 25, 31, 32};        // residues of bits 0..3
    static const uint8_t wHi[16] = {0, 17, 19, 36, 23, 40, 42, 59, 29, 46, 48, 65, 52, 69, 71, 88};     // residues of bits 4..7
#endif
    parallel(threads, nBlk, 256, [&](unsigned t, uint64_t ba, uint64_t bb) {
        uint64_t M = Mt[t], S = St[t];
#if defined(__aarch64__)
        const uint8x16_t vIdx = vld1q_u8(idx16), vLo = vld1q_u8(wLo), vHi = vld1q_u8(wHi), v15 = vdupq_n_u8(15);
#endif
        for (uint64_t b = ba; b < bb; b++) {
            const uint64_t i0 = b * BLK, i1 = std::min(nbytes, i0 + BLK);
            uint8_t* s = sv + i0;
            const uint8_t* m = mask + i0;
            const size_t len = (size_t)(i1 - i0);
#if defined(__aarch64__)
            if (b > 0 && i1 <= hiByte && len == BLK) {  // a whole block below hi: 16 bytes at a time
                uint32_t cnt = 0;
                for (size_t i = 0; i < BLK; i += 16) {
                    const uint8x16_t v = vbicq_u8(vld1q_u8(s + i), vld1q_u8(m + i));
                    vst1q_u8(s + i, v);
                    const uint8x16_t pc = vcntq_u8(v);
                    const uint64_t c = vaddlvq_u8(pc);
                    const uint64_t wi = (uint64_t)vaddlvq_u16(vmull_u8(vget_low_u8(pc), vget_low_u8(vIdx))) +
                                        (uint64_t)vaddlvq_u16(vmull_u8(vget_high_u8(pc), vget_high_u8(vIdx)));
                    const uint64_t ws = vaddlvq_u8(vaddq_u8(vqtbl1q_u8(vLo, vandq_u8(v, v15)), vqtbl1q_u8(vHi, vshrq_n_u8(v, 4))));
                    cnt += (uint32_t)c;
                    S += c * (bottom + 30 * (i0 + i)) + 30 * wi + ws;
                }
                M += cnt;
                blkCnt[b] = cnt;
                continue;
            }
#endif
            for (size_t i = 0; i < len; i++) s[i] &= (uint8_t)~m[i];
            if (b == 0)  // numbers below lo are not part of the unit
                for (int j = 0; j < 8; j++)
                    if (W30[j] < loRem) s[0] &= (uint8_t)~(1u << j);
            uint32_t cnt = 0;
            for (size_t i = 0; i < len; i++) {
                const unsigned v = s[i];
                const unsigned pc = (unsigned)__builtin_popcount(v);
                cnt += pc;
                const uint64_t ib = i0 + i;
                if (ib < hiByte) {  // primes below hi: count and sum
                    M += pc;
                    S += (uint64_t)pc * (bottom + 30 * ib) + wsum[v];
                } else if (ib == hiByte) {
                    for (int j = 0; j < 8; j++)
                        if ((v >> j & 1) && W30[j] < hiRem) {
                            M++;
                            S += bottom + 30 * ib + W30[j];
                        }
                }
            }
            blkCnt[b] = cnt;
        }
        Mt[t] = M;
        St[t] = S;
    });
    total = 0;
    for (uint64_t b = 0; b < nBlk; b++) {
        blkOff[b] = total;
        total += blkCnt[b];
    }
    M = 0;
    psum = 0;
    for (unsigned t = 0; t < threads; t++) {
        M += Mt[t];
        psum += St[t];
    }
}

bool Cpu::make_rows(const uint8_t* sv, const std::vector<uint64_t>& blkOff, int D, uint64_t bottom, uint64_t nbytes, uint64_t nG, uint64_t nD,
                    uint8_t* g1, uint8_t* rd, std::vector<GpuExc>& excOut, uint64_t& rdSumOut, double& tExtract, double& tDense,
                    std::string& err) const {
    const double t2 = now();
    excOut.clear();
    rdSumOut = 0;

    // gaps: thread by thread over the blocks up to the one that holds q_nG
    const uint64_t nBlkAll = (nbytes + BLK - 1) / BLK;
    const uint64_t lastBlk = (uint64_t)(std::upper_bound(blkOff.begin(), blkOff.begin() + nBlkAll, nG) - blkOff.begin()) - 1;
    const uint64_t XC = 256;  // blocks per piece
    std::vector<std::vector<GpuExc>> excT((size_t)((lastBlk + 1 + XC - 1) / XC));
    std::vector<int> bad(excT.size(), 0);
    parallel(threads, lastBlk + 1, XC, [&](unsigned, uint64_t ba, uint64_t bb) {
        const size_t t = (size_t)(ba / XC);
        uint64_t k = blkOff[ba];  // index of the first prime of this piece
        uint64_t prev = 0;
        if (k > 0) {  // the prime before this piece
            uint64_t i = ba * BLK;
            while (i > 0 && sv[i - 1] == 0) i--;
            if (i == 0) {
                bad[t] = 1;  // the block offsets say there is one
                return;
            }
            prev = bottom + 30 * (i - 1) + W30[31 - __builtin_clz((unsigned)sv[i - 1])];
        }
        // Block by block: first the primes as offsets from the block's first number (eight bytes
        // of the sieve at a time, four bits per round whether they are there or not, so that the
        // branches are few and predictable), then their gaps in one plain loop.
        std::vector<uint32_t> pos((size_t)BLK * 8 + 8);
        for (uint64_t b = ba; b < bb; b++) {
            const uint64_t i0 = b * BLK;
            const size_t len = (size_t)(std::min(nbytes, i0 + BLK) - i0);
            uint32_t* o = pos.data();
            for (size_t w = 0; w < len; w += 8) {
                uint64_t x;
                memcpy(&x, sv + i0 + w, 8);  // sv has slack behind nbytes
                if (w + 8 > len) x &= (1ull << (8 * (len - w))) - 1;
                uint32_t* const oe = o + __builtin_popcountll(x);
                const uint32_t nb = (uint32_t)(30 * w);
                do {
                    for (int r = 0; r < 4; r++) {
                        const uint32_t tz = ctz64(x);  // 64 when x is 0: the entry is then never used
                        o[r] = nb + 30 * (tz >> 3) + W30[tz & 7];
                        x &= x - 1;
                    }
                    o += 4;
                } while (o < oe);
                o = oe;
            }
            const size_t cnt = (size_t)(o - pos.data());
            if (!cnt) continue;
            const uint64_t base = bottom + 30 * i0;
            if (k >= 1) {  // the gap that ends at the block's first prime
                if (k > nG) return;
                const uint64_t h = (base + pos[0] - prev) >> 1;
                g1[k - 1] = (uint8_t)h;
                if (h >= 256) {
                    if (h > 65535) {
                        bad[t] = 2;
                        return;
                    }
                    excT[t].push_back(GpuExc{k - 1, (uint32_t)h});
                }
            }
            k++;  // now the index of the block's second prime; the gaps inside the block follow
            size_t m = cnt - 1;
            bool last = false;
            if (k > nG) {
                m = 0;
                last = true;
            } else if (m > nG - k + 1) {
                m = (size_t)(nG - k + 1);
                last = true;
            }
            uint8_t* dst = g1 + (k - 1);
            uint32_t big = 0;
            for (size_t j = 0; j < m; j++) {
                const uint32_t h = (pos[j + 1] - pos[j]) >> 1;
                dst[j] = (uint8_t)h;
                big |= h;
            }
            if (big >= 256)
                for (size_t j = 0; j < m; j++) {
                    const uint32_t h = (pos[j + 1] - pos[j]) >> 1;
                    if (h >= 256) excT[t].push_back(GpuExc{k - 1 + j, h});
                }
            if (last) return;
            k += m;
            prev = base + pos[cnt - 1];
        }
    });
    for (size_t t = 0; t < excT.size(); t++) {
        if (bad[t]) {
            err = bad[t] == 2 ? "a prime gap of 131072 or more" : "gap extraction: no prime before a block";
            return false;
        }
        excOut.insert(excOut.end(), excT[t].begin(), excT[t].end());
    }
    const double t3 = now();

    // row D, tile by tile, with the kernels of the CPU path
    const uint64_t T = 8192;
    std::vector<uint64_t> sums(threads, 0);
    parallel(threads, nD, 64 * T, [&](unsigned t, uint64_t xa, uint64_t xb) {
        std::vector<uint8_t> tb(T + (size_t)D + 64);
        uint64_t S = sums[t];
        for (uint64_t x = xa; x < xb; x += T) {
            const size_t n = (size_t)std::min<uint64_t>(T, xb - x);
            const uint8_t* g = g1 + x;
            uint8_t* dst = rd + x;
            if (D >= 4) {
                abd8_out(tb.data(), g, n + (size_t)D - 2);
                for (int r = 2; r + 2 <= D - 2; r += 2) abd8_inplace2(tb.data(), n + (size_t)(D - r - 2));
                abd8_out2(dst, tb.data(), n);
            } else {
                for (size_t i = 0; i < n; i++) dst[i] = ad8(g[i], g[i + 1]);
            }
            S += sum8(dst, n);
        }
        sums[t] = S;
    });
    for (unsigned t = 0; t < threads; t++) rdSumOut += sums[t];
    const double t4 = now();
    tExtract = t3 - t2;
    tDense = t4 - t3;
    return true;
}

}  // namespace splitcpu
