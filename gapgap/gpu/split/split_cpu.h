// split_cpu.h -- the CPU side of the split sieve: everything except the GPU's kernel for the
// large primes.  Used by gilbreath_split.cu (CUDA); gpu/metal/gilbreath_metal.mm has the same
// code in one file with its Metal part.  See there for what the split is and why.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "../gilbreath_gpu.h"

namespace splitcpu {

const uint64_t MARGIN = 1ull << 22;  // numbers sieved beyond hi at least (the lookahead needs kmax primes)
const uint32_t BLK = 4096;           // bytes per counting block

double now();
uint64_t isqrt64(uint64_t x);

struct Cpu {
    std::vector<uint32_t> primes;  // every prime in (37, sqrt(maxTop - 1)]
    std::vector<uint8_t> pre;      // survivors of 7, 11, 13, 17, 19, period 323323 bytes
    uint32_t cutoff = 4096;        // the CPU takes primes[0 .. cutoff) (and 23..37); the GPU the rest
    unsigned threads = 8;          // helper threads
    uint8_t BIT30[30];
    uint8_t wsum[256];             // sum of the residues of the set bits of a byte

    // GILBREATH_SPLIT_THREADS / GILBREATH_SPLIT_CUTOFF override the defaults.
    void init(uint64_t maxTop);
    // Where every large prime [cu, nUsed) first hits at or above bottom (CUDASieve's getNextMult30).
    void init_state(uint32_t* next, uint16_t* away, uint64_t bottom, uint32_t cu, uint32_t nUsed, uint64_t span, uint32_t log2Span) const;
    // The CPU's sieve of the bytes [0, nbytes): one byte per 30 numbers from bottom, bit set = survivor.
    void small_sieve_all(uint8_t* sv, uint64_t bottom, uint64_t nbytes, uint32_t cu) const;
    // sv &= ~mask; numbers below lo are cleared; primes per block, offsets, and the count and sum
    // of the primes in [lo, hi), and the number of primes in all of sv.
    void merge_count(uint8_t* sv, const uint8_t* mask, uint64_t bottom, uint64_t nbytes, uint64_t lo, uint64_t hi,
                     std::vector<uint32_t>& blkCnt, std::vector<uint64_t>& blkOff, uint64_t& M, uint64_t& psum, uint64_t& total) const;
    // The prime with index k (0-based) among the primes of sv.
    uint64_t prime_at(const uint8_t* sv, const std::vector<uint64_t>& blkOff, uint64_t bottom, uint64_t nbytes, uint64_t k) const;
    // The row of half-gaps of the stream q_0 .. q_nG and row D of it, into the host arrays.
    bool make_rows(const uint8_t* sv, const std::vector<uint64_t>& blkOff, int D, uint64_t bottom, uint64_t nbytes, uint64_t nG, uint64_t nD,
                   uint8_t* g1, uint8_t* rd, std::vector<GpuExc>& excOut, uint64_t& rdSumOut, double& tExtract, double& tDense,
                   std::string& err) const;

private:
    void small_sieve(uint8_t* sv, uint64_t bottom, uint64_t b0, uint64_t b1, uint32_t cu) const;
};

}  // namespace splitcpu
