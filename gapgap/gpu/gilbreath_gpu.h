// gilbreath_gpu.h -- device side of the GPU path of gilbreath.cpp (NVIDIA / CUDA).
//
// For one unit [lo,hi) the device produces what Worker::run_arrays() in gilbreath.cpp needs:
//
//   bitmap   CUDASieve's two big-sieve kernels cross off the composites of [lo', top) in a bitmap
//            (odd numbers only), lo' = lo rounded down to a multiple of 64, top far enough above
//            hi for the lookahead (entry point added by gpu/cudasieve-bitmap.patch, which also
//            adds a third kernel that keeps the largest primes in time-ordered buckets);
//   count    primes per 256-word block, and by two independent reductions the number of primes
//            in [lo,hi) and their sum mod 2^64;
//   gaps     g1[k-1] = (p_k - p_{k-1})/2 mod 256 for the k-th prime p_k >= lo of the bitmap, and
//            a list of the (few) gaps with (p_k - p_{k-1})/2 >= 256;
//   dense    rd[i] = row D of the difference triangle of the bytes g1[i .. i+D-1]  (D-1 steps of
//            |a-b| on bytes, exactly what the 8-bit SIMD code of the CPU path computes).
//
// The two byte arrays are then copied to the host.  Everything that decides the result is
// checked again there (see Worker::run_arrays in gilbreath.cpp).
//
// Measured on the GB10 (DGX Spark, unified memory): kernels that write to pinned, mapped host
// memory ("zero copy") are about 7 times slower than with device memory plus one copy at
// 55 GB/s, so device memory it is.
//
// This file is plain C++; only gilbreath_gpu.cu needs nvcc.  The resulting program links
// CUDASieve, which is GPL-3.0.

#pragma once

#include <cstdint>
#include <string>
#include <vector>

struct GpuExc {
    uint64_t idx;  // column: the gap between the stream's primes idx and idx+1
    uint32_t h;    // half of that gap, >= 256
};

struct GpuUnit {
    uint64_t lo = 0, hi = 0;
    uint64_t first = 0;       // q_0, the first prime >= lo
    uint64_t M = 0;           // primes in [lo,hi)                 (reduction over the bitmap)
    uint64_t psum = 0;        // their sum mod 2^64                (reduction over the bitmap)
    uint64_t nG = 0;          // gaps of the stream q_0 .. q_{M+kmax-1}:  g1[0 .. nG),  nG = M + kmax - 1
    uint64_t nD = 0;          // row D:  rd[0 .. nD),  nD = nG - (D-1)
    uint64_t lastPrime = 0;   // q_{nG}, read straight from the bitmap (for the host's cross-check)
    uint64_t nBitmap = 0;     // primes in the whole bitmap (the lookahead is nBitmap - M >= kmax)
    uint64_t rdSum = 0;       // sum of the bytes rd[0 .. nD) as they left the dense kernel
    std::vector<GpuExc> exc;  // the gaps of the stream with h >= 256, sorted by idx
    double t_sieve = 0, t_count = 0, t_extract = 0, t_verify = 0, t_dense = 0, t_copy = 0, t_total = 0;
};

class GpuPipe {
public:
    struct Config {
        int D = 128;                // dense rows (power of two)
        int kmax = 2112;            // lookahead in primes
        uint64_t minLo = 0;         // smallest lo that will be asked for (>= 2^40)
        uint64_t maxHi = 0;         // largest hi
        uint64_t maxSpan = 0;       // largest hi - lo
        int device = 0;
        uint32_t bigSieveKB = 4096; // CUDASieve's big sieve; 4096 measured best on the GB10
        bool verify = false;        // sieve every unit a second time with a big sieve twice as large
                                    // (other segment boundaries, other bucket states) and require
                                    // the same primes: equal counts in every block of 16384 numbers
                                    // and equal sum of the primes below hi
        bool lgBuckets = true;      // the sieving primes with 6p > one iteration in time-ordered
                                    // buckets instead of CUDASieve's scan of every prime in every
                                    // iteration: the same bitmap, the large primes 2.4 times (3e16)
                                    // to 3.3 times (1e17) cheaper on a GB10.  Not used by the
                                    // second sieve of `verify`, which thereby checks it.
        uint32_t smallPrimes = 8192; // with lgBuckets: how many of the sieving primes CUDASieve's
                                    // block sieve takes (1024..65536); the others below the bucket
                                    // primes get one thread each per iteration.  CUDASieve's own
                                    // 65536 costs an RTX A5500 a second per unit, a GB10 a tenth.
        bool asyncCopy = false;     // for a GPU with memory of its own: the host arrays from
                                    // hostAlloc() are page-locked, and the copy to the host that
                                    // rows() starts may run while the next unit is being sieved
    };

    // Returns nullptr and a message if the GPU cannot be set up for this configuration.
    static GpuPipe* create(const Config& c, std::string& err);
    ~GpuPipe();

    // Bytes the caller must provide for each of the two host arrays of a unit.
    size_t bufferBytes() const;

    // Computes unit [lo,hi) on the device and copies row 1 (bytes, h mod 256) to g1[0 .. nG) and
    // row D to rd[0 .. nD).  One call at a time.  On failure nothing in `out` may be used.
    bool compute(uint64_t lo, uint64_t hi, uint8_t* g1, uint8_t* rd, GpuUnit& out, std::string& err);

    // The same in three steps: sieve() crosses off and counts, rows() extracts the gaps, computes
    // row D and starts the copy to the host, landed() waits for that copy.  With asyncCopy the
    // sieve() of the next unit may be called before landed(), so that it overlaps the copy.  The
    // host arrays of a unit may be read, and rows() called for the next one, only after landed().
    bool sieve(uint64_t lo, uint64_t hi, GpuUnit& out, std::string& err);
    bool rows(uint8_t* g1, uint8_t* rd, GpuUnit& out, std::string& err);
    bool landed(GpuUnit& out, std::string& err);

    // One host array of bufferBytes() bytes: page-locked with asyncCopy, plain malloc otherwise.
    uint8_t* hostAlloc();
    void hostFree(uint8_t* h);

    static bool usable(uint64_t lo) { return lo >= (1ull << 40); }
    std::string describe() const;

private:
    GpuPipe() {}
    struct Impl;
    Impl* p = nullptr;
};
