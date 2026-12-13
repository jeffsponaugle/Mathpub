// gilbreath.cpp -- verification of the Proth-Gilbreath conjecture by Odlyzko's method.
//
// Notation (Odlyzko, Math. Comp. 61 (1993) 373-380):
//     d_0(n) = p_n (the n-th prime),   d_{k+1}(n) = |d_k(n) - d_k(n+1)|.
// Conjecture: d_k(1) = 1 for all k >= 1.
//
// For k >= 1, n >= 2 every d_k(n) is even, so we work with H_k[n] = d_k(n)/2 and call an entry
// "bad" when H >= 2 (i.e. d > 2).  Two elementary facts drive everything:
//
//   (L1) H_{k+1}[n] <= max(H_k[n], H_k[n+1]).  Hence if row k is clean (no bad entry) on the
//        columns [a,b], then row k+j is clean on [a, b-j]; and a bad entry of row k+1 at column n
//        always has a bad parent in row k at column n or n+1.
//   (L2) If d_K(1) = 1 and row K is clean on the columns 2..N, then d_k(1) = 1 for
//        K <= k <= K+N-1.
//
// So it suffices to prove that some fixed row K is clean on all columns 2..pi(X).  This program
// does that for consecutive "units" [lo,hi) of the number line.  A unit owns the columns n with
// lo <= p_n < hi and proves, for a fixed KMAX, that every owned column is clean in all rows
// G_u..KMAX, where G_u-1 =: lastbad is the last row with a bad owned entry (reported per unit).
// Entry (r,n) depends only on the gaps n..n+r-1, so a unit needs KMAX primes of lookahead and no
// lookbehind, and units are completely independent of each other.
//
// Per unit the work is done in two phases:
//
//   dense   rows 2..D are computed for every column with 8-bit SIMD (D = 128 by default).  After
//           that only ~1% of the entries are still bad.
//   sparse  the surviving bad entries are followed in exact 16-bit windows.  A bad entry at
//           (R,q) can only have bad descendants at (R+j, [q-j, q]), and those depend on row D
//           only through the columns [q-j, q+(R+j-D)].  For the levels R_0 = D < R_1 < ... = KMAX
//           each surviving cluster is re-simulated from row D on exactly that window, until the
//           whole window is clean (L1 then says it stays clean).
//
// Gaps >= 512 do not fit a byte.  They are kept in an exception list; the part of row D they
// influence is recomputed exactly in 16 bits and patched in (values >= 256 there are again kept
// in an exception list that the sparse windows consult).
//
// Self-checks that run always: (i) the dense kernel is verified on every single entry of row D
// through the identity H_D[i] = H_1[i] + ... + H_1[i+D-1] (mod 2), valid because D is a power of
// two; (ii) wherever the 16-bit path recomputes entries the 8-bit path also knows, they must
// agree; (iii) every cluster handed from one level to the next must reappear when re-simulated.
// The prime counts per unit are logged so they can be compared against pi(x) (see `report`).
//
// Build:  make            (needs libprimesieve: `brew install primesieve` / `apt install libprimesieve-dev`)

#include <primesieve.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <condition_variable>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <deque>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <glob.h>
#include <unistd.h>
#if defined(__APPLE__)
#include <sys/sysctl.h>
#endif

#include "kernels.h"

// The GPU path (run --gpu, unit --gpu) exists only in the build made by gpu/Makefile.
#ifdef GILBREATH_GPU
#include "gpu/gilbreath_gpu.h"
#endif

typedef std::chrono::steady_clock Clock;
static double secs_since(Clock::time_point t0) {
    return std::chrono::duration<double>(Clock::now() - t0).count();
}

// =============================================================================================
// Parameters and per-unit result
// =============================================================================================

struct Params {
    int D = 128;                                               // dense rows (power of two >= 4)
    std::vector<int> levels = {128, 192, 320, 576, 1088, 2112}; // R_0 = D < R_1 < ... = KMAX
    uint32_t block = 1u << 17;                                 // new row-D columns per pipeline step
    uint32_t tile = 8192;                                      // dense tile (fits L1)
    uint32_t exc1 = 256;                                       // row-1 values >= exc1 are exceptions
    uint32_t excD = 256;                                       // row-D values >= excD are exceptions
    int kmax() const { return levels.back(); }
};

static const int MAXLEV = 16;

struct UnitResult {
    uint64_t lo = 0, hi = 0;
    uint64_t nprimes = 0;        // primes p with lo <= p < hi
    uint64_t first = 0, last = 0;
    uint32_t maxgap = 0;         // largest p_{n+1}-p_n with lo <= p_n < hi
    uint64_t maxgap_p = 0;       // ... and its p_n
    uint32_t lastbad = 0;        // last row k <= KMAX in which an owned column has d_k > 2; exact
                                 // if >= D, and 0 means "some row < D"
    uint64_t lastbad_p = 0;      // a prime shortly before the column where that happens
    bool ok = true;              // owned columns are clean in rows lastbad+1 .. KMAX
    bool error = false;          // internal consistency check failed, or interrupted
    std::string errmsg;
    // Fingerprints over the owned primes / columns only, so they add up over any partition into
    // units and can be compared between runs, parameter choices and implementations:
    uint64_t psum = 0;           // sum of the owned primes (mod 2^64)
    uint64_t sumD = 0;           // sum of the exact row-D values H_D = d_D/2
    uint64_t n_badD = 0;         // number of row-D entries with d_D > 2
    uint64_t n_exc1 = 0;         // number of gaps >= 2*exc1
    uint64_t n_excD = 0;         // number of row-D values >= excD found by the 16-bit patch
    uint64_t nwin[MAXLEV] = {0}, work[MAXLEV] = {0}, surv[MAXLEV] = {0};
    double secs = 0, t_fill = 0, t_dense = 0, t_sparse = 0;
};

struct Exc {
    uint64_t idx;
    uint32_t val;
};
struct Anchor {
    uint64_t idx;
    uint64_t prime;
};

static size_t exc_lower(const std::vector<Exc>& v, uint64_t idx) {
    return (size_t)(std::lower_bound(v.begin(), v.end(), idx,
                                     [](const Exc& e, uint64_t x) { return e.idx < x; }) -
                    v.begin());
}

// =============================================================================================
// Worker: processes one unit [lo,hi) as a stream.
//
// Local column i <-> the i-th prime q_i >= max(lo,3).  Row 1 is h[i] = (q_{i+1}-q_i)/2.
// M = number of owned primes (q_i < hi); the stream is q_0 .. q_{M+KMAX-1}, so that row r exists
// on [0, M+KMAX-r) and contains all owned columns for every r <= KMAX.
//
// Buffers slide along the stream:
//   g1   row 1 (bytes) for [g1_base, g1_end)     exceptions (h >= exc1) in exc1v, stored mod exc1
//   rd   row D (bytes) for [d_base,  d_end)      exceptions (v >= excD) in excDv, stored as 255
//   sparse_pos   every bad row-D column < sparse_pos has been followed to extinction
// =============================================================================================

// A whole unit whose rows 1 and D were computed elsewhere (the GPU path, see gpu/), for
// Worker::run_arrays.  The stream is q_0 .. q_{M+KMAX-1} with q_0 the first prime >= max(lo,3),
// exactly as in the streaming mode.
struct ArrayUnit {
    uint64_t lo = 0, hi = 0;
    uint64_t first = 0;           // q_0
    uint64_t M = 0;               // number of q_i < hi, as counted by whoever made the arrays
    uint64_t psum = 0;            // sum of those q_i mod 2^64, likewise
    uint64_t lastStream = 0;      // q_{M+KMAX-1}, likewise
    uint64_t rdSum = 0;           // sum of the bytes of rd as they were computed
    const uint8_t* g1 = nullptr;  // row 1: (q_{i+1}-q_i)/2 mod 256 for 0 <= i < M+KMAX-1
    uint8_t* rd = nullptr;        // row D of those bytes in 8-bit arithmetic for 0 <= i < M+KMAX-D;
                                  // patched in place
    std::vector<Exc> exc;         // every i with (q_{i+1}-q_i)/2 >= 256, with that value, sorted by i
};

class Worker {
public:
    explicit Worker(const Params& p);
    UnitResult run(uint64_t lo, uint64_t hi, const std::atomic<bool>* stop = nullptr,
                   const std::atomic<bool>* pause = nullptr);
    UnitResult run_arrays(const ArrayUnit& U, const std::atomic<bool>* stop = nullptr);

private:
    void fill(primesieve::iterator& it);
    void dense(uint64_t x, uint64_t y);
    void dense_tile(const uint8_t* src, uint8_t* dst, size_t n);
    uint64_t col_prime(uint64_t col) const;
    bool parity(uint64_t x, uint64_t y) const;
    void patch(uint64_t x, uint64_t y);
    void sparse(uint64_t c0, uint64_t c1);
    void level(size_t lev);
    void slide();
    uint64_t anchor_prime(uint64_t col) const;
    void fail(const char* msg);

    Params P;
    int D, LA, Kx;
    uint64_t Lm, Rm;
    size_t cap1, capD;
    std::vector<uint8_t> g1, rd, tilebuf;
    uint8_t* g1p = nullptr;  // rows 1 and D are read and written through these: the sliding
    uint8_t* rdp = nullptr;  // buffers g1/rd while streaming, the caller's arrays in run_arrays
    bool arrayMode = false;
    std::vector<uint16_t> w;
    std::vector<Exc> exc1v, excDv;
    std::vector<Anchor> anchors;
    std::vector<uint64_t> S, S2;
    uint64_t g1_base = 0, g1_end = 0, d_base = 0, d_end = 0, sparse_pos = 0;
    bool M_known = false, stream_done = false, failK = false;
    uint64_t M = 0, A1 = 0, nConsumed = 0, prev = 0;
    size_t bpos = 0;
    UnitResult* res = nullptr;
};

Worker::Worker(const Params& p) : P(p) {
    D = P.D;
    LA = D - 1;
    Kx = P.kmax();
    Lm = Rm = (uint64_t)(Kx - D);
    cap1 = 3 * (size_t)LA + P.block;
    capD = (size_t)Lm + (size_t)Rm + P.block + 3 * (size_t)LA;
    g1.assign(cap1 + 256, 0);
    rd.assign(capD + 256, 0);
    tilebuf.assign((size_t)P.tile + (size_t)D + 256, 0);
    w.assign(std::max(cap1, capD) + 256, 0);
    g1p = g1.data();
    rdp = rd.data();
}

void Worker::fail(const char* msg) {
    if (!res->error) {
        res->error = true;
        res->errmsg = msg;
    }
}

uint64_t Worker::anchor_prime(uint64_t col) const {
    auto it = std::upper_bound(anchors.begin(), anchors.end(), col,
                               [](uint64_t c, const Anchor& a) { return c < a.idx; });
    if (it == anchors.begin()) return 0;
    return (it - 1)->prime;
}

UnitResult Worker::run(uint64_t lo, uint64_t hi, const std::atomic<bool>* stop, const std::atomic<bool>* pause) {
    UnitResult R;
    res = &R;
    R.lo = lo;
    R.hi = hi;
    Clock::time_point t0 = Clock::now();
    g1p = g1.data();
    rdp = rd.data();
    arrayMode = false;
    g1_base = g1_end = d_base = d_end = sparse_pos = 0;
    exc1v.clear();
    excDv.clear();
    anchors.clear();
    M_known = stream_done = failK = false;
    M = A1 = 0;

    // Column 1 (the prime 2) is the special odd column; it is handled by the head check.
    if (lo <= 2 && hi > 2) {
        R.nprimes = 1;
        R.first = R.last = 2;
        R.psum = 2;
    }
    uint64_t start = std::max<uint64_t>(lo, 3);
    uint64_t hint = hi + 1000000 < hi ? UINT64_MAX : hi + 1000000;
    primesieve::iterator it(start, hint);
    it.generate_next_primes();
    prev = it.primes_[0];
    bpos = 1;
    nConsumed = 1;
    if (prev >= hi) {  // no odd prime in [lo,hi)
        R.secs = secs_since(t0);
        return R;
    }
    if (R.nprimes == 0) R.first = prev;
    R.last = prev;
    R.nprimes++;
    R.psum += prev;
    anchors.push_back({0, prev});

    for (;;) {
        while (pause && pause->load(std::memory_order_relaxed) && !(stop && stop->load(std::memory_order_relaxed)))
            std::this_thread::sleep_for(std::chrono::milliseconds(200));
        if (stop && stop->load(std::memory_order_relaxed)) {
            fail("interrupted");
            break;
        }
        Clock::time_point ta = Clock::now();
        fill(it);
        Clock::time_point tb = Clock::now();
        // Row D can be finalised up to y.  While streaming we stay 2*LA behind the gaps so that
        // every exception that influences [d_end,y) has its whole 16-bit window available.
        uint64_t y;
        if (stream_done) y = g1_end > (uint64_t)LA ? g1_end - LA : 0;
        else y = g1_end > g1_base + 2 * (uint64_t)LA ? g1_end - 2 * (uint64_t)LA : 0;
        if (y > d_end) {
            if (y - d_base > capD) {
                fail("row-D buffer overflow");
                break;
            }
            dense(d_end, y);
            if (!parity(d_end, y)) fail("parity check of the dense phase failed");
            patch(d_end, y);
            {   // fingerprint of the finished row D on the owned columns
                uint64_t ye = std::min(y, M_known ? M : UINT64_MAX);
                if (ye > d_end) {
                    R.sumD += sum8(rdp + (d_end - d_base), (size_t)(ye - d_end));
                    for (size_t j = exc_lower(excDv, d_end); j < excDv.size() && excDv[j].idx < ye; j++)
                        R.sumD += (uint64_t)((int64_t)excDv[j].val - 255);  // stored as 255
                }
            }
            d_end = y;
        }
        Clock::time_point tc = Clock::now();
        uint64_t c1 = stream_done ? d_end : (d_end > Rm ? d_end - Rm : 0);
        if (c1 > sparse_pos) {
            sparse(sparse_pos, c1);
            sparse_pos = c1;
        }
        Clock::time_point td = Clock::now();
        R.t_fill += std::chrono::duration<double>(tb - ta).count();
        R.t_dense += std::chrono::duration<double>(tc - tb).count();
        R.t_sparse += std::chrono::duration<double>(td - tc).count();
        if (stream_done || R.error) break;
        slide();
    }
    R.ok = !failK && !R.error;
    R.secs = secs_since(t0);
    return R;
}

// Append gaps to g1 until it is full or the stream (M + KMAX primes) is complete.
void Worker::fill(primesieve::iterator& it) {
    const uint64_t hi = res->hi;
    while (!stream_done && g1_end - g1_base < cap1) {
        if (bpos >= it.size_) {
            it.generate_next_primes();
            bpos = 0;
        }
        const uint64_t* pp = it.primes_ + bpos;
        size_t take = std::min<size_t>(it.size_ - bpos, cap1 - (size_t)(g1_end - g1_base));
        uint8_t* out = g1p + (g1_end - g1_base);
        if (!M_known && pp[take - 1] < hi) {
            // Fast path: the whole batch is owned.
            anchors.push_back({nConsumed, pp[0]});
            uint64_t g0 = pp[0] - prev, mx = g0, ps = pp[0];
            out[0] = (uint8_t)(g0 >> 1);
            for (size_t i = 1; i < take; i++) {
                uint64_t g = pp[i] - pp[i - 1];
                mx = g > mx ? g : mx;
                ps += pp[i];
                out[i] = (uint8_t)(g >> 1);
            }
            res->psum += ps;
            if (mx > res->maxgap || (mx >> 1) >= P.exc1) {
                uint64_t pr = prev;
                for (size_t i = 0; i < take; i++) {
                    uint64_t g = pp[i] - pr, h = g >> 1;
                    if (g > res->maxgap) {
                        res->maxgap = (uint32_t)g;
                        res->maxgap_p = pr;
                    }
                    if (h >= P.exc1) {
                        if (h > 65535) fail("prime gap too large for 16-bit arithmetic");
                        exc1v.push_back({g1_end + i, (uint32_t)h});
                        res->n_exc1++;
                        out[i] = (uint8_t)(h % P.exc1);
                    }
                    pr = pp[i];
                }
            }
            prev = pp[take - 1];
            g1_end += take;
            nConsumed += take;
            bpos += take;
            res->nprimes += take;
            res->last = prev;
        } else {
            // Slow path around the end of the unit.
            for (size_t i = 0; i < take; i++) {
                uint64_t q = pp[i];
                bpos++;
                if (!M_known && q >= hi) {
                    M_known = true;
                    M = nConsumed;
                    A1 = M + (uint64_t)Kx - 1;
                }
                if (!M_known) {
                    res->nprimes++;
                    res->last = q;
                    res->psum += q;
                }
                uint64_t g = q - prev, h = g >> 1;
                bool owned = !M_known || g1_end < M;  // gap g1_end starts at prime q_{g1_end}
                if (owned && g > res->maxgap) {
                    res->maxgap = (uint32_t)g;
                    res->maxgap_p = prev;
                }
                uint8_t b = (uint8_t)h;
                if (h >= P.exc1) {
                    if (h > 65535) fail("prime gap too large for 16-bit arithmetic");
                    exc1v.push_back({g1_end, (uint32_t)h});
                    if (owned) res->n_exc1++;
                    b = (uint8_t)(h % P.exc1);
                }
                out[i] = b;
                prev = q;
                g1_end++;
                nConsumed++;
                if (M_known && g1_end == A1) {
                    stream_done = true;
                    break;
                }
            }
        }
    }
}

// Row D on [x,y) from row 1 on [x, y+LA), tile by tile (D-1 steps each).
void Worker::dense(uint64_t x, uint64_t y) {
    const size_t T = P.tile;
    for (uint64_t t0 = x; t0 < y; t0 += T) {
        size_t n = (size_t)std::min<uint64_t>(T, y - t0);
        dense_tile(g1p + (t0 - g1_base), rdp + (t0 - d_base), n);
    }
}

// Row D on n <= tile columns: dst[0..n) from row 1 src[0 .. n+D-2].
void Worker::dense_tile(const uint8_t* src, uint8_t* dst, size_t n) {
    uint8_t* tb = tilebuf.data();
    abd8_out(tb, src, n + (size_t)D - 2);                                         // row 2
    for (int r = 2; r + 2 <= D - 2; r += 2) abd8_inplace2(tb, n + (size_t)(D - r - 2));  // -> row D-2
    abd8_out2(dst, tb, n);                                                        // row D
}

// H_D[i] = XOR_{j<D} H_1[i+j] (mod 2) because all binomials C(D-1,j) are odd.  Checked once
// directly at x and then through H_D[i]^H_D[i+1] = H_1[i]^H_1[i+D] for every i in [x,y-1).
// (This is an identity of the byte arithmetic, so exceptions need no special treatment.)
bool Worker::parity(uint64_t x, uint64_t y) const {
    const uint8_t* g = g1p + (x - g1_base);
    const uint8_t* r = rdp + (x - d_base);
    size_t n = (size_t)(y - x);
    uint8_t a = 0;
    for (int j = 0; j < D; j++) a ^= g[j];
    if ((a ^ r[0]) & 1) return false;
    uint8_t acc = 0;
    for (size_t i = 0; i + 1 < n; i++) acc |= (uint8_t)(r[i] ^ r[i + 1] ^ g[i] ^ g[i + D]);
    return (acc & 1) == 0;
}

// Row-1 exception at column n makes the byte arithmetic wrong on row D columns [n-LA, n].
// Recompute those exactly in 16 bits from row 1 and patch them into rd / excDv.
void Worker::patch(uint64_t x, uint64_t y) {
    if (exc1v.empty()) return;
    size_t a = exc_lower(exc1v, x), b = exc_lower(exc1v, y + (uint64_t)LA);
    size_t k = a;
    while (k < b) {
        uint64_t nf = exc1v[k].idx, nl = nf;
        k++;
        while (k < b && exc1v[k].idx - nl <= 2 * (uint64_t)LA) nl = exc1v[k++].idx;
        uint64_t wa = nf > g1_base + (uint64_t)LA ? nf - LA : g1_base;
        uint64_t wb = std::min<uint64_t>(nl + LA, g1_end - 1);  // inclusive
        size_t wn = (size_t)(wb - wa + 1);
        if (wn + 8 > w.size()) {  // only possible in array mode, where a window is not bounded by the buffer
            fail("chain of gaps >= 512 too long for the 16-bit window");
            return;
        }
        const uint8_t* src = g1p + (wa - g1_base);
        uint16_t* ww = w.data();
        for (size_t i = 0; i < wn; i++) ww[i] = src[i];
        for (size_t j = exc_lower(exc1v, wa); j < exc1v.size() && exc1v[j].idx <= wb; j++)
            ww[exc1v[j].idx - wa] = (uint16_t)exc1v[j].val;
        if (wn <= (size_t)LA) continue;  // no row-D column inside (cannot happen, see run())
        for (int s = 1; s <= LA; s++) abd16_inplace_max(ww, wn - (size_t)s);
        uint64_t dlast = wa + (wn - LA) - 1;  // exact row D on [wa, dlast]
        uint64_t p0 = std::max(wa, x), p1 = std::min(std::min(nl, y - 1), dlast);
        for (uint64_t m = p0; m <= p1 && p1 != UINT64_MAX; m++) {
            uint16_t v = ww[m - wa];
            if (v >= P.excD) {
                excDv.push_back({m, v});
                if (!M_known || m < M) res->n_excD++;
                rdp[m - d_base] = 255;
            } else {
                rdp[m - d_base] = (uint8_t)v;
            }
        }
        // Columns right of the last exception are untouched by it: both paths must agree.
        for (uint64_t m = std::max(nl + 1, x); m <= std::min(y - 1, dlast); m++)
            if (rdp[m - d_base] != ww[m - wa]) fail("8-bit and 16-bit row D disagree");
    }
}

// Follow every bad row-D column in [c0,c1) until its descendants are extinct (or reach KMAX).
void Worker::sparse(uint64_t c0, uint64_t c1) {
    S.clear();
    scan_bad8(rdp + (c0 - d_base), (size_t)(c1 - c0), c0, S);
    if (S.empty()) return;
    const uint64_t Mclip = M_known ? M : UINT64_MAX;
    res->n_badD += (uint64_t)(std::lower_bound(S.begin(), S.end(), Mclip) - S.begin());
    if (S.front() < Mclip && res->lastbad < (uint32_t)D) {
        res->lastbad = (uint32_t)D;
        res->lastbad_p = col_prime(S.front());
    }
    for (size_t lev = 0; lev + 1 < P.levels.size() && !S.empty(); lev++) {
        level(lev);
        S.swap(S2);
        res->surv[lev] += S.size();
    }
    for (uint64_t q : S)
        if (q < Mclip) failK = true;  // still bad at row KMAX in an owned column
}

// S = bad columns of row R_i (sorted).  Computes S2 = bad columns of row R_{i+1} that can still
// reach an owned column by row KMAX, and records every row in (R_i, R_{i+1}] that has a bad
// owned entry.
void Worker::level(size_t lev) {
    const int Ri = P.levels[lev], Rn = P.levels[lev + 1];
    const uint64_t J = (uint64_t)(Rn - Ri), T = (uint64_t)(Rn - D), T0 = (uint64_t)(Ri - D);
    const uint64_t avail = d_end;
    const uint64_t Mclip = M_known ? M : UINT64_MAX;
    const uint64_t survLimit = M_known ? M + (uint64_t)(Kx - Rn) : UINT64_MAX;
    uint16_t* ww = w.data();
    S2.clear();
    size_t k = 0;
    const size_t ns = S.size();
    while (k < ns) {
        const size_t k0 = k;
        const uint64_t qf = S[k];
        if (d_base > 0 && qf < d_base + J) {
            fail("sparse window reaches below the row-D buffer");
            return;
        }
        // Descendants of q in rows (R_i, R_n] live in columns [q-J, q]; from row D they need
        // the columns [q-J, q+T].  Overlapping windows are merged.
        const uint64_t wl = qf > J ? qf - J : 0;
        uint64_t wr = std::min(qf + T + 1, avail);
        k++;
        while (k < ns && S[k] <= wr + J) wr = std::min(S[k++] + T + 1, avail);
        const size_t n = (size_t)(wr - wl);
        if (n + 8 > w.size()) {  // bad columns chained over more than a block: not with real data
            fail("sparse window larger than its buffer");
            return;
        }
        const uint8_t* src = rdp + (wl - d_base);
        for (size_t i = 0; i < n; i++) ww[i] = src[i];
        for (size_t j = exc_lower(excDv, wl); j < excDv.size() && excDv[j].idx < wr; j++)
            ww[excDv[j].idx - wl] = (uint16_t)excDv[j].val;
        res->nwin[lev]++;
        size_t vlen = n;
        bool clean = false;
        for (uint64_t s = 1; s <= T; s++) {
            if (n <= s) {  // window exhausted (only at the very end of the stream)
                vlen = 0;
                break;
            }
            vlen = n - (size_t)s;
            uint16_t mx = abd16_inplace_max(ww, vlen);
            res->work[lev] += vlen;
            if (s == T0) {
                for (size_t j = k0; j < k; j++)
                    if (S[j] - wl >= vlen || ww[S[j] - wl] < 2) fail("cluster did not reappear at its level");
            }
            if (s > T0) {
                if (mx < 2) {
                    clean = true;
                    break;
                }
                const uint32_t r = (uint32_t)D + (uint32_t)s;
                if (r > res->lastbad) {
                    uint64_t oend = std::min(wl + vlen, Mclip);
                    for (uint64_t c = wl; c < oend; c++)
                        if (ww[c - wl] >= 2) {
                            res->lastbad = r;
                            res->lastbad_p = col_prime(c);
                            break;
                        }
                }
            }
        }
        if (clean || vlen == 0) continue;
        uint64_t lim = std::min(wl + vlen, survLimit);
        for (uint64_t c = wl; c < lim; c++)
            if (ww[c - wl] >= 2) S2.push_back(c);
    }
}

void Worker::slide() {
    uint64_t keepD = sparse_pos > Lm ? sparse_pos - Lm : 0;
    if (keepD > d_base) {
        memmove(rdp, rdp + (keepD - d_base), (size_t)(d_end - keepD));
        d_base = keepD;
    }
    uint64_t keep1 = d_end > (uint64_t)LA ? d_end - LA : 0;
    if (keep1 > g1_base) {
        memmove(g1p, g1p + (keep1 - g1_base), (size_t)(g1_end - keep1));
        g1_base = keep1;
    }
    size_t e1 = exc_lower(exc1v, keep1);
    if (e1) exc1v.erase(exc1v.begin(), exc1v.begin() + (long)e1);
    size_t eD = exc_lower(excDv, keepD);
    if (eD) excDv.erase(excDv.begin(), excDv.begin() + (long)eD);
    size_t na = 0;
    while (na + 1 < anchors.size() && anchors[na + 1].idx <= keepD) na++;
    if (na) anchors.erase(anchors.begin(), anchors.begin() + (long)na);
}

// =============================================================================================
// Array mode: the unit's rows 1 and D come from outside (the GPU path) as whole arrays.
//
// Everything after the dense phase is the code above, unchanged: parity(), patch(), the sumD
// fingerprint, sparse() and level(), block by block over the arrays.  What fill() computes while
// it reads the primes (last prime, largest gap, sum of the primes, anchors) is derived here from
// partial sums of row 1, and the producer's own count, sum and last prime must agree with it:
// together with the parity identity and a recomputed sample of row D this ties every byte the
// result depends on back to the producer's bitmap of primes.
// =============================================================================================

// Sum, index-weighted sum and maximum of n bytes.
static inline void stats8(const uint8_t* p, size_t n, uint64_t& S, uint64_t& T, uint8_t& mx) {
    uint64_t s = 0, t = 0;
    uint8_t m = 0;
    size_t i = 0;
#if GB_NEON
    static const uint8_t ramp[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    const uint8x16_t vi = vld1q_u8(ramp);
    uint8x16_t vm = vdupq_n_u8(0);
    for (; i + 16 <= n; i += 16) {
        const uint8x16_t v = vld1q_u8(p + i);
        const uint64_t s16 = vaddlvq_u8(v);
        const uint64_t t16 = (uint64_t)vaddlvq_u16(vmull_u8(vget_low_u8(v), vget_low_u8(vi))) +
                             (uint64_t)vaddlvq_u16(vmull_high_u8(v, vi));
        s += s16;
        t += (uint64_t)i * s16 + t16;
        vm = vmaxq_u8(vm, v);
    }
    m = vmaxvq_u8(vm);
#endif
    for (; i < n; i++) {
        s += p[i];
        t += (uint64_t)i * p[i];
        if (p[i] > m) m = p[i];
    }
    S = s;
    T = t;
    mx = m;
}

// The prime a result is attributed to: while streaming, the last anchor at or before the column
// (a prime shortly before it); in array mode the column's own prime.
uint64_t Worker::col_prime(uint64_t col) const {
    if (!arrayMode) return anchor_prime(col);
    auto it = std::upper_bound(anchors.begin(), anchors.end(), col,
                               [](uint64_t c, const Anchor& a) { return c < a.idx; });
    if (it == anchors.begin()) return 0;
    --it;
    uint64_t p = it->prime + 2 * sum8(g1p + it->idx, (size_t)(col - it->idx));
    for (size_t j = exc_lower(exc1v, it->idx); j < exc1v.size() && exc1v[j].idx < col; j++)
        p += 2 * (uint64_t)(exc1v[j].val & ~255u);  // the byte holds the value mod 256
    return p;
}

UnitResult Worker::run_arrays(const ArrayUnit& U, const std::atomic<bool>* stop) {
    UnitResult R;
    res = &R;
    R.lo = U.lo;
    R.hi = U.hi;
    Clock::time_point t0 = Clock::now();
    g1_base = g1_end = d_base = d_end = sparse_pos = 0;
    exc1v.clear();
    excDv.clear();
    anchors.clear();
    M_known = stream_done = failK = false;
    M = A1 = 0;
    if (U.lo <= 2 && U.hi > 2) {
        R.nprimes = 1;
        R.first = R.last = 2;
        R.psum = 2;
    }
    if (U.M == 0) {  // no odd prime in [lo,hi)
        R.secs = secs_since(t0);
        return R;
    }
    const uint64_t AB = 4096;  // an anchor every AB columns
    uint64_t statPos = 0, statPrime = U.first, psum = 0, maxAt = 0, qM = 0, rdSum = 0;
    uint8_t maxByte = 0;
    size_t ePos = 0;
    std::vector<uint8_t> chk;

    do {
        if (P.exc1 != 256) {
            fail("array mode needs exc1 = 256");
            break;
        }
        if (!U.g1 || !U.rd || U.first < std::max<uint64_t>(U.lo, 3) || U.first >= U.hi) {
            fail("array mode: inconsistent input");
            break;
        }
        arrayMode = true;
        g1p = const_cast<uint8_t*>(U.g1);  // row 1 is only read in array mode
        rdp = U.rd;
        M = U.M;
        A1 = M + (uint64_t)Kx - 1;
        g1_end = A1;
        M_known = stream_done = true;
        for (size_t j = 0; j < U.exc.size(); j++) {
            const Exc& e = U.exc[j];
            if (e.idx >= A1 || e.val < 256 || e.val > 65535 || (j && e.idx <= U.exc[j - 1].idx) || g1p[e.idx] != (uint8_t)e.val) {
                fail("array mode: list of gaps >= 512 inconsistent with row 1");
                break;
            }
            if (e.idx < M) R.n_exc1++;
        }
        if (R.error) break;
        exc1v = U.exc;

        // Row-1 statistics up to column `to`: anchors, the sum of the owned primes, the largest
        // byte among the owned gaps, and the primes q_{M-1}, q_M when the count M is passed.
        auto stats_to = [&](uint64_t to) {
            while (statPos < to) {
                if (statPos % AB == 0) anchors.push_back({statPos, statPrime});
                uint64_t b = std::min(to, (statPos / AB + 1) * AB);
                if (statPos < M && b > M) b = M;
                const size_t n = (size_t)(b - statPos);
                uint64_t S, T;
                uint8_t mx;
                stats8(g1p + statPos, n, S, T, mx);
                for (; ePos < exc1v.size() && exc1v[ePos].idx < b; ePos++) {
                    const uint64_t extra = exc1v[ePos].val & ~255u;
                    S += extra;
                    T += (exc1v[ePos].idx - statPos) * extra;
                }
                if (statPos < M) {  // the primes q_statPos .. q_{b-1} are owned
                    psum += (uint64_t)n * statPrime + 2 * ((uint64_t)(n - 1) * S - T);
                    if (mx > maxByte) {
                        maxByte = mx;
                        maxAt = statPos;
                    }
                }
                statPrime += 2 * S;
                statPos = b;
                if (statPos == M) qM = statPrime;
            }
        };

        const uint64_t yEnd = A1 - (uint64_t)LA;  // row D exists on [0, yEnd); Kx >= D, so yEnd >= M
        chk.resize(P.tile);
        while (d_end < yEnd && !R.error) {
            if (stop && stop->load(std::memory_order_relaxed)) {
                fail("interrupted");
                break;
            }
            Clock::time_point ta = Clock::now();
            const uint64_t y = std::min(d_end + (uint64_t)P.block, yEnd);
            stats_to(y + (uint64_t)LA);  // <= A1
            Clock::time_point tb = Clock::now();
            {   // a sample of row D recomputed here from row 1, before any patching
                const size_t n = (size_t)(y - d_end), smp = std::min<size_t>(std::min<size_t>(n, P.tile), 2048);
                uint64_t z = (d_end + U.lo) * 0x9E3779B97F4A7C15ULL;
                z ^= z >> 29;
                const uint64_t off = d_end + z % (uint64_t)(n - smp + 1);
                dense_tile(g1p + off, chk.data(), smp);
                if (memcmp(chk.data(), rdp + off, smp) != 0) fail("array mode: row D differs from the row recomputed from row 1");
                rdSum += sum8(rdp + d_end, n);
            }
            if (!parity(d_end, y)) fail("parity check of the dense phase failed");
            if (R.error) break;  // do not let the sparse phase loose on a row that is known to be wrong
            patch(d_end, y);
            {
                const uint64_t ye = std::min(y, M);
                if (ye > d_end) {
                    R.sumD += sum8(rdp + d_end, (size_t)(ye - d_end));
                    for (size_t j = exc_lower(excDv, d_end); j < excDv.size() && excDv[j].idx < ye; j++)
                        R.sumD += (uint64_t)((int64_t)excDv[j].val - 255);  // stored as 255
                }
            }
            d_end = y;
            Clock::time_point tc = Clock::now();
            const uint64_t c1 = d_end == yEnd ? d_end : (d_end > Rm ? d_end - Rm : 0);
            if (c1 > sparse_pos) {
                sparse(sparse_pos, c1);
                sparse_pos = c1;
            }
            Clock::time_point td = Clock::now();
            R.t_fill += std::chrono::duration<double>(tb - ta).count();
            R.t_dense += std::chrono::duration<double>(tc - tb).count();
            R.t_sparse += std::chrono::duration<double>(td - tc).count();
        }
        if (R.error) break;
        stats_to(A1);

        // The stream as reconstructed from row 1 against what the producer saw in its bitmap.
        const uint64_t hM1 = (uint64_t)g1p[M - 1] + [&]() -> uint64_t {
            size_t j = exc_lower(exc1v, M - 1);
            return j < exc1v.size() && exc1v[j].idx == M - 1 ? (exc1v[j].val & ~255u) : 0;
        }();
        const uint64_t lastOwned = qM - 2 * hM1;  // q_{M-1}
        if (lastOwned >= U.hi || qM < U.hi) {
            fail("array mode: prime count disagrees with row 1");
            break;
        }
        if (statPrime != U.lastStream) {
            fail("array mode: last prime of the stream disagrees with row 1");
            break;
        }
        if (psum != U.psum) {
            fail("array mode: sum of the primes disagrees with row 1");
            break;
        }
        if (rdSum != U.rdSum) {
            fail("array mode: row D is not what its producer computed (checksum)");
            break;
        }
        if (R.nprimes == 0) R.first = U.first;
        R.nprimes += M;
        R.last = lastOwned;
        R.psum += psum;
        if (R.n_exc1) {  // then the largest gap is among the exceptions
            uint32_t best = 0;
            uint64_t at = 0;
            for (const Exc& e : exc1v)
                if (e.idx < M && e.val > best) {
                    best = e.val;
                    at = e.idx;
                }
            R.maxgap = 2 * best;
            R.maxgap_p = col_prime(at);
        } else {
            uint64_t at = maxAt;
            while (g1p[at] != maxByte) at++;
            R.maxgap = 2 * (uint32_t)maxByte;
            R.maxgap_p = col_prime(at);
        }
    } while (false);

    g1p = g1.data();
    rdp = rd.data();
    arrayMode = false;
    R.ok = !failK && !R.error;
    R.secs = secs_since(t0);
    return R;
}

#ifdef GILBREATH_GPU
// One unit on the device, then the host part.  secs covers both.
static ArrayUnit array_unit(const GpuUnit& g, const uint8_t* g1, uint8_t* rd) {
    ArrayUnit U;
    U.lo = g.lo;
    U.hi = g.hi;
    U.first = g.first;
    U.M = g.M;
    U.psum = g.psum;
    U.lastStream = g.lastPrime;
    U.rdSum = g.rdSum;
    U.g1 = g1;
    U.rd = rd;
    U.exc.reserve(g.exc.size());
    for (const GpuExc& e : g.exc) U.exc.push_back({e.idx, e.h});
    return U;
}
#endif

// =============================================================================================
// Reference implementation (no tricks): the whole unit in 32-bit arithmetic, row by row.
// =============================================================================================

struct NaiveResult {
    uint64_t nprimes = 0;
    uint32_t lastbad = 0;
    bool ok = true;
    uint32_t maxgap = 0;
    uint64_t psum = 0, sumD = 0, badD = 0, exc1 = 0, excD = 0;
};

static NaiveResult naive_unit(uint64_t lo, uint64_t hi, const Params& P) {
    NaiveResult R;
    const int Kx = P.kmax();
    if (lo <= 2 && hi > 2) {
        R.nprimes = 1;
        R.psum = 2;
    }
    std::vector<uint64_t> pr;
    primesieve::iterator it(std::max<uint64_t>(lo, 3));
    uint64_t M = 0;
    bool known = false;
    for (;;) {
        uint64_t q = it.next_prime();
        if (!known && q >= hi) {
            known = true;
            M = pr.size();
            if (M == 0) return R;
        }
        pr.push_back(q);
        if (known && pr.size() == M + (uint64_t)Kx) break;
    }
    R.nprimes += M;
    for (size_t i = 0; i < M; i++) R.psum += pr[i];
    std::vector<uint32_t> h(pr.size() - 1);
    for (size_t i = 0; i + 1 < pr.size(); i++) {
        h[i] = (uint32_t)((pr[i + 1] - pr[i]) / 2);
        if (i < M && 2 * h[i] > R.maxgap) R.maxgap = 2 * h[i];
        if (i < M && h[i] >= P.exc1) R.exc1++;
    }
    size_t len = h.size();
    for (int r = 1; r <= Kx; r++) {
        bool any = false, anyOwned = false;
        for (size_t i = 0; i < len; i++)
            if (h[i] >= 2) {
                any = true;
                if (i < M) {
                    anyOwned = true;
                    break;
                }
            }
        if (r == P.D)
            for (size_t i = 0; i < M; i++) {
                R.sumD += h[i];
                if (h[i] >= 2) R.badD++;
                if (h[i] >= P.excD) R.excD++;
            }
        if (anyOwned) R.lastbad = (uint32_t)r;
        if ((!any && r >= P.D) || r == Kx) break;
        for (size_t i = 0; i + 1 < len; i++) h[i] = h[i] > h[i + 1] ? h[i] - h[i + 1] : h[i + 1] - h[i];
        len--;
    }
    R.ok = R.lastbad < (uint32_t)Kx;
    return R;
}

// =============================================================================================
// Small utilities
// =============================================================================================

// primesieve sizes its sieve array from the cache sizes the OS reports.  On Apple Silicon that is
// the efficiency cores' cache (64 KiB / 4 MiB); the performance cores have 16 MiB of L2 per
// cluster and sieve noticeably faster with a larger array.  0 = pick automatically.
static int g_sieve_kb = 0;
static void apply_sieve_size() {
    int kb = g_sieve_kb;
#if defined(__APPLE__)
    if (kb == 0) {
        uint64_t l2 = 0, per = 0;
        size_t n1 = sizeof l2, n2 = sizeof per;
        if (sysctlbyname("hw.perflevel0.l2cachesize", &l2, &n1, nullptr, 0) == 0 &&
            sysctlbyname("hw.perflevel0.cpusperl2", &per, &n2, nullptr, 0) == 0 && l2 && per) {
            uint64_t share = l2 / per / 1024 * 13 / 10;  // KiB of L2 per core; a little more measured best
            kb = 16;
            while ((uint64_t)kb * 2 <= share && kb < 8192) kb *= 2;
        }
    }
#endif
    if (kb > 0) primesieve::set_sieve_size(kb);
}

static uint64_t parse_u64(const char* s) {
    bool digits = *s != 0;
    for (const char* c = s; *c; c++)
        if (*c < '0' || *c > '9') digits = false;
    if (digits) return strtoull(s, nullptr, 10);
    long double v = strtold(s, nullptr);
    if (!(v >= 0) || v >= 18446744073709551615.0L) {
        fprintf(stderr, "bad number: %s\n", s);
        exit(2);
    }
    return (uint64_t)(v + 0.5L);
}

static std::vector<int> parse_levels(const char* s) {
    std::vector<int> v;
    const char* p = s;
    while (*p) {
        char* e;
        long x = strtol(p, &e, 10);
        if (e == p) break;
        v.push_back((int)x);
        p = (*e == ',') ? e + 1 : e;
    }
    return v;
}

static bool check_params(const Params& P) {
    if (P.D < 4 || (P.D & (P.D - 1)) != 0) {
        fprintf(stderr, "D must be a power of two >= 4\n");
        return false;
    }
    if (P.levels.empty() || P.levels[0] != P.D) {
        fprintf(stderr, "levels must start with D\n");
        return false;
    }
    for (size_t i = 1; i < P.levels.size(); i++)
        if (P.levels[i] <= P.levels[i - 1]) {
            fprintf(stderr, "levels must increase\n");
            return false;
        }
    if (P.levels.size() > (size_t)MAXLEV || P.block < 1 || P.tile < 1 || P.exc1 < 2 || P.exc1 > 256 ||
        P.excD < 2 || P.excD > 256) {
        fprintf(stderr, "bad parameters\n");
        return false;
    }
    return true;
}

// Options shared by several commands.  Returns true if argv[i] was consumed.
static bool common_opt(Params& P, int argc, char** argv, int& i) {
    auto need = [&](const char* name) -> const char* {
        if (i + 1 >= argc) {
            fprintf(stderr, "%s needs a value\n", name);
            exit(2);
        }
        return argv[++i];
    };
    std::string a = argv[i];
    if (a == "--D") {
        int oldD = P.D;
        P.D = atoi(need("--D"));
        if (P.levels[0] == oldD) {  // rebuild default-style levels: D, D+64, D+192, ... >= 2000
            P.levels.clear();
            int r = P.D, j = std::max(P.D / 2, 16);
            P.levels.push_back(r);
            while (r < 2000) {
                r += j;
                j *= 2;
                P.levels.push_back(r);
            }
        }
    } else if (a == "--levels") {
        P.levels = parse_levels(need("--levels"));
    } else if (a == "--block") {
        P.block = (uint32_t)parse_u64(need("--block"));
    } else if (a == "--tile") {
        P.tile = (uint32_t)parse_u64(need("--tile"));
    } else if (a == "--exc1") {
        P.exc1 = (uint32_t)parse_u64(need("--exc1"));
    } else if (a == "--excD") {
        P.excD = (uint32_t)parse_u64(need("--excD"));
    } else if (a == "--sieve-kb") {
        g_sieve_kb = (int)parse_u64(need("--sieve-kb"));
    } else {
        return false;
    }
    return true;
}

static std::string fmt_unit(const UnitResult& r, const Params& P) {
    char buf[1024];
    snprintf(buf, sizeof buf,
             "U lo=%" PRIu64 " hi=%" PRIu64 " primes=%" PRIu64 " first=%" PRIu64 " last=%" PRIu64
             " maxgap=%u maxgap_p=%" PRIu64 " lastbad=%u lastbad_p=%" PRIu64
             " ok=%d psum=%" PRIu64 " sumD=%" PRIu64 " badD=%" PRIu64 " exc1=%" PRIu64 " excD=%" PRIu64
             " D=%d kmax=%d secs=%.2f t=%lld",
             r.lo, r.hi, r.nprimes, r.first, r.last, r.maxgap, r.maxgap_p, r.lastbad, r.lastbad_p,
             r.ok ? 1 : 0, r.psum, r.sumD, r.n_badD, r.n_exc1, r.n_excD, P.D, P.kmax(), r.secs, (long long)time(nullptr));
    return buf;
}

// d_k(1) for k = 1..rows, computed directly from the first rows+1 primes.
static bool head_check(int rows, int* firstFail) {
    std::vector<uint64_t> d;
    primesieve::generate_n_primes((uint64_t)rows + 1, &d);
    size_t len = d.size();
    for (int k = 1; k <= rows; k++) {
        for (size_t i = 0; i + 1 < len; i++) d[i] = d[i] > d[i + 1] ? d[i] - d[i + 1] : d[i + 1] - d[i];
        len--;
        if (d[0] != 1) {
            if (firstFail) *firstFail = k;
            return false;
        }
    }
    return true;
}

// =============================================================================================
// run: the production loop (threads, append-only log, resumable)
// =============================================================================================

static std::atomic<bool> g_stop{false};
static std::atomic<bool> g_pause{false};
static void on_signal(int) { g_stop.store(true); }

// Is this machine running on battery right now?  A sustained all-core run empties a laptop
// battery in under an hour, so `run` pauses while this is true unless --allow-battery is given.
// (GILBREATH_POWER_CMD overrides the macOS query, for testing.)
static bool on_battery() {
#if defined(__APPLE__)
    const char* cmd = getenv("GILBREATH_POWER_CMD");
    FILE* p = popen(cmd ? cmd : "pmset -g batt 2>/dev/null", "r");
    if (!p) return false;
    char buf[256] = {0};
    bool batt = fgets(buf, sizeof buf, p) != nullptr && strstr(buf, "Battery Power") != nullptr;
    pclose(p);
    return batt;
#else
    // Linux: on battery iff there is a mains supply and none of them is online.
    glob_t g;
    bool haveMains = false, online = false;
    if (glob("/sys/class/power_supply/*/type", 0, nullptr, &g) == 0) {
        for (size_t i = 0; i < g.gl_pathc; i++) {
            std::string tp = g.gl_pathv[i];
            char t[32] = {0}, o[8] = {0};
            FILE* f = fopen(tp.c_str(), "r");
            if (!f) continue;
            bool mains = fgets(t, sizeof t, f) && strncmp(t, "Mains", 5) == 0;
            fclose(f);
            if (!mains) continue;
            haveMains = true;
            std::string op = tp.substr(0, tp.size() - 4) + "online";
            if ((f = fopen(op.c_str(), "r")) != nullptr) {
                if (fgets(o, sizeof o, f) && o[0] == '1') online = true;
                fclose(f);
            }
        }
        globfree(&g);
    }
    return haveMains && !online;
#endif
}

typedef std::map<std::string, std::string> KV;
static bool parse_unit_line(const std::string& line, KV& kv) {
    if (line.size() < 2 || line[0] != 'U' || line[1] != ' ') return false;
    kv.clear();
    size_t p = 2;
    while (p < line.size()) {
        size_t e = line.find(' ', p);
        if (e == std::string::npos) e = line.size();
        std::string tok = line.substr(p, e - p);
        size_t q = tok.find('=');
        if (q != std::string::npos) kv[tok.substr(0, q)] = tok.substr(q + 1);
        p = e + 1;
    }
    return kv.count("lo") && kv.count("hi") && kv.count("primes") && kv.count("ok") && kv.count("lastbad");
}
static uint64_t kvu(const KV& kv, const char* k) {
    auto it = kv.find(k);
    return it == kv.end() ? 0 : strtoull(it->second.c_str(), nullptr, 10);
}

struct LogUnit {
    uint64_t lo, hi, primes, maxgap, maxgap_p, lastbad, lastbad_p, kmax, D, t;
    uint64_t psum, sumD, badD, exc1, excD;
    bool ok, hasFP;
    double secs;
};

static std::vector<LogUnit> read_log(const std::string& path) {
    std::vector<LogUnit> v;
    FILE* f = fopen(path.c_str(), "r");
    if (!f) return v;
    char* line = nullptr;
    size_t cap = 0;
    ssize_t len;
    KV kv;
    while ((len = getline(&line, &cap, f)) > 0) {
        std::string s(line, (size_t)len);
        while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
        if (!parse_unit_line(s, kv)) continue;
        LogUnit u;
        u.lo = kvu(kv, "lo");
        u.hi = kvu(kv, "hi");
        u.primes = kvu(kv, "primes");
        u.maxgap = kvu(kv, "maxgap");
        u.maxgap_p = kvu(kv, "maxgap_p");
        u.lastbad = kvu(kv, "lastbad");
        u.lastbad_p = kvu(kv, "lastbad_p");
        u.kmax = kvu(kv, "kmax");
        u.D = kvu(kv, "D");
        u.t = kvu(kv, "t");
        u.psum = kvu(kv, "psum");
        u.sumD = kvu(kv, "sumD");
        u.badD = kvu(kv, "badD");
        u.exc1 = kvu(kv, "exc1");
        u.excD = kvu(kv, "excD");
        u.ok = kvu(kv, "ok") == 1;
        u.hasFP = kv.count("psum") && kv.count("sumD");
        u.secs = kv.count("secs") ? atof(kv["secs"].c_str()) : 0;
        v.push_back(u);
    }
    free(line);
    fclose(f);
    return v;
}

static std::string human(double x) {
    char b[64];
    if (x >= 1e15) snprintf(b, sizeof b, "%.4ge15", x / 1e15);
    else if (x >= 1e12) snprintf(b, sizeof b, "%.4ge12", x / 1e12);
    else if (x >= 1e9) snprintf(b, sizeof b, "%.4ge9", x / 1e9);
    else snprintf(b, sizeof b, "%.4g", x);
    return b;
}
static std::string hms(double s) {
    char b[64];
    if (s < 0 || !std::isfinite(s)) return "?";
    if (s >= 86400) snprintf(b, sizeof b, "%.1fd", s / 86400);
    else if (s >= 3600) snprintf(b, sizeof b, "%.1fh", s / 3600);
    else if (s >= 60) snprintf(b, sizeof b, "%.1fm", s / 60);
    else snprintf(b, sizeof b, "%.0fs", s);
    return b;
}

static int cmd_run(int argc, char** argv) {
    Params P;
    uint64_t from = 0, to = 0, unit = 100000000000ULL;
    unsigned threads = std::thread::hardware_concurrency();
    std::string logpath = "gilbreath.log";
    double progress = 60;
    bool allowBattery = false;
    uint64_t stride = 1;              // take only the units whose index mod stride is one of
    std::vector<uint64_t> offsets{0};  // the offsets (several offsets = a larger share)
    std::string offsetStr = "0";
    bool useGpu = false, threadsGiven = false;
    unsigned gpuHost = 2;             // threads that finish the units the GPU has prepared
    bool gpuVerify = false;           // sieve every GPU unit twice (see gpu/gilbreath_gpu.h)
    bool gpuAsync = false;            // page-locked host arrays, copy to the host overlapping the next sieve
    bool gpuScan = false;             // CUDASieve's own kernel for the large primes instead of the buckets
    unsigned gpuKB = 4096;
    unsigned gpuSmall = 8192;         // sieving primes for CUDASieve's block sieve (with the buckets)
    int gpuDevice = 0;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        auto need = [&]() -> const char* {
            if (i + 1 >= argc) {
                fprintf(stderr, "%s needs a value\n", a.c_str());
                exit(2);
            }
            return argv[++i];
        };
        if (a == "--from") from = parse_u64(need());
        else if (a == "--to") to = parse_u64(need());
        else if (a == "--unit") unit = parse_u64(need());
        else if (a == "--threads") {
            threads = (unsigned)parse_u64(need());
            threadsGiven = true;
        } else if (a == "--gpu") useGpu = true;
        else if (a == "--gpu-verify") useGpu = gpuVerify = true;
        else if (a == "--gpu-async") useGpu = gpuAsync = true;
        else if (a == "--gpu-scan") useGpu = gpuScan = true;
        else if (a == "--gpu-host") gpuHost = (unsigned)parse_u64(need());
        else if (a == "--gpu-kb") gpuKB = (unsigned)parse_u64(need());
        else if (a == "--gpu-small") gpuSmall = (unsigned)parse_u64(need());
        else if (a == "--gpu-device") gpuDevice = (int)parse_u64(need());
        else if (a == "--log") logpath = need();
        else if (a == "--progress") progress = atof(need());
        else if (a == "--allow-battery") allowBattery = true;
        else if (a == "--stride") stride = parse_u64(need());
        else if (a == "--offset") {
            offsetStr = need();
            offsets.clear();
            for (size_t p0 = 0; p0 <= offsetStr.size();) {
                size_t p1 = offsetStr.find(',', p0);
                if (p1 == std::string::npos) p1 = offsetStr.size();
                offsets.push_back(parse_u64(offsetStr.substr(p0, p1 - p0).c_str()));
                p0 = p1 + 1;
            }
        }
        else if (!common_opt(P, argc, argv, i)) {
            fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }
    if (!check_params(P)) return 2;
    if (to == 0 || unit == 0 || from % unit || to % unit || to <= from) {
        fprintf(stderr, "need --to X with --from/--to multiples of --unit (default unit 1e11)\n");
        return 2;
    }
    bool offsetsOk = stride >= 1 && !offsets.empty();
    for (uint64_t o : offsets) offsetsOk = offsetsOk && o < stride;
    if (!offsetsOk) {
        fprintf(stderr, "need every --offset < --stride\n");
        return 2;
    }
    if (threads < 1 && !(useGpu && threadsGiven)) threads = 1;  // --gpu --threads 0: GPU path only
    if (useGpu) {
#ifdef GILBREATH_GPU
        if (P.exc1 != 256 || gpuHost < 1) {
            fprintf(stderr, "--gpu needs --exc1 256 (the default) and --gpu-host >= 1\n");
            return 2;
        }
#else
        fprintf(stderr, "this binary has no GPU path; build it on the GPU machine with `make -C gpu` (see README.md)\n");
        return 2;
#endif
    }
    apply_sieve_size();

    // Units already in the log (same boundaries, successfully certified) are skipped.
    std::vector<LogUnit> old = read_log(logpath);
    std::map<uint64_t, bool> have;
    for (const LogUnit& u : old)
        if (u.ok && u.hi - u.lo == unit && u.lo % unit == 0) have[u.lo] = true;
    std::vector<uint64_t> pending;
    size_t total = 0;
    for (uint64_t lo = from; lo < to; lo += unit) {
        if (std::find(offsets.begin(), offsets.end(), (lo / unit) % stride) == offsets.end()) continue;  // another machine's share
        total++;
        if (!have.count(lo)) pending.push_back(lo);
    }
    fprintf(stderr, "gilbreath run: [%s, %s) in %zu units of %s; %zu already done, %zu to do; %u threads\n",
            human((double)from).c_str(), human((double)to).c_str(), total, human((double)unit).c_str(),
            total - pending.size(), pending.size(), threads);
    if (stride > 1) fprintf(stderr, "taking the units with index = %s (mod %" PRIu64 ")\n", offsetStr.c_str(), stride);
    fprintf(stderr, "parameters: D=%d kmax=%d block=%u tile=%u sieve=%dKiB kernels=%s; log: %s\n", P.D, P.kmax(), P.block,
            P.tile, primesieve::get_sieve_size(), kernel_backend(), logpath.c_str());
    if (pending.empty()) return 0;

#ifdef GILBREATH_GPU
    // The GPU prepares whole units (rows 1 and D); gpuHost threads finish them in array mode.
    // It takes its units from the same queue as the CPU threads, and a unit it cannot do, or
    // whose arrays fail a check on the host, goes back to the CPU threads.
    GpuPipe* pipe = nullptr;
    struct GpuBuf {
        uint8_t *g1, *rd;
    };
    std::vector<GpuBuf> gpuBufs;
    if (useGpu) {
        GpuPipe::Config gc;
        gc.D = P.D;
        gc.kmax = P.kmax();
        gc.minLo = UINT64_MAX;
        for (uint64_t lo : pending)
            if (GpuPipe::usable(lo)) {
                gc.minLo = std::min(gc.minLo, lo);
                gc.maxHi = std::max(gc.maxHi, lo + unit);
            }
        gc.maxSpan = unit;
        gc.device = gpuDevice;
        gc.bigSieveKB = gpuKB;
        gc.verify = gpuVerify;
        gc.asyncCopy = gpuAsync;
        gc.lgBuckets = !gpuScan;
        gc.smallPrimes = gpuSmall;
        if (gc.minLo == UINT64_MAX) {
            fprintf(stderr, "--gpu: no unit starts at 2^40 or above, nothing for the GPU to do\n");
            return 2;
        }
        if (threads == 0 && gc.minLo != *std::min_element(pending.begin(), pending.end())) {
            fprintf(stderr, "--gpu --threads 0: units below 2^40 need CPU threads\n");
            return 2;
        }
        std::string err;
        pipe = GpuPipe::create(gc, err);
        if (!pipe) {
            fprintf(stderr, "--gpu: %s\n", err.c_str());
            return 1;
        }
        // one pair of arrays per host thread and one for the device; with --gpu-async one more,
        // for the unit whose copy is under way while the next one is sieved
        for (unsigned i = 0; i < gpuHost + (gpuAsync ? 2u : 1u); i++) {
            GpuBuf b{pipe->hostAlloc(), pipe->hostAlloc()};
            if (!b.g1 || !b.rd) {
                fprintf(stderr, "--gpu: out of memory for the host arrays\n");
                return 1;
            }
            gpuBufs.push_back(b);
        }
        fprintf(stderr, "GPU: %s; %u host threads\n", pipe->describe().c_str(), gpuHost);
    }
#endif

    FILE* log = fopen(logpath.c_str(), "a");
    if (!log) {
        perror("open log");
        return 1;
    }
    {
        std::string lv;
        for (int r : P.levels) lv += (lv.empty() ? "" : ",") + std::to_string(r);
        fprintf(log, "# gilbreath run from=%" PRIu64 " to=%" PRIu64 " unit=%" PRIu64 " stride=%" PRIu64 " offset=%s"
                     " threads=%u D=%d levels=%s t=%lld%s\n",
                from, to, unit, stride, offsetStr.c_str(), threads, P.D, lv.c_str(), (long long)time(nullptr),
                useGpu ? (" gpu=1 gpuhost=" + std::to_string(gpuHost) + " gpuverify=" + std::to_string((int)gpuVerify) +
                          (gpuAsync ? " gpuasync=1" : "") + (gpuScan ? " gpuscan=1" : "")).c_str() : "");
        fflush(log);
    }
    signal(SIGINT, on_signal);
    signal(SIGTERM, on_signal);

    std::mutex mu;
    std::atomic<size_t> next{0};
    size_t done = 0, failures = 0, errors = 0;
    uint64_t intsDone = 0, primesDone = 0;
    uint32_t maxLast = 0, maxGap = 0;
    uint64_t maxLastP = 0, maxGapP = 0;
    Clock::time_point t0 = Clock::now();

    // Units the GPU path gave back, for the CPU threads; gpuBusy counts the producer thread and
    // the units it has in flight, i.e. whatever may still give a unit back.
    std::mutex qmu;
    std::deque<uint64_t> returned;
    std::atomic<int> gpuBusy{0};
    std::atomic<bool> gpuGaveUp{false};
    size_t gpuDone = 0, gpuReturned = 0;

    // One finished unit: log line and running statistics (tag: appended to the log line).
    auto record = [&](const UnitResult& r, const char* tag) {
        std::lock_guard<std::mutex> lk(mu);
        if (r.error) {
            if (r.errmsg != "interrupted") {
                errors++;
                fprintf(stderr, "\nERROR in unit [%" PRIu64 ",%" PRIu64 "): %s\n", r.lo, r.hi, r.errmsg.c_str());
                fprintf(log, "E lo=%" PRIu64 " hi=%" PRIu64 " msg=%s\n", r.lo, r.hi, r.errmsg.c_str());
                fflush(log);
            }
            return;
        }
        fprintf(log, "%s%s\n", fmt_unit(r, P).c_str(), tag);
        fflush(log);
        fsync(fileno(log));
        done++;
        intsDone += unit;
        primesDone += r.nprimes;
        if (!r.ok) {
            failures++;
            fprintf(stderr, "\nNOT CERTIFIED: unit [%" PRIu64 ",%" PRIu64 ") still has d_k > 2 at row kmax=%d near %" PRIu64 "\n",
                    r.lo, r.hi, P.kmax(), r.lastbad_p);
        }
        if (r.lastbad > maxLast) {
            maxLast = r.lastbad;
            maxLastP = r.lastbad_p;
        }
        if (r.maxgap > maxGap) {
            maxGap = r.maxgap;
            maxGapP = r.maxgap_p;
        }
    };

    auto workerFn = [&]() {
        Worker wk(P);
        for (;;) {
            if (g_stop.load()) return;
            uint64_t lo = 0;
            bool have = false;
            {
                std::lock_guard<std::mutex> lk(qmu);
                if (!returned.empty()) {
                    lo = returned.front();
                    returned.pop_front();
                    have = true;
                }
            }
            if (!have) {
                size_t i = next.load() < pending.size() ? next.fetch_add(1) : pending.size();
                if (i < pending.size()) {
                    lo = pending[i];
                } else {
                    if (gpuBusy.load() == 0) {
                        std::lock_guard<std::mutex> lk(qmu);
                        if (returned.empty()) return;
                        continue;
                    }
                    std::this_thread::sleep_for(std::chrono::milliseconds(100));  // the GPU path may still give a unit back
                    continue;
                }
            }
            record(wk.run(lo, lo + unit, &g_stop, &g_pause), "");
        }
    };

#ifdef GILBREATH_GPU
    struct GpuJob {
        GpuUnit g;
        size_t buf;
    };
    std::mutex gmu;
    std::condition_variable gcv;  // a job arrived, a buffer came back, or the producer is done
    std::deque<GpuJob> gjobs;
    std::vector<size_t> gfree;
    bool producerDone = false;
    for (size_t i = 0; i < gpuBufs.size(); i++) gfree.push_back(i);

    // A unit that failed on the GPU path: nothing of it is used.  The CPU threads compute it like
    // any other unit; without CPU threads it is an error.
    auto give_back = [&](uint64_t lo, const char* stage, const std::string& why) {
        if (threads == 0) {
            UnitResult r;
            r.lo = lo;
            r.hi = lo + unit;
            r.error = true;
            r.errmsg = std::string("GPU path, ") + stage + ": " + why;
            record(r, "");
            return;
        }
        {
            std::lock_guard<std::mutex> lk(mu);
            gpuReturned++;
            fprintf(stderr, "\nGPU path: unit [%" PRIu64 ",%" PRIu64 ") %s: %s; it goes to the CPU threads\n", lo, lo + unit, stage,
                    why.c_str());
            fprintf(log, "# gpu lo=%" PRIu64 " hi=%" PRIu64 " %s: %s; recomputed on the CPU\n", lo, lo + unit, stage, why.c_str());
            fflush(log);
        }
        std::lock_guard<std::mutex> lk(qmu);
        returned.push_back(lo);
    };
    // Test hook: GILBREATH_GPU_TEST_FAULT=n flips one bit in row D of the n-th unit the GPU
    // delivers.  The host checks must reject that unit and a CPU thread must redo it.
    const long faultAt = getenv("GILBREATH_GPU_TEST_FAULT") ? atol(getenv("GILBREATH_GPU_TEST_FAULT")) : 0;
    auto producerFn = [&]() {
        int failuresInARow = 0;
        long delivered = 0;
        for (;;) {
            while (g_pause.load() && !g_stop.load()) std::this_thread::sleep_for(std::chrono::milliseconds(200));
            size_t buf;
            {
                std::unique_lock<std::mutex> lk(gmu);
                gcv.wait_for(lk, std::chrono::milliseconds(200), [&] { return !gfree.empty() || g_stop.load(); });
                if (g_stop.load()) break;
                if (gfree.empty()) continue;
                buf = gfree.back();
                gfree.pop_back();
            }
            auto release = [&]() {
                std::lock_guard<std::mutex> lk(gmu);
                gfree.push_back(buf);
            };
            size_t i = next.load() < pending.size() ? next.fetch_add(1) : pending.size();
            if (i >= pending.size()) {
                release();
                break;
            }
            const uint64_t lo = pending[i];
            if (!GpuPipe::usable(lo)) {  // below 2^40: a unit for the CPU threads
                {
                    std::lock_guard<std::mutex> lk(qmu);
                    returned.push_back(lo);
                }
                release();
                continue;
            }
            GpuJob job;
            job.buf = buf;
            std::string err;
            gpuBusy.fetch_add(1);
            if (!pipe->compute(lo, lo + unit, gpuBufs[buf].g1, gpuBufs[buf].rd, job.g, err)) {
                give_back(lo, "failed on the device", err);
                gpuBusy.fetch_sub(1);
                release();
                if (++failuresInARow >= 3) {
                    std::lock_guard<std::mutex> lk(mu);
                    fprintf(stderr, "\nGPU path: three failures in a row, GPU path switched off\n");
                    fprintf(log, "# gpu: three failures in a row, GPU path switched off\n");
                    fflush(log);
                    gpuGaveUp.store(true);
                    break;
                }
                continue;
            }
            failuresInARow = 0;
            if (++delivered == faultAt) gpuBufs[buf].rd[job.g.nD / 3] ^= 0x10;
            {
                std::lock_guard<std::mutex> lk(gmu);
                gjobs.push_back(std::move(job));
            }
            gcv.notify_all();
        }
        {
            std::lock_guard<std::mutex> lk(gmu);
            producerDone = true;
        }
        gcv.notify_all();
        gpuBusy.fetch_sub(1);  // the producer itself (counted before the threads start)
    };
    // The same with --gpu-async: a unit's copy to the host runs while the next unit is sieved, so
    // it reaches the host threads one sieve later.  At most one copy is under way.
    auto producerAsyncFn = [&]() {
        int failuresInARow = 0;
        long delivered = 0;
        GpuJob flying;  // rows computed, copy to the host under way
        bool haveFlying = false;
        auto release = [&](size_t buf) {
            std::lock_guard<std::mutex> lk(gmu);
            gfree.push_back(buf);
        };
        // A unit failed on the device and goes to the CPU threads; the third in a row ends the GPU path.
        auto failed = [&](uint64_t lo, const std::string& why) {
            give_back(lo, "failed on the device", why);
            gpuBusy.fetch_sub(1);
            if (++failuresInARow < 3) return;
            std::lock_guard<std::mutex> lk(mu);
            fprintf(stderr, "\nGPU path: three failures in a row, GPU path switched off\n");
            fprintf(log, "# gpu: three failures in a row, GPU path switched off\n");
            fflush(log);
            gpuGaveUp.store(true);
        };
        // Waits for the copy under way and hands its unit to the host threads.
        auto land = [&]() {
            if (!haveFlying) return;
            haveFlying = false;
            std::string err;
            if (!pipe->landed(flying.g, err)) {
                release(flying.buf);
                failed(flying.g.lo, err);
                return;
            }
            failuresInARow = 0;
            if (++delivered == faultAt) gpuBufs[flying.buf].rd[flying.g.nD / 3] ^= 0x10;
            {
                std::lock_guard<std::mutex> lk(gmu);
                gjobs.push_back(std::move(flying));
            }
            gcv.notify_all();
        };
        for (;;) {
            while (g_pause.load() && !g_stop.load()) std::this_thread::sleep_for(std::chrono::milliseconds(200));
            if (g_stop.load()) break;
            size_t i = next.load() < pending.size() ? next.fetch_add(1) : pending.size();
            if (i >= pending.size()) break;
            const uint64_t lo = pending[i];
            if (!GpuPipe::usable(lo)) {  // below 2^40: a unit for the CPU threads
                std::lock_guard<std::mutex> lk(qmu);
                returned.push_back(lo);
                continue;
            }
            GpuJob job;
            std::string err;
            gpuBusy.fetch_add(1);
            const bool sieved = pipe->sieve(lo, lo + unit, job.g, err);  // the previous unit's copy runs meanwhile
            land();
            if (!sieved) failed(lo, err);
            if (gpuGaveUp.load()) {
                if (sieved) {  // the GPU path has just been switched off: this unit is for the CPU threads too
                    {
                        std::lock_guard<std::mutex> lk(qmu);
                        returned.push_back(lo);
                    }
                    gpuBusy.fetch_sub(1);
                }
                break;
            }
            if (!sieved) continue;
            size_t buf = 0;
            bool got = false;
            while (!g_stop.load()) {  // a pair of host arrays for the rows
                std::unique_lock<std::mutex> lk(gmu);
                gcv.wait_for(lk, std::chrono::milliseconds(200), [&] { return !gfree.empty() || g_stop.load(); });
                if (gfree.empty()) continue;
                buf = gfree.back();
                gfree.pop_back();
                got = true;
                break;
            }
            if (!got) {  // interrupted: the unit stays undone
                gpuBusy.fetch_sub(1);
                break;
            }
            job.buf = buf;
            if (!pipe->rows(gpuBufs[buf].g1, gpuBufs[buf].rd, job.g, err)) {
                release(buf);
                failed(lo, err);
                if (gpuGaveUp.load()) break;
                continue;
            }
            flying = std::move(job);
            haveFlying = true;
        }
        if (haveFlying && g_stop.load()) {  // interrupted: let the copy finish, the unit stays undone
            std::string err;
            pipe->landed(flying.g, err);
            release(flying.buf);
            gpuBusy.fetch_sub(1);
            haveFlying = false;
        }
        land();  // the last unit
        {
            std::lock_guard<std::mutex> lk(gmu);
            producerDone = true;
        }
        gcv.notify_all();
        gpuBusy.fetch_sub(1);  // the producer itself (counted before the threads start)
    };
    auto hostFn = [&]() {
        Worker wk(P);
        for (;;) {
            GpuJob job;
            {
                std::unique_lock<std::mutex> lk(gmu);
                gcv.wait(lk, [&] { return !gjobs.empty() || producerDone; });
                if (gjobs.empty()) return;
                job = std::move(gjobs.front());
                gjobs.pop_front();
            }
            const GpuBuf& b = gpuBufs[job.buf];
            UnitResult r = wk.run_arrays(array_unit(job.g, b.g1, b.rd), &g_stop);
            {
                std::lock_guard<std::mutex> lk(gmu);
                gfree.push_back(job.buf);
            }
            gcv.notify_all();
            r.secs += job.g.t_total;
            if (r.error && r.errmsg != "interrupted") {
                give_back(r.lo, "rejected by the host checks", r.errmsg);
            } else {
                record(r, " via=gpu");
                if (!r.error) {
                    std::lock_guard<std::mutex> lk(mu);
                    gpuDone++;
                }
            }
            gpuBusy.fetch_sub(1);
        }
    };
#endif
    if (!allowBattery && on_battery()) {
        g_pause.store(true);
        fprintf(stderr, "on battery power: waiting for AC power (--allow-battery to run anyway)\n");
    }
    std::vector<std::thread> th;
#ifdef GILBREATH_GPU
    if (useGpu) {
        gpuBusy.fetch_add(1);
        if (gpuAsync) th.emplace_back(producerAsyncFn);
        else th.emplace_back(producerFn);
        for (unsigned t = 0; t < gpuHost; t++) th.emplace_back(hostFn);
    }
#endif
    for (unsigned t = 0; t < threads; t++) th.emplace_back(workerFn);

    double lastPrint = 0, lastPower = 0;
    for (;;) {
        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        if (!allowBattery && secs_since(t0) - lastPower >= 10) {
            lastPower = secs_since(t0);
            bool b = on_battery();
            if (b != g_pause.load()) {
                g_pause.store(b);
                fprintf(stderr, b ? "on battery power: paused (--allow-battery to run anyway)\n" : "AC power is back: resuming\n");
            }
        }
        bool finished;
        {
            std::lock_guard<std::mutex> lk(mu);
            finished = (done + errors >= pending.size());
        }
        double el = secs_since(t0);
        if (finished || g_stop.load() || el - lastPrint >= progress) {
            std::lock_guard<std::mutex> lk(mu);
            lastPrint = el;
            double rate = el > 0 ? (double)intsDone / el : 0;
            double remain = rate > 0 ? (double)(pending.size() - done) * (double)unit / rate : -1;
            fprintf(stderr, "[%s] %zu/%zu units, %s integers/s, %s primes, max G=%u near %" PRIu64
                            ", max gap %u at %" PRIu64 ", ETA %s%s%s\n",
                    hms(el).c_str(), done, pending.size(), human(rate).c_str(), human((double)primesDone).c_str(),
                    maxLast + 1, maxLastP, maxGap, maxGapP, hms(remain).c_str(),
                    useGpu ? (", " + std::to_string(gpuDone) + " units via GPU").c_str() : "",
                    failures ? "  ** UNCERTIFIED UNITS **" : (g_pause.load() ? "  (paused: on battery)" : ""));
        }
        if (finished || g_stop.load()) break;
        if (gpuGaveUp.load() && threads == 0) {  // nobody left to do the remaining units
            g_stop.store(true);
            break;
        }
    }
    for (auto& t : th) t.join();
    fclose(log);
#ifdef GILBREATH_GPU
    if (useGpu) {
        for (GpuBuf& b : gpuBufs) {
            pipe->hostFree(b.g1);
            pipe->hostFree(b.rd);
        }
        delete pipe;
        fprintf(stderr, "GPU path: %zu units, %zu given back to the CPU threads\n", gpuDone, gpuReturned);
    }
#else
    (void)gpuDone;
    (void)gpuReturned;
    (void)gpuKB;
    (void)gpuDevice;
    (void)gpuVerify;
    (void)gpuScan;
    (void)gpuSmall;
#endif
    if (g_stop.load()) fprintf(stderr, "interrupted; finished units are in the log, rerun the same command to resume\n");
    fprintf(stderr, "done: %zu units this session, %zu not certified, %zu errors.  See `gilbreath report --log %s`\n",
            done, failures, errors, logpath.c_str());
    if (g_stop.load()) return 130;  // so that `run A && run B` does not go on after Ctrl-C
    return (failures || errors) ? 1 : 0;
}

// =============================================================================================
// report: turn the log into the statement that was proved
// =============================================================================================

static const uint64_t PI10[] = {0ULL, 4ULL, 25ULL, 168ULL, 1229ULL, 9592ULL, 78498ULL, 664579ULL, 5761455ULL,
                                50847534ULL, 455052511ULL, 4118054813ULL, 37607912018ULL, 346065536839ULL,
                                3204941750802ULL, 29844570422669ULL, 279238341033925ULL, 2623557157654233ULL,
                                24739954287740860ULL, 234057667276344607ULL};

static bool primecount_pi(uint64_t x, uint64_t* out) {
    char cmd[128];
    snprintf(cmd, sizeof cmd, "primecount %" PRIu64 " 2>/dev/null", x);
    FILE* p = popen(cmd, "r");
    if (!p) return false;
    char buf[128] = {0};
    bool ok = fgets(buf, sizeof buf, p) != nullptr;
    int rc = pclose(p);
    if (!ok || rc != 0 || buf[0] < '0' || buf[0] > '9') return false;
    *out = strtoull(buf, nullptr, 10);
    return true;
}

static bool is_round(uint64_t x) {  // m * 10^k with one leading digit
    if (x == 0) return false;
    while (x % 10 == 0) x /= 10;
    return x < 10;
}

static int cmd_report(int argc, char** argv) {
    std::string logpath = "gilbreath.log";
    uint64_t piEvery = 0;  // check pi(x) with primecount at multiples of this (0: only powers of ten)
    bool piAll = false;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--log" && i + 1 < argc) logpath = argv[++i];
        else if (a == "--pi-every" && i + 1 < argc) piEvery = parse_u64(argv[++i]);
        else if (a == "--pi-all") piAll = true;
        else {
            fprintf(stderr, "unknown option %s\n", a.c_str());
            return 2;
        }
    }
    std::vector<LogUnit> all = read_log(logpath);
    if (all.empty()) {
        printf("no unit records in %s\n", logpath.c_str());
        return 1;
    }
    std::sort(all.begin(), all.end(), [](const LogUnit& a, const LogUnit& b) { return a.lo < b.lo; });
    // Duplicates (same unit computed twice) must agree; uncertified units end the verified prefix.
    std::vector<LogUnit> u;
    size_t dupes = 0, conflicts = 0;
    for (const LogUnit& x : all) {
        if (!u.empty() && u.back().lo == x.lo && u.back().hi == x.hi) {
            dupes++;
            if (u.back().primes != x.primes || u.back().lastbad != x.lastbad || u.back().maxgap != x.maxgap ||
                u.back().ok != x.ok || u.back().psum != x.psum || u.back().badD != x.badD ||
                (u.back().D == x.D && u.back().sumD != x.sumD)) {
                conflicts++;
                printf("CONFLICT: unit [%" PRIu64 ",%" PRIu64 ") was computed twice with different results\n", x.lo, x.hi);
            }
            continue;
        }
        u.push_back(x);
    }
    printf("log %s: %zu unit records (%zu duplicates, %zu conflicts)\n", logpath.c_str(), all.size(), dupes, conflicts);
    if (u[0].lo != 0) printf("WARNING: coverage does not start at 0 (first unit starts at %" PRIu64 ")\n", u[0].lo);

    uint64_t X = u[0].lo, pi = 0, minK = UINT64_MAX;
    uint64_t fpP = 0, fpS = 0, fpB = 0, fpE1 = 0, fpED = 0, maxD = 0;
    bool fpAll = true, sameD = true;
    uint32_t G = 0, mg = 0;
    uint64_t Gp = 0, mgp = 0;
    size_t used = 0;
    double cpu = 0;
    bool havePC = true, piOK = true;
    size_t piChecks = 0;
    printf("\n%22s %18s %6s   %s\n", "x", "pi(x)", "G", "notes");
    for (const LogUnit& x : u) {
        if (x.lo != X) break;  // gap in coverage
        if (!x.ok) {
            printf("unit [%" PRIu64 ",%" PRIu64 ") is NOT certified (kmax=%" PRIu64 " too small); prefix ends here\n", x.lo, x.hi, x.kmax);
            break;
        }
        X = x.hi;
        pi += x.primes;
        cpu += x.secs;
        used++;
        minK = std::min(minK, x.kmax);
        fpP += x.psum;
        fpS += x.sumD;
        fpB += x.badD;
        fpE1 += x.exc1;
        fpED += x.excD;
        fpAll = fpAll && x.hasFP;
        sameD = sameD && x.D == u[0].D;
        maxD = std::max(maxD, x.D);
        std::string notes;
        if (x.lastbad + 1 > G) {
            G = (uint32_t)x.lastbad + 1;
            Gp = x.lastbad_p;
            char b[160];
            snprintf(b, sizeof b, "new max G=%u near %" PRIu64 " (unit max gap %" PRIu64 " at %" PRIu64 ")", G, Gp, x.maxgap, x.maxgap_p);
            notes = b;
        }
        if (x.maxgap > mg) {
            mg = (uint32_t)x.maxgap;
            mgp = x.maxgap_p;
        }
        // pi(x) checks: against the table at powers of ten, against primecount where requested.
        bool pow10 = false;
        int e = 0;
        for (uint64_t t = X; t % 10 == 0; t /= 10) {
            e++;
            if (t == 10) pow10 = true;
        }
        std::string chk;
        if (pow10 && e < (int)(sizeof PI10 / sizeof PI10[0])) {
            piChecks++;
            if (PI10[e] == pi) chk = "pi ok (table)";
            else {
                chk = "PI MISMATCH (table)";
                piOK = false;
            }
        }
        if (havePC && (piAll || (piEvery && X % piEvery == 0))) {
            uint64_t ref;
            if (!primecount_pi(X - 1, &ref)) havePC = false;
            else {
                piChecks++;
                if (ref == pi) chk = chk.empty() ? "pi ok (primecount)" : chk + ", pi ok (primecount)";
                else {
                    chk += " PI MISMATCH (primecount)";
                    piOK = false;
                }
            }
        }
        if (!notes.empty() || is_round(X) || chk.find("MISMATCH") != std::string::npos) {
            if (!chk.empty()) notes += (notes.empty() ? "" : "; ") + chk;
            printf("%22" PRIu64 " %18" PRIu64 " %6u   %s\n", X, pi, G, notes.c_str());
        }
    }
    if (used < u.size()) printf("(%zu further unit records lie beyond the contiguous prefix)\n", u.size() - used);
    if ((piAll || piEvery) && !havePC) printf("WARNING: primecount not available, pi(x) only checked at powers of ten\n");

    int headFail = 0;
    int headRows = (int)std::min<uint64_t>(minK, 100000) + 1;
    bool head = head_check(headRows, &headFail);

    const bool gExact = G > maxD;  // some unit resolved its last bad row (always, beyond ~10^7)
    if (!gExact) G = (uint32_t)maxD;
    printf("\nSummary\n");
    printf("  contiguous certified range : primes p with %" PRIu64 " <= p < %" PRIu64 "  (%zu units, %.1f CPU-hours)\n",
           u[0].lo, X, used, cpu / 3600);
    printf("  number of primes           : %" PRIu64 "%s\n", pi, piOK ? "" : "   ** PI MISMATCH **");
    printf("  pi(x) checks               : %zu, %s\n", piChecks, piOK ? "all ok" : "FAILED");
    printf("  largest prime gap          : %u after %" PRIu64 "\n", mg, mgp);
    if (gExact)
        printf("  G = 1 + last row with d>2  : %u (near %" PRIu64 "), every unit certified up to row %" PRIu64 "\n", G, Gp, minK);
    else
        printf("  G                          : at most %u (the dense depth; range too small to resolve it), certified up to row %" PRIu64 "\n", G, minK);
    printf("  head: d_k(1)=1, k=1..%d   : %s\n", headRows, head ? "ok" : "FAILED");
    if (fpAll && sameD)
        printf("  fingerprint of the range   : psum=%" PRIu64 " sum%" PRIu64 "=%" PRIu64 " bad%" PRIu64 "=%" PRIu64 " gaps>=512: %" PRIu64
               " row-%" PRIu64 " values>=256: %" PRIu64 "\n",
               fpP, u[0].D, fpS, u[0].D, fpB, fpE1, u[0].D, fpED);
    if (u[0].lo == 0 && head && piOK && conflicts == 0 && G <= minK) {
        printf("\n  => row %u of the difference triangle is 1 followed only by 0s and 2s in columns 2..%" PRIu64 ",\n", G, pi);
        printf("     hence d_k(1) = 1 for every k <= %" PRIu64 ": Gilbreath's conjecture holds for all k <= pi(%" PRIu64 ").\n",
               pi + G - 1, X);
        return 0;
    }
    printf("\n  => no complete statement (see warnings above)\n");
    return 1;
}

// =============================================================================================
// unit / probe / table / selftest
// =============================================================================================

static void print_unit(const UnitResult& r, const Params& P) {
    printf("unit [%" PRIu64 ", %" PRIu64 ")\n", r.lo, r.hi);
    printf("  primes %" PRIu64 " (first %" PRIu64 ", last %" PRIu64 "), max gap %u after %" PRIu64 "\n", r.nprimes, r.first,
           r.last, r.maxgap, r.maxgap_p);
    if (r.error) printf("  ERROR: %s\n", r.errmsg.c_str());
    if (r.lastbad == 0) printf("  last row with d>2: below D=%d (not resolved by the fast path)\n", P.D);
    else printf("  last row with d>2: %u  => G = %u, near prime %" PRIu64 "\n", r.lastbad, r.lastbad + 1, r.lastbad_p);
    printf("  certified clean up to row %d: %s\n", P.kmax(), r.ok ? "yes" : "NO");
    printf("  exceptions: %" PRIu64 " gaps >= %u, %" PRIu64 " row-D values >= %u;  bad at row D: %" PRIu64 " (%.3f%%)\n",
           r.n_exc1, 2 * P.exc1, r.n_excD, P.excD, r.n_badD, r.nprimes ? 100.0 * (double)r.n_badD / (double)r.nprimes : 0);
    printf("  fingerprints: psum=%" PRIu64 " sumD=%" PRIu64 "\n", r.psum, r.sumD);
    for (size_t l = 0; l + 1 < P.levels.size(); l++)
        printf("  level %zu rows %4d..%4d: %9" PRIu64 " windows, %12" PRIu64 " cell-steps (%.2f/prime), %8" PRIu64 " survivors\n",
               l, P.levels[l], P.levels[l + 1], r.nwin[l], r.work[l],
               r.nprimes ? (double)r.work[l] / (double)r.nprimes : 0, r.surv[l]);
    double np = (double)std::max<uint64_t>(r.nprimes, 1);
    printf("  time %.3fs = %.2f ns/prime (primes %.2f, dense %.2f, sparse %.2f), %.3g integers/s\n", r.secs,
           r.secs * 1e9 / np, r.t_fill * 1e9 / np, r.t_dense * 1e9 / np, r.t_sparse * 1e9 / np,
           (double)(r.hi - r.lo) / r.secs);
}

static int cmd_unit(int argc, char** argv) {
    Params P;
    std::vector<uint64_t> pos;
    bool naive = false, gpu = false, gpuVerify = false, gpuAsync = false, gpuScan = false;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--naive") naive = true;
        else if (a == "--gpu") gpu = true;
        else if (a == "--gpu-verify") gpu = gpuVerify = true;
        else if (a == "--gpu-async") gpu = gpuAsync = true;
        else if (a == "--gpu-scan") gpu = gpuScan = true;
        else if (a.rfind("--", 0) == 0) {
            if (!common_opt(P, argc, argv, i)) {
                fprintf(stderr, "unknown option %s\n", a.c_str());
                return 2;
            }
        } else pos.push_back(parse_u64(argv[i]));
    }
    if (pos.size() != 2 || pos[1] <= pos[0] || !check_params(P)) {
        fprintf(stderr, "usage: gilbreath unit LO HI [--naive] [--gpu] [--D n] [--levels a,b,..]\n");
        return 2;
    }
    apply_sieve_size();
    Worker wk(P);
    UnitResult r;
    if (gpu) {
#ifdef GILBREATH_GPU
        GpuPipe::Config gc;
        gc.D = P.D;
        gc.kmax = P.kmax();
        gc.minLo = pos[0];
        gc.maxHi = pos[1];
        gc.maxSpan = pos[1] - pos[0];
        gc.verify = gpuVerify;
        gc.asyncCopy = gpuAsync;
        gc.lgBuckets = !gpuScan;
        std::string err;
        GpuPipe* pipe = GpuPipe::create(gc, err);
        if (!pipe) {
            fprintf(stderr, "--gpu: %s\n", err.c_str());
            return 1;
        }
        printf("GPU: %s\n", pipe->describe().c_str());
        uint8_t* g1 = pipe->hostAlloc();
        uint8_t* rd = pipe->hostAlloc();
        GpuUnit g;
        if (!g1 || !rd || !pipe->compute(pos[0], pos[1], g1, rd, g, err)) {
            fprintf(stderr, "--gpu: %s\n", err.empty() ? "out of memory" : err.c_str());
            return 1;
        }
        r = wk.run_arrays(array_unit(g, g1, rd));
        printf("  device: sieve %.3f, count %.3f, gaps %.3f, second sieve %.3f, dense %.3f, copy %.3f = %.3f s;  host: %.3f s\n",
               g.t_sieve, g.t_count, g.t_extract, g.t_verify, g.t_dense, g.t_copy, g.t_total, r.secs);
        r.secs += g.t_total;
        pipe->hostFree(g1);
        pipe->hostFree(rd);
        delete pipe;
#else
        (void)gpuVerify;
        (void)gpuAsync;
        (void)gpuScan;
        fprintf(stderr, "this binary has no GPU path; build it on the GPU machine with `make -C gpu` (see README.md)\n");
        return 2;
#endif
    } else {
        r = wk.run(pos[0], pos[1]);
    }
    print_unit(r, P);
    if (naive) {
        NaiveResult nr = naive_unit(pos[0], pos[1], P);
        printf("  reference: primes %" PRIu64 ", last bad row %u, certified %s, max gap %u\n", nr.nprimes, nr.lastbad,
               nr.ok ? "yes" : "NO", nr.maxgap);
        printf("  reference fingerprints: psum=%" PRIu64 " sumD=%" PRIu64 " badD=%" PRIu64 " exc1=%" PRIu64 " excD=%" PRIu64 "  %s\n",
               nr.psum, nr.sumD, nr.badD, nr.exc1, nr.excD,
               (nr.psum == r.psum && nr.sumD == r.sumD && nr.badD == r.n_badD && nr.exc1 == r.n_exc1 &&
                (P.excD != 256 || nr.excD == r.n_excD)) ? "(match)" : "(MISMATCH)");
    }
    return r.error ? 1 : 0;
}

// The finite triangle of all primes in [p-radius, p+radius]: number of difference steps until
// only 0s and 2s remain (this is what the published "local" G values near big gaps are).
static int cmd_probe(int argc, char** argv) {
    uint64_t radius = 100000;
    std::vector<uint64_t> ps;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--radius" && i + 1 < argc) radius = parse_u64(argv[++i]);
        else ps.push_back(parse_u64(argv[i]));
    }
    if (ps.empty()) {
        fprintf(stderr, "usage: gilbreath probe P [P ...] [--radius R]\n");
        return 2;
    }
    for (uint64_t p : ps) {
        std::vector<uint64_t> pr;
        uint64_t a = p > radius ? p - radius : 0, b = p + radius;
        primesieve::generate_primes(a, b, &pr);
        if (pr.size() < 3) {
            printf("%" PRIu64 ": too few primes\n", p);
            continue;
        }
        size_t i0 = pr[0] == 2 ? 1 : 0;
        std::vector<uint32_t> h;
        uint32_t mg = 0;
        uint64_t mgp = 0;
        for (size_t i = i0; i + 1 < pr.size(); i++) {
            uint32_t g = (uint32_t)(pr[i + 1] - pr[i]);
            if (g > mg) {
                mg = g;
                mgp = pr[i];
            }
            h.push_back(g / 2);
        }
        size_t len = h.size();
        int k = 1, G = -1;
        for (;; k++) {
            bool any = false;
            for (size_t i = 0; i < len; i++)
                if (h[i] >= 2) {
                    any = true;
                    break;
                }
            if (!any) {
                G = k;
                break;
            }
            if (len <= 1) break;
            for (size_t i = 0; i + 1 < len; i++) h[i] = h[i] > h[i + 1] ? h[i] - h[i + 1] : h[i + 1] - h[i];
            len--;
        }
        printf("%" PRIu64 ": %zu primes in [p-%" PRIu64 ", p+%" PRIu64 "], max gap %u after %" PRIu64 ", ", p, pr.size(), radius, radius, mg, mgp);
        if (G > 0) printf("G = %d (row %d of the finite triangle, %zu entries, is all 0/2)\n", G, G, len);
        else printf("triangle exhausted before it became clean (increase --radius)\n");
    }
    return 0;
}

// Exact G(pi(x)) for small x by brute force on the whole triangle (reference for Odlyzko's Table 2).
static int cmd_table(int argc, char** argv) {
    uint64_t X = 100000000ULL;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--to" && i + 1 < argc) X = parse_u64(argv[++i]);
    }
    const int KM = 1200;
    std::vector<uint16_t> h;
    std::vector<uint64_t> mile, milePi;  // x = 10^j and pi(x)
    {
        primesieve::iterator it(3, X + 1000000);
        uint64_t prev = it.next_prime(), cnt = 2, nextMile = 100;  // cnt = primes <= prev
        size_t extra = 0;
        for (;;) {
            uint64_t q = it.next_prime();
            while (q > nextMile && nextMile <= X) {
                mile.push_back(nextMile);
                milePi.push_back(cnt);
                nextMile *= 10;
            }
            h.push_back((uint16_t)((q - prev) / 2));
            prev = q;
            cnt++;
            if (q > X && ++extra >= (size_t)KM + 2) break;
        }
    }
    // firstBad[k] = smallest local column (0 <-> n=2) with d_k > 2, or len if none.
    std::vector<uint64_t> firstBad(1, 0);
    size_t len = h.size();
    for (int k = 1; k <= KM; k++) {
        size_t fb = len;
        for (size_t i = 0; i < len; i++)
            if (h[i] >= 2) {
                fb = i;
                break;
            }
        firstBad.push_back(fb == len ? UINT64_MAX : fb);
        if (fb == len) break;
        abd16_inplace_max(h.data(), len - 1);
        len--;
    }
    printf("%14s %14s %10s %10s %10s\n", "x", "pi(x)", "G_col", "G_row", "G_finite");
    for (size_t m = 0; m < mile.size(); m++) {
        uint64_t N = milePi[m];
        // column-wise: 1 + last row with a bad entry among the columns n = 2..N  (local 0..N-2)
        // row-wise   : first row that is clean on the columns n = 2..N
        // finite     : first row k whose N-k entries (only primes <= x used) are clean
        int gcol = 1, grow = -1, gfin = -1;
        for (size_t k = 1; k < firstBad.size(); k++) {
            bool badCol = firstBad[k] != UINT64_MAX && firstBad[k] <= N - 2;
            if (badCol) gcol = (int)k + 1;
            if (!badCol && grow < 0) grow = (int)k;
            bool badFin = firstBad[k] != UINT64_MAX && N >= k + 2 && firstBad[k] <= N - k - 2;
            if (!badFin && gfin < 0) gfin = (int)k;
        }
        printf("%14" PRIu64 " %14" PRIu64 " %10d %10d %10d\n", mile[m], N, gcol, grow, gfin);
    }
    return 0;
}

// =============================================================================================
// Sequences (OEIS): brute-force views of the triangle
//
//   A000232(k) = (position of the first term > 2 in row d_k) - 1
//   b(m)       = last row in which the m-th antidiagonal d_1(m), d_2(m-1), ..., d_m(1) has a
//                term > 2 (0 if none).  The m-th antidiagonal is what appending prime(m+1) adds.
//                Running maximum of b = A402424; positions of its records = A001549.
// =============================================================================================

// A000232 for every row that has a term > 2 among the columns computable from the primes <= X.
static int cmd_rows(int argc, char** argv) {
    uint64_t X = 1000000000ULL;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--to" && i + 1 < argc) X = parse_u64(argv[++i]);
    }
    std::vector<uint16_t> h;
    {
        primesieve::iterator it(3, X + 1000000);
        uint64_t prev = it.next_prime();
        for (;;) {
            uint64_t q = it.next_prime();
            if (q > X) break;
            h.push_back((uint16_t)((q - prev) / 2));
            prev = q;
        }
    }
    size_t len = h.size();
    for (int k = 1; len > 1; k++) {
        size_t fb = len;
        for (size_t i = 0; i < len; i++)
            if (h[i] >= 2) {
                fb = i;
                break;
            }
        if (fb == len) break;  // no term > 2 left in range; later rows have none either
        printf("%d %zu\n", k, fb + 1);
        abd16_inplace_max(h.data(), len - 1);
        len--;
    }
    return 0;
}

// b(m) for m = 1..N by brute force, with its records.
static int cmd_diag(int argc, char** argv) {
    uint64_t N = 100000;
    int show = 100;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--n" && i + 1 < argc) N = parse_u64(argv[++i]);
        else if (a == "--show" && i + 1 < argc) show = atoi(argv[++i]);
    }
    std::vector<uint64_t> pr;
    primesieve::generate_n_primes(N + 1, &pr);
    std::vector<uint16_t> h(N - 1);  // h[i] <-> gap i+2
    for (uint64_t i = 0; i + 1 < N; i++) h[i] = (uint16_t)((pr[i + 2] - pr[i + 1]) / 2);
    std::vector<uint16_t> b(N + 1, 0), cnt(N + 1, 0);
    size_t len = h.size();
    for (int k = 1; len > 0; k++) {
        bool any = false;
        for (size_t i = 0; i < len; i++)
            if (h[i] >= 2) {  // entry (k, column i+2) lies on antidiagonal i+k+1
                b[i + (size_t)k + 1] = (uint16_t)k;
                cnt[i + (size_t)k + 1]++;
                any = true;
            }
        if (!any || len == 1) break;
        abd16_inplace_max(h.data(), len - 1);
        len--;
    }
    printf("b(1..%d):", show);
    for (int m = 1; m <= show && (uint64_t)m <= N; m++) printf(" %u", b[m]);
    printf("\ncount of terms > 2 on antidiagonal 1..%d:", show);
    for (int m = 1; m <= show && (uint64_t)m <= N; m++) printf(" %u", cnt[m]);
    printf("\nrecords of b (m, prime(m), b):\n");
    unsigned mx = 0, nrec = 0;
    for (uint64_t m = 1; m <= N; m++)
        if (b[m] > mx) {
            mx = b[m];
            nrec++;
            printf("  %" PRIu64 " %" PRIu64 " %u\n", m, pr[m - 1], mx);
        }
    printf("%u records; running maximum at n = 10^j:", nrec);
    mx = 0;
    uint64_t next = 10;
    for (uint64_t m = 1; m <= N; m++) {
        if (b[m] > mx) mx = b[m];
        if (m == next) {
            printf(" %u", mx);
            next *= 10;
        }
    }
    printf("\n");
    return 0;
}

// b(m) for the antidiagonal ending at the gap that follows each given prime.
static int cmd_gapdepth(int argc, char** argv) {
    size_t W = 6000;
    std::vector<uint64_t> ps;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--window" && i + 1 < argc) W = (size_t)parse_u64(argv[++i]);
        else ps.push_back(parse_u64(argv[i]));
    }
    for (uint64_t p : ps) {
        std::vector<uint64_t> pr;  // ascending: up to W primes below p, then p, then the next prime
        {
            primesieve::iterator it(p, p > 400000 ? p - 400000 : 0);
            for (size_t i = 0; i <= W; i++) {
                uint64_t q = it.prev_prime();
                if (q == 0) break;
                pr.push_back(q);
                if (q == 2) break;
            }
            std::reverse(pr.begin(), pr.end());
            primesieve::iterator it2(p + 1, p + 100000);
            pr.push_back(it2.next_prime());
        }
        if (pr.size() < 2 || pr[pr.size() - 2] != p) {
            printf("%" PRIu64 ": not a prime\n", p);
            continue;
        }
        std::vector<uint32_t> g(pr.size() - 1);
        for (size_t i = 0; i + 1 < pr.size(); i++) g[i] = (uint32_t)(pr[i + 1] - pr[i]);
        const uint32_t gap = g.back();
        size_t len = g.size();
        unsigned depth = 0, count = 0;
        bool truncated = false;
        for (unsigned k = 1;; k++) {
            if (g[len - 1] > 2) {
                depth = k;
                count++;
                if (len == 1 && pr[0] != 2) truncated = true;
            }
            if (len == 1) break;
            for (size_t i = 0; i + 1 < len; i++) g[i] = g[i] > g[i + 1] ? g[i] - g[i + 1] : g[i + 1] - g[i];
            len--;
        }
        printf("%" PRIu64 " gap %u: last row with a term > 2 on its antidiagonal = %u (%u such terms)%s\n", p, gap, depth, count,
               truncated ? "  [window too small]" : "");
    }
    return 0;
}

// Rows 1 and D of a unit by plain scalar code, in the form Worker::run_arrays expects (what the
// GPU path delivers).  Used by selftest.
struct ArrayRef {
    ArrayUnit U;
    std::vector<uint8_t> g1, rd;
};
static void make_arrays(uint64_t lo, uint64_t hi, const Params& P, ArrayRef& A) {
    const uint64_t Kx = (uint64_t)P.kmax();
    A.U = ArrayUnit();
    A.U.lo = lo;
    A.U.hi = hi;
    std::vector<uint64_t> pr;
    primesieve::iterator it(std::max<uint64_t>(lo, 3));
    uint64_t M = 0;
    for (bool known = false;;) {
        uint64_t q = it.next_prime();
        if (!known && q >= hi) {
            known = true;
            M = pr.size();
            if (M == 0) return;
        }
        pr.push_back(q);
        if (known && pr.size() == M + Kx) break;
    }
    A.U.M = M;
    A.U.first = pr[0];
    A.U.lastStream = pr.back();
    for (uint64_t i = 0; i < M; i++) A.U.psum += pr[i];
    const size_t nG = pr.size() - 1;
    A.g1.resize(nG);
    for (size_t i = 0; i < nG; i++) {
        uint64_t h = (pr[i + 1] - pr[i]) / 2;
        A.g1[i] = (uint8_t)h;
        if (h >= 256) A.U.exc.push_back({i, (uint32_t)h});
    }
    A.rd = A.g1;
    for (int s = 1; s < P.D; s++)
        for (size_t i = 0; i + (size_t)s < nG; i++) A.rd[i] = ad8(A.rd[i], A.rd[i + 1]);
    A.rd.resize(nG - (size_t)(P.D - 1));
    for (uint8_t v : A.rd) A.U.rdSum += v;
    A.U.g1 = A.g1.data();
    A.U.rd = A.rd.data();
}

// Streaming and array mode must agree on everything except lastbad_p, which the streaming mode
// only knows up to the start of a batch of primes.
static bool same_result(const UnitResult& a, const UnitResult& b) {
    return a.error == b.error && a.nprimes == b.nprimes && a.first == b.first && a.last == b.last && a.maxgap == b.maxgap &&
           a.maxgap_p == b.maxgap_p && a.lastbad == b.lastbad && a.ok == b.ok && a.psum == b.psum && a.sumD == b.sumD &&
           a.n_badD == b.n_badD && a.n_exc1 == b.n_exc1 && a.n_excD == b.n_excD && a.lastbad_p <= b.lastbad_p &&
           (a.lastbad_p == 0) == (b.lastbad_p == 0);
}
static void print_result(const char* tag, const UnitResult& r) {
    printf("  %s: primes=%" PRIu64 " first=%" PRIu64 " last=%" PRIu64 " maxgap=%u maxgap_p=%" PRIu64 " lastbad=%u lastbad_p=%" PRIu64
           " ok=%d psum=%" PRIu64 " sumD=%" PRIu64 " badD=%" PRIu64 " exc1=%" PRIu64 " excD=%" PRIu64 " err=%s\n",
           tag, r.nprimes, r.first, r.last, r.maxgap, r.maxgap_p, r.lastbad, r.lastbad_p, r.ok, r.psum, r.sumD, r.n_badD, r.n_exc1,
           r.n_excD, r.errmsg.c_str());
}

static int cmd_selftest(int argc, char** argv) {
    int iters = 300;
    uint64_t seed = 12345;
    for (int i = 2; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--iters" && i + 1 < argc) iters = atoi(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = parse_u64(argv[++i]);
    }
    std::mt19937_64 rng(seed);
    auto rnd = [&](uint64_t lo, uint64_t hi) { return lo + rng() % (hi - lo + 1); };

    // 1. kernels against scalar definitions
    if (const char* bad = kernel_selftest(seed, 20000)) {
        printf("FAIL kernel %s (%s)\n", bad, kernel_backend());
        return 1;
    }
    printf("kernels (%s): ok\n", kernel_backend());

    // 2. whole units with randomised geometry against the reference implementation, and
    // 3. the array mode (rows 1 and D made by scalar code) against the streaming mode
    uint64_t nExc1 = 0, nExcD = 0, nWin = 0, nFailK = 0, nBelowD = 0, nPrimes = 0;
    uint64_t arrUnits = 0, arrExc1 = 0, arrExcD = 0, arrCaught = 0;
    auto array_check = [&](uint64_t lo, uint64_t hi, Params P2, const UnitResult* streaming, bool damage) -> bool {
        P2.exc1 = 256;
        Worker w2(P2);
        UnitResult s = streaming ? *streaming : w2.run(lo, hi);
        ArrayRef A;
        make_arrays(lo, hi, P2, A);
        const ArrayRef A0 = A;  // run_arrays patches row D in place
        UnitResult r = w2.run_arrays(A.U);
        if (!same_result(s, r)) {
            printf("FAIL array mode: unit [%" PRIu64 ",%" PRIu64 ") D=%d block=%u tile=%u excD=%u levels=", lo, hi, P2.D, P2.block,
                   P2.tile, P2.excD);
            for (int x : P2.levels) printf("%d,", x);
            printf("\n");
            print_result("streaming", s);
            print_result("arrays   ", r);
            return false;
        }
        arrUnits++;
        arrExc1 += r.n_exc1;
        arrExcD += r.n_excD;
        // Damaged input must be noticed: any bit of row 1 (owned part) or of row D, and each of
        // the four numbers that come with the arrays.
        if (damage && A.U.M >= 2) {
            const size_t nD = A.rd.size();
            for (int k = 0; k < 7; k++) {
                ArrayRef B = A0;
                B.U.g1 = B.g1.data();
                B.U.rd = B.rd.data();
                if (k == 0) B.g1[rnd(0, B.U.M - 1)] ^= (uint8_t)(1u << rnd(0, 7));
                if (k == 1) B.rd[rnd(0, nD - 1)] ^= 1;
                if (k == 2) B.U.M += rnd(0, 1) ? 1 : (uint64_t)-1;
                if (k == 3) B.U.psum += 2;
                if (k == 4) B.U.lastStream += 2;
                if (k == 5) B.rd[rnd(0, nD - 1)] ^= (uint8_t)(1u << rnd(1, 7));
                if (k == 6) B.U.rdSum += 1;
                UnitResult d = w2.run_arrays(B.U);
                if (!d.error) {
                    printf("FAIL array mode: damage of kind %d in unit [%" PRIu64 ",%" PRIu64 ") was not noticed\n", k, lo, hi);
                    return false;
                }
                arrCaught++;
            }
        }
        return true;
    };
    for (int t = 0; t < iters; t++) {
        Params P;
        static const int Ds[] = {4, 8, 16, 32, 64};
        P.D = Ds[rnd(0, 4)];
        P.levels.clear();
        P.levels.push_back(P.D);
        int nl = (int)rnd(0, 6), r = P.D;
        for (int i = 0; i < nl; i++) {
            r += (int)rnd(1, 40) << rnd(0, 3);
            P.levels.push_back(r);
        }
        P.block = (uint32_t)rnd(1, 6000);
        P.tile = (uint32_t)rnd(1, 3000);
        static const uint32_t Es[] = {2, 3, 4, 8, 16, 32, 64, 256, 256};
        P.exc1 = Es[rnd(0, 8)];
        P.excD = Es[rnd(0, 8)];
        if (!check_params(P)) return 1;
        int e = (int)rnd(0, 18);
        uint64_t lo = e == 0 ? rnd(0, 20) : (uint64_t)(std::pow(10.0, (double)e) * (1.0 + (double)rnd(0, 8000) / 1000.0));
        uint64_t span = rnd(1, 40) * (uint64_t)std::pow(10.0, (double)rnd(1, 5));
        if (e >= 17 && lo > 17000000000000000000ULL) lo = 17000000000000000000ULL;
        uint64_t hi = lo + span;
        Worker wk(P);
        UnitResult a = wk.run(lo, hi);
        NaiveResult b = naive_unit(lo, hi, P);
        uint32_t expectLast = b.lastbad >= (uint32_t)P.D ? b.lastbad : 0;
        bool same = !a.error && a.nprimes == b.nprimes && a.ok == b.ok && a.lastbad == expectLast &&
                    (a.nprimes <= 1 || a.maxgap == b.maxgap || (lo <= 2 && a.nprimes == 2)) &&
                    a.psum == b.psum && a.sumD == b.sumD && a.n_badD == b.badD && a.n_exc1 == b.exc1 &&
                    (P.excD != 256 || a.n_excD == b.excD);
        if (!same) {
            printf("FAIL iter %d: unit [%" PRIu64 ",%" PRIu64 ") D=%d block=%u tile=%u exc1=%u excD=%u levels=", t, lo, hi,
                   P.D, P.block, P.tile, P.exc1, P.excD);
            for (int x : P.levels) printf("%d,", x);
            printf("\n  fast: primes=%" PRIu64 " lastbad=%u ok=%d maxgap=%u psum=%" PRIu64 " sumD=%" PRIu64 " badD=%" PRIu64
                   " exc1=%" PRIu64 " excD=%" PRIu64 " err=%s\n  ref : primes=%" PRIu64 " lastbad=%u ok=%d maxgap=%u psum=%" PRIu64
                   " sumD=%" PRIu64 " badD=%" PRIu64 " exc1=%" PRIu64 " excD=%" PRIu64 "\n",
                   a.nprimes, a.lastbad, a.ok, a.maxgap, a.psum, a.sumD, a.n_badD, a.n_exc1, a.n_excD, a.errmsg.c_str(),
                   b.nprimes, b.lastbad, b.ok, b.maxgap, b.psum, b.sumD, b.badD, b.exc1, b.excD);
            return 1;
        }
        nExc1 += a.n_exc1;
        nExcD += a.n_excD;
        nPrimes += a.nprimes;
        for (int l = 0; l < MAXLEV; l++) nWin += a.nwin[l];
        if (!a.ok) nFailK++;
        if (expectLast == 0) nBelowD++;
        if (t % 2 == 0 && !array_check(lo, hi, P, P.exc1 == 256 ? &a : nullptr, t % 8 == 0)) return 1;
    }
    printf("units: %d random units ok (%" PRIu64 " primes, %" PRIu64 " row-1 exceptions, %" PRIu64 " row-D exceptions, %" PRIu64
           " windows, %" PRIu64 " with depth > kmax, %" PRIu64 " with depth < D)\n",
           iters, nPrimes, nExc1, nExcD, nWin, nFailK, nBelowD);

    // Array mode around large prime gaps, where gaps >= 512 (the exception list) really occur.
    static const uint64_t bigGaps[] = {304599508537ULL,       416608695821ULL,       1346294310749ULL,     1408695493609ULL,
                                       2614941710599ULL,      7177162611713ULL,      19581334192423ULL,    218209405436543ULL,
                                       1693182318746371ULL,   43841547845541059ULL,  80873624627234849ULL, 804212830686677669ULL,
                                       1425172824437699411ULL};
    for (int t = 0; t < std::max(iters / 6, 13); t++) {
        Params P;
        static const int Ds[] = {4, 16, 64, 128, 128};
        P.D = Ds[rnd(0, 4)];
        P.levels.clear();
        P.levels.push_back(P.D);
        for (int r = P.D, j = std::max(P.D / 2, 16); r < (int)rnd(300, 2200);) {
            r += j;
            j *= 2;
            P.levels.push_back(r);
        }
        P.block = (uint32_t)rnd(100, 20000);
        P.tile = (uint32_t)rnd(100, 9000);
        static const uint32_t Es[] = {16, 64, 256, 256};
        P.excD = Es[rnd(0, 3)];
        if (!check_params(P)) return 1;
        const uint64_t g = bigGaps[(size_t)t % (sizeof bigGaps / sizeof bigGaps[0])];
        uint64_t lo = g - rnd(0, 200000), hi = lo + rnd(1, 40) * (uint64_t)std::pow(10.0, (double)rnd(3, 5));
        if (!array_check(lo, hi, P, nullptr, t % 4 == 0)) return 1;
    }
    printf("array mode: %" PRIu64 " units identical to streaming (%" PRIu64 " gaps >= 512, %" PRIu64 " row-D exceptions), %" PRIu64
           " damaged inputs all rejected\n",
           arrUnits, arrExc1, arrExcD, arrCaught);
    if (arrExc1 == 0) {
        printf("FAIL array mode: no gap >= 512 was exercised\n");
        return 1;
    }
    return 0;
}

static void usage() {
    fprintf(stderr,
            "gilbreath -- verify the Proth-Gilbreath conjecture (Odlyzko's method)\n\n"
            "  gilbreath run --to X [--from X0] [--unit 1e11] [--threads N] [--log FILE] [--allow-battery]\n"
            "                [--stride N --offset K] [--gpu | --gpu-verify | --gpu-async] [--gpu-scan] [--gpu-host N]\n"
            "        verify all primes in [X0,X); resumable, one log line per unit; pauses on battery.\n"
            "        With --stride N --offset K only every N-th unit is taken, so N machines given\n"
            "        offsets 0..N-1 advance the same frontier together; --offset 0,5 takes two shares.\n"
            "        --gpu (only in the build made by gpu/Makefile): an NVIDIA GPU sieves and prepares\n"
            "        units next to the CPU threads; --gpu-verify makes it sieve each of them twice;\n"
            "        --gpu-async (for a GPU with memory of its own) copies each unit to the host while\n"
            "        the next one is sieved; --gpu-scan sieves the large primes with CUDASieve's own\n"
            "        kernel instead of the time-ordered buckets (slower, same result); --gpu-small N\n"
            "        gives CUDASieve's block sieve the first N sieving primes (default 8192).\n"
            "  gilbreath report [--log FILE] [--pi-every X | --pi-all]\n"
            "        summarise a log: verified range, pi(x) checks, record depths, final statement\n"
            "  gilbreath unit LO HI [--naive] [--gpu]  one unit, with timing and statistics\n"
            "  gilbreath probe P [...] [--radius R]  finite triangle around P (local G near a big gap)\n"
            "  gilbreath table [--to 1e9]          brute-force G(pi(10^j)) for small j\n"
            "  gilbreath selftest [--iters N]      randomised comparison with a reference implementation\n"
            "  gilbreath rows [--to 1e9]           OEIS A000232 by brute force (first term > 2 in each row)\n"
            "  gilbreath diag [--n 1e5]            last row with a term > 2 on each antidiagonal, and its records\n"
            "  gilbreath gapdepth P [P ...]        the same for the antidiagonal ending at the gap after prime P\n\n"
            "  tuning: --D n --levels a,b,c --block n --tile n --sieve-kb n\n");
}

int main(int argc, char** argv) {
    if (argc < 2) {
        usage();
        return 2;
    }
    std::string cmd = argv[1];
    if (cmd == "run") return cmd_run(argc, argv);
    if (cmd == "report") return cmd_report(argc, argv);
    if (cmd == "unit") return cmd_unit(argc, argv);
    if (cmd == "probe") return cmd_probe(argc, argv);
    if (cmd == "table") return cmd_table(argc, argv);
    if (cmd == "selftest") return cmd_selftest(argc, argv);
    if (cmd == "rows") return cmd_rows(argc, argv);
    if (cmd == "diag") return cmd_diag(argc, argv);
    if (cmd == "gapdepth") return cmd_gapdepth(argc, argv);
    usage();
    return 2;
}
