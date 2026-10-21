// a174862.cpp — CPU scanner for OEIS A174862.
//
// a(n) = smallest prime p such that S(p) = sum of q^2 over all primes q <= p is divisible by 10^n.
//
// THEORY OF OPERATION
// -------------------
// We walk the primes in increasing order, keep the running sum S(p) and look at its trailing
// decimal zeros. Only S mod 10^18 is ever needed: a hit "v = number of trailing zeros of
// S(p) mod 10^18" (capped at 18) settles every n <= 18. The search reports every prime with
// v >= record_min; a(n) is then the first reported prime with v >= n.
//
// Parallelism. A prefix sum is inherently sequential, so the range [pos, stop) is processed in
// "blocks" made of "chunks". Each chunk is handled by one thread, in two passes:
//   pass 1: every chunk computes its own sum of p^2 (mod 10^18), with no knowledge of its start;
//   then:   a cheap serial prefix over the chunk sums gives every chunk its starting offset S;
//   pass 2: every chunk rescans its primes, starting from that offset, and tests each prefix.
// Sieving twice costs 2x, but both passes are embarrassingly parallel. The coordinator (coord.py)
// exploits the split further. It runs pass 1 alone ("P1": record_min = 0) far ahead of the scan
// frontier, stores the per-chunk sums in a cache file ($CSUMS), and later runs pass 2 ("P2") with
// the cache loaded, so pass 1 is skipped there.
//
// Arithmetic. Inside a chunk the running value is kept EXACTLY in a 192-bit accumulator
// (offset < 10^18 plus a sum of p^2 < 2^128 each; a chunk of 10^10 numbers near 10^17 sums to
// ~10^42 < 2^192). Testing "S == 0 mod 10^n" for every prime would need a 192-bit reduction per
// prime. Instead a 2-adic pre-filter is used. 10^18 = 2^18 * 5^18, so the low k <= 18 bits of the
// exact accumulator equal the low k bits of the true S (the accumulator differs from S by a
// multiple of 10^18). A prime can only be a hit with v >= record_min if those low min(record_min,
// 18) bits are zero, which passes about 1 prime in 2^record_min. Only those get the full
// mod-10^18 reduction.
//
// USAGE
//   a174862 <state_file> <stop> <chunk> <block> <threads> <record_min>
//     state_file  "pos S": S = sum of q^2 over primes q < pos, mod 10^18. It is read at start
//                 (missing file = start at 0) and rewritten atomically after every block.
//     stop        scan primes in [pos, stop)
//     chunk       numbers per chunk (one thread works on one chunk at a time; 1e10 in production)
//     block       numbers per block (state file / output granularity; 5e13 in production)
//     threads     worker threads
//     record_min  0 = pass-1-only (prints "RANGE_END pos D_TOTAL S"; start with S = 0 to get the
//                 range sum D); otherwise print "HIT p=.. v=.." for every prime with v >= record_min.
//   env CSUMS=<file>  chunk-sum cache, lines "lo hi sum". Pass-1-only mode appends to it; other
//                 modes load it and reuse matching chunks in pass 1.
// Output: hits on stdout (sorted, per block); progress ("start", "loaded", "block done") on stderr.
// coord.py parses these lines, so keep their format stable.
#include <primesieve.hpp>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <mutex>
#include <thread>
#include <vector>
#include <algorithm>
#include <chrono>
#include <unordered_map>
#include <utility>

typedef unsigned __int128 u128;
static const uint64_t M18 = 1000000000000000000ULL;
static uint64_t P128;  // 2^128 mod 10^18, set in main()

// Exact 192-bit unsigned accumulator: value = hi * 2^128 + lo.
struct Acc { u128 lo; uint64_t hi; };

// a += x (x < 2^128), propagating the carry into the top 64 bits.
static inline void add(Acc& a, u128 x) { a.lo += x; a.hi += (a.lo < x); }

// Value of the accumulator mod 10^18. hi * (2^128 mod 10^18) < 2^124, so the sum fits in 128 bits.
static inline uint64_t mod18(const Acc& a) {
  u128 r = (u128)a.hi * P128 + (a.lo % M18);
  return (uint64_t)(r % M18);
}

// Number of trailing decimal zeros of a residue mod 10^18 ("v"); 0 counts as 18 (at least 18).
static int tzdec(uint64_t r) {
  if (r == 0) return 18;
  int v = 0;
  while (r % 10 == 0) { r /= 10; v++; }
  return v;
}

struct Hit { uint64_t p; int v; };

// Call f(p) for every prime p in [lo, hi), in increasing order. Uses primesieve's buffered
// iterator interface directly (generate_next_primes fills it.primes_[0..size_)), which is much
// faster than calling next_prime() per prime.
template <class F>
static void for_primes(uint64_t lo, uint64_t hi, F f) {
  primesieve::iterator it(lo, hi);
  it.generate_next_primes();
  for (;;) {
    const uint64_t* pr = it.primes_;
    size_t n = it.size_;
    for (size_t i = 0; i < n; i++) {
      uint64_t p = pr[i];
      if (p >= hi) return;
      f(p);
    }
    it.generate_next_primes();
  }
}

// Atomically replace the state file with "pos S" (write a temp file, then rename).
static void save_state(const char* sf, uint64_t pos, uint64_t S) {
  char tmp[1024];
  snprintf(tmp, sizeof tmp, "%s.tmp", sf);
  FILE* f = fopen(tmp, "w");
  if (!f) { perror(tmp); exit(4); }
  fprintf(f, "%llu %llu\n", (unsigned long long)pos, (unsigned long long)S);
  fclose(f);
  if (rename(tmp, sf) != 0) { perror(sf); exit(4); }
}

int main(int argc, char** argv) {
  if (argc < 7) { fprintf(stderr, "usage: a174862 <state_file> <stop> <chunk> <block> <threads> <record_min>\n"); return 1; }
  const char* sf = argv[1];
  uint64_t stop = strtoull(argv[2], 0, 10);
  uint64_t chunk = strtoull(argv[3], 0, 10);
  uint64_t block = strtoull(argv[4], 0, 10);
  int T = std::max(1, atoi(argv[5]));
  int rmin = atoi(argv[6]);
  if (chunk == 0 || block == 0 || rmin < 0) { fprintf(stderr, "chunk and block must be > 0, record_min >= 0\n"); return 1; }
  // 2-adic pre-filter: only the low 18 bits of the accumulator are congruent to the true S
  // (2^18 | 10^18), so never test more than 18 bits.
  uint64_t mask = (1ULL << std::min(rmin, 18)) - 1;

  u128 t = ((u128)1 << 64) % M18; t = (t * (((u128)1 << 64) % M18)) % M18; P128 = (uint64_t)t;

  // State file: missing = start at 0; present but unreadable = error (never silently restart).
  uint64_t pos = 0, S = 0;
  if (FILE* f = fopen(sf, "r")) {
    if (fscanf(f, "%llu %llu", (unsigned long long*)&pos, (unsigned long long*)&S) != 2) { fprintf(stderr, "cannot parse state file %s\n", sf); return 1; }
    fclose(f);
  }
  // Optional chunk-sum cache (env CSUMS): lines "lo hi sum". Pass-1-only mode appends to it;
  // the other modes reuse cached chunks in pass 1.
  const char* cpath = getenv("CSUMS");
  std::unordered_map<uint64_t, std::pair<uint64_t, uint64_t>> cache;
  if (cpath) if (FILE* f = fopen(cpath, "r")) {
    unsigned long long a, b, c;
    while (fscanf(f, "%llu %llu %llu", &a, &b, &c) == 3) cache[a] = {b, c};
    fclose(f);
    fprintf(stderr, "loaded %zu cached chunk sums\n", cache.size());
  }
  fprintf(stderr, "start pos=%llu S=%llu\n", (unsigned long long)pos, (unsigned long long)S);

  while (pos < stop) {
    auto t0 = std::chrono::steady_clock::now();
    uint64_t bend = std::min(stop, pos + block);
    size_t nc = (bend - pos + chunk - 1) / chunk;
    std::vector<uint64_t> csum(nc);
    std::vector<Hit> hits;
    std::mutex mu;
    auto lo_of = [&](size_t c) { return pos + c * chunk; };
    auto hi_of = [&](size_t c) { return std::min(bend, pos + (c + 1) * chunk); };

    // Pass 1: each worker claims chunks from a shared counter and computes the chunk's
    // sum of p^2 mod 10^18 (or takes it from the cache if lo and hi both match).
    std::atomic<size_t> next(0);
    auto w1 = [&]() {
      for (size_t c; (c = next++) < nc;) {
        auto ci = cache.find(lo_of(c));
        if (ci != cache.end() && ci->second.first == hi_of(c)) { csum[c] = ci->second.second; continue; }
        Acc a{0, 0};
        for_primes(lo_of(c), hi_of(c), [&](uint64_t p) { add(a, (u128)p * p); });
        csum[c] = mod18(a);
      }
    };
    { std::vector<std::thread> th; for (int i = 0; i < T; i++) th.emplace_back(w1); for (auto& x : th) x.join(); }

    if (rmin == 0) {  // pass-1-only mode: record chunk sums, report the running range sum, next block
      uint64_t d = 0;
      for (size_t c = 0; c < nc; c++) d = (d + csum[c]) % M18;
      // Written before RANGE_END is printed: if the caller's connection dies, the cache file
      // still holds the complete result (see import_csums.py).
      if (cpath) {
        FILE* f = fopen(cpath, "a");
        if (!f) { perror(cpath); return 4; }
        for (size_t c = 0; c < nc; c++) fprintf(f, "%llu %llu %llu\n", (unsigned long long)lo_of(c), (unsigned long long)hi_of(c), (unsigned long long)csum[c]);
        fclose(f);
      }
      S = (S + d) % M18; pos = bend;
      printf("RANGE_END %llu D_TOTAL %llu\n", (unsigned long long)pos, (unsigned long long)S); fflush(stdout);
      save_state(sf, pos, S);
      continue;
    }
    // Serial prefix over chunk sums: off[c] = S at the start of chunk c.
    std::vector<uint64_t> off(nc);
    uint64_t run = S;
    for (size_t c = 0; c < nc; c++) { off[c] = run; run = (run + csum[c]) % M18; }

    // Pass 2: rescan every chunk from its offset; low-bit filter, then exact test mod 10^18.
    // At the end of each chunk the rescan must land exactly on the next chunk's offset; this
    // cross-checks pass 1, or the cached sums (which may come from a different program, e.g. a GPU P1).
    next = 0;
    std::atomic<bool> inconsistent(false);
    auto w2 = [&]() {
      std::vector<Hit> local;
      for (size_t c; (c = next++) < nc;) {
        Acc a{off[c], 0};
        for_primes(lo_of(c), hi_of(c), [&](uint64_t p) {
          add(a, (u128)p * p);
          if (((uint64_t)a.lo & mask) == 0) {
            int v = tzdec(mod18(a));
            if (v >= rmin) local.push_back({p, v});
          }
        });
        if (mod18(a) != (off[c] + csum[c]) % M18) {
          fprintf(stderr, "chunk [%llu,%llu): rescan sum disagrees with its chunk sum\n", (unsigned long long)lo_of(c), (unsigned long long)hi_of(c));
          inconsistent = true;
        }
      }
      std::lock_guard<std::mutex> g(mu);
      hits.insert(hits.end(), local.begin(), local.end());
    };
    { std::vector<std::thread> th; for (int i = 0; i < T; i++) th.emplace_back(w2); for (auto& x : th) x.join(); }
    if (inconsistent) { fprintf(stderr, "aborting: inconsistent chunk sums (state file not advanced)\n"); return 5; }

    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) { return a.p < b.p; });
    for (auto& h : hits) printf("HIT p=%llu v=%d\n", (unsigned long long)h.p, h.v);
    fflush(stdout);

    pos = bend; S = run;
    save_state(sf, pos, S);
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    fprintf(stderr, "block done pos=%llu S=%llu %.1fs\n", (unsigned long long)pos, (unsigned long long)S, secs);
  }
  return 0;
}
