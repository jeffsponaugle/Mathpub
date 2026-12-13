// oeis.cpp -- exact OEIS data from a gilbreath log.
//
// The verifier logs, per unit, only the deepest row that still has a term > 2 ("lastbad").
// OEIS A000232 needs more: for every row k, the position of the FIRST term > 2,
//     A000232(k) = (1-based position of the first term > 2 in row d_k) - 1.
// Units whose lastbad is below k have no term > 2 in row k at all, so the first one lies in the
// first unit (in numerical order) whose lastbad reaches k.  Those "record" units are rescanned
// here by a deliberately different and simpler method than the verifier's: the whole unit, tile
// by tile, in 16-bit arithmetic, every row until the tile is clean.  As a by-product each
// rescanned unit's prime count and deepest row are compared with the log, which checks the
// verifier's fast path with independent code.
//
// From A000232 everything else follows:
//     A036277(k) = A000232(k) + 1
//     A001549    = records of k + A000232(k)   (the numbers n of prime gaps at which the depth grows)
//     A402424(n) = max{ k : k + A000232(k) <= n }            (depth of the first n prime gaps)
//     A393110(j) = 1 + max{ k : k + A000232(k) + 1 <= pi(10^j) }   (Odlyzko's G(pi(10^j)))
//
// Build:  c++ -O3 -mcpu=native -std=c++17 -I$(brew --prefix)/include oeis.cpp -L$(brew --prefix)/lib -lprimesieve -o oeis
// Use:    ./oeis --log logs/all.log --out oeis_out [--to 1e15] [--check rows.txt] [--threads N] [--cache FILE]
//
// The log may hold more than is used: only the gap-free run of certified units that starts at 0
// counts, cut at --to if given (a round bound gives round statements; without it the b-files
// get every row the gap-free part of the log supports).
// Rescans are kept in <out>/rescan_cache.txt (or --cache FILE), keyed by unit and depth, so a
// later run only scans the units that are new.  Delete that file to redo them all.

#include <primesieve.hpp>

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include "kernels.h"

struct Unit {
    uint64_t lo = 0, hi = 0, primes = 0, lastbad = 0;
    bool ok = false;
    bool gpu = false;  // computed through the verifier's GPU path (the log line ends in via=gpu)
};

static std::vector<Unit> read_log(const char* path) {
    std::vector<Unit> v;
    FILE* f = fopen(path, "r");
    if (!f) return v;
    char* line = nullptr;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        if (line[0] != 'U' || line[1] != ' ') continue;
        std::map<std::string, std::string> kv;
        for (char* tok = strtok(line + 2, " \n"); tok; tok = strtok(nullptr, " \n")) {
            char* eq = strchr(tok, '=');
            if (eq) kv[std::string(tok, eq - tok)] = eq + 1;
        }
        if (!kv.count("lo") || !kv.count("hi") || !kv.count("primes") || !kv.count("lastbad")) continue;
        Unit u;
        u.lo = strtoull(kv["lo"].c_str(), nullptr, 10);
        u.hi = strtoull(kv["hi"].c_str(), nullptr, 10);
        u.primes = strtoull(kv["primes"].c_str(), nullptr, 10);
        u.lastbad = strtoull(kv["lastbad"].c_str(), nullptr, 10);
        u.ok = kv["ok"] == "1";
        u.gpu = kv.count("via") && kv["via"] == "gpu";
        v.push_back(u);
    }
    free(line);
    fclose(f);
    std::sort(v.begin(), v.end(), [](const Unit& a, const Unit& b) { return a.lo < b.lo; });
    return v;
}

// "1e15", "4.8e14" or plain digits.  Round bounds of this kind are exact in a double.
static bool parse_bound(const char* s, uint64_t& out) {
    if (!*s) return false;
    bool digits = true;
    for (const char* p = s; *p; p++)
        if (*p < '0' || *p > '9') digits = false;
    char* end = nullptr;
    if (digits) {
        out = strtoull(s, &end, 10);
        return *end == 0;
    }
    const double v = strtod(s, &end);
    if (*end != 0 || !(v >= 1) || v >= 1.8e19 || v != std::floor(v)) return false;
    out = (uint64_t)v;
    return true;
}

struct Scan {
    int R = 0;
    std::vector<uint64_t> first;   // first[r] = smallest owned local column with a term > 2 in row r
    std::vector<uint64_t> gcol;    // that term is built from r consecutive gaps: local column of the largest,
    std::vector<uint64_t> gprime;  // the prime before that gap,
    std::vector<uint32_t> gmax;    // and the gap itself
    uint32_t deepest = 0;          // deepest row with a term > 2 in an owned column
    uint64_t nprimes = 0;          // odd primes in [lo,hi)
    bool overflow = false;         // some tile was still not clean at row R

    void size(int r) {
        R = r;
        first.assign((size_t)r + 2, UINT64_MAX);
        gcol.assign((size_t)r + 2, 0);
        gprime.assign((size_t)r + 2, 0);
        gmax.assign((size_t)r + 2, 0);
    }
};

// Local column i <-> i-th prime >= max(lo,3); owned if that prime is < hi.  Rows up to R.
static Scan scan_unit(uint64_t lo, uint64_t hi, int R) {
    Scan S;
    S.size(R);
    const size_t T = 16384;
    std::vector<uint16_t> buf(2 * T + (size_t)R + 64), w(T + (size_t)R + 64);
    size_t cnt = 0;
    uint64_t base = 0;
    primesieve::iterator it(std::max<uint64_t>(lo, 3), hi + 1000000);
    it.generate_next_primes();
    size_t bp = 0;
    uint64_t prev = it.primes_[bp++], consumed = 1, M = 0, A1 = UINT64_MAX;
    uint64_t basePrime = prev;  // the prime of local column `base`; buf[t] is half the gap after column base+t
    bool Mknown = false, done = false;
    if (prev >= hi) return S;
    for (;;) {
        while (!done && cnt < T + (size_t)R) {
            if (bp >= it.size_) {
                it.generate_next_primes();
                bp = 0;
            }
            uint64_t q = it.primes_[bp++];
            if (!Mknown && q >= hi) {
                Mknown = true;
                M = consumed;
                A1 = M + (uint64_t)R - 1;  // gaps needed so that rows <= R exist on all owned columns
            }
            buf[cnt++] = (uint16_t)((q - prev) >> 1);
            prev = q;
            consumed++;
            if (Mknown && consumed - 1 == A1) done = true;
        }
        const uint64_t ownedEnd = Mknown ? M : UINT64_MAX;
        if (base >= ownedEnd || cnt == 0) break;
        const size_t L = std::min(cnt, T + (size_t)R);
        const size_t own = (size_t)std::min<uint64_t>(T, ownedEnd - base);
        memcpy(w.data(), buf.data(), L * sizeof(uint16_t));
        for (int r = 1; r <= R; r++) {
            const size_t len = L - (size_t)(r - 1);  // entries of row r available for this tile
            const size_t ownr = std::min(own, len);
            uint16_t m1 = 0, m2 = 0;
            if (r == 1) {
                for (size_t i = 0; i < len; i++) (i < ownr ? m1 : m2) = std::max<uint16_t>(i < ownr ? m1 : m2, w[i]);
            } else {
                if (ownr) m1 = abd16_inplace_max(w.data(), ownr);              // reads w[ownr], still row r-1
                if (len > ownr) m2 = abd16_inplace_max(w.data() + ownr, len - ownr);
            }
            if (m1 >= 2) {
                if ((uint32_t)r > S.deepest) S.deepest = (uint32_t)r;
                if (S.first[(size_t)r] == UINT64_MAX)
                    for (size_t i = 0; i < ownr; i++)
                        if (w[i] >= 2) {
                            S.first[(size_t)r] = base + i;
                            // w[i] is built from the gaps buf[i..i+r-1], which are still intact in buf
                            size_t best = i;
                            for (size_t t = i + 1; t < i + (size_t)r; t++)
                                if (buf[t] > buf[best]) best = t;
                            uint64_t p = basePrime;
                            for (size_t t = 0; t < best; t++) p += 2 * (uint64_t)buf[t];
                            S.gcol[(size_t)r] = base + best;
                            S.gprime[(size_t)r] = p;
                            S.gmax[(size_t)r] = 2 * (uint32_t)buf[best];
                            break;
                        }
                if (r == R) S.overflow = true;
            }
            if (r > 1 && m1 < 2 && m2 < 2) break;  // clean here, hence clean below
            if (len <= 1) break;
        }
        if (done && base + T >= ownedEnd) break;
        const size_t keep = cnt > T ? cnt - T : 0;
        for (size_t t = 0; t < T && t < cnt; t++) basePrime += 2 * (uint64_t)buf[t];
        memmove(buf.data(), buf.data() + T, keep * sizeof(uint16_t));
        cnt = keep;
        base += T;
    }
    S.nprimes = M;
    return S;
}

// ---------------------------------------------------------------------------- rescan cache
struct Key {
    uint64_t lo, hi;
    int R;
    bool operator<(const Key& o) const { return std::tie(lo, hi, R) < std::tie(o.lo, o.hi, o.R); }
};

static std::map<Key, Scan> load_cache(const std::string& path) {
    std::map<Key, Scan> c;
    FILE* f = fopen(path.c_str(), "r");
    if (!f) return c;
    for (;;) {
        Key k;
        Scan s;
        unsigned deepest;
        int overflow;
        uint64_t nprimes, nrows;
        if (fscanf(f, " unit %" SCNu64 " %" SCNu64 " %d %u %" SCNu64 " %d %" SCNu64, &k.lo, &k.hi, &k.R, &deepest, &nprimes, &overflow,
                   &nrows) != 7)
            break;
        if (k.R < 1 || k.R > 100000 || nrows > (uint64_t)k.R) break;
        s.size(k.R);
        s.deepest = deepest;
        s.nprimes = nprimes;
        s.overflow = overflow != 0;
        bool good = true;
        for (uint64_t i = 0; i < nrows && good; i++) {
            uint64_t r, first, gcol, gprime;
            unsigned gmax;
            if (fscanf(f, " %" SCNu64 " %" SCNu64 " %" SCNu64 " %" SCNu64 " %u", &r, &first, &gcol, &gprime, &gmax) != 5 || r < 1 ||
                r > (uint64_t)k.R) {
                good = false;
                break;
            }
            s.first[r] = first;
            s.gcol[r] = gcol;
            s.gprime[r] = gprime;
            s.gmax[r] = gmax;
        }
        int endmark = 0;
        if (!good || fscanf(f, " end%n", &endmark) != 0 || endmark == 0) break;  // truncated record: ignore it and the rest
        c[k] = std::move(s);
    }
    fclose(f);
    return c;
}

static void save_cache(const std::string& path, const std::map<Key, Scan>& c) {
    const std::string tmp = path + ".tmp";
    FILE* f = fopen(tmp.c_str(), "w");
    if (!f) return;
    for (const auto& [k, s] : c) {
        uint64_t nrows = 0;
        for (int r = 1; r <= k.R; r++) nrows += s.first[(size_t)r] != UINT64_MAX;
        fprintf(f, "unit %" PRIu64 " %" PRIu64 " %d %u %" PRIu64 " %d %" PRIu64 "\n", k.lo, k.hi, k.R, s.deepest, s.nprimes, s.overflow ? 1 : 0,
                nrows);
        for (int r = 1; r <= k.R; r++)
            if (s.first[(size_t)r] != UINT64_MAX)
                fprintf(f, "%d %" PRIu64 " %" PRIu64 " %" PRIu64 " %u\n", r, s.first[(size_t)r], s.gcol[(size_t)r], s.gprime[(size_t)r],
                        s.gmax[(size_t)r]);
        fprintf(f, "end\n");
    }
    fclose(f);
    rename(tmp.c_str(), path.c_str());
}

static void usage(FILE* f) {
    fprintf(f,
            "usage: oeis --log LOG --out DIR [--to X] [--check FILE] [--threads N] [--cache FILE]\n"
            "  --log LOG     a gilbreath log, e.g. logs/all.log; only its gap-free certified run from 0 is used\n"
            "  --out DIR     where b000232.txt, b036277.txt, b001549.txt, b402424.txt, rows.txt and summary.txt\n"
            "                are written; files of those names in DIR are replaced\n"
            "  --to X        use the log up to X only, e.g. 1e16; an error if it is not gap-free that far\n"
            "  --check FILE  compare A000232 with the 'k value' lines of FILE (an OEIS b-file)\n"
            "  --threads N   threads for rescanning the units in which the depth record rises (default: all)\n"
            "  --cache FILE  where finished rescans are kept (default: DIR/rescan_cache.txt)\n"
            "Both --log and --out are required: nothing is read or written by default.\n");
}

int main(int argc, char** argv) {
    const char* logpath = nullptr;
    const char* checkpath = nullptr;
    std::string outdir, cachepath;
    unsigned threads = std::thread::hardware_concurrency();
    uint64_t to = 0;  // 0: everything the gap-free part of the log covers
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--log" && i + 1 < argc) logpath = argv[++i];
        else if (a == "--check" && i + 1 < argc) checkpath = argv[++i];
        else if (a == "--out" && i + 1 < argc) outdir = argv[++i];
        else if (a == "--cache" && i + 1 < argc) cachepath = argv[++i];
        else if (a == "--threads" && i + 1 < argc) threads = (unsigned)atoi(argv[++i]);
        else if (a == "--to" && i + 1 < argc && parse_bound(argv[i + 1], to) && to > 0) i++;
        else if (a == "--help" || a == "-h") {
            usage(stdout);
            return 0;
        } else {
            fprintf(stderr, "oeis: cannot use the argument '%s'\n", a.c_str());
            usage(stderr);
            return 2;
        }
    }
    if (!logpath || outdir.empty()) {  // run bare, it must not start on some default log and folder
        usage(stderr);
        return 2;
    }
    if (cachepath.empty()) cachepath = outdir + "/rescan_cache.txt";
    std::vector<Unit> all = read_log(logpath), u;
    for (const Unit& x : all) {  // gap-free certified run from 0, duplicates dropped, cut at --to
        if (!u.empty() && x.lo == u.back().lo) continue;
        if (x.lo != (u.empty() ? 0 : u.back().hi) || !x.ok) break;
        if (to && x.hi > to) break;
        u.push_back(x);
    }
    if (u.empty()) {
        fprintf(stderr, "no gap-free run of certified units starting at 0 in %s\n", logpath);
        return 1;
    }
    const uint64_t X = u.back().hi;
    if (to && X != to) {
        fprintf(stderr, "%s: the gap-free certified part ends at %" PRIu64 ", short of --to %" PRIu64 "\n", logpath, X, to);
        return 1;
    }
    std::vector<uint64_t> before(u.size());  // primes below the first stream prime of each unit
    uint64_t pi = 0, maxlast = 0;
    for (size_t i = 0; i < u.size(); i++) {
        before[i] = i == 0 ? 1 : pi;
        pi += u[i].primes;
        maxlast = std::max(maxlast, u[i].lastbad);
    }
    printf("log: %zu units, primes below %" PRIu64 ": %" PRIu64 ", deepest row with a term > 2: %" PRIu64 "\n", u.size(), X, pi, maxlast);
    static const uint64_t PI10[] = {0, 4, 25, 168, 1229, 9592, 78498, 664579, 5761455, 50847534, 455052511, 4118054813ULL,
                                    37607912018ULL, 346065536839ULL, 3204941750802ULL, 29844570422669ULL, 279238341033925ULL,
                                    2623557157654233ULL, 24739954287740860ULL};  // pi(10^j), j = 0..18
    const int NPI10 = (int)(sizeof PI10 / sizeof PI10[0]);
    bool good = true;
    {
        uint64_t p10 = 10;
        for (int j = 1; j < NPI10; j++, p10 *= 10)
            if (X == p10) {
                const bool eq = pi == PI10[j];
                printf("prime count %s pi(10^%d) = %" PRIu64 "\n", eq ? "equals" : "DIFFERS FROM", j, PI10[j]);
                good = good && eq;
            }
    }

    // Rows (cur, lastbad_i] are first seen in unit i whenever lastbad_i exceeds everything before.
    struct Job {
        size_t unit;
        uint64_t rlo, rhi;
        const Scan* res;
    };
    std::vector<Job> jobs;
    uint64_t cur = 0;
    for (size_t i = 0; i < u.size(); i++)
        if (u[i].lastbad > cur) {
            jobs.push_back({i, cur, u[i].lastbad, nullptr});
            cur = u[i].lastbad;
        }
    // Where the units came from: the tables take positions only from the rescans below, but every
    // unit's prime count and its "nothing deeper here" enter them.
    size_t gpuUnits = 0, gpuRecords = 0;
    uint64_t gpuFrom = 0, gpuFromHi = 0;
    for (const Unit& x : u)
        if (x.gpu && gpuUnits++ == 0) gpuFrom = x.lo, gpuFromHi = x.hi;
    for (const Job& j : jobs) gpuRecords += u[j.unit].gpu ? 1 : 0;
    if (gpuUnits)
        printf("%zu of the units came through the GPU path (the first is [%" PRIu64 ", %" PRIu64 ")), %zu of the %zu record units\n", gpuUnits,
               gpuFrom, gpuFromHi, gpuRecords, jobs.size());
    std::map<Key, Scan> cache = load_cache(cachepath);
    auto key_of = [&](size_t i) { return Key{u[i].lo, u[i].hi, (int)u[i].lastbad + 128}; };
    std::vector<size_t> todo;
    for (const Job& j : jobs)
        if (!cache.count(key_of(j.unit))) todo.push_back(j.unit);
    printf("%zu record units: %zu in %s, rescanning %zu with %u threads...\n", jobs.size(), jobs.size() - todo.size(), cachepath.c_str(),
           todo.size(), threads);
    fflush(stdout);
    if (system(("mkdir -p '" + outdir + "'").c_str()) != 0) return 1;
    {
        std::mutex mu;
        size_t next = 0;
        std::vector<std::thread> th;
        for (unsigned t = 0; t < std::max(1u, threads) && t < todo.size(); t++)
            th.emplace_back([&]() {
                for (;;) {
                    size_t i;
                    {
                        std::lock_guard<std::mutex> lk(mu);
                        if (next >= todo.size()) return;
                        i = todo[next++];
                    }
                    Scan s = scan_unit(u[i].lo, u[i].hi, (int)u[i].lastbad + 128);
                    std::lock_guard<std::mutex> lk(mu);
                    cache[key_of(i)] = std::move(s);
                    save_cache(cachepath, cache);  // keep what is done if the run is interrupted
                }
            });
        for (auto& t : th) t.join();
    }
    auto scan_of = [&](size_t i) -> const Scan& {
        const Key k = key_of(i);
        auto it = cache.find(k);
        if (it == cache.end()) {
            it = cache.emplace(k, scan_unit(u[i].lo, u[i].hi, k.R)).first;
            save_cache(cachepath, cache);
        }
        return it->second;
    };

    struct Row {
        uint64_t a = UINT64_MAX;      // A000232(k)
        uint64_t gidx = 0, gprime = 0;  // index and value of the prime before the largest gap behind the first term > 2
        uint32_t g = 0;               // that gap
    };
    std::vector<Row> row(maxlast + 1);
    auto take = [&](size_t i, const Scan& s, uint64_t k) {
        if (k >= s.first.size() || s.first[k] == UINT64_MAX) return false;
        row[k].a = before[i] + s.first[k];
        row[k].gidx = before[i] + s.gcol[k] + 1;
        row[k].gprime = s.gprime[k];
        row[k].g = s.gmax[k];
        return true;
    };
    for (Job& j : jobs) {
        const Unit& x = u[j.unit];
        const Scan& s = scan_of(j.unit);
        const uint64_t logOdd = x.primes - (x.lo <= 2 && x.hi > 2 ? 1 : 0);
        bool same = s.deepest == x.lastbad && s.nprimes == logOdd && !s.overflow;
        printf("  unit [%" PRIu64 ", %" PRIu64 "): rows %" PRIu64 "..%" PRIu64 "; rescan: deepest row %u, %" PRIu64 " primes -> %s\n", x.lo,
               x.hi, j.rlo + 1, j.rhi, s.deepest, s.nprimes, same ? "agrees with the log" : "DISAGREES WITH THE LOG");
        good = good && same;
        for (uint64_t k = j.rlo + 1; k <= j.rhi; k++) take(j.unit, s, k);
    }
    // A row whose first term > 2 was not inside its record unit (a lineage straddling the unit
    // boundary) has to be looked for in the following units.
    for (uint64_t k = 1; k <= maxlast; k++) {
        if (row[k].a != UINT64_MAX) continue;
        bool found = false;
        for (size_t i = 0; i < u.size() && !found; i++) {
            if (u[i].lastbad < k) continue;
            if (take(i, scan_of(i), k)) {
                found = true;
                printf("  row %" PRIu64 " found in a later unit [%" PRIu64 ", %" PRIu64 ")\n", k, u[i].lo, u[i].hi);
            }
        }
        if (!found) {
            printf("  row %" PRIu64 ": NOT FOUND\n", k);
            good = false;
        }
    }
    if (checkpath) {  // "k value" lines, e.g. from `gilbreath rows` or an OEIS b-file
        FILE* f = fopen(checkpath, "r");
        uint64_t k, v, n = 0, bad = 0;
        if (f) {
            char ln[256];
            while (fgets(ln, sizeof ln, f))
                if (sscanf(ln, "%" SCNu64 " %" SCNu64, &k, &v) == 2 && k >= 1 && k <= maxlast) {
                    n++;
                    if (row[k].a != v) {
                        bad++;
                        if (bad <= 5) printf("  CHECK MISMATCH row %" PRIu64 ": ours %" PRIu64 ", reference %" PRIu64 "\n", k, row[k].a, v);
                    }
                }
            fclose(f);
        }
        printf("check against %s: %" PRIu64 " rows compared, %" PRIu64 " mismatches\n", checkpath, n, bad);
        good = good && bad == 0 && n > 0;
    }
    if (!good) {
        printf("NOT writing output: inconsistencies above\n");
        return 1;
    }

    // A000232(k) is exact for every k <= maxlast: the units before the one that supplies row k
    // have no term > 2 in that row at all.
    FILE* f1 = fopen((outdir + "/b000232.txt").c_str(), "w");
    FILE* f2 = fopen((outdir + "/b036277.txt").c_str(), "w");
    FILE* f3 = fopen((outdir + "/b001549.txt").c_str(), "w");
    FILE* f6 = fopen((outdir + "/rows.txt").c_str(), "w");
    if (!f1 || !f2 || !f3 || !f6) return 1;
    fprintf(f2, "0 2\n");
    fprintf(f6, "# k  A000232(k)  m = k + A000232(k)  g  p  i     The first term > 2 of row k is built from the prime gaps\n"
                "# m-k+1..m; g is the largest of them, p the prime before it and i the index of p (m-k+1 <= i <= m).\n");
    uint64_t rec = 0, nrec = 0;
    for (uint64_t k = 1; k <= maxlast; k++) {
        const uint64_t a = row[k].a;
        fprintf(f1, "%" PRIu64 " %" PRIu64 "\n", k, a);
        fprintf(f2, "%" PRIu64 " %" PRIu64 "\n", k, a + 1);
        fprintf(f6, "%" PRIu64 " %" PRIu64 " %" PRIu64 " %u %" PRIu64 " %" PRIu64 "\n", k, a, k + a, row[k].g, row[k].gprime, row[k].gidx);
        if (k + a > rec) {
            rec = k + a;
            fprintf(f3, "%" PRIu64 " %" PRIu64 "\n", ++nrec, rec);
        }
    }
    fclose(f1);
    fclose(f2);
    fclose(f3);
    fclose(f6);
    printf("wrote %s/b000232.txt and b036277.txt (%" PRIu64 " rows), b001549.txt (%" PRIu64 " terms), rows.txt\n", outdir.c_str(), maxlast, nrec);

    // depth(n) = A402424(n) = max{k : k + a(k) <= n} for the first n prime gaps; exact for n <= pi - 1,
    // because a row beyond maxlast has its first term > 2 in a column beyond pi.
    std::vector<uint64_t> need(maxlast + 1);
    for (uint64_t k = 1; k <= maxlast; k++) need[k] = k + row[k].a;
    auto depth = [&](uint64_t n) {
        uint64_t d = 0;
        for (uint64_t k = 1; k <= maxlast; k++)
            if (need[k] <= n) d = k;
        return d;
    };
    {
        FILE* f4 = fopen((outdir + "/b402424.txt").c_str(), "w");
        FILE* f5 = fopen((outdir + "/summary.txt").c_str(), "w");
        if (!f4 || !f5) return 1;
        uint64_t d = 0;
        for (uint64_t n = 1; n <= 10000; n++) {
            for (uint64_t k = d + 1; k <= maxlast; k++)
                if (need[k] <= n) d = k;
            fprintf(f4, "%" PRIu64 " %" PRIu64 "\n", n, d);
        }
        fclose(f4);
        fprintf(f5, "X=%" PRIu64 "\npi=%" PRIu64 "\nmaxlast=%" PRIu64 "\nrecords=%" PRIu64 "\nlast_record=%" PRIu64 "\n", X, pi, maxlast, nrec, rec);
        fprintf(f5, "units=%zu\nrecord_units=%zu\n", u.size(), jobs.size());
        fprintf(f5, "gpu_units=%zu\ngpu_from=%" PRIu64 "\ngpu_record_units=%zu\n", gpuUnits, gpuFrom, gpuRecords);
        fprintf(f5, "depth_pow10=");
        for (uint64_t n = 10; n <= pi - 1; n *= 10) fprintf(f5, "%s%" PRIu64, n == 10 ? "" : ",", depth(n));
        fprintf(f5, "\n");
        fclose(f5);
    }

    printf("A402424(10^j), j=1..: ");
    for (uint64_t n = 10; n <= pi - 1; n *= 10) printf(" %" PRIu64, depth(n));
    printf("\nA393110(j) = G(pi(10^j)), j=2..: ");
    for (int j = 2; j < NPI10 && PI10[j] <= pi; j++) printf(" %" PRIu64, 1 + depth(PI10[j] - 1));
    printf("\n");
    return 0;
}
