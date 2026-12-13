// brute.cpp -- definition-level brute force for "sum-free edge saturated graphs".
//
// Uses NOTHING but the definition:
//   (a) no vertex label equals the sum of the labels of >= 2 of its neighbours;
//   (b) adding any missing edge makes (a) fail.
// For every nondecreasing labeling with labels in [1..B] and EVERY labeled graph on n
// vertices, test (a) and (b) directly, and record the minimum edge count.
//
// Output: one line per label multiset that admits at least one saturated graph:
//     n  min_edges  l1 l2 ... ln
// plus a summary line "BEST n B min_edges" on stderr.
//
// Usage: brute n B
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
using namespace std;

static int n, B;
static int lab[16];
static vector<pair<int,int>> pairsList;

// returns true iff graph (edge mask) with labels lab[] is sum-free edge saturated
static inline bool valid(uint32_t mask, const uint32_t *adj) {
    // nonempty[v]: bitmask of sums of >=1 neighbour labels (sums capped at 63)
    // two[v]:      bitmask of sums of >=2 neighbour labels
    uint64_t nonempty[16];
    for (int v = 0; v < n; v++) {
        uint64_t d1 = 0, d2 = 0;
        uint32_t a = adj[v];
        while (a) {
            int u = __builtin_ctz(a); a &= a - 1;
            int x = lab[u];
            d2 |= (d2 << x) | (d1 << x);
            d1 |= 1ULL << x;
        }
        if ((d2 >> lab[v]) & 1ULL) return false;       // (a) fails
        nonempty[v] = d1 | d2;
    }
    for (size_t e = 0; e < pairsList.size(); e++) {
        if (mask >> e & 1u) continue;
        int u = pairsList[e].first, w = pairsList[e].second;
        // adding uw must violate (a): the violating sum must use the new edge.
        bool bad = false;
        if (lab[u] > lab[w] && ((nonempty[u] >> (lab[u] - lab[w])) & 1ULL)) bad = true;
        if (lab[w] > lab[u] && ((nonempty[w] >> (lab[w] - lab[u])) & 1ULL)) bad = true;
        if (!bad) return false;                          // (b) fails
    }
    return true;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: brute n B\n"); return 1; }
    n = atoi(argv[1]); B = atoi(argv[2]);
    if (B > 31) { fprintf(stderr, "B too large for 64-bit sum masks\n"); return 1; }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) pairsList.push_back({i, j});
    int E = (int)pairsList.size();
    uint32_t total = 1u << E;
    // precompute adjacency for every mask incrementally is memory heavy; compute on the fly
    int best = 1 << 30;
    // enumerate nondecreasing labelings
    for (int i = 0; i < n; i++) lab[i] = 1;
    while (true) {
        int bestHere = 1 << 30;
        for (uint32_t mask = 0; mask < total; mask++) {
            int ec = __builtin_popcount(mask);
            if (ec >= bestHere) continue;
            uint32_t adj[16] = {0};
            uint32_t m = mask;
            while (m) {
                int e = __builtin_ctz(m); m &= m - 1;
                adj[pairsList[e].first] |= 1u << pairsList[e].second;
                adj[pairsList[e].second] |= 1u << pairsList[e].first;
            }
            if (valid(mask, adj)) bestHere = ec;
        }
        if (bestHere < (1 << 30)) {
            printf("%d %d", n, bestHere);
            for (int i = 0; i < n; i++) printf(" %d", lab[i]);
            printf("\n");
            if (bestHere < best) best = bestHere;
        }
        // next nondecreasing labeling
        int i = n - 1;
        while (i >= 0 && lab[i] == B) i--;
        if (i < 0) break;
        int v = lab[i] + 1;
        for (int j = i; j < n; j++) lab[j] = v;
    }
    fprintf(stderr, "BEST n=%d B=%d min_edges=%d\n", n, B, best);
    return 0;
}
