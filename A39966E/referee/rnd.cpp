// Random attack on Lemmas 2-4 / lower bound.  Graphs are produced by greedy edge addition on a random labeled
// empty graph (several edge orders), or by a per-vertex minimum lower-neighbourhood search, or by hill climbing on
// the label multiset.  EVERY graph is then tested against the DEFINITION (sat_def) before the lemma checks.
// usage: rnd seed count nmin nmax labmode edgemode [dumpfile dumpEvery]
//   labmode : 0 unif 1..8 | 1 unif 1..16 | 2 unif 1..32 | 3 few distinct values | 4 odd + powers of two |
//             5 perturbed labels of the README graph G_n | 6 geometric small | 7 unif 1..63 | 8 scaled mode 4/5 | -1 mix
//   edgemode: 0 uniform random pair order | 1 common random hub ranking | 2 smallest lower endpoint first |
//             3 largest lower endpoint first | 4 powers of two first | 5 minimum lower neighbourhood (exhaustive per vertex) |
//             -1 mix of 0..5 | 9 hill climbing on labels (uses mode 5 graphs)
#include "lemmas.h"
#include <random>
#include <unordered_set>
#include <cstdlib>
#include <cstring>
#include <numeric>

static std::mt19937_64 rng;
static inline int ri(int lo, int hi) { return lo + (int)(rng() % (uint64_t)(hi - lo + 1)); }

static std::vector<int> Gn_labels(int n) {
    std::vector<int> v; v.push_back(1);
    for (int c = 1; (int)v.size() < n; c++) {
        for (int x = 1; x < (1 << c); x += 2) v.push_back(x);
        v.push_back(1 << c);
        for (int x = (1 << c) + 1; x < (1 << (c + 1)); x += 2) v.push_back(x);
    }
    v.resize(n); return v;
}

static void gen_labels(int n, int mode, int *lab) {
    if (mode < 0) mode = ri(0, 8);
    switch (mode) {
    case 0: for (int i = 0; i < n; i++) lab[i] = ri(1, 8); break;
    case 1: for (int i = 0; i < n; i++) lab[i] = ri(1, 16); break;
    case 2: for (int i = 0; i < n; i++) lab[i] = ri(1, 32); break;
    case 3: {
        static const int Rs[4] = {8, 16, 32, 63};
        int R = Rs[ri(0, 3)], k = ri(2, 7); if (k > R) k = R;
        int vals[8]; for (int i = 0; i < k; i++) { bool dup; do { vals[i] = ri(1, R); dup = false; for (int j = 0; j < i; j++) if (vals[j] == vals[i]) dup = true; } while (dup); }
        for (int i = 0; i < n; i++) lab[i] = vals[ri(0, k - 1)];
        break; }
    case 4: {
        int e = ri(2, 5);
        for (int i = 0; i < n; i++) {
            if (ri(0, 9) < 3) lab[i] = 1 << ri(1, e);
            else { int l = ri(0, e); lab[i] = (l == 0) ? 1 : (1 << l) + 1 + 2 * ri(0, (1 << (l - 1)) - 1); }
        }
        break; }
    case 5: {
        std::vector<int> g = Gn_labels(n); int mx = *std::max_element(g.begin(), g.end());
        int r = ri(0, 3);
        for (int i = 0; i < r; i++) g[ri(0, n - 1)] = ri(1, std::min(63, mx + 4));
        for (int i = 0; i < n; i++) lab[i] = g[i];
        break; }
    case 6: for (int i = 0; i < n; i++) { int x = 1; while (x < 20 && ri(0, 9) < 7) x++; lab[i] = x; } break;
    case 7: for (int i = 0; i < n; i++) lab[i] = ri(1, 63); break;
    case 8: {
        gen_labels(n, ri(4, 5), lab); int mx = *std::max_element(lab, lab + n);
        int g = ri(2, 3); if (mx * g <= 63) for (int i = 0; i < n; i++) lab[i] *= g;
        break; }
    }
    std::sort(lab, lab + n);
}

// greedy saturation: scan the pairs in the given order, add the edge iff the graph stays sum-free (definition)
static void greedy(int n, const int *lab, int emode, uint32_t *adj) {
    for (int i = 0; i < n; i++) adj[i] = 0;
    struct Pr { int u, w; double key; };
    std::vector<Pr> prs;
    int rank[MAXN]; std::iota(rank, rank + n, 0); std::shuffle(rank, rank + n, rng);
    for (int u = 0; u < n; u++) for (int w = u + 1; w < n; w++) {
        double r = (double)(rng() >> 11) / 9007199254740992.0, key = r;       // u = endpoint with the smaller (or equal) label
        if (emode == 1) key = rank[u] + r;
        if (emode == 2) key = u + r;
        if (emode == 3) key = -u + r;
        if (emode == 4) { bool p2 = (lab[u] & (lab[u] - 1)) == 0 && (lab[u] > 1 || u == 0); key = (p2 ? 0 : 1) + r; }
        prs.push_back({u, w, key});
    }
    std::sort(prs.begin(), prs.end(), [](const Pr &a, const Pr &b) { return a.key < b.key; });
    for (auto &p : prs) {
        if (viol_vertex(n, lab, p.u, adj[p.u] | (1u << p.w))) continue;
        if (viol_vertex(n, lab, p.w, adj[p.w] | (1u << p.u))) continue;
        adj[p.u] |= 1u << p.w; adj[p.w] |= 1u << p.u;
    }
}

// per-vertex minimum lower neighbourhood (this generator relies on Lemma 1; the result is re-checked by definition)
static void mind(int n, const int *lab, uint32_t *adj, bool randomize) {
    for (int i = 0; i < n; i++) adj[i] = 0;
    for (int j = 0; j < n; j++) {
        int low[MAXN], m = 0;
        for (int i = 0; i < j; i++) { if (lab[i] == lab[j]) { adj[i] |= 1u << j; adj[j] |= 1u << i; } else low[m++] = i; }
        if (randomize) std::shuffle(low, low + m, rng);
        bool found = false;
        for (int k = 0; k <= m && !found; k++) {
            uint32_t s = (k == 0) ? 0 : ((1u << k) - 1);
            while (true) {
                int nb[MAXN], q = 0; uint64_t p = 1;
                for (uint32_t t = s; t; t &= t - 1) { int x = lab[low[__builtin_ctz(t)]]; nb[q++] = x; p |= p << x; }
                bool ok = !viol_labels(lab[j], nb, q);
                for (int i = 0; i < m && ok; i++) if (!(s >> i & 1) && !((p >> (lab[j] - lab[low[i]])) & 1)) ok = false;
                if (ok) { for (uint32_t t = s; t; t &= t - 1) { int i = low[__builtin_ctz(t)]; adj[i] |= 1u << j; adj[j] |= 1u << i; } found = true; break; }
                if (k == 0) break;
                uint32_t c = s & -s, r = s + c; s = (((r ^ s) >> 2) / c) | r;     // next k-subset (Gosper)
                if (s >> m) break;
            }
        }
        if (!found) printf("INTERNAL: no valid lower neighbourhood found\n");
    }
}

static uint64_t hash_graph(int n, const int *lab, const uint32_t *adj) {
    uint64_t h = 1469598103934665603ULL ^ (uint64_t)n;
    for (int i = 0; i < n; i++) { h = (h ^ (uint64_t)lab[i]) * 1099511628211ULL; h = (h ^ (uint64_t)adj[i]) * 1099511628211ULL; h ^= h >> 29; }
    return h;
}

struct Run {
    uint64_t generated = 0, sat = 0, notsat = 0, hist_n[MAXN + 1] = {0};
    LStats ls; std::unordered_set<uint64_t> seen; FILE *dump = nullptr; uint64_t dumpEvery = 0;
    void dump_graph(int verdict, int n, const int *lab, const uint32_t *adj) {
        fprintf(dump, "%d %d", verdict, n); for (int i = 0; i < n; i++) fprintf(dump, " %d", lab[i]); for (int i = 0; i < n; i++) fprintf(dump, " %u", adj[i]); fprintf(dump, "\n");
    }
    // returns true if the graph is saturated by definition; runs all lemma checks
    bool test(int n, const int *lab, const uint32_t *adj) {
        generated++; hist_n[n]++;
        int v = sat_def(n, lab, adj);
        if (dump && generated % dumpEvery == 0) {
            dump_graph(v, n, lab, adj);
            // two mutants for the cross-check of the checker itself
            uint32_t a2[MAXN]; std::vector<std::pair<int, int>> ed, ne;
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) (adj[i] >> j & 1 ? ed : ne).push_back({i, j});
            if (!ed.empty()) { auto e = ed[rng() % ed.size()]; memcpy(a2, adj, sizeof(uint32_t) * n); a2[e.first] &= ~(1u << e.second); a2[e.second] &= ~(1u << e.first); dump_graph(sat_def(n, lab, a2), n, lab, a2); }
            if (!ne.empty()) { auto e = ne[rng() % ne.size()]; memcpy(a2, adj, sizeof(uint32_t) * n); a2[e.first] |= 1u << e.second; a2[e.second] |= 1u << e.first; dump_graph(sat_def(n, lab, a2), n, lab, a2); }
        }
        if (v != 2) { notsat++; printf("GENERATED GRAPH NOT SATURATED BY DEFINITION (verdict %d)\n", v); print_graph(n, lab, adj); return false; }
        sat++;
        if (generated <= 2000000) seen.insert(hash_graph(n, lab, adj));
        check_lemmas(n, lab, adj, ls);
        return true;
    }
};

int main(int argc, char **argv) {
    if (argc < 7) { printf("usage: rnd seed count nmin nmax labmode edgemode [dumpfile dumpEvery]\n"); return 1; }
    uint64_t seed = strtoull(argv[1], 0, 10), count = strtoull(argv[2], 0, 10);
    int nmin = atoi(argv[3]), nmax = atoi(argv[4]), labmode = atoi(argv[5]), edgemode = atoi(argv[6]);
    rng.seed(seed * 7919 + 13);
    Run run;
    if (argc > 8) { run.dump = fopen(argv[7], "w"); run.dumpEvery = strtoull(argv[8], 0, 10); }
    int lab[MAXN]; uint32_t adj[MAXN];
    if (edgemode == 7) {
        // ALL label multisets of size n (nmin..nmax) with labels in 1..labmode; sparsest graph of each (minimum lower neighbourhoods)
        int L = labmode;
        for (int n = nmin; n <= nmax; n++) {
            for (int i = 0; i < n; i++) lab[i] = 1;
            while (true) {
                mind(n, lab, adj, false);
                run.test(n, lab, adj);
                int i = n - 1; while (i >= 0 && lab[i] == L) i--;
                if (i < 0) break;
                int v = lab[i] + 1; for (int j = i; j < n; j++) lab[j] = v;
            }
        }
    } else if (edgemode != 9) {
        for (uint64_t it = 0; it < count; it++) {
            int n = ri(nmin, nmax);
            gen_labels(n, labmode, lab);
            int em = edgemode < 0 ? ri(0, 5) : edgemode;
            if (em == 5) mind(n, lab, adj, true); else greedy(n, lab, em, adj);
            run.test(n, lab, adj);
        }
    } else {
        // hill climbing on the label multiset; objective picked at random per restart
        uint64_t evals = 0;
        while (evals < count) {
            int n = ri(nmin, nmax), obj = ri(0, 9);
            static const int caps[4] = {8, 16, 32, 63}; int cap = caps[ri(0, 3)];
            gen_labels(n, labmode, lab);
            auto score = [&](const int *l, const uint32_t *a) -> int {
                int b[MAXN], d[MAXN], E = 0;
                for (int k = 0; k < n; k++) { b[k] = __builtin_popcount(a[k] & ((1u << k) - 1)); E += b[k]; d[k] = 0; for (int j = 0; j < n; j++) if (l[j] < l[k] && (a[k] >> j & 1)) d[k]++; }
                if (obj == 0) return -(E - a_of(n));
                int t = (obj - 1) % 3 + 1, cnt = 0;
                if (obj <= 6) {
                    for (int k = 0; k < n; k++) {
                        if (k > 0 && l[k] == l[k - 1]) continue;
                        bool any = false; int mult = 0; for (int j = k; j < n && l[j] == l[k]; j++) { mult++; if (d[j] <= t) any = true; }
                        if (any && (obj <= 3 || mult >= 2)) cnt++;
                    }
                    return cnt;
                }
                for (int k = 0; k < n; k++) if (b[k] <= t) cnt++;
                return cnt;
            };
            mind(n, lab, adj, false); evals++;
            if (!run.test(n, lab, adj)) continue;
            int cur = score(lab, adj);
            for (int step = 0; step < 400 && evals < count; step++) {
                int l2[MAXN]; uint32_t a2[MAXN]; memcpy(l2, lab, sizeof(int) * n);
                int nm = (ri(0, 3) == 0) ? 2 : 1;
                for (int q = 0; q < nm; q++) { int i = ri(0, n - 1); if (ri(0, 2) == 0) l2[i] = l2[ri(0, n - 1)]; else l2[i] = ri(1, cap); }
                std::sort(l2, l2 + n);
                mind(n, l2, a2, false); evals++;
                if (!run.test(n, l2, a2)) continue;
                int sc = score(l2, a2);
                if (sc >= cur) { cur = sc; memcpy(lab, l2, sizeof(int) * n); memcpy(adj, a2, sizeof(uint32_t) * n); }
            }
        }
    }
    char tag[128]; snprintf(tag, sizeof tag, "rnd seed=%llu n=%d..%d lab=%d edge=%d", (unsigned long long)seed, nmin, nmax, labmode, edgemode);
    printf("[%s] graphs generated: %llu  saturated by definition: %llu  not saturated: %llu  distinct among the first %llu (hash of labels+adjacency): %zu\n", tag,
           (unsigned long long)run.generated, (unsigned long long)run.sat, (unsigned long long)run.notsat, (unsigned long long)std::min<uint64_t>(run.generated, 2000000), run.seen.size());
    printf("[%s]   by n:", tag); for (int i = 1; i <= MAXN; i++) if (run.hist_n[i]) printf(" %d:%llu", i, (unsigned long long)run.hist_n[i]); printf("\n");
    run.ls.print(tag);
    if (run.dump) fclose(run.dump);
    return 0;
}
