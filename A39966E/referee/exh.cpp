// Exhaustive, definition-level: ALL labeled graphs on n <= 7 vertices with labels in 1..Lmax.
// (1) Lemma 1 "iff" tested on every graph (saturated or not);  (2) Lemmas 2,3,4 + lower bound on every saturated one.
// usage: exh n Lmax [threads]
#include "lemmas.h"
#include <thread>
#include <mutex>
#include <cstdlib>
#include <cstring>

static int n, Lmax, NT = 8;
static std::vector<std::vector<int>> multisets;

struct TS {
    uint64_t graphs = 0, sumfree = 0, sat = 0, mism_iff = 0, mism_s1 = 0;
    int minE = INT_MAX;
    uint64_t sat_by_edges[32] = {0};
    LStats ls;
};

static void gen(std::vector<int> &cur, int start) {
    if ((int)cur.size() == n) { multisets.push_back(cur); return; }
    for (int x = start; x <= Lmax; x++) { cur.push_back(x); gen(cur, x); cur.pop_back(); }
}

static void work(int tid, TS *out) {
    TS ts;
    int E = n * (n - 1) / 2;
    int eu[32], ew[32];
    { int k = 0; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) { eu[k] = i; ew[k] = j; k++; } }
    int hl = E / 2, hh = E - hl;
    std::vector<uint64_t> lo(1u << hl), hi(1u << hh);   // packed adjacency: 8 bits per vertex
    for (uint32_t g = 0; g < (1u << hl); g++) { uint64_t p = 0; for (int k = 0; k < hl; k++) if (g >> k & 1) { p |= 1ULL << (8 * eu[k] + ew[k]); p |= 1ULL << (8 * ew[k] + eu[k]); } lo[g] = p; }
    for (uint32_t g = 0; g < (1u << hh); g++) { uint64_t p = 0; for (int k = 0; k < hh; k++) if (g >> k & 1) { p |= 1ULL << (8 * eu[k + hl] + ew[k + hl]); p |= 1ULL << (8 * ew[k + hl] + eu[k + hl]); } hi[g] = p; }
    int NM = 1 << n;
    std::vector<int> sum(NM);
    std::vector<uint8_t> bad(n * NM);       // bad[v][mask]: exists S subset of mask, |S|>=2, l(S)=l(v)   (brute force over subsets)
    std::vector<uint8_t> okmask(n * NM);    // okmask[u][m] (m subset of lower(u)): lower w not in m with l(u)-l(w) in P(m)
    for (size_t mi = tid; mi < multisets.size(); mi += NT) {
        const int *l = multisets[mi].data();
        for (int m = 0; m < NM; m++) { int s = 0; for (int i = 0; i < n; i++) if (m >> i & 1) s += l[i]; sum[m] = s; }
        uint32_t lower[8], same[8];
        for (int v = 0; v < n; v++) {
            lower[v] = same[v] = 0;
            for (int w = 0; w < n; w++) { if (l[w] < l[v]) lower[v] |= 1u << w; if (w != v && l[w] == l[v]) same[v] |= 1u << w; }
            for (int m = 0; m < NM; m++) {
                bool b = false;
                for (int s = m; s; s = (s - 1) & m) if (__builtin_popcount(s) >= 2 && sum[s] == l[v]) { b = true; break; }
                bad[v * NM + m] = b;
            }
            for (int m = 0; m < NM; m++) {
                uint8_t ok = 0;
                if ((m & ~lower[v]) == 0) {
                    for (int w = 0; w < n; w++) {
                        if (!(lower[v] >> w & 1) || (m >> w & 1)) continue;
                        for (int s = m; s; s = (s - 1) & m) if (sum[s] == l[v] - l[w]) { ok |= 1u << w; break; }
                    }
                }
                okmask[v * NM + m] = ok;
            }
        }
        uint32_t adj[8]; uint32_t adj32[8];
        for (uint32_t gh = 0; gh < (1u << hh); gh++) {
            uint64_t ph = hi[gh];
            for (uint32_t gl = 0; gl < (1u << hl); gl++) {
                uint64_t p = ph | lo[gl];
                ts.graphs++;
                bool sf = true, s1 = true, s2 = true, s3 = true;
                for (int v = 0; v < n; v++) {
                    adj[v] = (p >> (8 * v)) & 0xff;
                    if (bad[v * NM + adj[v]]) sf = false;
                    uint32_t lm = adj[v] & lower[v];
                    if (bad[v * NM + lm]) s1 = false;
                    if (same[v] & ~adj[v]) s2 = false;
                    if (lower[v] & ~adj[v] & ~(uint32_t)okmask[v * NM + lm]) s3 = false;
                }
                if (sf != s1) ts.mism_s1++;
                bool sat = false;
                if (sf) {
                    ts.sumfree++;
                    sat = true;
                    for (int u = 0; u < n && sat; u++)
                        for (int w = u + 1; w < n; w++) {
                            if (adj[u] >> w & 1) continue;
                            if (!bad[u * NM + (adj[u] | (1u << w))] && !bad[w * NM + (adj[w] | (1u << u))]) { sat = false; break; }
                        }
                }
                if (sat != (s1 && s2 && s3)) {
                    ts.mism_iff++;
                    if (ts.mism_iff < 5) { for (int v = 0; v < n; v++) adj32[v] = adj[v]; printf("LEMMA 1 MISMATCH: def-saturated=%d S1=%d S2=%d S3=%d\n", sat, s1, s2, s3); print_graph(n, l, adj32); }
                }
                if (sat) {
                    ts.sat++;
                    int e = __builtin_popcount(gh) + __builtin_popcount(gl);
                    if (e < ts.minE) ts.minE = e;
                    ts.sat_by_edges[e]++;
                    for (int v = 0; v < n; v++) adj32[v] = adj[v];
                    // second, independent definition-level implementation (bitset DP) must agree
                    if (sat_def(n, l, adj32) != 2) { printf("INTERNAL: two definition checkers disagree\n"); print_graph(n, l, adj32); }
                    check_lemmas(n, l, adj32, ts.ls);
                }
            }
        }
    }
    *out = ts;
}

int main(int argc, char **argv) {
    n = atoi(argv[1]); Lmax = atoi(argv[2]); if (argc > 3) NT = atoi(argv[3]);
    std::vector<int> cur; gen(cur, 1);
    std::vector<TS> res(NT);
    std::vector<std::thread> th;
    for (int t = 0; t < NT; t++) th.emplace_back(work, t, &res[t]);
    for (auto &t : th) t.join();
    TS tot;
    for (auto &r : res) {
        tot.graphs += r.graphs; tot.sumfree += r.sumfree; tot.sat += r.sat; tot.mism_iff += r.mism_iff; tot.mism_s1 += r.mism_s1;
        tot.minE = std::min(tot.minE, r.minE); for (int i = 0; i < 32; i++) tot.sat_by_edges[i] += r.sat_by_edges[i];
        tot.ls.merge(r.ls);
    }
    printf("n=%d labels 1..%d: label multisets=%zu  labeled graphs=%llu  sum-free=%llu  saturated(def)=%llu\n", n, Lmax, multisets.size(),
           (unsigned long long)tot.graphs, (unsigned long long)tot.sumfree, (unsigned long long)tot.sat);
    printf("   Lemma 1: graphs where [def-saturated] != [S1&S2&S3]: %llu ;  graphs where [sum-free] != [S1 everywhere]: %llu\n",
           (unsigned long long)tot.mism_iff, (unsigned long long)tot.mism_s1);
    printf("   min edges of a saturated graph: %d   claimed a(%d) = %d   %s\n", tot.minE, n, a_of(n), tot.minE == a_of(n) ? "AGREE" : "DISAGREE");
    char tag[64]; snprintf(tag, sizeof tag, "exh n=%d L<=%d", n, Lmax);
    tot.ls.print(tag);
    return 0;
}
