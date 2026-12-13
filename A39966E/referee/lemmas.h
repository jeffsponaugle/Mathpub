// Referee's independent checker for the README proof (Lemma 1..4, lower bound).
// Vertices 0..n-1 MUST be listed with nondecreasing labels.  n <= 24, labels <= 63.
#pragma once
#include <bitset>
#include <cstdint>
#include <cstdio>
#include <climits>
#include <algorithm>
#include <vector>

typedef std::bitset<2048> BS;
static const int MAXN = 24;

static inline int M_of(int c) { return (1 << (c + 1)) + c - 1; }
static inline int s_of(int r) { int c = 0; while (M_of(c) < r) c++; return c; }
static inline int a_of(int n) { int t = 0; for (int r = 1; r <= n; r++) t += s_of(r); return t; }

// DEFINITION: is there a set S of at least two of the given neighbour labels with sum == lv ?
// B1 = sums of subsets of size exactly 1, B2 = sums of subsets of size >= 2 (bits >= 64 irrelevant: lv <= 63)
static inline bool viol_labels(int lv, const int *nb, int k) {
    uint64_t B1 = 0, B2 = 0;
    for (int i = 0; i < k; i++) {
        int x = nb[i];
        B2 |= (B2 | B1) << x;
        B1 |= 1ULL << x;
    }
    return (B2 >> lv) & 1ULL;
}
static inline bool viol_vertex(int n, const int *lab, int v, uint32_t nbmask) {
    int nb[MAXN], k = 0;
    for (uint32_t m = nbmask; m; m &= m - 1) nb[k++] = lab[__builtin_ctz(m)];
    return viol_labels(lab[v], nb, k);
}
// 0 = not sum-free, 1 = sum-free but not edge saturated, 2 = sum-free edge saturated  (definition level)
static int sat_def(int n, const int *lab, const uint32_t *adj) {
    for (int v = 0; v < n; v++) if (viol_vertex(n, lab, v, adj[v])) return 0;
    for (int u = 0; u < n; u++)
        for (int w = u + 1; w < n; w++) {
            if (adj[u] >> w & 1) continue;
            // G + uw : only N(u) and N(w) change; every other vertex was checked above
            if (!viol_vertex(n, lab, u, adj[u] | (1u << w)) && !viol_vertex(n, lab, w, adj[w] | (1u << u))) return 1;
        }
    return 2;
}

struct LStats {
    uint64_t checked = 0;
    uint64_t v_bde = 0, v_s1 = 0, v_s2 = 0, v_s3 = 0, v_l2 = 0, v_l3 = 0, v_l4 = 0, v_q = 0, v_lb = 0, v_edges = 0, v_in2 = 0, v_in3 = 0;
    uint64_t tight2[8] = {0}, tight3[8] = {0}, tight4[8] = {0};
    int max2[8] = {0}, max3[8] = {0}, max4[8] = {0};
    uint64_t edges_tight = 0;
    int min_excess = INT_MAX;
    uint64_t total_viol() const { return v_bde + v_s1 + v_s2 + v_s3 + v_l2 + v_l3 + v_l4 + v_q + v_lb + v_edges + v_in2 + v_in3; }
    void merge(const LStats &o) {
        checked += o.checked;
        v_bde += o.v_bde; v_s1 += o.v_s1; v_s2 += o.v_s2; v_s3 += o.v_s3; v_l2 += o.v_l2; v_l3 += o.v_l3; v_l4 += o.v_l4;
        v_q += o.v_q; v_lb += o.v_lb; v_edges += o.v_edges; v_in2 += o.v_in2; v_in3 += o.v_in3;
        for (int i = 0; i < 8; i++) {
            tight2[i] += o.tight2[i]; tight3[i] += o.tight3[i]; tight4[i] += o.tight4[i];
            max2[i] = std::max(max2[i], o.max2[i]); max3[i] = std::max(max3[i], o.max3[i]); max4[i] = std::max(max4[i], o.max4[i]);
        }
        edges_tight += o.edges_tight; min_excess = std::min(min_excess, o.min_excess);
    }
    void print(const char *tag) const {
        printf("[%s] saturated graphs checked: %llu   violations: total=%llu  (b=d+e:%llu S1:%llu S2:%llu S3:%llu L2:%llu L2-inner:%llu L3:%llu L3-inner:%llu L4:%llu Q_i:%llu b_(r)>=s(r):%llu |E|>=a(n):%llu)\n",
               tag, (unsigned long long)checked, (unsigned long long)total_viol(), (unsigned long long)v_bde, (unsigned long long)v_s1, (unsigned long long)v_s2,
               (unsigned long long)v_s3, (unsigned long long)v_l2, (unsigned long long)v_in2, (unsigned long long)v_l3, (unsigned long long)v_in3,
               (unsigned long long)v_l4, (unsigned long long)v_q, (unsigned long long)v_lb, (unsigned long long)v_edges);
        printf("[%s]   Lemma 2: t: max #labels / bound (times bound attained):", tag);
        for (int t = 0; t < 5; t++) printf("  t=%d: %d/%d (%llu)", t, max2[t], (1 << t) + t, (unsigned long long)tight2[t]);
        printf("\n[%s]   Lemma 3: t: max #good labels / bound (times attained):", tag);
        for (int t = 0; t < 5; t++) printf("  t=%d: %d/%d (%llu)", t, max3[t], 1 << t, (unsigned long long)tight3[t]);
        printf("\n[%s]   Lemma 4: c: max #{b<=c} / bound (times attained):", tag);
        for (int c = 0; c < 5; c++) printf("  c=%d: %d/%d (%llu)", c, max4[c], M_of(c), (unsigned long long)tight4[c]);
        printf("\n[%s]   min(|E|-a(n)) = %d ; graphs with |E| = a(n): %llu\n", tag, min_excess == INT_MAX ? -1 : min_excess, (unsigned long long)edges_tight);
    }
};

static void print_graph(int n, const int *lab, const uint32_t *adj) {
    printf("    GRAPH n=%d labels:", n);
    for (int i = 0; i < n; i++) printf(" %d", lab[i]);
    printf("  edges:");
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (adj[i] >> j & 1) printf(" %d-%d", i, j);
    printf("\n");
}

// Tests everything the proof claims about a sum-free edge saturated graph.  Returns #violations.
static int check_lemmas(int n, const int *lab, const uint32_t *adj, LStats &st) {
    int b[MAXN], d[MAXN], e[MAXN], mult[MAXN];
    uint32_t lowmask[MAXN];
    BS P[MAXN];
    int E = 0, viol = 0;
    for (int k = 1; k < n; k++) if (lab[k] < lab[k - 1]) { printf("INTERNAL: labels not sorted\n"); return 1; }
    for (int k = 0; k < n; k++) {
        b[k] = __builtin_popcount(adj[k] & ((1u << k) - 1));
        d[k] = 0; e[k] = 0; mult[k] = 0; lowmask[k] = 0;
        for (int j = 0; j < n; j++) {
            if (lab[j] == lab[k]) { mult[k]++; if (j < k) e[k]++; }
            if (lab[j] < lab[k] && (adj[k] >> j & 1)) { d[k]++; lowmask[k] |= 1u << j; }
        }
        E += __builtin_popcount(adj[k]);
        BS p; p[0] = 1;
        for (uint32_t m = lowmask[k]; m; m &= m - 1) p |= p << lab[__builtin_ctz(m)];
        p[0] = 0;            // nonempty subsets only (labels are positive, so no nonempty subset sums to 0)
        P[k] = p;
    }
    E /= 2;
    st.checked++;
    // --- "|E| = Sum b(u)" and "b(u) = d(u) + e(u)"
    { int sb = 0; for (int k = 0; k < n; k++) sb += b[k]; if (sb != E) { st.v_bde++; viol++; printf("VIOLATION sum b != |E|\n"); } }
    for (int k = 0; k < n; k++) if (b[k] != d[k] + e[k]) { st.v_bde++; viol++; printf("VIOLATION b=d+e at vertex %d\n", k); }
    // --- Lemma 1 (=>): (S1), (S2), (S3)
    for (int k = 0; k < n; k++) {
        if (viol_vertex(n, lab, k, lowmask[k])) { st.v_s1++; viol++; printf("VIOLATION S1 at %d\n", k); }
        for (int j = 0; j < n; j++) {
            if (j == k) continue;
            if (lab[j] == lab[k] && !(adj[k] >> j & 1)) { st.v_s2++; viol++; printf("VIOLATION S2 at %d,%d\n", k, j); }
            if (lab[j] < lab[k] && !(adj[k] >> j & 1) && !P[k][lab[k] - lab[j]]) { st.v_s3++; viol++; printf("VIOLATION S3 at u=%d w=%d\n", k, j); }
        }
    }
    // --- Lemma 2 and its proof steps
    for (int t = 0; t < n; t++) {
        int cnt = 0, Lstar = -1;
        for (int k = 0; k < n; k++) {
            if (k > 0 && lab[k] == lab[k - 1]) continue;       // first vertex of each label class
            bool any = false;
            for (int j = k; j < n && lab[j] == lab[k]; j++) if (d[j] <= t) any = true;
            if (any) { cnt++; Lstar = lab[k]; }
        }
        int bound = (t < 20) ? (1 << t) + t : INT_MAX;
        if (cnt > bound) { st.v_l2++; viol++; printf("VIOLATION Lemma 2: t=%d count=%d bound=%d\n", t, cnt, bound); }
        if (t < 8) { st.max2[t] = std::max(st.max2[t], cnt); if (cnt == bound) st.tight2[t]++; }
        if (cnt == 0) continue;
        for (int us = 0; us < n; us++) {
            if (lab[us] != Lstar || d[us] > t) continue;
            int f = d[us];
            int nlab = 0; { int prev = -1; for (uint32_t m = lowmask[us]; m; m &= m - 1) { int x = lab[__builtin_ctz(m)]; if (x != prev) nlab++; prev = x; } }
            int psz = (int)P[us].count();
            bool ok = (nlab <= f) && (f >= 20 || psz <= (1 << f) - 1) && (cnt <= 1 + nlab + psz);
            // every other such label L is the label of a vertex in N^-(u*) or L = L* - p
            for (int k = 0; k < n; k++) {
                if (k > 0 && lab[k] == lab[k - 1]) continue;
                if (lab[k] >= Lstar) continue;
                bool any = false; for (int j = k; j < n && lab[j] == lab[k]; j++) if (d[j] <= t) any = true;
                if (!any) continue;
                // the proof takes "some vertex w" with that label: test every w
                for (int j = k; j < n && lab[j] == lab[k]; j++)
                    if (!(lowmask[us] >> j & 1) && !P[us][Lstar - lab[k]]) ok = false;
            }
            if (!ok) { st.v_in2++; viol++; printf("VIOLATION Lemma 2 proof step: t=%d u*=%d\n", t, us); }
        }
    }
    // --- Lemma 3 and its proof steps
    for (int t = 0; t < n; t++) {
        int cnt = 0, Lstar = -1;
        bool good[MAXN];
        for (int k = 0; k < n; k++) good[k] = false;
        for (int k = 0; k < n; k++) {
            if (k > 0 && lab[k] == lab[k - 1]) continue;
            bool any = false;
            for (int j = k; j < n && lab[j] == lab[k]; j++) if (d[j] <= t) any = true;
            if (any && mult[k] >= 2) { cnt++; Lstar = lab[k]; good[k] = true; }
        }
        int bound = (t < 20) ? (1 << t) : INT_MAX;
        if (cnt > bound) { st.v_l3++; viol++; printf("VIOLATION Lemma 3: t=%d count=%d bound=%d\n", t, cnt, bound); }
        if (t < 8) { st.max3[t] = std::max(st.max3[t], cnt); if (cnt == bound) st.tight3[t]++; }
        if (cnt == 0) continue;
        for (int us = 0; us < n; us++) {
            if (lab[us] != Lstar || d[us] > t) continue;
            int f = d[us];
            // multiplicities c_i of the distinct labels in N^-(u*)
            long long prod = 1; int csum = 0;
            for (int k = 0; k < n; k++) {
                if (k > 0 && lab[k] == lab[k - 1]) continue;
                int ci = 0; for (int j = k; j < n && lab[j] == lab[k]; j++) if (lowmask[us] >> j & 1) ci++;
                if (ci) { prod *= (ci + 1); csum += ci; }
            }
            long long psz = (long long)P[us].count();
            bool ok = (csum == f) && (psz <= prod - 1);
            int a = 0;
            for (int k = 0; k < n; k++) {
                if (!good[k] || lab[k] >= Lstar) continue;
                bool allin = true; int ci = 0;
                for (int j = k; j < n && lab[j] == lab[k]; j++) { if (lowmask[us] >> j & 1) ci++; else allin = false; }
                if (!allin) { if (!P[us][Lstar - lab[k]]) ok = false; }
                else { a++; if (ci < 2) ok = false; }
            }
            if (2 * a > f) ok = false;
            // |P| <= (3/4)^a 2^f - 1   <=>   4^a (|P|+1) <= 3^a 2^f
            {
                long double lhs = (long double)(psz + 1), rhs = 1;
                for (int i = 0; i < a; i++) { lhs *= 4; rhs *= 3; }
                for (int i = 0; i < f; i++) rhs *= 2;
                if (lhs > rhs) ok = false;
            }
            if (cnt > 1 + a + psz) ok = false;
            if (!ok) { st.v_in3++; viol++; printf("VIOLATION Lemma 3 proof step: t=%d u*=%d a=%d f=%d |P|=%lld prod=%lld\n", t, us, a, f, psz, prod); }
        }
    }
    // --- Lemma 4 and the sets Q_i
    for (int c = 0; c < n; c++) {
        int cnt = 0; int q[MAXN + 2];
        for (int i = 0; i < MAXN + 2; i++) q[i] = 0;
        for (int k = 0; k < n; k++) if (b[k] <= c) { cnt++; q[e[k] + 1]++; }
        int bound = (c < 20) ? M_of(c) : INT_MAX;
        if (cnt > bound) { st.v_l4++; viol++; printf("VIOLATION Lemma 4: c=%d count=%d bound=%d\n", c, cnt, bound); }
        if (c < 8) { st.max4[c] = std::max(st.max4[c], cnt); if (cnt == bound) st.tight4[c]++; }
        if (c < 20) {
            bool ok = q[1] <= (1 << c) + c;
            for (int i = 2; i <= c + 1 && i < MAXN + 2; i++) if (q[i] > (1 << (c + 1 - i))) ok = false;
            for (int i = c + 2; i < MAXN + 2; i++) if (q[i] != 0) ok = false;
            // distinct labels inside each Q_i
            for (int i = 1; i <= n; i++) { int prev = -1; for (int k = 0; k < n; k++) if (b[k] <= c && e[k] == i - 1) { if (lab[k] == prev) ok = false; prev = lab[k]; } }
            if (!ok) { st.v_q++; viol++; printf("VIOLATION Q_i bound: c=%d\n", c); }
        }
    }
    // --- lower bound: b_(r) >= s(r), |E| >= a(n)
    {
        int bs[MAXN]; for (int k = 0; k < n; k++) bs[k] = b[k];
        std::sort(bs, bs + n);
        for (int r = 1; r <= n; r++) if (bs[r - 1] < s_of(r)) { st.v_lb++; viol++; printf("VIOLATION b_(r) >= s(r): r=%d\n", r); break; }
        int an = a_of(n);
        if (E < an) { st.v_edges++; viol++; printf("VIOLATION |E|=%d < a(%d)=%d\n", E, n, an); }
        if (E == an) st.edges_tight++;
        st.min_excess = std::min(st.min_excess, E - an);
    }
    if (viol) print_graph(n, lab, adj);
    return viol;
}
