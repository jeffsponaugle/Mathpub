// intsearch.cpp -- exhaustive search over label multisets with all labels <= B.
//
// Uses the per-vertex decomposition (see NOTES.md / formula.py):
//   cost(multiset) = sum over distinct values v_j (mult m_j) of  C(m_j,2) + m_j * f_j
// Classes are added in increasing order of value; branch and bound on the total cost.
//
// For a fixed bound B on the labels this search is exhaustive, so it gives
//   aB(n) = min edges over all labelings with labels in [1..B]   (an UPPER bound on a(n)).
// The matching lower bounds (arbitrary labels) come from symsearch.
//
// Usage: intsearch nmin nmax B [maxprint]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
using namespace std;

typedef unsigned __int128 u128;

static const int MAXC = 40;       // max classes
static int N, B, budget;
static int val[MAXC], mult_[MAXC], fval[MAXC];
static int LBrest[MAXC + 2][MAXC + 2];
static long long nodes = 0, nsol = 0;
static int maxprint = 5;
static u128 RANGE;                // bits 1..B

static inline int tmin(int j) {   // least t with 2^t + t >= j  (j = index of class, 1-based)
    if (j <= 1) return 0;
    int t = 1;
    while ((1 << t) + t < j) t++;
    return t;
}

static void initLB() {
    for (int j = MAXC + 1; j >= 1; j--)
        for (int r = 0; r <= MAXC; r++) {
            if (r == 0) { LBrest[j][r] = 0; continue; }
            if (j == MAXC + 1) { LBrest[j][r] = 1 << 20; continue; }
            int best = 1 << 20;
            for (int m = 1; m <= r; m++) {
                int c = m * (m - 1) / 2 + m * tmin(j) + LBrest[j + 1][r - m];
                if (c < best) best = c;
            }
            LBrest[j][r] = best;
        }
}

// ---- enumeration of all D (count vectors) of size <= Fmax over the current k classes ----
static int kcur, Fmax_cur;
static u128 Mt[8];                // Mt[t] = set of x > max reachable with some D of size t
static int cnt_[MAXC];

static void enumD(int i, int size, u128 P) {
    if (i == kcur) {
        // P = subset sums of D incl. empty (bit 0).  x valid iff x not in P and for every
        // class with a copy outside D: (x - v) in P.
        u128 X = RANGE & ~P;
        for (int a = 0; a < kcur && X; a++)
            if (cnt_[a] < mult_[a]) X &= (P << val[a]);
        Mt[size] |= X;
        return;
    }
    // class i: take c copies
    u128 Q = P;
    for (int c = 0; c <= mult_[i] && size + c <= Fmax_cur; c++) {
        cnt_[i] = c;
        enumD(i + 1, size + c, Q);
        Q |= Q << val[i];
    }
    cnt_[i] = 0;
}

static void printSolution(int k, int cost) {
    printf("  n=%d cost=%d :", N, cost);
    for (int i = 0; i < k; i++) {
        if (mult_[i] == 1) printf(" %d", val[i]);
        else printf(" %d^%d", val[i], mult_[i]);
    }
    printf("   [f:");
    for (int i = 0; i < k; i++) printf(" %d", fval[i]);
    printf("]\n");
}

static void dfs(int k, int cnt, int cost) {
    nodes++;
    int r = N - cnt;
    if (r == 0) {
        nsol++;
        if (nsol <= maxprint) printSolution(k, cost);
        return;
    }
    if (k >= MAXC - 1) return;
    // largest f worth considering for the next class
    int Fmax = -1;
    for (int m = 1; m <= r; m++) {
        int slack = budget - cost - m * (m - 1) / 2 - LBrest[k + 2][r - m];
        if (slack < 0) continue;
        int f = slack / m;
        if (f > Fmax) Fmax = f;
    }
    if (Fmax < 0) return;
    if (Fmax > 7) Fmax = 7;
    int lo = (k == 0) ? 1 : val[k - 1] + 1;
    if (lo > B) return;
    u128 fm[8];
    if (k == 0) {
        // first class: f = 0, any value
        for (int t = 0; t < 8; t++) fm[t] = 0;
        fm[0] = RANGE;
    } else {
        kcur = k; Fmax_cur = Fmax;
        for (int t = 0; t < 8; t++) Mt[t] = 0;
        enumD(0, 0, (u128)1);
        for (int t = 0; t < 8; t++) fm[t] = Mt[t];
    }
    u128 above = RANGE & ~((((u128)1) << lo) - 1);
    u128 done = 0;
    for (int f = 0; f <= Fmax; f++) {
        u128 cand = fm[f] & above & ~done;
        done |= cand;
        while (cand) {
            uint64_t lo64 = (uint64_t)cand, hi64 = (uint64_t)(cand >> 64);
            int x = lo64 ? __builtin_ctzll(lo64) : 64 + __builtin_ctzll(hi64);
            cand &= cand - 1;
            for (int m = 1; m <= r; m++) {
                int c2 = cost + m * (m - 1) / 2 + m * f;
                if (c2 > budget) break;
                if (c2 + LBrest[k + 2][r - m] > budget) continue;
                val[k] = x; mult_[k] = m; fval[k] = f;
                dfs(k + 1, cnt + m, c2);
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: intsearch nmin nmax B [maxprint]\n"); return 1; }
    int nmin = atoi(argv[1]), nmax = atoi(argv[2]);
    B = atoi(argv[3]);
    if (argc >= 5) maxprint = atoi(argv[4]);
    if (B > 126) { fprintf(stderr, "B must be <= 126\n"); return 1; }
    RANGE = 0;
    for (int x = 1; x <= B; x++) RANGE |= ((u128)1) << x;
    initLB();
    for (N = nmin; N <= nmax; N++) {
        for (budget = LBrest[1][N];; budget++) {
            nodes = 0; nsol = 0;
            dfs(0, 0, 0);
            if (nsol > 0) {
                printf("n=%d  B=%d  min_edges=%d  countLB=%d (#optimal multisets with labels<=B: %lld, nodes %lld)\n",
                       N, B, budget, LBrest[1][N], nsol, nodes);
                fflush(stdout);
                break;
            }
        }
    }
    return 0;
}
