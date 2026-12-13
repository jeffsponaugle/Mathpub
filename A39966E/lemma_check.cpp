// lemma_check.cpp -- numerical stress test of the two counting claims used in the proof.
//
// For a label multiset with distinct values v_1<...<v_k, multiplicities m_j and minimal
// lower-neighbourhood sizes f_j (see NOTES.md), the proof of the lower bound uses
//
//   Claim A:  #{ j : f_j <= t }              <= 2^t + t
//   Claim B:  #{ j : m_j >= 2, f_j <= t }    <= 2^t
//   Lemma  :  #{ (j,i) : 1<=i<=m_j, f_j + i - 1 <= c }  <=  2^(c+1) + c - 1
//
// Mode "exh B T":   EVERY multiset with labels in [1..B] and multiplicities in [0..T+1]
//                   (multiplicities beyond T+1 behave like T+1 for sizes <= T) is tested
//                   for all t, c <= T.
// Mode "rnd B T trials seed": random multisets with labels in [1..B].
//
// The program reports the largest values observed (to show the claims are tight) and
// aborts with a message on any violation.
#include <cstdio>
#include <cstdlib>
#include <random>
using namespace std;

typedef unsigned __int128 u128;
static int B, T;
static int val[130], mlt[130], fv[130];
static int cnt_[130];
static long long tested = 0;
static int maxA[8], maxB_[8], maxW[8];
static const int INFF = 99;

static int kcur, xcur;

// search for D of size exactly `need` more elements; P = subset sums incl. 0
static bool findD(int i, int left, u128 P) {
    if (left == 0 || i == kcur) {
        if (left != 0) return false;
        if ((P >> xcur) & 1) return false;                // x must not be a subset sum
        for (int a = 0; a < kcur; a++)
            if (cnt_[a] < mlt[a] && !((P >> (xcur - val[a])) & 1)) return false;
        return true;
    }
    u128 Q = P;
    for (int c = 0; c <= mlt[i] && c <= left; c++) {
        cnt_[i] = c;
        if (findD(i + 1, left - c, Q)) { cnt_[i] = 0; return true; }
        Q |= Q << val[i];
    }
    cnt_[i] = 0;
    return false;
}

// minimal |D| for a new class with value x above the current k classes, capped at T
static int fmin_capped(int k, int x) {
    if (k == 0) return 0;
    kcur = k; xcur = x;
    for (int t = 1; t <= T; t++) {
        for (int a = 0; a < k; a++) cnt_[a] = 0;
        if (findD(0, t, (u128)1)) return t;
    }
    return INFF;
}

static void check(int k) {
    tested++;
    for (int t = 0; t <= T; t++) {
        int A = 0, Bc = 0, W = 0;
        for (int j = 0; j < k; j++) {
            if (fv[j] <= t) {
                A++;
                if (mlt[j] >= 2) Bc++;
                int w = t + 1 - fv[j];
                W += (mlt[j] < w) ? mlt[j] : w;
            }
        }
        if (A > maxA[t]) maxA[t] = A;
        if (Bc > maxB_[t]) maxB_[t] = Bc;
        if (W > maxW[t]) maxW[t] = W;
        if (A > (1 << t) + t || Bc > (1 << t) || W > (1 << (t + 1)) + t - 1) {
            printf("VIOLATION at t=%d: A=%d B=%d W=%d  multiset:", t, A, Bc, W);
            for (int j = 0; j < k; j++) printf(" %d^%d(f=%d)", val[j], mlt[j], fv[j]);
            printf("\n");
            exit(2);
        }
    }
}

static void dfs(int k, int nextLabel) {
    check(k);
    for (int x = nextLabel; x <= B; x++) {
        int f = fmin_capped(k, x);
        val[k] = x; fv[k] = f;
        for (int m = 1; m <= T + 1; m++) {
            mlt[k] = m;
            dfs(k + 1, x + 1);
        }
    }
}

static void report(const char *mode) {
    printf("%s: B=%d T=%d  multisets tested: %lld  -- no violation\n", mode, B, T, tested);
    for (int t = 0; t <= T; t++)
        printf("   t=%d: max #{f<=t} = %d (bound %d);  max #{m>=2,f<=t} = %d (bound %d);  "
               "max #{back-degree<=t} = %d (bound %d)\n",
               t, maxA[t], (1 << t) + t, maxB_[t], 1 << t, maxW[t], (1 << (t + 1)) + t - 1);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: lemma_check exh B T | rnd B T trials seed\n"); return 1; }
    B = atoi(argv[2]); T = atoi(argv[3]);
    if (B > 120 || T > 6) { fprintf(stderr, "limits: B<=120, T<=6\n"); return 1; }
    if (argv[1][0] == 'e') {
        dfs(0, 1);
        report("exhaustive");
    } else {
        long long trials = atoll(argv[4]);
        unsigned seed = argc > 5 ? (unsigned)atoi(argv[5]) : 1u;
        mt19937 rng(seed);
        for (long long it = 0; it < trials; it++) {
            // random multiset: each label present with probability p, multiplicity biased small
            double p = 0.15 + 0.7 * (rng() % 1000) / 1000.0;
            int style = rng() % 4;
            int k = 0;
            for (int x = 1; x <= B; x++) {
                bool take;
                if (style == 0) take = (rng() % 1000) < 1000 * p;
                else if (style == 1) take = (x % 2 == 1) ? (rng() % 1000) < 900 : ((x & (x - 1)) == 0 || (rng() % 1000) < 100);
                else if (style == 2) take = (rng() % 1000) < 1000 * p * (x <= B / 2 ? 1.0 : 0.5);
                else take = (x % 2 == 1) ? (rng() % 1000) < 600 : (rng() % 1000) < 300;
                if (!take) continue;
                int m = 1;
                while (m <= T && (rng() % 100) < 40) m++;
                val[k] = x; mlt[k] = m;
                fv[k] = fmin_capped(k, x);
                k++;
            }
            check(k);
        }
        report("random");
    }
    return 0;
}
