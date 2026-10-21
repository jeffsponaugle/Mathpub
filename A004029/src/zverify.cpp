// zverify.cpp -- independent count of space-group types for single Z-classes.
//
// PURPOSE
//   For one arithmetic class (Z-class) -- a finite group G <= GL_n(Z) given
//   by generators, together with generators of its normalizer N in GL_n(Z) --
//   count the space-group types with point group G
//     affine  : up to affine conjugacy                 (summands of A004029)
//     proper  : up to orientation-preserving conjugacy (summands of A006227)
//     pairs   = proper - affine                        (summands of A395859)
//   This program shares no code with CARAT.  CARAT only supplies the input:
//   the list of Z-classes and the normalizer generators (written by
//   `enantio -k`).  Every number in the README was computed by zverify.
//
// METHOD
//   1. G is enumerated by closing the generators under multiplication.
//   2. H = H^1(G, Q^n/Z^n) is computed from the whole Cayley graph, so no
//      presentation is needed (a wrong presentation is exactly what breaks
//      CARAT's cohomology in 10 six-dimensional cases).  A cocycle is given
//      by its values t = (t_1..t_k) in Q^(nk) on the k generators.  Along a
//      breadth-first spanning tree, t(g g_i) = t(g) + g t_i defines
//      t(g) = T_g t with an n x nk integer matrix T_g.  Each non-tree edge
//      g -> h = g g_i gives the condition (T_g + g E_i - T_h) t in Z^n, where
//      E_i selects t_i.  With C the matrix of all conditions,
//          H = { t : C t integral } / (ker C + Z^(nk)),
//      and if U C V = diag(S_11, ..., S_rr, 0, ...) is a Smith form,
//      H = (+)_j Z/S_jj (j <= r), with representatives t = V e_j / S_jj.
//      (ker C over Q is exactly the coboundaries, since H^1(G, Q^n) = 0.)
//   3. An element x of N acts by (x.t)(g_i) = x t(x^-1 g_i x), which is
//      linear in t: block row i of the nk x nk matrix A_x is x T_h with
//      h = x^-1 g_i x.  In Smith coordinates the action on H is
//      V^-1 A_x V, reduced modulo the S_jj.
//   4. Orbits of N on H (affine types) and on H x {+1,-1} (orientation-
//      preserving types; x acts on the sign by det x) are counted by
//      breadth-first search for |H| <= 2^16, otherwise by Burnside's lemma
//      over the image of N in Aut(H) x {+-1}, otherwise by search up to
//      2^EXPLICIT_LOG2.  If N <= SL_n(Z) every type splits, and the Z-class
//      itself is chiral (proper == 2 * affine).
//
// SELF-CHECKS (any failure aborts this Z-class with an ERROR line)
//   every normalizer generator conjugates G into G; every computed action
//   is an automorphism of H; G itself acts trivially on H; every elementary
//   divisor of H divides |G|; Burnside sums are divisible by the image order.
//
// USAGE
//   zverify [-x=k] [-y=n] file...
//     -x=k   explicit-search fallback limit 2^k (default 24)
//     -y=n   maximum size of the image of N for Burnside (default 3000000;
//            also capped at ~768 MB of keys)
//   A file argument "A+B" takes the generators from A and the union of the
//   normalizer generators of A and B; B must list the same generators (e.g.
//   the output of CARAT's Normalizer for A).  Used for the normalizer
//   cross-checks.
//
// OUTPUT, one tab-separated line per file (one write per line, so several
// processes may share stdout):
//     file  |G|  H  affine  proper  pairs  improper  method
//   H is written d1xd2x... (1 if trivial); improper = 1 if a generator of G
//   has det -1; method = trivial | explicit | burnside.  On error:
//     file  ERROR  message
//   Exit status 0 if every file succeeded, 2 if any failed, 1 on usage error.
//
// FAILURE MODES (reported as ERROR lines): unreadable or rational input;
//   matrix entries outside 16 bits; |G| > 2,000,000 (or an infinite group);
//   lattice entries above 2^100 in the constraint basis ("HNF overflow");
//   an elementary divisor > 65535; any failed self-check; |H| and the image
//   of N both too large to count.
//
// BUILD
//   make zverify    (C++17, GMP/gmpxx)

#include <gmpxx.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using std::string;
using std::vector;
#include "carat_io.hpp"

// Options (see USAGE): fallback limit for the explicit search, and the
// maximum number of image elements Burnside may store.
static int EXPLICIT_LOG2 = 24;
static long MAX_IMAGE = 3000000;

// ---------------------------------------------------------------- lattice insertion (HNF)

// RowLattice -- incremental echelon basis of the integer lattice spanned by
// the rows inserted so far (the cocycle conditions of step 2).
//   nc      number of columns (n*k)
//   piv[c]  the basis row whose first nonzero entry is in column c, or empty
// insert(v, file) reduces v against the basis column by column; where both
// v and the basis row have nonzero entries that do not divide each other,
// the two rows are replaced by a unimodular (extended-gcd) combination, so
// the spanned lattice never changes.  After every change reduce_row() keeps
// the entries of a basis row in later pivot columns in [0, pivot), which
// limits coefficient growth.  Arithmetic is 128-bit; fail() ("HNF overflow")
// if an entry would exceed 2^100.  Cost per insertion O(nc^2); most of the
// |G|*k*n inserted rows reduce to zero quickly.
struct RowLattice {
    int nc;
    vector<vector<i128>> piv;  // piv[c] = basis row with pivot at column c (empty if none)
    explicit RowLattice(int n) : nc(n), piv(n) {}
    static bool big(i128 x) { return x > ((i128)1 << 100) || x < -((i128)1 << 100); }
    void insert(vector<i128> v, const string &file)
    {
        for (int c = 0; c < nc; c++) {
            if (v[c] == 0) continue;
            if (piv[c].empty()) {
                if (v[c] < 0) for (auto &x : v) x = -x;
                piv[c] = v;
                reduce_row(c);
                return;
            }
            vector<i128> &b = piv[c];
            i128 p = b[c], q = v[c];
            if (q % p == 0) {
                i128 f = q / p;
                for (int j = c; j < nc; j++) { v[j] -= f * b[j]; if (big(v[j])) fail(file, "HNF overflow"); }
                continue;
            }
            // extended gcd: u p + w q = g
            i128 r0 = p, r1 = q, s0 = 1, s1 = 0, t0 = 0, t1 = 1;
            while (r1 != 0) {
                i128 qq = r0 / r1, tmp;
                tmp = r0 - qq * r1; r0 = r1; r1 = tmp;
                tmp = s0 - qq * s1; s0 = s1; s1 = tmp;
                tmp = t0 - qq * t1; t0 = t1; t1 = tmp;
            }
            i128 g = r0, u = s0, w = t0;
            if (g < 0) { g = -g; u = -u; w = -w; }
            i128 pg = p / g, qg = q / g;
            vector<i128> nb(nc), nv(nc);
            for (int j = c; j < nc; j++) {
                nb[j] = u * b[j] + w * v[j];
                nv[j] = pg * v[j] - qg * b[j];
                if (big(nb[j]) || big(nv[j])) fail(file, "HNF overflow");
            }
            b = nb;
            reduce_row(c);
            v = nv;
        }
    }
    // reduce entries of row c at later pivot columns modulo those pivots
    void reduce_row(int c)
    {
        vector<i128> &b = piv[c];
        for (int j = c + 1; j < nc; j++) {
            if (piv[j].empty() || b[j] == 0) continue;
            i128 p = piv[j][j];
            i128 f = b[j] / p;
            if (b[j] - f * p < 0) f -= 1;
            if (f == 0) continue;
            for (int t = j; t < nc; t++) b[t] -= f * piv[j][t];
        }
    }
};

// ---------------------------------------------------------------- SNF with V, V^-1 (GMP)

// SNF -- result of snf(): the nonzero elementary divisors diag[0..r-1]
// (diag[0] | diag[1] | ...) and the column transformation V with its
// inverse Vi, such that U W V = diag for some unimodular U.
struct SNF {
    vector<mpz_class> diag;            // nonzero elementary divisors (rank r)
    vector<vector<mpz_class>> V, Vi;   // nk x nk, U W V = S, Vi = V^-1
};

// snf -- Smith normal form with column transformation (exact, GMP).
//   A   R x nc integer matrix (rows of the lattice basis W)
//   nc  number of columns
// Returns diag, V and V^-1 (see SNF).  Row operations are applied to A only,
// since the condition "W t integral" does not change under them; column
// operations are also applied to V and, inversely, to Vi.
// Method: repeatedly move the smallest nonzero entry to the pivot, clear its
// row and column by division with remainder, and fold in any row whose
// entries the pivot does not divide, until the pivot divides everything
// left.  No failure modes besides time and memory (GMP is exact); the
// matrices here are at most n*k = 7*7 wide.
static SNF snf(vector<vector<mpz_class>> A, int nc)
{
    int R = (int)A.size();
    SNF S;
    S.V.assign(nc, vector<mpz_class>(nc));
    S.Vi.assign(nc, vector<mpz_class>(nc));
    for (int i = 0; i < nc; i++) S.V[i][i] = S.Vi[i][i] = 1;
    // column op: col dst += f col src  => V same; Vi: row src -= f row dst
    auto col_add = [&](int dst, int src, const mpz_class &f) {
        for (int i = 0; i < R; i++) A[i][dst] += f * A[i][src];
        for (int i = 0; i < nc; i++) S.V[i][dst] += f * S.V[i][src];
        for (int j = 0; j < nc; j++) S.Vi[src][j] -= f * S.Vi[dst][j];
    };
    auto col_swap = [&](int a, int b) {
        if (a == b) return;
        for (int i = 0; i < R; i++) std::swap(A[i][a], A[i][b]);
        for (int i = 0; i < nc; i++) std::swap(S.V[i][a], S.V[i][b]);
        std::swap(S.Vi[a], S.Vi[b]);
    };
    int t = 0;
    while (t < R && t < nc) {
        // pivot: smallest nonzero |entry| in the remaining block
        int bi = -1, bj = -1;
        for (int i = t; i < R; i++)
            for (int j = t; j < nc; j++)
                if (A[i][j] != 0 && (bi < 0 || abs(A[i][j]) < abs(A[bi][bj]))) { bi = i; bj = j; }
        if (bi < 0) break;
        std::swap(A[t], A[bi]);
        col_swap(t, bj);
        for (;;) {
            bool clean = true;
            for (int j = t + 1; j < nc; j++) {
                if (A[t][j] == 0) continue;
                mpz_class q;
                mpz_fdiv_q(q.get_mpz_t(), A[t][j].get_mpz_t(), A[t][t].get_mpz_t());
                col_add(j, t, -q);
                if (A[t][j] != 0) clean = false;
            }
            for (int i = t + 1; i < R; i++) {
                if (A[i][t] == 0) continue;
                mpz_class q;
                mpz_fdiv_q(q.get_mpz_t(), A[i][t].get_mpz_t(), A[t][t].get_mpz_t());
                for (int j = t; j < nc; j++) A[i][j] -= q * A[t][j];
                if (A[i][t] != 0) clean = false;
            }
            if (clean) {
                int bad = -1;
                for (int i = t + 1; i < R && bad < 0; i++)
                    for (int j = t + 1; j < nc; j++)
                        if (A[i][j] % A[t][t] != 0) { bad = i; break; }
                if (bad < 0) break;
                for (int j = t; j < nc; j++) A[t][j] += A[bad][j];
                continue;
            }
            // bring the smallest nonzero entry of row t / column t to (t,t)
            int mi = t, mj = t;
            for (int j = t; j < nc; j++)
                if (A[t][j] != 0 && abs(A[t][j]) < abs(A[mi][mj])) { mi = t; mj = j; }
            for (int i = t; i < R; i++)
                if (A[i][t] != 0 && abs(A[i][t]) < abs(A[mi][mj])) { mi = i; mj = t; }
            if (mi != t) std::swap(A[t], A[mi]);
            if (mj != t) col_swap(t, mj);
        }
        if (A[t][t] < 0) for (int j = t; j < nc; j++) A[t][j] = -A[t][j];
        S.diag.push_back(A[t][t]);
        t++;
    }
    return S;
}

// ---------------------------------------------------------------- the finite abelian group H

// HGrp -- H = Z/d[0] x ... x Z/d[m-1] in Smith form (1 < d[0] | d[1] | ...),
// with log2h = log2 |H| and L = d[m-1], the exponent.  Elements are integer
// vectors x with 0 <= x[i] < d[i]; endomorphisms are m*m row-major matrices
// acting on columns modulo d[row].
struct HGrp {
    int m = 0;
    vector<int> d;
    double log2h = 0;
    int L = 1;
};

// fixcount -- number of fixed points |Fix(A)| = |ker(A - 1)| of an
// endomorphism A of H.
//   H  the group;  A  m*m action matrix (row-major), well defined on H
// Returns the count as a 128-bit integer.
// Method: |ker| = |coker| for an endomorphism of a finite group, so this is
// the index of the lattice spanned by the columns of [A - 1 | diag(d)].
// Column-wise Hermite elimination row by row, modulo L (L e_k lies in the
// lattice for every k); the pivot of row r contributes gcd(pivot, L), and
// the vector (-L/g) * pivot, zero in row r, is kept as a new column so that
// no lattice vector is lost.  Cost O(m^3).  No failure modes.
static u128 fixcount(const HGrp &H, const vector<int> &A)
{
    int m = H.m;
    long long L = H.L;
    vector<vector<long long>> cols;
    for (int c = 0; c < m; c++) {
        vector<long long> v(m);
        for (int r = 0; r < m; r++) {
            long long x = A[r * m + c] - (r == c);
            x %= L; if (x < 0) x += L;
            v[r] = x;
        }
        cols.push_back(v);
    }
    for (int c = 0; c < m; c++) {
        vector<long long> v(m, 0);
        v[c] = H.d[c] % L;
        cols.push_back(v);
    }
    vector<char> active(cols.size(), 1);
    u128 index = 1;
    for (int r = 0; r < m; r++) {
        int piv = -1;
        for (size_t c = 0; c < cols.size(); c++) {
            if (!active[c] || cols[c][r] == 0) continue;
            if (piv < 0) { piv = (int)c; continue; }
            long long a = cols[piv][r], b = cols[c][r];
            long long r0 = a, r1 = b, s0 = 1, s1 = 0, t0 = 0, t1 = 1;
            while (r1) {
                long long q = r0 / r1, tmp;
                tmp = r0 - q * r1; r0 = r1; r1 = tmp;
                tmp = s0 - q * s1; s0 = s1; s1 = tmp;
                tmp = t0 - q * t1; t0 = t1; t1 = tmp;
            }
            long long g = r0, u = s0, v = t0, ag = a / g, bg = b / g;
            for (int k = r; k < m; k++) {
                i128 p = cols[piv][k], q = cols[c][k];
                i128 np = (u * p + v * q) % L, nq = (-bg * p + ag * q) % L;
                if (np < 0) np += L;
                if (nq < 0) nq += L;
                cols[piv][k] = (long long)np;
                cols[c][k] = (long long)nq;
            }
        }
        if (piv < 0) { index *= (u128)L; continue; }
        long long a = cols[piv][r];
        long long r0 = a, r1 = L;
        while (r1) { long long q = r0 / r1, tmp = r0 - q * r1; r0 = r1; r1 = tmp; }
        long long g = r0;
        index *= (u128)g;
        long long Lg = L / g;
        vector<long long> Q(m, 0);
        bool nz = false;
        for (int k = r + 1; k < m; k++) {
            i128 q = ((i128)(-Lg) * cols[piv][k]) % L;
            if (q < 0) q += L;
            Q[k] = (long long)q;
            if (q) nz = true;
        }
        active[piv] = 0;
        if (nz) { cols.push_back(Q); active.push_back(1); }
    }
    return index;
}

// is_aut -- is x -> A x an automorphism of H?  True iff A is well defined
// (d[r] divides A[r][c] * d[c] for all r, c) and injective (|ker A| = 1,
// computed as fixcount() of A + 1).  A false answer for a normalizer element
// means the action was computed wrongly; analyze() then fails.
static bool is_aut(const HGrp &H, const vector<int> &A)
{
    int m = H.m;
    for (int r = 0; r < m; r++)
        for (int c = 0; c < m; c++)
            if (((long long)A[r * m + c] * H.d[c]) % H.d[r] != 0) return false;
    vector<int> B(A);
    for (int i = 0; i < m; i++) B[i * m + i] += 1;
    return fixcount(H, B) == 1;
}

// Gen -- one generator of the image of N in Aut(H) x {+-1}: its action A on
// H (m*m, row-major) and its sign s = det of the normalizer element.
struct Gen {
    vector<int> A;
    int s;
};

// burnside -- count orbits with Burnside's lemma over the image of N.
//   H    the group;  G  generators (A, s) of the image I
//   oH   out: number of orbits on H;  oHS  out: number of orbits on H x {+-1}
// Returns false (leaving oH, oHS untouched) if I has more elements than
// min(MAX_IMAGE, ~768 MB of keys); the caller then searches explicitly.
// I is enumerated as the closure of the identity under left multiplication
// by the generators; elements are keyed by their bytes (entries < 65536)
// and sign.  Then
//     #orbits(H)         = (1/|I|) sum over (A,s) in I of |Fix(A)|,
//     #orbits(H x {+-1}) = (1/|I|) sum over (A,+1) in I of 2 |Fix(A)|.
// Throws if a sum is not divisible by |I| (a wrong action matrix).
static bool burnside(const HGrp &H, const vector<Gen> &G, u128 &oH, u128 &oHS)
{
    int m = H.m, mm = m * m;
    struct Hs {
        size_t operator()(const string &s) const { return std::hash<string>()(s); }
    };
    std::unordered_map<string, int> idx;
    vector<string> elts;
    auto enc = [&](const vector<int> &A, int s) {
        string k(mm * 2 + 1, '\0');
        for (int i = 0; i < mm; i++) { k[2 * i] = (char)(A[i] & 0xff); k[2 * i + 1] = (char)(A[i] >> 8); }
        k[mm * 2] = (char)(s > 0);
        return k;
    };
    auto dec = [&](const string &k, vector<int> &A, int &s) {
        A.resize(mm);
        for (int i = 0; i < mm; i++) A[i] = (unsigned char)k[2 * i] | ((unsigned char)k[2 * i + 1] << 8);
        s = k[mm * 2] ? 1 : -1;
    };
    vector<int> I(mm, 0);
    for (int i = 0; i < m; i++) I[i * m + i] = 1 % H.d[i];
    elts.push_back(enc(I, 1));
    idx[elts[0]] = 0;
    vector<int> E, P(mm);
    int es;
    for (size_t k = 0; k < elts.size(); k++) {
        dec(elts[k], E, es);
        for (auto &g : G) {
            for (int r = 0; r < m; r++)
                for (int c = 0; c < m; c++) {
                    long long s = 0;
                    for (int t = 0; t < m; t++) s += (long long)g.A[r * m + t] * E[t * m + c];
                    P[r * m + c] = (int)(s % H.d[r]);
                }
            string key = enc(P, g.s * es);
            if (!idx.count(key)) {
                long memcap = (768L << 20) / (long)(2 * (2 * mm + 1) + 64);
                if ((long)elts.size() >= std::min(MAX_IMAGE, memcap)) return false;
                idx[key] = (int)elts.size();
                elts.push_back(key);
            }
        }
    }
    u128 sumAll = 0, sumPlus = 0;
    for (auto &k : elts) {
        dec(k, E, es);
        u128 f = fixcount(H, E);
        sumAll += f;
        if (es > 0) sumPlus += 2 * f;
    }
    u128 n = elts.size();
    if (sumAll % n || sumPlus % n) throw std::runtime_error("Burnside sums not divisible");
    oH = sumAll / n;
    oHS = sumPlus / n;
    return true;
}

// explicit_orbits -- count orbits by breadth-first search over H x {+-1}.
//   H    the group;  G  generators (A, s)
//   oH   out: orbits on H;  oHS  out: orbits on H x {+-1}
// A state (x, s) is 2*index(x) + (s < 0) with index(x) the mixed-radix value
// of x; a bitset of 2|H| bits records visited states.  Each unvisited
// (x, +1) starts an orbit of both kinds; if (x, -1) is still unvisited after
// that search, it starts a second (mirror) orbit on H x {+-1}: an
// enantiomorphic pair.  Generators without inverses suffice (finite group).
// Cost O(|H| * #generators * m^2); memory 2|H| bits plus one orbit.  Only
// called for |H| <= 2^EXPLICIT_LOG2; allocation failure throws bad_alloc.
static void explicit_orbits(const HGrp &H, const vector<Gen> &G, u128 &oH, u128 &oHS)
{
    int m = H.m;
    uint64_t h = 1;
    for (int d : H.d) h *= (uint64_t)d;
    vector<uint64_t> vis((2 * h + 63) / 64, 0);
    vector<uint64_t> radix(m);
    radix[0] = 1;
    for (int i = 1; i < m; i++) radix[i] = radix[i - 1] * H.d[i - 1];
    vector<uint64_t> Q;
    vector<int> x(m);
    oH = oHS = 0;
    for (uint64_t v0 = 0; v0 < h; v0++) {
        for (int pass = 0; pass < 2; pass++) {
            uint64_t st0 = 2 * v0 + pass;
            if ((vis[st0 >> 6] >> (st0 & 63)) & 1) continue;
            if (pass == 0) oH++;
            oHS++;
            Q.clear();
            vis[st0 >> 6] |= 1ULL << (st0 & 63);
            Q.push_back(st0);
            for (size_t qh = 0; qh < Q.size(); qh++) {
                uint64_t st = Q[qh], v = st >> 1;
                int neg = (int)(st & 1);
                for (int i = 0; i < m; i++) { x[i] = (int)(v % H.d[i]); v /= H.d[i]; }
                for (auto &g : G) {
                    uint64_t w = 0;
                    for (int r = 0; r < m; r++) {
                        long long s = 0;
                        for (int c = 0; c < m; c++) s += (long long)g.A[r * m + c] * x[c];
                        w += (uint64_t)(s % H.d[r]) * radix[r];
                    }
                    uint64_t nst = 2 * w + (uint64_t)(neg ^ (g.s < 0));
                    if (!((vis[nst >> 6] >> (nst & 63)) & 1)) {
                        vis[nst >> 6] |= 1ULL << (nst & 63);
                        Q.push_back(nst);
                    }
                }
            }
        }
    }
}

// u128s -- decimal string of an unsigned 128-bit integer.
static string u128s(u128 x)
{
    if (!x) return "0";
    string s;
    while (x) { s += char('0' + (int)(x % 10)); x /= 10; }
    std::reverse(s.begin(), s.end());
    return s;
}

// ---------------------------------------------------------------- main analysis

// analyze -- count the space-group types of one Z-class and print one line.
//   file  a CARAT bravais_TYP file with generators and normalizer
//         generators of G, or "A+B" (generators from A, normalizer
//         generators from A and B)
// Implements steps 1-4 of the file header:
//   - enumerate G breadth-first, recording T_g for every element and
//     inserting the conditions of every non-tree edge into a RowLattice;
//   - Smith form of the condition lattice -> H and the coordinates V, V^-1;
//   - for each normalizer generator: unimodularity, normalization of G, its
//     action on H (lambda `action`), the automorphism check; duplicates and
//     identity actions with det +1 are dropped; if G contains a det -1
//     element the generator (identity, -1) is added;
//   - G's own generators must act trivially (self-check);
//   - count orbits (trivial H: one type, which splits iff no generator of N
//     has det -1).
// Output: file |G| H affine proper pairs improper method (see header).
// Every failure is thrown via fail() and reported by main() as an ERROR line.
static void analyze(const string &file)
{
    // "A+B": generators from A, normalizer generators from A and from B
    // (B must describe the same group, e.g. the output of CARAT's Normalizer)
    Bravais B;
    size_t plus = file.find('+');
    if (plus != string::npos) {
        B = parse_bravais(file.substr(0, plus));
        Bravais B2 = parse_bravais(file.substr(plus + 1));
        if (B2.gen.size() != B.gen.size()) fail(file, "the two files describe different generators");
        for (size_t i = 0; i < B.gen.size(); i++)
            if (B2.gen[i].a != B.gen[i].a) fail(file, "the two files describe different generators");
        for (auto &x : B2.normal) B.normal.push_back(x);
        for (auto &x : B2.cen) B.cen.push_back(x);
    } else {
        B = parse_bravais(file);
    }
    if (B.gen.empty()) fail(file, "no generators");
    const int n = B.gen[0].r;
    const int k = (int)B.gen.size();
    const int nk = n * k;
    IMat Id;
    Id.r = Id.c = n;
    Id.a.assign(n * n, 0);
    for (int i = 0; i < n; i++) Id.at(i, i) = 1;

    // enumerate G breadth-first.  T[q] (n x nk, row-major) expresses the cocycle
    // value t(elts[q]) = T[q] t in the generator values t; for a new element
    // h = g g_i it is T[g] + g E_i, and for an edge to a known element the
    // difference of the two expressions must be integral (a condition row).
    std::unordered_map<string, int> index;
    vector<IMat> elts;
    vector<vector<int>> T;
    elts.push_back(Id);
    index[key_of(Id)] = 0;
    T.push_back(vector<int>((size_t)n * nk, 0));
    RowLattice lat(nk);
    for (size_t q = 0; q < elts.size(); q++) {
        for (int i = 0; i < k; i++) {
            IMat h = mul(elts[q], B.gen[i]);
            string key = key_of(h);
            if (key.empty()) fail(file, "matrix entries too large");
            vector<int> val(T[q]);
            const IMat &g = elts[q];
            for (int a = 0; a < n; a++)
                for (int b = 0; b < n; b++) val[(size_t)a * nk + i * n + b] += (int)g.at(a, b);
            auto it = index.find(key);
            if (it == index.end()) {
                if (elts.size() > 2000000) fail(file, "group too large / infinite");
                index[key] = (int)elts.size();
                elts.push_back(h);
                T.push_back(val);
            } else {
                const vector<int> &Th = T[it->second];
                for (int a = 0; a < n; a++) {
                    vector<i128> row(nk);
                    bool nz = false;
                    for (int c = 0; c < nk; c++) {
                        row[c] = (i128)val[(size_t)a * nk + c] - Th[(size_t)a * nk + c];
                        if (row[c]) nz = true;
                    }
                    if (nz) lat.insert(row, file);
                }
            }
        }
    }
    const size_t order = elts.size();

    // Smith form of the condition lattice.  Elementary divisors equal to 1
    // contribute nothing; those > 1 are the cyclic factors of H, and hidx
    // records which Smith index each coordinate of H corresponds to.
    vector<vector<mpz_class>> W;
    for (int c = 0; c < nk; c++) {
        if (lat.piv[c].empty()) continue;
        vector<mpz_class> row(nk);
        for (int j = 0; j < nk; j++) {
            i128 v = lat.piv[c][j];
            bool neg = v < 0;
            u128 u = neg ? (u128)(-v) : (u128)v;
            mpz_class z = (unsigned long)(uint64_t)(u >> 64);
            z <<= 64;
            z += (unsigned long)(uint64_t)u;
            row[j] = neg ? mpz_class(-z) : z;
        }
        W.push_back(row);
    }
    SNF S = snf(W, nk);
    const int r = (int)S.diag.size();
    HGrp H;
    vector<int> hidx;  // which SNF index each H coordinate is
    for (int j = 0; j < r; j++) {
        if (S.diag[j] > 1) {
            if (S.diag[j] > 65535) fail(file, "elementary divisor too large");
            if (order % S.diag[j].get_ui() != 0) fail(file, "elementary divisor does not divide |G|");
            H.d.push_back((int)S.diag[j].get_si());
            hidx.push_back(j);
        }
    }
    H.m = (int)H.d.size();
    // order the cyclic factors so that d[i] | d[i+1] (SNF already does)
    for (int i = 0; i + 1 < H.m; i++)
        if (H.d[i + 1] % H.d[i]) fail(file, "SNF divisibility violated");
    for (int d : H.d) H.log2h += std::log2((double)d);
    H.L = H.m ? H.d[H.m - 1] : 1;

    // action(N, out): the action of N (an element of the normalizer) on H as
    // an m*m matrix.  Block row i of A_N is N T_h with h = N^-1 g_i N (fails
    // if h is not in G, i.e. N does not normalize G).  The image of the
    // basis cocycle V e_j / d_j is V^-1 A_N V e_j / d_j; its coordinates with
    // Smith divisor 1 must be integral and the others, times their divisor,
    // give the column of the matrix (fails otherwise: "inconsistent action").
    auto action = [&](const IMat &N, vector<int> &out) {
        IMat Ni = inv_unimodular(N, file);
        // A_N (nk x nk): block row i = N * T_{N^-1 g_i N}
        vector<vector<mpz_class>> A(nk, vector<mpz_class>(nk));
        for (int i = 0; i < k; i++) {
            IMat h = mul(mul(Ni, B.gen[i]), N);
            auto it = index.find(key_of(h));
            if (it == index.end()) fail(file, "normalizer element does not normalize G");
            const vector<int> &Th = T[it->second];
            for (int a = 0; a < n; a++)
                for (int c = 0; c < nk; c++) {
                    long long s = 0;
                    for (int b = 0; b < n; b++) s += N.at(a, b) * Th[(size_t)b * nk + c];
                    A[i * n + a][c] = (long)s;
                }
        }
        // M = Vi * A * V restricted to the needed columns
        int m = H.m;
        out.assign(m * m, 0);
        for (int cc = 0; cc < m; cc++) {
            int j = hidx[cc];
            vector<mpz_class> t(nk), tp(nk), sp(nk);
            for (int a = 0; a < nk; a++) t[a] = S.V[a][j];
            for (int a = 0; a < nk; a++) {
                mpz_class s = 0;
                for (int b = 0; b < nk; b++) if (t[b] != 0) s += A[a][b] * t[b];
                tp[a] = s;
            }
            for (int a = 0; a < r; a++) {
                mpz_class s = 0;
                for (int b = 0; b < nk; b++) if (tp[b] != 0) s += S.Vi[a][b] * tp[b];
                sp[a] = s;
            }
            mpz_class dj = S.diag[j];
            // coordinates with S_aa == 1 must be integral: sp[a] / dj in Z
            for (int a = 0; a < r; a++) {
                if (S.diag[a] == 1 && sp[a] % dj != 0) fail(file, "inconsistent action (trivial coordinate)");
            }
            for (int rr = 0; rr < m; rr++) {
                int a = hidx[rr];
                mpz_class num = sp[a] * S.diag[a];
                if (num % dj != 0) fail(file, "inconsistent action (non-integral)");
                mpz_class v = num / dj;
                mpz_class md = S.diag[a];
                v %= md;
                if (v < 0) v += md;
                out[rr * m + cc] = (int)v.get_si();
            }
        }
    };

    bool improper = false;
    for (auto &g : B.gen) if (det_ll(g) < 0) improper = true;

    vector<Gen> gens;
    if (H.m > 0) {
        // the point group must act trivially
        for (auto &g : B.gen) {
            vector<int> A;
            action(g, A);
            for (int a = 0; a < H.m; a++)
                for (int b = 0; b < H.m; b++)
                    if (A[a * H.m + b] != (a == b ? 1 % H.d[a] : 0)) fail(file, "point group acts nontrivially on H");
        }
        vector<const IMat *> NN;
        for (auto &x : B.cen) NN.push_back(&x);
        for (auto &x : B.normal) NN.push_back(&x);
        for (auto *N : NN) {
            long long dt = det_ll(*N);
            if (dt != 1 && dt != -1) fail(file, "normalizer generator not unimodular");
            vector<int> A;
            action(*N, A);
            if (!is_aut(H, A)) fail(file, "computed action is not an automorphism");
            bool isid = true;
            for (int a = 0; a < H.m; a++)
                for (int b = 0; b < H.m; b++)
                    if (A[a * H.m + b] != (a == b ? 1 % H.d[a] : 0)) isid = false;
            bool dup = isid && dt > 0;
            for (auto &g : gens) if (g.s == (int)dt && g.A == A) dup = true;
            if (!dup) gens.push_back({A, (int)dt});
        }
        if (improper) {
            vector<int> I(H.m * H.m, 0);
            for (int i = 0; i < H.m; i++) I[i * H.m + i] = 1 % H.d[i];
            gens.push_back({I, -1});
        }
    }

    u128 oH, oHS;
    const char *method;
    if (H.m == 0) {
        bool anyneg = improper;
        for (auto &x : B.cen) if (det_ll(x) < 0) anyneg = true;
        for (auto &x : B.normal) if (det_ll(x) < 0) anyneg = true;
        oH = 1;
        oHS = anyneg ? 1 : 2;
        method = "trivial";
    } else if (H.log2h <= 16.0) {
        explicit_orbits(H, gens, oH, oHS);
        method = "explicit";
    } else if (burnside(H, gens, oH, oHS)) {
        method = "burnside";
    } else if (H.log2h <= EXPLICIT_LOG2) {
        explicit_orbits(H, gens, oH, oHS);
        method = "explicit";
    } else {
        fail(file, "H too large and image too large");
    }
    string hs;
    for (int i = 0; i < H.m; i++) hs += (i ? "x" : "") + std::to_string(H.d[i]);
    if (hs.empty()) hs = "1";
    printf("%s\t%zu\t%s\t%s\t%s\t%s\t%d\t%s\n", file.c_str(), order, hs.c_str(), u128s(oH).c_str(),
           u128s(oHS).c_str(), u128s(oHS - oH).c_str(), improper ? 1 : 0, method);
    fflush(stdout);
}

// main -- parse -x= and -y=, then analyze every file.  An exception in one
// file is printed as "file ERROR message" and the run continues.  Exit
// status: 0 if all files succeeded, 2 if any failed, 1 without arguments.
int main(int argc, char **argv)
{
    setvbuf(stdout, nullptr, _IOLBF, 1 << 16);  // one write() per line
    vector<string> files;
    for (int i = 1; i < argc; i++) {
        string a = argv[i];
        if (a.rfind("-x=", 0) == 0) EXPLICIT_LOG2 = atoi(a.c_str() + 3);
        else if (a.rfind("-y=", 0) == 0) MAX_IMAGE = atol(a.c_str() + 3);
        else files.push_back(a);
    }
    if (files.empty()) {
        fprintf(stderr, "usage: zverify [-x=k] [-y=n] zclass_file...\n");
        return 1;
    }
    int bad = 0;
    for (auto &f : files) {
        try {
            analyze(f);
        } catch (const std::exception &e) {
            printf("%s\tERROR\t%s\n", f.c_str(), e.what());
            fflush(stdout);
            bad++;
        }
    }
    return bad ? 2 : 0;
}
