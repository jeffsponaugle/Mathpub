// carat_io.hpp -- shared helpers for zverify.cpp and extend1.cpp.
//
// Contents
//   fail()            error reporting by exception
//   IMat, Bravais     a small integer matrix; the contents of a CARAT file
//   parse_bravais()   reader for CARAT's bravais_TYP text format
//   mul(), det_ll(), inv_unimodular(), key_of()
//                     exact arithmetic with small integer matrices
//
// None of this uses CARAT code: the file format is re-implemented from its
// documentation and from CARAT's own reader, so that zverify stays
// independent of the CARAT library.
#pragma once

#include <gmpxx.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using std::string;
using std::vector;

typedef __int128 i128;
typedef unsigned __int128 u128;


#include <stdexcept>

// fail -- report an error in one input file.
//   file  the file being processed;  msg  what went wrong
// Throws std::runtime_error("<file>: <msg>"); never returns.  Errors are
// exceptions rather than exit() so that a batch run (zverify with many files)
// can log the failing file and continue with the next one.
[[noreturn]] inline void fail(const string &file, const string &msg)
{
    throw std::runtime_error(file + ": " + msg);
}

// ---------------------------------------------------------------- parsing

// IMat -- an r x c integer matrix, entries row-major in a (long long).
// at(i, j) is the entry in row i, column j.  No bounds checking.
struct IMat {
    int r = 0, c = 0;
    vector<long long> a;  // row-major
    long long &at(int i, int j) { return a[(size_t)i * c + j]; }
    long long at(int i, int j) const { return a[(size_t)i * c + j]; }
};

// Bravais -- the matrices of a CARAT bravais_TYP file, in file order:
//   gen     generators of the finite group G
//   form    a basis of the space of G-invariant quadratic forms
//   zentr   centering matrices (unused here)
//   normal  generators of the normalizer of G in GL_n(Z), modulo G
//   cen     generators of the centralizer (treated as normalizer elements)
// The group order line at the end of a file is not read.
struct Bravais {
    vector<IMat> gen, form, zentr, normal, cen;
};

// parse_bravais -- read a CARAT bravais_TYP file.
//   path  file name
// Returns the matrices as a Bravais.
//
// Format.  Everything after '%' on a line is a comment.  The first line is
// either a header "#g<k> f<f> z<z> n<n> c<c>" (any subset, any order) giving
// the number of matrices of each kind, or the start of a single generator.
// Each matrix starts with a size line:
//     "n"      n x n, all entries row by row
//     "rxc"    r x c, all entries
//     "nx0"    symmetric n x n, lower triangle row by row
//     "nd1"    diagonal n x n, the n diagonal entries
//     "nd0"    scalar n x n, a single entry
//     ".../k"  entries divided by k (rational; rejected here)
// Entries may be spread over any number of lines.
// Failure modes (via fail()): file cannot be opened; file ends early;
// rational matrices or entries; wrong number of entries.  A header with
// unknown letters is ignored silently.
inline Bravais parse_bravais(const string &path)
{
    std::ifstream in(path);
    if (!in) fail(path, "cannot open");
    vector<string> lines;
    string l;
    while (std::getline(in, l)) {
        size_t p = l.find('%');
        if (p != string::npos) l = l.substr(0, p);
        lines.push_back(l);
    }
    size_t pos = 0;
    auto nextline = [&]() -> string {
        while (pos < lines.size() && lines[pos].find_first_not_of(" \t\r") == string::npos) pos++;
        if (pos >= lines.size()) fail(path, "unexpected end of file");
        return lines[pos++];
    };
    int cnt[5] = {0, 0, 0, 0, 0};  // g f z n c
    string first = nextline();
    size_t s0 = first.find_first_not_of(" \t");
    if (first[s0] == '#') {
        const char *keys = "gfznc";
        for (size_t i = s0 + 1; i < first.size(); i++) {
            const char *k = strchr(keys, first[i]);
            if (k && first[i]) cnt[k - keys] = atoi(first.c_str() + i + 1);
        }
    } else {
        cnt[0] = 1;
        pos--;
    }
    // token stream for matrix bodies
    auto read_matrix = [&]() -> IMat {
        string head = nextline();
        size_t a = head.find_first_not_of(" \t");
        head = head.substr(a);
        long long kgv = 1;
        size_t sl = head.find('/');
        if (sl != string::npos) {
            kgv = atoll(head.c_str() + sl + 1);
            head = head.substr(0, sl);
        }
        int rows = atoi(head.c_str());
        int cols = rows;
        bool sym = false, diag = false, scal = false;
        size_t px = head.find('x'), pd = head.find('d');
        if (px != string::npos) {
            int cc = atoi(head.c_str() + px + 1);
            if (cc == 0) sym = true; else cols = cc;
        } else if (pd != string::npos) {
            int cc = atoi(head.c_str() + pd + 1);
            diag = true;
            scal = (cc == 0);
        }
        if (kgv != 1) fail(path, "rational matrix not supported");
        vector<long long> toks;
        size_t need = scal ? 1 : diag ? rows : sym ? (size_t)rows * (rows + 1) / 2 : (size_t)rows * cols;
        while (toks.size() < need) {
            std::istringstream ss(nextline());
            string t;
            while (ss >> t) {
                if (t.find('/') != string::npos) fail(path, "rational entry not supported");
                toks.push_back(atoll(t.c_str()));
            }
        }
        if (toks.size() != need) fail(path, "matrix size mismatch");
        IMat M;
        M.r = rows;
        M.c = cols;
        M.a.assign((size_t)rows * cols, 0);
        size_t t = 0;
        if (scal) {
            for (int i = 0; i < rows; i++) M.at(i, i) = toks[0];
        } else if (diag) {
            for (int i = 0; i < rows; i++) M.at(i, i) = toks[i];
        } else if (sym) {
            for (int i = 0; i < rows; i++)
                for (int j = 0; j <= i; j++) { M.at(i, j) = toks[t]; M.at(j, i) = toks[t]; t++; }
        } else {
            for (int i = 0; i < rows; i++)
                for (int j = 0; j < cols; j++) M.at(i, j) = toks[t++];
        }
        return M;
    };
    Bravais B;
    vector<IMat> *dst[5] = {&B.gen, &B.form, &B.zentr, &B.normal, &B.cen};
    for (int k = 0; k < 5; k++)
        for (int i = 0; i < cnt[k]; i++) dst[k]->push_back(read_matrix());
    return B;
}

// ---------------------------------------------------------------- small matrix ops

// mul -- matrix product A * B (A.c must equal B.r; not checked).
// No overflow check: the matrices here are elements of finite subgroups of
// GL_n(Z) in reduced bases, whose entries stay small.
inline IMat mul(const IMat &A, const IMat &B)
{
    IMat C;
    C.r = A.r;
    C.c = B.c;
    C.a.assign((size_t)C.r * C.c, 0);
    for (int i = 0; i < A.r; i++)
        for (int k = 0; k < A.c; k++) {
            long long x = A.at(i, k);
            if (!x) continue;
            for (int j = 0; j < B.c; j++) C.at(i, j) += x * B.at(k, j);
        }
    return C;
}

// det_ll -- exact determinant of a square integer matrix.
// Fraction-free Gaussian elimination (Bareiss) in 128-bit arithmetic; every
// division is exact.  Returns 0 for a singular matrix.  The result is
// truncated to 64 bits, which is harmless for the unimodular matrices
// (det = +-1) it is used on.
inline long long det_ll(const IMat &A)
{
    int n = A.r;
    vector<i128> M(A.a.begin(), A.a.end());
    i128 prev = 1;
    int sign = 1;
    for (int k = 0; k < n - 1; k++) {
        if (M[k * n + k] == 0) {
            int p = -1;
            for (int i = k + 1; i < n; i++) if (M[i * n + k] != 0) { p = i; break; }
            if (p < 0) return 0;
            for (int j = 0; j < n; j++) std::swap(M[k * n + j], M[p * n + j]);
            sign = -sign;
        }
        for (int i = k + 1; i < n; i++)
            for (int j = k + 1; j < n; j++)
                M[i * n + j] = (M[i * n + j] * M[k * n + k] - M[i * n + k] * M[k * n + j]) / prev;
        prev = M[k * n + k];
    }
    return sign * (long long)M[(n - 1) * n + n - 1];
}

// inv_unimodular -- inverse of a matrix in GL_n(Z).
//   A     square integer matrix with det = +-1
//   file  for error messages
// Gauss-Jordan elimination over Q with GMP rationals (exact).
// Failure modes: fail() if A is singular or the inverse is not integral
// (A not unimodular).
inline IMat inv_unimodular(const IMat &A, const string &file)
{
    int n = A.r;
    vector<mpq_class> M((size_t)n * 2 * n);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) M[i * 2 * n + j] = (long)A.at(i, j);
        M[i * 2 * n + n + i] = 1;
    }
    for (int c = 0; c < n; c++) {
        int p = -1;
        for (int r = c; r < n; r++) if (M[r * 2 * n + c] != 0) { p = r; break; }
        if (p < 0) fail(file, "singular matrix");
        for (int j = 0; j < 2 * n; j++) std::swap(M[c * 2 * n + j], M[p * 2 * n + j]);
        mpq_class pv = M[c * 2 * n + c];
        for (int j = 0; j < 2 * n; j++) M[c * 2 * n + j] /= pv;
        for (int r = 0; r < n; r++) {
            if (r == c || M[r * 2 * n + c] == 0) continue;
            mpq_class f = M[r * 2 * n + c];
            for (int j = 0; j < 2 * n; j++) M[r * 2 * n + j] -= f * M[c * 2 * n + j];
        }
    }
    IMat R;
    R.r = R.c = n;
    R.a.resize((size_t)n * n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            mpq_class v = M[i * 2 * n + n + j];
            if (v.get_den() != 1) fail(file, "matrix not unimodular");
            R.at(i, j) = v.get_num().get_si();
        }
    return R;
}

// key_of -- a compact byte string identifying a matrix, for hash maps.
// Two bytes per entry (16-bit two's complement), so the key is unique among
// matrices of the same shape.  Returns the empty string if an entry lies
// outside [-32768, 32767]; callers treat that as an error ("entries too
// large").  Finite subgroups of GL_n(Z) for n <= 7 in CARAT's bases stay
// far below this.
inline string key_of(const IMat &A)
{
    string s(A.a.size() * 2, '\0');
    for (size_t i = 0; i < A.a.size(); i++) {
        long long v = A.a[i];
        if (v < -32768 || v > 32767) return string();
        uint16_t u = (uint16_t)(int16_t)v;
        s[2 * i] = (char)(u & 0xff);
        s[2 * i + 1] = (char)(u >> 8);
    }
    return s;
}

