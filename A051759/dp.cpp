// Transfer-matrix count of all (labeled) placements of A051756(n) queens on an
// n X n board with every queen attacking exactly 3 others.
//
// Cells are processed in row-major order.  The state at a cell boundary records,
// for every line (row, column, diagonal, antidiagonal):
//   0            empty so far (or already closed),
//   1            blocked: its last queen already has 3 attacks,
//   2 + 3g + d-1 its last queen belongs to group g and still needs d attacks.
// A queen with deficit d > 0 owns all of its still-open lines (one group).
// Groups are relabelled by first appearance, so equal frontiers merge.
// Also stored: number of closed empty lines, which must stay <= slack
// (see q3.c for why that is equivalent to having A051756(n) queens).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <unordered_map>

typedef unsigned __int128 u128;
static const int KW = 9;  // 72 bytes
struct Key {
    uint64_t w[KW];
    bool operator==(const Key &o) const { return memcmp(w, o.w, sizeof w) == 0; }
};
struct KeyHash {
    size_t operator()(const Key &k) const {
        uint64_t h = 0x9E3779B97F4A7C15ull;
        for (int i = 0; i < KW; i++) { h ^= k.w[i]; h *= 0xff51afd7ed558ccdull; h ^= h >> 32; }
        return h;
    }
};

static int n, ncell, nlines, slack;
static int cellLine[256][4], lineEnd[80];

static inline uint8_t *B(Key &k) { return (uint8_t *)k.w; }

// Relabel groups by first appearance.
static void canon(Key &k) {
    uint8_t *b = B(k);
    int map[100];
    for (int i = 0; i < 100; i++) map[i] = -1;
    int ng = 0;
    for (int l = 0; l < nlines; l++) {
        int v = b[l];
        if (v < 2) continue;
        int g = (v - 2) / 3, d = (v - 2) % 3;
        if (map[g] < 0) map[g] = ng++;
        b[l] = (uint8_t)(2 + 3 * map[g] + d);
    }
}

static int Nmax, curCell;
static const int EB = 71, QB = 70;  // empty-line count, queen count

// Pruning, evaluated at boundary `i` (next cell to decide).
//  * 5R = D + 2f exactly (see q3.c), R = queens still to place, D = total
//    deficit, f = number of currently empty open lines that get a queen.
//  * A remaining cell is available iff none of its lines is blocked; empty
//    open lines without an available cell are doomed; each group needs at
//    least `deficit` of its lines to have an available cell.
static bool feasible(const uint8_t *b, int i) {
    int r0 = i / n, c0 = i % n;
    uint32_t full = (1u << n) - 1, blkC = 0, blkD = 0, blkA = 0;
    int blkR = 0;
    for (int l = 0; l < nlines; l++) {
        if (lineEnd[l] < i || b[l] != 1) continue;
        if (l < n) blkR = 1;
        else if (l < 2 * n) blkC |= 1u << (l - n);
        else if (l < 4 * n - 1) blkD |= 1u << (l - 2 * n);
        else blkA |= 1u << (l - (4 * n - 1));
    }
    uint32_t fc = 0, fd = 0, fa = 0, frow = 0;
    for (int r = r0; r < n; r++) {
        uint32_t m = full & ~blkC & ~(blkD >> (n - 1 - r)) & ~(blkA >> r);
        if (r == r0) { m &= ~((1u << c0) - 1); if (blkR) m = 0; }
        if (m) frow |= 1u << r;
        fc |= m; fd |= m << (n - 1 - r); fa |= m << r;
    }
    int D = 0, emptyOpen = 0, doom = 0;
    int gneed[100], ghave[100];
    for (int g = 0; g < 100; g++) gneed[g] = ghave[g] = 0;
    for (int l = 0; l < nlines; l++) {
        if (lineEnd[l] < i) continue;
        int f;
        if (l < n) f = (frow >> l) & 1;
        else if (l < 2 * n) f = (fc >> (l - n)) & 1;
        else if (l < 4 * n - 1) f = (fd >> (l - 2 * n)) & 1;
        else f = (fa >> (l - (4 * n - 1))) & 1;
        int v = b[l];
        if (v == 0) { emptyOpen++; if (!f) doom++; }
        else if (v >= 2) {
            int g = (v - 2) / 3;
            gneed[g] = (v - 2) % 3 + 1;
            ghave[g] += f;
        }
    }
    for (int g = 0; g < 100; g++) {
        if (ghave[g] < gneed[g]) return false;
        D += gneed[g];
    }
    int slackLeft = slack - b[EB];
    if (doom > slackLeft) return false;
    int t = 5 * (Nmax - b[QB]) - D;
    if (t < 0 || (t & 1)) return false;
    t >>= 1;
    if (t > emptyOpen - doom || t < emptyOpen - slackLeft) return false;
    return true;
}

static void add(std::unordered_map<Key, u128, KeyHash> &m, Key &k, u128 c) {
    if (curCell + 1 < ncell && !feasible(B(k), curCell + 1)) return;
    canon(k);
    m[k] += c;
}

static void print128(u128 x) {
    char buf[64]; int p = 63; buf[p] = 0;
    if (x == 0) buf[--p] = '0';
    while (x) { buf[--p] = '0' + (int)(x % 10); x /= 10; }
    printf("%s", buf + p);
}

int main(int argc, char **argv) {
    n = atoi(argv[1]);
    ncell = n * n;
    nlines = 6 * n - 2;
    slack = nlines - 5 * (nlines / 5);
    Nmax = 2 * (nlines / 5);
    for (int r = 0; r < n; r++)
        for (int c = 0; c < n; c++) {
            int i = r * n + c;
            int ls[4] = { r, n + c, 2 * n + (c - r + n - 1), 4 * n - 1 + (r + c) };
            for (int k = 0; k < 4; k++) { cellLine[i][k] = ls[k]; lineEnd[ls[k]] = i; }
        }
    std::unordered_map<Key, u128, KeyHash> cur, nxt;
    Key k0; memset(&k0, 0, sizeof k0);
    cur[k0] = 1;
    size_t peak = 0;
    for (int i = 0; i < ncell; i++) {
        nxt.clear();
        nxt.reserve(cur.size() * 2);
        const int *L = cellLine[i];
        curCell = i;
        for (auto &e : cur) {
            const uint8_t *b = (const uint8_t *)e.first.w;
            // Option: leave empty.
            {
                Key k = e.first; uint8_t *kb = B(k);
                bool ok = true;
                for (int t = 0; t < 4 && ok; t++) {
                    int l = L[t];
                    if (lineEnd[l] != i) continue;
                    int v = kb[l];
                    kb[l] = 0;
                    if (v == 0) { if (++kb[EB] > slack) ok = false; }
                    else if (v >= 2) {
                        int g = (v - 2) / 3, d = (v - 2) % 3 + 1, open = 0;
                        for (int j = 0; j < nlines; j++)
                            if (kb[j] >= 2 && (kb[j] - 2) / 3 == g) open++;
                        if (open < d) ok = false;
                    }
                }
                if (ok) add(nxt, k, e.second);
            }
            // Option: place a queen.
            {
                Key k = e.first; uint8_t *kb = B(k);
                bool ok = true;
                int nb = 0;
                for (int t = 0; t < 4 && ok; t++) {
                    int v = b[L[t]];
                    if (v == 1) ok = false;
                    else if (v >= 2) {
                        nb++;
                        int g = (v - 2) / 3, d = (v - 2) % 3 + 1;
                        // decrement deficit of group g on all its lines
                        for (int j = 0; j < nlines; j++)
                            if (kb[j] >= 2 && (kb[j] - 2) / 3 == g)
                                kb[j] = (d == 1) ? 1 : (uint8_t)(kb[j] - 1);
                    }
                }
                if (!ok) continue;
                int def = 3 - nb;
                if (def < 0) continue;
                int open = 0;
                for (int t = 0; t < 4; t++) if (lineEnd[L[t]] != i) open++;
                if (open < def) continue;
                // groups are relabelled later; use a fresh id above all others
                int fresh = 80;
                kb[QB]++;
                for (int t = 0; t < 4; t++) {
                    int l = L[t];
                    if (lineEnd[l] == i) kb[l] = 0;
                    else kb[l] = def == 0 ? 1 : (uint8_t)(2 + 3 * fresh + def - 1);
                }
                add(nxt, k, e.second);
            }
        }
        std::swap(cur, nxt);
        if (cur.size() > peak) peak = cur.size();
        if (getenv("VERBOSE")) fprintf(stderr, "cell %d states %zu\n", i, cur.size());
    }
    u128 tot = 0;
    for (auto &e : cur) tot += e.second;
    printf("n=%d total=", n); print128(tot); printf(" peak_states=%zu\n", peak);
    return 0;
}
