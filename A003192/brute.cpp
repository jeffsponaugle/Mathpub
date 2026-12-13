// brute.cpp -- independent brute-force check for small boards.
// Plain depth-first search over knight paths with an explicit geometric
// segment-intersection test (no profile DP, no lattice shortcuts).
// Prints the longest uncrossed open path and the longest uncrossed closed tour.
//
// Build: clang++ -O3 -std=c++17 -o brute brute.cpp

#include <cstdio>
#include <cstdlib>
#include <vector>

struct Pt { int x, y; };
static int M, N, bestOpen = 0, bestClosed = 0;
static std::vector<Pt> path;
static std::vector<char> used;
static const int DX[8] = {1, 2, 2, 1, -1, -2, -2, -1}, DY[8] = {2, 1, -1, -2, -2, -1, 1, 2};

static long cross(Pt a, Pt b, Pt c) { return (long)(b.x - a.x) * (c.y - a.y) - (long)(b.y - a.y) * (c.x - a.x); }
static int sgn(long v) { return (v > 0) - (v < 0); }
static bool onSeg(Pt a, Pt b, Pt c) {   // c on closed segment ab (given collinear)
  return std::min(a.x, b.x) <= c.x && c.x <= std::max(a.x, b.x) && std::min(a.y, b.y) <= c.y && c.y <= std::max(a.y, b.y);
}
// closed segments ab and cd have a common point
static bool intersect(Pt a, Pt b, Pt c, Pt d) {
  int d1 = sgn(cross(a, b, c)), d2 = sgn(cross(a, b, d)), d3 = sgn(cross(c, d, a)), d4 = sgn(cross(c, d, b));
  if (d1 * d2 < 0 && d3 * d4 < 0) return true;
  if (d1 == 0 && onSeg(a, b, c)) return true;
  if (d2 == 0 && onSeg(a, b, d)) return true;
  if (d3 == 0 && onSeg(c, d, a)) return true;
  if (d4 == 0 && onSeg(c, d, b)) return true;
  return false;
}

static void dfs() {
  int L = (int)path.size() - 1;   // moves so far
  if (L > bestOpen) bestOpen = L;
  Pt cur = path.back();
  // try to close the tour
  if (L >= 3) {
    Pt s = path[0];
    int ax = abs(cur.x - s.x), ay = abs(cur.y - s.y);
    if ((ax == 1 && ay == 2) || (ax == 2 && ay == 1)) {
      bool ok = true;
      for (int i = 1; i + 1 < L && ok; i++)   // skip first and last segment (adjacent to closing one)
        if (intersect(path[i], path[i + 1], cur, s)) ok = false;
      if (ok && L + 1 > bestClosed) bestClosed = L + 1;
    }
  }
  for (int k = 0; k < 8; k++) {
    Pt nx = {cur.x + DX[k], cur.y + DY[k]};
    if (nx.x < 0 || nx.x >= M || nx.y < 0 || nx.y >= N || used[nx.y * M + nx.x]) continue;
    bool ok = true;
    for (int i = 0; i + 1 < L && ok; i++)     // all segments except the last one (adjacent)
      if (intersect(path[i], path[i + 1], cur, nx)) ok = false;
    if (!ok) continue;
    used[nx.y * M + nx.x] = 1; path.push_back(nx);
    dfs();
    path.pop_back(); used[nx.y * M + nx.x] = 0;
  }
}

int main(int argc, char** argv) {
  if (argc < 3) { fprintf(stderr, "usage: %s COLS ROWS\n", argv[0]); return 1; }
  M = atoi(argv[1]); N = atoi(argv[2]);
  used.assign(M * N, 0);
  // by the board's symmetries one endpoint may be assumed to lie in the top-left quadrant
  for (int y = 0; y <= (N - 1) / 2; y++)
    for (int x = 0; x <= (M - 1) / 2; x++) {
      used[y * M + x] = 1; path.push_back({x, y});
      dfs();
      path.pop_back(); used[y * M + x] = 0;
    }
  printf("%d x %d brute: open = %d closed = %d\n", M, N, bestOpen, bestClosed);
  return 0;
}
