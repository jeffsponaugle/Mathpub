# Tests for prog_a003192.py and prog_a157416.py (python3 test_prog.py, about 3 min):
#  1. the same searches on m X n rectangles (start squares up to the 4 symmetries of a
#     rectangle) against Knuth's tables in the EXAMPLE sections of A003192 and A157416,
#     for every board up to 7 X 7;
#  2. the PROG functions against the known terms a(1)-a(7), and their start-square
#     reduction against a search from every start square (n <= 7).
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import prog_a003192 as p_open
import prog_a157416 as p_closed

def rect(m, n, closed=False, starts="sym"):
    sq = [(r, c) for r in range(m) for c in range(n)]
    N = m * n
    mv = [(i, j) for i in range(N) for j in range(i)
          if {abs(sq[i][0] - sq[j][0]), abs(sq[i][1] - sq[j][1])} == {1, 2}]
    def side(a, b, c):
        (ar, ac), (br, bc), (cr, cc) = sq[a], sq[b], sq[c]
        return (br - ar)*(cc - ac) - (bc - ac)*(cr - ar)
    def cross(u, v):
        (a, b), (c, d) = u, v
        return side(a, b, c)*side(a, b, d) < 0 and side(c, d, a)*side(c, d, b) < 0
    bad = [sum(1 << y for y, v in enumerate(mv) if cross(u, v)) for u in mv]
    nbr, idx = [[] for _ in sq], {}
    for x, (i, j) in enumerate(mv):
        nbr[i].append((j, x)); nbr[j].append((i, x)); idx[i, j] = idx[j, i] = x
    def path(i, seen, banned):   # most moves that can follow from square i
        return max((1 + path(j, seen | 1 << j, banned | bad[x]) for j, x in nbr[i]
                    if not (seen >> j | banned >> x) & 1), default=0)
    def cycle(s, i, seen, banned, k):   # longest cycle closing the path s .. i (k moves)
        x = idx.get((i, s))
        best = k + 1 if k > 2 and x is not None and not banned >> x & 1 else 0
        for j, y in nbr[i]:
            if not (seen >> j | banned >> y) & 1:
                best = max(best, cycle(s, j, seen | 1 << j, banned | bad[y], k + 1))
        return best
    ok = (lambda r, c: r <= (m - 1)/2 and c <= (n - 1)/2) if starts == "sym" else (lambda r, c: True)
    f = (lambda i: cycle(i, i, 1 << i, 0, 0)) if closed else (lambda i: path(i, 1 << i, 0))
    return max([0] + [f(i) for i, (r, c) in enumerate(sq) if ok(r, c)])

# Knuth's tables (EXAMPLE sections): row m starts at column n = m
tables = {
    "open":   {3: [2, 4, 5, 6, 8, 9, 10, 11, 12, 13, 14, 15],
               4: [5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25],
               5: [10, 14, 16, 19, 22, 25, 28, 31, 34, 37],
               6: [17, 21, 25, 29, 32, 35, 39, 43, 47],
               7: [24, 30, 35, 39, 44, 49, 54, 59]},
    "closed": {3: [0, 0, 4, 6, 6, 6, 6, 10, 10, 10, 10, 14],
               4: [4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24],
               5: [8, 12, 14, 18, 20, 22, 24, 28, 30, 34],
               6: [12, 18, 22, 24, 28, 32, 36, 38, 42],
               7: [24, 26, 32, 36, 42, 44, 48, 54]}}
terms = {"open": [0, 0, 2, 5, 10, 17, 24], "closed": [0, 0, 0, 4, 8, 12, 24]}
prog = {"open": p_open.a, "closed": p_closed.a}
limit = {3: 14, 4: 10, 5: 8, 6: 7, 7: 7}   # widths tried, to keep the run short
mismatches = 0
for kind in ("open", "closed"):
    for m in sorted(tables[kind]):
        for k, want in enumerate(tables[kind][m]):
            n = m + k
            if n > limit[m]:
                break
            t = time.time(); got = rect(m, n, kind == "closed")
            flag = "ok" if got == want else "MISMATCH"
            mismatches += got != want
            print("%-6s %d x %-2d  %3d  (table %3d)  %s  %.1f s"
                  % (kind, m, n, got, want, flag, time.time() - t), flush=True)
    for n in range(1, 8):
        t = time.time()
        x, y = prog[kind](n), rect(n, n, kind == "closed", starts="all")
        flag = "ok" if x == y == terms[kind][n - 1] else "MISMATCH"
        mismatches += flag != "ok"
        print("%-6s n = %d: a(n) = %d, from every start %d, known %d  %s  %.1f s"
              % (kind, n, x, y, terms[kind][n - 1], flag, time.time() - t), flush=True)
print("mismatches:", mismatches)
