#!/usr/bin/env python3
"""check_a355801.py -- independent check of A355801 (and A355798..A355800).

Builds the whole figure for one n at a time -- no unit cells, no symmetry,
nothing shared with a355801.c: every chord and every side of the square is
cut at all of its intersection points (exact fractions), the planar graph is
built, the edges around every vertex are sorted by angle, and every face is
traced with the usual rule (arriving at v from u, leave along the edge that
comes next clockwise after v->u).  The corners of a face are counted
geometrically, as the vertices where its boundary turns, and the outer face is
the one traced clockwise (total turning -2 pi).

usage: check_a355801.py N1 [N2]
    prints "n regions vertices edges T(n,3) T(n,4) ..." like a355801.
"""
import sys
from fractions import Fraction
from math import atan2, pi


def kgons(n):
    # lines A x + B y = C: the four sides, then V(a,b) = (a,0)-(b,n) and
    # H(c,d) = (0,c)-(n,d) for 1 <= a,b,c,d <= n-1
    lines = [(1, 0, 0), (1, 0, n), (0, 1, 0), (0, 1, n)]
    for a in range(1, n):
        for b in range(1, n):
            lines.append((n, a - b, n * a))
    for c in range(1, n):
        for d in range(1, n):
            lines.append((c - d, n, n * c))
    pts = [set() for _ in lines]
    for i, (A1, B1, C1) in enumerate(lines):
        for j in range(i + 1, len(lines)):
            A2, B2, C2 = lines[j]
            det = A1 * B2 - A2 * B1
            if det == 0:
                continue
            xn, yn = C1 * B2 - C2 * B1, A1 * C2 - A2 * C1
            if det < 0:
                det, xn, yn = -det, -xn, -yn
            if 0 <= xn <= n * det and 0 <= yn <= n * det:
                p = (Fraction(xn, det), Fraction(yn, det))
                pts[i].add(p)
                pts[j].add(p)

    vid = {}
    nbr = []                    # per vertex: list of (angle, neighbour, dx, dy)
    for (A, B, C), P in zip(lines, pts):
        dx, dy = -B, A          # direction along the line, made "increasing"
        if dx < 0 or (dx == 0 and dy < 0):
            dx, dy = -dx, -dy
        P = sorted(P)           # (x, y) order = order along the line
        assert len(P) >= 2
        ids = []
        for p in P:
            if p not in vid:
                vid[p] = len(nbr)
                nbr.append([])
            ids.append(vid[p])
        for u, v in zip(ids, ids[1:]):
            nbr[u].append((atan2(dy, dx), v, dx, dy))
            nbr[v].append((atan2(-dy, -dx), u, -dx, -dy))

    V = len(nbr)
    start, to, hdx, hdy = [], [], [], []
    for v in range(V):
        L = sorted(nbr[v])      # counterclockwise
        for k in range(len(L) - 1):
            assert L[k + 1][0] - L[k][0] > 1e-9
        start.append(len(to))
        for _, w, dx, dy in L:
            to.append(w)
            hdx.append(dx)
            hdy.append(dy)
    start.append(len(to))
    H = len(to)
    E = H // 2
    where = [dict() for _ in range(V)]  # where[v][w]: half-edge v->w
    for v in range(V):
        for h in range(start[v], start[v + 1]):
            where[v][to[h]] = h
    src = [0] * H
    for v in range(V):
        for h in range(start[v], start[v + 1]):
            src[h] = v

    def nxt(h):                 # h = u->v; leave v next clockwise after v->u
        u, v = src[h], to[h]
        t = where[v][u]
        return start[v] + (t - start[v] - 1) % (start[v + 1] - start[v])

    seen = bytearray(H)
    T = {}
    outer = 0
    for h0 in range(H):
        if seen[h0]:
            continue
        h, corners, turn = h0, 0, 0.0
        while True:
            seen[h] = 1
            g = nxt(h)
            cr = hdx[h] * hdy[g] - hdy[h] * hdx[g]
            if cr:
                corners += 1
                turn += atan2(cr, hdx[h] * hdx[g] + hdy[h] * hdy[g])
            h = g
            if h == h0:
                break
        if turn < 0:
            assert abs(turn + 2 * pi) < 1e-6
            outer += 1
        else:
            assert abs(turn - 2 * pi) < 1e-6
            T[corners] = T.get(corners, 0) + 1
    assert outer == 1
    F = sum(T.values())
    assert V - E + F == 1
    kmax = max(T)
    return [n, F, V, E] + [T.get(k, 0) for k in range(3, kmax + 1)]


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    n1 = int(sys.argv[1])
    n2 = int(sys.argv[2]) if len(sys.argv) > 2 else n1
    for n in range(n1, n2 + 1):
        print(*kgons(n), flush=True)


if __name__ == "__main__":
    main()
