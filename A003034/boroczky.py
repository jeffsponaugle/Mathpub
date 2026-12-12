#!/usr/bin/env python3
"""
boroczky.py -- exact check of the Boroczky-type point sets that give the upper
bounds for A003034 for n = 15..21:

  X(2m)   : vertices of a regular m-gon + the m points at infinity in the
            directions of its sides and diagonals            -> 2m points, m ordinary lines
  X(2m)+c : X(2m) plus the centre of the polygon (m even)     -> 2m+1 points
  X(2m)-d : X(2m) minus the point at infinity of a diagonal   -> 2m-1 points

for the octagon (m = 8: n = 15, 16, 17) and the decagon (m = 10: n = 19, 20, 21).

Exact arithmetic: the octagon has coordinates in Q(sqrt 2).  The decagon is
first stretched in the y-direction by 1/sin(36 deg) (an affine map: it keeps
collinearity and the line at infinity), after which all coordinates lie in
Q(sqrt 5).  Numbers are pairs (a, b) = a + b*sqrt(d) of Fractions, so every
collinearity test is exact.  Prints the number t_k of lines through exactly k
of the points; t_2 is the number of ordinary lines.

With the option -blocks every point set is followed by its lines with three or
more points, in the "blocks: {..} {..}" format of the search programs, so that
verify/iso_check.py can compare an example with a class list of a search.
"""
import sys
from fractions import Fraction as F
from itertools import combinations


def field(d):
    class Q:
        """a + b*sqrt(d)"""
        __slots__ = ("a", "b")

        def __init__(self, a, b=0):
            self.a, self.b = F(a), F(b)

        def __add__(self, o): return Q(self.a + o.a, self.b + o.b)
        def __sub__(self, o): return Q(self.a - o.a, self.b - o.b)
        def __neg__(self): return Q(-self.a, -self.b)
        def __mul__(self, o): return Q(self.a * o.a + d * self.b * o.b, self.a * o.b + self.b * o.a)
        def iszero(self): return self.a == 0 and self.b == 0
    return Q


def det(p, q, r):
    return (p[0] * (q[1] * r[2] - q[2] * r[1])
            - p[1] * (q[0] * r[2] - q[2] * r[0])
            + p[2] * (q[0] * r[1] - q[1] * r[0]))


def same_point(p, q):
    return all((p[a] * q[b] - p[b] * q[a]).iszero() for a, b in ((0, 1), (0, 2), (1, 2)))


def profile(pts):
    """({k: number of lines containing exactly k of the points}, the lines with 3 or more points)"""
    n = len(pts)
    lines = set()
    for i, j in combinations(range(n), 2):
        assert not same_point(pts[i], pts[j]), "repeated point"
        lines.add(frozenset(k for k in range(n) if k in (i, j) or det(pts[i], pts[j], pts[k]).iszero()))
    prof = {}
    for l in lines:
        prof[len(l)] = prof.get(len(l), 0) + 1
    assert sum(k * (k - 1) // 2 * v for k, v in prof.items()) == n * (n - 1) // 2
    return prof, sorted(sorted(l) for l in lines if len(l) >= 3)


def show(name, pts, expect):
    prof, blocks = profile(pts)
    t2 = prof.get(2, 0)
    tk = "  ".join("t%d=%d" % (k, prof[k]) for k in sorted(prof))
    print("%-38s %2d points, ordinary lines t2 = %2d;  %s" % (name + ":", len(pts), t2, tk))
    assert t2 == expect, "expected %d ordinary lines" % expect
    if "-blocks" in sys.argv[1:]:
        print("  %s  blocks: %s" % (tk.replace("  ", " "), " ".join("{%s}" % ",".join(map(str, b)) for b in blocks)))


def family(name, polygon, zero, one):
    """polygon: list of affine points (x, y) in cyclic order, a regular m-gon up to an affine map"""
    m = len(polygon)
    verts = [(x, y, one) for x, y in polygon]
    # the polygon must be centrally symmetric about the origin (m even)
    assert all((verts[k][0] + verts[(k + m // 2) % m][0]).iszero() and
               (verts[k][1] + verts[(k + m // 2) % m][1]).iszero() for k in range(m))
    # points at infinity: directions of all chords; chord (j,k) is parallel to chord (j',k') iff j+k = j'+k' mod m
    dirs = {}
    for j, k in combinations(range(m), 2):
        d = (verts[k][0] - verts[j][0], verts[k][1] - verts[j][1], zero)
        c = (j + k) % m
        if c in dirs:
            assert same_point(dirs[c], d), "not an affine image of a regular polygon"
        else:
            dirs[c] = d
    assert len(dirs) == m
    for c1, c2 in combinations(dirs, 2):
        assert not same_point(dirs[c1], dirs[c2])
    allpts = verts + [dirs[c] for c in sorted(dirs)]
    k4 = m // 2
    show("%s + %d directions" % (name, m), allpts, m)
    show("  minus the direction of chord (0,2)", verts + [dirs[c] for c in sorted(dirs) if c != 2], 3 * k4 - 3)
    show("  plus the centre", allpts + [(zero, zero, one)], 3 * k4)


# regular octagon, coordinates in Q(sqrt 2)
Q2 = field(2)
o, z, h = Q2(1), Q2(0), Q2(0, F(1, 2))            # h = sqrt(2)/2
octagon = [(o, z), (h, h), (z, o), (-h, h), (-o, z), (-h, -h), (z, -o), (h, -h)]
family("octagon", octagon, z, o)

# regular decagon stretched by 1/sin(36 deg) in y, coordinates in Q(sqrt 5):
# x_k = cos(36k deg), y_k = sin(36k deg)/sin(36 deg) in {0, 1, phi}
Q5 = field(5)
o, z = Q5(1), Q5(0)
c36 = Q5(F(1, 4), F(1, 4))                         # cos 36 = (1+sqrt 5)/4
c72 = Q5(F(-1, 4), F(1, 4))                        # cos 72 = (sqrt 5-1)/4
phi = Q5(F(1, 2), F(1, 2))                         # golden ratio = sin 72 / sin 36
decagon = [(o, z), (c36, o), (c72, phi), (-c72, phi), (-c36, o),
           (-o, z), (-c36, -o), (-c72, -phi), (c72, -phi), (c36, -o)]
# sanity: these ten points lie on the ellipse x^2 + (sin 36)^2 y^2 = 1, sin^2 36 = (5 - sqrt 5)/8
s2 = Q5(F(5, 8), F(-1, 8))
assert all((x * x + s2 * y * y - o).iszero() for x, y in decagon)
family("decagon", decagon, z, o)

print("ok: a(15) <= 9, a(16) <= 8, a(17) <= 12, a(19) <= 12, a(20) <= 10, a(21) <= 15")
