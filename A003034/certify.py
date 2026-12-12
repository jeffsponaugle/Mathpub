#!/usr/bin/env python3
"""
certify.py -- short, hand-checkable certificates (Pappus, Desargues) that an incidence
structure found by the searches (a003034 / verify/a003034_verify) cannot be drawn with
straight lines.

Shares no code with realize.py.  Usage:  certify.py FILE [FILE ...]
Each FILE is scanned for lines containing "blocks: {a,b,c} {d,e,f,g} ..." (the class
lists printed by both search programs).

Reading of a structure (the point form of the dual line arrangement):
    the numbers 0 .. n-1 are POINTS;
    every block is a LINE that contains three or more of the points;
    every pair of points that lies in no block spans an ORDINARY line (exactly 2 points).
A straight-line realization is a set of n points of the real projective plane in which
three points are collinear exactly when they lie in a common block.

Pappus's theorem: let A1, A2, A3 be points of a line g and B1, B2, B3 points of a line
h, where g != h, the six points are different and none of them lies on both lines.  Then
    C3 = A1B2 . A2B1,    C2 = A1B3 . A3B1,    C1 = A2B3 . A3B2
are collinear.  A certificate is a choice of nine points of the structure such that
    A1 A2 A3 lie in a block g, B1 B2 B3 in another block h, no A in h, no B in g;
    C3 lies in the block of {A1,B2} and in the block of {A2,B1}, likewise C2 and C1;
    no block contains C1, C2 and C3.
In a realization C1, C2, C3 would be collinear by Pappus, so they would have to lie in a
common block: contradiction.

Desargues's theorem (used only for structures without a Pappus certificate): let O, A1,
A2, A3, B1, B2, B3 be seven different points such that O, Ai, Bi are collinear for i = 1,
2, 3 and the lines AiAj and BiBj are different for each of the three pairs i < j.  Then
    C3 = A1A2 . B1B2,    C2 = A1A3 . B1B3,    C1 = A2A3 . B2B3
are collinear.  (Proof: scale the coordinate vectors so that O = Ai + Bi for every i; then
A1 - A2 = B2 - B1 is the point C3, likewise C2 = A3 - A1 and C1 = A2 - A3, and the three
vectors add up to zero.  Nothing else is needed, in particular not that the triangles are
proper.)  A certificate is a choice of ten points of the structure such that
    O, Ai, Bi lie in a common block for i = 1, 2, 3;
    C3 lies in the block of {A1,A2} and in the block of {B1,B2}, two different blocks,
    likewise C2 and C1;   C1, C2, C3 are three different points and no block contains them.

Each certificate printed here is found by plain search and then checked again by check()
or check_desargues(), which use nothing but the list of blocks.
"""
import sys
from itertools import combinations, permutations


def read_structures(fn):
    out = []
    for line in open(fn):
        if "blocks:" not in line:
            continue
        head, txt = line.split("blocks:", 1)
        blocks = [frozenset(int(x) for x in part.split("}")[0].split(",")) for part in txt.split("{")[1:]]
        out.append((head.split("sweeps=")[0].strip(), blocks))
    return out


def block_of(blocks):
    """pair of points -> index of the block containing it; fails if two blocks share two points"""
    m = {}
    for i, b in enumerate(blocks):
        assert len(b) >= 3
        for p in combinations(sorted(b), 2):
            assert p not in m, "two blocks share two points"
            m[p] = i
    return m


def meet(blocks, bo, p, q, r, s):
    """the point in which the lines pq and rs meet, if both are blocks and share a point"""
    i, j = bo.get((min(p, q), max(p, q))), bo.get((min(r, s), max(r, s)))
    if i is None or j is None or i == j:
        return None
    c = blocks[i] & blocks[j]
    return next(iter(c)) if c else None


def find(blocks, bo):
    for g, h in permutations(range(len(blocks)), 2):
        G, H = sorted(blocks[g] - blocks[h]), sorted(blocks[h] - blocks[g])
        for a in combinations(G, 3):
            for b in permutations(H, 3):
                c3 = meet(blocks, bo, a[0], b[1], a[1], b[0])
                if c3 is None:
                    continue
                c2 = meet(blocks, bo, a[0], b[2], a[2], b[0])
                if c2 is None:
                    continue
                c1 = meet(blocks, bo, a[1], b[2], a[2], b[1])
                if c1 is None:
                    continue
                if not any({c1, c2, c3} <= blk for blk in blocks):
                    return a, b, (c1, c2, c3)
    return None


def check(n, blocks, w):
    """re-check a certificate from the block list alone; returns the text of the certificate"""
    (a1, a2, a3), (b1, b2, b3), (c1, c2, c3) = w
    pts = [a1, a2, a3, b1, b2, b3, c1, c2, c3]
    assert len(set(pts)) == 9 and all(0 <= p < n for p in pts)

    def line(p, q):                       # the unique block through two points
        ls = [b for b in blocks if p in b and q in b]
        assert len(ls) == 1, "points %d,%d are not on exactly one block" % (p, q)
        return ls[0]

    g, h = line(a1, a2), line(b1, b2)
    assert a3 in g and b3 in h and g != h
    assert not {a1, a2, a3} & h and not {b1, b2, b3} & g
    txt = ["  A1,A2,A3 = %d,%d,%d on the line %s;   B1,B2,B3 = %d,%d,%d on the line %s"
           % (a1, a2, a3, show(g), b1, b2, b3, show(h))]
    for (p, q, r, s, c, name) in ((a1, b2, a2, b1, c3, "C3"), (a1, b3, a3, b1, c2, "C2"), (a2, b3, a3, b2, c1, "C1")):
        l1, l2 = line(p, q), line(r, s)
        assert l1 != l2 and c in l1 and c in l2
        txt.append("  %s = %2d: the lines %d-%d = %s and %d-%d = %s meet there" % (name, c, p, q, show(l1), r, s, show(l2)))
    assert not any({c1, c2, c3} <= b for b in blocks)
    where = []
    for p, q in ((c1, c2), (c1, c3), (c2, c3)):
        ls = [b for b in blocks if p in b and q in b]
        assert len(ls) <= 1
        where.append("%d,%d on %s" % (p, q, show(ls[0]) if ls else "an ordinary line"))
    txt.append("  Pappus forces %d, %d, %d onto one line, but no line of the structure contains all three" % (c1, c2, c3))
    txt.append("  (%s)." % "; ".join(where))
    return "\n".join(txt)


def find_desargues(blocks, bo):
    """a Desargues certificate (O, As, Bs, Cs), one with ten different points if there is one"""
    n = 1 + max(max(b) for b in blocks)
    spare = None
    for o in range(n):
        thru = [b for b in blocks if o in b]
        for l1, l2, l3 in combinations(thru, 3):
            for a1, b1 in permutations(sorted(l1 - {o}), 2):
                for a2, b2 in permutations(sorted(l2 - {o}), 2):
                    c3 = meet(blocks, bo, a1, a2, b1, b2)
                    if c3 is None:
                        continue
                    for a3, b3 in permutations(sorted(l3 - {o}), 2):
                        c2 = meet(blocks, bo, a1, a3, b1, b3)
                        if c2 is None:
                            continue
                        c1 = meet(blocks, bo, a2, a3, b2, b3)
                        if c1 is None:
                            continue
                        if len({c1, c2, c3}) < 3 or any({c1, c2, c3} <= blk for blk in blocks):
                            continue
                        w = (o, (a1, a2, a3), (b1, b2, b3), (c1, c2, c3))
                        if len({o, a1, a2, a3, b1, b2, b3, c1, c2, c3}) == 10:
                            return w
                        if spare is None:
                            spare = w
    return spare


def show(b):
    return "{" + ",".join(map(str, sorted(b))) + "}"


def check_desargues(n, blocks, w):
    """re-check a Desargues certificate from the block list alone; returns its text"""
    o, (a1, a2, a3), (b1, b2, b3), (c1, c2, c3) = w
    seven = [o, a1, a2, a3, b1, b2, b3]
    assert len(set(seven)) == 7 and len({c1, c2, c3}) == 3
    assert all(0 <= p < n for p in seven + [c1, c2, c3])

    def line(p, q):                       # the unique block through two points
        ls = [b for b in blocks if p in b and q in b]
        assert len(ls) == 1, "points %d,%d are not on exactly one block" % (p, q)
        return ls[0]

    txt = ["  O = %d;   A1,A2,A3 = %d,%d,%d;   B1,B2,B3 = %d,%d,%d" % tuple(seven)]
    rays = []
    for a, b in ((a1, b1), (a2, b2), (a3, b3)):
        l = line(a, b)
        assert o in l
        rays.append("O,%d,%d on %s" % (a, b, show(l)))
    txt.append("  " + ";   ".join(rays))
    for (p, q, r, s, c, name) in ((a1, a2, b1, b2, c3, "C3"), (a1, a3, b1, b3, c2, "C2"), (a2, a3, b2, b3, c1, "C1")):
        l1, l2 = line(p, q), line(r, s)
        assert l1 != l2 and c in l1 and c in l2
        txt.append("  %s = %2d: the lines %d-%d = %s and %d-%d = %s meet there" % (name, c, p, q, show(l1), r, s, show(l2)))
    assert not any({c1, c2, c3} <= b for b in blocks)
    where = []
    for p, q in ((c1, c2), (c1, c3), (c2, c3)):
        ls = [b for b in blocks if p in b and q in b]
        assert len(ls) <= 1
        where.append("%d,%d on %s" % (p, q, show(ls[0]) if ls else "an ordinary line"))
    txt.append("  Desargues forces %d, %d, %d onto one line, but no line of the structure contains all three" % (c1, c2, c3))
    txt.append("  (%s)." % "; ".join(where))
    return "\n".join(txt)


HEAD_STRUCT = """
Each structure is given in point form: the numbers 0 .. n-1 are points, every block {..}
is a line containing three or more of them, and every pair of points in no block spans an
ordinary line (a line with exactly two of the points).  Dually: n pseudolines, the blocks
are the points where three or more of them cross, the other pairs cross in simple points.
"""

HEAD_PAPPUS = """
Pappus's theorem: if A1, A2, A3 lie on a line and B1, B2, B3 on another line (six different
points, none on both lines), then the three points  C3 = A1B2.A2B1,  C2 = A1B3.A3B1,
C1 = A2B3.A3B2  are collinear.  In each certificate all nine points are points of the
structure and all the lines used are blocks, but no block contains C1, C2 and C3; so no
set of n points in the real projective plane has exactly these collinearities.
"""

HEAD_DESARGUES = """
Desargues's theorem: if O, A1, A2, A3, B1, B2, B3 are seven different points such that
O, Ai, Bi are collinear for i = 1, 2, 3 and the lines AiAj and BiBj are different for each
pair i < j, then the three points  C3 = A1A2.B1B2,  C2 = A1A3.B1B3,  C1 = A2A3.B2B3  are
collinear.  In each certificate all ten points are points of the structure and all the
lines used are blocks, C1, C2, C3 are different, but no block contains all three.
"""


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    total = npap = ndes = 0
    out = []
    for fn in sys.argv[1:]:
        for head, blocks in read_structures(fn):
            total += 1
            n = 1 + max(max(b) for b in blocks)
            bo = block_of(blocks)
            t2 = n * (n - 1) // 2 - len(bo)
            prof = {}
            for b in blocks:
                prof[len(b)] = prof.get(len(b), 0) + 1
            out.append("%s  #%d:  %d points, %d ordinary lines, %s" % (
                fn, total, n, t2, ", ".join("%d lines with %d points" % (prof[k], k) for k in sorted(prof))))
            out.append("  lines with three or more points: " + " ".join(show(b) for b in blocks))
            w = find(blocks, bo)
            if w is not None:
                npap += 1
                out.append("  NOT realizable with straight lines.  Pappus certificate:")
                out.append(check(n, blocks, w) + "\n")
                continue
            w = find_desargues(blocks, bo)
            if w is not None:
                ndes += 1
                out.append("  NOT realizable with straight lines.  Desargues certificate:")
                out.append(check_desargues(n, blocks, w) + "\n")
                continue
            out.append("  no Pappus or Desargues certificate (these tests say nothing about the structure)\n")
    print("Incidence structures that cannot be drawn with straight lines: %s certificates."
          % ("Pappus and Desargues" if ndes else "Pappus"))
    print(HEAD_STRUCT + HEAD_PAPPUS + (HEAD_DESARGUES if ndes else ""))
    print("\n".join(out))
    print("%d structure(s), %d with a Pappus certificate%s" % (
        total, npap, ", %d with a Desargues certificate" % ndes if ndes else ""))


if __name__ == "__main__":
    main()
