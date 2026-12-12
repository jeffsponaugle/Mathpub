#!/usr/bin/env python3
"""
realize_check.py -- a second implementation of the exact realizability test, written to
cross-check realize.py.  It shares no code with realize.py: the arithmetic is different
(polynomials with rational coefficients, plain Euclidean gcd), the points are placed in a
different order, and every structure is tested from many projective frames, which must
all give the same answer.

Usage:  realize_check.py [-frames K] [-all] FILE [FILE ...]
    FILE      class lists of the searches (lines containing "blocks: {..} {..} ...")
    -frames K test each structure from K usable frames, taken in a fixed shuffled order
              (default 20; 0 = every usable frame)
    -all      also test the structures that have a Pappus or Desargues certificate
              (certify.py); by default those are only counted

A structure in point form: points 0 .. n-1; every block is a set of three or more points.
A realization is a set of n different points of the real projective plane in which three
points are collinear exactly when they lie in a common block.

The test.  Take four points, no three of them in a block, as the frame (1,0,0), (0,1,0),
(0,0,1), (1,1,1); every realization can be moved there.  Place the other points one by
one: a point that lies in two blocks which both contain two placed points is the
intersection of two known lines; if there is no such point, one point of a block with two
placed points A, B is put at A + t*B with an unknown t.  Only construction orders with at
most one unknown are used (a frame without one is skipped).  The coordinates are then
polynomials in t, and the argument is:
  * In a realization two different blocks are different lines and different points are
    different, so no step of the construction degenerates; there is a real t for which
    every coordinate vector is nonzero and is the true position of its point.  (Dividing a
    vector by the gcd of its coordinates does not change this.)
  * So this t is a common root of the determinants of all triples inside a block, and it
    is not a root of the determinant of any other triple.
  * Conversely every real t with these two properties gives a realization.
Hence, with G = gcd of the determinants of the block triples:
  G a nonzero constant            -> not realizable;
  otherwise                       -> remove from G every root at which some other triple
                                     becomes collinear; realizable exactly if a real root
                                     is left (Sturm);
  no unknown, or G = 0 (a family) -> realizable exactly if no other triple is collinear
                                     (in the family: identically in t).
"""
import random
import sys
from fractions import Fraction
from itertools import combinations

import certify


# ------------------------------------------------ polynomials: tuples of Fractions, lowest degree first
def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def add(a, b):
    n = max(len(a), len(b))
    return trim((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n))


def neg(a):
    return tuple(-x for x in a)


def sub(a, b):
    return add(a, neg(b))


def mul(a, b):
    if not a or not b:
        return ()
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return trim(r)


def divmod_poly(a, b):
    a = list(a)
    q = [Fraction(0)] * max(len(a) - len(b) + 1, 0)
    while len(a) >= len(b):
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        q[k] = c
        for i, y in enumerate(b):
            a[i + k] -= c * y
        a.pop()                      # the leading term is now exactly zero
        while a and a[-1] == 0:
            a.pop()
    return trim(q), tuple(a)


def monic(a):
    return tuple(x / a[-1] for x in a) if a else ()


def gcd(a, b):
    """monic gcd; gcd(0, 0) = 0"""
    while b:
        a, b = b, divmod_poly(a, b)[1]
    return monic(a)


def deriv(a):
    return trim(i * a[i] for i in range(1, len(a)))


def real_roots(a):
    """number of different real roots of a nonzero polynomial (Sturm sequence)"""
    seq = [a, deriv(a)]
    while seq[-1]:
        seq.append(neg(divmod_poly(seq[-2], seq[-1])[1]))
    seq.pop()

    def changes(at_minus_infinity):
        s = []
        for p in seq:
            v = 1 if p[-1] > 0 else -1
            if at_minus_infinity and len(p) % 2 == 0:      # odd degree
                v = -v
            s.append(v)
        return sum(1 for i in range(len(s) - 1) if s[i] != s[i + 1])

    return changes(True) - changes(False)


def show_poly(a):
    """the primitive integer multiple, as text"""
    if not a:
        return "0"
    den = 1
    for x in a:
        den = den * x.denominator // _gcd_int(den, x.denominator)
    c = [int(x * den) for x in a]
    g = 0
    for x in c:
        g = _gcd_int(g, abs(x))
    if c[-1] < 0:
        g = -g
    c = [x // g for x in c]
    out = ""
    for i in range(len(c) - 1, -1, -1):
        if c[i] == 0:
            continue
        m = "" if i == 0 else ("t" if i == 1 else "t^%d" % i)
        k = abs(c[i])
        out += (" - " if c[i] < 0 else " + ") + (m if (k == 1 and m) else "%d%s" % (k, "*" + m if m else ""))
    return ("-" + out[3:]) if out.startswith(" - ") else out[3:]


def _gcd_int(a, b):
    while b:
        a, b = b, a % b
    return a


# ------------------------------------------------ points and lines: triples of polynomials
def cross(u, v):
    return (sub(mul(u[1], v[2]), mul(u[2], v[1])),
            sub(mul(u[2], v[0]), mul(u[0], v[2])),
            sub(mul(u[0], v[1]), mul(u[1], v[0])))


def det(u, v, w):
    c = cross(v, w)
    return add(add(mul(u[0], c[0]), mul(u[1], c[1])), mul(u[2], c[2]))


def reduced(u):
    """the same point with coprime coordinates"""
    g = ()
    for x in u:
        g = gcd(g, x)
    return tuple(divmod_poly(x, g)[0] for x in u) if len(g) > 1 else u


ONE, ZERO, T = (Fraction(1),), (), (Fraction(0), Fraction(1))


# ------------------------------------------------ the test from one frame
def place(n, blocks, frame):
    """coordinates of all points from this frame: (vec, text) or None if two unknowns are needed"""
    vec = {frame[0]: (ONE, ZERO, ZERO), frame[1]: (ZERO, ONE, ZERO),
           frame[2]: (ZERO, ZERO, ONE), frame[3]: (ONE, ONE, ONE)}
    unknown = None
    while len(vec) < n:
        step = None
        for p in range(n):                     # a point on two known lines?
            if p in vec:
                continue
            known = [sorted(q for q in b if q in vec)[:2] for b in blocks if p in b]
            known = [k for k in known if len(k) == 2]
            if len(known) >= 2:
                step = (p, known[-1], known[-2])
                break
            if known and step is None:
                step = (p, known[0], None)
        if step is None:
            return None
        p, k1, k2 = step
        if k2 is None:                         # one known line: the unknown t
            if unknown is not None:
                return None
            unknown = "point %d = (point %d) + t*(point %d)" % (p, k1[0], k1[1])
            vec[p] = tuple(add(x, mul(T, y)) for x, y in zip(vec[k1[0]], vec[k1[1]]))
        else:
            w = cross(cross(vec[k1[0]], vec[k1[1]]), cross(vec[k2[0]], vec[k2[1]]))
            if not any(w):
                return "never", "two blocks through point %d are always the same line" % p
            vec[p] = reduced(w)
    return vec, unknown


def test_frame(n, blocks, frame):
    """('yes' | 'no' | None, explanation); None: this frame needs two unknowns"""
    r = place(n, blocks, frame)
    if r is None:
        return None, None
    if r[0] == "never":
        return "no", r[1]
    vec, unknown = r
    inblock = set()
    for b in blocks:
        inblock.update(combinations(sorted(b), 3))
    G, used = (), []
    for tr in sorted(inblock):
        d = det(vec[tr[0]], vec[tr[1]], vec[tr[2]])
        if d:
            g = gcd(G, d)
            if g != G:
                G = g
                used.append((tr, d))
            if len(G) == 1:
                why = "; ".join("%s collinear: %s = 0" % (",".join(map(str, t)), show_poly(d)) for t, d in used)
                return "no", "%s; %s; these have no common root" % (unknown or "no unknown", why)
    others = [tr for tr in combinations(range(n), 3) if tr not in inblock]
    if not G:                                   # every condition holds identically
        for tr in others:
            if not det(vec[tr[0]], vec[tr[1]], vec[tr[2]]):
                return "no", "points %d,%d,%d are always collinear" % tr
        for p, q in combinations(range(n), 2):
            if not any(cross(vec[p], vec[q])):
                return "no", "points %d,%d always coincide" % (p, q)
        return "yes", ("rational, rigid" if unknown is None else "rational, a one-parameter family")
    G = divmod_poly(G, gcd(G, deriv(G)))[0]     # squarefree
    G0 = G
    for tr in others:
        d = det(vec[tr[0]], vec[tr[1]], vec[tr[2]])
        if not d:
            return "no", "points %d,%d,%d are always collinear" % tr
        G = divmod_poly(G, gcd(G, d))[0]
        if len(G) == 1:
            return "no", "%s; block conditions: %s = 0, but every root makes another triple collinear" % (unknown, show_poly(G0))
    # (two points that coincide are collinear with every third point, so that case is covered)
    k = real_roots(G)
    text = "%s; t is a root of %s (%d real root(s))" % (unknown, show_poly(G), k)
    return ("yes" if k else "no"), text + ("" if k else ": no real root")


def test(n, blocks, nframes):
    frames = [f for f in combinations(range(n), 4)
              if not any(set(t) <= b for t in combinations(f, 3) for b in blocks)]
    random.Random(n).shuffle(frames)           # a fixed order, the same in every run
    verdicts, first = {}, None
    for f in frames:
        v, why = test_frame(n, blocks, f)
        if v is None:                          # this frame needs two unknowns
            continue
        verdicts[v] = verdicts.get(v, 0) + 1
        if first is None:
            first = "frame %s: %s" % (",".join(map(str, f)), why)
        if nframes and sum(verdicts.values()) >= nframes:
            break
    if len(verdicts) > 1:
        raise SystemExit("*** frames disagree: %r -- a bug" % verdicts)
    if not verdicts:
        return "undecided", "no frame with at most one unknown", 0
    v = next(iter(verdicts))
    return ("REALIZABLE" if v == "yes" else "not realizable"), first, verdicts[v]


def main():
    args = sys.argv[1:]
    nframes, everything, files = 20, False, []
    while args:
        a = args.pop(0)
        if a == "-frames":
            nframes = int(args.pop(0))
        elif a == "-all":
            everything = True
        else:
            files.append(a)
    if not files:
        raise SystemExit(__doc__)
    total = cert = yes = no = und = 0
    for fn in files:
        for head, blocks in certify.read_structures(fn):
            total += 1
            n = 1 + max(max(b) for b in blocks)
            bo = certify.block_of(blocks)
            has_cert = certify.find(blocks, bo) is not None or certify.find_desargues(blocks, bo) is not None
            cert += has_cert
            if has_cert and not everything:
                continue
            verdict, why, k = test(n, blocks, nframes)
            if has_cert and verdict == "REALIZABLE":
                raise SystemExit("*** #%d has a certificate but the algebra says: %s" % (total, verdict))
            yes += verdict == "REALIZABLE"
            no += verdict == "not realizable"
            und += verdict == "undecided"
            t2 = n * (n - 1) // 2 - len(bo)
            print("%s  #%d  (%d points, %d ordinary lines%s): %s, %d frame(s) agree" % (
                fn, total, n, t2, ", has a certificate" if has_cert else "", verdict, k))
            print("    " + why)
    print("%d structure(s): %d with a Pappus or Desargues certificate%s; algebra: %d realizable, "
          "%d not realizable, %d undecided" % (total, cert, "" if everything else " (not tested here)", yes, no, und))


if __name__ == "__main__":
    main()
