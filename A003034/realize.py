#!/usr/bin/env python3
"""
realize.py -- can a point-line incidence structure found by a003034 be drawn
with straight lines in the real projective plane?

Input: the output of `a003034 ... -list` (lines containing "blocks: {..} {..}")
or a search log written with `-log` (its "S ..." lines; each class is tested once),
on stdin or in a file.  Every block is a set of >= 3 points that must be
collinear; all other triples must be non-collinear ("exact" realization).

Tests, in order:
  1. Pappus and Desargues closure filters (purely combinatorial; a violation
     means no exact realization over any field).
  2. Exact algebra: place a projective frame, construct the remaining points
     along a construction sequence (intersections of known lines, or a point
     on a known line with one new parameter), and solve the collinearity
     conditions exactly.  Implemented for construction sequences with one
     parameter; the realization space is then the set of roots of a
     univariate integer polynomial, and real roots are counted with Sturm
     sequences.

Usage:  ./a003034 -n 15 -T 9 -list | python3 realize.py
"""
import sys
import re
from itertools import combinations, permutations
from fractions import Fraction
from math import gcd


# ---------------------------------------------------------------- structure
class PLS:
    def __init__(self, n, blocks):
        self.n = n
        self.blocks = [frozenset(b) for b in blocks]
        self.line = {}
        for i, b in enumerate(self.blocks):
            for p, q in combinations(sorted(b), 2):
                assert (p, q) not in self.line, "two blocks share two points"
                self.line[(p, q)] = i

    def blk(self, p, q):
        return self.line.get((p, q) if p < q else (q, p))

    def collinear(self, p, q, r):
        i = self.blk(p, q)
        return i is not None and r in self.blocks[i]

    def profile(self):
        prof = {}
        for b in self.blocks:
            prof[len(b)] = prof.get(len(b), 0) + 1
        t2 = self.n * (self.n - 1) // 2 - sum(len(b) * (len(b) - 1) // 2 for b in self.blocks)
        return t2, prof


# ---------------------------------------------------------- closure filters
def meet(P, i, j):
    """common point of two distinct blocks, or None"""
    s = P.blocks[i] & P.blocks[j]
    return next(iter(s)) if len(s) == 1 else None


def pappus(P):
    nb = len(P.blocks)
    for A, B in combinations(range(nb), 2):
        As = sorted(P.blocks[A] - P.blocks[B])
        Bs = sorted(P.blocks[B] - P.blocks[A])
        for a, b, c in combinations(As, 3):
            for x, y, z in permutations(Bs, 3):
                l = [P.blk(a, y), P.blk(b, x), P.blk(a, z), P.blk(c, x), P.blk(b, z), P.blk(c, y)]
                if None in l:
                    continue
                X, Y, Z = meet(P, l[0], l[1]), meet(P, l[2], l[3]), meet(P, l[4], l[5])
                if X is None or Y is None or Z is None:
                    continue
                if len({X, Y, Z}) == 3 and not P.collinear(X, Y, Z):
                    return ("Pappus", (a, b, c), (x, y, z), (X, Y, Z))
    return None


def desargues(P):
    for o in range(P.n):
        thru = [i for i, b in enumerate(P.blocks) if o in b]
        for l1, l2, l3 in combinations(thru, 3):
            pts = [sorted(P.blocks[l] - {o}) for l in (l1, l2, l3)]
            for a1, b1 in permutations(pts[0], 2):
                for a2, b2 in permutations(pts[1], 2):
                    la, lb = P.blk(a1, a2), P.blk(b1, b2)
                    if la is None or lb is None:
                        continue
                    c3 = meet(P, la, lb)
                    if c3 is None:
                        continue
                    for a3, b3 in permutations(pts[2], 2):
                        m1, m2 = P.blk(a2, a3), P.blk(b2, b3)
                        n1, n2 = P.blk(a1, a3), P.blk(b1, b3)
                        if None in (m1, m2, n1, n2):
                            continue
                        c1, c2 = meet(P, m1, m2), meet(P, n1, n2)
                        if c1 is None or c2 is None:
                            continue
                        if len({c1, c2, c3}) == 3 and not P.collinear(c1, c2, c3):
                            return ("Desargues", o, (a1, a2, a3), (b1, b2, b3), (c1, c2, c3))
    return None


# ------------------------------------------- univariate integer polynomials
# a polynomial is a list of Python ints, lowest degree first, no trailing zeros
def ptrim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def psub(a, b):
    n = max(len(a), len(b))
    return ptrim([(a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0) for i in range(n)])


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def pcontent(a):
    g = 0
    for x in a:
        g = gcd(g, x)
    return g


def pprim(a):
    g = pcontent(a)
    if g == 0:
        return []
    if a[-1] < 0:
        g = -g
    return [x // g for x in a]


def prem(a, b):
    """pseudo-remainder of a by b (b != 0), made primitive"""
    a = list(a)
    db, lb = len(b) - 1, b[-1]
    while len(a) - 1 >= db and a:
        k = len(a) - 1 - db
        la = a[-1]
        g = gcd(la, lb)
        fa, fb = lb // g, la // g
        a = [x * fa for x in a]
        for i, y in enumerate(b):
            a[i + k] -= fb * y
        ptrim(a)
    return pprim(a)


def pgcd(a, b):
    a, b = pprim(a), pprim(b)
    while b:
        a, b = b, prem(a, b)
    return pprim(a)


def pdivexact(a, b):
    """a / b for b | a over Q (both primitive up to sign); returns primitive quotient"""
    a = [Fraction(x) for x in a]
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    for k in range(len(a) - len(b), -1, -1):
        c = a[k + len(b) - 1] / b[-1]
        q[k] = c
        for i, y in enumerate(b):
            a[i + k] -= c * y
    assert all(x == 0 for x in a), "inexact division"
    den = 1
    for x in q:
        den = den * x.denominator // gcd(den, x.denominator)
    return pprim([int(x * den) for x in q])


def pderiv(a):
    return ptrim([i * a[i] for i in range(1, len(a))])


def peval_sign_at_inf(a, neg):
    if not a:
        return 0
    s = 1 if a[-1] > 0 else -1
    if neg and (len(a) - 1) % 2 == 1:
        s = -s
    return s


def count_real_roots(a):
    """number of distinct real roots (Sturm)"""
    a = pprim(a)
    if len(a) <= 1:
        return 0
    seq = [a, pderiv(a)]
    while seq[-1]:
        # negative remainder, keeping signs right: use rational remainder
        x, y = seq[-2], seq[-1]
        r = [Fraction(v) for v in x]
        while len(r) >= len(y) and r:
            c = r[-1] / y[-1]
            k = len(r) - len(y)
            for i, v in enumerate(y):
                r[i + k] -= c * v
            while r and r[-1] == 0:
                r.pop()
        if not r:
            break
        den = 1
        for v in r:
            den = den * v.denominator // gcd(den, v.denominator)
        seq.append([-int(v * den) for v in r])

    def changes(neg):
        signs = [peval_sign_at_inf(p, neg) for p in seq if p]
        signs = [s for s in signs if s]
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])

    return changes(True) - changes(False)


def pstr(a, var="t"):
    if not a:
        return "0"
    out = []
    for i in range(len(a) - 1, -1, -1):
        c = a[i]
        if c == 0:
            continue
        mon = "" if i == 0 else (var if i == 1 else "%s^%d" % (var, i))
        if mon and abs(c) == 1:
            out.append(("-" if c < 0 else "+") + mon)
        else:
            out.append(("%+d" % c) + ("*" + mon if mon else ""))
    s = "".join(out)
    return s[1:] if s[0] == "+" else s


# ----------------------------------------------------- vectors of polynomials
def vcross(u, v):
    return [psub(pmul(u[1], v[2]), pmul(u[2], v[1])),
            psub(pmul(u[2], v[0]), pmul(u[0], v[2])),
            psub(pmul(u[0], v[1]), pmul(u[1], v[0]))]


def vdet(u, v, w):
    c = vcross(v, w)
    return padd(padd(pmul(u[0], c[0]), pmul(u[1], c[1])), pmul(u[2], c[2]))


def vprim(u):
    """divide a vector of polynomials by the gcd of its entries (keeps the point)"""
    g = []
    for x in u:
        if x:
            g = pgcd(g, x) if g else pprim(x)
    if not g or len(g) == 1:
        c = 0
        for x in u:
            c = gcd(c, pcontent(x))
        return [[v // c for v in x] for x in u] if c > 1 else u
    out = []
    for x in u:
        if not x:
            out.append([])
        else:
            q = pdivexact(pprim(x), g)
            # restore relative scale: x = cont(x) * prim(x), g primitive
            c = pcontent(x) * (1 if x[-1] > 0 else -1)
            out.append([v * c for v in q])
    c = 0
    for x in out:
        c = gcd(c, pcontent(x))
    return [[v // c for v in x] for x in out] if c > 1 else out


# -------------------------------------------------------------- algebra test
def construction(P, frame):
    """construction sequence from a frame; returns (order, how, nparams) where
    how[p] = ('frame', vec) | ('meet', (a1,a2), (b1,b2)) | ('online', a1, a2)
    or None if some point would need two parameters"""
    placed = list(frame)
    how = {}
    params = 0
    while len(placed) < P.n:
        best, bestk, bestinfo = None, -1, None
        ps = set(placed)
        for p in range(P.n):
            if p in ps:
                continue
            known = []
            for i, b in enumerate(P.blocks):
                if p in b:
                    on = sorted(b & ps)
                    if len(on) >= 2:
                        known.append((on[0], on[1]))
            k = min(len(known), 2)
            if k > bestk:
                best, bestk, bestinfo = p, k, known
        if bestk == 2:
            how[best] = ("meet", bestinfo[0], bestinfo[1])
        elif bestk == 1:
            how[best] = ("online", bestinfo[0][0], bestinfo[0][1])
            params += 1
        else:
            return None
        placed.append(best)
    return placed, how, params


def algebra(P, verbose=True):
    """returns (verdict, details)"""
    # choose a frame (4 points, no three collinear) giving the fewest parameters
    best = None
    for frame in combinations(range(P.n), 4):
        if any(P.collinear(*t) for t in combinations(frame, 3)):
            continue
        for fr in ([frame] if best is None else [frame]):
            c = construction(P, fr)
            if c is None:
                continue
            if best is None or c[2] < best[1][2]:
                best = (fr, c)
        if best is not None and best[1][2] <= 1:
            break
    if best is None:
        return "unknown", "no frame with a usable construction sequence"
    frame, (order, how, nparams) = best
    if nparams == 0:
        tvals = None
    if nparams > 1:
        return "unknown", "construction sequence needs %d parameters (only 1 implemented)" % nparams

    one, zero, t = [1], [], [0, 1]
    vec = {frame[0]: [one, zero, zero], frame[1]: [zero, one, zero],
           frame[2]: [zero, zero, one], frame[3]: [one, one, one]}
    for p in order[4:]:
        h = how[p]
        if h[0] == "meet":
            l1 = vcross(vec[h[1][0]], vec[h[1][1]])
            l2 = vcross(vec[h[2][0]], vec[h[2][1]])
            vec[p] = vprim(vcross(l1, l2))
        else:
            a1, a2 = vec[h[1]], vec[h[2]]
            vec[p] = [padd(a1[i], pmul(t, a2[i])) for i in range(3)]

    # collinearity conditions
    G = []
    for b in P.blocks:
        for tr in combinations(sorted(b), 3):
            d = vdet(vec[tr[0]], vec[tr[1]], vec[tr[2]])
            if d:
                G = pgcd(G, d) if G else pprim(d)
                if len(G) == 1:
                    return "not realizable", "collinearity conditions have no common root (frame %s)" % (frame,)
    free_family = False
    if not G:
        G = None
        free_family = nparams == 1      # every collinearity holds identically in t

    # non-degeneracy: remove from G all roots where something degenerates
    def strip(G, d):
        while True:
            h = pgcd(G, d) if d else G
            if len(h) <= 1:
                return G
            G = pdivexact(G, h)
            if len(G) <= 1:
                return G

    nondeg = []
    for p in order[4:]:
        if how[p][0] == "meet":
            nondeg.append(("point %d undefined" % p, vec[p]))
    for p, q in combinations(range(P.n), 2):
        nondeg.append(("points %d,%d coincide" % (p, q), vcross(vec[p], vec[q])))
    for tr in combinations(range(P.n), 3):
        if not P.collinear(*tr):
            nondeg.append(("extra collinearity %s" % (tr,), [vdet(vec[tr[0]], vec[tr[1]], vec[tr[2]])]))

    if G is None:
        # no parameter: the configuration is rigid and rational; check directly
        # (with one free parameter: each degeneracy excludes finitely many t
        # unless it holds identically, so any other rational t works)
        for name, polys in nondeg:
            if all(not x for x in polys):
                return "not realizable", ("always degenerate: " if free_family else "rigid, but ") + name
        if free_family:
            return "REALIZABLE", "one-parameter rational family, frame %s" % (frame,)
        return "REALIZABLE", "rigid rational configuration, frame %s" % (frame,)

    G0 = G
    for name, polys in nondeg:
        # all components vanish <=> degenerate: gcd of the components
        d = []
        for x in polys:
            if x:
                d = pgcd(d, x) if d else pprim(x)
            # a zero component imposes nothing
        if not d:
            return "not realizable", "always degenerate: " + name
        G = strip(G, d)
        if len(G) <= 1:
            return "not realizable", ("every solution is degenerate; conditions gcd = %s (frame %s)" % (pstr(G0), frame))
    # square-free part
    Gs = pdivexact(G, pgcd(G, pderiv(G))) if len(G) > 2 else G
    nreal = count_real_roots(Gs)
    info = "frame %s, parameter on line (%d,%d); realization space: %s = 0, %d real root(s) of %d" % (
        frame, *[h for p in order[4:] for h in ([how[p][1], how[p][2]] if how[p][0] == "online" else [])][:2],
        pstr(Gs), nreal, len(Gs) - 1)
    if nreal > 0:
        return "REALIZABLE", info
    return "not realizable over R", info


# ----------------------------------------------------------------------- main
def read_structures(src):
    """yield (n, blocks) from `-list` output lines ("... blocks: {..} {..}") or
    from the "S unit n t2 nb mask..." lines of a search log (each class once)"""
    seen = set()
    for line in src:
        if "blocks:" in line:
            blocks = [[int(x) for x in grp.split(",")]
                      for grp in re.findall(r"\{([0-9,]+)\}", line.split("blocks:")[1])]
            yield 1 + max(max(b) for b in blocks), blocks
        elif line.startswith("S "):
            f = line.split()
            n, nb = int(f[2]), int(f[4])
            if len(f) != 5 + nb:
                continue                      # truncated line
            key = (n,) + tuple(f[5:])
            if key in seen:
                continue
            seen.add(key)
            yield n, [[p for p in range(n) if int(m, 16) >> p & 1] for m in f[5:]]


def check_witness(blocks, w):
    """Re-check a Pappus or Desargues witness straight from the statement of the
    theorem, using only the list of blocks (independent of the search above)."""
    blocks = [frozenset(b) for b in blocks]

    def through(*pts):
        c = [b for b in blocks if all(p in b for p in pts)]
        assert len(c) <= 1
        return c[0] if c else None

    def cross(p1, q1, p2, q2, W):
        L1, L2 = through(p1, q1), through(p2, q2)
        assert L1 is not None and L2 is not None and L1 != L2 and L1 & L2 == {W}

    if w[0] == "Pappus":
        (a, b, c), (x, y, z), (X, Y, Z) = w[1], w[2], w[3]
        A, B = through(a, b, c), through(x, y, z)
        assert A is not None and B is not None and A != B
        assert len({a, b, c}) == 3 and len({x, y, z}) == 3
        assert not ({a, b, c} & B) and not ({x, y, z} & A)
        cross(a, y, b, x, X)
        cross(a, z, c, x, Y)
        cross(b, z, c, y, Z)
    else:
        o, (a1, a2, a3), (b1, b2, b3), (c1, c2, c3) = w[1], w[2], w[3], w[4]
        l = [through(o, a1, b1), through(o, a2, b2), through(o, a3, b3)]
        assert None not in l and len(set(l)) == 3
        assert a1 != b1 and a2 != b2 and a3 != b3 and o not in (a1, a2, a3, b1, b2, b3)
        cross(a1, a2, b1, b2, c3)
        cross(a2, a3, b2, b3, c1)
        cross(a1, a3, b1, b3, c2)
        X, Y, Z = c1, c2, c3
    assert len({X, Y, Z}) == 3 and through(X, Y, Z) is None
    return True


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    both = "--both" in sys.argv      # also run the exact algebra on closure-violating classes
    src = open(args[0]) if args else sys.stdin
    k = nreal = 0
    for n, blocks in read_structures(src):
        P = PLS(n, blocks)
        t2, prof = P.profile()
        k += 1
        head = "#%d  n=%d t2=%d %s" % (k, n, t2, " ".join("t%d=%d" % (s, prof[s]) for s in sorted(prof)))
        w = pappus(P) or desargues(P)
        if w:
            check_witness(blocks, w)
            msg = "-> NOT stretchable: violates %s %s (witness re-checked)" % (w[0], w[1:])
            if both:
                verdict, info = algebra(P)
                msg += " | algebra: %s (%s)" % (verdict, info)
                if verdict == "REALIZABLE":
                    msg += "  *** CONTRADICTION ***"
            print(head, msg)
            continue
        verdict, info = algebra(P)
        if verdict == "REALIZABLE":
            nreal += 1
        print(head, "-> closure-free;", verdict, "|", info)
    if k == 0:
        print("no structures found in input")
    else:
        print("%d structure(s), %d realizable with straight lines" % (k, nreal))


if __name__ == "__main__":
    main()
