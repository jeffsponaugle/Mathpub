#!/usr/bin/env python3
"""formula.py -- the per-vertex decomposition for sum-free edge saturated graphs.

Claim (proved in NOTES.md).  Let a multiset of positive labels be given, with distinct
values v_1 < ... < v_k and multiplicities m_1..m_k.  Then the minimum number of edges of
a sum-free edge saturated graph carrying exactly these labels is

        sum_j [ C(m_j, 2) + m_j * f_j ]

where f_j is the least size of a sub-multiset D of the labels smaller than v_j such that
   (i)  v_j is not a subset sum of D, and
   (ii) every smaller label y that has a copy outside D satisfies  v_j - y  in  P(D),
P(D) being the set of sums of nonempty sub-multisets of D.  (If no D works -- impossible,
D = everything smaller always satisfies (ii), but may violate (i) -- the multiset admits
no saturated graph.)

This file evaluates that formula by plain enumeration; it is used to cross-check the
definition-level brute force (brute.cpp) and the search programs.
"""
import sys
from itertools import product
from math import comb


def f_min(x, lower):
    """lower: list of (value, mult) with value < x.  Returns min |D| or None."""
    if not lower:
        return 0
    ranges = [range(m + 1) for (_, m) in lower]
    best = None
    for c in product(*ranges):
        size = sum(c)
        if best is not None and size >= best:
            continue
        mask = 1  # bit s set  <=>  s is a subset sum of D (bit 0 = empty sum)
        for (v, _), ci in zip(lower, c):
            for _ in range(ci):
                mask |= mask << v
        if (mask >> x) & 1:
            continue  # (i) fails
        ok = True
        for (v, m), ci in zip(lower, c):
            if ci < m and not ((mask >> (x - v)) & 1):
                ok = False
                break
        if ok:
            best = size
    return best


def min_edges(labels):
    """labels: iterable of positive ints.  Returns min edges, or None if impossible."""
    labels = sorted(labels)
    classes = []
    for x in labels:
        if classes and classes[-1][0] == x:
            classes[-1][1] += 1
        else:
            classes.append([x, 1])
    total = 0
    for j, (x, m) in enumerate(classes):
        f = f_min(x, [(v, mm) for v, mm in classes[:j]])
        if f is None:
            return None
        total += comb(m, 2) + m * f
    return total


if __name__ == "__main__":
    # compare against the output of brute.cpp given on stdin
    nlines = 0
    bad = 0
    seen = {}
    for line in sys.stdin:
        p = line.split()
        if not p:
            continue
        n, e = int(p[0]), int(p[1])
        labs = tuple(map(int, p[2:]))
        seen[labs] = e
        nlines += 1
        g = min_edges(labs)
        if g != e:
            bad += 1
            print("MISMATCH", labs, "brute", e, "formula", g)
    print(f"checked {nlines} multisets listed by brute force, mismatches: {bad}")
    # also check that every multiset NOT listed by brute force has formula None
    if len(sys.argv) >= 3:
        n, B = int(sys.argv[1]), int(sys.argv[2])
        from itertools import combinations_with_replacement
        miss = 0
        tot = 0
        for labs in combinations_with_replacement(range(1, B + 1), n):
            tot += 1
            g = min_edges(labs)
            if (labs in seen) != (g is not None):
                miss += 1
                print("EXISTENCE MISMATCH", labs, "brute", seen.get(labs), "formula", g)
        print(f"existence check over all {tot} multisets (n={n}, B={B}): mismatches {miss}")
