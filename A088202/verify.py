#!/usr/bin/env python3
"""Independent checker for proper colourings of the n x n queen graph.

Usage: verify.py FILE [FILE ...]

FILE holds an n x n grid of whitespace-separated non-negative integers
(lines starting with '#' and blank lines are ignored).  The colouring is
proper iff no colour repeats in any row, column, diagonal or anti-diagonal.
Reports n, the number of colours used, and PASS/FAIL.  Exit status 0 iff
every file passes.

Deliberately written with no shared code with the search programs: it
checks every pair of attacking squares directly, O(n^3).
"""
import sys


def load(path):
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(x) for x in line.split()])
    n = len(rows)
    for i, r in enumerate(rows):
        if len(r) != n:
            raise ValueError(f"{path}: row {i} has {len(r)} entries, expected {n}")
    return rows


def attacks(n):
    """Yield every unordered pair of distinct squares a queen move connects."""
    for i in range(n):
        for j in range(n):
            for d in range(1, n):
                if j + d < n:
                    yield (i, j), (i, j + d)          # same row
                if i + d < n:
                    yield (i, j), (i + d, j)          # same column
                if i + d < n and j + d < n:
                    yield (i, j), (i + d, j + d)      # diagonal
                if i + d < n and j - d >= 0:
                    yield (i, j), (i + d, j - d)      # anti-diagonal


def check(path):
    g = load(path)
    n = len(g)
    if n == 0:
        print(f"{path}: empty grid -> FAIL")
        return False
    bad = 0
    first = None
    edges = 0
    for (a, b), (c, d) in attacks(n):
        edges += 1
        if g[a][b] == g[c][d]:
            bad += 1
            if first is None:
                first = ((a, b), (c, d), g[a][b])
    colours = sorted({x for row in g for x in row})
    k = len(colours)
    # number of edges of the queen graph: n(n-1)(5n-1)/3
    assert edges == n * (n - 1) * (5 * n - 1) // 3, "edge enumeration is wrong"
    sizes = {}
    for row in g:
        for x in row:
            sizes[x] = sizes.get(x, 0) + 1
    ok = bad == 0
    print(f"{path}: n={n} colours={k} edges_checked={edges} conflicts={bad} "
          f"class_sizes={sorted(set(sizes.values()))} -> {'PASS' if ok else 'FAIL'}")
    if first:
        print(f"   first conflict: {first[0]} and {first[1]} both have colour {first[2]}")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    results = [check(p) for p in sys.argv[1:]]
    sys.exit(0 if all(results) else 1)
