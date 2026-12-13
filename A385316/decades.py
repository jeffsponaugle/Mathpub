#!/usr/bin/env python3
"""Counts of values with exactly m representations per range, from .win logs."""
import sys, math
from collections import defaultdict

def load(files):
    wins = {}
    for fn in files:
        for line in open(fn):
            if not line.startswith("W "):
                continue
            left, _ = line.split("|")
            a = left.split()
            lo, hi, nt = int(a[2]), int(a[3]), int(a[4])
            wins[(lo, hi)] = (nt, list(map(int, a[5:])))
    return wins

def main():
    wins = load(sys.argv[1:])
    edges = [10 ** e for e in range(10, 20)] + [3 * 10 ** e for e in range(10, 19)]
    edges = sorted(set(edges))
    bins = defaultdict(lambda: [0, [0] * 8, 0])
    for (lo, hi), (nt, cnt) in wins.items():
        # assign window to the bin containing lo (windows are tiny vs bins)
        b = max(e for e in edges if e <= lo) if lo >= edges[0] else 0
        rec = bins[b]
        rec[0] += nt
        rec[2] += hi - lo
        for i, c in enumerate(cnt[:8]):
            rec[1][i] += c
    print(f"{'range start':>12} {'covered':>10} {'triples':>12} {'c2':>12} {'c3':>9} {'c4':>6} {'c5':>4} {'c6':>3}   c3/c2    c4/c3    c5/c4")
    for b in sorted(bins):
        nt, c, cov = bins[b]
        c2, c3, c4, c5, c6 = c[0], c[1], c[2], c[3], c[4]
        r = lambda x, y: f"{x / y:.2e}" if y else "   -    "
        print(f"{b:12.1e} {cov:10.2e} {nt:12.4e} {c2:12d} {c3:9d} {c4:6d} {c5:4d} {c6:3d}  {r(c3, c2)} {r(c4, c3)} {r(c5, c4)}")

main()
