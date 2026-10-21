#!/usr/bin/env python3
"""
calibrate.py -- test the independence heuristic on one n
=======================================================

The estimate "a(30) almost certainly = -1" rests on treating the digit
conditions for the different primes of n as independent (see heuristic.py).
This script tests that assumption on n's *own* conditions, where it can be
checked: for a single prime, and for proper subsets of the primes (e.g. the
pairs {2,3}, {2,5}, {3,5} for n = 30), the carry-free j are plentiful and
can be counted exactly with `a383505 count`.

For every block [2^b, 2^(b+1)) of j it counts
  * N_p(b): j that are carry-free for the single prime p, and
  * N_T(b): j that are carry-free for every prime in a subset T.
If the conditions were independent, then
  * N_T would grow like 2^(g_T * b) with g_T = sum_{p in T} delta_p - (|T|-1)
    (delta_p from the automata in heuristic.py), and
  * N_T(b) would be close to prod_{p in T} N_p(b) / 2^((|T|-1) * b).
Both are compared with the counts.  Finally the same product formula,
applied to all primes of n, predicts the expected number of j that are
carry-free for every prime, per block: summed over the blocks already
searched and over everything beyond the search bound.

Usage
-----
    python3 calibrate.py [n [threads [searched_bits]]]
        n              default 30 (needs at least two distinct primes)
        threads        passed to `a383505 count` (default 7)
        searched_bits  search bound in bits of j for the tail estimate
                       (default 33222, the bound reached for n = 30)

Needs the compiled ./a383505 next to this file.  Takes a few minutes for
n = 30 (the pair counts dominate).

Failure modes
-------------
* The block limits are chosen so that per-block counts stay moderate; for
  an n whose subsets have counts growing much faster, `a383505 count` can run
  for a long time (the cost is proportional to the counts).
* Fits use blocks with nonzero counts only; with too few such blocks the
  measured exponents are unreliable (a warning is printed).
"""
import itertools
import math
import os
import subprocess
import sys

from heuristic import exponents, factor

HERE = os.path.dirname(os.path.abspath(__file__))

# Block limits used for the published n = 30 calibration (keys: prime subsets).
DEFAULT_BLOCKS = {30: {(2,): 38, (3,): 34, (5,): 31, (2, 3): 110, (2, 5): 100, (3, 5): 76}}


def counts(n, primes, B, threads):
    """
    Exact per-block counts from the C program.

    Inputs:  n; primes = tuple of primes dividing n; B = number of blocks;
             threads for the C program
    Returns: dict b -> number of j in [2^b, 2^(b+1)) that are carry-free for
             every prime in `primes`, for b = 0 .. B-1
    Failure: raises CalledProcessError if ./a383505 fails or is missing.
    """
    cmd = [os.path.join(HERE, "a383505"), "count", str(n), str(B), str(threads)] + [str(p) for p in primes]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    return {int(b): int(c) for b, c in (line.split() for line in out.splitlines())}


def slope(d, lo, hi):
    """
    Least-squares slope of log2(count) against b.

    Inputs:  d = dict b -> count; blocks lo .. hi (inclusive) are used
    Returns: (slope, number of blocks with a nonzero count in the range)
    """
    pts = [(b, math.log2(v)) for b, v in d.items() if lo <= b <= hi and v > 0]
    if len(pts) < 2:
        return float("nan"), len(pts)
    m = len(pts)
    mx = sum(x for x, _ in pts) / m
    my = sum(y for _, y in pts) / m
    return sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts), m


def auto_blocks(g):
    """Block limit for a subset whose counts grow like 2^(g*b): about 2^20 per block."""
    return 120 if g <= 20 / 120 else max(24, min(120, int(20 / g)))


def main(argv):
    """Run the counts, print the comparisons and the tail estimate."""
    n = int(argv[1]) if len(argv) > 1 else 30
    threads = argv[2] if len(argv) > 2 else "7"
    searched = int(argv[3]) if len(argv) > 3 else 33222
    f = factor(n)
    P = sorted(f)
    if len(P) < 2:
        print("n needs at least two distinct prime factors", file=sys.stderr)
        return 1
    rows, sigma = exponents(n)
    delta = {p: d for p, _, d, _ in rows}
    subsets = [T for r in range(1, len(P)) for T in itertools.combinations(P, r)]
    growth = {T: sum(delta[p] for p in T) - (len(T) - 1) for T in subsets}
    blocks = {T: DEFAULT_BLOCKS.get(n, {}).get(T, auto_blocks(growth[T])) for T in subsets}
    data = {T: counts(n, T, blocks[T], threads) for T in subsets}

    singles = [(p,) for p in P]
    bmin = min(blocks[T] for T in singles)  # all single counts are known below bmin
    print(f"n = {n}, primes {P}, Sigma = {sigma:.4f}")
    print("single conditions: measured growth exponent vs automaton prediction")
    for T in singles:
        s, m = slope(data[T], 12, blocks[T] - 1)
        print(f"  p = {T[0]}: measured {s:.4f}  predicted {delta[T[0]]:.4f}  ({m} blocks)")
    print("subsets: measured growth exponent vs independence prediction")
    for T in subsets:
        if len(T) < 2:
            continue
        s, m = slope(data[T], 30, blocks[T] - 1)
        warn = "  (few blocks: unreliable)" if m < 10 else ""
        print(f"  {'&'.join(map(str, T))}: measured {s:.4f}  predicted {growth[T]:.4f}{warn}")
    lo = 20
    print(f"subsets: absolute counts in blocks {lo}..{bmin - 1} vs independence prediction")
    for T in subsets:
        if len(T) < 2:
            continue
        obs = sum(data[T][b] for b in range(lo, bmin))
        pred = sum(math.prod(data[(p,)][b] for p in T) / 2 ** ((len(T) - 1) * b) for b in range(lo, bmin))
        print(f"  {'&'.join(map(str, T))}: observed {obs}, predicted {pred:.1f}, ratio {obs / pred:.2f}")

    # all primes together: prediction per block from the single counts
    k = len(P) - 1
    pred_all = {b: math.prod(data[(p,)][b] for p in P) / 2 ** (k * b) for b in range(bmin)}
    e = -(sum(delta.values()) - k)            # per-bit decay exponent (= Sigma - 1)
    C = sum(pred_all[b] * 2 ** (e * b) for b in range(lo, bmin)) / (bmin - lo)
    residue = math.prod(1 / ((p - 1) * p ** (f[p] - 1)) for p in P)  # 1/phi(p^e) each
    print(f"all primes: predicted carry-free j in blocks 0..{bmin - 1}: {sum(pred_all.values()):.3f}")
    if e > 0:
        tail = lambda B: C * 2 ** (-e * B) / (1 - 2 ** (-e))
        print(f"  decay 2^(-{e:.4f} b) per block, fitted constant {C:.3f}")
        print(f"  predicted in blocks {bmin}..{searched - 1}: {tail(bmin) - tail(searched):.4f}")
        exp10 = math.log10(C / (1 - 2 ** (-e))) - e * searched * math.log10(2)
        print(f"  predicted with j >= 2^{searched}: about 10^{exp10:.0f}"
              f" (solutions: times about {residue:.3g} for the residue condition)")
    else:
        print(f"  Sigma <= 1: counts grow like 2^({-e:.4f} b); solutions are expected to exist")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
