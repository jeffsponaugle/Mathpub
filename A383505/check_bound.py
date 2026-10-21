#!/usr/bin/env python3
"""
check_bound.py -- independent re-check of a "no solution below 2^B" bound
=========================================================================

Proves (again) that A383505(n) has no solution k = j*n - 1 with j < 2^B,
i.e. no solution with k < n*2^B - 1, using the pure-Python search in
a383505.py.  It shares no code with a383505.c: different language, different
big-integer library, separately written elimination test.  Both programs
examine exactly the same tree of intervals, so besides the yes/no answer the
total number of intervals examined ("nodes") must agree with the C program's
`single n B` output -- a strong consistency check.

Usage
-----
    python3 check_bound.py n B [processes]

    n          sequence index (n >= 2)
    B          blocks 0 .. B-1 are searched, i.e. all j < 2^B
    processes  worker processes (default 8); blocks are distributed over them

Output
------
    "n no solution with j < 2^B; nodes=X leaves=Y (Ts)"   (the bound holds)
    "n solution j = J k = K"                              (least solution found)

Failure modes
-------------
* Memory: each worker builds power tables for numbers up to n^2 * 2^(B+2),
  O(B^2) bits per prime (about 75 MB per process for n = 30, B = 33222).
* Time: proportional to the number of intervals; fine for n whose solutions
  are rare (e.g. 100 s for n = 30, B = 33222 on 13 processes), but n with many
  carry-free j (e.g. n = 12) produce many intervals per block.
* If a solution exists, all blocks are still searched (to report the least
  one, the minimum over all blocks is taken).
"""
import sys
import time
from multiprocessing import Pool

from a383505 import Searcher

S = None  # per-process Searcher, created by init()


def init(n, B):
    """
    Pool initializer: build this worker's Searcher and its power tables.

    Inputs:  n, B as on the command line
    Effect:  sets the global S; pre-extends the power tables once so that
             the blocks processed later never have to grow them.
    """
    global S
    S = Searcher(n)
    for p in S.ps:
        S.powers(p, n * n << (B + 2))


def block(b):
    """
    Search one dyadic block [2^b, 2^(b+1)) exhaustively.

    Input:   block index b >= 0
    Returns: (b, intervals examined, carry-free leaves reached,
              least solution j in the block or None)
    """
    nodes0, leaves0 = S.nodes, S.leaves
    j = S.dfs(1 << b, (2 << b) - 1)
    return b, S.nodes - nodes0, S.leaves - leaves0, j


def main(argv):
    """Parse the arguments, run all blocks, print the result (exit status 0/1)."""
    if len(argv) < 3:
        print(__doc__.strip().split("\n\n")[2], file=sys.stderr)
        return 1
    n, B = int(argv[1]), int(argv[2])
    procs = int(argv[3]) if len(argv) > 3 else 8
    if n < 2 or B < 1 or procs < 1:
        print("need n >= 2, B >= 1, processes >= 1", file=sys.stderr)
        return 1
    t0 = time.time()
    nodes = leaves = 0
    found = []
    # largest blocks first so that the slowest ones start early
    with Pool(procs, initializer=init, initargs=(n, B)) as pool:
        for b, k, lv, j in pool.imap_unordered(block, range(B - 1, -1, -1), chunksize=16):
            nodes += k
            leaves += lv
            if j is not None:
                found.append((b, j))
    if found:
        b, j = min(found)
        print(n, "solution j =", j, "k =", j * n - 1)
    else:
        print(n, f"no solution with j < 2^{B}; nodes={nodes} leaves={leaves} ({time.time() - t0:.0f}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
