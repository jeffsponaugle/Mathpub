#!/usr/bin/env python3
"""Summarize a401001 -L logs ("k w" lines: every k whose least prime-digit-sum base
w(k) exceeds the bitmask limit BM; w = 0 marks a term of A401001).

Every k with w(k) > BM is logged, so the running maximum over the logs is the true
running maximum of w(k) whenever it exceeds BM. Logs may be unsorted, contain
duplicates and come from several runs; they are merged with sort(1).

Prints the records (k where w(k) > w(j) for all 1650 < j < k) and the maximum of
w(k) for k < 10^d.

usage: records.py [--bm 256] LOG [LOG ...]
"""
import subprocess
import sys
from math import isqrt


def main():
    args = sys.argv[1:]
    bm = 256
    if args[:1] == ["--bm"]:
        bm = int(args[1])
        args = args[2:]
    sort = subprocess.Popen(["sort", "-n", "-u", "-k1,1", *args], stdout=subprocess.PIPE, text=True)
    terms, recs, decade = [], [], {}
    best, n, bad = bm, 0, 0
    for line in sort.stdout:
        parts = line.split()
        if len(parts) != 2:
            bad += 1  # partial line from a log that is still being written
            continue
        k, w = map(int, parts)
        n += 1
        if w == 0:
            terms.append(k)
            continue
        d = len(str(k))  # k < 10^d
        if w > decade.get(d, (0, 0))[0]:
            decade[d] = (w, k)
        if k > 1650 and w > best:
            best = w
            recs.append((k, w))
    sort.wait()
    print(f"logged numbers: {n}   malformed lines: {bad}   terms: {terms}")
    print(f"\nrecords of w(k) above {bm} (k, w(k), isqrt(k)):")
    for k, w in recs:
        print(f"  {k:>20} {w:>6} {isqrt(k):>12}")
    print("\nmax w(k) for k < 10^d (running max):")
    run = (0, 0)
    for d in sorted(decade):
        if decade[d][0] > run[0]:
            run = decade[d]
        print(f"  10^{d:<3} {run[0]:>6}  at k = {run[1]}")


if __name__ == "__main__":
    main()
