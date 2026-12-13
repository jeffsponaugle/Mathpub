#!/usr/bin/env python3
"""Aggregate p3s window logs: total triples, multiplicity histogram,
smallest value with exactly m representations, covered range."""
import sys


def load(prefix):
    wins = {}
    with open(prefix + ".win") as f:
        for line in f:
            if not line.startswith("W "):
                continue
            left, right = line.split("|")
            a = left.split()
            w, lo, hi, nt = map(int, a[1:5])
            cnt = list(map(int, a[5:]))
            mins = list(map(int, right.split()))
            wins[(lo, hi)] = (lo, hi, nt, cnt, mins)
    return wins


def main():
    prefix = sys.argv[1] if len(sys.argv) > 1 else "p3s"
    wins = load(prefix)
    ws = sorted(wins)
    tot = 0
    hist = {}
    minv = {}
    # contiguous coverage from the first window
    lo0 = wins[ws[0]][0]
    cover = lo0
    for w in ws:
        lo, hi, nt, cnt, mins = wins[w]
        if lo == cover:
            cover = hi
        tot += nt
        for i, c in enumerate(cnt):
            m = i + 2
            hist[m] = hist.get(m, 0) + c
            v = mins[i]
            if c and (m not in minv or v < minv[m]):
                minv[m] = v
    multi = sum(m * c for m, c in hist.items())
    print(f"windows {len(ws)}  contiguous coverage [{lo0}, {cover})  = [{lo0:.4e}, {cover:.4e})")
    print(f"triples {tot}")
    print(f"H 1 {tot - multi}")
    for m in sorted(hist):
        if hist[m]:
            print(f"H {m} {hist[m]} min {minv[m]}")


if __name__ == "__main__":
    main()
