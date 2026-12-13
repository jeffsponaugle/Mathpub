#!/usr/bin/env python3
"""Compare a table printed by `carm` or `tally` (lines: n C(10^n) c3 c4 ...) with the known values."""
import os, sys

def rows(path):
    out = {}
    for line in open(path):
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        v = [int(x) for x in p]
        d = v[2:]
        while d and d[-1] == 0:
            d.pop()
        out[v[0]] = (v[1], d)
    return out

known = rows(os.path.join(os.path.dirname(os.path.abspath(__file__)), "known_A055553.txt"))
got = rows(sys.argv[1])
ok = True
for n in sorted(got):
    if n in known:
        same = got[n] == known[n]
        ok &= same
        print(f"10^{n}: {got[n][0]:>12}  {'matches the published count and the split by prime factors' if same else 'MISMATCH, published: ' + str(known[n])}")
    else:
        print(f"10^{n}: {got[n][0]:>12}  NEW (not in the published table)   by factors 3..: {got[n][1]}")
sys.exit(0 if ok else 1)
