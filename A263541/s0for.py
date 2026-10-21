#!/usr/bin/env python3
"""s0for.py ID...: print the CPU run's SUM fields and the prefix S0 (hi lo) for chunk IDs."""
import sys
sums = {}
for ln in open("master.log"):
    f = ln.split()
    if len(f) > 2 and f[1] == "SUM": sums[int(f[2])] = [int(x) for x in f[3:]]
want = sorted(int(x) for x in sys.argv[1:])
s = 0
for i in range(max(want) + 1):
    if i in want:
        v = sums[i]
        print(i, " ".join(map(str, v)), "S0", s >> 64, s & (2**64 - 1))
    s += (sums[i][6] << 64) + sums[i][7]
