#!/usr/bin/env python3
"""s0at.py ID...: for chunk ids, print host, interval, and the prefix S0 (hi lo) in position order (v1+v2 log)."""
import sys
CH1 = 2 * 10**11
ivl = {}; first_sum = {}; hosts = {}
for ln in open("master.log"):
    f = ln.split()
    if len(f) < 3: continue
    if f[1] == "ASSIGN": ivl[int(f[2])] = (int(f[2]) * CH1, (int(f[2]) + 1) * CH1); hosts[int(f[2])] = f[0]
    elif f[1] == "ASSIGN2": ivl[int(f[2])] = (int(f[3]), int(f[4])); hosts[int(f[2])] = f[0]
    elif f[1] == "SUM":
        v = [int(x) for x in f[3:]]
        first_sum.setdefault(v[0], v)
want = {int(x): ivl[int(x)] for x in sys.argv[1:]}
starts = {a: cid for cid, (a, b) in want.items()}
pos = 0; S = 0
while pos in first_sum:
    v = first_sum[pos]
    if pos in starts:
        cid = starts[pos]
        print(cid, hosts[cid], v[0], v[1], S >> 64, S & (2**64 - 1))
    S += (v[6] << 64) + v[7]; pos = v[1]
