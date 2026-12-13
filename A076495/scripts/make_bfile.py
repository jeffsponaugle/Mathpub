#!/usr/bin/env python3
"""Build a b-file for A076495 from exhaustive-search stats files.

usage: make_bfile.py OUT NMAX STATS:BOUND [STATS:BOUND ...]
Each STATS file ("n count min_x hash ...") is a complete search of all x <= BOUND,
so a found min_x is a(n).  a(5) is written as 0 (the entry's conjectural value).
Stops before the first n (other than 5) with no solution in any file.
"""
import sys
out, nmax = sys.argv[1], int(sys.argv[2])
best = {}
for spec in sys.argv[3:]:
    path, bound = spec.rsplit(':', 1)
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        n, m = int(f[0]), int(f[2])
        if m and (n not in best or m < best[n]):
            best[n] = m
rows = []
for n in range(1, nmax + 1):
    if n == 5:
        rows.append((n, 0)); continue
    if n not in best:
        print(f"stopping: no solution known for n={n}"); break
    rows.append((n, best[n]))
with open(out, 'w') as fo:
    for n, v in rows:
        fo.write(f"{n} {v}\n")
print(f"wrote {out}: n = 1..{rows[-1][0]}")
