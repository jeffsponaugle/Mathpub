#!/usr/bin/env python3
"""Compare least solutions from a stats file with the OEIS b-file.

usage: check_bfile.py STATS BFILE BOUND
For each n in the b-file: if a(n) > 0 it must equal min_x found (a(n) <= BOUND),
if the stats file has a solution for an n whose b-file value is 0, report it.
"""
import sys

stats = {}
for line in open(sys.argv[1]):
    if line.startswith('#') or not line.strip():
        continue
    f = line.split()
    stats[int(f[0])] = int(f[2])
bfile = {}
for line in open(sys.argv[2]):
    if line.startswith('#') or not line.strip():
        continue
    n, v = line.split()[:2]
    bfile[int(n)] = int(v)
bound = int(float(sys.argv[3])) if 'e' in sys.argv[3] else int(sys.argv[3])
ok = bad = 0
for n, v in sorted(bfile.items()):
    if n not in stats:
        continue
    s = stats[n]
    if v > 0:
        if v > bound:
            continue
        if s == v:
            ok += 1
        else:
            bad += 1
            print(f"MISMATCH n={n}: b-file {v}, found {s}")
    else:
        if s:
            print(f"n={n}: b-file has 0, found x={s} (<= {bound})")
        else:
            print(f"n={n}: b-file has 0, no x <= {bound}")
print(f"b-file entries checked: {ok} agree, {bad} disagree")
sys.exit(1 if bad else 0)
