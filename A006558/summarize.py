#!/usr/bin/env python3
"""Coverage check and run census for the A006558(11) search (runs/a11)."""
import collections
import os
import re
import sys

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs", "a11")
LO, HI, UNITBITS = 2642166652554075, 17707503256664347, 36
UNIT = 1 << UNITBITS
base0 = LO & ~(UNIT - 1)
nunits = (HI - base0 + UNIT - 1) // UNIT

done = set()
for f in ("done.txt", "done_gpu.txt", "done_remote_cpu.txt", "done_remote_gpu.txt"):
    p = os.path.join(D, f)
    if os.path.exists(p):
        lines = open(p).read().split("\n")[:-1]   # drop a trailing partial line
        done.update(int(x) for x in lines if x.strip().isdigit())
missing = [u for u in range(nunits) if u not in done]
prefix = next((u for u in range(nunits) if u not in done), nunits)
print(f"units: {len(done & set(range(nunits)))}/{nunits} done, {len(missing)} missing")
print(f"searched completely below {min(base0 + prefix * UNIT, HI)}")

runs = {}
for f in ("runs.txt", "runs_gpu.txt", "runs_remote_cpu.txt", "runs_remote_gpu.txt"):
    p = os.path.join(D, f)
    if not os.path.exists(p):
        continue
    for line in open(p):
        m = re.match(r"RUN start=(\d+) len=(\d+) D=(\d+)( \(extends left\))?", line)
        if m and not m.group(4):
            runs[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
census = collections.Counter((l, d) for l, d in runs.values())
for (l, d), c in sorted(census.items()):
    print(f"  maximal runs of length {l:2d} with D={d:3d}: {c}")
long_runs = sorted((s, l, d) for s, (l, d) in runs.items() if l >= 10)
print("runs of length >= 10:")
for s, l, d in long_runs:
    print(f"  {s} len={l} D={d}")
first11 = min((s for s, (l, d) in runs.items() if l >= 11), default=None)
if not missing:
    print(f"COMPLETE: first run of >= 11 in range starts at {first11}")
sys.exit(0 if not missing else 1)
