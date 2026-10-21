#!/usr/bin/env python3
"""Pass-2 assignment: each unit is re-searched on the other machine than in pass 1.

Units the M5 did in pass 1 (including any also done locally) -> this Mac in pass 2;
units only this Mac did in pass 1 -> the M5.  Writes runs/a11_pass2/exclude_{local,m5}.txt
(each worker skips the units listed in its exclude file).
"""
import os

B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
NUNITS = 219231


def units(path):
    """Unit indices in one done file (complete, newline-terminated lines only); empty set if the file is missing."""
    if not os.path.exists(path):
        return set()
    return {int(x) for x in open(path).read().split("\n")[:-1] if x.strip().isdigit()}


p1 = os.path.join(B, "a11")
local1 = units(os.path.join(p1, "done.txt")) | units(os.path.join(p1, "done_gpu.txt"))
m5_1 = units(os.path.join(p1, "done_remote_cpu.txt")) | units(os.path.join(p1, "done_remote_gpu.txt"))
allu = set(range(NUNITS))
assert local1 | m5_1 >= allu, f"pass 1 incomplete: {len(allu - local1 - m5_1)} units missing"
to_local = m5_1 & allu
to_m5 = allu - to_local
print(f"pass 1: local {len(local1)}, M5 {len(m5_1)}, both {len(local1 & m5_1)}")
print(f"pass 2: local re-searches {len(to_local)} (M5's pass-1 units), M5 re-searches {len(to_m5)}")
p2 = os.path.join(B, "a11_pass2")
os.makedirs(p2, exist_ok=True)
for name, excl in (("exclude_local.txt", to_m5), ("exclude_m5.txt", to_local)):
    with open(os.path.join(p2, name), "w") as f:
        f.write("".join(f"{u}\n" for u in sorted(excl)))
