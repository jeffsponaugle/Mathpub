#!/usr/bin/env python3
"""Compare pass 1 and pass 2 of the A006558(11) search.

Checks pass-2 coverage, and that both passes found exactly the same maximal runs
(start, length, D).  Any difference is listed with its unit index for re-checking.
"""
import os
import re
import sys

B = os.path.join(os.path.dirname(os.path.abspath(__file__)), "runs")
LO, UNITBITS, NUNITS = 2642166652554075, 36, 219231
base0 = LO & ~((1 << UNITBITS) - 1)


def runs(d, files):
    """Maximal runs listed in runs/<d>/<files> as {start: (length, D)}.  Lines tagged "(extends left)" are window starts inside a longer run, not run starts, and are skipped."""
    r = {}
    for f in files:
        p = os.path.join(B, d, f)
        if not os.path.exists(p):
            continue
        for line in open(p):
            m = re.match(r"RUN start=(\d+) len=(\d+) D=(\d+)( \(extends left\))?", line)
            if m and not m.group(4):
                r[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
    return r


def units(d, files):
    """Set of unit indices in the done files runs/<d>/<files>.  A final line without a newline (file still being written) is ignored."""
    s = set()
    for f in files:
        p = os.path.join(B, d, f)
        if os.path.exists(p):
            s.update(int(x) for x in open(p).read().split("\n")[:-1] if x.strip().isdigit())
    return s


r1 = runs("a11", ["runs.txt", "runs_gpu.txt", "runs_remote_cpu.txt", "runs_remote_gpu.txt"])
r2 = runs("a11_pass2", ["runs_local_cpu.txt", "runs_local_gpu.txt", "runs_m5_cpu.txt", "runs_m5_gpu.txt"])
u2 = units("a11_pass2", ["done_local_cpu.txt", "done_local_gpu.txt", "done_m5_cpu.txt", "done_m5_gpu.txt"])
missing = NUNITS - len(u2 & set(range(NUNITS)))
print(f"pass 2 coverage: {NUNITS - missing}/{NUNITS} units")
unit = lambda s: (s - base0) >> UNITBITS
# only compare runs in units pass 2 has finished
r1c = {s: v for s, v in r1.items() if unit(s) in u2}
r2c = {s: v for s, v in r2.items() if unit(s) in u2}
only1 = sorted(set(r1c) - set(r2c))
only2 = sorted(set(r2c) - set(r1c))
diff = sorted(s for s in set(r1c) & set(r2c) if r1c[s] != r2c[s])
print(f"maximal runs in compared units: pass1 {len(r1c)}, pass2 {len(r2c)}")
for s in only1:
    print(f"  ONLY IN PASS 1: {s} {r1c[s]} unit {unit(s)}")
for s in only2:
    print(f"  ONLY IN PASS 2: {s} {r2c[s]} unit {unit(s)}")
for s in diff:
    print(f"  DIFFERENT: {s} pass1 {r1c[s]} pass2 {r2c[s]} unit {unit(s)}")
p1l = units("a11", ["done.txt", "done_gpu.txt"])
p1m = units("a11", ["done_remote_cpu.txt", "done_remote_gpu.txt"])
p2l = units("a11_pass2", ["done_local_cpu.txt", "done_local_gpu.txt"])
p2m = units("a11_pass2", ["done_m5_cpu.txt", "done_m5_gpu.txt"])
same = sum(1 for u in range(NUNITS) if u in u2 and not ((u in p1l and u in p2m) or (u in p1m and u in p2l)))
print(f"units re-searched only on the same machine as in pass 1: {same} "
      f"({100.0 * same / max(1, len(u2 & set(range(NUNITS)))):.1f}% of pass-2 units)")
ok = not (only1 or only2 or diff)
print("AGREE" if ok else "DISAGREE", "on all compared units")
sys.exit(0 if ok and missing == 0 else 1)
