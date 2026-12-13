"""Horizontal-axis (y = 0) crossings of the 90-deg clockwise step-n prime walks
(same rules as walk_n90.py, start at origin heading up):
  rule b (default): each non-prime turns 90 deg clockwise, each prime p moves p.
  rule a:           each prime turns 90 deg clockwise, each non-prime n moves n.
Only up/down moves change y.  A crossing is recorded at the move n that leaves
y's previous side: either it jumps straight over the axis, or it lands exactly
on y = 0 and the walk later leaves to the other side.  Landings on 0 followed
by a return to the same side are touches (counted, not listed).  The walk's
first move off the origin is not a crossing.
Writes xaxis_cross_n90<rule>_<N>.txt with one line per crossing:  n  kind
(kind = J for a jump over the axis, L for an exact landing on it).
Usage: axis_cross.py N [a|b]"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
RULE = sys.argv[2] if len(sys.argv) > 2 else "b"
SEG = 10**7
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]

cnt = 0; y = 0
side = 0          # sign of the last nonzero y (0 = still at the start)
pend = None       # first n that landed on y = 0 after the last nonzero y
cross, kind = [], []; touches = 0
t0 = time.time()
for lo in range(1, N + 1, SEG):
    hi = min(lo + SEG, N + 1)
    n = np.arange(lo, hi, dtype=np.int64)
    pr = np.ones(hi - lo, bool)
    if lo == 1: pr[0] = False
    for p in base:
        if p * p >= hi: break
        s = max(p * p, ((lo + p - 1) // p) * p)
        pr[s - lo::p] = False
    turn, move = (pr, ~pr) if RULE == "a" else (~pr, pr)
    c = cnt + np.cumsum(turn); cnt = int(c[-1])
    h = c & 3
    V = move & ((h == 0) | (h == 2))
    ns = n[V]
    if len(ns) == 0: continue
    ys = y + np.cumsum(np.where(h[V] == 0, ns, -ns)); y = int(ys[-1])
    sg = np.sign(ys)
    nzi = np.nonzero(sg)[0]
    if len(nzi) == 0:
        if pend is None and side != 0: pend = int(ns[0])
        continue
    sig = sg[nzi]
    prev = np.concatenate(([side], sig[:-1]))
    prevpos = np.concatenate(([-1], nzi[:-1]))
    for j in np.nonzero((prev != 0) & (sig != prev))[0]:
        if prevpos[j] >= 0:
            land = int(ns[prevpos[j] + 1])
        else:
            land = pend if pend is not None else int(ns[0])
        cross.append(land); kind.append("J" if land == int(ns[nzi[j]]) else "L")
    # touches: zero runs with the same side before and after
    zeros_between = (nzi - prevpos) > 1
    zeros_between[0] = nzi[0] > 0 or pend is not None
    touches += int(((prev != 0) & (sig == prev) & zeros_between).sum())
    side = int(sig[-1])
    pend = int(ns[nzi[-1] + 1]) if nzi[-1] < len(ns) - 1 else None

cross = np.array(cross, np.int64); kind = np.array(kind)
tag = f"{N:.0e}".replace("+0", "").replace("+", "")
with open(f"xaxis_cross_n90{RULE}_{tag}.txt", "w") as f:
    for v, k in zip(cross, kind): f.write(f"{v} {k}\n")
print(f"N={N} rule={RULE}  crossings={len(cross)} (jumps {np.sum(kind == 'J')}, "
      f"exact landings {np.sum(kind == 'L')})  touches={touches}  [{time.time() - t0:.0f}s]")
for e in range(2, len(str(N))):
    print(f"  <=1e{e}: {np.sum(cross <= 10**e)}")
print("first:", ", ".join(f"{v}{'*' if k == 'L' else ''}" for v, k in zip(cross[:40], kind[:40])))
print("last:", cross[-1] if len(cross) else None)
