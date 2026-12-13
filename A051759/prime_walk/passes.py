"""Rule-d walk (every n moves n units; a prime first turns 90 deg clockwise):
how many times the path passes over each lattice point.  Step n covers the
points from its start (excluded) to its end (included); the start of the walk
is not counted.  a(k) = first step n that passes over a point already passed
k times.

Method (exact for k >= 2): the walk is a chain of straight runs, one per prime
(steps p .. nextprime-1 all go the same way).  A point's pass count is
H + V = (horizontal runs through it) + (vertical runs through it).  Two runs on
the same row or column are rare, so any point passed 3+ times lies on a
same-line overlap of two runs (H >= 2 or V >= 2).  We find every such overlap,
split it into pieces with a constant set of covering runs, and evaluate full
pass lists at (i) every point where a perpendicular run crosses the piece and
(ii) the first non-crossing point each covering run reaches.  The first k-th
pass on a piece happens at one of those points.  k = 1 (first crossing at all)
is not covered by this method; passes_brute.py gives a(1) = 34.
Usage: passes.py N"""
import sys, time
from math import isqrt
from collections import defaultdict
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
SEG = 10**7
t0 = time.time()
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]
chunks = []
for lo in range(1, N + 1, SEG):
    hi = min(lo + SEG, N + 1)
    pr = np.ones(hi - lo, bool)
    if lo == 1: pr[0] = False
    for p in base:
        if p * p >= hi: break
        s = max(p * p, ((lo + p - 1) // p) * p)
        pr[s - lo::p] = False
    chunks.append(np.nonzero(pr)[0].astype(np.int64) + lo)
P = np.concatenate(chunks)

# runs: run 0 is n = 1 (heading up); run k >= 1 starts at P[k-1], heading k mod 4
n0 = np.r_[1, P]; n1 = np.r_[P - 1, N]
K = len(n0); hd = np.arange(K) & 3
L = (n1 - n0 + 1) * (n0 + n1) // 2
UX = np.array([0, 1, 0, -1]); UY = np.array([1, 0, -1, 0])
EX = np.cumsum(L * UX[hd]); EY = np.cumsum(L * UY[hd])
SX = EX - L * UX[hd]; SY = EY - L * UY[hd]
horiz = (hd & 1) == 1
# covered closed interval along the run (start excluded, end included)
LO = np.where(horiz, np.minimum(SX + UX[hd], EX), np.minimum(SY + UY[hd], EY))
HI = np.where(horiz, np.maximum(SX + UX[hd], EX), np.maximum(SY + UY[hd], EY))
FIX = np.where(horiz, SY, SX)                      # row for horizontal, column for vertical
print(f"N={N:,}  runs={K:,}  [{time.time()-t0:.0f}s]")

def by_line(mask):
    idx = np.nonzero(mask)[0]
    o = idx[np.lexsort((LO[idx], FIX[idx]))]
    f = FIX[o]
    cut = np.r_[0, np.nonzero(f[1:] != f[:-1])[0] + 1, len(o)]
    return o, f, cut
Ho, Hf, Hcut = by_line(horiz)
Vo, Vf, Vcut = by_line(~horiz)

def runs_on(o, f, line):
    a = np.searchsorted(f, line, "left"); b = np.searchsorted(f, line, "right")
    return o[a:b]

def pass_time(k, t):
    """Step n of run k that covers moving coordinate t."""
    k = int(k); s = int(SX[k] if horiz[k] else SY[k]); d = abs(int(t) - s); a = int(n0[k])
    # smallest j >= 0 with (j+1)*a + j*(j+1)/2 >= d
    B = 2 * a + 1; C = 2 * a - 2 * d
    j = max(0, (-B + isqrt(B * B - 4 * C)) // 2)
    while (j + 1) * a + j * (j + 1) // 2 < d: j += 1
    while j > 0 and j * a + (j - 1) * j // 2 >= d: j -= 1
    return a + j

def passes_at(x, y):
    """All (time, run) passes over lattice point (x, y), in time order."""
    out = []
    for k in runs_on(Ho, Hf, y):
        if LO[k] <= x <= HI[k]: out.append((pass_time(k, x), int(k)))
    for k in runs_on(Vo, Vf, x):
        if LO[k] <= y <= HI[k]: out.append((pass_time(k, y), int(k)))
    return sorted(out)

best = {}                                         # prior passes k -> (step n, point)
def record(x, y):
    for j, (t, k) in enumerate(passes_at(x, y)):
        if j >= 1 and (j not in best or t < best[j][0]): best[j] = (t, (int(x), int(y)))

n_pieces = 0
for o_, f_, cut, other_o, other_f, is_row in ((Ho, Hf, Hcut, Vo, Vf, True), (Vo, Vf, Vcut, Ho, Ho, False)):
    other_o, other_f = (Vo, Vf) if is_row else (Ho, Hf)
    big = np.nonzero(np.diff(cut) >= 2)[0]
    for g in big:
        grp = o_[cut[g]:cut[g + 1]]; line = int(f_[cut[g]])
        # sweep: pieces where >= 2 runs of this line overlap
        ev = sorted([(int(LO[k]), 0, int(k)) for k in grp] + [(int(HI[k]) + 1, -1, int(k)) for k in grp])
        active = set(); i = 0
        while i < len(ev):
            pos = ev[i][0]
            while i < len(ev) and ev[i][0] == pos:
                _, typ, k = ev[i]
                (active.discard(k) if typ == -1 else active.add(k)); i += 1
            if len(active) >= 2 and i < len(ev):
                a, bnd = pos, ev[i][0] - 1                       # piece [a, bnd] on this line
                n_pieces += 1
                # perpendicular runs crossing this piece
                ca = np.searchsorted(other_f, a, "left"); cb = np.searchsorted(other_f, bnd, "right")
                cross = set()
                for k in other_o[ca:cb]:
                    if LO[k] <= line <= HI[k]: cross.add(int(FIX[k]))
                for c in cross:
                    record(*((c, line) if is_row else (line, c)))
                # first non-crossing point each covering run reaches
                for k in active:
                    fwd = (UX[hd[k]] if is_row else UY[hd[k]]) > 0
                    t = a if fwd else bnd
                    while t in cross and a <= t <= bnd: t += 1 if fwd else -1
                    if a <= t <= bnd: record(*((t, line) if is_row else (line, t)))
print(f"same-line overlap pieces: {n_pieces:,}   [{time.time()-t0:.0f}s]")
print("a(1) = 34 (first crossing at all; from passes_brute.py, not this method)")
for k in sorted(best):
    if k >= 2: print(f"a({k}) = {best[k][0]}   at {best[k][1]}")
