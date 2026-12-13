"""Rule-d walk (every n moves n units; a prime turns 90 deg clockwise first).
Brute force: enumerate every lattice point each step passes over (its start
excluded, its end included), count passes per point in time order.
a(k) = first step n that passes over a point already passed k times.
Feasible only while sum(n) ~ N^2/2 points fit in memory.
Usage: passes_brute.py N"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**4
t0 = time.time()
sv = np.ones(N + 1, bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
n = np.arange(1, N + 1, dtype=np.int64)
h = np.cumsum(sv)[1:] & 3
ux = np.array([0, 1, 0, -1])[h]; uy = np.array([1, 0, -1, 0])[h]
X = np.cumsum(ux * n); Y = np.cumsum(uy * n)
sx = X - ux * n; sy = Y - uy * n                      # start of each step
rep = np.repeat(np.arange(N), n)                      # step index of each covered point
i = np.arange(len(rep)) - np.repeat(np.cumsum(n) - n, n) + 1   # 1..n within the step
px = sx[rep] + ux[rep] * i; py = sy[rep] + uy[rep] * i
key = (px << 32) + (py + (1 << 31))
o = np.argsort(key, kind="stable"); ks = key[o]
start = np.r_[True, ks[1:] != ks[:-1]]
prior = np.arange(len(ks)) - np.nonzero(start)[0][np.cumsum(start) - 1]
stepn = n[rep[o]]
kmax = int(prior.max())
print(f"N={N}  points passed over={len(ks):,}  distinct={int(start.sum()):,}  max passes={kmax + 1}  [{time.time()-t0:.0f}s]")
for k in range(1, kmax + 1):
    j = np.nonzero(prior == k)[0]; jj = j[np.argmin(stepn[j])]
    q = o[jj]
    print(f"  a({k}) = {int(stepn[jj])}   at ({int(px[q])}, {int(py[q])})")
