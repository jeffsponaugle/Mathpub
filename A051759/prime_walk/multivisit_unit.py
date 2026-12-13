"""Original unit-step prime walk: start at origin heading up; each prime turns
90 deg clockwise (no move), each non-prime n steps 1 unit.  A flag is planted
where each step lands (the start is not flagged).  a(k) = first step n that
lands on a spot already flagged k times (i.e. the (k+1)-th visit to a spot).
Usage: multivisit_unit.py N"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
t0 = time.time()
sv = np.ones(N + 1, bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
h = (np.cumsum(sv) & 3).astype(np.int8)
mv = ~sv; mv[0] = False
X = np.cumsum(np.where(mv & (h == 1), 1, np.where(mv & (h == 3), -1, 0)).astype(np.int32))
Y = np.cumsum(np.where(mv & (h == 0), 1, np.where(mv & (h == 2), -1, 0)).astype(np.int32))
steps = np.nonzero(mv)[0]                              # the n that move
key = (X[steps].astype(np.int64) << 32) + (Y[steps].astype(np.int64) + (1 << 31))
o = np.argsort(key, kind="stable")                     # equal spots stay in n order
ks = key[o]
start = np.r_[True, ks[1:] != ks[:-1]]
grp = np.cumsum(start) - 1
first_idx = np.nonzero(start)[0]
prior = np.arange(len(ks)) - first_idx[grp]           # flags already on this spot
nn = steps[o]
kmax = int(prior.max())
a = [int(nn[prior == k].min()) for k in range(1, kmax + 1)]
print(f"N={N}  steps={len(steps)}  distinct spots={len(first_idx)}  max visits to one spot={kmax + 1}  [{time.time()-t0:.0f}s]")
for k, v in enumerate(a, 1):
    s = steps[np.nonzero(steps == v)[0][0]]
    print(f"  a({k}) = {v}   spot ({X[v]}, {Y[v]})")
