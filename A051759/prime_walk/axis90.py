"""Clockwise 90-deg prime walk: start at origin heading up; each prime turns
90 deg clockwise (up -> right -> down -> left), each non-prime steps 1 unit.
Horizontal-axis (y = 0) events.  y only changes on up/down steps, and the walk
can also run along the axis for a while, so an "event" is the non-prime n at
which the walk ARRIVES on y = 0 from y != 0.  It is a crossing if the next
nonzero y has the opposite sign, otherwise a touch.
Outputs xaxis_arrivals_<N>.txt and xaxis_crossings_<N>.txt."""
import sys
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
sv = np.ones(N + 1, dtype=bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
h = (np.cumsum(sv) % 4).astype(np.int8)          # heading during step n
dy = np.where(h == 0, 1, np.where(h == 2, -1, 0)).astype(np.int8)
dy[sv] = 0; dy[0] = 0
y = np.cumsum(dy, dtype=np.int64)
arr = np.nonzero((y == 0) & (dy != 0))[0]          # landed on axis by a vertical step
nz = np.nonzero(y != 0)[0]
j = np.searchsorted(nz, arr, side='right')
ok = j < len(nz)
before = np.sign(y[arr - 1]); after = np.zeros_like(before)
after[ok] = np.sign(y[nz[j[ok]]])
cross = arr[ok & (before != after)]
tag = f"{N:.0e}".replace("+0", "").replace("+", "")
np.savetxt(f"xaxis_arrivals_{tag}.txt", arr, fmt="%d")
np.savetxt(f"xaxis_crossings_{tag}.txt", cross, fmt="%d")
print(f"N={N}  n with y=0: {int((y==0).sum())}  arrivals={len(arr)}  crossings={len(cross)}")
for e in range(2, len(str(N))):
    print(f"  <=1e{e}: arrivals {np.sum(arr <= 10**e)}, crossings {np.sum(cross <= 10**e)}")
print("arrivals:", ", ".join(map(str, arr[:50])))
print("crossings:", ", ".join(map(str, cross[:50])))
