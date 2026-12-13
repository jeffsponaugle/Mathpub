"""Alternating +/-90 deg prime walk: heading starts up; at the k-th prime
(k = 0, 1, 2, ...) turn left if k even, right if k odd; non-primes step 1.
D(n) = (#up steps) - (#left steps) after processing n.  D changes only at
non-primes (by +/-1), so D(n) = 0 can first occur only at a non-prime n.
Outputs:
  zeros_<N>.txt     every non-prime n with D(n) = 0           (touches + crossings)
  crossings_<N>.txt those zeros where the sign of D before and after differs"""
import sys
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
sv = np.ones(N + 1, dtype=bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
k = np.cumsum(sv)                       # primes <= n
# step direction at non-prime n: up if no primes yet or last prime index odd -> k even
sgn = np.where(k % 2 == 0, 1, -1).astype(np.int8)
step = np.where(sv, 0, sgn); step[0] = 0
D = np.cumsum(step, dtype=np.int64)
z = np.nonzero((D == 0) & ~sv)[0]; z = z[z > 0]
# sign before: D at z-1 (nonzero); sign after: next nonzero D after z
nz = np.nonzero(D != 0)[0]
after_idx = np.searchsorted(nz, z, side='right')
ok = after_idx < len(nz)
before = np.sign(D[z - 1]); after = np.zeros_like(before)
after[ok] = np.sign(D[nz[after_idx[ok]]])
cross = z[ok & (before != after)]
tag = f"{N:.0e}".replace("+0", "").replace("+", "")
np.savetxt(f"zeros_{tag}.txt", z, fmt="%d")
np.savetxt(f"crossings_{tag}.txt", cross, fmt="%d")
print(f"N={N} zeros={len(z)} crossings={len(cross)}")
for e in range(1, len(str(N))):
    print(f"  <=1e{e}: zeros {np.sum(z <= 10**e)}, crossings {np.sum(cross <= 10**e)}")
print("zeros:", ", ".join(map(str, z[:60])))
print("crossings:", ", ".join(map(str, cross[:60])))
