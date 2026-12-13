"""Prime-angle walk: start at origin heading 0 deg (up). For n = 1, 2, 3, ...:
non-prime n -> step 1 unit forward; prime p -> turn p degrees clockwise, no step.
Record primes: primes p whose position is strictly farther from the origin
than the position at every earlier prime (equivalently, than every earlier
point of the path, since distance along a straight run peaks at an endpoint)."""
import sys
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
sv = np.ones(N + 2, dtype=bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
p = np.nonzero(sv[:N + 1])[0]
# heading in effect *after* turning at p_k
H = np.cumsum(p % 360) % 360
# run of composites after p_k up to next prime (or N)
nxt = np.append(p[1:], N + 1)
run = nxt - p - 1
ang = np.radians(H)
dx = run * np.sin(ang); dy = run * np.cos(ang)
# position at p_k = (0,1) from n=1, plus all runs after earlier primes
X = np.concatenate(([0.0], np.cumsum(dx)[:-1]))
Y = np.concatenate(([1.0], 1.0 + np.cumsum(dy)[:-1]))
D = np.hypot(X, Y)
best = -1.0; rec = []; margin = np.inf
for k in range(len(p)):
    if D[k] > best + 1e-9:
        if best >= 0: margin = min(margin, D[k] - best)
        best = D[k]; rec.append((int(p[k]), float(D[k]), float(X[k]), float(Y[k])))
print(f"# N={N}  primes={len(p)}  records={len(rec)}  min record margin={margin:.3e}", file=sys.stderr)
for q, d, x, y in rec:
    print(q, f"{d:.6f}", f"{x:.3f}", f"{y:.3f}")
