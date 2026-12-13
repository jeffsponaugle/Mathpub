"""Compare how sparse various record-type sequences are for the reversed 90-deg
clockwise step-p prime walk (each non-prime turns 90 deg clockwise, each prime p
moves p units; start at origin heading up).  All measures except 'euclid' and
'normalized' are exact integer computations.
  x          new max of x                                  (current sequence)
  cheb       new max of max(|x|, |y|): walk leaves its largest square so far
  euclid     new max of x^2 + y^2                          (float compare)
  minxy      new max of min(x, y): pushes out the first-quadrant corner
  summit     last x-record before the walk next crosses to x <= 0
             (one term per record-setting excursion to the right)
  wind+      new max of winding number around the origin, in quarter turns
             counterclockwise (counted exactly from signed axis crossings)
  wind-      same, clockwise
  normalized new max of x / p^1.5 with x > 0                 (float compare)
Usage: explore_measures.py N"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
SEG = 10**7
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]

names = ["x", "cheb", "euclid", "minxy", "wind+", "wind-", "normalized"]
best = {k: -np.inf for k in names}; best["x"] = 0; best["cheb"] = 0; best["euclid"] = 0.0
best["minxy"] = 0; best["wind+"] = 0; best["wind-"] = 0; best["normalized"] = 0.0
rec = {k: [] for k in names + ["summit"]}
cnt = 0; x0 = y0 = 0; W0 = 0; axis_zero = 0
cand = None; crossed = False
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
    c = cnt + np.cumsum(~pr); cnt = int(c[-1])
    P = n[pr]; h = c[pr] & 3
    if len(P) == 0: continue
    dx = np.where(h == 1, P, np.where(h == 3, -P, 0)); dy = np.where(h == 0, P, np.where(h == 2, -P, 0))
    X = x0 + np.cumsum(dx); Y = y0 + np.cumsum(dy)
    PX = np.concatenate(([x0], X[:-1])); PY = np.concatenate(([y0], Y[:-1]))
    # exact winding in quarter turns: a horizontal step changing sign(x) crosses the
    # y-axis, CCW if it moves left above the axis or right below it; similarly vertical
    sx, spx, sy, spy = np.sign(X), np.sign(PX), np.sign(Y), np.sign(PY)
    hcross = (dx != 0) & (sx * spx < 0); vcross = (dy != 0) & (sy * spy < 0)
    dW = np.zeros(len(P), np.int64)
    dW[hcross] = np.where(Y[hcross] > 0, -sx[hcross], sx[hcross])
    dW[vcross] = np.where(X[vcross] > 0, sy[vcross], -sy[vcross])
    axis_zero += int(((dx != 0) & (sx == 0) & (spx != 0)).sum() + ((dy != 0) & (sy == 0) & (spy != 0)).sum())
    W = W0 + np.cumsum(dW)
    vals = {"x": X, "cheb": np.maximum(np.abs(X), np.abs(Y)),
            "euclid": X.astype(float)**2 + Y.astype(float)**2, "minxy": np.minimum(X, Y),
            "wind+": W, "wind-": -W,
            "normalized": np.where(X > 0, X / P.astype(float)**1.5, 0.0)}
    for k, v in vals.items():
        pm = np.maximum.accumulate(np.concatenate(([best[k]], v)))[:-1]
        idx = np.nonzero(v > pm)[0]
        rec[k].extend(zip(P[idx].tolist(), v[idx].tolist()))
        best[k] = max(best[k], v.max())
        if k == "x": xr = idx
    # summits: last x-record before x next becomes <= 0
    cnp = np.cumsum(X <= 0)
    for j, i in enumerate(xr):
        went_back = (crossed or cnp[i] > 0) if j == 0 else cnp[i] > cnp[xr[j - 1]]
        if went_back and cand is not None: rec["summit"].append(cand)
        cand = (int(P[i]), int(X[i]))
    crossed = (cnp[-1] > cnp[xr[-1]]) if len(xr) else (crossed or cnp[-1] > 0)
    x0, y0, W0 = int(X[-1]), int(Y[-1]), int(W[-1])
if cand is not None: rec["summit"].append(cand)  # current (still open) excursion
print(f"N={N}  end=({x0}, {y0})  winding={W0} quarter turns  exact axis landings={axis_zero}  [{time.time() - t0:.0f}s]")
for k in ["x", "cheb", "euclid", "minxy", "summit", "wind+", "wind-", "normalized"]:
    R = rec[k]; Pk = np.array([p for p, _ in R], np.int64)
    dec = [int((Pk <= 10**(e + 1)).sum() - (Pk <= 10**e).sum()) for e in range(0, len(str(N)) - 1)]
    print(f"{k:>10}: {len(R):>6} terms   per decade {dec}")
    print(f"{'':>12}{', '.join(str(p) for p, _ in R[:24])}")
    if k in ("wind+", "wind-", "summit", "normalized", "minxy"):
        np.savetxt(f"explore_{k.replace('+', 'p').replace('-', 'm')}_1e{len(str(N)) - 1}.txt",
                   np.array(R, dtype=float), fmt="%.0f" if k != "normalized" else "%.6g")
