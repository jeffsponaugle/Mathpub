"""Prime walk, rule d: start at origin heading up.  Every n = 1, 2, 3, ... moves
n units forward; a prime first turns 90 deg clockwise and then moves.  (This is
the walk of OEIS A371201, which lists its segment lengths.)
So the walk is a chain of straight runs, run k going from prime p_k through
p_{k+1} - 1, in direction k mod 4 (right, down, left, up); n = 1 moves up.
Summits: within a run x is monotone, so x-records and returns to x <= 0 are
decided at run ends.  A summit is the last x-record before the walk next returns
to x <= 0; it is reported as the prime that starts its run, with the run end n
(= next prime - 1) and the record x.
Saves walk_n90d_<N>.npz (every K-th corner, milestones, summits) for plot_n90.py
and summits_d_<N>.txt (prime  run_end_n  x  y).
Usage: walk_turnstep.py N [K]"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
K = int(sys.argv[2]) if len(sys.argv) > 2 else 50
SEG = 10**7
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]

x = y = 0; cnt = 0; last_start = 1
VX, VY, VN = [np.zeros(1, np.int64)], [np.zeros(1, np.int64)], [np.zeros(1, np.int64)]
mil = []; best_d = 0.0; best_dn = 0
best = 0; cand = None; crossed = False; summits = []

def scan(starts, ends, ex, ey):
    """Feed run ends (in order) through the summit logic."""
    global best, cand, crossed
    pm = np.maximum.accumulate(np.concatenate(([best], ex)))[:-1]
    idx = np.nonzero(ex > pm)[0]
    cnp = np.cumsum(ex <= 0)
    for j, i in enumerate(idx):
        went_back = (crossed or cnp[i] > 0) if j == 0 else cnp[i] > cnp[idx[j - 1]]
        if went_back and cand is not None: summits.append(cand)
        cand = (int(starts[i]), int(ends[i]), int(ex[i]), int(ey[i]))
    crossed = (cnp[-1] > cnp[idx[-1]]) if len(idx) else (crossed or cnp[-1] > 0)
    if len(ex): best = max(best, int(ex.max()))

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
    c = cnt + np.cumsum(pr); cnt = int(c[-1])
    h = c & 3
    X = x + np.cumsum(np.where(h == 1, n, np.where(h == 3, -n, 0)))
    Y = y + np.cumsum(np.where(h == 0, n, np.where(h == 2, -n, 0)))
    XP = np.concatenate(([x], X[:-1])); YP = np.concatenate(([y], Y[:-1]))
    ps = n[pr]
    if len(ps):
        # position just before each prime = end of the run started by the previous prime
        starts = np.concatenate(([last_start], ps[:-1])); last_start = int(ps[-1])
        scan(starts, ps - 1, XP[pr], YP[pr])
        keep = (c[pr] % K == 0)
        VX.append(XP[pr][keep]); VY.append(YP[pr][keep]); VN.append(ps[keep] - 1)
    d = np.hypot(X.astype(float), Y.astype(float)); j = int(d.argmax())
    if d[j] > best_d: best_d, best_dn = float(d[j]), int(n[j])
    for e in range(2, 11):
        for m in (10**e, 2 * 10**e, 5 * 10**e):
            if lo <= m < hi: mil.append((m, int(X[m - lo]), int(Y[m - lo])))
    x, y = int(X[-1]), int(Y[-1])
# final (possibly unfinished) run ends at N
scan(np.array([last_start]), np.array([N]), np.array([x]), np.array([y]))
confirmed = crossed
if cand is not None: summits.append(cand)
VX.append(np.array([x])); VY.append(np.array([y])); VN.append(np.array([N]))

tag = f"{N:.0e}".replace("+0", "").replace("+", "")
print(f"N={N} primes={cnt} end=({x}, {y}) dist={np.hypot(x, y):.4e} max={best_d:.4e} at n={best_dn}  "
      f"[{time.time() - t0:.0f}s]")
Sp = np.array([s[0] for s in summits], np.int64)
dec = [int((Sp <= 10**(e + 1)).sum() - (Sp <= 10**e).sum()) for e in range(0, len(str(N)) - 1)]
print(f"summits: {len(summits)} (last {'confirmed' if confirmed else 'still open at N'})  per decade {dec}")
print("  " + ", ".join(str(s[0]) for s in summits))
for m, a, bb in mil: print(f"  {m:>12,}  ({a:.3e}, {bb:.3e})  dist {np.hypot(a, bb):.3e}")
with open(f"summits_d_{tag}.txt", "w") as f:
    for s in summits: f.write("%d %d %d %d\n" % s)
np.savez(f"walk_n90d_{tag}.npz", x=np.concatenate(VX), y=np.concatenate(VY), n=np.concatenate(VN),
         mil=np.array(mil, dtype=np.int64), summits=np.array(summits, dtype=np.int64),
         confirmed=confirmed)
