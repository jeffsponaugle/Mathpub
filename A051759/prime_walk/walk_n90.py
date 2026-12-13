"""Clockwise prime walks with step length n, start at origin heading up.
Each turn is 360/D degrees clockwise (D = 4 -> 90 deg, D = 3 -> 120 deg).
  rule a (default): each prime turns, each non-prime n moves n units.
  rule b (reversed): each non-prime turns, each prime p moves p units.
Segmented sieve to N.  Distance travelled in each of the D directions is kept
as exact int64 totals; coordinates are formed from differences of those totals.
Saves path vertices (position at every K-th prime, plus milestones) to
walk_n<deg>[b]_<N>.npz, e.g. walk_n90_1e9.npz, walk_n90b_1e9.npz, walk_n120b_1e9.npz.
For rule b, also tallies the net turn between consecutive primes, (gap-1) mod D.
Usage: walk_n90.py N [K] [a|b] [D]"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
K = int(sys.argv[2]) if len(sys.argv) > 2 else 50
RULE = sys.argv[3] if len(sys.argv) > 3 else "a"
D = int(sys.argv[4]) if len(sys.argv) > 4 else 4
SEG = 10**7
ang = 2 * np.pi * np.arange(D) / D          # clockwise from up
UX, UY = np.round(np.sin(ang), 15), np.round(np.cos(ang), 15)
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]

S = np.zeros(D, np.int64); cnt = 0; pcnt = 0; lastp = 0
tally = np.zeros(D, np.int64)
VX, VY, VN = [np.zeros(1)], [np.zeros(1)], [np.zeros(1, np.int64)]
mil = []; best = 0.0; best_n = 0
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
    c = cnt + np.cumsum(turn)
    h = c % D
    L = np.where(move, n, 0)
    Sj = [S[j] + np.cumsum(np.where(h == j, L, 0)) for j in range(D)]
    # unit vectors sum to zero, so subtracting the direction-0 total is exact
    # in int64 and leaves only differences (~ distance) to convert to float
    T = [(Sj[j] - Sj[0]).astype(float) for j in range(D)]
    X = sum(UX[j] * T[j] for j in range(1, D)); Y = sum(UY[j] * T[j] for j in range(1, D))
    d = np.hypot(X, Y)
    j = int(d.argmax())
    if d[j] > best: best, best_n = float(d[j]), int(n[j])
    pc = pcnt + np.cumsum(pr)
    keep = pr & (pc % K == 0)
    keep[-1] = True
    VX.append(X[keep]); VY.append(Y[keep]); VN.append(n[keep])
    for e in range(2, 11):
        for m in (10**e, 2 * 10**e, 5 * 10**e):
            if lo <= m < hi: mil.append((m, X[m - lo], Y[m - lo]))
    ps = n[pr]
    if len(ps):
        g = np.diff(np.concatenate(([lastp], ps)) if lastp else ps)
        tally += np.bincount((g - 1) % D, minlength=D)
        lastp = int(ps[-1])
    S = np.array([s_[-1] for s_ in Sj], np.int64); cnt = int(c[-1]); pcnt = int(pc[-1])
x, y = VX[-1][-1], VY[-1][-1]
print(f"N={N} rule={RULE} D={D} turns={cnt} end=({x:.6e}, {y:.6e}) dist={np.hypot(x, y):.4e} "
      f"max={best:.4e} at n={best_n}  [{time.time() - t0:.0f}s]")
if RULE == "b":
    print("  net turn between consecutive primes, (gap-1) mod D quarter/third-turns:",
          {k: int(v) for k, v in enumerate(tally)})
for m, a, bb in mil: print(f"  {m:>12,}  ({a:.3e}, {bb:.3e})  dist {np.hypot(a, bb):.3e}")
np.savez(f"walk_n{360 // D}{'' if RULE == 'a' else 'b'}_{N:.0e}.npz".replace("+0", "").replace("+", ""),
         x=np.concatenate(VX), y=np.concatenate(VY), n=np.concatenate(VN),
         mil=np.array(mil, dtype=float))
