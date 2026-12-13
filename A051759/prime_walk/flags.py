"""Flags on the rule-d prime walk (walk_turnstep.py): start at origin heading up;
every n moves n units, a prime first turns 90 deg clockwise.  A flag is planted
where each step n lands.  Output: every n whose landing point already has a flag
(from some step m < n), with the earliest such m.

Because each step's length is n itself, step n lands on step m's flag exactly
when the steps m+1..n sum to the zero vector, which depends only on where the
primes fall in that window (relative to m), not on m or on the walk's history.

Detection: block-wise sort of landing points (64-bit hash key, verified
exactly), blocks of SEG steps overlapping by W, so every revisit with
n - m <= W is found (and longer ones within a block).
Writes flags_<N>.txt:  n  m  x  y
Usage: flags.py N [W]"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
W = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10**5
SEG = 10**7
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]
MUL = np.uint64(0x9E3779B97F4A7C15)

x = y = 0; cnt = 0
tailN = np.zeros(0, np.int64); tailX = tailN.copy(); tailY = tailN.copy()
found = {}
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
    x, y = int(X[-1]), int(Y[-1])
    AN = np.concatenate((tailN, n)); AX = np.concatenate((tailX, X)); AY = np.concatenate((tailY, Y))
    key = AX.astype(np.uint64) * MUL + AY.astype(np.uint64)
    o = np.argsort(key, kind="stable")              # stable: equal points stay in n order
    ko, xo, yo, no = key[o], AX[o], AY[o], AN[o]
    eq = np.nonzero((ko[1:] == ko[:-1]) & (xo[1:] == xo[:-1]) & (yo[1:] == yo[:-1]))[0]
    for i in eq:
        later = int(no[i + 1])
        if later < lo: continue                     # pair entirely inside the overlap: seen last block
        j = i
        while j > 0 and xo[j - 1] == xo[i] and yo[j - 1] == yo[i]: j -= 1
        found.setdefault(later, (int(no[j]), int(xo[i]), int(yo[i])))
    tailN, tailX, tailY = AN[-W:], AX[-W:], AY[-W:]

hits = sorted(found)
tag = f"{N:.0e}".replace("+0", "").replace("+", "")
with open(f"flags_{tag}.txt", "w") as f:
    for k in hits: f.write("%d %d %d %d\n" % ((k,) + found[k]))
lags = np.array([k - found[k][0] for k in hits])
print(f"N={N} W={W}  revisits={len(hits)}  max lag={lags.max() if len(lags) else None}  [{time.time() - t0:.0f}s]")
H = np.array(hits)
print("  per decade:", [int(((H > 10**e) & (H <= 10**(e + 1))).sum()) for e in range(0, len(str(N)) - 1)])
vals, cts = np.unique(lags, return_counts=True)
print("  lags:", dict(zip(vals.tolist(), cts.tolist())))
print("  first:", ", ".join(map(str, hits[:30])))
