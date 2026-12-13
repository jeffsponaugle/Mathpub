"""Record highs of the reversed 90-deg clockwise step-p prime walk (rule b of
walk_n90.py): start at origin heading up; each non-prime turns 90 deg clockwise,
each prime p moves p units.  Only primes move, so every record is set by a prime.
A record in x is a prime whose step makes x larger than at every earlier point
(the start counts as x = 0, so every record is positive); likewise for y.
Writes records90_x_<N>.txt and records90_y_<N>.txt:  prime  value
Usage: records90.py N"""
import sys, time
import numpy as np

N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**9
SEG = 10**7
r = int(N**0.5) + 1
b = np.ones(r + 1, bool); b[:2] = False
for i in range(2, int(r**0.5) + 1):
    if b[i]: b[i*i::i] = False
base = np.nonzero(b)[0]

cnt = 0
pos = {"x": 0, "y": 0}; best = {"x": 0, "y": 0}; rec = {"x": [], "y": []}
# heading 1 = +x, 3 = -x, 0 = +y, 2 = -y
AX = {"x": (1, 3), "y": (0, 2)}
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
    h = c & 3
    for a, (plus, minus) in AX.items():
        V = pr & ((h == plus) | (h == minus))
        ps = n[V]
        if len(ps) == 0: continue
        v = pos[a] + np.cumsum(np.where(h[V] == plus, ps, -ps)); pos[a] = int(v[-1])
        prev_max = np.maximum.accumulate(np.concatenate(([best[a]], v)))[:-1]
        k = np.nonzero(v > prev_max)[0]
        rec[a].extend(zip(ps[k].tolist(), v[k].tolist()))
        best[a] = max(best[a], int(v.max()))
tag = f"{N:.0e}".replace("+0", "").replace("+", "")
print(f"N={N}  [{time.time() - t0:.0f}s]")
for a in "xy":
    R = rec[a]
    with open(f"records90_{a}_{tag}.txt", "w") as f:
        for p, v in R: f.write(f"{p} {v}\n")
    P = np.array([p for p, _ in R], np.int64)
    print(f"{a}: {len(R)} records, highest {a} = {R[-1][1]:,} at p = {R[-1][0]:,}")
    print("   per decade:", [int(((P > 10**e) & (P <= 10**(e + 1))).sum()) if e else int((P <= 10).sum())
                            for e in range(0, len(str(N)) - 1)])
    print("   first:", ", ".join(str(p) for p, _ in R[:45]))
