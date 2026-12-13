"""Rates of same-sum clusters per e-fold of N.  k(n) = size of the largest group of representations of n
sharing p+q+r.  Exact for r >= 5 (all values), sampled for r = 4 (three ranges) and r = 2,3 (at 1e17)."""
import sys, math, collections, json, os
sys.path.insert(0, "/Users/jbs/src/math/A385316")
import make_submission as ms
from classify import parse, part
B = [1e16, 3e16, 1e17, 3e17, 1e18, 3e18, 1e19]
def bin_of(n):
    for i in range(len(B) - 1):
        if B[i] <= n < B[i + 1]: return i
    return None
cache = "/Users/jbs/src/math/A385316/analysis/bins.json"
if os.path.exists(cache):
    cov, cm = json.load(open(cache))
else:
    wins = {}
    for p in ms.MAIN_RUNS: wins.update(ms.load_windows("/Users/jbs/src/math/A385316/" + p))
    cov = [0] * 6; cm = [[0] * 8 for _ in range(6)]
    for (lo, hi), (nt, cnt, mins) in wins.items():
        b = bin_of(lo)
        if b is None: continue
        cov[b] += hi - lo
        for i, c in enumerate(cnt[:6]): cm[b][i + 2] += c
    json.dump([cov, cm], open(cache, "w"))
efold = [cov[b] / ((B[b + 1] - B[b]) / math.log(B[b + 1] / B[b])) for b in range(6)]   # covered e-folds (approx)
efold = [math.log(B[b + 1] / B[b]) * cov[b] / (B[b + 1] - B[b]) for b in range(6)]
reps = {}
for fn in ("/Users/jbs/src/math/A385316/data/reps_cache.txt", "/Users/jbs/src/math/A385316/analysis/reps4.txt", "/Users/jbs/src/math/A385316/analysis/reps23.txt"): reps.update(parse(fn))
# partition fractions for r=4 by sample range -> bins
def frac(m, lo, hi):
    c = collections.Counter(part(r) for n, r in reps.items() if len(r) == m and lo <= n < hi)
    t = sum(c.values()); return {p: v / t for p, v in c.items()}, t
f4 = {0: frac(4, 3e16, 3e17), 1: frac(4, 3e16, 3e17), 2: frac(4, 3e16, 3e17), 3: frac(4, 6e17, 1e18),
      4: frac(4, 2e18, 3e18), 5: frac(4, 2e18, 3e18)}
K = [[0.0] * 8 for _ in range(6)]      # K[b][k] = # n with largest cluster exactly k
for b in range(6):
    fr, t = f4[b]
    for p, v in fr.items(): K[b][p[0]] += cm[b][4] * v
for n, r in reps.items():
    if len(r) >= 5:
        b = bin_of(n)
        if b is not None: K[b][part(r)[0]] += 1
print(f"{'bin':>16} {'e-folds':>7} {'c4':>7} {'c5':>4} {'c6':>3} | per e-fold: " + " ".join(f"{'K>='+str(k):>9}" for k in (4, 5, 6)) + "  (n with a same-sum group of size >= k)")
tot = [0.0] * 8; te = 0
for b in range(6):
    ge = [sum(K[b][j] for j in range(k, 8)) for k in range(8)]
    print(f"[{B[b]:.0e},{B[b+1]:.0e}) {efold[b]:7.2f} {cm[b][4]:7d} {cm[b][5]:4d} {cm[b][6]:3d} | " + " ".join(f"{ge[k]/efold[b]:9.2f}" for k in (4, 5, 6)) + f"   (counts {ge[4]:.0f} {ge[5]:.0f} {ge[6]:.0f}; r=4 sample {f4[b][1]})")
    for k in range(8): tot[k] += ge[k]
    te += efold[b]
print(f"all bins: {te:.2f} e-folds; K>=4 {tot[4]:.0f}, K>=5 {tot[5]:.0f}, K>=6 {tot[6]:.0f};  ratios K5/K4 = {tot[5]/tot[4]:.4f}, K6/K5 = {tot[6]/tot[5]:.4f}")
for m in (2, 3):
    fr, t = frac(m, 1e17, 1.001e17)
    print(f"r={m} at 1e17 (sample {t}):", {"+".join(map(str, p)): round(v, 4) for p, v in sorted(fr.items(), key=lambda x: -x[1])})
fr, t = frac(4, 1e17, 3e17)
