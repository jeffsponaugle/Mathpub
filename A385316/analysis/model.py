#!/usr/bin/env python3
"""Compare exact multiplicity counts c_m per range with the Poisson-mixture model
   E[#n with r(n)=m] = sum over windows W * E_S[exp(-l0 S) (l0 S)^m / m!],  l0 = triples/W."""
import sys, math
sys.path.insert(0, "/Users/jbs/src/math/A385316")
import make_submission as ms
from sing import tables, moments

T = tables(10000); M = moments(T, 16)
wins = {}
for p in ms.MAIN_RUNS:
    wins.update(ms.load_windows("/Users/jbs/src/math/A385316/" + p))
edges = sorted(set([10 ** e for e in range(9, 20)] + [3 * 10 ** e for e in range(9, 19)]))
def binof(lo):
    return max([e for e in edges if e <= lo], default=0)
bins = {}
for (lo, hi), (nt, cnt, mins) in wins.items():
    W = hi - lo; l0 = nt / W
    b = bins.setdefault(binof(lo), {"W": 0, "nt": 0, "obs": [0] * 9, "pred": [0.0] * 9})
    b["W"] += W; b["nt"] += nt
    for i, c in enumerate(cnt[:7]): b["obs"][i + 2] += c
    for m in range(2, 9):
        # E[e^{-l0 S}(l0 S)^m]/m! via series in l0
        s = sum((-l0) ** k / math.factorial(k) * M[m + k] for k in range(0, 16 - m))
        b["pred"][m] += W * l0 ** m * s / math.factorial(m)
tot = {"obs": [0] * 9, "pred": [0.0] * 9}
print(f"{'range':>8} {'covered':>8} {'lambda0':>8} " + " ".join(f"{'c'+str(m)+' obs/pred':>21}" for m in range(2, 7)) + f" {'c7 pred':>9}")
for e in sorted(bins):
    b = bins[e]
    row = f"{e:8.0e} {b['W']:8.2e} {b['nt']/b['W']:8.2e} "
    for m in range(2, 7):
        row += f" {b['obs'][m]:10d}/{b['pred'][m]:10.4g}"
    row += f" {b['pred'][7]:9.3g}"
    print(row)
    for m in range(2, 9):
        tot["obs"][m] += b["obs"][m]; tot["pred"][m] += b["pred"][m]
print("total   ", " ".join(f"c{m}: {tot['obs'][m]}/{tot['pred'][m]:.4g} (x{tot['obs'][m]/tot['pred'][m]:.2f})" for m in range(2, 7)),
      f"c7 pred {tot['pred'][7]:.3g}  c8 pred {tot['pred'][8]:.3g}")
print("moment ratios M_{m+1}/M_m:", " ".join(f"{M[m+1]/M[m]:.1f}" for m in range(1, 10)))
