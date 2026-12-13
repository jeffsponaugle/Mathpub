"""Combine sampling runs into an estimate of A027567(7).

Input lines come from `e2` / `e3` (RESULT ...) and `e2 <draws> <seed> bal` (BAL ...).
Estimate = 7^24 * P(pattern is balanced) * mean(lifts per balanced pattern) / 8.
"""
import math
import sys

path = sys.argv[1] if len(sys.argv) > 1 else "results/sampling_runs.txt"
bal_draws = bal_hits = 0          # dedicated balance runs
run_draws = run_hits = 0          # draws made inside the lift runs
patterns = x0 = x1 = squares = 0
sumsq = 0.0
for line in open(path):
    f = line.split()
    if not f:
        continue
    if f[0] == "BAL":
        bal_draws += int(f[4])
        bal_hits += int(f[6])
    elif f[0] == "RESULT":
        d = dict(zip(f[1::2], f[2::2]))
        run_draws += int(d["draws"])
        run_hits += int(d["balanced"])
        patterns += int(d["balanced"])
        x0 += int(d["sum_x0"])
        x1 += int(d["sum_x1"])
        squares += int(d["sum_sol"])
        sumsq += float(d["sumsq_sol"])

if bal_draws:
    p, hits = bal_hits / bal_draws, bal_hits
else:                              # fall back to the (slightly biased) lift-run draws
    p, hits = run_hits / run_draws, run_hits
mean = squares / patterns
var = sumsq / patterns - mean * mean
se = math.sqrt(var / patterns)
total = 7 ** 24 * p * mean
rel = math.sqrt(1 / hits + (se / mean) ** 2)

print(f"balance probability      {p:.5e}  (+- {100 / math.sqrt(hits):.2f}%, {hits} hits)")
print(f"patterns lifted          {patterns}")
print(f"  parity patterns each   {x0 / patterns:.1f}")
print(f"  mod-4 patterns each    {x1 / patterns:.0f}")
print(f"  squares each           {mean:.3f} +- {se:.3f}  (sd {math.sqrt(var):.2f})")
print(f"balanced patterns        {7 ** 24 * p:.4e}  ({7 ** 24 * p / 4704:.3e} up to symmetry)")
print(f"all squares              {total:.4e}  (+- {100 * rel:.2f}%)")
print(f"A027567(7) estimate      {total / 8:.4e} +- {total / 8 * rel:.1e}")
print(f"classes under the group  {total / 2352:.3e}")
