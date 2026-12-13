# Check sigma_linear_eq.sage against known values a(n) of A076495 (run from ~/maxale/fixed):
#   ~/miniforge3/envs/sage/bin/sage ../validate.sage NCPU FILE     (FILE: lines "n a(n)")
# For each n: the least x > n with sigma(x) = k*x + n, k = 1..8, x <= a(n), must be a(n).
# (k <= 8 is plenty: sigma(x)/x < 8 for x < 1.9*10^42, the least 8-abundant number, A023199.)
# The tool skips the infinite families n = sigma(m), m multiperfect (1, 12, 56, 360, 992, 2016, ...)
# by design, so n whose least solution is a family member show up as MISMATCH.
import sys
import time

N_CPU = int(sys.argv[1])
load('sigma_linear_eq.sage')

for line in open(sys.argv[2]):
    n, an = map(ZZ, line.split())
    t0 = time.time()
    best, kbest = None, None
    try:
        for k in range(1, 9):
            r = [x for x in res_solve_sigma_abc(1, k, n, an, refs=False, verbose=0) if x > n]
            if r and (best is None or min(r) < best):
                best, kbest = min(r), k
        status = "OK" if best == an else "MISMATCH"
    except Exception as e:
        status = f"ERROR {type(e).__name__}: {e}"
    print(f'VAL {n} {an} {best} {kbest} {time.time() - t0:.1f} {status}', flush=True)
