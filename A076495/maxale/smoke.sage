# Smoke test of sigma_linear_eq.sage (run from ~/maxale/orig or ~/maxale/fixed):
#   ~/miniforge3/envs/sage/bin/sage ../smoke.sage
# sigma(x) mod x = c  <=>  sigma(x) = k*x + c with k >= 1 (for x > c).
N_CPU = 4
load('sigma_linear_eq.sage')
import time


def run(c, ks, U):
    t0 = time.time()
    sols = {}
    for k in ks:
        r = [x for x in res_solve_sigma_abc(1, k, c, U, refs=False, verbose=0) if x > c]
        if r:
            sols[k] = r
    print(f'RESULT c={c} k={min(ks)}..{max(ks)} U={U}: {sols}  ({time.time() - t0:.1f} s)', flush=True)


run(898, range(1, 7), 10^15)   # expect {2: [140729946996736]}
run(5, range(1, 8), 10^12)     # expect {}
