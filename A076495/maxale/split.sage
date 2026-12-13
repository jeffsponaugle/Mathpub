# Slices of sigma(x) = k*x + c, x <= U (see ../slice.sage).  Run from ~/maxale/fixed:
#   ~/miniforge3/envs/sage/bin/sage ../split.sage NCPU JOBFILE
# JOBFILE lines "k c U Q S".  Output: "SOL k x" for each solution c < x <= U of the slice (each one
# checked with sigma), then "JOB k c U Q S seconds".
import sys
import time

N_CPU = int(sys.argv[1])
load('sigma_linear_eq.sage')
load('../slice.sage')

for line in open(sys.argv[2]):
    if not line.strip() or line.startswith('#'):
        continue
    k, c, U, Q, S = map(ZZ, line.split())
    t0 = time.time()
    for x in solve_slice(k, c, U, Q, S):
        print(f'SOL {k} {x}', flush=True)
    print(f'JOB {k} {c} {U} {Q} {S} {time.time() - t0:.1f}', flush=True)
