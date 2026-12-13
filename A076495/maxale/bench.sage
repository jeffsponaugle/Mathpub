# Time sigma_linear_eq.sage on sigma(x) = k*x + c, x <= U (run from ~/maxale/orig or ~/maxale/fixed):
#   ~/miniforge3/envs/sage/bin/sage ../bench.sage NCPU C U K1,K2,...
# e.g. ../bench.sage 24 5 10^24 3
import sys
import time

N_CPU = int(sys.argv[1])
c = ZZ(sys.argv[2])
U = ZZ(sage_eval(sys.argv[3]))
ks = [ZZ(k) for k in sys.argv[4].split(',')]
load('sigma_linear_eq.sage')

for k in ks:
    t0 = time.time()
    r = [x for x in res_solve_sigma_abc(1, k, c, U, refs=False, verbose=0) if x > c]
    print(f'BENCH c={c} k={k} U={sys.argv[3]} ncpu={N_CPU}: {r} ({time.time() - t0:.1f} s)', flush=True)
