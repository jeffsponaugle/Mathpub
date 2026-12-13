# Profile one slice of Max's tool serially (one process, no map_reduce), to see where its time goes.
# Run from ~/maxale/fixed:  sage ../prof.sage k c E Q S   (slice x = Q*y <= 10^E, gcd(y, S) = 1)
# Prints the plain serial time and node count, then a cProfile table of a second run.
import sys, time, cProfile, pstats, io

N_CPU = 1
load('sigma_linear_eq.sage')

from sage.sets.recursively_enumerated_set import RecursivelyEnumeratedSet_forest
NODES = [0]


def serial_map_reduce(self, map_function=None, reduce_function=None, reduce_init=None):
    acc = reduce_init
    for t in self:
        NODES[0] += 1
        acc = reduce_function(acc, map_function(t))
    return acc


RecursivelyEnumeratedSet_forest.map_reduce = serial_map_reduce

k, c, E, Q, S = map(ZZ, sys.argv[1:6])
U = 10^E
args = (sigma(Q), k * Q, c, U // Q)
t0 = time.time()
r = res_solve_sigma_abc(*args, refs=False, coprime_to=S, verbose=0)
print(f'plain {time.time() - t0:.2f} s, nodes {NODES[0]}, solutions {r}', flush=True)
NODES[0] = 0
pr = cProfile.Profile()
pr.enable()
r = res_solve_sigma_abc(*args, refs=False, coprime_to=S, verbose=0)
pr.disable()
s = io.StringIO()
pstats.Stats(pr, stream=s).sort_stats('tottime').print_stats(35)
print(s.getvalue())
