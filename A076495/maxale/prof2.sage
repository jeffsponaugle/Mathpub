# Log every Case II factorization in Max's tool (serial run of one slice): the sizes of C, A, a, the
# range of the smaller prime p that a divisor d = A*p + B of C could give, and the time to factor C.
# Run from ~/maxale/fixed:  sage ../prof2.sage k c E Q S > log
import sys, time

N_CPU = 1
load('sigma_linear_eq.sage')

from sage.sets.recursively_enumerated_set import RecursivelyEnumeratedSet_forest


def serial_map_reduce(self, map_function=None, reduce_function=None, reduce_init=None):
    acc = reduce_init
    for t in self:
        acc = reduce_function(acc, map_function(t))
    return acc


RecursivelyEnumeratedSet_forest.map_reduce = serial_map_reduce
_divisors = divisors
LOG = []


def divisors(n):
    f = sys._getframe(1).f_locals
    t0 = time.time()
    ds = _divisors(n)
    dt = time.time() - t0
    A, B, C, mp, UM, a = f['A'], f['B'], f['C'], f['min_prime'], f['UM'], f['a']
    plo = max(mp, (-B) // A + 1)                 # A*p + B > 0
    phi = (C.isqrt() - B) // A                   # A*p + B <= sqrt(C)
    fac = factor(C)
    big = max(p for p, _ in fac)
    print(f'II C {C.ndigits()} A {A.ndigits()} a {a.ndigits()} UM {UM.ndigits()} mp {mp} plo {plo} phi {phi} '
          f'span {max(0, phi - plo + 1)} lenstra {int(A^3 > C)} nfac {len(fac)} big {big.ndigits()} t {dt:.4f}', flush=True)
    return ds


k, c, E, Q, S = map(ZZ, sys.argv[1:6])
U = 10^E
t0 = time.time()
r = res_solve_sigma_abc(sigma(Q), k * Q, c, U // Q, refs=False, coprime_to=S, verbose=0)
print(f'total {time.time() - t0:.2f} s, solutions {r}', flush=True)
