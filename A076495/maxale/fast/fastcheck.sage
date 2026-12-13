# Checks of the patched sigma_linear_eq.sage (completion without factoring) against Max's original
# code path, run serially (no map_reduce).  Run from ~/maxale/fast:
#   sage fastcheck.sage slice k c E Q S     one slice, x = Q*y <= 10^E, gcd(y, S) = 1: verify, fast, orig
#   sage fastcheck.sage batch E K C         all x <= 10^E, k = 1..K, c = 1..C: orig vs fast, plus verify
#   sage fastcheck.sage fastonly k c U Q S  one slice with the fast path only (U given in full)
import sys, time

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


def run(k, c, U, Q, S, fast, verify):
    global FAST, VERIFY
    FAST, VERIFY = fast, verify
    for key in FAST_STATS:
        FAST_STATS[key] = 0
    NODES[0] = 0
    t0 = time.time()
    r = res_solve_sigma_abc(sigma(Q), k * Q, c, U // Q, refs=False, coprime_to=S, verbose=0)
    return sorted(Q * y for y in r), time.time() - t0, NODES[0], dict(FAST_STATS)


mode = sys.argv[1]
if mode == 'slice':
    k, c, E, Q, S = map(ZZ, sys.argv[2:7])
    U = 10^E
    for name, f, v in [('verify', True, True), ('fast', True, False), ('orig', False, False)]:
        r, dt, n, st = run(k, c, U, Q, S, f, v)
        print(f'{name:6s} {dt:9.2f} s  nodes {n}  {st}  solutions {r}', flush=True)
elif mode == 'batch':
    E, K, Cmax = map(ZZ, sys.argv[2:5])
    U = 10^E
    bad = 0
    tf = to = 0
    for k in range(1, K + 1):
        for c in range(1, Cmax + 1):
            r0, t0_, n0, _ = run(k, c, U, 1, 1, False, False)
            r1, t1_, n1, st = run(k, c, U, 1, 1, True, False)
            r2, t2_, n2, _ = run(k, c, U, 1, 1, True, True)
            tf += t1_
            to += t0_
            ok = (r0 == r1 == r2 and n0 == n1 == n2)
            bad += not ok
            print(f'k={k} c={c} {"ok " if ok else "BAD"} nodes {n0} sols {len(r0)} orig {t0_:.2f}s fast {t1_:.2f}s {st}'
                  + ('' if ok else f'  orig {r0} fast {r1} verify {r2}'), flush=True)
    print(f'batch 10^{E} k<={K} c<={Cmax}: {bad} mismatches; orig {to:.1f} s, fast {tf:.1f} s', flush=True)
elif mode == 'fastonly':
    k, c, U, Q, S = map(ZZ, sys.argv[2:7])
    r, dt, n, st = run(k, c, U, Q, S, True, False)
    print(f'fast {dt:9.2f} s  nodes {n}  {st}  solutions {r}', flush=True)
elif mode == 'jobs':
    # sage fastcheck.sage jobs FILE orig|fast : per job "SOL k x" lines, then "JOB k c U Q S seconds nodes N"
    fast = sys.argv[3] == 'fast'
    for line in open(sys.argv[2]):
        if not line.strip() or line.startswith('#'):
            continue
        k, c, Us, Q, S = line.split()
        k, c, Q, S = ZZ(k), ZZ(c), ZZ(Q), ZZ(S)
        U = 10^ZZ(Us[3:]) if Us.startswith('10^') else ZZ(Us)
        V = U // Q
        t0 = time.time()
        if V <= 10^4:
            ys = [y for y in srange(1, V + 1) if gcd(y, S) == 1 and sigma(Q * y) == k * Q * y + c]
            n = 0
        else:
            ys, dt, n, st = run(k, c, U, Q, S, fast, False)
            ys = [x // Q for x in ys]
        xs = sorted(set(Q * y for y in ys if gcd(y, S) == 1 and Q * y > c))
        for x in xs:
            assert x <= U and sigma(x) == k * x + c
            print(f'SOL {k} {x}', flush=True)
        print(f'JOB {k} {c} {Us} {Q} {S} {time.time() - t0:.2f} nodes {n}', flush=True)
