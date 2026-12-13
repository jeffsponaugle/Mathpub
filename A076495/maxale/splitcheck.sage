# Check the slices of ../slice.sage against brute force and against unsplit runs of the tool.
# Run from ~/maxale/fixed:   ~/miniforge3/envs/sage/bin/sage ../splitcheck.sage
# Last line: "CHECK finished: N mismatches (T s)".
# The values of c avoid c = sigma(m) with m multiperfect (1, 12, 56, 360, 992, 2016, ...), whose
# infinite families m*p the tool skips by design (with a WARNING) while brute force counts them.
import time

N_CPU = 1
load('sigma_linear_eq.sage')
load('../slice.sage')


def unsplit(k, c, U):
    return sorted(set(x for x in res_solve_sigma_abc(1, k, c, U, refs=False, verbose=0) if x > c))


def split(k, c, U, S):
    return sorted(set(x for Q in s_prefixes(S, U) for x in solve_slice(k, c, U, Q, S)))


def brute(c, U):
    '''{k: [x]} for all c < x <= U with sigma(x) = k*x + c, from a divisor-sum sieve.'''
    c, U = int(c), int(U)
    s = [int(0)] * (U + 1)
    for d in range(1, U + 1):
        for m in range(d, U + 1, d):
            s[m] += d
    out = {}
    for x in range(c + 1, U + 1):
        if (s[x] - c) % x == 0:
            out.setdefault((s[x] - c) // x, []).append(ZZ(x))
    return out


bad = 0
t00 = time.time()


def report(label, sets):
    global bad
    vals = list(sets.values())
    ok = all(v == vals[0] for v in vals)
    bad += not ok
    print(f'CHECK {label}: ' + ', '.join(f'{name} {len(v)}' for name, v in sets.items()) + (' OK' if ok else ' MISMATCH'), flush=True)
    if not ok:
        for name, v in sets.items():
            print(f'   {name}: {v[:12]}', flush=True)


UB = 10^6
for c in (2, 3, 24, 120, 2518):
    bf = brute(c, UB)
    assert all(1 <= k <= 7 for k in bf), sorted(bf)
    for k in range(1, 8):
        report(f'c={c} k={k} U={UB}', {'brute': bf.get(k, []), 'unsplit': unsplit(k, c, UB),
                                        'S=2': split(k, c, UB, 2), 'S=6': split(k, c, UB, 6)})

for U, S, cs, ks in ((10^12, 2, (2, 3, 24, 120, 2518), range(1, 8)),
                     (10^15, 2, (898,), range(1, 7)),
                     (10^10, 6, (24, 120, 2518), range(1, 5))):
    for c in cs:
        for k in ks:
            report(f'c={c} k={k} U={U}', {'unsplit': unsplit(k, c, U), f'S={S}': split(k, c, U, S)})

print(f'CHECK finished: {bad} mismatches ({time.time() - t00:.0f} s)', flush=True)
