# pp/reps.py S E n1 [n2 ...]: all representations of each n as a sum of S distinct E-th powers of primes
# (one meet-in-the-middle pass for all n; output lines `S E n count rep rep ...` as in pp/runs/reps.txt)
import sys, time
from itertools import combinations
S, E = int(sys.argv[1]), int(sys.argv[2])
ns = sorted(map(int, sys.argv[3:]))
N = max(ns)
lim = int(round(N ** (1 / E))) + 2
ps = [p for p in range(2, lim + 1) if all(p % d for d in range(2, int(p ** .5) + 1)) and p ** E < N]
pw = {p: p ** E for p in ps}
a = S // 2
t0 = time.time()
half = {}
for A in combinations(ps, a):
    half.setdefault(sum(pw[p] for p in A), []).append(A)
print(f"# {len(ps)} primes, {len(half)} sums of {a}, {time.time() - t0:.0f}s", flush=True)
reps = {n: set() for n in ns}
for B in combinations(ps, S - a):
    sb = sum(pw[p] for p in B)
    for n in ns:
        for A in half.get(n - sb, ()):
            if A[-1] < B[0]:
                reps[n].add(A + B)
for n in ns:
    r = sorted(reps[n])
    for R in r:
        assert sum(p ** E for p in R) == n and len(set(R)) == S
    print(S, E, n, len(r), " ".join(",".join(map(str, R)) for R in r), flush=True)
print(f"# {time.time() - t0:.0f}s", flush=True)
