# Structure of same-sum groups: for each group of >= KMIN reps sharing s, factor Q = (s^3-n)/24 = uvw
# (u=(q+r)/2 etc.) and report smoothness, divisor count, triangle-factorization count, and how many
# triangle factorizations of Q have that same s (before the primality filter).
import sys, math, random, collections, bisect
import re
def parse(fn):
    out = {}
    for line in open(fn):
        a = line.split()
        if len(a) < 2: continue
        n, m = int(a[0]), int(a[1])
        reps = [tuple(map(int, t)) for t in re.findall(r"\{(\d+),(\d+),(\d+)\}", line)]
        assert len(reps) == m, line
        out[n] = reps
    return out
def isprime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, r = n - 1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def divisors(fac):
    ds = [1]
    for p, e in fac.items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)
def rho(n):
    if n % 2 == 0: return 2
    while True:
        c = random.randrange(1, n); f = lambda x: (x * x + c) % n
        x = y = random.randrange(2, n); d = 1
        while d == 1:
            x = f(x); y = f(f(y)); d = math.gcd(abs(x - y), n)
        if d != n: return d
def factor(n, out=None):
    out = collections.Counter() if out is None else out
    for p in range(2, 1000):
        while n % p == 0: out[p] += 1; n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if isprime(m): out[m] += 1; continue
        d = rho(m); stack += [d, m // d]
    return out
def trifac(Q, ds):
    res = []
    for u in ds:
        if u ** 3 > Q: break
        R = Q // u; r = math.isqrt(R)
        lo = bisect.bisect_left(ds, max(u, r - u // 2 - 1))
        for v in ds[lo:bisect.bisect_right(ds, r)]:
            if R % v: continue
            w = R // v
            if u <= v <= w < u + v: res.append((u, v, w))
    return res
KMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 5
data = {}
for fn in ["/Users/jbs/src/math/A385316/data/reps_cache.txt", "/Users/jbs/src/math/A385316/analysis/reps4.txt"]:
    data.update(parse(fn))
rows = []
for n, reps in sorted(data.items()):
    by = collections.defaultdict(list)
    for t in reps: by[sum(t)].append(t)
    for s, g in by.items():
        if len(g) < KMIN or s % 2 == 0: continue
        Q = (s ** 3 - n) // 24
        assert s ** 3 - n == 24 * Q
        f = factor(Q)
        fac = dict(f); ds = divisors(fac)
        tf = trifac(Q, ds) if len(ds) < 200000 else []
        Ns = sum(1 for t in tf if sum(t) == s)
        nsodd = collections.Counter(sum(t) for t in tf if sum(t) % 2)
        best = max(nsodd.values()) if nsodd else 0
        P = max(f)
        rows.append((n, len(reps), len(g), s, Q, P, len(ds), len(tf), Ns, best))
        fs = "*".join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(f.items()))
        print(f"n={n} r={len(reps)} grp={len(g)} s={s} s/Q^(1/3)={s/Q**(1/3):.4f} Q={fs} P+={P} d={len(ds)} tri={len(tf)} tri@s={Ns} maxtri@any_s={best}")
