# Sanity check of the cluster picture: from Q alone, recover the 6-way cluster of a(6).
# Enumerate triangle factorizations Q = u*v*w (u<=v<=w<u+v), keep those with a=s-2u, b=s-2v, c=s-2w prime, group by s.
import collections
def isprime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, r = n - 1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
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
def clusters(fac, kmin=2):
    Q = 1
    for p, e in fac.items(): Q *= p ** e
    ds = divisors(fac); dset = set(ds)
    by = collections.defaultdict(list); F = 0
    import bisect, math
    for u in ds:
        if u ** 3 > Q: break
        R = Q // u
        r = math.isqrt(R)
        lo = bisect.bisect_left(ds, max(u, r - u // 2 - 1))
        for v in ds[lo:bisect.bisect_right(ds, r)]:
            if R % v: continue
            w = R // v
            if not (u <= v <= w < u + v): continue
            F += 1
            s = u + v + w
            if s % 2 == 0: continue
            a, b, c = s - 2 * u, s - 2 * v, s - 2 * w
            if isprime(a) and isprime(b) and isprime(c):
                by[s].append((c, b, a))
    return Q, F, {s: t for s, t in by.items() if len(t) >= kmin}
fac = {2: 7, 3: 5, 5: 2, 7: 3, 11: 1, 13: 2, 17: 1, 19: 1, 29: 1, 31: 1}
Q, F, cl = clusters(fac)
print("Q =", Q, "divisors", len(divisors(fac)), "triangle factorizations", F)
for s, ts in sorted(cl.items(), key=lambda x: -len(x[1]))[:8]:
    n = s ** 3 - 24 * Q
    print(len(ts), "s =", s, "n =", n, sorted(ts))
