#!/usr/bin/env python3
"""
verify_lucy.py -- independent check of S_k(X) = sum_{primes p <= X} p^k (k = 1, 2, 3)
and pi(X), for confirming terms of A174106 (k=1), A174862 (k=2), A330308 (k=3).

Shares no code with a330308.c.  Lucy-Hedgehog recursion over the values v = X // i,
vectorised with numpy:

    S(v) <- S(v) - p^k * (S(v // p) - S(p - 1))     for each prime p <= sqrt(X), v >= p^2

Numpy fancy-index assignment evaluates the right-hand side before writing, so every
update reads the values from the previous prime, as the recursion requires.  Sums
are kept mod 2^64 (wrapping uint64) and mod 5^17 (products split into 20-bit
halves so that nothing exceeds 2^61), then combined by CRT into S mod 10^17.

usage: verify_lucy.py X [X ...]          prints pi(X), S_k(X) mod 10^17, trailing zeros
       verify_lucy.py --selftest         compares with a plain sieve for small X
"""
import sys
import time
import numpy as np

M5 = 5 ** 17                 # < 2^40
M2 = 2 ** 64
MASK20 = np.uint64((1 << 20) - 1)


def mulmod5(a, b):
    """a * b mod 5^17 for uint64 arrays (or scalars) with a, b < 5^17."""
    a = np.asarray(a, dtype=np.uint64)
    b = np.asarray(b, dtype=np.uint64)
    m = np.uint64(M5)
    t = (a * (b >> np.uint64(20))) % m
    t = (t << np.uint64(20)) % m
    return (t + a * (b & MASK20)) % m


def faulhaber(v, k):
    """sum_{n=1}^{v} n^k for a uint64 array v, as (mod 2^64, mod 5^17) arrays."""
    v = v.astype(np.uint64)
    one, two, three = np.uint64(1), np.uint64(2), np.uint64(3)
    if k == 1 or k == 3:
        a = np.where(v % two == 0, v // two, v)
        b = np.where(v % two == 0, v + one, (v + one) // two)
        t2 = a * b                                   # exact mod 2^64 (wrapping)
        t5 = mulmod5(a % np.uint64(M5), b % np.uint64(M5))
        if k == 1:
            return t2, t5
        return t2 * t2, mulmod5(t5, t5)
    # k == 2: v (v+1) (2v+1) / 6, dividing the factors first
    a, b, c = v.copy(), v + one, two * v + one
    ev = a % two == 0
    a = np.where(ev, a // two, a)
    b = np.where(ev, b, b // two)
    d3a = a % three == 0
    d3b = (~d3a) & (b % three == 0)
    d3c = (~d3a) & (~d3b)
    a = np.where(d3a, a // three, a)
    b = np.where(d3b, b // three, b)
    c = np.where(d3c, c // three, c)
    t2 = a * b * c
    m = np.uint64(M5)
    t5 = mulmod5(mulmod5(a % m, b % m), c % m)
    return t2, t5


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def lucy(X):
    """pi(X) and S_k(X) mod 2^64, mod 5^17 for k = 1, 2, 3."""
    r = int(X ** 0.5)
    while r * r > X:
        r -= 1
    while (r + 1) * (r + 1) <= X:
        r += 1
    # V = X//1, X//2, ..., X//r (all >= r), then r, r-1, ..., 1: non-increasing, and
    # every v // p of a value v in V is again in V.  (The value r may appear twice;
    # both copies get identical updates.)
    large = np.uint64(X) // np.arange(1, r + 1, dtype=np.uint64)
    small = np.arange(r, 0, -1, dtype=np.uint64)
    V = np.concatenate([large, small])
    nV = len(V)                                          # = 2r

    def index_of(w):
        # position of value w in V: w > r -> i - 1 where w = X // i (i = X // w), else nV - w
        big = w > np.uint64(r)
        idx = np.where(big, np.uint64(X) // np.maximum(w, np.uint64(1)) - np.uint64(1),
                       np.uint64(nV) - w)
        return idx.astype(np.int64)

    cnt = (V - np.uint64(1)).astype(np.int64)            # pi: sum over 2..v of 1
    S2, S5 = [], []
    for k in (1, 2, 3):
        t2, t5 = faulhaber(V, k)
        S2.append(t2 - np.uint64(1))                     # minus n = 1
        S5.append((t5 + np.uint64(M5 - 1)) % np.uint64(M5))
    for p in primes_upto(r):
        p = int(p)
        p2 = p * p
        if p2 > X:
            break
        # V[:nt] are the values >= p^2: X//i for i <= X//p^2, then r down to p^2
        nt = min(r, X // p2) + max(0, r - p2 + 1)
        src = index_of(V[:nt] // np.uint64(p))
        ip = nV - (p - 1)                                # index of the value p - 1 (p - 1 <= r)
        cnt[:nt] -= cnt[src] - cnt[ip]
        for j, k in enumerate((1, 2, 3)):
            pk2 = np.uint64(pow(p, k, M2))
            pk5 = np.uint64(pow(p, k, M5))
            d2 = S2[j][src] - S2[j][ip]
            S2[j][:nt] -= pk2 * d2
            d5 = (S5[j][src] + np.uint64(M5) - S5[j][ip]) % np.uint64(M5)
            S5[j][:nt] = (S5[j][:nt] + np.uint64(M5) - mulmod5(pk5, d5)) % np.uint64(M5)
    return int(cnt[0]), [int(S2[j][0]) for j in range(3)], [int(S5[j][0]) for j in range(3)]


def crt10(r2, r5, m=17):
    """x mod 10^m from x mod 2^64 and x mod 5^17 (m <= 17)."""
    a, b = r2 % 2 ** m, r5 % 5 ** m
    t = ((a - b) * pow(5 ** m, -1, 2 ** m)) % 2 ** m
    return b + 5 ** m * t


def tz(x, cap):
    if x == 0:
        return cap
    n = 0
    while x % 10 == 0:
        x //= 10
        n += 1
    return n


def report(X):
    t0 = time.time()
    pi, r2, r5 = lucy(X)
    print(f"X = {X}: pi = {pi}  ({time.time() - t0:.1f} s)")
    for j, name in enumerate(("p", "p^2", "p^3")):
        d = crt10(r2[j], r5[j])
        print(f"  sum of {name}: mod 10^17 = {d:017d}  (mod 2^64 = {r2[j]}, mod 5^17 = {r5[j]})  "
              f"trailing zeros {'>= 17' if d == 0 else tz(d, 17)}")
    sys.stdout.flush()


def selftest():
    ok = True
    for X in (10, 100, 1000, 12345, 10 ** 5, 999983, 10 ** 6 + 7):
        pr = primes_upto(X).astype(object)
        want = [len(pr), sum(int(p) for p in pr), sum(int(p) ** 2 for p in pr), sum(int(p) ** 3 for p in pr)]
        pi, r2, r5 = lucy(X)
        got_ok = pi == want[0] and all(r2[j] == want[j + 1] % M2 and r5[j] == want[j + 1] % M5 for j in range(3))
        print(f"  X = {X}: {'ok' if got_ok else 'FAIL'}")
        ok &= got_ok
    # known values: pi(10^12), and 10^n | S_k at OEIS terms
    pi, r2, r5 = lucy(10 ** 12)
    print(f"  pi(10^12) = {pi}: {'ok' if pi == 37607912018 else 'FAIL'}")
    ok &= pi == 37607912018
    for X, j, n in ((87424229843, 0, 10), (49460594569, 1, 10), (549120448879, 2, 11)):
        pi, r2, r5 = lucy(X)
        v = tz(crt10(r2[j], r5[j]), 17)
        print(f"  10^{n} | S_{j + 1}({X}): {'ok' if v >= n else 'FAIL'} (v = {v})")
        ok &= v >= n
    print("selftest", "passed" if ok else "FAILED")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    if sys.argv[1] == "--selftest":
        sys.exit(0 if selftest() else 1)
    for a in sys.argv[1:]:
        report(int(float(a)) if "e" in a.lower() else int(a))
