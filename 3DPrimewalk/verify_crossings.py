#!/usr/bin/env python3
"""Spot-check crossing events from crossings3d.c (cycle R,D) without the walk itself.

For an event "step n passes a point first passed by step m", only steps m..n matter:
pi(m) comes from the primesieve CLI, primes in (m, n] from Miller-Rabin, and
Delta = P(n) - P(m) = sum over k in (m, n] of k * D[pi(k) mod 6].  Step m covers
P(m) - a*h_m for a = 0..m-1 and step n covers P(n) - b*h_n for b = 0..n-1, so they share a
point iff Delta = b*h_n - a*h_m with those ranges (crossing), or, for a retrace, iff Delta has
no component off the common line.
Usage: verify_crossings.py crossings_RD_1e10.txt [how many random events, default 20]"""
import random, subprocess, sys

D = [(0, 1, 0), (1, 0, 0), (0, 0, -1), (0, -1, 0), (-1, 0, 0), (0, 0, 1)]
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)   # deterministic below 3.3e24


def is_prime(n):
    if n < 2: return False
    for p in BASES:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else:
            return False
    return True


def pi(n):
    out = subprocess.run(['primesieve', '1', str(n), '--count', '-q'], capture_output=True, text=True).stdout
    return int(out.split()[0])


def check(n, m, retrace):
    j = pi(m)
    hm = D[j % 6]
    delta = [0, 0, 0]
    for k in range(m + 1, n + 1):
        if is_prime(k): j += 1
        h = D[j % 6]
        for i in range(3): delta[i] += h[i] * k
    hn = D[j % 6]
    if retrace:      # same line: no displacement off the line's axis
        a = next(i for i in range(3) if hn[i])
        return hm[a] != 0 and all(delta[i] == 0 for i in range(3) if i != a)
    if sum(abs(x) for x in (hm[i] * hn[i] for i in range(3))):
        return False                     # not perpendicular
    a = -sum(delta[i] * hm[i] for i in range(3))
    b = sum(delta[i] * hn[i] for i in range(3))
    rest = [delta[i] - b * hn[i] + a * hm[i] for i in range(3)]
    return rest == [0, 0, 0] and 0 <= a <= m - 1 and 0 <= b <= n - 1


if __name__ == '__main__':
    path = sys.argv[1]
    want = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    ev = []
    for line in open(path):
        if line.startswith('#'): continue
        f = line.split()
        ev.append((int(f[0]), int(f[1]), line.rstrip().endswith('retrace')))
    random.seed(1)
    sample = ev[-5:] + random.sample(ev, min(want, len(ev)))
    sample += [e for e in ev if e[2]][-3:]
    bad = 0
    for n, m, r in sample:
        good = check(n, m, r)
        bad += not good
        print(f"step {n:>12,} vs step {m:>12,} {'retrace ' if r else 'crossing'}: {'ok' if good else 'FAILED'}")
    print(f"{len(sample) - bad}/{len(sample)} events confirmed")
