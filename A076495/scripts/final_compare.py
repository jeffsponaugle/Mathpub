#!/usr/bin/env python3
"""Compare the brute-force result with an lpf run at the same bound N, all n <= nmax.

usage: final_compare.py N BRUTE LPF
  * least x must agree for every n;
  * count and hash must agree for every n that is not a family value;
  * for a family value n = sigma(m) with m | sigma(m) (m = 1, 6, 28, 120, 496, 672, ...),
    lpf records the non-family solutions plus the least family member, while the brute
    force counts every x = m p (p prime, p > max(P(m), n/m), m p <= N).  So
        brute count = (lpf count - 1) + pi(N/m) - pi(p0 - 1),  p0 = least admissible p,
    with pi from the primecount program.
"""
import subprocess
import sys


def load(path):
    d = {}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        d[int(f[0])] = (int(f[1]), int(f[2]), f[3], f[4] if len(f) > 4 else '-')
    return d


def pi(x):
    return int(subprocess.check_output(['primecount', str(x)]).decode().split()[0])


def sigma(m):
    s, p, n = 1, 2, m
    while p * p <= n:
        if n % p == 0:
            t = pe = 1
            while n % p == 0:
                n //= p
                pe *= p
                t += pe
            s *= t
        p += 1
    if n > 1:
        s *= n + 1
    return s


def is_prime(n):
    if n < 2:
        return False
    p = 2
    while p * p <= n:
        if n % p == 0:
            return False
        p += 1
    return True


def largest_prime_factor(m):
    P, p, n = 1, 2, m
    while p * p <= n:
        while n % p == 0:
            P, n = p, n // p
        p += 1
    return max(P, n) if n > 1 else P


def main():
    N = int(sys.argv[1])
    bf, lp = load(sys.argv[2]), load(sys.argv[3])
    nmax = max(n for n in lp)
    fam = {}  # n -> m
    for m in range(1, nmax + 1):
        s = sigma(m)
        if s % m == 0 and s <= nmax:
            fam[s] = m
    bad = 0
    for n in range(1, nmax + 1):
        cb, mb, hb, _ = bf[n]
        cl, ml, hl, _ = lp[n]
        if mb != ml:
            print(f"n={n}: least x differs: brute {mb}, lpf {ml}")
            bad += 1
            continue
        if n in fam:
            m = fam[n]
            p0 = max(largest_prime_factor(m), n // m) + 1
            while not is_prime(p0):
                p0 += 1
            members = pi(N // m) - pi(p0 - 1) if m * p0 <= N else 0
            expect = cl - 1 + members
            ok = (cb == expect)
            print(f"family n={n} (x = {m} p, p >= {p0}): brute count {cb}, lpf non-family {cl - 1} "
                  f"+ primes {members} = {expect}  {'OK' if ok else 'MISMATCH'}")
            bad += 0 if ok else 1
        elif (cb, hb) != (cl, hl):
            print(f"n={n}: brute (count {cb}, hash {hb}) vs lpf (count {cl}, hash {hl})")
            bad += 1
    print(f"N={N}: {nmax - bad}/{nmax} n agree "
          f"(least x everywhere; count+hash for non-family n; counts via pi(x) for {len(fam)} families)")
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
