#!/usr/bin/env python3
"""Independent check of b402487.txt for OEIS A402487 (pure Python, no sympy).

Uses Chai Wah Wu's level-by-level algorithm from the entry (no memoization of
a(n), each tree is walked from the root), with a deterministic Miller-Rabin
primality test (prime bases up to 37, valid for n < 3.3*10^24).

Usage:  python3 verify.py 100000 > py_b.txt ; cmp py_b.txt b402487.txt
"""
import sys
from collections import Counter
from functools import lru_cache

BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


@lru_cache(maxsize=None)
def isprime(n):
    if n < 2:
        return False
    for p in BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for b in BASES:
        x = pow(b, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def A402487(n):
    m, d = 0, {n: 1}
    while d:
        e = Counter()
        for v, c in d.items():
            if isprime(v):
                m += c
            else:
                e[v >> 1] += c
                e[v + 1 >> 1] += c
        d = e
    return m


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100000
    sys.stdout.write("".join(f"{n} {A402487(n)}\n" for n in range(2, N + 1)))
