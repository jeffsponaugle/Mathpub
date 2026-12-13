#!/usr/bin/env python3
"""Independent check: list all representations s = p^3+q^3+r^3, p<=q<=r prime.
usage: verify.py s1 s2 ...   (or values on stdin, one per line, first column)"""
import sys
from math import isqrt


def icbrt(n):
    x = int(round(n ** (1.0 / 3)))
    while x * x * x > n:
        x -= 1
    while (x + 1) ** 3 <= n:
        x += 1
    return x


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):  # deterministic < 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\0\0"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(n + 1) if sieve[i]]


def reps(s, P):
    out = []
    for a, p in enumerate(P):
        p3 = p ** 3
        if 3 * p3 > s:
            break
        for q in P[a:]:
            rest = s - p3 - q ** 3
            if rest < q ** 3:
                break
            r = icbrt(rest)
            if r ** 3 == rest and is_prime(r):
                out.append((p, q, r))
    return out


def main():
    vals = [int(v) for v in sys.argv[1:]] or [int(l.split()[0]) for l in sys.stdin if l.strip()]
    P = primes_upto(icbrt(max(vals) // 2) + 2)
    for s in vals:
        r = reps(s, P)
        print(s, len(r), " ".join("{%d,%d,%d}" % t for t in r))


if __name__ == "__main__":
    main()
