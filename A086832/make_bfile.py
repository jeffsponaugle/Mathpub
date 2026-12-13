#!/usr/bin/env python3
"""Rebuild every a(n) from the cached residues and write the b-file.

  make_bfile.py [residue files ...]   (default: residues.txt)

For each n the moduli are taken from the largest down until their product exceeds 2*B(n),
B(n) being a rigorous upper bound (see run.py / bound.py); a(n) is their CRT value, and
every remaining modulus must agree with it (at least one extra modulus is required).
"""
import os, sys
from math import prod
import bound as strip_bound

HERE = os.path.dirname(os.path.abspath(__file__))
BOUNDS = os.path.join(HERE, 'bounds.txt')

def fib(k):
    a, b = 0, 1
    for _ in range(k): a, b = b, a + b
    return a

def crt(res):
    x, M = 0, 1
    for p, r in res:
        x += M * (((r - x) * pow(M, -1, p)) % p); M *= p
    return x, M

def upper_bound(n, cache):
    if n not in cache:
        h = 13 if n >= 14 else 8
        cache[n] = min(fib(n + 1) ** n, strip_bound.best_bound(n, h))
        with open(BOUNDS, 'a') as f: f.write(f'{n} {cache[n]}\n')
    return cache[n]

def main():
    files = sys.argv[1:] or [os.path.join(HERE, 'residues.txt')]
    res = {}
    for fn in files:
        for line in open(fn):
            f = line.split()
            if len(f) < 4 or f[1] != '0': continue
            n, p, r = int(f[0]), int(f[2]), int(f[3])
            if res.setdefault(n, {}).setdefault(p, r) != r:
                sys.exit(f'conflicting residues for n={n} p={p}')
    bcache = {}
    if os.path.exists(BOUNDS):
        for line in open(BOUNDS):
            n, b = line.split(); bcache[int(n)] = int(b)
    vals = {}
    for n in sorted(res):
        B = upper_bound(n, bcache)
        ps = sorted(res[n], reverse=True)
        k = 0
        while k < len(ps) and prod(ps[:k]) <= 2 * B: k += 1
        if prod(ps[:k]) <= 2 * B or k == len(ps):
            print(f'n={n}: not enough moduli yet ({len(ps)})'); continue
        x, M = crt([(p, res[n][p]) for p in ps[:k]])
        bad = [p for p in ps[k:] if x % p != res[n][p]]
        if bad:
            sys.exit(f'n={n}: CONSISTENCY FAILURE at {bad}')
        vals[n] = x
        print(f'n={n}: {len(str(x))} digits, {k}+{len(ps) - k} moduli')
    nmax = 0
    while nmax + 1 in vals: nmax += 1
    with open(os.path.join(HERE, 'b086832.txt'), 'w') as f:
        for n in range(1, nmax + 1):
            f.write(f'{n} {vals[n]}\n')
    print(f'wrote b086832.txt for n = 1..{nmax}')

if __name__ == '__main__':
    main()
