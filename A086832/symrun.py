#!/usr/bin/env python3
"""Number of A086832 tilings up to rotation and reflection (Burnside):

    b(n) = (a(n) + 2*R90(n) + R180(n) + 2*V(n) + 2*D(n)) / 8

a(n) is read from b086832.txt; the symmetric counts are computed modulo primes < 2^31 (enough
for a rigorous upper bound, plus one check prime) and combined by the CRT:
  R180 <= sqrt(2^n * a(2*floor(n/2)))  (Cauchy-Schwarz on the half-board state vector)
  D    <= prod_{m=1..n} F(m+2)          (row i of a symmetric matrix has n-i free entries)
  R90  <= F(n - floor(n/2) + 2)^floor(n/2),   V <= F(floor(n/2)+2)^n   (one corner / half row each)

  symrun.py N1 N2 [--only R90,R180,V,D]   (residues cached in sym_residues.txt; results appended to
                                          symmetry_counts.txt; --only: just compute those counts)
"""
import os, subprocess, sys
from math import prod, isqrt
from run import primes_below, fib, crt

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, 'sym_residues.txt')

def bound(what, n, a):
    k = n // 2
    if what == 'R180':
        return isqrt(2**n * a[2 * k]) + 1 if k else 1
    if what == 'D':
        return prod(fib(m + 2) for m in range(1, n + 1))
    if what == 'R90':
        return fib(n - k + 2) ** k
    return fib(k + 2) ** n                     # V

def load():
    c = {}
    if os.path.exists(CACHE):
        for line in open(CACHE):
            f = line.split()
            c[(f[0], int(f[1]), int(f[2]))] = int(f[3])
    return c

def count(what, n, a, cache):
    B = bound(what, n, a)
    pr, gen = [], primes_below(2**31)
    while prod(pr) <= 2 * B:
        pr.append(next(gen))
    pr.append(next(gen))
    res = []
    for p in pr:
        if (what, n, p) not in cache:
            if what == 'R180':
                cmd = f'A086832_SYM=r180 {HERE}/a086832_32 {n} 0 {p}'
            else:
                cmd = f'{HERE}/sym {what} {n} {p}'
            out = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout.split()
            cache[(what, n, p)] = int(out[3])
            with open(CACHE, 'a') as fh:
                fh.write(f'{what} {n} {p} {out[3]} {out[4]}\n')
        res.append((p, cache[(what, n, p)]))
    x, M = crt(res[:-1])
    if x % res[-1][0] != res[-1][1]:
        sys.exit(f'{what}({n}): check prime disagrees')
    return x

def main():
    n1, n2 = int(sys.argv[1]), int(sys.argv[2])
    a = {int(l.split()[0]): int(l.split()[1]) for l in open(os.path.join(HERE, 'b086832.txt'))}
    cache = load()
    if len(sys.argv) > 4 and sys.argv[3] == '--only':   # just compute (and cache) some of the counts
        for n in range(n1, n2 + 1):
            for w in sys.argv[4].split(','):
                print(w, n, count(w, n, a, cache), flush=True)
        return
    for n in range(n1, n2 + 1):
        r90, r180, v, d = (count(w, n, a, cache) for w in ('R90', 'R180', 'V', 'D'))
        tot = a[n] + 2 * r90 + r180 + 2 * v + 2 * d
        if tot % 8:
            sys.exit(f'n={n}: Burnside sum not divisible by 8')
        line = f'{n} {tot // 8} {a[n]} {r90} {r180} {v} {d}'
        print(line, flush=True)
        with open(os.path.join(HERE, 'symmetry_counts.txt'), 'a') as fh:
            fh.write(line + '\n')

if __name__ == '__main__':
    main()
