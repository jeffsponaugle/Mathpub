#!/usr/bin/env python3
"""Make OEIS b-files for A400289 / A400290 and an annotated table from the search output.

Input: lines "b index x y digits" (output of a400290) and the matching output of `verify`
(primes recomputed independently with primecount).  Usage:
    make_bfiles.py results.txt verify.txt Bmax
"""
import sys

res_file, ver_file, bmax = sys.argv[1], sys.argv[2], int(sys.argv[3])
rows = [list(map(int, l.split())) for l in open(res_file) if l.strip()]
ver = {}
for l in open(ver_file):
    f = l.split()
    assert f[-1] == "OK", l
    ver[int(f[0])] = (int(f[2].split("=")[1]), int(f[3].split("=")[1]))
assert [r[0] for r in rows] == sorted(r[0] for r in rows) and all(r[0] <= bmax for r in rows)
assert set(ver) == {r[0] for r in rows}
N = len(rows)

def digits(n, b):
    d = []
    while n:
        d.append(n % b)
        n //= b
    return d[::-1]

with open("b400289.txt", "w") as f:
    f.write(f"# A400289: n, a(n) for n = 1..{N}: all terms <= {bmax}.\n")
    for n, r in enumerate(rows, 1):
        f.write(f"{n} {r[0]}\n")
with open("b400290.txt", "w") as f:
    f.write(f"# A400290: n, a(n) for n = 1..{N}: a(n) for all bases A400289(n) <= {bmax}.\n")
    for n, r in enumerate(rows, 1):
        f.write(f"{n} {r[1]}\n")
with open("a400290_table.txt", "w") as f:
    f.write(f"# Solutions of rev_b(prime(b*x+y)) = prime(b*y+x), 0 < x < y < b, for all bases b <= {bmax}.\n")
    f.write("# For each such b the pair (x,y) is unique; digits are given most significant first.\n")
    f.write("# n  b=A400289(n)  a(n)=A400290(n)=b*x+y  x  y  b*y+x  prime(b*x+y)  prime(b*y+x)  base-b digits of prime(b*x+y)\n")
    for n, r in enumerate(rows, 1):
        b, A, x, y, nd = r
        p, q = ver[b]
        dp, dq = digits(p, b), digits(q, b)
        assert A == b * x + y and dq == dp[::-1] and len(dp) == nd
        f.write(f"{n} {b} {A} {x} {y} {b*y+x} {p} {q} ({','.join(map(str, dp))})\n")
print(f"{N} terms written; last b = {rows[-1][0]}")
