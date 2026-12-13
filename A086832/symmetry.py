#!/usr/bin/env python3
"""Tilings of A086832 up to rotation and reflection (Burnside over the 8 symmetries of the square).

A tiling is an n X n 0/1 matrix (1 = two-coloured tile) whose row and column runs of 1's all have
even length; symmetries of the board act on these matrices.  Number of classes:
    b(n) = (a(n) + 2*R90(n) + R180(n) + 2*V(n) + 2*D(n)) / 8
  a    : all tilings (A086832)
  R90  : invariant under a quarter turn
  R180 : invariant under a half turn
  V    : invariant under the left-right mirror (rows are palindromes)
  D    : invariant under transposition (symmetric matrices)
All counts use transfer matrices on the "state" = set of columns whose run of 1's is open with
odd length (a vertical link crosses the cut).
"""
import sys
from itertools import product

def rows_of(n):            # rows with only even runs = disjoint horizontal dominoes
    return [x | x << 1 for x in range(1 << max(n - 1, 0)) if not x & x << 1]

def rev(x, n):
    return int(format(x, f'0{n}b')[::-1], 2) if n else 0

def step(v, rows):         # one full row: s -> r ^ s for rows r containing s
    w = {}
    for s, c in v.items():
        for r in rows:
            if r & s == s:
                w[r ^ s] = w.get(r ^ s, 0) + c
    return w

def half(n, k):            # state vector after k rows
    v, R = {0: 1}, rows_of(n)
    for _ in range(k):
        v = step(v, R)
    return v

def count_all(n):
    return half(n, n).get(0, 0)

def count_V(n):            # every row a palindrome
    R = [r for r in rows_of(n) if r == rev(r, n)]
    v = {0: 1}
    for _ in range(n):
        v = step(v, R)
    return v.get(0, 0)

def count_R180(n):
    k = n // 2
    u = half(n, k)
    D = set(rows_of(n))
    if n % 2 == 0:         # bottom half = rotated top half: cut state must be a palindrome
        return sum(c for s, c in u.items() if s == rev(s, n))
    # odd: middle row goes from s to rev(s)
    return sum(c for s, c in u.items() if not s & rev(s, n) and (s | rev(s, n)) in D)

def count_D(n):            # symmetric matrices; row i is decided at step i, M[j][i] = M[i][j]
    v = {0: 1}             # bit j = parity of the trailing run of row j's known prefix
    for i in range(n):
        w = {}
        for p, c in v.items():
            part = {}
            q = p >> i & 1
            # diagonal cell M[i][i]
            for x in (0, 1):
                if x == 0 and q: continue
                key = (p & ~(1 << i), q ^ x)
                part[key] = part.get(key, 0) + c
            for j in range(i + 1, n):      # cell M[i][j] = M[j][i]
                nxt = {}
                for (pp, qq), cc in part.items():
                    pj = pp >> j & 1
                    # x = 1: both runs grow; x = 0: both runs end, must be even
                    key = (pp ^ (1 << j), qq ^ 1)
                    nxt[key] = nxt.get(key, 0) + cc
                    if not qq and not pj:
                        nxt[(pp, 0)] = nxt.get((pp, 0), 0) + cc
                part = nxt
            for (pp, qq), cc in part.items():
                if not qq:                  # row i ends with an even run
                    w[pp] = w.get(pp, 0) + cc
        v = w
    return sum(v.values())

def corner(h, wd):
    """h x wd corner region with black top and left borders, free right and bottom.
    Returns {(a, b): count}, a = rows whose run crosses the right edge (open, odd),
    b = columns whose run crosses the bottom edge."""
    v = {(0, 0): 1}                         # (column state, right-crossings so far)
    for i in range(h):
        cur = {(s, 0, a): c for (s, a), c in v.items()}   # (state, carry, a)
        for j in range(wd):
            nxt = {}
            for (s, hc, a), c in cur.items():
                N = s >> j & 1
                base = s & ~(1 << j)
                if N == 0 and hc == 0:
                    outs = ((base, 0), (base | 1 << j, 1))
                elif N == 1 and hc == 0:
                    outs = ((base, 1),)
                elif N == 0 and hc == 1:
                    outs = ((base | 1 << j, 0),)
                else:
                    outs = ((base, 0),)
                for s2, h2 in outs:
                    key = (s2, h2, a)
                    nxt[key] = nxt.get(key, 0) + c
            cur = nxt
        v = {}
        for (s, hc, a), c in cur.items():
            key = (s, a | hc << i)
            v[key] = v.get(key, 0) + c
    return v

def count_R90(n):
    k = n // 2
    if n % 2 == 0:          # quadrant k x k; right crossings must equal bottom crossings
        return sum(c for (b, a), c in corner(k, k).items() if a == b)
    if k == 0:
        return 1
    # odd: region k x (k+1) around a centre tile that must be bbbb
    return sum(c for (b, a), c in corner(k, k + 1).items() if not b >> k & 1 and a == b & ((1 << k) - 1))

def classes(n, a=None):
    a = count_all(n) if a is None else a
    r90, r180, v, d = count_R90(n), count_R180(n), count_V(n), count_D(n)
    tot = a + 2 * r90 + r180 + 2 * v + 2 * d
    assert tot % 8 == 0, (n, a, r90, r180, v, d)
    return tot // 8, (a, r90, r180, v, d)

def brute(n):
    """all tilings listed explicitly, grouped into symmetry classes directly"""
    R = rows_of(n)
    mats = []
    def rec(i, s, acc):
        if i == n:
            if s == 0: mats.append(tuple(acc))
            return
        for r in R:
            if r & s == s:
                rec(i + 1, r ^ s, acc + [r])
    rec(0, 0, [])
    def grid(m): return tuple(tuple(m[i] >> j & 1 for j in range(n)) for i in range(n))
    def syms(g):
        out, cur = [], g
        for _ in range(4):
            cur = tuple(zip(*cur[::-1]))            # rotate 90
            out += [cur, tuple(row[::-1] for row in cur)]
        return out
    seen, cls = set(), 0
    for m in mats:
        g = grid(m)
        if g in seen: continue
        cls += 1
        seen.update(syms(g))
    return len(mats), cls

if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 15
    for n in range(1, 8):
        tot, cls = brute(n)
        b, parts = classes(n)
        print(f'n={n}: brute force {tot} tilings, {cls} classes; Burnside {b}  {"OK" if (tot, cls) == (parts[0], b) else "MISMATCH"}')
    print()
    known = {int(l.split()[0]): int(l.split()[1]) for l in open('b086832.txt')}
    print('n  classes  [a(n), R90, R180, V, D]')
    for n in range(1, N + 1):
        b, parts = classes(n, known.get(n))
        print(n, b, list(parts), flush=True)
