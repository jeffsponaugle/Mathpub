#!/usr/bin/env python3
"""Referee check of the closed forms (independent of the project's programs)."""
import math, re, sys

N = 20000

def M(c):
    return 2 ** (c + 1) + c - 1

def s(r):
    c = 0
    while 2 ** (c + 1) + c - 1 < r:
        c += 1
    return c

# sum definition
a = [0] * (N + 1)
for n in range(1, N + 1):
    a[n] = a[n - 1] + s(n)

def g(c, n):
    # c*n - 2^(c+1) - c(c-3)/2 + 2 ; c(c-3) is always even
    assert (c * (c - 3)) % 2 == 0
    return c * n - 2 ** (c + 1) - (c * (c - 3)) // 2 + 2

bad = 0
# bullet 1: a(n)-a(n-1)=c for 2^c+c-1 <= n <= 2^(c+1)+c-1
for c in range(0, 16):
    lo, hi = 2 ** c + c - 1, 2 ** (c + 1) + c - 1
    for n in range(max(lo, 1), min(hi, N) + 1):
        if a[n] - a[n - 1] != c:
            bad += 1; print("bullet1 fails", c, n)
    if c >= 1 and hi <= N:
        cnt = sum(1 for n in range(1, N + 1) if a[n] - a[n - 1] == c)
        if cnt != 2 ** c + 1:
            bad += 1; print("increment count fails", c, cnt)
cnt0 = sum(1 for n in range(1, N + 1) if a[n] - a[n - 1] == 0)
print("increment 0 occurs", cnt0, "time(s) for n>=1  (2^0+1 = 2 would need n=0 too)")
# every n covered exactly once by bullet 1?
for n in range(1, N + 1):
    cs = [c for c in range(0, 20) if 2 ** c + c - 1 <= n <= 2 ** (c + 1) + c - 1]
    if len(cs) != 1 or cs[0] != s(n):
        bad += 1; print("bullet1 coverage", n, cs)

# bullet 2: largest c with 2^c + c <= n+1
for n in range(1, N + 1):
    c = 0
    while 2 ** (c + 1) + (c + 1) <= n + 1:
        c += 1
    if g(c, n) != a[n]:
        bad += 1; print("bullet2 fails", n, c, g(c, n), a[n])
    if c != s(n):
        bad += 1; print("bullet2 c != s(n)", n)
# bullet 3: max over c
for n in range(1, N + 1):
    m = max(g(c, n) for c in range(0, 40))
    if m != a[n]:
        bad += 1; print("bullet3 fails", n, m, a[n])
# bullet 4
vals = []
for c in range(0, 13):
    n = M(c)
    if n <= N:
        vals.append(n)
        rhs = (c - 1) * 2 ** (c + 1) + c * (c + 1) // 2 + 2
        if a[n] != rhs:
            bad += 1; print("bullet4 fails", c, n, a[n], rhs)
print("M(c) values:", vals[:8])
# closed forms section: a(M(c-1)) = (c-2)2^c + 2 + c(c-1)/2, and piece valid on M(c-1) <= n <= M(c)
for c in range(1, 14):
    n0 = M(c - 1)
    if n0 <= N:
        lhs = sum(b * (2 ** b + 1) for b in range(1, c))
        rhs = (c - 2) * 2 ** c + 2 + c * (c - 1) // 2
        if not (a[n0] == lhs == rhs):
            bad += 1; print("a(M(c-1)) fails", c, a[n0], lhs, rhs)
        for n in range(n0, min(M(c), N) + 1):
            if a[n] != g(c, n):
                bad += 1; print("piece fails", c, n)
    # g_{c+1}(n)-g_c(n) = n - M(c)
    for n in (1, 7, 100, 12345):
        if g(c + 1, n) - g(c, n) != n - M(c):
            bad += 1; print("difference of pieces fails", c, n)
# s(r)=c exactly for M(c-1) < r <= M(c)
for r in range(1, N + 1):
    c = s(r)
    if not (M(c - 1) < r <= M(c)):
        bad += 1; print("s range fails", r)
# 2n-5 only for 4..9, 3n-14 on 9..18, 4n-32 on 18..35, 5n-67 on 35..68
eq = [n for n in range(1, N + 1) if a[n] == 2 * n - 5]
print("a(n)=2n-5 exactly for n in", eq)
for (cc, kk, lo, hi) in ((3, 14, 9, 18), (4, 32, 18, 35), (5, 67, 35, 68)):
    eqn = [n for n in range(1, N + 1) if a[n] == cc * n - kk]
    print("a(n)=%dn-%d exactly for n in [%d..%d]" % (cc, kk, eqn[0], eqn[-1]), "contiguous:", eqn == list(range(eqn[0], eqn[-1] + 1)), "claimed", (lo, hi))
# asymptotic: (n log2 n - a(n))/n
ratios = [(n * math.log2(n) - a[n]) / n for n in range(2, N + 1)]
print("(n log2 n - a(n))/n : min %.4f max %.4f over 2..%d ; over n>=1000: min %.4f max %.4f" % (
    min(ratios), max(ratios), N, min(ratios[998:]), max(ratios[998:])))

# table in README
readme = open('/Users/jbs/src/math/A39966E/README.md').read()
first30 = [0, 1, 2, 3, 5, 7, 9, 11, 13, 16, 19, 22, 25, 28, 31, 34, 37, 40, 44, 48, 52, 56, 60, 64, 68, 72, 76, 80, 84, 88]
print("README a(1..30) ok:", first30 == a[1:31])
m = re.search(r"a\(31\.\.70\):(.*?)\n\n", readme, re.S)
t3170 = [int(x) for x in re.findall(r"\d+", m.group(1))]
print("README a(31..70) ok:", t3170 == a[31:71], len(t3170))
m = re.search(r"DATA\n(.*?)\n\n", readme, re.S)
data = [int(x) for x in re.findall(r"\d+", m.group(1))]
print("README DATA ok:", data == a[1:1 + len(data)], len(data), "terms")
# b-file
bf = [tuple(map(int, ln.split())) for ln in open('/Users/jbs/src/math/A39966E/b-file.txt') if ln.strip()]
print("b-file ok:", all(a[n] == v for n, v in bf), "lines", len(bf), "first", bf[0], "last", bf[-1])
# PARI / Python PROG in README
def a_prog(n):
    c = 0
    while 2 ** (c + 1) + c - 1 < n: c += 1
    return c * n - 2 ** (c + 1) - c * (c - 3) // 2 + 2
print("PROG ok:", all(a_prog(n) == a[n] for n in range(1, N + 1)))
print("max label claim 2n-1: checked in construction script")
print("TOTAL FAILURES:", bad, " (n up to %d)" % N)
