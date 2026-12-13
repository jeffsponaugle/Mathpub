#!/usr/bin/env python3
"""Check an sle run of the settle slices (the slices.sh layout on atom1): x = 2^m * odd, k = 1..7.

usage: check_settle.py JOBFILE OUTFILE ERRFILE c U [SAGE_OUTPUT]

Checks:
 1. the output has exactly the job file's slices, each JOB followed by STAT, with STAT's
    sols equal to the number of SOL lines printed for that slice;
 2. stderr has only "slow node" lines and the time(1) lines;
 3. every SOL x has c < x <= U, lies in its slice (x = Q*y, gcd(y, S) = 1), and has
    sigma(x) = k*x + c, with sigma computed here from a factorization of x;
 4. the slices cover every x <= U exactly once for each k = 1..7, and k <= 7 is all that can
    occur below U (Robin 1984: sigma(n)/n < e^g loglog n + 0.6483/loglog n for n >= 3);
 5. optionally, the solutions equal those in Sage's merged output (SOL lines).
"""
import sys, math, random
from collections import Counter

jobf, outf, errf, c, U = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
sagef = sys.argv[6] if len(sys.argv) > 6 else None
problems = []

def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in small:          # deterministic for n < 3.317e24
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    assert n < 3317044064679887385961981, "Miller-Rabin bases not proven for this size"
    return True

def rho(n):
    if n % 2 == 0:
        return 2
    while True:
        y, cc, m, g, r, q = random.randrange(1, n), random.randrange(1, n), 128, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + cc) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + cc) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + cc) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g

def factor(n, f=None):
    f = {} if f is None else f
    for p in (2, 3, 5, 7, 11, 13):
        while n % p == 0:
            f[p] = f.get(p, 0) + 1; n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if is_prime(m):
            f[m] = f.get(m, 0) + 1
        else:
            d = rho(m); stack += [d, m // d]
    return f

def sigma(n):
    s = 1
    for p, e in factor(n).items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s

want = []
for line in open(jobf):
    t = line.split()
    if t and not t[0].startswith('#'):
        want.append(tuple(int(v) for v in t))

got, sols, nodes, secs, pend = [], [], 0, 0.0, []
L = open(outf).read().splitlines()
i = 0
while i < len(L):
    t = L[i].split()
    if t and t[0] == 'SOL' and len(t) == 3:
        pend.append((int(t[1]), int(t[2])))
        i += 1
    elif t and t[0] == 'JOB' and len(t) == 7:
        sl = tuple(int(v) for v in t[1:6])
        got.append(sl)
        secs += float(t[6])
        if i + 1 >= len(L) or not L[i + 1].startswith('STAT '):
            problems.append(f"JOB without STAT: {L[i]}"); i += 1; continue
        s = L[i + 1].split()
        kv = dict(zip(s[1::2], s[2::2]))
        nodes += int(kv['nodes'])
        if int(kv['sols']) != len(pend):
            problems.append(f"STAT sols {kv['sols']} but {len(pend)} SOL lines for {sl}")
        k, cc, u, Q, S = sl
        for (ks, x) in pend:
            if ks != k:
                problems.append(f"SOL k={ks} in slice of k={k}")
            if not (cc < x <= u) or x % Q or math.gcd(x // Q, S) != 1:
                problems.append(f"SOL {x} outside its slice {sl}")
            sols.append((ks, x))
        pend = []
        i += 2
    else:
        problems.append(f"unexpected output line {L[i]!r}")
        i += 1
if pend:
    problems.append(f"SOL lines after the last JOB: {pend}")
if Counter(want) != Counter(got):
    problems.append(f"slices differ: want {len(want)}, got {len(got)}")

for line in open(errf):
    if not (line.startswith('slow node ') or line.split()[:1] in (['real'], ['user'], ['sys'])):
        problems.append(f"stderr: {line.rstrip()}")

# solutions, checked with sigma computed here
for (k, x) in sols:
    sx = sigma(x)
    if sx != k * x + c:
        problems.append(f"SOL {k} {x}: sigma(x) = {sx} != {k}*x + {c}")
    print(f"SOL k={k} x={x} = {' * '.join(f'{p}^{e}' if e > 1 else str(p) for p, e in sorted(factor(x).items()))}: "
          f"sigma(x) - {k}x = {sx - k * x}, sigma(x) mod x = {sx % x}")

# coverage: for each k, Q = 2^m (m = 0.. while 2^m <= U), S = 2: each x <= U has one v_2(x)
g = 0.5772156649015329
ll = math.log(math.log(U))
robin = math.exp(g) * ll + 0.6483 / ll
for k in range(1, 8):
    qs = sorted(Q for (kk, cc, u, Q, S) in got if kk == k)
    exp = [2 ** m for m in range(U.bit_length()) if 2 ** m <= U]
    if qs != exp or any(cc != c or u != U or S != 2 for (kk, cc, u, Q, S) in got if kk == k):
        problems.append(f"k={k}: slices do not cover x <= U exactly once")
if sorted({sl[0] for sl in got}) != list(range(1, 8)):
    problems.append(f"k values {sorted({sl[0] for sl in got})}")
if int(robin) > 7:
    problems.append(f"Robin bound {robin:.4f} allows k > 7")

print(f"slices {len(got)} (job file {len(want)}), nodes {nodes:,}, sum of slice times {secs:.1f} s")
print(f"Robin bound below U = {U:.4g}: sigma(x)/x < {robin:.4f}, so k <= 7; slices cover every x <= U once for k = 1..7")
print(f"solutions {len(sols)}; least x: {min(x for _, x in sols) if sols else 'none'}")

if sagef:
    sage = Counter((int(t[1]), int(t[2])) for t in (l.split() for l in open(sagef)) if t and t[0] == 'SOL')
    print(f"Sage's solutions: {sorted(sage)}; same set as sle: {sage == Counter(sols)}")
    if sage != Counter(sols):
        problems.append("solutions differ from Sage's")

if problems:
    print(f"{len(problems)} PROBLEMS:")
    for p in problems[:30]:
        print("  ", p)
    sys.exit(1)
print("ALL CHECKS PASS")
