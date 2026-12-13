#!/usr/bin/env python3
"""Summarize an A398436 run: semiprime check, the q0^3 certificate, and how close it ever got."""
import sys, math
bfile, log = sys.argv[1], sys.argv[2]
terms = [int(l.split()[1]) for l in open(bfile) if l.strip() and not l.startswith('#')]

def factor(n):
    f, p = [], 2
    while p * p <= n:
        while n % p == 0: f.append(p); n //= p
        p += 1 if p == 2 else 2
    if n > 1: f.append(n)
    return f

# independent re-derivation of q0 and the certificate straight from the b-file
used, q0, worst, rows = set(), 2, [], []
def isprime(n): return n > 1 and all(n % d for d in range(2, int(n**.5) + 1))
nonsemi = []
for n, a in enumerate(terms, 1):
    while q0 in used or not isprime(q0): q0 += 1
    f = factor(a)
    if len(f) != 2: nonsemi.append((n, a, f))
    assert all(p not in used for p in f), f"a({n}) shares a factor with an earlier term"
    m = math.log(a) / math.log(q0)
    rows.append((n, a, q0, m, f))
    used.update(f)
print(f"{len(terms)} terms checked; non-semiprime terms: {nonsemi if nonsemi else 'none'}")
print(f"certificate a(n) < q0^3 holds for all n: {all(a < q**3 for _, a, q, _, _ in rows)}")
top = sorted(rows, key=lambda r: -r[3])[:6]
print("closest approaches (largest log_q0 a(n), 3 would be needed for a non-semiprime):")
for n, a, q, m, f in top: print(f"   n={n:5d} a(n)={a:>12d} = {'*'.join(map(str,f)):>14s}  q0={q:6d}  q0^3={q**3:>16d}  log_q0 a(n)={m:.3f}")
for lo, hi in [(1, 50), (50, 200), (200, 400), (400, 600), (600, 10**9)]:
    sub = [r[3] for r in rows if lo <= r[0] < hi]
    if sub: print(f"   n in [{lo},{min(hi, len(terms)+1)}): max log_q0 a(n) = {max(sub):.3f}, mean = {sum(sub)/len(sub):.3f}")
# how long does the smallest unused prime survive, and how much does a(n) grow meanwhile?
runs, start = [], 0
for i in range(1, len(rows)):
    if rows[i][2] != rows[start][2]:
        runs.append((rows[start][2], i - start, rows[i-1][1] / rows[start][1] if start else 0, rows[start][0])); start = i
lr = max(runs[3:], key=lambda r: r[2])
print(f"longest-lived q0 (by growth of a(n) while it waited): q0={lr[0]} from n={lr[3]}, {lr[1]} steps, a(n) grew x{lr[2]:.2f}"
      f" (would need x{lr[0]**3/rows[lr[3]-1][1]:.0f} to reach q0^3)")
# window stats from the C log
cand3 = tested3 = cand = 0
for l in open(log):
    if l.startswith('n\t'): continue
    c = l.rstrip('\n').split('\t'); cand += int(c[5]); cand3 += int(c[6]); tested3 += int(c[8])
print(f"candidates (coprime composites) skipped between consecutive terms: {cand}; of those with Omega>=3: {cand3}; PRP-tested with Omega>=3: {tested3}")
