"""Independent local check of a multi-pass point of the rule-d walk.
Simulates only the window [A, B] of steps, from an arbitrary start (origin,
heading up): coincidences of runs depend only on relative positions, and a
rotation of the whole window does not change them.  Primality by deterministic
Miller-Rabin; pass counts by intersecting every pair of runs (no sieve, no
hashing, nothing shared with the C code).  Prints every point passed >= K
times by runs inside the window, with the steps that pass it.
Usage: verify_local.py A B [K=5]"""
import sys
from itertools import combinations

def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

A, B = int(sys.argv[1]), int(sys.argv[2]); K = int(sys.argv[3]) if len(sys.argv) > 3 else 5
DX, DY = (0, 1, 0, -1), (1, 0, -1, 0)
x = y = 0; h = 0
runs = []                      # (heading, start x, start y, first step, steps list)
cur = None
for n in range(A, B + 1):
    if is_prime(n):
        h = (h + 1) % 4; cur = None
    if cur is None:
        cur = [h, x, y, n, []]; runs.append(cur)
    cur[4].append(n)
    x += DX[h] * n; y += DY[h] * n

def covers(r, px, py):
    """step of run r that passes over (px, py), or None"""
    h, sx, sy, _, steps = r
    if DX[h] == 0 and px != sx: return None
    if DY[h] == 0 and py != sy: return None
    d = (py - sy) * DY[h] if DX[h] == 0 else (px - sx) * DX[h]
    if d <= 0: return None
    tot = 0
    for n in steps:
        tot += n
        if tot >= d: return n
    return None

cands = set()
for r, s in combinations(runs, 2):
    if r[0] % 2 != s[0] % 2:                          # perpendicular: one crossing point
        v, hz = (r, s) if r[0] % 2 == 0 else (s, r)
        cands.add((v[1], hz[2]))
    elif (r[0] % 2 == 0 and r[1] == s[1]) or (r[0] % 2 == 1 and r[2] == s[2]):
        for q in (r, s):                              # collinear: interval ends of both runs
            h, sx, sy, _, steps = q; L = sum(steps)
            cands.add((sx + DX[h], sy + DY[h])); cands.add((sx + DX[h] * L, sy + DY[h] * L))
found = []
for (px, py) in cands:
    t = sorted(n for r in runs if (n := covers(r, px, py)) is not None)
    if len(t) >= K: found.append((t[K - 1], px, py, t))
print(f"window [{A}, {B}]: {sum(map(lambda r: len(r[4]), runs))} steps, {len(runs)} runs, "
      f"{sum(is_prime(n) for n in range(A, B + 1))} primes")
for k_th, px, py, t in sorted(found):
    print(f"  {len(t)} passes at relative ({px}, {py}): steps {t}")
if not found: print(f"  no point passed {K} times inside the window")
