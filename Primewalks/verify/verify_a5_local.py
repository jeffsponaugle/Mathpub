#!/usr/bin/env python3
"""Independent local check of the a(5) point reported by the 9e15 join.

Walk rule: start at the origin heading up; for n = 1, 2, ...: if n is prime, turn 90 deg
clockwise first; then move n units.  Step n covers the points after its start up to and
including its end.

All six steps reported to pass the point lie in [S0, E], so the walk is recomputed from the
start of step S0 in a relative frame (heading during step S0 = "up", start of S0 = origin).
Pass counts at a point only depend on relative positions, so this checks that the six steps
meet at one lattice point and that step E is the 6th pass there among steps S0..E.
Primality: deterministic Miller-Rabin (bases 2..37 are exact for n < 3.3e24).
"""
S0, E = 8421142785430804, 8421142785431009
LISTED = [8421142785430804, 8421142785430816, 8421142785430840,
          8421142785430880, 8421142785430936, 8421142785431009]

def is_prime(n):
    if n < 2: return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

DIRS = [(0, 1), (1, 0), (0, -1), (-1, 0)]          # up, right, down, left (clockwise order)
x = y = 0; h = 0; seg = {}; primes = []
for n in range(S0, E + 1):
    if n > S0 and is_prime(n): h = (h + 1) % 4; primes.append(n)
    dx, dy = DIRS[h]
    seg[n] = (x, y, dx, dy)                          # covers (x + k dx, y + k dy), k = 1..n
    x += n * dx; y += n * dy

def covers(n, P):
    x0, y0, dx, dy = seg[n]
    if dx == 0:
        if P[0] != x0: return False
        k = (P[1] - y0) * dy
    else:
        if P[1] != y0: return False
        k = (P[0] - x0) * dx
    return 1 <= k <= n

hs = [n for n in LISTED if seg[n][3] == 0]; vs = [n for n in LISTED if seg[n][2] == 0]
P = (seg[vs[0]][0], seg[hs[0]][1])                   # x of a vertical step, y of a horizontal one
passing = [n for n in range(S0, E + 1) if covers(n, P)]
print(f"primes in ({S0}, {E}]: {len(primes)}  (turns)")
print(f"horizontal listed steps: {hs}\nvertical listed steps:   {vs}")
print(f"meeting point relative to the start of step {S0}: {P}")
print(f"steps in [{S0}, {E}] covering it: {passing}")
print("all six listed steps cover it:", all(covers(n, P) for n in LISTED))
print("exactly the listed steps:", passing == LISTED, "| 6th pass is step E:", passing[-1] == E and len(passing) == 6)
