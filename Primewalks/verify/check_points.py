#!/usr/bin/env python3
"""Check points reported by a passwalk join, using verify_pos (no passwalk code involved).

Input lines (stdin): X Y s1 s2 ... = claimed absolute coordinates of the point and the steps
claimed to pass over it.  For each point the passing steps' segments are rebuilt from
verify_pos positions and checked to meet at one lattice point.
  START = 1 (default): the meeting point must equal (X, Y).
  START > 1: the walk is redone from the start of step START (relative frame); HEADING must be
  pi(START - 1) mod 4 (absolute heading in force before step START).  Then the differences of
  the claimed coordinates must equal the rotated differences of the meeting points.
Usage: check_points.py [-s START -H HEADING] THREADS < points.txt
"""
import subprocess
import sys

args = sys.argv[1:]
S, H = 1, 0
while args and args[0] in ("-s", "-H"):
    if args[0] == "-s": S = int(args[1])
    else: H = int(args[1])
    args = args[2:]
threads = args[0]
pts = [(tuple(v[:2]), v[2:]) for v in (list(map(int, l.split())) for l in sys.stdin) if v]

req = sorted({n for _, st in pts for s in st for n in (s - 1, s) if n >= S})
out = subprocess.run(["./verify_pos", "-s", str(S), threads, "34"] + [str(n) for n in req],
                     capture_output=True, text=True, check=True).stdout
pos = {}
for l in out.splitlines():                       # after step N: (x, y) heading h, primes np
    head, tail = l.split(": (", 1)
    xy, rest = tail.split(") heading ")
    x, y = map(int, xy.split(", "))
    pos[int(head.split()[-1])] = (x, y, int(rest.split(",")[0]))
assert len(pos) == len(req), "missing verify_pos output"
pos[S - 1] = (0, 0, 0)                           # the relative frame's origin (START > 1)

D = [(0, 1), (1, 0), (0, -1), (-1, 0)]
def rot(v, k):                                   # rotate clockwise by k quarter turns
    x, y = v
    for _ in range(k % 4): x, y = y, -x
    return (x, y)

def covers(g, P):
    x0, y0, dx, dy, n = g
    if dx == 0: return P[0] == x0 and 1 <= (P[1] - y0) * dy <= n
    return P[1] == y0 and 1 <= (P[0] - x0) * dx <= n

good, meets = 0, []
for Q, st in pts:
    segs = []
    for s in st:
        x0, y0, _ = pos[s - 1]
        x1, y1, h = pos[s]                       # heading printed after step s = heading during s
        dx, dy = D[h]
        assert (x1 - x0, y1 - y0) == (s * dx, s * dy)
        segs.append((x0, y0, dx, dy, s))
    vs = [g for g in segs if g[2] == 0]
    hs = [g for g in segs if g[3] == 0]
    P = (vs[0][0], hs[0][1])
    ok = all(covers(g, P) for g in segs) and (S > 1 or P == Q)
    good += ok
    meets.append((Q, P))
    if not ok: print("FAIL", Q, st, "meeting point", P)
print(f"{good}/{len(pts)} points: all listed steps meet at one point"
      + (" equal to the claimed coordinates" if S == 1 else ""))
if S > 1:
    (Q0, P0) = meets[0]
    diff_ok = sum(1 for Q, P in meets
                  if (Q[0] - Q0[0], Q[1] - Q0[1]) == rot((P[0] - P0[0], P[1] - P0[1]), H))
    s0 = (Q0[0] - rot(P0, H)[0], Q0[1] - rot(P0, H)[1])
    print(f"{diff_ok}/{len(meets)} claimed coordinate differences match (heading before step {S}: {H})")
    print(f"claimed coordinates imply the start of step {S} is at {s0}")
