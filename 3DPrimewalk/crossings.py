#!/usr/bin/env python3
"""3D prime walk with a periodic turn cycle: which steps cross the earlier path?

Walk: start at the origin heading +y, with up = +z.  For n = 1, 2, 3, ...: if n is the j-th
prime, first turn by CYCLE[(j-1) mod len(CYCLE)] in the walker's own frame (R/L = yaw
right/left, U/D = pitch up/down; a slot may hold several letters); then move n units.
Default CYCLE = R,D: run k (steps p_k .. p_(k+1) - 1, run 0 = step 1) heads
(+y, +x, -z, -y, -x, +z)[k mod 6].  CYCLE = R is the 2D rule-d walk of ../Primewalks.

Step n covers the lattice points from its start (excluded) to its end (included); the
origin is not counted (same convention as ../Primewalks).
a(k) = k-th step n that passes over a lattice point some earlier step already passed over.

Method (exact, no assumption on how far apart in time two runs are): runs along axis a
keep the other two coordinates fixed.  Two runs share a point only if they are
perpendicular and coplanar (a crossing) or lie on one line (an overlap).  Crossings: bucket
the runs on the shared coordinate and sweep each bucket.  Overlaps: group runs by line.
Usage: crossings.py N [CYCLE]          e.g.  crossings.py 1e8 R,D
Writes b_crossings_<CYCLE>_<N>.txt (k a(k)) and crossings_<CYCLE>_<N>.txt (details)."""
import sys, time
from math import isqrt
from bisect import bisect_left, bisect_right, insort
from collections import defaultdict


def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(n) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return s


def neg(v):
    return (-v[0], -v[1], -v[2])


def turn(H, L, U, c):
    if c == 'R': return neg(L), H, U
    if c == 'L': return L, neg(H), U
    if c == 'U': return U, L, neg(H)
    if c == 'D': return neg(U), L, H
    raise ValueError(f"unknown turn {c!r}")


def headings(cycle):
    """Run headings over one full period of the walker's frame."""
    F0 = ((0, 1, 0), (-1, 0, 0), (0, 0, 1))
    F, hs, j = F0, [], 0
    while True:
        hs.append(F[0])
        j += 1
        for c in cycle[(j - 1) % len(cycle)]:
            F = turn(*F, c)
        if F == F0 and j % len(cycle) == 0:
            return hs


def make_runs(N, cycle):
    """Runs as (start point, heading, length, first step, last step)."""
    isp = sieve(N)
    hs = headings(cycle)
    starts = [1] + [p for p in range(2, N + 1) if isp[p]]
    runs, x, y, z = [], 0, 0, 0
    for k, a in enumerate(starts):
        b = starts[k + 1] - 1 if k + 1 < len(starts) else N
        h = hs[k % len(hs)]
        ln = (a + b) * (b - a + 1) // 2
        runs.append(((x, y, z), h, ln, a, b))
        x += h[0] * ln; y += h[1] * ln; z += h[2] * ln
    return runs, hs


def step_at(run, t):
    """The step of `run` that covers the point t units past the run's start (t >= 1)."""
    n0 = run[3]
    T = t + (n0 - 1) * n0 // 2
    n = (isqrt(8 * T + 1) - 1) // 2
    return n if n * (n + 1) // 2 >= T else n + 1


def shared(runs):
    """Crossing points {point: {run indices}} and same-line overlaps [(line, lo, hi, i, k)]."""
    info = []
    for s, h, ln, n0, n1 in runs:
        a = 0 if h[0] else (1 if h[1] else 2)
        lo, hi = (s[a] + 1, s[a] + ln) if h[a] > 0 else (s[a] - ln, s[a] - 1)
        info.append((a, s, lo, hi))
    cross = defaultdict(set)
    for a in range(3):
        for b in range(a + 1, 3):
            c = 3 - a - b
            buck = defaultdict(lambda: ([], []))
            for i, r in enumerate(info):
                if r[0] == a: buck[r[1][c]][0].append(i)
                elif r[0] == b: buck[r[1][c]][1].append(i)
            for cv, (A, B) in buck.items():
                if not A or not B:
                    continue
                # A runs move along a at fixed b; B runs move along b at fixed a.  Sweep over a:
                # inserts (0) before queries (1) before removals (2) keeps both ends inclusive.
                ev = sorted([(info[i][2], 0, i) for i in A] + [(info[i][3], 2, i) for i in A]
                            + [(info[i][1][a], 1, i) for i in B])
                act = []
                for x, typ, i in ev:
                    if typ == 0:
                        insort(act, (info[i][1][b], i))
                    elif typ == 2:
                        act.pop(bisect_left(act, (info[i][1][b], i)))
                    else:
                        for k in range(bisect_left(act, (info[i][2], -1)), bisect_right(act, (info[i][3], 1 << 62))):
                            P = [0, 0, 0]; P[a] = x; P[b] = act[k][0]; P[c] = cv
                            cross[tuple(P)].update((act[k][1], i))
    lines = defaultdict(list)
    for i, (a, s, lo, hi) in enumerate(info):
        lines[(a,) + tuple(s[k] for k in range(3) if k != a)].append(i)
    overlaps = []
    for key, idx in lines.items():
        for u in range(len(idx)):
            for v in range(u + 1, len(idx)):
                i, k = idx[u], idx[v]
                lo, hi = max(info[i][2], info[k][2]), min(info[i][3], info[k][3])
                if lo <= hi:
                    overlaps.append((key, lo, hi, i, k))
    return info, cross, overlaps


def crossing_steps(runs, info, cross, overlaps):
    """Events (n, earlier step, point or line, runs): step n passes a point already passed."""
    lines = defaultdict(list)
    for i, (a, s, lo, hi) in enumerate(info):
        lines[(a,) + tuple(s[k] for k in range(3) if k != a)].append(i)
    events = []
    for P, rs in cross.items():
        cover = set(rs)
        for a in range(3):        # collinear runs through P count too
            for i in lines.get((a,) + tuple(P[k] for k in range(3) if k != a), ()):
                if info[i][2] <= P[a] <= info[i][3]:
                    cover.add(i)
        st = sorted((step_at(runs[i], abs(P[info[i][0]] - info[i][1][info[i][0]])), i) for i in cover)
        for (n, i) in st[1:]:
            events.append((n, st[0][0], P, (st[0][1], i)))
    for key, lo, hi, i, k in overlaps:   # every step of the later run over the overlap
        a, s = info[k][0], info[k][1]
        n_lo, n_hi = sorted((step_at(runs[k], abs(lo - s[a])), step_at(runs[k], abs(hi - s[a]))))
        for n in range(n_lo, n_hi + 1):
            events.append((n, None, ('line',) + key, (i, k)))
    return sorted(events, key=lambda e: e[0])


def main():
    N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
    cyc_arg = sys.argv[2] if len(sys.argv) > 2 else 'R,D'
    cycle = cyc_arg.upper().split(',')
    t0 = time.time()
    runs, hs = make_runs(N, cycle)
    info, cross, overlaps = shared(runs)
    events = crossing_steps(runs, info, cross, overlaps)
    seq = sorted({e[0] for e in events})
    print(f"cycle {cyc_arg}, N = {N:,}: run headings {hs}")
    print(f"{len(runs):,} runs, {len(cross):,} crossing points, {len(overlaps)} same-line overlaps, "
          f"{len(seq):,} crossing steps  [{time.time() - t0:.0f}s]")
    print("first terms:", ', '.join(map(str, seq[:30])))
    tag = f"{cyc_arg.replace(',', '')}_{N:.0e}".replace('+0', '').replace('+', '')
    with open(f"b_crossings_{tag}.txt", 'w') as f:
        for k, n in enumerate(seq, 1):
            f.write(f"{k} {n}\n")
    with open(f"crossings_{tag}.txt", 'w') as f:
        f.write(f"# cycle {cyc_arg}, steps n <= {N}; step n passes over a point first passed by step m\n")
        f.write("# n  m  point  runs(earlier,later)  runs_apart\n")
        for n, m, P, (i, k) in events:
            f.write(f"{n} {m} {P} {i},{k} {k - i}\n")
    print(f"wrote b_crossings_{tag}.txt and crossings_{tag}.txt")


if __name__ == '__main__':
    main()
