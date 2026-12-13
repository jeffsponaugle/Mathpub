#!/usr/bin/env python3
"""Independent check of crossings.py: test every pair of runs directly (no bucketing, no
sweep), find all shared lattice points and the steps that pass them, and compare the
resulting list of crossing steps with crossings.py.
Usage: verify_allpairs.py N [CYCLE]       (all pairs: keep N small, e.g. 6e4)"""
import sys
from crossings import make_runs, step_at, shared, crossing_steps


def covered(run):
    s, h, ln = run[0], run[1], run[2]
    a = 0 if h[0] else (1 if h[1] else 2)
    lo, hi = (s[a] + 1, s[a] + ln) if h[a] > 0 else (s[a] - ln, s[a] - 1)
    return a, lo, hi


def brute(runs):
    cov = [covered(r) for r in runs]
    passes = {}                       # point -> set of steps that pass it
    for i in range(len(runs)):
        ai, loi, hii = cov[i]; si = runs[i][0]
        for k in range(i + 1, len(runs)):
            ak, lok, hik = cov[k]; sk = runs[k][0]
            if ai == ak:
                if all(si[c] == sk[c] for c in range(3) if c != ai):
                    for v in range(max(loi, lok), min(hii, hik) + 1):
                        P = list(si); P[ai] = v; P = tuple(P)
                        passes.setdefault(P, set()).update(
                            (step_at(runs[i], abs(v - si[ai])), step_at(runs[k], abs(v - sk[ai]))))
                continue
            c = 3 - ai - ak
            if si[c] != sk[c]:
                continue
            P = [0, 0, 0]; P[ai] = sk[ai]; P[ak] = si[ak]; P[c] = si[c]
            if loi <= P[ai] <= hii and lok <= P[ak] <= hik:
                P = tuple(P)
                passes.setdefault(P, set()).update(
                    (step_at(runs[i], abs(P[ai] - si[ai])), step_at(runs[k], abs(P[ak] - sk[ak]))))
    return sorted({n for st in passes.values() for n in sorted(st)[1:]})


if __name__ == '__main__':
    N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 6 * 10**4
    cycle = (sys.argv[2] if len(sys.argv) > 2 else 'R,D').upper().split(',')
    runs, _ = make_runs(N, cycle)
    a = brute(runs)
    info, cross, overlaps = shared(runs)
    b = sorted({e[0] for e in crossing_steps(runs, info, cross, overlaps)})
    print(f"N = {N:,}, cycle {','.join(cycle)}: all-pairs {len(a)} steps, crossings.py {len(b)} steps,",
          "IDENTICAL" if a == b else "DIFFERENT")
    print("  first:", a[:12])
