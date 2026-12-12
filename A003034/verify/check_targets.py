#!/usr/bin/env python3
"""
check_targets.py -- run a003034_verify on every target of the A003034 cross-check and
compare with the numbers produced by the first program (a003034.c).

Usage:  check_targets.py [-t THREADS] [-mode pure|fast] [-nmax N] [-out DIR]

  pure : only the Euler bound (plus the frame rules)           -- slowest, fewest assumptions
  fast : all the extra bounds (-fast -key 3,0,7)

For n = 17 only T <= 9 is run in pure mode and T <= 10 in fast mode unless -nmax/-tmax17
says otherwise (the larger ones are meant for a bigger machine).

Every run's full output is kept in DIR (default results/), and a table is printed:
which targets were reproduced, with node counts and times.
"""
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "a003034_verify")

# smallest t2 for n = 3..16 (first program) -- equal to A003034(n)
MIN_T2 = {3: 3, 4: 3, 5: 4, 6: 3, 7: 3, 8: 4, 9: 6, 10: 5, 11: 6, 12: 6, 13: 6, 14: 7, 15: 9, 16: 8}

# (n, T): list of class profiles, each a dict {k: t_k for k >= 3} plus t2
CLASSES = {
    (12, 6): [dict(t2=6, t3=15, t6=1), dict(t2=6, t3=18, t4=1)],
    (13, 6): [dict(t2=6, t3=18, t4=3)],
    (14, 7): [dict(t2=7, t3=21, t7=1), dict(t2=7, t3=24, t4=2)],
    (15, 8): [],
    (15, 9): [dict(t2=9, t3=22, t5=3), dict(t2=9, t3=25, t7=1), dict(t2=9, t3=24, t4=4), dict(t2=9, t3=24, t4=4),
              dict(t2=9, t3=26, t4=3), dict(t2=9, t3=26, t4=3)],
    (16, 8): [dict(t2=8, t3=28, t8=1)],
    (17, 9): [],
    (17, 10): [dict(t2=10, t3=32, t4=5), dict(t2=10, t3=34, t4=4), dict(t2=10, t3=36, t4=3)],
    (17, 11): [dict(t2=10, t3=32, t4=5), dict(t2=10, t3=34, t4=4), dict(t2=10, t3=36, t4=3),
               dict(t2=11, t3=29, t4=3, t5=2)],
}


def key(prof):
    return tuple(sorted(prof.items()))


def run(n, T, opts, threads, outdir, tag):
    fn = os.path.join(outdir, "n%d_T%d_%s.out" % (n, T, tag))
    t0 = time.time()
    res = subprocess.run([EXE, str(n), str(T), "-t", str(threads), "-q"] + opts, capture_output=True, text=True)
    secs = time.time() - t0
    if res.returncode != 0:
        print("RUN FAILED n=%d T=%d: %s" % (n, T, res.stderr.strip()))
        sys.exit(2)
    with open(fn, "w") as f:
        f.write(res.stdout)
    m = re.search(r"sweeps found (\d+), isomorphism classes (\d+), nodes (\d+)", res.stdout)
    sweeps, ncl, nodes = int(m.group(1)), int(m.group(2)), int(m.group(3))
    profs = []
    for line in res.stdout.splitlines():
        if "blocks:" in line:
            head = line.split("sweeps=")[0]
            profs.append({a: int(b) for a, b in re.findall(r"(t\d+)=(\d+)", head)})
    assert len(profs) == ncl
    return dict(sweeps=sweeps, ncl=ncl, nodes=nodes, secs=secs, profs=profs, file=fn)


def main():
    threads, mode, nmax, outdir, tmax17 = 4, "fast", 17, os.path.join(HERE, "results"), None
    a = sys.argv[1:]
    while a:
        if a[0] == "-t":
            threads = int(a[1]); a = a[2:]
        elif a[0] == "-mode":
            mode = a[1]; a = a[2:]
        elif a[0] == "-nmax":
            nmax = int(a[1]); a = a[2:]
        elif a[0] == "-tmax17":
            tmax17 = int(a[1]); a = a[2:]
        elif a[0] == "-out":
            outdir = a[1]; a = a[2:]
        else:
            print(__doc__); sys.exit(1)
    opts = {"pure": [], "fast": ["-fast", "-key", "3,0,7"]}[mode]
    if tmax17 is None:
        tmax17 = 9 if mode == "pure" else 10
    os.makedirs(outdir, exist_ok=True)
    bad = 0
    print("mode %s (%s), %d threads" % (mode, " ".join(opts) if opts else "Euler bound only", threads))
    print("\nsmallest number of simple points, n = 3..16")
    print("  %2s %8s %8s  %14s %7s   %s" % ("n", "expected", "found", "nodes", "secs", ""))
    for n in range(3, min(nmax, 16) + 1):
        T = MIN_T2[n]
        r = run(n, T, opts, threads, outdir, mode)
        r0 = run(n, T - 1, opts, threads, outdir, mode)
        found = min(p["t2"] for p in r["profs"]) if r["profs"] else None
        ok = found == T and r0["ncl"] == 0
        bad += not ok
        print("  %2d %8d %8s  %14d %7.1f   %s (none with t2 <= %d: %d nodes, %.1fs)" % (
            n, T, found, r["nodes"], r["secs"], "ok" if ok else "MISMATCH", T - 1, r0["nodes"], r0["secs"]))
    print("\nclasses with t2 <= T")
    print("  %-8s %8s %6s  %14s %8s %7s   %s" % ("(n,T)", "expected", "found", "nodes", "sweeps", "secs", ""))
    for (n, T), exp in sorted(CLASSES.items()):
        if n > nmax or (n == 17 and T > tmax17):
            print("  (%d,%d)  not run in this mode on this machine" % (n, T))
            continue
        r = run(n, T, opts, threads, outdir, mode)
        ok = sorted(map(key, r["profs"])) == sorted(map(key, exp))
        bad += not ok
        print("  (%2d,%2d) %8d %6d  %14d %8d %7.1f   %s" % (n, T, len(exp), r["ncl"], r["nodes"], r["sweeps"], r["secs"],
                                                            "ok, same profiles" if ok else "MISMATCH"))
        if not ok:
            print("      expected:", sorted(map(key, exp)))
            print("      found:   ", sorted(map(key, r["profs"])))
    print("\n" + ("ALL TARGETS REPRODUCED" if not bad else "%d MISMATCHES" % bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
