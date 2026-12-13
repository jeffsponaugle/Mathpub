#!/usr/bin/env python3
"""Spot-check exhaustive-search windows with the independent 128-bit recount (wincheck.c).
Checks the first and last logged window of each run (they may be clipped at the run's bounds) plus
NSAMPLE random full windows; compares the summary line and the r >= 4 records exactly.
usage: wspot.py NSAMPLE THREADS run1.win [run2.win ...]     (needs ./wincheck in the current directory)
WSPOT_SKIP=out1.txt,out2.txt skips the windows that earlier outputs already report as MATCH."""
import os, random, re, subprocess, sys

nsample, nt = int(sys.argv[1]), sys.argv[2]
bad = 0
done = set()
for sf in filter(None, os.environ.get("WSPOT_SKIP", "").split(",")):
    for l in open(sf):
        if l.startswith("MATCH "):
            m = re.search(r"\[(\d+), (\d+)\)", l)
            done.add((int(m.group(1)), int(m.group(2))))
for fn in sys.argv[3:]:
    lines = [l.rstrip("\n") for l in open(fn) if l.startswith("W ")]
    span = lambda l: int(l.split()[3]) - int(l.split()[2])
    size = max(span(l) for l in lines)
    full = [l for l in lines if span(l) == size]
    pick = [min(lines, key=lambda l: int(l.split()[2])), max(lines, key=lambda l: int(l.split()[2]))]
    pick += random.sample(full, min(nsample, len(full)))
    recs = [l.split() for l in open(fn[:-4] + ".rec") if l.strip()]
    # with WSPOT_RECMIN=m also every window that holds a value with >= m representations
    rmin = int(os.environ.get("WSPOT_RECMIN", "0"))
    if rmin:
        hot = {int(r[0]) for r in recs if int(r[1]) >= rmin}
        pick += [l for l in lines if any(int(l.split()[2]) <= h < int(l.split()[3]) for h in hot)]
    for l in dict.fromkeys(pick):
        a = l.split()
        lo, hi = int(a[2]), int(a[3])
        if (lo, hi) in done:
            continue
        out = subprocess.run(["./wincheck", str(lo), str(hi), str(size.bit_length() - 1), "4", nt],
                             capture_output=True, text=True, check=True).stdout.splitlines()
        want = sorted(f"{int(r[0])} {int(r[1])}" for r in recs if lo <= int(r[0]) < hi)
        ok = out[0] == l and sorted(out[1:]) == want
        bad += not ok
        print(f"{'MATCH   ' if ok else 'MISMATCH'} {fn} [{lo}, {hi})  triples {a[4]}  r>=4 values {len(want)}", flush=True)
        if not ok:
            print("  engine: ", l, "\n  wincheck:", out[0], "\n  recs:", want, out[1:])
sys.exit(1 if bad else 0)
