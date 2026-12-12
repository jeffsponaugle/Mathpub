#!/usr/bin/env python3
"""
merge_parts.py -- put the outputs of the k runs

    a003034_verify n T [options] -split D -part i/k          (i = 0 .. k-1)

back together and print one report in the format of an unpartitioned run, so that
realize.py and verify/iso_check.py can read it.

Usage:  merge_parts.py [-allow-missing] PART_OUTPUT_FILE ...

Checked before anything is printed:
  * every file is a complete report: first line "n=.. T=..: sweeps found ..", last line
    "part i/k: ..." (a run that was cut off has neither);
  * all files are for the same n, T, k, number of work units, split depth and options;
  * every part 0 .. k-1 is there (unless -allow-missing: then the result is marked PARTIAL);
    a part given twice must have identical sweeps, nodes and classes.

Totals.  The generator pass (the search above the split depth) is repeated in every part,
so its nodes and sweeps are in every part's totals:
    nodes  = sum of the parts' nodes  - (parts - 1) * generator nodes
    sweeps = sum of the parts' sweeps - (parts - 1) * generator sweeps
A class found in several parts is listed once, with its sweeps added up (the block lists
printed by the program are canonical forms, so equal classes are equal strings).  If the
generator pass itself found arrangements (generator sweeps > 0), the per-class sweep counts
cannot be corrected and the script stops: use a smaller -split.

Exit status 0 only if everything is consistent (and complete, unless -allow-missing).
"""
import re
import sys

FIRST = re.compile(r"^n=(\d+) T=(\d+): sweeps found (\d+), isomorphism classes (\d+), nodes (\d+), ([\d.]+)s$")
CLASS = re.compile(r"^  (t2=\d+(?: t\d+=\d+)*)  sweeps=(\d+)  blocks:(.*)$")
PART = re.compile(r"^part (\d+)/(\d+): work units (\d+), split depth (\d+), generator nodes (\d+), "
                  r"generator sweeps (\d+), options (.*)$")


def read_part(fn):
    lines = [l.rstrip("\n") for l in open(fn)]
    if not lines:
        raise SystemExit("%s: empty (run not finished?)" % fn)
    m = FIRST.match(lines[0])
    if not m:
        raise SystemExit("%s: first line is not a report line" % fn)
    n, T, sweeps, ncls, nodes = (int(m.group(i)) for i in range(1, 6))
    secs = float(m.group(6))
    p = PART.match(lines[-1])
    if not p:
        raise SystemExit("%s: no closing 'part i/k' line (not a -part run, or cut off)" % fn)
    classes = {}
    for l in lines[1:-1]:
        c = CLASS.match(l)
        if c:
            if c.group(3) in classes:
                raise SystemExit("%s: a class is listed twice" % fn)
            classes[c.group(3)] = (c.group(1), int(c.group(2)))
    if len(classes) != ncls:
        raise SystemExit("%s: %d class lines, header says %d" % (fn, len(classes), ncls))
    if sum(s for _, s in classes.values()) != sweeps:
        raise SystemExit("%s: sweeps of the classes do not add up to the header" % fn)
    return dict(fn=fn, n=n, T=T, sweeps=sweeps, nodes=nodes, secs=secs, classes=classes,
                i=int(p.group(1)), k=int(p.group(2)), units=int(p.group(3)), split=int(p.group(4)),
                gnodes=int(p.group(5)), gsweeps=int(p.group(6)), opts=p.group(7))


def profile_key(prof):
    d = dict((int(a[1:]), int(b)) for a, b in (x.split("=") for x in prof.split()))
    return (d[2], tuple((-k, d[k]) for k in sorted(d, reverse=True) if k > 2))


def main():
    args = sys.argv[1:]
    allow_missing = "-allow-missing" in args
    files = [a for a in args if a != "-allow-missing"]
    if not files:
        raise SystemExit(__doc__)
    parts = [read_part(f) for f in files]
    ref = parts[0]
    same = ("n", "T", "k", "units", "split", "gnodes", "gsweeps", "opts")
    for p in parts[1:]:
        for key in same:
            if p[key] != ref[key]:
                raise SystemExit("%s and %s differ in %s: %r / %r" % (ref["fn"], p["fn"], key, ref[key], p[key]))
    byidx = {}
    for p in parts:
        q = byidx.get(p["i"])
        if q is None:
            byidx[p["i"]] = p
        elif (q["sweeps"], q["nodes"], q["classes"]) != (p["sweeps"], p["nodes"], p["classes"]):
            raise SystemExit("part %d given twice with different results: %s / %s" % (p["i"], q["fn"], p["fn"]))
    k = ref["k"]
    missing = [i for i in range(k) if i not in byidx]
    if missing and not allow_missing:
        raise SystemExit("missing part(s): %s" % " ".join(map(str, missing)))
    if ref["gsweeps"]:
        raise SystemExit("the generator pass found %d sweep(s): choose a smaller -split" % ref["gsweeps"])
    have = len(byidx)
    nodes = sum(p["nodes"] for p in byidx.values()) - (have - 1) * ref["gnodes"]
    sweeps = sum(p["sweeps"] for p in byidx.values())
    secs = sum(p["secs"] for p in byidx.values())
    classes = {}
    for p in byidx.values():
        for blocks, (prof, s) in p["classes"].items():
            if blocks in classes and classes[blocks][0] != prof:
                raise SystemExit("one block list with two profiles?")
            classes[blocks] = (prof, classes.get(blocks, (prof, 0))[1] + s)
    n, T = ref["n"], ref["T"]
    print("n=%d T=%d: sweeps found %d, isomorphism classes %d, nodes %d, %.1fs" % (n, T, sweeps, len(classes), nodes, secs))
    order = sorted(classes, key=lambda b: (profile_key(classes[b][0]), b))
    if missing:
        print("PARTIAL: %d of %d parts (missing: %s)" % (have, k, " ".join(map(str, missing))))
    elif not classes:
        print("no arrangement of %d pseudolines has <= %d simple points" % (n, T))
    else:
        print("smallest number of simple points found: %d" % profile_key(classes[order[0]][0])[0])
    for b in order:
        print("  %s  sweeps=%d  blocks:%s" % (classes[b][0], classes[b][1], b))
    print("merged from %d of %d part(s): work units %d, split depth %d, generator nodes %d, options %s; "
          "the time is the sum of the parts' wall-clock times" % (have, k, ref["units"], ref["split"], ref["gnodes"], ref["opts"]))
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
