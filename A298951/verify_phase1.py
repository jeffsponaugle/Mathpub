#!/usr/bin/env python3
"""verify_phase1.py -- cross-engine verification summary of a range, from the worker logs.

Reads every U line of all hosts' logs (over ssh) and, for each unit of [LO, HI), collects
the results reported by CPU hosts (wief, floating-point path) and GPU hosts (wief_gpu,
integer kernels).  Prints: units missing, units whose reports disagree, units computed by
only one engine kind, units computed by both with identical (nprimes, psum, chk), and the
prime total.  Usage: verify_phase1.py [LO HI]     (default: phase 1, 2e14 .. 2^50)
"""
import subprocess, sys
from collections import defaultdict

UNIT = 10**10
HOSTS = [("local", None, "runs/wief.log", "cpu"), ("m5", "jbs@10.1.1.212", "A298951/runs/wief.log", "cpu"),
         ("studio", "jeffsponauglejbs@10.1.10.6", "A298951/runs/wief.log", "cpu"),
         ("spark1g", "jbs@10.1.30.36", "A298951/runs/gpu.log", "gpu"),
         ("spark2g", "jbs@10.1.30.37", "A298951/runs/gpu.log", "gpu")]

def parse(s):
    if "^" in s: b, e = s.split("^"); return int(b) ** int(e)
    return int(float(s)) if any(c in s for c in "eE.") else int(s)

def main():
    lo, hi = (parse(sys.argv[1]), parse(sys.argv[2])) if len(sys.argv) > 2 else (2 * 10**14, 2**50)
    reps = defaultdict(list)                   # (lo, hi) -> [(host, kind, (n, psum, chk))]
    for name, target, log, kind in HOSTS:
        cmd = ["cat", log] if target is None else ["ssh", "-o", "BatchMode=yes", target, "cat " + log]
        out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
        for ln in out.split("\n"):
            f = ln.split()
            if len(f) >= 7 and f[0] == "U":
                a, b = int(f[2]), int(f[3])
                if lo <= a < hi: reps[(a, b)].append((name, kind, (int(f[4]), int(f[5]), f[6])))
    want = []
    k = lo
    while k < hi:
        b = min((k // UNIT + 1) * UNIT, hi)
        want.append((k, b))
        k = b
    missing = [u for u in want if u not in reps]
    extra = [u for u in reps if u not in set(want)]
    bad, both, cpu_only, gpu_only, primes = [], 0, 0, 0, 0
    for u in want:
        r = reps.get(u)
        if not r: continue
        vals = {x[2] for x in r}
        kinds = {x[1] for x in r}
        if len(vals) > 1: bad.append((u, r))
        primes += r[0][2][0]
        if kinds == {"cpu", "gpu"}: both += 1
        elif kinds == {"cpu"}: cpu_only += 1
        else: gpu_only += 1
    print("range [%d, %d): %d units, %d reported, %d missing, %d outside the unit grid"
          % (lo, hi, len(want), len(want) - len(missing), len(missing), len(extra)))
    print("primes in the reported units: %d" % primes)
    print("units computed by both engines with identical results: %d" % (both - sum(1 for u, r in bad if {x[1] for x in r} == {"cpu", "gpu"})))
    print("units computed by CPU only: %d   by GPU only: %d" % (cpu_only, gpu_only))
    print("units whose reports disagree: %d" % len(bad))
    for u, r in bad[:20]: print("  DISAGREE", u, r)
    for u in missing[:20]: print("  MISSING", u)

if __name__ == "__main__":
    main()
