#!/usr/bin/env python3
"""Cross-check the prime counts of a (merged) gilbreath log against primecount, stretch by stretch.

    ./audit_counts.py LOG [--step 1e13] [--coarse X:STEP2] [--min-units N] [--jobs J] [--threads T] [--cache FILE]

`gilbreath report --pi-every` confirms pi(x) only along the contiguous prefix that starts at 0.
This script takes every maximal stretch of consecutive units, wherever it lies, cuts it at the
multiples of STEP and compares the number of primes the log claims for each piece with
pi(b-1) - pi(a-1) from primecount, whose combinatorial method shares nothing with a sieve
(neither primesieve nor CUDASieve).  A wrong count in any unit makes its piece wrong, unless
two errors in one piece cancel exactly.

--coarse X:STEP2 cuts the pieces above X at the multiples of STEP2 instead (X a multiple of
STEP2), because primecount takes longer the larger the numbers: the run to 1e18 audits pieces
of 1e13 below 1e17 and pieces of 1e14 above (--coarse 1e17:1e14).
--min-units skips stretches shorter than N units (the ragged edge of a running block).
--jobs runs J primecount processes at a time, each with T threads.
--cache keeps primecount's answers in FILE (lines "x count", count = number of primes below x)
and reads them from there the next time, so that a later audit of a longer log only computes
the new points.  Delete the file to have everything computed again.
Exit status 0 only if every piece is confirmed.
"""
import subprocess
import sys
import threading
from concurrent.futures import ThreadPoolExecutor


def num(s):
    return int(float(s)) if "e" in s.lower() else int(s)


def main():
    args = sys.argv[1:]
    opt = {"--step": "1e13", "--coarse": "", "--min-units": "1", "--jobs": "1", "--threads": "", "--cache": ""}
    for key in list(opt):
        if key in args:
            i = args.index(key)
            opt[key] = args[i + 1]
            del args[i:i + 2]
    if len(args) != 1 or args[0].startswith("--"):
        sys.exit(__doc__)
    step, min_units, jobs = num(opt["--step"]), int(opt["--min-units"]), int(opt["--jobs"])
    coarse_from, step2 = map(num, opt["--coarse"].split(":")) if opt["--coarse"] else (None, step)
    if coarse_from is not None and (coarse_from % step2 or coarse_from % step):
        sys.exit("--coarse X:STEP2 needs X to be a multiple of STEP and of STEP2")

    def cut(hi):        # does a piece end at hi?
        return hi % (step2 if coarse_from is not None and hi > coarse_from else step) == 0

    units = {}          # lo -> (hi, primes, gpu)
    conflicts = 0
    for line in open(args[0]):
        if not line.startswith("U "):
            continue
        kv = dict(tok.split("=", 1) for tok in line.split()[1:] if "=" in tok)
        rec = (int(kv["hi"]), int(kv["primes"]), kv.get("via") == "gpu")
        lo = int(kv["lo"])
        if lo in units and units[lo][:2] != rec[:2]:
            conflicts += 1
            print(f"CONFLICT: unit at {lo} logged twice with different counts")
        units[lo] = rec

    # maximal stretches of consecutive units, cut at the multiples of step
    pieces = []         # (a, b, claimed primes, units, gpu units)
    skipped = 0
    los = sorted(units)
    i = 0
    while i < len(los):
        j = i
        while j + 1 < len(los) and los[j + 1] == units[los[j]][0]:
            j += 1
        if j - i + 1 < min_units:
            skipped += j - i + 1
        else:
            a, claimed, n, g = los[i], 0, 0, 0
            for k in range(i, j + 1):
                hi, primes, gpu = units[los[k]]
                claimed += primes
                n += 1
                g += gpu
                if cut(hi) or k == j:
                    pieces.append((a, hi, claimed, n, g))
                    a, claimed, n, g = hi, 0, 0, 0
        i = j + 1

    points = sorted({x for p in pieces for x in p[:2]})

    cache = {}          # x -> number of primes below x, from earlier runs
    if opt["--cache"]:
        try:
            for line in open(opt["--cache"]):
                tok = line.split()
                if line.endswith("\n") and len(tok) == 2:      # a line cut short is not used
                    cache[int(tok[0])] = int(tok[1])
        except FileNotFoundError:
            pass
    lock = threading.Lock()
    cached = sum(1 for x in points if x in cache)

    def pi(x):
        if x < 3:
            return 0
        if x in cache:
            return cache[x]
        cmd = ["primecount", str(x - 1)] + (["-t", opt["--threads"]] if opt["--threads"] else [])
        v = int(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.split()[0])
        if opt["--cache"]:
            with lock, open(opt["--cache"], "a") as f:
                f.write(f"{x} {v}\n")
        return v

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        value = dict(zip(points, pool.map(pi, points)))

    ok = bad = nunits = ngpu = total = 0
    spans = []          # confirmed stretches, merged
    for a, b, claimed, n, g in pieces:
        want = value[b] - value[a]
        if want == claimed:
            ok += 1
            nunits += n
            ngpu += g
            total += claimed
            if spans and spans[-1][1] == a:
                spans[-1][1] = b
            else:
                spans.append([a, b])
        else:
            bad += 1
            print(f"WRONG COUNT: [{a},{b}) has {claimed} primes in the log, primecount says {want} "
                  f"(difference {claimed - want}, {n} units, {g} via GPU)")
    for a, b in spans:
        print(f"confirmed [{a:.6g}, {b:.6g})")
    print(f"{ok} pieces confirmed by primecount: {nunits} units ({ngpu} via GPU), {total} primes, "
          f"{len(points)} values of pi{f' ({cached} from the cache)' if cached else ''}; {bad} wrong, {conflicts} conflicts, "
          f"{skipped} units in short stretches skipped")
    sys.exit(0 if bad == 0 and conflicts == 0 and ok > 0 else 1)


if __name__ == "__main__":
    main()
