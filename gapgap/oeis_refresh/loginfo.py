#!/usr/bin/env python3
"""Merge gilbreath logs, check them, and write one line per unit of the gap-free prefix.

    loginfo.py OUTDIR [--to X] [--sample-from Y] LOG [LOG ...]

Reads every 'U' line of the logs; a last line without its line end is still being written and
is skipped.  A unit that occurs more than once (two machines, or the GPU and the CPU path) must
have the same results each time.  The one field that may differ is lastbad_p: the verifier calls
it "a prime shortly before the column", and on the CPU path it is the start of a batch of primes,
which depends on the machine.  Two computations of a unit must name places within 10^6 of each
other.  Units are the run's units of 10^11, [i*10^11, (i+1)*10^11); a U line for any other
interval is reported as a problem (the run's milestone.sh makes the same demand).  To stay small
at 10^7 units, the first pass keeps only where each line is (log and byte offset), and the lines
are read again when they are needed.  Writes to OUTDIR:
    below.log    one line per unit of the gap-free certified prefix from 0 (cut at --to),
                 sorted; where a unit exists from both paths, the CPU line is kept
    sample.txt   GPU-only units at or above Y (default 1e15) worth recomputing on a CPU: 'lo hi why'
and prints what it found.  Exit status 0 only if nothing is wrong (and the prefix reaches --to).
"""
import heapq
import os
import sys
from array import array

SAME = ("primes", "first", "last", "maxgap", "maxgap_p", "lastbad", "ok", "psum", "sumD", "badD", "exc1", "excD", "D", "kmax")
NEAR = 10 ** 6    # two computations of a unit: how far apart their lastbad_p may be
UNIT = 10 ** 11   # the units of the run
GROW = 1 << 20    # the per-unit arrays grow by this much beyond what is needed


def bound(s):
    return int(float(s)) if "e" in s else int(s)


def parse(line):
    return dict(t.split("=", 1) for t in line.split()[1:] if "=" in t)


def via(kv):
    return kv.get("via", "cpu")


def main():
    a = sys.argv[1:]
    out = a.pop(0)
    to = None
    sample_from = 10 ** 15
    for opt in ("--to", "--sample-from"):
        if opt in a:
            i = a.index(opt)
            v = bound(a[i + 1])
            del a[i:i + 2]
            if opt == "--to":
                to = v
            else:
                sample_from = v
    names = []                       # source names, in the order of the logs
    first_src = array("h")           # unit i: the log in which it was seen first (-1: not seen)
    first_off = array("q")           # and the byte offset of that line there
    extra = {}                       # unit i -> [(log, offset), ...] of its later occurrences
    off_grid = set()                 # (lo, hi) of U lines that are not units of 10^11
    problems = []
    elines = gpu_comments = partial = n_lines = n_units = 0
    per_source = {}
    for s, path in enumerate(a):
        src = os.path.basename(path).replace(".log", "")
        names.append(src)
        with open(path, "rb") as f:
            off = 0
            for line in f:
                pos = off
                off += len(line)
                if not line.endswith(b"\n"):
                    partial += 1
                    continue
                if line.startswith(b"E "):
                    elines += 1
                    print("E line in", src, ":", line.decode(errors="replace").strip()[:200])
                if line.startswith(b"# gpu"):
                    gpu_comments += 1
                    print("gpu comment in", src, ":", line.decode(errors="replace").strip()[:200])
                if not line.startswith(b"U "):
                    continue
                p = line.split(None, 3)
                if len(p) < 4 or not p[1].startswith(b"lo=") or not p[2].startswith(b"hi=") or not p[1][3:].isdigit() or not p[2][3:].isdigit():
                    problems.append(f"a U line in {src} cannot be read: {line.decode(errors='replace').strip()[:120]}")
                    continue
                lo, hi = int(p[1][3:]), int(p[2][3:])
                n_lines += 1
                per_source[src] = per_source.get(src, 0) + 1
                if hi - lo != UNIT or lo % UNIT:
                    if (lo, hi) not in off_grid:
                        off_grid.add((lo, hi))
                        n_units += 1
                        problems.append(f"unit [{lo},{hi}) in {src} is not one of the units of 10^11")
                    continue
                i = lo // UNIT
                if i >= len(first_off):
                    more = i + 1 + GROW - len(first_off)
                    first_src.extend(array("h", [-1]) * more)
                    first_off.extend(array("q", [-1]) * more)
                if first_off[i] < 0:
                    first_src[i] = s
                    first_off[i] = pos
                    n_units += 1
                else:
                    extra.setdefault(i, []).append((s, pos))

    handles = [open(path, "rb", buffering=1 << 16) for path in a]

    def line_at(s, off):
        h = handles[s]
        h.seek(off)
        return h.readline()

    def occurrences(i):
        return [(first_src[i], first_off[i])] + extra.get(i, [])

    # ---------------------------------------------------------------- units computed more than once
    dup = dup_mixed = far = 0
    for i in sorted(extra, key=lambda i: (first_src[i], first_off[i])):     # in the order in which they were first seen
        occ = occurrences(i)
        dup += 1
        kvs = [parse(line_at(s, o).decode()) for s, o in occ]
        dup_mixed += len({via(kv) for kv in kvs}) > 1
        for (s, _), kv in list(zip(occ, kvs))[1:]:
            diff = [f for f in SAME if kv.get(f) != kvs[0].get(f)]
            pa, pb = int(kvs[0].get("lastbad_p", 0)), int(kv.get("lastbad_p", 0))
            far = max(far, abs(pa - pb))
            if (pa == 0) != (pb == 0) or abs(pa - pb) > NEAR:
                diff.append("lastbad_p")
            if diff:
                problems.append(f"unit {(i * UNIT, (i + 1) * UNIT)} differs between {names[occ[0][0]]} and {names[s]} in {diff}")

    # ---------------------------------------------------------------- the gap-free prefix
    x = n_prefix = pi = gpu_count = 0
    gpu_first = None
    maxlast = -1
    records = []                     # (kv, source, times computed) of the units in which the deepest row rises
    c_lo, c_hi = array("q"), array("q")              # the GPU-only units at or above sample_from,
    c_lb, c_mg = array("i"), array("i")              # with their lastbad and maxgap
    os.makedirs(out, exist_ok=True)
    with open(f"{out}/below.log", "wb") as f:
        while True:
            i = x // UNIT                # x is a multiple of UNIT
            if i >= len(first_off) or first_off[i] < 0:
                break
            hi = x + UNIT
            occ = occurrences(i)
            lines = [line_at(s, o) for s, o in occ]
            kvs = [parse(line.decode()) for line in lines]
            if any(kv.get("ok") != "1" for kv in kvs):
                problems.append(f"unit [{x},{hi}) is not certified (ok != 1)")
                break
            if to is not None and hi > to:
                break
            j = next((j for j, kv in enumerate(kvs) if via(kv) == "cpu"), 0)
            kv = kvs[j]
            first, last = int(kv["first"]), int(kv["last"])
            if not (x <= first <= last < hi):
                problems.append(f"unit [{x},{hi}): first/last prime {first}/{last} outside the unit")
            if kv.get("D") != "128" or kv.get("kmax") != "2112":
                problems.append(f"unit [{x},{hi}): D/kmax = {kv.get('D')}/{kv.get('kmax')}")
            pi += int(kv["primes"])
            if via(kv) == "gpu":
                gpu_count += 1
                if gpu_first is None:
                    gpu_first = x
                if x >= sample_from:
                    c_lo.append(x)
                    c_hi.append(hi)
                    c_lb.append(int(kv["lastbad"]))
                    c_mg.append(int(kv["maxgap"]))
            if int(kv["lastbad"]) > maxlast:
                maxlast = int(kv["lastbad"])
                records.append((kv, names[occ[j][0]], len(occ)))
            f.write(lines[j])
            n_prefix += 1
            x = hi
    for h in handles:
        h.close()
    X = x
    if to is not None and X != to:
        problems.append(f"the gap-free certified prefix ends at {X}, short of --to {to}")

    print(f"{n_lines} U lines, {n_units} different units, {dup} computed more than once"
          f" ({dup_mixed} of those by both the CPU and the GPU path; their lastbad_p lie at most {far} apart)")
    print("U lines per log: " + ", ".join(f"{k} {v}" for k, v in sorted(per_source.items())))
    print(f"E lines: {elines}; '# gpu' comment lines (units the GPU path gave back): {gpu_comments}; unfinished last lines skipped: {partial}")
    print(f"gap-free certified prefix: [0, {X}) in {n_prefix} units, {pi} primes, deepest row with a term > 2: {maxlast}")
    print(f"units of the prefix known only through the GPU path: {gpu_count}" + (f" (first at {gpu_first})" if gpu_count else ""))
    print("record steps (G = lastbad + 1):")
    for kv, src, times in records[-12:]:
        print(f"   G={int(kv['lastbad']) + 1} in [{kv['lo']},{kv['hi']}) near {kv['lastbad_p']}, unit max gap {kv['maxgap']} after {kv['maxgap_p']},"
              f" {via(kv)} on {src}" + (f", also computed {times - 1} more time(s)" if times > 1 else ""))

    # ---------------------------------------------------------------- GPU-only units worth a CPU recomputation
    # (the six deepest and the six with the largest gap, ties to the lower unit, and eight spread evenly)
    pick = {}
    for kv, _, _ in records:
        if via(kv) == "gpu" and int(kv["lo"]) >= sample_from:
            pick.setdefault(int(kv["lo"]), (int(kv["hi"]), "record", int(kv["lastbad"]), int(kv["maxgap"])))
    n = len(c_lo)
    for k in heapq.nsmallest(6, range(n), key=lambda k: (-c_lb[k], k)):
        pick.setdefault(c_lo[k], (c_hi[k], "deep", c_lb[k], c_mg[k]))
    for k in heapq.nsmallest(6, range(n), key=lambda k: (-c_mg[k], k)):
        pick.setdefault(c_lo[k], (c_hi[k], "gap", c_lb[k], c_mg[k]))
    if n:
        for j in range(8):
            k = (2 * j + 1) * n // 16
            pick.setdefault(c_lo[k], (c_hi[k], "spread", c_lb[k], c_mg[k]))
    with open(f"{out}/sample.txt", "w") as f:
        for lo in sorted(pick):
            hi, why, lastbad, maxgap = pick[lo]
            f.write(f"{lo} {hi} {why} lastbad={lastbad} maxgap={maxgap}\n")
    print(f"sample.txt: {len(pick)} GPU-only units at or above {sample_from} to recompute on a CPU")

    if problems:
        print(f"{len(problems)} PROBLEM(S):")
        for p in problems[:40]:
            print("   " + p)
        sys.exit(1)
    print("no problems found")


if __name__ == "__main__":
    main()
