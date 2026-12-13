#!/usr/bin/env python3
"""Compare the output files of `gilbreath unit LO HI` (CPU path) in DIR with the lines of a log.

    compare_units.py DIR LOG

Every field the two share must be equal: hi, primes, first, last, maxgap, maxgap_p, lastbad,
psum, sumD, badD, exc1, excD (lastbad_p is reported differently by the two paths, by design).
Exit status 0 only if every file was compared and agrees.
"""
import glob
import re
import sys

d, logpath = sys.argv[1], sys.argv[2]
log = {}
for line in open(logpath):
    if line.startswith("U "):
        kv = dict(t.split("=", 1) for t in line.split()[1:] if "=" in t)
        log[int(kv["lo"])] = kv
n = bad = 0
for f in sorted(glob.glob(d + "/unit_*.txt")):
    t = open(f).read()
    m = re.search(r"unit \[(\d+), (\d+)\)", t)
    if not m or "certified clean up to row 2112: yes" not in t:
        print(f"{f}: no complete result")
        bad += 1
        continue
    lo = int(m.group(1))
    pf = re.search(r"\(first (\d+), last (\d+)\)", t)
    mg = re.search(r"max gap (\d+) after (\d+)", t)
    cpu = {
        "hi": m.group(2),
        "primes": re.search(r"^\s*primes (\d+) \(first", t, re.M).group(1),
        "first": pf.group(1),
        "last": pf.group(2),
        "maxgap": mg.group(1),
        "maxgap_p": mg.group(2),
        "lastbad": re.search(r"last row with d>2: (\d+)", t).group(1),
        "psum": re.search(r"psum=(\d+)", t).group(1),
        "sumD": re.search(r"sumD=(\d+)", t).group(1),
        "badD": re.search(r"bad at row D: (\d+)", t).group(1),
        "exc1": re.search(r"exceptions: (\d+) gaps", t).group(1),
        "excD": re.search(r", (\d+) row-D values", t).group(1),
    }
    g = log.get(lo)
    if g is None:
        print(f"[{lo}, {cpu['hi']}): not in the log")
        bad += 1
        continue
    diff = [k for k in cpu if cpu[k] != g.get(k)]
    n += 1
    bad += bool(diff)
    print(f"[{lo}, {cpu['hi']}) {g.get('via', 'cpu')} in the log: primes {cpu['primes']}, lastbad {cpu['lastbad']}, max gap {cpu['maxgap']}: "
          + ("all 12 fields equal" if not diff else f"DIFFERENT: {diff}"))
print(f"RESULT {n} units compared, {bad} problems")
sys.exit(0 if n > 0 and bad == 0 else 1)
