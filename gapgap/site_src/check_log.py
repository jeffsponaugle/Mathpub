#!/usr/bin/env python3
"""check_log.py -- check the published unit lines of the Gilbreath search for consistency.

    python3 check_log.py units-*.log.gz --pi pi_1e13.txt

Plain Python 3, no packages.  It reads the unit lines (gzip or plain text, files in any
order) and checks that

  * every unit is 10^11 numbers long and the units cover [0, B) without gap or overlap,
  * every line is certified (ok=1) down to its row kmax, and no depth comes near kmax,
  * the prime counts, added up from 0, equal the value of pi(x) at every x listed in
    the table given with --pi (multiples of 10^13 up to 10^17 and of 10^14 above,
    computed with primecount).

It then prints B, the number of primes below B, the largest gap and the depth G with
its place.  Nothing about the primes is recomputed here: this shows that the published
record is complete and agrees with the table of pi(x).  The table itself can be checked
with primecount, single units with primesieve, and the depths with check_depth.py.
"""
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Jeff Sponaugle
#
# Permission is hereby granted, free of charge, to any person obtaining a copy of this software
# and associated documentation files (the "Software"), to deal in the Software without
# restriction, including without limitation the rights to use, copy, modify, merge, publish,
# distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the
# Software is furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all copies or
# substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING
# BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
# NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
# DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

import gzip
import sys

UNIT = 10**11


def lines(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("U "):
                yield line


def main(argv):
    pi_path = None
    files = []
    it = iter(argv)
    for a in it:
        if a == "--pi":
            pi_path = next(it)
        else:
            files.append(a)
    if not files:
        print(__doc__)
        return 2
    units = {}
    for path in files:
        for line in lines(path):
            kv = dict(f.split("=", 1) for f in line.split()[1:] if "=" in f)
            lo = int(kv["lo"])
            if lo in units:
                print(f"unit {lo} occurs twice")
                return 1
            if int(kv["hi"]) != lo + UNIT or kv["ok"] != "1":
                print(f"unit {lo}: not a certified unit of 10^11 numbers")
                return 1
            if int(kv["lastbad"]) + 64 >= int(kv["kmax"]):
                print(f"unit {lo}: depth {kv['lastbad']} too close to the limit {kv['kmax']}")
                return 1
            units[lo] = (int(kv["primes"]), int(kv["maxgap"]), int(kv["maxgap_p"]),
                         int(kv["lastbad"]), int(kv["lastbad_p"]))
    n = len(units)
    missing = [i * UNIT for i in range(n) if i * UNIT not in units]
    if missing:
        print(f"not contiguous from 0: the unit at {missing[0]} is missing")
        return 1
    bound = n * UNIT
    want = {}
    if pi_path:
        for line in open(pi_path):
            f = line.split("#")[0].split()
            if len(f) >= 2:
                want[int(f[0])] = int(f[1])
    total = compared = 0
    gap = (0, 0)
    deep = (-1, 0)
    for i in range(n):
        primes, maxgap, maxgap_p, lastbad, lastbad_p = units[i * UNIT]
        total += primes
        gap = max(gap, (maxgap, -maxgap_p))
        if lastbad > deep[0]:
            deep = (lastbad, lastbad_p)
        x = (i + 1) * UNIT
        if x in want:
            compared += 1
            if want[x] != total:
                print(f"pi({x}): the units give {total}, the table says {want[x]}")
                return 1
    print(f"{n} units, all certified, contiguous: every prime below {bound}")
    print(f"number of primes below {bound}: {total}")
    if pi_path:
        print(f"prime counts equal to the table at all {compared} listed values of x up to {bound}")
    print(f"largest gap: {gap[0]} after the prime {-gap[1]}")
    print(f"depth G = {deep[0] + 1}: the last row with a term above 2 is row {deep[0]}, near {deep[1]}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
