#!/usr/bin/env python3
"""
combine_totals.py -- add up the output of several `a330308 totals A B` runs that together
cover [0, X] (or any contiguous range) and print the combined sums, so that a running sum
from a sequential scan can be checked against an independent recomputation done in pieces.

Each input file holds the lines written by `totals`:
    # a330308 totals [A, B] ...
    primes N
    T s R2 R5          s = 0: sum p, 1: p^2, 2: p^3 (R2 mod 2^64, R5 mod 5^27)
                       s = 3: p^p             (R2 mod 2^26, R5 mod 5^16)

The ranges must be contiguous and non-overlapping; the script checks that from the
headers.  Output: the prime count, and for every sum S mod 10^18 (10^16 for p^p) by the
Chinese remainder theorem with its number of trailing decimal zeros.

usage: combine_totals.py FILE...
"""
import re
import sys

MOD2 = [2 ** 64, 2 ** 64, 2 ** 64, 2 ** 26]
MOD5 = [5 ** 27, 5 ** 27, 5 ** 27, 5 ** 16]
DIGITS = [18, 18, 18, 16]
NAMES = ["p", "p^2", "p^3", "p^p"]


def crt10(r2, r5, m):
    a, b = r2 % 2 ** m, r5 % 5 ** m
    t = ((a - b) * pow(5 ** m, -1, 2 ** m)) % 2 ** m
    return b + 5 ** m * t


def tz(x, cap):
    if x == 0:
        return cap
    n = 0
    while x % 10 == 0:
        x //= 10
        n += 1
    return n


def main(files):
    ranges, primes, r2, r5 = [], 0, [0] * 4, [0] * 4
    have = [False] * 4
    for f in files:
        txt = open(f).read()
        m = re.search(r"# a330308 totals \[(\d+), (\d+)\]", txt)
        if not m or "# totals [" not in txt or " complete " not in txt:
            sys.exit(f"{f}: not a completed totals run")
        ranges.append((int(m.group(1)), int(m.group(2)), f))
        primes += int(re.search(r"^primes (\d+)$", txt, re.M).group(1))
        for s, a, b in re.findall(r"^T (\d) (\d+) (\d+)$", txt, re.M):
            s = int(s)
            r2[s] = (r2[s] + int(a)) % MOD2[s]
            r5[s] = (r5[s] + int(b)) % MOD5[s]
            have[s] = True
    ranges.sort()
    for (a0, b0, f0), (a1, b1, f1) in zip(ranges, ranges[1:]):
        if a1 != b0 + 1:
            sys.exit(f"ranges do not join: [{a0}, {b0}] ({f0}) and [{a1}, {b1}] ({f1})")
    print(f"# combined [{ranges[0][0]}, {ranges[-1][1]}] from {len(files)} pieces")
    for a, b, f in ranges:
        print(f"#   [{a}, {b}]  {f}")
    print(f"primes {primes}")
    for s in range(4):
        if not have[s]:
            continue
        d = crt10(r2[s], r5[s], DIGITS[s])
        print(f"sum of {NAMES[s]}: mod 10^{DIGITS[s]} = {d:0{DIGITS[s]}d}  "
              f"(mod 2^{MOD2[s].bit_length() - 1} = {r2[s]}, mod 5^{27 if s < 3 else 16} = {r5[s]})  "
              f"trailing zeros {tz(d, DIGITS[s])}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    main(sys.argv[1:])
