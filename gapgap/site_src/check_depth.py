#!/usr/bin/env python3
"""check_depth.py -- how deep does the triangle of absolute differences stay "alive"
near a given prime?  A small, independent check for the depth records of the
Gilbreath search.  Plain Python 3, no packages, no data files.

    python3 check_depth.py 43841547845541059          one place
    python3 check_depth.py --table records.txt        every line of the published table
    python3 check_depth.py --self-test                two classical values

What it does.  It finds the primes within RADIUS (default 100000) of the given number
with a Miller-Rabin test that is proven exact far beyond 64 bits, writes them in a row,
and replaces the row by the absolute differences of neighbours until a row contains
nothing larger than 2.  The number of that row is printed as G; row G-1 is the last one
with a term above 2, and the prime in whose column that term stands is printed too.

What it proves.  Entry k of a column depends only on the prime of that column and the k
primes after it, so every entry of this small triangle is an entry of the full triangle
of all primes, unchanged.  A term above 2 found here in row G-1 is therefore really
there: the triangle of the primes has depth at least G at this place.  What it does not
prove is that no deeper place exists elsewhere; that is what the full run establishes.

Speed: one or two seconds per place near 10^17.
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

import sys

SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
                73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151)
# Miller-Rabin with the first twelve primes as bases is exact for n < 3.3 * 10^24
# (Sorenson and Webster, Math. Comp. 86 (2017), 985-1003).
MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
MR_LIMIT = 3317044064679887385961981


def is_prime(n):
    if n < 2:
        return False
    for q in SMALL_PRIMES:
        if n % q == 0:
            return n == q
    if n >= MR_LIMIT:
        raise ValueError("number too large for this test")
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_between(a, b):
    """All primes p with a <= p <= b."""
    out = [2] if a <= 2 <= b else []
    n = max(a, 3) | 1
    while n <= b:
        if is_prime(n):
            out.append(n)
        n += 2
    return out


def depth(primes):
    """Rows of absolute differences of the given consecutive primes (row 0).
    Returns (G, column): G is the first row without a term above 2, and column is the
    index of the leftmost term above 2 in row G-1 (None if G = 1).
    Once a row has no term above 2, no later row has one, because |a - b| <= max(a, b)."""
    row = [q - p for p, q in zip(primes, primes[1:])]
    k, column = 1, None
    while row and max(row) > 2:
        column = next(i for i, v in enumerate(row) if v > 2)
        row = [abs(x - y) for x, y in zip(row, row[1:])]
        k += 1
    return k, column


def check(p, radius=100000):
    """Local depth near p.  Returns a dict with the numbers that are printed."""
    P = primes_between(max(2, p - radius), p + radius)
    if len(P) < 3:
        raise ValueError("no primes in the window")
    G, col = depth(P)
    gap, after = max((q - r, r) for r, q in zip(P, P[1:]))
    return {"p": p, "radius": radius, "primes": len(P), "gap": gap, "gap_after": after,
            "G": G, "column_prime": None if col is None else P[col],
            # the window must reach G-1 primes beyond that column for the entry to be in it;
            # it always does when a row was found, this is only reported for the reader
            "entries_in_row_G": len(P) - G}


def describe(r):
    return (f"{r['p']}: {r['primes']} primes within {r['radius']}; largest gap {r['gap']} after "
            f"{r['gap_after']}; last row with a term above 2: row {r['G'] - 1}, in the column of "
            f"the prime {r['column_prime']}; G = {r['G']}")


def check_table(path, radius):
    """Lines of the form  'G  prime'  (further columns are ignored, '#' starts a comment):
    the depth G and the prime in whose column the last term above 2 of row G-1 stands."""
    bad = n = 0
    for line in open(path):
        f = line.split('#')[0].split()
        if len(f) < 2:
            continue
        G, p = int(f[0]), int(f[1])
        r = check(p, radius)
        ok = r["G"] == G and r["column_prime"] == p
        n += 1
        bad += not ok
        print(("ok     " if ok else "DIFFERS") + f"  G = {G} at {p}" +
              ("" if ok else f"   (found G = {r['G']} at {r['column_prime']})"), flush=True)
    print(f"{n} places checked, {bad} differ")
    return bad == 0


def self_test():
    # is_prime against a plain sieve
    N = 200000
    sieve = bytearray([1]) * (N + 1)
    sieve[0:2] = b"\0\0"
    for i in range(2, int(N ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    assert all(is_prime(i) == bool(sieve[i]) for i in range(N + 1)), "is_prime is wrong"
    # the first rows: 2 3 5 7 11 13 ... -> every row starts with 1
    row = primes_between(2, 2000)
    for _ in range(len(row) - 1):
        row = [abs(x - y) for x, y in zip(row, row[1:])]
        assert row[0] == 1
    # two values from the literature: Odlyzko (1993), G = 635 at the gap of 674 after
    # 7177162611713, and 969 at the maximal gap of 1132 after 1693182318746371
    for p, G in ((7177162611713, 635), (1693182318746371, 969)):
        r = check(p)
        print(describe(r))
        assert r["G"] == G, f"expected G = {G}"
    print("self-test passed")
    return True


def main(argv):
    radius = 100000
    args = []
    it = iter(argv)
    for a in it:
        if a == "--radius":
            radius = int(float(next(it)))
        else:
            args.append(a)
    if not args or args[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if args[0] == "--self-test":
        return 0 if self_test() else 1
    if args[0] == "--table":
        return 0 if check_table(args[1], radius) else 1
    for a in args:
        print(describe(check(int(float(a)) if "e" in a.lower() else int(a), radius)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
