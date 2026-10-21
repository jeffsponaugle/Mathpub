#!/usr/bin/env python3
"""Close the gap between gapsieve's clamped --end and 2^64.

Lists every prime in [2^64 - W - 1000, 2^64 + 1000] with a Miller-Rabin test
that is deterministic below 3.3e24 (bases = the first 13 primes), then checks
every start p in [2^64 - W, 2^64) for an increasing chain of >= L primes
(gaps 2, 4, ..., 2(L-1)) and a decreasing L-prime pattern (gaps 2(L-1), ...,
4, 2).  Chains that start below 2^64 may end above it; that is the point.
usage: tail_check.py [L] [W]

Why it exists
-------------
The searches below 2^64 used a 64-bit build of gapsieve, which could only
check a start whose whole chain stayed below 2^64.  So its last pieces
stopped 9,507 short of 2^64 for increasing chains (it follows a chain up to
80 primes past the 17 to report its length) and 273 short for decreasing
ones.  This script covers the last W starts below 2^64 (a million by
default) independently of gapsieve, so no start below 2^64 is left
unchecked.  (Today's gapsieve uses 128-bit arithmetic and has no such gap.)

When it was run with the defaults (L = 17, W = 10^6), it agreed with
primesieve on all 22,495 primes below 2^64, found the largest 64-bit prime
2^64 - 59, and found at most 3 primes in an increasing chain and at most 4 in
a prefix of the 17-prime decreasing pattern: no chain of either shape.

How it works
------------
1. Sieve the window [2^64 - W - 1000, 2^64 + 1000] by the odd primes below
   20000, and test the survivors with is_prime().  The 1000 extra below and
   above leave room for a chain starting in [2^64 - W, 2^64) to run to its
   end and for the prime after it.
2. Cross-check the primes below 2^64 against the primesieve command-line tool
   (which handles numbers up to 2^64 - 1): the two lists must be identical.
3. For every prime p in [2^64 - W, 2^64), measure the increasing chain
   starting at p and the longest prefix of the L-prime decreasing pattern
   starting at p, and report the longest of each.

Arguments
---------
L  chain length in primes (default 17, for the a(16) terms)
W  how many numbers below 2^64 to cover (default 10**6)

Output
------
The number of primes in the window, the primes on either side of 2^64,
primesieve's agreement, the longest chains found, and a verdict line.

Failure modes
-------------
  * Needs the primesieve command (`primesieve`) on the PATH: otherwise
    FileNotFoundError; a non-zero exit from it raises CalledProcessError.
  * If Miller-Rabin and primesieve disagree, an AssertionError stops the run.
  * `assert i + m < n` fails if an increasing chain could run past the top of
    the window; the decreasing scan would raise IndexError the same way.
    With the 1000 margin that needs L of about 30 or more.
  * Exit status 0 when there is no chain of either shape, 1 when it finds
    one ("FOUND A CHAIN"), so a script can tell.
  * Memory is about W + 2000 bytes for the sieve plus the list of primes.
"""
import subprocess
import sys

L = int(sys.argv[1]) if len(sys.argv) > 1 else 17       # chain length, primes
W = int(sys.argv[2]) if len(sys.argv) > 2 else 10**6    # starts covered below 2^64
T = 2**64
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)


def is_prime(n):
    """Deterministic Miller-Rabin primality test for n < 3.3e24.

    Uses the first 13 primes as bases; no composite below
    3,317,044,064,679,887,385,961,981 is a strong pseudoprime to all of them.

    Args:
        n: the integer to test.

    Returns:
        True if n is prime, False otherwise (n < 2 is not prime; n equal to
        a base is prime).

    Failure modes:
        None in this script's range (around 2^64).  Above 3.3e24 it would
        only be a probable-prime test.
    """
    if n < 2:
        return False
    # trial division by the bases (also catches n equal to a base)
    for b in BASES:
        if n % b == 0:
            return n == b
    # n - 1 = d * 2^s with d odd
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False        # a is a witness: n is composite
    return True


lo, hi = T - W - 1000, T + 1000
# trial-sieve the window by small primes, then test the survivors
small = [q for q in range(3, 20000, 2) if all(q % r for r in range(3, int(q**0.5) + 1, 2))]
comp = bytearray(hi - lo + 1)   # comp[i] = 1: lo + i has a factor below 20000
for q in small:
    for x in range((-lo) % q, hi - lo + 1, q):
        comp[x] = 1
# survivors that are odd and pass Miller-Rabin: every prime in [lo, hi]
primes = [lo + i for i in range(0, hi - lo + 1)
          if not comp[i] and (lo + i) % 2 and is_prime(lo + i)]
print(f"{len(primes)} primes in [2^64 - {T - lo}, 2^64 + {hi - T}]")
below = [p for p in primes if p < T]
print(f"largest below 2^64: 2^64 - {T - below[-1]}; "
      f"smallest above: 2^64 + {primes[len(below)] - T}")

# primesieve lists the part below 2^64 exactly: the two lists must agree
ps = subprocess.run(["primesieve", str(lo), str(T - 1), "-p"],
                    capture_output=True, text=True, check=True).stdout
assert [int(x) for x in ps.split()] == below, "Miller-Rabin disagrees with primesieve"
print(f"primesieve agrees on all {len(below)} primes below 2^64")

# best_* = (length in primes, start); max() keeps the longest, then the
# largest start among equals
best_inc = best_dec = (0, None)
n = len(primes)
for i, p in enumerate(primes):
    if not T - W <= p < T:
        continue
    m = 1                       # increasing chain from p
    # gap k of the chain (from member k-1 to member k) must be 2k
    while i + m < n and primes[i + m] - primes[i + m - 1] == 2 * m:
        m += 1
    assert i + m < n            # the chain ended inside the window
    best_inc = max(best_inc, (m, p))
    # longest decreasing run p, p+2(L-1), ... matching the L-prime pattern
    j = 0
    while j < L - 1 and primes[i + j + 1] - primes[i + j] == 2 * (L - 1 - j):
        j += 1
    best_dec = max(best_dec, (j + 1, p))    # j matching gaps = j + 1 primes
print(f"starts in [2^64 - {W}, 2^64): longest increasing chain {best_inc[0]} "
      f"primes (at 2^64 - {T - best_inc[1]}); longest prefix of the "
      f"{L}-prime decreasing pattern {best_dec[0]} (at 2^64 - {T - best_dec[1]})")
found = best_inc[0] >= L or best_dec[0] >= L
print(f"FOUND A CHAIN of length {L}" if found
      else f"no chain of length {L} of either shape")
sys.exit(1 if found else 0)
