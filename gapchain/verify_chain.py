#!/usr/bin/env python3
"""Independent check of a chain of L primes with decreasing gaps (A263049,
the default) or increasing gaps (A016045, with "inc"): every number from p to
its last member is tested with 13-base Miller-Rabin (deterministic below
3.3e24) and with Baillie-PSW; the primes must be exactly the L members.
Usage: verify_chain.py p L [inc|dec]

What it checks
--------------
A chain of L primes with gaps 2, 4, ..., 2(L-1) (in that order for "inc", or
reversed for the default "dec") spans span = 2 + 4 + ... + 2(L-1) = L(L-1)
numbers past its first prime p.  The script tests every integer in
[p, p + span] twice, with two unrelated primality tests:

  * mr()   -- Miller-Rabin with the 13 smallest prime bases, which is a proof
              of primality for n < 3,317,044,064,679,887,385,961,981
              (about 3.3e24), far above the chains searched (about 3e20);
  * bpsw() -- Baillie-PSW: a base-2 strong test plus a strong Lucas test.
              No composite is known to pass it.

If the two ever disagree, it prints "TESTS DISAGREE" and exits with status 1.
Otherwise it lists the primes it found and their gaps and prints VERIFIED
when the primes in the window are exactly the chain (p itself is prime,
every gap matches, and nothing in between is prime).  Finally it checks
whether the chain is longer than L: an increasing chain can only grow at its
end (a gap of 2L after its last member), a decreasing one only at its start
(a gap of 2L before p).

This is deliberately separate from gapsieve: different language, different
arithmetic (Python's arbitrary-precision integers), and a second primality
test that shares nothing with Miller-Rabin's bases.

Output and exit status
----------------------
Three lines on stdout: the primes and gaps found, VERIFIED or NOT A CHAIN,
and, for a verified chain, the previous (dec) or next (inc) prime with a
yes/no on whether it extends the chain.  Exit status 0 for VERIFIED, 1 for
NOT A CHAIN or when the two tests disagree, so scripts can rely on it.

Failure modes
-------------
  * Missing or non-integer arguments raise IndexError or ValueError (a
    traceback, exit status 1).  A third argument other than "inc" means dec.
  * A window with no prime in it is simply NOT A CHAIN.
  * Above 3.3e24, mr() is no longer a proof, though bpsw() still applies.
  * Needs Python 3.8 or later for pow(2, -1, n) and math.isqrt.
  * Run time grows with span = L(L-1) and the size of p; for L = 18 at 3e20
    it takes a fraction of a second.

Examples
--------
  python3 verify_chain.py 134491669675212201371 17        # A263049 a(16)
  python3 verify_chain.py 254345176718302423991 17 inc    # A016045 a(16)
"""
import math, sys
def mr(n, bases=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)):
    """Miller-Rabin strong probable-prime test of n to each base in bases.

    Writes n - 1 = d * 2^s with d odd; n passes for base a when
    a^d = 1 (mod n) or a^(d*2^r) = n - 1 (mod n) for some 0 <= r < s.

    Args:
        n: the integer to test (any Python int; negatives and 0, 1 are not
            prime).
        bases: the bases to test.  The default, the first 13 primes, makes
            the test deterministic for n < 3.3e24 (no composite below that
            bound passes all 13).  verify_chain.py also calls it with (2,)
            for the base-2 part of Baillie-PSW.

    Returns:
        True if n is prime (or, above 3.3e24 with the default bases, a strong
        probable prime to all of them); False otherwise.  A number equal to
        one of the bases is reported prime by the trial division step.

    Failure modes:
        None for n below the deterministic bound.  With other bases, or above
        3.3e24, a strong pseudoprime to every base would be reported prime.
    """
    if n < 2: return False
    # trial division by the bases also screens out n equal to a base
    for q in bases:
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        # square up to s - 1 times looking for n - 1
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False      # never reached n - 1: a is a witness
    return True
def jacobi(a, n):
    """Jacobi symbol (a/n) by the binary (quadratic reciprocity) algorithm.

    Args:
        a: any integer; it is reduced mod n first, so negative a works.
        n: a positive odd integer.

    Returns:
        -1, 0 or 1.  It is 0 exactly when gcd(a, n) > 1.

    Failure modes:
        The algorithm assumes n is odd and positive.  For even n or n <= 0
        the result is meaningless, and n = 0 raises ZeroDivisionError.
    """
    a %= n; r = 1
    while a:
        # pull out factors of 2: (2/n) = -1 exactly when n = 3 or 5 (mod 8)
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        # reciprocity: swap, with a sign change when both are 3 (mod 4)
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def lucas_strong(n):
    """Strong Lucas probable-prime test with Selfridge's parameters.

    Selfridge's method A: D is the first of 5, -7, 9, -11, 13, ... with
    Jacobi symbol (D/n) = -1; then P = 1 and Q = (1 - D)/4.  With
    n + 1 = d * 2^s (d odd), n passes when U_d = 0 (mod n) or
    V_(d*2^r) = 0 (mod n) for some 0 <= r < s, where U and V are the Lucas
    sequences for P and Q.  U_d and V_d are computed by binary
    exponentiation over the bits of d: a doubling step
    (U_2k = U_k V_k, V_2k = V_k^2 - 2Q^k) for every bit and an add-one step
    (U_k+1 = (P U_k + V_k)/2, V_k+1 = (D U_k + P V_k)/2) for each 1 bit.

    Args:
        n: an odd integer greater than 1 that is not a perfect square.

    Returns:
        True if n is a strong Lucas probable prime; False if it is shown to
        be composite (including when the D search finds a nontrivial common
        factor, Jacobi 0 with |D| != n).

    Failure modes:
        If n is a perfect square, no D has (D/n) = -1 and the D search never
        ends.  bpsw() rules squares out before calling this.  Even n gives
        meaningless Jacobi symbols; bpsw() removes those by trial division.
    """
    D = 5
    while True:
        j = jacobi(D, n)
        if j == -1: break
        if j == 0 and abs(D) != n: return False     # D shares a factor with n
        D = -D - 2 if D > 0 else -D + 2             # 5, -7, 9, -11, ...
    P, Q = 1, (1 - D) // 4
    d, s = n + 1, 0
    while d % 2 == 0: d //= 2; s += 1
    U, V, Qk = 0, 2, 1          # U_0, V_0, Q^0
    for bit in bin(d)[2:]:      # left to right
        U, V = U * V % n, (V * V - 2 * Qk) % n      # double: k -> 2k
        Qk = Qk * Qk % n
        if bit == "1":
            # add one: k -> k+1.  The halving is mod n: an odd value gets n
            # added first, so it is even (and the two forms agree mod n).
            # D can be negative, so U and V may be too; Python's % and //
            # keep that exact.
            U, V = (P * U + V), (D * U + P * V)
            U = (U + n) * pow(2, -1, n) % n if U % 2 else U // 2 % n
            V = (V + n) * pow(2, -1, n) % n if V % 2 else V // 2 % n
            Qk = Qk * Q % n
    if U == 0 or V == 0: return True
    # V_(d*2^r) for r = 1 .. s-1
    for _ in range(s - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0: return True
    return False
def bpsw(n):
    """Baillie-PSW primality test.

    Trial division by the primes up to 37, then a base-2 strong probable-prime
    test, a perfect-square check, and a strong Lucas test.  No composite
    number is known to pass, and none exists below 2^64.

    Args:
        n: the integer to test.

    Returns:
        True if n is prime or a BPSW pseudoprime (none known); False
        otherwise.

    Failure modes:
        Not a proof above 2^64, though no counterexample is known.  Here it
        is the second, independent test beside mr().
    """
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    if not mr(n, (2,)): return False
    if math.isqrt(n) ** 2 == n: return False        # squares would hang the D search
    return lucas_strong(n)
# ---- the check itself: python3 verify_chain.py p L [inc|dec] ----
p = int(sys.argv[1]); L = int(sys.argv[2])
inc = len(sys.argv) > 3 and sys.argv[3] == "inc"
span = (L - 1) * L                      # gaps 2, 4, ..., 2(L-1) in either order
# every number in [p, p + span], by both tests; they must never disagree
primes = []
for n in range(p, p + span + 1):
    a, b = mr(n), bpsw(n)
    if a != b: print("TESTS DISAGREE at", n); sys.exit(1)
    if a: primes.append(n)
gaps = [b - a for a, b in zip(primes, primes[1:])]
want = list(range(2, 2 * L, 2)) if inc else list(range(2 * (L - 1), 0, -2))
print(f"{len(primes)} primes from {p} to {p + span}; gaps {gaps}")
# the window holds exactly the chain: p is prime, and the L primes in it have
# exactly the wanted gaps (so nothing else in between is prime)
ok = bool(primes) and primes[0] == p and gaps == want
print("VERIFIED" if ok else "NOT A CHAIN")
if not ok:
    sys.exit(1)
# is the chain longer?  An increasing chain can only grow at its end (a gap
# of 2L after its last member), a decreasing one only at its start (2L before p)
if inc:
    q = p + span + 1
    while not mr(q): q += 1
    print(f"next prime {q} (gap {q - p - span}); a gap of {2 * L} there would make a longer chain: {'yes' if q - p - span == 2 * L else 'no'}")
else:
    q = p - 1
    while not mr(q): q -= 1
    print(f"previous prime {q} (gap {p - q}); a gap of {2 * L} there would make a longer chain: {'yes' if p - q == 2 * L else 'no'}")
