#!/usr/bin/env python3
"""
bottomup.py -- independent minimality check by bottom-up enumeration
====================================================================

For n >= 2, a solution of A383505 has k = j*n - 1, and for every p^e || n
(with q = n/p^e) every base-p digit of A = q*j must be <= the digit of
S = q*(n*j - 1) in the same position (Kummer's theorem: no carries).  Call
such j "carry-free".

The main search (a383505.c / a383505.py) finds carry-free j *top-down*, from
the leading digits.  This module finds them *bottom-up*, from the lowest
digits: the lowest t base-p digits of A and S depend only on j mod p^t, so
the residues j mod p0^t that pass the test for one prime p0 can be extended
digit by digit, discarding a residue class as soon as one of its low digits
fails.  The survivors below the bound are then tested for the other primes.
This is a completely different pruning, so agreement between the two methods
on the list of carry-free j below a found solution is an independent check
that the found solution is the least one.

Usage
-----
    python3 bottomup.py n J
prints every carry-free j with 1 <= j < J, one per line, in increasing order.

Cost and failure modes
----------------------
* The work grows like J^(log_p0(lambda)) with lambda the growth rate of the
  p0-condition (about J^0.53 for p0 = 2); practical up to J ~ 10^14 in pure
  Python.  Beyond that it is simply too slow (no error, just time).
* Memory holds the DFS stack (small) and the output list.
"""
import sys


def factor(n):
    """
    Prime factorisation by trial division.

    Input:   n >= 1
    Returns: dict {p: e} with n = prod p^e
    """
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def nocarry(a, s, p):
    """
    Digit-wise domination in base p.

    Input:   a, s >= 0; base p >= 2
    Returns: True iff every base-p digit of a is <= the digit of s at the same
             position, i.e. adding a and s - a in base p has no carries.
    """
    while a:
        if a % p > s % p:
            return False
        a //= p
        s //= p
    return True


def carry_free_below(n, J):
    """
    All carry-free j in [1, J), found from the lowest digits upward.

    Inputs:  n >= 2, J >= 1
    Returns: sorted list of every j with 1 <= j < J that is carry-free for
             every prime p | n.
    Method:  let p0 be the smallest prime of n (its condition prunes the most
             per digit).  A stack holds pairs (t, r) where r = j mod p0^t and
             the lowest t base-p0 digits of A and S have been checked.  A pair
             is extended by each next digit d of j (r -> r + d*p0^t) whose new
             digit of A is <= the new digit of S.  Once p0^t >= J the residue
             r itself is the only candidate j < J; it is checked completely
             for p0 and for every other prime.
    Why it is complete: a residue class is only discarded when one of its low
             digits violates the condition, and those digits are the same for
             every j in the class.
    """
    f = factor(n)
    conds = [(p, n // p ** e) for p, e in f.items()]
    p0, q0 = min(conds)  # enumerate in the smallest prime's base
    others = [(p, q) for p, q in conds if p != p0]
    out = []
    stack = [(0, 0)]
    while stack:
        t, r = stack.pop()
        M = p0 ** t
        if M >= J:
            j = r
            if 1 <= j < J and nocarry(q0 * j, q0 * (n * j - 1), p0) and \
                    all(nocarry(q * j, q * (n * j - 1), p) for p, q in others):
                out.append(j)
            continue
        for d in range(p0):
            r2 = r + d * M
            M2 = M * p0
            a = (q0 * r2) % M2 // M            # digit t of A for every j == r2 (mod p0^(t+1))
            s = (q0 * (n * r2 - 1)) % M2 // M  # digit t of S, same residue class
            if a <= s:
                stack.append((t + 1, r2))
    return sorted(out)


def main(argv):
    """Command line: bottomup.py n J (see the module docstring)."""
    if len(argv) < 3:
        print("usage: bottomup.py n J   (prints every carry-free j in [1, J))", file=sys.stderr)
        return 1
    n, J = int(argv[1]), int(argv[2])
    if n < 2 or J < 1:
        print("need n >= 2 and J >= 1", file=sys.stderr)
        return 1
    for j in carry_free_below(n, J):
        print(j)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
