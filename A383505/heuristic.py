#!/usr/bin/env python3
"""
heuristic.py -- growth exponents of the digit conditions, and the sum Sigma
==========================================================================

For a prime p | n, call k "p-good" if p does not divide binomial(k*n, k+1).
By Kummer's theorem this means: every base-p digit of k+1 is <= the digit of
k*n in the same position.  Reading the digits d of k from the bottom, the
digit of k*n at a position is c mod p, where c is the carry coming in from
the lower positions of the product k*n (because p | n, the term n*d adds
nothing to that digit).  So "p-good" is recognised by a finite automaton:

    states    c = 0 .. n-1   (the carry of n*k)
    step      from state c, a digit d of k is allowed iff d <= c mod p;
              the next state is (n/p)*d + floor(c/p)

(the digits of k+1 equal those of k except in the lowest run of p-1's, which
does not affect growth rates).  The number of p-good k below K grows like
K^delta_p with delta_p = log_p(lambda_p), lambda_p being the spectral radius
(largest eigenvalue) of this automaton's transition matrix.

If the conditions for different primes behaved independently, the number of
k <= K that are p-good for every p | n would grow like K^(1 - Sigma) with

    Sigma = sum over p | n of (1 - delta_p).

Sigma > 1 suggests only finitely many solutions (all at small k, if any);
Sigma < 1 suggests infinitely many.  For n = 30, Sigma = 1.2239.

Usage
-----
    python3 heuristic.py n [n ...]
prints, for each n, lambda_p and delta_p for every prime p | n and Sigma.

Failure modes / cost
--------------------
* Power iteration costs O(n * p) per step for up to `max_iter` steps, so very
  large n (thousands) with a large prime factor is slow.
* The result is a numerical estimate (about 6 significant digits); it
  converges slowly if the matrix has several eigenvalues of similar size.
"""
import math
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


def carry_automaton(n, p):
    """
    Transition lists of the p-good automaton for n (p must divide n).

    Input:   n >= 2, prime p | n
    Returns: list T with T[c] = list of next states from state c, one entry
             per allowed digit d = 0 .. c mod p (duplicates count separately).
    """
    return [[(n // p) * d + c // p for d in range(c % p + 1)] for c in range(n)]


def growth_rate(n, p, max_iter=6000, chunk=250, tol=1e-9):
    """
    Spectral radius lambda_p of the p-good automaton, by power iteration.

    Inputs:  n, p as for carry_automaton; iteration controls
    Returns: lambda_p (float)
    Method:  start from the all-ones vector (it has a positive component
             along the dominant eigenvector of a non-negative matrix), apply
             the matrix repeatedly, renormalise by the maximum each step, and
             average the logarithmic growth over the most recent chunk of
             steps.  Averaging also handles periodic (imprimitive) matrices,
             where the per-step growth oscillates.  Stops when two successive
             chunk averages agree to `tol` or after max_iter steps.
    """
    trans = carry_automaton(n, p)
    v = [1.0] * n
    logs = []
    prev = None
    for it in range(1, max_iter + 1):
        w = [0.0] * n
        for c in range(n):
            vc = v[c]
            if vc:
                for c2 in trans[c]:
                    w[c2] += vc
        s = max(w)
        logs.append(math.log(s))
        v = [x / s for x in w]
        if it % chunk == 0 and it >= 2 * chunk:
            avg = sum(logs[-chunk:]) / chunk
            if prev is not None and abs(avg - prev) < tol:
                break
            prev = avg
    return math.exp(sum(logs[-chunk:]) / chunk)


def exponents(n):
    """
    Growth data for every prime of n.

    Input:   n >= 2
    Returns: (rows, Sigma) where rows is a list of (p, lambda_p, delta_p,
             sigma_p = 1 - delta_p), one per prime p | n, and Sigma is the sum
             of the sigma_p.
    """
    rows = []
    for p in sorted(factor(n)):
        lam = growth_rate(n, p)
        delta = math.log(lam, p)
        rows.append((p, lam, delta, 1 - delta))
    return rows, sum(r[3] for r in rows)


def main(argv):
    """Command line: heuristic.py n [n ...] (see the module docstring)."""
    if len(argv) < 2:
        print("usage: heuristic.py n [n ...]", file=sys.stderr)
        return 1
    for n in map(int, argv[1:]):
        if n < 2:
            print(n, "n must be >= 2", file=sys.stderr)
            continue
        rows, sigma = exponents(n)
        parts = "; ".join(f"p={p}: lambda={lam:.4f} delta={d:.4f}" for p, lam, d, s in rows)
        print(f"{n}: Sigma={sigma:.4f}  ({parts})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
