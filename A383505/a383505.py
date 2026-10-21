#!/usr/bin/env python3
"""
a383505.py -- reference implementation of the A383505 search (pure Python)
=========================================================================

A383505(n) = least k >= 0 such that binomial(k*n, k+1) == -1 (mod n),
             or -1 if no such k exists.

This file implements the same top-down interval search as a383505.c, written
independently and using only Python's built-in integers.  It is slower than
the C program but short enough to read, and it is used to cross-check the C
results (identical answers and identical node counts).

Mathematics (details in README.md)
----------------------------------
* For n >= 2 a solution forces k == -1 (mod n): (k+1)*C(kn, k+1) =
  kn*C(kn-1, k) == 0 (mod n), and C(kn, k+1) must be a unit mod n.  So we
  search j >= 1 with k = j*n - 1, r = k+1 = j*n, m = k*n.
* For every p^e || n, -1 is a unit mod p^e, so by Kummer's theorem adding r
  and m-r in base p has no carries.  With q = n/p^e, A = q*j, S = q*(n*j - 1)
  this means: every base-p digit of A is <= the digit of S ("carry-free").
* For a j that is carry-free for every p | n, C(m, r) mod p^e is computed
  exactly and must be p^e - 1 for every p^e || n.

Search
------
j runs through dyadic blocks [2^b, 2^(b+1)).  An interval [lo, hi] of j is
discarded when, for some p, the base-p digits shared by A(j) (and by S(j))
for all j in the interval already show a digit of A above the digit of S.
Otherwise it is halved, left half first, so the first solution found is the
least one.  Every discarded interval is a proof that it contains no solution.

Command line
------------
    python3 a383505.py N1 [N2 [BITS]]
prints, for N1 <= n <= N2, "n a(n) [nodes=...]" or "n none with j < 2^BITS ..."
(the search covers j < 2^BITS, default 64).
"""
import math
import sys
from functools import lru_cache


# ---------------------------------------------------------------------------
# Number theory helpers
# ---------------------------------------------------------------------------

def factor(n):
    """
    Prime factorisation by trial division.

    Input:   n >= 1
    Returns: dict {p: e} with n = prod p^e ({} for n = 1)
    Cost:    O(sqrt(n)) divisions -- fine for the n used here (n <= ~10^6).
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


@lru_cache(maxsize=None)
def fact_table(p, e):
    """
    Table of p-free partial products modulo p^e.

    Input:   prime p, exponent e >= 1
    Returns: list t of length p^e + 1 with t[x] = product of the integers in
             [1, x] that are not divisible by p, reduced mod p^e.
             t[p^e] is +-1 mod p^e (generalised Wilson theorem).
    Failure: memory/time grow like p^e, so p^e must be moderate (it is the
             prime-power part of n).  Results are cached.
    """
    pe = p ** e
    t = [1] * (pe + 1)
    for i in range(1, pe + 1):
        t[i] = t[i - 1] * (i if i % p else 1) % pe
    return t


def fact_unit(N, p, e):
    """
    p-free part of N! modulo p^e.

    Input:   N >= 0, prime p, e >= 1
    Returns: N! / p^v_p(N!) mod p^e (a unit mod p^e)
    Method:  N! = (product of y <= N, p not dividing y) * p^floor(N/p) *
             floor(N/p)!, applied recursively; the first product is
             t[p^e]^floor(N/p^e) * t[N mod p^e].
    Cost:    O(log_p N) steps.
    """
    pe = p ** e
    t = fact_table(p, e)
    res = 1
    while N:
        res = res * pow(t[pe], N // pe, pe) % pe * t[N % pe] % pe
        N //= p
    return res


def vp_fact(N, p):
    """
    Legendre's formula.

    Input:   N >= 0, prime p
    Returns: v_p(N!) = sum_{i >= 1} floor(N / p^i)
    """
    v = 0
    while N:
        N //= p
        v += N
    return v


def binom_mod_pe(m, r, p, e):
    """
    Binomial coefficient modulo a prime power.

    Input:   integers m, r; prime p; e >= 1
    Returns: C(m, r) mod p^e in [0, p^e); 0 if r < 0 or r > m.
    Method:  v = v_p(C(m, r)) by Legendre's formula; 0 if v >= e, otherwise
             p^v * (m!)_p / ((r!)_p ((m-r)!)_p) mod p^e using fact_unit.
    Cost:    O(log_p m) steps.
    """
    if r < 0 or r > m:
        return 0
    pe = p ** e
    v = vp_fact(m, p) - vp_fact(r, p) - vp_fact(m - r, p)
    if v >= e:
        return 0
    den = fact_unit(r, p, e) * fact_unit(m - r, p, e) % pe
    return fact_unit(m, p, e) * pow(den, -1, pe) * p ** v % pe


def binom_mod(m, r, n):
    """
    Binomial coefficient modulo an arbitrary n >= 1.

    Input:   m, r integers; n >= 1
    Returns: C(m, r) mod n, combining the prime-power residues by the Chinese
             remainder theorem.  Used by brute() only.
    """
    res, mod = 0, 1
    for p, e in factor(n).items():
        pe = p ** e
        c = binom_mod_pe(m, r, p, e)
        t = (c - res) * pow(mod, -1, pe) % pe  # combine res (mod mod) with c (mod pe)
        res += mod * t
        mod *= pe
    return res % n


# ---------------------------------------------------------------------------
# Digit tests used by the search
# ---------------------------------------------------------------------------

def digits_le(a, s, p):
    """
    Digit-wise domination in base p.

    Input:   a, s >= 0 (aligned at the units digit); base p >= 2
    Returns: True iff every base-p digit of a is <= the digit of s at the same
             position (missing digits of a count as 0).  By Kummer's theorem,
             for a <= s this says p does not divide C(s, a).
    Failure: meaningless for negative inputs (never happens in the search).
    """
    if p == 2:
        return a & ~s == 0
    while a:
        if a % p > s % p:
            return False
        a //= p
        s //= p
    return True


def common_shift(x, y, p, pw):
    """
    Number of low base-p digits that are not shared by all of [x, y].

    Input:   0 <= x <= y; base p; pw = list of powers of p with pw[-1] > y
    Returns: the smallest i >= 0 with x // p^i == y // p^i.  Every z in
             [x, y] then has the same base-p digits as x at positions >= i.
    Method:  p = 2: bit length of x XOR y.  Otherwise start from a lower bound
             for the number of base-p digits of y - x (computed with a float
             log, lowered by one for safety, then corrected upwards by exact
             comparisons) and step up until the quotients agree.
    Failure: IndexError if pw does not reach beyond y (Searcher.powers
             guarantees it does).
    """
    d = y - x
    if p == 2:
        return (x ^ y).bit_length()
    i = max(0, int((d.bit_length() - 1) / math.log2(p)) - 1) if d else 0
    while pw[i] <= d:
        i += 1
    while x // pw[i] != y // pw[i]:
        i += 1
    return i


# ---------------------------------------------------------------------------
# The search
# ---------------------------------------------------------------------------

class Searcher:
    """
    Top-down interval search for one n >= 2.

    Attributes:
      n      the sequence index
      f      factorisation {p: e}
      ps     the primes of n, sorted
      np     {p: n / p^e}   (the factor q in A = q*j, S = q*(n*j - 1))
      pw     {p: [p^0, p^1, ...]}  power tables, extended on demand
      nodes  number of intervals examined so far (all dfs() calls)
      leaves number of carry-free single j reached so far
    """

    def __init__(self, n):
        """Input: n >= 2 (n = 1 has no conditions; a() answers it directly)."""
        self.n = n
        self.f = factor(n)
        self.ps = sorted(self.f)
        self.np = {p: n // p ** self.f[p] for p in self.ps}
        self.pw = {}
        self.nodes = 0
        self.leaves = 0

    def powers(self, p, top):
        """
        Power table for base p reaching beyond `top`.

        Input:   prime p, integer top >= 0
        Returns: list [1, p, p^2, ...] whose last two entries both exceed top
                 (cached and extended in place; never shrinks)
        """
        pw = self.pw.setdefault(p, [1])
        while len(pw) < 2 or pw[-2] <= top:
            pw.append(pw[-1] * p)
        return pw

    def interval_ok(self, lo, hi):
        """
        The elimination test for the interval [lo, hi] (1 <= lo <= hi).

        Returns: False = proof that no j in [lo, hi] is carry-free for every
                 prime of n (some prime's shared leading digits show a digit
                 of A above the digit of S);
                 True  = no such proof at this resolution.  For lo == hi the
                 test is complete: True means j is carry-free for every p.
        Why it is sound: A(j) and S(j) increase with j, so their digits at
                 positions >= I (I from common_shift) are the same for all j
                 in the interval.
        """
        n = self.n
        for p in self.ps:
            q = self.np[p]
            Alo, Ahi = q * lo, q * hi
            Slo, Shi = q * (n * lo - 1), q * (n * hi - 1)
            pw = self.powers(p, Shi)
            I = max(common_shift(Alo, Ahi, p, pw), common_shift(Slo, Shi, p, pw))
            if p == 2:
                a, s = Alo >> I, Slo >> I
            else:
                a, s = Alo // pw[I], Slo // pw[I]
            if not digits_le(a, s, p):
                return False
        return True

    def leaf_ok(self, j):
        """
        Full congruence test for one j >= 1.

        Returns: True iff, with k = j*n - 1, C(k*n, k+1) == -1 (mod p^e) for
                 every p^e || n, i.e. C(k*n, k+1) == -1 (mod n).
        """
        n = self.n
        k = j * n - 1
        for p, e in self.f.items():
            if binom_mod_pe(k * n, k + 1, p, e) != p ** e - 1:
                return False
        return True

    def dfs(self, lo, hi):
        """
        Least solution j in [lo, hi] (1 <= lo <= hi), or None.

        Method:  explicit stack of intervals; each one is tested with
                 interval_ok and either discarded or halved, with the left
                 half examined first, so intervals finish in increasing order
                 of j and the first solution found is the least one.
        Side effects: increases self.nodes and self.leaves.
        Cost:    a few operations per interval; the number of intervals is
                 the quantity reported as "nodes".
        """
        stack = [(lo, hi)]
        while stack:
            lo, hi = stack.pop()
            self.nodes += 1
            if not self.interval_ok(lo, hi):
                continue
            if lo == hi:
                self.leaves += 1
                if self.leaf_ok(lo):
                    return lo
                continue
            mid = (lo + hi) // 2
            stack.append((mid + 1, hi))
            stack.append((lo, mid))
        return None

    def search(self, max_bits, verbose=False):
        """
        Least solution j < 2^max_bits, or None.

        Input:   max_bits >= 1; verbose prints per-block progress to stderr
        Method:  dfs() on the blocks [2^b, 2^(b+1)) for b = 0, 1, ... in order.
        Returns: the least j, or None if there is none below 2^max_bits (a
                 proof, since every block was searched exhaustively).
        Note:    there is no time limit; n with huge solutions take long.
        """
        for b in range(max_bits):
            j = self.dfs(1 << b, (1 << (b + 1)) - 1)
            if verbose:
                print(f"  n={self.n} block 2^{b}: nodes so far {self.nodes}", file=sys.stderr)
            if j is not None:
                return j
        return None


def a(n, max_bits=64, verbose=False):
    """
    A383505(n) with the search limited to j < 2^max_bits.

    Input:   n >= 1, max_bits >= 1
    Returns: (k, nodes) where k = a(n) or None if no solution with
             j < 2^max_bits exists (so a(n) >= n*2^max_bits - 1 or a(n) = -1),
             and nodes = number of intervals examined.  a(1) = 0 needs no search.
    """
    if n == 1:
        return 0, 0
    s = Searcher(n)
    j = s.search(max_bits, verbose)
    return (None if j is None else j * n - 1), s.nodes


def brute(n, limit):
    """
    Plain brute force over every k in [0, limit) (no reduction used).

    Returns: the least k < limit with C(k*n, k+1) == -1 (mod n), else None.
    Cost:    O(limit * log k) -- only for small checks.
    """
    for k in range(limit):
        if binom_mod(k * n, k + 1, n) == n - 1:
            return k
    return None


def main(argv):
    """Command line: a383505.py N1 [N2 [BITS]] -- see the module docstring."""
    if len(argv) < 2:
        print(__doc__.strip().splitlines()[0], file=sys.stderr)
        print("usage: a383505.py N1 [N2 [BITS]]", file=sys.stderr)
        return 1
    lo = int(argv[1])
    hi = int(argv[2]) if len(argv) > 2 else lo
    bits = int(argv[3]) if len(argv) > 3 else 64
    if lo < 1 or hi < lo or bits < 1:
        print("need 1 <= N1 <= N2 and BITS >= 1", file=sys.stderr)
        return 1
    for n in range(lo, hi + 1):
        if n == 1:
            print(1, 0, flush=True)
            continue
        res, nodes = a(n, bits)
        print(n, res if res is not None else f"none with j < 2^{bits} (k < {n}*2^{bits})",
              f"[nodes={nodes}]", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
