# oeis_program.py -- compact Python program for the OEIS entry A383505
#
# A383505(n) = least k >= 0 with binomial(k*n, k+1) == -1 (mod n), or -1.
#
# This is the short version of the search for the entry's PROG section; the
# README contains the same code with these comments stripped.  It computes
# a(1..100) except the unknown terms in a few seconds.
#
# Input:   n >= 1
# Returns: a(n) as an int.
# Failure modes:
#   * Never returns if a(n) = -1 or if the least solution is astronomically
#     large: it searches j = 1, 2, 3, ... block by block with no upper limit
#     (e.g. n = 30, 42, 60, 66, 70, 78, 84, 90 -- no solution below 10^10001).
#   * dfs() recurses once per halving, so a solution with j >= 2^~990 would hit
#     Python's default recursion limit (RecursionError); irrelevant for the
#     n that finish in practice.
#   * Requires sympy (factorint).
from sympy import factorint
def A383505(n):
    # k = j*n-1; for p^e || n the base-p digits of A=q*j may not exceed those of
    # S=q*(n*j-1), q=n/p^e (Kummer).  Intervals of j are discarded by top digits.
    if n == 1: return 0
    # F: one entry (p, e, q = n/p^e) per prime power p^e exactly dividing n
    F = [(p, e, n//p**e) for p, e in factorint(n).items()]
    # le(a, s, p): True iff every base-p digit of a is <= the digit of s at the
    # same position, i.e. no carries in base p (Kummer).
    def le(a, s, p):
        while a:
            if a%p > s%p: return False
            a, s = a//p, s//p
        return True
    # ok(lo, hi): False if the leading base-p digits shared by all j in
    # [lo, hi] already violate le() for some p (then no j in the interval can
    # work); True otherwise.  P grows until A and S have the same quotient by P
    # at both ends of the interval, i.e. until only shared digits remain.
    def ok(lo, hi):
        for p, e, q in F:
            A0, A1, S0, S1, P = q*lo, q*hi, q*(n*lo-1), q*(n*hi-1), 1
            while A0//P != A1//P or S0//P != S1//P: P *= p
            if not le(A0//P, S0//P, p): return False
        return True
    # f(N, p, pe): N! with all factors p removed, mod pe = p^e.  w is the
    # product of the units mod p^e (-1, except +1 for p = 2 and p^e >= 8).
    def f(N, p, pe):  # N! with the factors p removed, mod p^e
        x, w = 1, pow(-1, 0 if p == 2 and pe > 4 else 1, pe)
        while N:
            x = x*pow(w, N//pe, pe) % pe
            for i in range(1, N%pe+1):
                if i%p: x = x*i % pe
            N //= p
        return x
    # good(j): exact test that binomial(k*n, k+1) == -1 mod every p^e || n for
    # k = j*n-1 (only called when ok(j, j) holds, so there are no carries and
    # the binomial is p^0 * f(m)/(f(r) f(m-r)) mod p^e).
    def good(j):
        k = j*n-1; m, r = k*n, k+1
        return all(f(m, p, p**e)*pow(f(r, p, p**e)*f(m-r, p, p**e), -1, p**e) % p**e == p**e-1 for p, e, q in F)
    # dfs(lo, hi): least j in [lo, hi] with good(j), or None; halves the
    # interval and searches the left half first, so the first hit is the least.
    def dfs(lo, hi):
        if not ok(lo, hi): return None
        if lo == hi: return lo if good(lo) else None
        mid = (lo+hi)//2
        return dfs(lo, mid) or dfs(mid+1, hi)
    # blocks [2^b, 2^(b+1)) in increasing order
    b = 0
    while True:
        j = dfs(1<<b, (2<<b)-1)
        if j: return j*n-1
        b += 1
