#!/usr/bin/env python3
"""Independent cross-check of a209933.c (OEIS A209933).

Nothing here shares code with the C program:
  1. brute force from the definition up to 10^6;
  2. the automaton step of the theorem, redone with explicit big-integer
     multiplications d*m (no incremental carries), the 30 digit sets found by
     scanning n mod 2520 instead of from exponents;
  3. the b-file regenerated from the theorem with Python integers, compared
     line by line with b209933.txt, and every term checked against the
     definition through its factorization c * R_j (R_j prime);
  4. the two elementary facts used in the proof (patterns of 12*R_j and
     24*R_j, and the 0 digit in R_j/R_t) checked for j <= 400.

usage: python3 verify.py [b-file]   (default b209933.txt next to this script)
"""
import os
import sys
from collections import Counter


def divisors(n):
    small, large = [], []
    d = 1
    while d * d <= n:
        if n % d == 0:
            small.append(d)
            if d * d != n:
                large.append(n // d)
        d += 1
    return small + large[::-1]


def is_term(n):
    """the definition: every digit of every divisor is nonzero and divides n"""
    for dv in divisors(n):
        for ch in str(dv):
            if ch == "0" or n % int(ch):
                return False
    return True


def digit_filter(n):
    s = str(n)
    return "0" not in s and all(n % int(ch) == 0 for ch in s)


def repunit(j):
    return (10**j - 1) // 9


C = (1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 24)
PRIME_REPUNIT_J = (2, 19, 23, 317, 1031)  # proven primes (A004023)


def predicted(maxdigits):
    out = {15, 48}
    for j in (1,) + PRIME_REPUNIT_J:
        for c in C:
            k = c * repunit(j)
            if len(str(k)) <= maxdigits:
                out.add(k)
    return sorted(out)


def miller_rabin(n, bases):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


ok = True


def check(label, cond):
    global ok
    print(f"  {label:58s} {'OK' if cond else 'FAILED'}")
    ok &= bool(cond)


print("verify.py")

# 1. brute force ----------------------------------------------------------
N = 10**6
brute = [n for n in range(1, N + 1) if digit_filter(n) and is_term(n)]
check(f"brute force to 10^6 = theorem ({len(brute)} terms)", brute == predicted(6))

# 2. automaton step --------------------------------------------------------
sets = {}
for n in range(1, 2521):
    if n % 10 == 0:
        continue  # 10 | n: divisor 10 has a 0 digit
    A = frozenset(d for d in range(1, 10) if n % d == 0)
    sets[A] = 1
sets = sorted(sets, key=lambda A: (len(A), sorted(A)))
check("number of admissible digit sets is 30", len(sets) == 30)


def lcm_of(A):
    from math import lcm
    v = 1
    for d in A:
        v = lcm(v, d)
    return v


def digits_in(x, A):
    return all(int(ch) in A for ch in str(x))


all_sets_ok = True
for A in sets:
    L = lcm_of(A)
    M = divisors(L)
    level = [0]  # all m of the current length j whose low j digits of d*m are in A
    hist = []
    period_found = False
    for j in range(1, 30):
        p = 10**j
        nxt = []
        for r in level:
            for a in sorted(A):
                m = r + a * 10 ** (j - 1)
                if all(digits_in(str((d * m) % p).zfill(j), A) for d in M):
                    nxt.append(m)
        level = nxt
        states = Counter(tuple((d * m) // p for d in M) for m in level)
        accepted = sorted(m for m in level if all(digits_in(d * m, A) for d in M))
        want = []
        if L in C:
            want.append(repunit(j))
        if L == 24 and j == 1:
            want.append(2)
        if L == 15 and j == 1:
            want.append(1)
        if accepted != sorted(want):
            all_sets_ok = False
            print(f"    L={L} j={j}: accepted {accepted} want {want}")
        if hist and states == hist[-1]:
            period_found = True  # fixed point: every later length is the same
            break
        hist.append(states)
    if not period_found:
        all_sets_ok = False
        print(f"    L={L}: no fixed point found")
check("automaton: accepted m = repunits / {2} / {1} / none, fixed pt", all_sets_ok)

# 3. b-file ----------------------------------------------------------------
here = os.path.dirname(os.path.abspath(__file__))
bpath = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "b209933.txt")
rows = []
with open(bpath) as f:
    for line in f:
        line = line.strip()
        if line and not line.startswith("#"):
            i, v = line.split()
            rows.append((int(i), int(v)))
pred = predicted(1000)
check(f"b-file has {len(rows)} lines, indices 1..n", [i for i, _ in rows] == list(range(1, len(rows) + 1)))
check("b-file values = theorem (terms with <= 1000 digits)", [v for _, v in rows] == pred)

small13 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)  # deterministic below 3.3e24
check("R2, R19, R23 prime (deterministic Miller-Rabin)",
      all(miller_rabin(repunit(j), small13) for j in (2, 19, 23)))
check("R317 strong probable prime, 20 bases (a proven prime)",
      miller_rabin(repunit(317), tuple(range(2, 22))))
check("R1031 has 1031 digits (a(58), too long for a b-file)", len(str(repunit(1031))) == 1031)

form = {c * repunit(j): (c, j) for j in (1,) + PRIME_REPUNIT_J for c in C}
defn_ok = True
for k in pred:
    # factorization: k = c * R_j with R_j = 1 or a prime not dividing c
    if k in (15, 48):
        divs = divisors(k)
    else:
        c, j = form[k]
        R = repunit(j)
        assert j == 1 or c % R != 0
        divs = sorted({d * e for d in divisors(c) for e in ((1, R) if j > 1 else (1,))})
    for dv in divs:
        assert k % dv == 0
        if any(ch == "0" or k % int(ch) for ch in str(dv)):
            defn_ok = False
            print(f"    term {k} fails at divisor {dv}")
check("every b-file term satisfies the definition", defn_ok)

# 4. elementary facts used in step (3) ---------------------------------------
pat = all(str(12 * repunit(j)) == "1" + "3" * (j - 1) + "2" and
          str(24 * repunit(j)) == "2" + "6" * (j - 1) + "4" for j in range(2, 401))
check("12*R_j = 13..32 and 24*R_j = 26..64 for 2 <= j <= 400", pat)
zero = all("0" in str(repunit(j) // repunit(t))
           for j in range(4, 401) for t in range(2, j) if j % t == 0)
check("R_j/R_t has a 0 digit for all t | j, 1 < t < j <= 400", zero)

print("verify.py", "PASSED" if ok else "FAILED")
sys.exit(0 if ok else 1)
