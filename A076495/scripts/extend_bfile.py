#!/usr/bin/env python3
"""Extend the A076495 b-file past its last line, checking every new value.

usage: extend_bfile.py BFILE NEND [n=x ...]
  BFILE  the current b-file ("n a(n)" lines, contiguous from 1).  It is only read.
  NEND   the last n to add.
  n=x    a value settled outside the stats files below, e.g. 2518=10141204801820162928242952503296
         (sle -X to the 2^k*p bound, runs/maxale/sle_2518/NOTES.md).
Prints the new lines "n a(n)" for n = last + 1 .. NEND on stdout and a report on stderr.
Exits 1 on any problem, and then prints no lines.

Sources (runs/studio):
  A  band2e20_plus_k1.txt      lpfw --band to 2e20 (k >= 2) merged with bfsieve k = 1: least x <= 2e20, all k
  B  lpfw_band_a4258_n1e4.txt  lpfw --band to 2361183095096696897536 (k >= 2), with bf_k1_1e8.txt (k = 1)
  C  lpf_2p60_n1e4.txt         lpf, a different program, to 2^60, all k
Checks for each new n:
  - a value from the stats files is A's; B must give the same value, and so must C if it is <= 2^60
    (C must have none if it is larger);
  - a settled value must be above B's bound, and A, B and C must have no solution for that n;
  - sigma(x) mod x = n, with x factored here (trial division, Pollard-Brent rho; every prime factor is
    proved by Miller-Rabin to bases 2..41, which is deterministic below 3.3e24).
"""
import math
import sys

STUDIO = "runs/studio/"
A_FILE = STUDIO + "band2e20_plus_k1.txt"
B_FILE, B_BOUND = STUDIO + "lpfw_band_a4258_n1e4.txt", 2361183095096696897536
K1_FILE = STUDIO + "bf_k1_1e8.txt"
C_FILE, C_BOUND = STUDIO + "lpf_2p60_n1e4.txt", 2**60

MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
MR_LIMIT = 3317044064679887385961981
SMALL = [p for p in range(2, 10000) if all(p % q for q in range(2, math.isqrt(p) + 1))]


def is_prime(n):
    if n < 2:
        return False
    for p in MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False  # a Miller-Rabin witness proves n composite at any size
    if n >= MR_LIMIT:
        raise ValueError(f"cannot prove {n} prime: above the range of the deterministic bases")
    return True


def brent(n):
    """A nontrivial factor of the odd composite n."""
    for c in range(1, 1000):
        y, r, q, g = 2, 1, 1, 1
        x = ys = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g
    raise RuntimeError(f"rho failed on {n}")


def factor(n):
    f = {}
    for p in SMALL:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    todo = [n] if n > 1 else []
    while todo:
        m = todo.pop()
        if is_prime(m):
            f[m] = f.get(m, 0) + 1
        else:
            g = brent(m)
            todo += [g, m // g]
    return f


def sigma(f):
    s = 1
    for p, e in f.items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def stats(path):
    d = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        w = line.split()
        d[int(w[0])] = int(w[2])
    return d


def main():
    bfile, nend = sys.argv[1], int(sys.argv[2])
    settled = {}
    for arg in sys.argv[3:]:
        n, x = arg.split("=")
        settled[int(n)] = int(x)
    rows = [tuple(map(int, line.split()[:2])) for line in open(bfile) if line.strip()]
    if [n for n, _ in rows] != list(range(1, len(rows) + 1)):
        sys.exit("the b-file is not contiguous from n = 1")
    last = rows[-1][0]
    A, B, K1, C = stats(A_FILE), stats(B_FILE), stats(K1_FILE), stats(C_FILE)
    out, problems, big = [], [], 0
    for n in range(last + 1, nend + 1):
        b = min([v for v in (B.get(n, 0), K1.get(n, 0)) if v] or [0])
        if n in settled:
            x = settled[n]
            if A.get(n) or b or C.get(n):
                problems.append(f"n={n}: settled at {x}, but a stats file has a solution")
            if x <= B_BOUND:
                problems.append(f"n={n}: settled value {x} is not above B's bound")
        else:
            x = A.get(n, 0)
            if not x:
                problems.append(f"n={n}: no solution in A")
                continue
            if b != x:
                problems.append(f"n={n}: A has {x}, B has {b}")
            if x <= C_BOUND and C.get(n) != x:
                problems.append(f"n={n}: A has {x}, C has {C.get(n)}")
            if x > C_BOUND:
                big += 1
                if C.get(n):
                    problems.append(f"n={n}: A has {x} > 2^60, but C has {C.get(n)}")
        try:
            f = factor(x)
        except (ValueError, RuntimeError) as err:
            problems.append(f"n={n}: {err}")
            continue
        if math.prod(p**e for p, e in f.items()) != x or sigma(f) % x != n:
            problems.append(f"n={n}: sigma({x}) mod {x} != {n}")
        out.append(f"{n} {x}")
    print(f"b-file ends at n = {last}; new n = {last + 1}..{nend}: {len(out)} values, "
          f"{len(settled)} settled outside the stats files, {big} above 2^60 (so not in C's range)",
          file=sys.stderr)
    if problems:
        print("\n".join(problems), file=sys.stderr)
        sys.exit(1)
    print("all checks pass: sigma(x) mod x = n for each, A = B for each stats value, and C agrees up to 2^60",
          file=sys.stderr)
    print("\n".join(out))


if __name__ == "__main__":
    main()
