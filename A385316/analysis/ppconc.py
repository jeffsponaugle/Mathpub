#!/usr/bin/env python3
"""Local concentration factor C for collisions among sums of S distinct E-th powers of primes.

C = lim P(two sets have equal sums) / P(two independent uniform values in a unit interval coincide):
the expected number of values with exactly 2 representations in a range with N sets over a length D is
~ C * N^2 / (2 D).  C is a product of local (p-adic) factors; here it is measured directly: sample sets
uniformly among those with sum in [X/2, X) (uniform S-subsets of the primes below X^(1/E), conditioned on
the band), reduce the sums mod M = product of small prime powers, and estimate
F_m = m * P(sum1 == sum2 mod m) from the number of colliding pairs, for every m | M and for M itself.
usage: ppconc.py S E X [samples]
"""
import sys
import numpy as np


def primerange(a, b):
    sv = bytearray([1]) * b
    sv[:2] = b"\0\0"
    for i in range(2, int(b ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = bytearray(len(range(i * i, b, i)))
    return [i for i in range(a, b) if sv[i]]

S, E, X = int(sys.argv[1]), int(sys.argv[2]), int(float(sys.argv[3]))
NS = int(float(sys.argv[4])) if len(sys.argv) > 4 else 4_000_000
pmax = int(round(X ** (1.0 / E))) + 2
pr = [p for p in primerange(2, pmax) if p ** E < X]
n = len(pr)
Wf = np.array([float(p) ** E for p in pr])
# moduli: prime powers that can matter (q | E, q - 1 shares a factor with E, small q)
mods = {2: 2 ** 7, 3: 3 ** 4, 5: 5 ** 3, 7: 7 ** 2, 11: 11 ** 2, 13: 13}
for q in primerange(14, 400):
    if (q - 1) % 2 == 0 and np.gcd(q - 1, E) > 1:
        mods[q] = q
mlist = sorted(mods.values())
rng = np.random.default_rng(12345)
res = {m: [] for m in mlist}
got = 0
while got < NS:
    B = 200_000
    idx = np.argpartition(rng.random((B, n)), S, axis=1)[:, :S]
    s = Wf[idx].sum(axis=1)
    ok = (s >= X / 2) & (s < X)
    idx = idx[ok]
    got += len(idx)
    for m in mlist:
        R = np.array([pow(p, E, m) for p in pr], dtype=np.int64)
        res[m].append(R[idx].sum(axis=1) % m)
F = {}
for m in mlist:
    r = np.concatenate(res[m])[:NS]
    c = np.bincount(r, minlength=m).astype(np.float64)
    p2 = (c * (c - 1)).sum() / (len(r) * (len(r) - 1.0))
    F[m] = m * p2
# joint factor over the moduli that matter (captures correlations, e.g. through whether 2 is in the set):
# residue tuples mod M = product of the strongest moduli, M small enough to leave many colliding pairs
tup = np.zeros(NS, dtype=np.int64)
big = 1
for m in sorted((m for m in mlist if F[m] > 1.05), key=lambda m: -F[m]):
    if big * m > 2e10:
        continue
    tup = tup * m + np.concatenate(res[m])[:NS]
    big *= m
_, cnt = np.unique(tup, return_counts=True)
pairs = (cnt * (cnt - 1.0)).sum() / (NS * (NS - 1.0))
prod = float(np.prod([F[m] for m in mlist]))
print(f"S={S} E={E} X={X:.3g}: {n} primes, {NS} sampled sets with sum in [X/2, X)")
print("  " + "  ".join(f"{m}:{F[m]:.2f}" for m in mlist if abs(F[m] - 1) > 0.03))
print(f"  product of single-modulus factors {prod:.1f};  joint over modulus {big:.3g}: {big * pairs:.1f}"
      f"  (pairs {pairs * NS * (NS - 1) / 2:.3g})")
