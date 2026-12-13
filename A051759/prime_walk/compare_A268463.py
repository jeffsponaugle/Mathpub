"""Try the possible readings of A268463's unit-step prime walk and see which
reproduces its terms.  Turn direction and starting heading only rotate/mirror
the walk, so they cannot affect revisits; what matters is
  - which integers move:   V1 non-primes only (prime just turns)
                           V2 every n; a prime turns, then steps
                           V3 every n; a prime steps, then turns
  - whether the start cell counts as already visited.
a(k) = first step n landing on a cell already visited k times.
Usage: compare_A268463.py N"""
import sys
import numpy as np

A268463 = [1, 15, 35, 47, 81, 7087, 7399, 19865, 19913, 24087, 24279, 408257, 409303, 2042205,
           5262017, 5262089, 6189393, 6435851, 6435983, 64318033, 64323297, 64346653, 188012449,
           6526836309]
N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**7
sv = np.ones(N + 1, bool); sv[:2] = False
for i in range(2, int(N**0.5) + 1):
    if sv[i]: sv[i*i::i] = False
pi = np.cumsum(sv)
n = np.arange(N + 1)

def first_visits(move, h, origin):
    dx = np.where(move & (h == 1), 1, np.where(move & (h == 3), -1, 0)).astype(np.int32)
    dy = np.where(move & (h == 0), 1, np.where(move & (h == 2), -1, 0)).astype(np.int32)
    X, Y = np.cumsum(dx), np.cumsum(dy)
    steps = np.nonzero(move)[0]
    if origin: steps = np.r_[0, steps]                 # n = 0 stands for the start cell
    key = (X[steps].astype(np.int64) << 32) + (Y[steps].astype(np.int64) + (1 << 31))
    o = np.argsort(key, kind="stable"); ks = key[o]
    start = np.r_[True, ks[1:] != ks[:-1]]
    prior = np.arange(len(ks)) - np.nonzero(start)[0][np.cumsum(start) - 1]
    nn = steps[o]
    return [int(nn[prior == k].min()) for k in range(1, int(prior.max()) + 1)]

nz = n >= 1
variants = {
    "V1 non-primes move":        (nz & ~sv, pi & 3),
    "V2 all move, turn first":   (nz, pi & 3),
    "V3 all move, step first":   (nz, np.r_[0, pi[:-1]] & 3),
}
known = [t for t in A268463[1:] if t <= N]
print(f"A268463 terms <= {N:,}: {known}")
for name, (mv, h) in variants.items():
    for origin in (False, True):
        a = first_visits(mv, h, origin)
        tag = f"{name}, start {'counted' if origin else 'not counted'}"
        same = a[:len(known)] == known
        plus1 = [t + 1 for t in a][:len(known)] == known
        print(f"{tag:<45} {'MATCH' if same else 'MATCH +1' if plus1 else '':<9} {a[:12]}")
