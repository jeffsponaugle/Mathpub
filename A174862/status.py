#!/usr/bin/env python3
"""status.py: summarize the A174862 search. Prints the contiguous scanned frontier, running jobs,
the large hits, and a(n) where known. Run it in the coordinator's directory (on the studio).

How a(n) is decided: a "hit" is a prime p whose prefix sum S(p) has v trailing zeros (mod 10^18) with
v >= RMIN (11). Taking all hits in increasing p, a(n) is the first hit with v >= n, and it is final
only if every prime below it has been scanned. That holds when it lies below the contiguous frontier:
[0, 1e13) by the initial sequential scan (hits_initial.txt), then ranges 0, 1, 2, ... of coord.py with
p2 == "done". A hit beyond the frontier is only an upper bound. "found" here means that scan-coverage
condition.

Independent check of the chained sums: lucy_checkpoints.txt holds lines "N S", where S = S(N) mod
10^18 was computed by verify_lucy_par (which never enumerates primes) and N + 1 is a range boundary.
Each must equal the chained S_BASE + sum of D_j at that boundary. A match proves every range sum
below it, including ranges whose D was computed only once (GPU single-pass "F" jobs).
"""
import json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
BASE, U = 10**13, 5 * 10**13          # must match coord.py
S_BASE = 670513970349205634
# Terms already in OEIS A174862 (2010), for comparison.
KNOWN = {1: 907, 2: 977, 3: 977, 4: 36643, 5: 1067749, 6: 17777197, 7: 71622461, 8: 2389799983,
         9: 31252968359, 10: 49460594569, 11: 1915014433303, 12: 4076200167673}

st = json.load(open(os.path.join(HERE, "coord_state.json")))["ranges"]
k = 0
while st.get(str(k), {}).get("p2") == "done":
    k += 1
frontier = BASE + k * U
ahead = sum(1 for r in st.values() if r.get("p1") == "done")
print(f"fully scanned (contiguous): [0, {frontier:.4e})   ranges with range-sum known: {ahead}")
running = [f"{kk}:{v}" for kk, r in sorted(st.items(), key=lambda x: int(x[0])) for v in (r.get("p1"), r.get("p2")) if v and v.startswith("running")]
print("running:", ", ".join(running))
# chained S at every boundary of the contiguous done region: chain[j] = S at BASE + j*U
chain = [S_BASE]
for j in range(k):
    chain.append((chain[-1] + st[str(j)]["D"]) % 10**18)
lucy_ok = None
cp = os.path.join(HERE, "lucy_checkpoints.txt")
if os.path.exists(cp):
    for line in open(cp):
        if not line.strip() or line.startswith("#"):
            continue
        N, S = map(int, line.split()[:2])
        j, rem = divmod(N + 1 - BASE, U)
        if rem or not 0 <= j < len(chain):
            print(f"Lucy checkpoint N={N}: not a boundary of the scanned region, skipped")
        elif chain[j] == S:
            lucy_ok = max(lucy_ok or 0, N + 1)
        else:
            print(f"!!! Lucy checkpoint N={N}: S={S} but chained sum is {chain[j]}: CHAIN IS WRONG BELOW {N + 1:.4e}")
if lucy_ok:
    print(f"chained sums verified by Lucy up to {lucy_ok:.4e}")
halted = [kk for kk, r in st.items() if r.get("p2") == "halt"]
if halted:
    print("HALTED ranges (cross-check failed twice, need attention):", ", ".join(sorted(halted, key=int)))

hits = []
for fn in ("hits_initial.txt", "hits_all.txt"):   # initial: studio's sequential scan of [0, 1e13)
    if not os.path.exists(os.path.join(HERE, fn)):
        continue
    for line in open(os.path.join(HERE, fn)):
        m = re.match(r"HIT p=(\d+) v=(\d+)", line)
        if m:
            hits.append((int(m.group(1)), int(m.group(2))))
hits = sorted(set(hits))                  # a range rescanned after a reset may repeat its hits
best = {}                                 # n -> first hit with v >= n
for p, v in hits:
    for n in range(11, v + 1):
        if n not in best:
            best[n] = p
print("hits with v>=12:", [(p, v) for p, v in hits if v >= 12])
for n in sorted(set(best) | {max(best, default=12) + 1}):
    if n in best and best[n] < frontier:
        tag = "found: all primes below it scanned" if n not in KNOWN else ("matches OEIS" if KNOWN[n] == best[n] else f"DIFFERS from OEIS {KNOWN[n]}")
        print(f"a({n}) = {best[n]}  [{tag}]")
    elif n in best:
        print(f"a({n}) <= {best[n]} (candidate beyond contiguous frontier)")
    else:
        print(f"a({n}) > {frontier:.4e}")
