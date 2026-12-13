#!/usr/bin/env python3
"""Brute-force (explicit enumeration of all subsets) re-computation of the verdicts in a dump file of rnd.cpp.
verdict: 0 not sum-free, 1 sum-free not saturated, 2 sum-free edge saturated."""
import sys
def viol(lv, nb):
    # explicit list of (sum, size) over ALL subsets of nb
    subs = [(0, 0)]
    for x in nb:
        subs += [(s + x, k + 1) for (s, k) in subs]
    return any(s == lv and k >= 2 for (s, k) in subs)
def verdict(n, lab, adj):
    N = [[w for w in range(n) if adj[v] >> w & 1] for v in range(n)]
    for v in range(n):
        if viol(lab[v], [lab[w] for w in N[v]]): return 0
    for u in range(n):
        for w in range(u + 1, n):
            if adj[u] >> w & 1: continue
            # G+uw: recheck EVERY vertex (pure definition, no shortcut)
            ok = False
            for v in range(n):
                nb = [lab[z] for z in N[v]]
                if v == u: nb.append(lab[w])
                if v == w: nb.append(lab[u])
                if v in (u, w) and viol(lab[v], nb): ok = True; break
            if not ok: return 1
    return 2
cnt = [0, 0, 0]; bad = 0; tot = 0
lim = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
for line in open(sys.argv[1]):
    a = list(map(int, line.split()))
    v, n = a[0], a[1]; lab = a[2:2 + n]; adj = a[2 + n:2 + 2 * n]
    assert all(adj[i] >> j & 1 == adj[j] >> i & 1 for i in range(n) for j in range(n))
    r = verdict(n, lab, adj); tot += 1; cnt[r] += 1
    if r != v: bad += 1; print("DISAGREE", line.strip(), "python:", r)
    if tot >= lim: break
print("cross-check of %d dumped graphs (n range %s): python verdict counts [not sum-free, unsaturated, saturated] = %s ; disagreements with C++ checker: %d" % (tot, sys.argv[1], cnt, bad))
