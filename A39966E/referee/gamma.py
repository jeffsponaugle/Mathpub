#!/usr/bin/env python3
"""Referee re-implementation of the 'Upper bound' construction, from the README text only.
Definition-level verification of G_1..G_NMAX."""
import sys, itertools, random

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 150
ORDER = sys.argv[2] if len(sys.argv) > 2 else "inc"   # order inside the odd groups: inc / rand

def t(x):
    return x.bit_length() - 1          # floor(log2 x)

def label(v):
    return v[1] if v[0] == 'o' else 2 ** v[1]

def level(v):
    return t(v[1]) + v[2] - 1 if v[0] == 'o' else v[1]

def adjacent(u, v):
    if u == v:
        return False
    if u[0] == 'o' and v[0] == 'o':
        return u[1] == v[1]                                   # (E1)
    if u[0] == 'p' and v[0] == 'p':
        return True                                           # (E3)
    if u[0] == 'p':
        u, v = v, u
    # u = o(x,i), v = p(j)
    x, i, j = u[1], u[2], v[1]
    if 1 <= j <= t(x):
        return True                                           # (E2)
    if x == 1 and i == 1:
        return True                                           # (E4)
    return False

def ordered_vertices(n, rng):
    out = [('o', 1, 1)]
    c = 1
    while len(out) < n:
        first = [('o', x, c + 1 - t(x)) for x in range(1, 2 ** c, 2)]
        last = [('o', x, 1) for x in range(2 ** c + 1, 2 ** (c + 1), 2)]
        if ORDER == "rand":
            rng.shuffle(first); rng.shuffle(last)
        lev = first + [('p', c)] + last
        assert len(lev) == 2 ** c + 1 and all(level(v) == c for v in lev)
        out += lev
        c += 1
    return out[:n]

def s(r):
    c = 0
    while 2 ** (c + 1) + c - 1 < r:
        c += 1
    return c

def violates(lv, nb_labels):
    """True iff there is a set S of >=2 of the given neighbours with label sum == lv.
    Bitset DP: B1 = sums of subsets of size exactly 1, B2 = sums of subsets of size >= 2."""
    B1 = 0; B2 = 0
    mask = (1 << (lv + 1)) - 1
    for x in nb_labels:
        B2 |= ((B2 | B1) << x) & mask
        B1 |= (1 << x) & mask
    return (B2 >> lv) & 1 == 1

def violates_brute(lv, nb_labels):
    for k in range(2, len(nb_labels) + 1):
        for S in itertools.combinations(nb_labels, k):
            if sum(S) == lv:
                return True
    return False

def check_graph(labels, adj):
    """definition-level: returns (sumfree, saturated)"""
    n = len(labels)
    for v in range(n):
        if violates(labels[v], [labels[w] for w in adj[v]]):
            return (False, False)
    for u in range(n):
        for w in range(u + 1, n):
            if w in adj[u]:
                continue
            # G+uw: only the neighbourhoods of u and w change; all other vertices were just checked
            vu = violates(labels[u], [labels[z] for z in adj[u]] + [labels[w]])
            vw = violates(labels[w], [labels[z] for z in adj[w]] + [labels[u]])
            if not (vu or vw):
                return (True, False)
    return (True, True)

def main():
    rng = random.Random(12345)
    # self-test of the DP against brute force
    for _ in range(20000):
        k = rng.randint(0, 9)
        nb = [rng.randint(1, 12) for _ in range(k)]
        lv = rng.randint(1, 30)
        assert violates(lv, nb) == violates_brute(lv, nb)
    verts = ordered_vertices(NMAX, rng)
    labs = [label(v) for v in verts]
    print("labels of the first 40 vertices:", labs[:40])
    expect = [1, 1, 2, 3, 1, 3, 4, 5, 7, 1, 3, 5, 7, 8, 9, 11, 13, 15]
    if ORDER == "inc":
        print("matches README label line (first 18):", labs[:18] == expect)
    # levels: count per level, M(c)
    lv = [level(v) for v in verts]
    assert lv == sorted(lv)
    # infinite-graph facts on a larger prefix: level sizes
    big = ordered_vertices(2 ** 11 + 9, rng)
    from collections import Counter
    cnt = Counter(level(v) for v in big)
    print("level sizes (first complete levels):", [cnt[c] for c in range(0, 10)], "expected 1 then 2^c+1")
    assert len(set(big)) == len(big)
    edges_total = 0
    fails = 0
    adj = []
    for n in range(1, NMAX + 1):
        v = verts[n - 1]
        back = [k for k in range(n - 1) if adjacent(verts[k], v)]
        if len(back) != level(v) or len(back) != s(n):
            fails += 1; print("back-degree mismatch at r=%d: back=%d level=%d s=%d" % (n, len(back), level(v), s(n)))
        # lower neighbours precede: every neighbour of v in the big prefix with smaller label is earlier
        adj.append(set(back))
        for k in back:
            adj[k].add(n - 1)
        edges_total += len(back)
        want = sum(s(r) for r in range(1, n + 1))
        if edges_total != want:
            fails += 1; print("edge count mismatch n=%d: %d vs %d" % (n, edges_total, want))
        sf, sat = check_graph(labs[:n], adj)
        if not (sf and sat):
            fails += 1; print("G_%d: sumfree=%s saturated=%s" % (n, sf, sat))
        if max(labs[:n]) > 2 * n - 1:
            fails += 1; print("label bound 2n-1 fails at n=%d" % n)
        # brute-force (itertools) confirmation for small n
        if n <= 14:
            ok = True
            for x in range(n):
                if violates_brute(labs[x], [labs[z] for z in adj[x]]): ok = False
            for a_ in range(n):
                for b_ in range(a_ + 1, n):
                    if b_ in adj[a_]: continue
                    if not (violates_brute(labs[a_], [labs[z] for z in adj[a_]] + [labs[b_]]) or
                            violates_brute(labs[b_], [labs[z] for z in adj[b_]] + [labs[a_]])):
                        ok = False
            if not ok:
                fails += 1; print("brute-force check fails n=%d" % n)
    # 'lower neighbours precede' and 'later neighbours have label >=' in the big prefix
    pos = {v: k for k, v in enumerate(big)}
    viol = 0
    for k in range(0, min(len(big), 700)):
        for m in range(k + 1, min(len(big), 700)):
            if adjacent(big[k], big[m]) and label(big[m]) < label(big[k]):
                viol += 1
    print("pairs (earlier u, later neighbour w) with l(w) < l(u) among first 700 vertices:", viol)
    # README examples
    print("G_8 label multiset:", sorted(labs[:8]), " edges:", sum(len(adj_k & set(range(8))) for adj_k in adj[:8]) // 2)
    e10 = sorted((min(labs[a_], labs[b_]), max(labs[a_], labs[b_])) for a_ in range(10) for b_ in adj[a_] if a_ < b_ < 10)
    print("G_10 labels:", labs[:10], "edge label pairs:", e10, len(e10))
    print("n range 1..%d, order=%s, failures: %d, |E(G_%d)| = %d" % (NMAX, ORDER, fails, NMAX, edges_total))

if __name__ == '__main__':
    main()
