#!/usr/bin/env python3
"""Second, pure-Python implementation (independent of lemmas.h): greedy saturation straight from the
definition, then Lemmas 2, 3, 4 and |E| >= a(n).  usage: pygreedy.py seed count"""
import sys, random
from collections import Counter, defaultdict

def M(c): return 2 ** (c + 1) + c - 1
def s(r):
    c = 0
    while M(c) < r: c += 1
    return c
def a(n): return sum(s(r) for r in range(1, n + 1))

def has_sum(lv, nb):
    """exists S subset of nb (a list of labels), |S| >= 2, sum(S) == lv ?  explicit set of (sum, min(size,2))"""
    st = {(0, 0)}
    for x in nb:
        st |= {(t + x, min(k + 1, 2)) for (t, k) in st if t + x <= lv}
    return (lv, 2) in st

def sum_free(lab, adj):
    return not any(has_sum(lab[v], [lab[w] for w in adj[v]]) for v in range(len(lab)))

def saturated(lab, adj):
    n = len(lab)
    if not sum_free(lab, adj): return False
    for u in range(n):
        for w in range(u + 1, n):
            if w in adj[u]: continue
            adj[u].add(w); adj[w].add(u)
            sf = sum_free(lab, adj)          # whole graph G + uw re-tested from scratch
            adj[u].discard(w); adj[w].discard(u)
            if sf: return False
    return True

def labels(rng, n):
    m = rng.randrange(6)
    if m == 0: return [rng.randint(1, 8) for _ in range(n)]
    if m == 1: return [rng.randint(1, 16) for _ in range(n)]
    if m == 2:
        vals = rng.sample(range(1, 17), rng.randint(2, 6)); return [rng.choice(vals) for _ in range(n)]
    if m == 3:
        pool = [1, 1, 1, 1, 2, 3, 3, 3, 4, 5, 5, 7, 7, 8, 9, 11, 13, 15, 16]; return [rng.choice(pool) for _ in range(n)]
    if m == 4:
        base = [1, 1, 2, 3, 1, 3, 4, 5, 7, 1, 3, 5, 7, 8, 9, 11, 13, 15, 1, 3][:n]
        for _ in range(rng.randint(0, 2)): base[rng.randrange(n)] = rng.randint(1, 18)
        return base
    return [min(1 + int(rng.expovariate(0.5)), 12) for _ in range(n)]

def main():
    seed, count = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    tested = viol = 0; tight = Counter(); minex = 10 ** 9
    for it in range(count):
        n = rng.randint(10, 16)
        lab = sorted(labels(rng, n))
        adj = [set() for _ in range(n)]
        pairs = [(u, w) for u in range(n) for w in range(u + 1, n)]
        mode = rng.randrange(3)
        if mode == 0: rng.shuffle(pairs)
        elif mode == 1:
            rk = list(range(n)); rng.shuffle(rk); pairs.sort(key=lambda p: (rk[p[0]], rng.random()))
        else:
            pairs.sort(key=lambda p: (0 if lab[p[0]] & (lab[p[0]] - 1) == 0 and (lab[p[0]] > 1 or p[0] == 0) else 1, rng.random()))
        for (u, w) in pairs:
            if has_sum(lab[u], [lab[z] for z in adj[u]] + [lab[w]]): continue
            if has_sum(lab[w], [lab[z] for z in adj[w]] + [lab[u]]): continue
            adj[u].add(w); adj[w].add(u)
        if not saturated(lab, adj):
            print("greedy result not saturated?!", lab, adj); viol += 1; continue
        tested += 1
        E = sum(len(x) for x in adj) // 2
        b = [sum(1 for w in adj[k] if w < k) for k in range(n)]
        d = [sum(1 for w in adj[k] if lab[w] < lab[k]) for k in range(n)]
        e = [sum(1 for j in range(k) if lab[j] == lab[k]) for k in range(n)]
        mult = Counter(lab)
        ok = (sum(b) == E) and all(b[k] == d[k] + e[k] for k in range(n))
        mind = defaultdict(lambda: 10 ** 9)
        for k in range(n): mind[lab[k]] = min(mind[lab[k]], d[k])
        for t in range(0, n):
            c2 = sum(1 for L in mind if mind[L] <= t)
            c3 = sum(1 for L in mind if mind[L] <= t and mult[L] >= 2)
            c4 = sum(1 for k in range(n) if b[k] <= t)
            if c2 > 2 ** t + t or c3 > 2 ** t or c4 > M(t): ok = False
            if t in (1, 2, 3):
                if c2 == 2 ** t + t: tight['L2 t=%d' % t] += 1
                if c3 == 2 ** t: tight['L3 t=%d' % t] += 1
                if c4 == M(t): tight['L4 c=%d' % t] += 1
        bs = sorted(b)
        if any(bs[r - 1] < s(r) for r in range(1, n + 1)) or E < a(n): ok = False
        minex = min(minex, E - a(n))
        if not ok:
            viol += 1; print("VIOLATION", lab, [sorted(x) for x in adj])
    print("pure-Python: saturated graphs tested (n=10..16): %d  violations: %d  min(|E|-a(n)) = %d  bounds attained: %s" % (tested, viol, minex, dict(sorted(tight.items()))))

main()
