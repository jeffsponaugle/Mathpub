#!/usr/bin/env python3
"""construct.py -- the extremal sum-free edge saturated graphs, and the closed formula.

THEOREM.   a(n) = sum_{r=1..n} s(r),   s(r) = min{ c >= 0 : 2^(c+1) + c - 1 >= r }
                = max_{c>=0} ( c*n - 2^(c+1) - c*(c-3)/2 + 2 ).

This file
  * builds, for every n, an explicit labeled graph G_n with exactly a(n) edges
    (G_n is the graph induced by the first n vertices of one infinite labeled graph);
  * checks G_n against the DEFINITION (no theory used):
        (a) no label is the sum of the labels of >= 2 neighbours,
        (b) adding any missing edge destroys (a);
  * evaluates the formula in three ways and compares.

Usage:
    construct.py verify N        check G_1..G_N from the definition, compare edge counts
    construct.py show n          print labels and edges of G_n
    construct.py data N          print a(1..N) on one line
    construct.py bfile N [file]  write an OEIS-style b-file with a(1..N)
"""
import sys


# ---------------------------------------------------------------------------------------
# the formula
# ---------------------------------------------------------------------------------------
def s(r):
    """level of the r-th vertex: least c >= 0 with 2^(c+1) + c - 1 >= r."""
    c = 0
    while (1 << (c + 1)) + c - 1 < r:
        c += 1
    return c


def a_sum(n):
    return sum(s(r) for r in range(1, n + 1))


def a_closed(n):
    """c*n - 2^(c+1) - c*(c-3)/2 + 2 with c = s(n)."""
    c = s(n)
    return c * n - (1 << (c + 1)) - c * (c - 3) // 2 + 2


def a_max(n):
    best = 0
    c = 0
    while True:
        v = c * n - (1 << (c + 1)) - c * (c - 3) // 2 + 2
        if v > best:
            best = v
        if (1 << c) > 2 * n + 4:
            break
        c += 1
    return best


# ---------------------------------------------------------------------------------------
# the infinite extremal graph
# ---------------------------------------------------------------------------------------
def vertex_stream():
    """Yield (label, earlier_neighbours) for vertices 0, 1, 2, ... of the infinite graph.

    Level 0:  the label 1.
    Level c >= 1, in this order:
       (1) one more copy of each odd label 1, 3, ..., 2^c - 1;
       (2) the label 2^c;
       (3) the odd labels 2^c + 1, ..., 2^(c+1) - 1.
    Neighbours among earlier vertices:
       odd x >= 3 :  2, 4, ..., 2^t (2^t < x < 2^(t+1))  and all earlier copies of x;
       label 1    :  all earlier copies of 1;
       2^c        :  the FIRST copy of 1, and 2, 4, ..., 2^(c-1).
    A vertex of level c has exactly c earlier neighbours.
    """
    copies = {}   # odd label -> list of vertex indices carrying it
    power = {}    # i -> index of the vertex labeled 2^i
    idx = 0

    def add_odd(x):
        nonlocal idx
        t = 0 if x == 1 else x.bit_length() - 1
        nb = [power[i] for i in range(1, t + 1)] + list(copies.get(x, []))
        copies.setdefault(x, []).append(idx)
        idx += 1
        return (x, nb)

    yield add_odd(1)
    c = 1
    while True:
        for x in range(1, 1 << c, 2):
            yield add_odd(x)
        nb = [copies[1][0]] + [power[i] for i in range(1, c)]
        power[c] = idx
        idx += 1
        yield (1 << c, nb)
        for x in range((1 << c) + 1, 1 << (c + 1), 2):
            yield add_odd(x)
        c += 1


def graph(n):
    """labels (list) and edges (list of pairs i<j) of G_n."""
    labels, edges = [], []
    gen = vertex_stream()
    for j in range(n):
        lab, nb = next(gen)
        labels.append(lab)
        for i in nb:
            edges.append((i, j))
    return labels, edges


# ---------------------------------------------------------------------------------------
# definition-level checker
# ---------------------------------------------------------------------------------------
def is_sum_free_saturated(labels, edges):
    """Direct check of the definition.  Returns (ok, message)."""
    n = len(labels)
    adj = [set() for _ in range(n)]
    for i, j in edges:
        if i == j or j in adj[i]:
            return False, "not a simple graph"
        adj[i].add(j)
        adj[j].add(i)
    one = [0] * n   # bit t set <=> t is the sum of the labels of exactly one neighbour
    two = [0] * n   # bit t set <=> t is the sum of the labels of >= 2 distinct neighbours
    for v in range(n):
        d1 = d2 = 0
        for u in adj[v]:
            x = labels[u]
            d2 |= (d2 << x) | (d1 << x)
            d1 |= 1 << x
        if (d2 >> labels[v]) & 1:
            return False, f"(a) fails at vertex {v} (label {labels[v]})"
        one[v], two[v] = d1, d2
    for u in range(n):
        for w in range(u + 1, n):
            if w in adj[u]:
                continue
            # after adding uw, a violation must use the new edge:
            #   label(u) = label(w) + (sum of >= 1 neighbours of u), or the symmetric statement
            du, dw = labels[u] - labels[w], labels[w] - labels[u]
            bad = (du > 0 and ((one[u] | two[u]) >> du) & 1) or (dw > 0 and ((one[w] | two[w]) >> dw) & 1)
            if not bad:
                return False, f"(b) fails: edge {u}-{w} (labels {labels[u]},{labels[w]}) can be added"
    return True, "ok"


def fmt_multiset(labels):
    out = []
    for x in sorted(set(labels)):
        m = labels.count(x)
        out.append(str(x) if m == 1 else f"{x}^{m}")
    return " ".join(out)


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return
    cmd = sys.argv[1]
    N = int(sys.argv[2])
    if cmd == "verify":
        allok = True
        for n in range(1, N + 1):
            labels, edges = graph(n)
            ok, msg = is_sum_free_saturated(labels, edges)
            vals = (len(edges), a_sum(n), a_closed(n), a_max(n))
            if not ok or len(set(vals)) != 1:
                allok = False
                print(f"n={n}: PROBLEM  saturated={ok} ({msg})  edges/sum/closed/max = {vals}")
        print(f"n = 1..{N}: G_n is sum-free edge saturated (checked from the definition) and "
              f"|E(G_n)| = formula in all three forms: {allok}")
    elif cmd == "show":
        labels, edges = graph(N)
        ok, msg = is_sum_free_saturated(labels, edges)
        print(f"n = {N}, edges = {len(edges)}, formula a(n) = {a_closed(N)}, saturated: {ok}")
        print("label multiset:", fmt_multiset(labels))
        print("vertices (index:label):", " ".join(f"{i}:{x}" for i, x in enumerate(labels)))
        print("edges:", " ".join(f"{i}-{j}" for i, j in edges))
    elif cmd == "data":
        print(", ".join(str(a_closed(n)) for n in range(1, N + 1)))
    elif cmd == "bfile":
        fn = sys.argv[3] if len(sys.argv) > 3 else "bfile.txt"
        with open(fn, "w") as f:
            for n in range(1, N + 1):
                f.write(f"{n} {a_closed(n)}\n")
        print(f"wrote {fn} with a(1..{N})")


if __name__ == "__main__":
    main()
