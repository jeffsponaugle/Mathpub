# mutation test of the definition-level checker used in gamma.py, plus a longer run
import random, sys
sys.argv = ['gamma.py', '400', 'inc']
import gamma
rng = random.Random(7)
verts = gamma.ordered_vertices(400, rng)
labs = [gamma.label(v) for v in verts]
def build(n):
    adj = [set() for _ in range(n)]
    for a in range(n):
        for b in range(a+1, n):
            if gamma.adjacent(verts[a], verts[b]):
                adj[a].add(b); adj[b].add(a)
    return adj
tot_rm = tot_add = 0
for n in (5, 9, 10, 18, 23, 35, 47):
    adj = build(n)
    assert gamma.check_graph(labs[:n], adj) == (True, True)
    for a in range(n):
        for b in range(a+1, n):
            if b in adj[a]:
                adj[a].discard(b); adj[b].discard(a)
                r = gamma.check_graph(labs[:n], adj)
                assert r == (True, False), (n, a, b, r)
                adj[a].add(b); adj[b].add(a); tot_rm += 1
            else:
                adj[a].add(b); adj[b].add(a)
                r = gamma.check_graph(labs[:n], adj)
                assert r == (False, False), (n, a, b, r)
                adj[a].discard(b); adj[b].discard(a); tot_add += 1
print("mutation test ok: removed-edge graphs rejected as unsaturated:", tot_rm, " added-edge graphs rejected as not sum-free:", tot_add)
# longer run: n = 151..400 step 1 (full definition-level check)
import time
t0 = time.time(); bad = 0
for n in list(range(151, 401)):
    adj = build(n)
    e = sum(len(x) for x in adj)//2
    if e != sum(gamma.s(r) for r in range(1, n+1)) or gamma.check_graph(labs[:n], adj) != (True, True):
        bad += 1; print("FAIL", n)
print("n = 151..400 failures:", bad, "time %.1fs" % (time.time()-t0))
