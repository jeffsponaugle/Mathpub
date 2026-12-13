# Analyze per-Q "B" records from clus -b: which features predict cluster yield per unit cost.
# B d tri valid lam1 log10Q c1 c2 c3 ...   (c_j = number of s-buckets with exactly j valid reps)
import sys, math, collections
rows = []
for line in open(sys.argv[1]):
    if not line.startswith("B "): continue
    a = line.split()
    d, tri, valid = int(a[1]), int(a[2]), int(a[3]); lam, lq = float(a[4]), float(a[5])
    c = [int(x) for x in a[6:]] + [0] * 8
    rows.append((d, tri, valid, lam, lq, c[:8]))
print(len(rows), "Q")
def report(name, key, nb=8):
    ks = sorted(key(r) for r in rows)
    edges = [ks[int(len(ks) * i / nb)] for i in range(nb)] + [ks[-1] + 1e-9]
    print(f"\n-- binned by {name} (equal-count bins); cost ~ tri")
    print(f"{'lo':>10} {'nQ':>8} {'tri/Q':>8} {'val/Q':>7} {'c1':>9} {'c2':>7} {'c3':>6} {'c4':>4} {'c5+':>4} {'c2/c1':>7} {'c3/c2':>7} {'c4/c3':>7} {'c3/Mtri':>8}")
    for i in range(nb):
        sel = [r for r in rows if edges[i] <= key(r) < edges[i + 1]]
        if not sel: continue
        n = len(sel); T = sum(r[1] for r in sel); V = sum(r[2] for r in sel)
        cs = [sum(r[5][j] for r in sel) for j in range(8)]
        c5 = sum(cs[4:])
        f = lambda x, y: x / y if y else float('nan')
        print(f"{edges[i]:10.4g} {n:8d} {T/n:8.0f} {V/n:7.1f} {cs[0]:9d} {cs[1]:7d} {cs[2]:6d} {cs[3]:4d} {c5:4d} {f(cs[1],cs[0]):7.4f} {f(cs[2],cs[1]):7.4f} {f(cs[3],cs[2]):7.4f} {1e6*f(cs[2],T):8.3f}")
report("d(Q)", lambda r: r[0])
report("tri", lambda r: r[1])
report("valid", lambda r: r[2])
report("lam1 (prod over odd l|Q of (l/(l-1))^2)", lambda r: r[3])
report("valid/tri", lambda r: r[2] / max(r[1], 1))
report("valid^2/tri", lambda r: r[2] ** 2 / max(r[1], 1))
