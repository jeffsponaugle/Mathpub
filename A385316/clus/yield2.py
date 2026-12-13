# Calibrate the factorization-only predictor (T, pv, alpha) against clus -b records.
# B d tri valid lam1 log10Q predT predpv predalpha FAC c1 c2 ...
import sys, math
rows = []
for line in open(sys.argv[1]):
    if not line.startswith("B "): continue
    a = line.split()
    rows.append((int(a[1]), int(a[2]), int(a[3]), float(a[6]), float(a[7]), float(a[8]), a[9], [int(x) for x in a[10:]] + [0] * 8))
print(len(rows), "Q")
lt = [math.log(r[1] / r[3]) for r in rows if r[1] > 0]
print("tri/predT: mean %.3f  sd(log) %.3f" % (math.exp(sum(lt) / len(lt)), (sum((x - sum(lt) / len(lt)) ** 2 for x in lt) / len(lt)) ** .5))
lv = [math.log((r[2] / r[1]) / r[4]) for r in rows if r[2] > 0]
print("(valid/tri)/predpv: mean %.3f  sd(log) %.3f" % (math.exp(sum(lv) / len(lv)), (sum((x - sum(lv) / len(lv)) ** 2 for x in lv) / len(lv)) ** .5))
def report(name, key, nb=10):
    ks = sorted(key(r) for r in rows)
    edges = [ks[int(len(ks) * i / nb)] for i in range(nb)] + [ks[-1] * 1.0001 + 1e-12]
    print(f"\n-- binned by {name}")
    print(f"{'lo':>9} {'nQ':>8} {'tri/Q':>7} {'val/Q':>6} {'c1':>10} {'c2':>8} {'c3':>6} {'c4':>4} {'c5+':>4} {'c2/c1':>7} {'c3/c2':>7} {'c4/c3':>7} {'pal':>7} {'c3/Gtri':>8} {'c4/Gtri':>8} {'share_tri':>9}")
    Ttot = sum(r[1] for r in rows)
    for i in range(nb):
        sel = [r for r in rows if edges[i] <= key(r) < edges[i + 1]]
        if not sel: continue
        n = len(sel); T = sum(r[1] for r in sel); V = sum(r[2] for r in sel)
        cs = [sum(r[7][j] for r in sel) for j in range(8)]
        c5 = sum(cs[4:]); f = lambda x, y: x / y if y else float('nan')
        pal = sum(r[5] for r in sel) / n
        print(f"{edges[i]:9.3g} {n:8d} {T/n:7.0f} {V/n:6.1f} {cs[0]:10d} {cs[1]:8d} {cs[2]:6d} {cs[3]:4d} {c5:4d} {f(cs[1],cs[0]):7.4f} {f(cs[2],cs[1]):7.4f} {f(cs[3],cs[2]):7.4f} {pal:7.4f} {1e9*f(cs[2],T):8.1f} {1e9*f(cs[3],T):8.2f} {T/Ttot:9.3f}")
report("predicted alpha", lambda r: r[5])
report("predicted score pv*alpha^6", lambda r: r[4] * r[5] ** 6)
top = sorted(rows, key=lambda r: -r[4] * r[5] ** 6)[:15]
print("\ntop by predicted score:")
for r in top: print(r[0], r[1], r[2], "%.4f %.4f" % (r[4], r[5]), r[6], r[7][:6])
