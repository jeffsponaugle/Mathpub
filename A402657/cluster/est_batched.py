# Rows of the main program at the next n, class by class, with the batching cost measured on Dec 9 2026 (written for n = 20).
#
#   rows(class, n, memory) = U * f(B)        U: rows when nothing is batched, B: largest number of batches of any level
#   f(B) = exp(0.072 * ln(B)^1.4)            from class 7x7 of n = 16 with 1 to 1/16 of the memory it needs (laptop):
#                                            B = 2, 4, 13, 48, 327 -> 1.048, 1.127, 1.277, 1.607, 2.31 (rows above the cache levels).
#                                            It reproduces the tests on jeff-model3: 7x7 of n = 19, 14 -> 236 batches, 1.64 (measured 1.54);
#                                            8x8, 6 -> 154, 1.70 (1.65); 9x9, 2 -> 30, 1.43 (1.28); 7x7 of n = 18, 3 -> 18, 1.27 (1.24);
#                                            10x10, 1 -> 16, 1.35 (1.52).
#   states: fs(B) = f(B)^1.3
#   B grows like (size / memory)^1.45        7x7: 14 -> 236 batches for 7.09 times less memory (1.44), 8x8 1.58, 9x9 1.38
#   U and the size (states without duplicates) grow from n-1 to n as they did from n-2 to n-1.
#
# usage: est_batched.py N sizes(N-2) sizes(N-1) [sizes(N).txt = test on a known case | out.json = per-class estimates for mkq20.py]
import collections, math, statistics, sys
n = int(sys.argv[1])
def load(fn):
    d = {}
    for l in open(fn):
        f = l.split(); w, h = map(int, f[0].split('x'))
        d[(w, h)] = dict(S=int(f[1]), rows=int(f[2]), peak=float(f[3]), M=float(f[4]), sec=float(f[5]), th=int(f[6]), B=max(1, int(f[7])))
    return d
a = load(sys.argv[2]); b = load(sys.argv[3])
arg4 = sys.argv[4] if len(sys.argv) > 4 else None
act = load(arg4) if arg4 and arg4.endswith('.txt') else None
THETA = 0.027e9          # states per GB of -m at which a second batch appears (tables of n = 18 and 19)
BETA = 1.45
def f(B, c=0.072): return math.exp(c * math.log(max(1.0, B)) ** 1.4)
def fs(B, c=0.072): return f(B, c) ** 1.3

def classes(c=0.072, floor=True):
    """per class of n: unbatched rows U, unbatched states Z, and what is needed to scale the batches of n-1"""
    Ua = {k: v['rows'] / f(v['B'], c) for k, v in a.items()}; Ub = {k: v['rows'] / f(v['B'], c) for k, v in b.items()}
    Za = {k: v['S'] / fs(v['B'], c) for k, v in a.items()}; Zb = {k: v['S'] / fs(v['B'], c) for k, v in b.items()}
    gh = collections.defaultdict(list); zh = collections.defaultdict(list)
    for k in b:
        if k in a and a[k]['rows'] > 1e6:
            gh[k[1]].append(Ub[k] / Ua[k])
            if a[k]['S'] > 1e4: zh[k[1]].append(Zb[k] / Za[k])
    med = {h: statistics.median(v) for h, v in gh.items()}; zmed = {h: statistics.median(v) for h, v in zh.items()}
    out = {}
    for w in range(1, n + 1):
        for h in range(1, w + 1):
            k = (min(w, n - 1), min(h, n - 1))
            G = Ub[k] / Ua[k] if k in a and a[k]['rows'] > 1e6 else med.get(k[1], 7.5)
            if floor and k[1] in med: G = max(G, med[k[1]])
            if w == n or h == n: G = max(G, 2.0)
            g = Zb[k] / Za[k] if k in a and a[k]['S'] > 1e4 else zmed.get(k[1], G)
            if floor and k[1] in zmed: g = max(g, zmed[k[1]])
            out[(w, h)] = dict(U=Ub[k] * G, Z=Zb[k] * g, G=G, g=g, Bb=b[k]['B'], Mb=b[k]['M'], Zb=Zb[k])
    return out
def batches(v, M):
    if v['Bb'] >= 2: B = v['Bb'] * (v['g'] * v['Mb'] / M) ** BETA
    else: B = (min(1.2, v['Zb'] / THETA / v['Mb']) * v['g'] * v['Mb'] / M) ** BETA
    return max(1.0, B)
def rows(v, M, c=0.072): return v['U'] * f(batches(v, M), c)

if act:
    real = sum(v['rows'] for v in act.values())
    print('test: n = %d from n = %d and %d with the memory limits that were used; actual rows %.4g' % (n, n - 2, n - 1, real))
    for c, floor in ((0.0, True), (0.072, True), (0.072, False), (0.05, True), (0.09, True)):
        cl = classes(c, floor); tot = sum(rows(cl[k], act[k]['M'], c) for k in act)
        big = sorted(act, key=lambda k: -act[k]['rows'])[:14]
        print('  c %.3f %s: predicted %.4g (%+.1f%%); the 14 largest (%+.1f%% together): %s' % (c, 'floor   ' if floor else 'no floor', tot, 100 * (tot / real - 1),
              100 * (sum(rows(cl[k], act[k]['M'], c) for k in big) / sum(act[k]['rows'] for k in big) - 1),
              ' '.join('%dx%d %+.0f%% B %.0f/%d' % (k[0], k[1], 100 * (rows(cl[k], act[k]['M'], c) / act[k]['rows'] - 1), batches(cl[k], act[k]['M']), act[k]['B']) for k in big)))
    sys.exit(0)

cl = classes()
print('n = %d: %d classes; rows unbatched %.3g; at 44 GB each %.3g; at 78 GB %.3g; at 86 GB %.3g' % (n, len(cl), sum(v['U'] for v in cl.values()),
      sum(rows(v, 44) for v in cl.values()), sum(rows(v, 78) for v in cl.values()), sum(rows(v, 86) for v in cl.values())))
print('%-6s %9s %9s %5s %5s | %-17s | %-17s | %-17s' % ('class', 'U rows', 'Z states', 'G', 'g', '44 GB: B, rows', '78 GB: B, rows', '86 GB: B, rows'))
order = sorted(cl, key=lambda k: -cl[k]['U'])
for k in order[:60]:
    v = cl[k]
    print('%2dx%-3d %9.3g %9.3g %5.2f %5.2f | %5.0f %9.3g   | %5.0f %9.3g   | %5.0f %9.3g' % (k[0], k[1], v['U'], v['Z'], v['G'], v['g'],
          batches(v, 44), rows(v, 44), batches(v, 78), rows(v, 78), batches(v, 86), rows(v, 86)))
if arg4:
    import json
    json.dump({'%dx%d' % k: dict(U=v['U'], Z=v['Z'], G=v['G'], g=v['g'], Bb=v['Bb'], Mb=v['Mb'], Zb=v['Zb']) for k, v in cl.items()}, open(arg4, 'w'), indent=0)
    print('written', arg4)
